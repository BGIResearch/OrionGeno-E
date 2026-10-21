"""Combine operations for protein evidence."""

from __future__ import annotations

import argparse
import bz2
import gzip
import json
import sys
from collections.abc import Iterable
from pathlib import Path
from typing import TextIO

from ..config import STANDALONE_COMBINE_LNCRNA_TPM
from .candidate_retry import retry_failed_coding_transcripts
from .domain_evidence import load_protein_domain_evidence
from .coding import (
    process_coding_transcripts,
)
from .coding_support import (
    build_start_pwm,
    build_transcript_sequences,
)
from .loading import (
    load_annotated,
    load_genome_into_state,
    load_loci,
    load_mito,
    load_names,
    load_protein_cds_into_state,
    load_protein_functions,
    load_raw_protein_alignment_quality,
    load_pwms,
    load_transdecoder,
)
from .models import (
    CombineResult,
    CombineState,
)
from .output import (
    output_coding_loci,
    output_lnc_loci,
    output_unused_proteins,
)
from .records import append_key_string


def restore_failed_coding_rna(state: CombineState) -> None:
    for transcript_id, (record, exons, locus) in state.coding_rna_originals.items():
        if state.transcript_class.get(transcript_id) != "NA":
            continue
        state.transcript_u[transcript_id] = record
        state.transcript_gff_u[transcript_id] = list(exons)
        if transcript_id not in state.transcripts_only_loci.get(locus, "").split():
            append_key_string(state.transcripts_only_loci, locus, transcript_id)
        coding_members = state.transcripts_cds_loci.get(locus, "").split()
        retained = [member for member in coding_members if member != transcript_id]
        if retained:
            state.transcripts_cds_loci[locus] = " ".join(retained) + " "
        else:
            state.transcripts_cds_loci.pop(locus, None)
        state.stdout.append(
            f"DEBUG coding RNA fallback transcript {transcript_id} locus {locus} "
            "reason failed_cds_validation; restored original RNA structure\n"
        )


def combine_gene_protein_gff_lines(
    protein_gff_lines: Iterable[str],
    annotated_gff_lines: Iterable[str],
    genome_lines: Iterable[str],
    transdecoder_lines: Iterable[str] | None = None,
    proteins_lines: Iterable[str] | None = None,
    pwm_lines: Iterable[str] | None = None,
    loci_lines: Iterable[str] | None = None,
    names_lines: Iterable[str] | None = None,
    mito_lines: Iterable[str] | None = None,
    ext_length: int = 48,
    keep_contains: bool = False,
    final_pass: bool = False,
    output_partial: int = 0,
    lncRNA_TPM: float = STANDALONE_COMBINE_LNCRNA_TPM,
    raw_protein_alignment_sources: Iterable[tuple[str, Iterable[str]]] | None = None,
    protein_domain_evidence_sources: Iterable[tuple[str, dict]] | None = None,
) -> CombineResult:
    state = CombineState(
        ext_length=ext_length,
        keep_contains=keep_contains,
        discard_contains=not keep_contains,
        final_pass=final_pass,
        output_partial=output_partial,
        lncRNA_TPM=lncRNA_TPM,
    )
    load_protein_cds_into_state(protein_gff_lines, state)
    for source, alignment_lines in raw_protein_alignment_sources or ():
        load_raw_protein_alignment_quality(alignment_lines, state, source=source)
    for source, payload in protein_domain_evidence_sources or ():
        load_protein_domain_evidence(payload, state, source=source)
    load_loci(loci_lines, state)
    load_names(names_lines, state)
    load_annotated(annotated_gff_lines, state)
    state.stdout.append("DEBUG Loading genome sequence\n")
    load_genome_into_state(genome_lines, state)
    load_protein_functions(proteins_lines, state)
    load_transdecoder(transdecoder_lines, state)
    load_pwms(pwm_lines, state)
    load_mito(mito_lines, state)
    build_transcript_sequences(state)
    build_start_pwm(state)
    process_coding_transcripts(state)
    if state.final_pass:
        retry_failed_coding_transcripts(state)
    restore_failed_coding_rna(state)
    result = CombineResult(
        stdout=state.stdout,
        coding_retry_report="".join(
            json.dumps({"transcript_id": transcript_id, **decision}, sort_keys=True) + "\n"
            for transcript_id, decision in sorted(state.coding_failures.items())
        ),
    )
    output_coding_loci(state, result)
    output_lnc_loci(state, result)
    output_unused_proteins(state, result)
    return result


def _optional_open(path: str | None) -> TextIO | None:
    if not path:
        return None
    file_path = Path(path)
    if not file_path.exists():
        return None
    if path.endswith(".gz"):
        return gzip.open(file_path, "rt", encoding="utf-8")
    if path.endswith(".bz2"):
        return bz2.open(file_path, "rt", encoding="utf-8")
    return file_path.open(encoding="utf-8")


def combine_gene_protein_gff_main(
    argv: list[str] | None = None, stdin: TextIO | None = None, stdout: TextIO | None = None
) -> None:
    parser = argparse.ArgumentParser(add_help=True)
    parser.add_argument("--prefix", default="output")
    parser.add_argument("--annotated", default="output.protref.annotated.gff")
    parser.add_argument("--genome", required=True)
    parser.add_argument("--transdecoder", default="output.fixed_cds.txt")
    parser.add_argument("--proteins", default="")
    parser.add_argument(
        "--raw-protein-alignments", action="append", default=[],
        help="Existing raw miniprot GFF/PAF quality source; repeat for multiple inputs.",
    )
    parser.add_argument("--pwms")
    parser.add_argument(
        "--protein-domain-evidence", action="append", default=[],
        help="Offline schema-v1 protein region JSON, verified against --proteins sequences.",
    )
    parser.add_argument("--loci", default="")
    parser.add_argument("--names", default="output.original_names.txt")
    parser.add_argument("--mito")
    parser.add_argument("--ext", type=int, default=48)
    parser.add_argument("--keep_contains", action="store_true")
    parser.add_argument("--output_partial", type=int, default=0)
    parser.add_argument("--lncrnamintpm", type=float, default=STANDALONE_COMBINE_LNCRNA_TPM)
    parser.add_argument("--final_pass", action="store_true")
    args = parser.parse_args(sys.argv[1:] if argv is None else argv)

    input_handle = sys.stdin if stdin is None else stdin
    output_handle = sys.stdout if stdout is None else stdout
    handles: list[TextIO] = []
    try:
        annotated_handle = Path(args.annotated).open(encoding="utf-8")
        genome_handle = Path(args.genome).open(encoding="utf-8")
        handles.extend([annotated_handle, genome_handle])
        raw_alignment_sources = []
        for path in args.raw_protein_alignments:
            alignment_handle = _optional_open(path)
            if alignment_handle is None:
                raise FileNotFoundError(f"Raw protein alignment quality source not found: {path}")
            handles.append(alignment_handle)
            raw_alignment_sources.append((path, alignment_handle))
        transdecoder_handle = _optional_open(args.transdecoder)
        domain_sources = []
        for path in args.protein_domain_evidence:
            with Path(path).open(encoding="utf-8") as domain_handle:
                domain_sources.append((path, json.load(domain_handle)))
        proteins_handle = _optional_open(args.proteins)
        pwm_handle = _optional_open(args.pwms)
        loci_handle = _optional_open(args.loci)
        names_handle = _optional_open(args.names)
        mito_handle = _optional_open(args.mito)
        handles.extend(
            handle
            for handle in (
                transdecoder_handle,
                proteins_handle,
                pwm_handle,
                loci_handle,
                names_handle,
                mito_handle,
            )
            if handle is not None
        )
        result = combine_gene_protein_gff_lines(
            input_handle,
            annotated_handle,
            genome_handle,
            transdecoder_handle,
            proteins_handle,
            pwm_handle,
            loci_handle,
            names_handle,
            mito_handle,
            ext_length=args.ext,
            keep_contains=args.keep_contains,
            final_pass=args.final_pass,
            output_partial=args.output_partial,
            lncRNA_TPM=args.lncrnamintpm,
            raw_protein_alignment_sources=raw_alignment_sources,
            protein_domain_evidence_sources=domain_sources,
        )
        prefix = Path(args.prefix)
        (prefix.parent / f"{prefix.name}.k.gff.tmp").write_text(
            "".join(result.k_gff), encoding="utf-8"
        )
        (prefix.parent / f"{prefix.name}.u.gff.tmp").write_text(
            "".join(result.u_gff), encoding="utf-8"
        )
        if args.final_pass:
            (prefix.parent / f"{prefix.name}.coding_retries.jsonl").write_text(
                result.coding_retry_report, encoding="utf-8"
            )
            (prefix.parent / f"{prefix.name}.lncrna_candidates.gff").write_text(
                "".join(result.lncrna_candidates_gff), encoding="utf-8"
            )
            (prefix.parent / f"{prefix.name}.lncrna_decisions.tsv").write_text(
                result.lncrna_report, encoding="utf-8"
            )
        (prefix.parent / f"{prefix.name}.unused_proteins.gff.tmp").write_text(
            "".join(result.unused_proteins_gff),
            encoding="utf-8",
        )
        for line in result.stdout:
            output_handle.write(line)
    finally:
        for handle in handles:
            handle.close()
