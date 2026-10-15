"""Combine operations for protein evidence."""

from __future__ import annotations

import argparse
import bz2
import gzip
import sys
from collections.abc import Iterable
from pathlib import Path
from typing import TextIO

from ..config import STANDALONE_COMBINE_LNCRNA_TPM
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
    result = CombineResult(stdout=state.stdout)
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
    parser.add_argument("--pwms")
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
        transdecoder_handle = _optional_open(args.transdecoder)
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
        )
        prefix = Path(args.prefix)
        (prefix.parent / f"{prefix.name}.k.gff.tmp").write_text(
            "".join(result.k_gff), encoding="utf-8"
        )
        (prefix.parent / f"{prefix.name}.u.gff.tmp").write_text(
            "".join(result.u_gff), encoding="utf-8"
        )
        if args.final_pass:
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
