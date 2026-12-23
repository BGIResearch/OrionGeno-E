"""Experimental structure-rule integration; no weighted score or reference input.

Use python -m oriongeno.structure_rule_merge --help. This opt-in command does
not change the established Snakemake defaults. External annotations must already
have passed their evidence-generation QC; predictions are never CDS-transplanted.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
from collections import Counter, defaultdict
from pathlib import Path

from .evidence_tools.fasta_io import (
    load_genome,
)
from .merge import provenance as merge_provenance
from .merge.annotation import (
    open_text,
    read_annotation,
    records_to_drop_for_unselected,
)
from .merge.coding import (
    evaluate_transcript_coding_qc,
)
from .merge.config import (
    DEFAULT_ORIONGENO_CODING_QC,
    OrionGenoCodingQc,
)
from .merge.evidence import (
    build_decision_evidence_index,
    rna_span_supports_transcript,
)
from .merge.models import (
    AnnotationInputSpec,
    SourceAnnotation,
    TranscriptRef,
)
from .merge.representatives import cds_chain_replacements
from .merge.request import MergeInputs, MergeOutputs, StructureRuleRequest
from .merge.transcripts import (
    same_molecule_segments,
    transcript_exon_intron_signature,
    transcript_has_utr,
    transcript_orf_signature,
)
from .merge.writer import (
    write_clustered_annotation_records,
)


def raw_admission(
    *,
    coding_ok,
    exact_cds,
    rna_chain,
):
    """Return an explicit admission reason, or a candidate/QC reason."""
    if not coding_ok:
        return False, "coding_qc_failed"
    if exact_cds:
        return True, "exact_cds_support"
    if rna_chain:
        return True, "rna_cds_compatible_chain"
    return False, "candidate_without_strong_support"


def _rna_cds_index(annotation):
    """Index concrete RNA exon chains by junction, preserving strand and identity."""
    chains = {}
    junctions = defaultdict(set)
    for tid, transcript in annotation.transcripts.items():
        exons = same_molecule_segments(transcript.exon_segments)
        if not exons:
            continue
        chains[tid] = exons
        for left, right in zip(exons, exons[1:]):
            if left[3] + 1 <= right[2] - 1:
                junctions[(left[0], left[1], left[3] + 1, right[2] - 1)].add(tid)
    return chains, junctions


def _rna_cds_witnesses(cds_segments, rna_index):
    """Require one RNA's exons clipped to the CDS span to equal every CDS segment.

    Extra UTR exons/introns outside the coding span are allowed. Missing CDS
    terminal bases, retained introns, internal extra introns and collective
    support from different RNA molecules are rejected. Single-CDS models do
    not establish a splice-chain witness.
    """
    cds = same_molecule_segments(cds_segments)
    if len(cds) < 2:
        return []
    chains, junctions = rna_index
    matches = []
    for left, right in zip(cds, cds[1:]):
        key = (left[0], left[1], left[3] + 1, right[2] - 1)
        matches.append(junctions.get(key, set()))
    candidates = set.intersection(*matches)
    start, end = cds[0][2], cds[-1][3]
    witnesses = []
    for tid in candidates:
        clipped = [
            (chrom, strand, max(a, start), min(b, end))
            for chrom, strand, a, b in chains[tid]
            if b >= start and a <= end
        ]
        if clipped == cds:
            witnesses.append(tid)
    return sorted(witnesses)


def _fingerprint(path):
    h = hashlib.sha256()
    with open(path, "rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            h.update(block)
    return {
        "path": str(Path(path).resolve()),
        "sha256": h.hexdigest(),
        "size": Path(path).stat().st_size,
    }




def merge(request: StructureRuleRequest):
    output = Path(request.outputs.output_path)
    input_paths = [
        request.inputs.oriongeno_path,
        request.inputs.evidence_path,
        request.inputs.coding_qc_genome_path,
        request.inputs.rna_transcripts[0].path,
        request.inputs.protein_alignments[0].path,
    ]
    outputs = [
        output,
        Path(str(output) + ".candidates.gff3"),
        Path(str(output) + ".decision.tsv"),
        Path(str(output) + ".manifest.json"),
    ]
    if len({p.resolve() for p in outputs}) != len(outputs) or any(
        p.resolve() in {Path(i).resolve() for i in input_paths} for p in outputs
    ):
        raise ValueError("Output paths must be distinct from every input.")
    if any(p.exists() for p in outputs):
        raise FileExistsError("Output already exists; choose a new output path.")
    output.parent.mkdir(parents=True, exist_ok=True)
    raw = read_annotation(request.inputs.oriongeno_path)
    external = read_annotation(request.inputs.evidence_path)
    with open_text(request.inputs.coding_qc_genome_path) as handle:
        genome = load_genome(handle)
    qc_config = OrionGenoCodingQc(
        enabled=True, min_cds_nt=request.min_cds_nt, repair_with_evidence=False
    )
    sources = [
        SourceAnnotation("oriongeno", "OrionGeno", "OG", raw),
        SourceAnnotation("evidence", "Evidence", "EV", external, order=1),
    ]
    qc = {
        (s.key, tid): evaluate_transcript_coding_qc(t, genome, qc_config)
        for s in sources
        for tid, t in s.annotation.transcripts.items()
        if t.cds_segments
    }
    del genome
    index = build_decision_evidence_index(
        rna_transcripts=[AnnotationInputSpec(request.inputs.rna_transcripts[0].path, "RNA")],
        rna_junction_stats=[],
        protein_alignments=[
            AnnotationInputSpec(request.inputs.protein_alignments[0].path, "PROTEIN")
        ],
        splice_qc_scores=None,
    )
    rna_cds_index = _rna_cds_index(read_annotation(request.inputs.rna_transcripts[0].path))
    raw_cds = {transcript_orf_signature(t) for t in raw.transcripts.values() if t.cds_segments}
    ext_cds = {
        transcript_orf_signature(t)
        for tid, t in external.transcripts.items()
        if t.cds_segments and qc[("evidence", tid)].status == "pass"
    }
    selected = {s.key: set() for s in sources}
    rows = {}
    groups = defaultdict(list)
    for source in sources:
        for tid, t in source.annotation.transcripts.items():
            key = (source.key, tid)
            signature = transcript_orf_signature(t)
            chain = transcript_exon_intron_signature(t)
            coding = qc.get(key)
            protein = signature in index.protein_cds if signature else False
            # Match the coding-region intron chain against a concrete RNA model.
            # Keep the full exon chain separately for isoform deduplication.
            rna_witnesses = _rna_cds_witnesses(t.cds_segments, rna_cds_index)
            rna_chain = bool(rna_witnesses)
            rna_span = rna_span_supports_transcript(t, index)[0]
            single = len(set(t.exon_segments or t.cds_segments)) == 1
            if source.key == "oriongeno":
                keep, reason = raw_admission(
                    coding_ok=bool(coding and coding.status == "pass"),
                    exact_cds=bool(signature in ext_cds or protein),
                    rna_chain=rna_chain,
                )
            elif not t.cds_segments:
                keep, reason = True, "external_noncoding_retained"
            elif coding.status != "pass":
                keep, reason = False, "coding_qc_failed"
            else:
                keep = signature in raw_cds or protein or rna_chain
                reason = (
                    "external_complete_structure" if keep else "no_independent_complete_structure"
                )
            row = {
                "source": source.key,
                "transcript_id": tid,
                "selected": keep,
                "reason": reason,
                "coding_qc": coding.status if coding else "not_applicable",
                "coding_qc_reasons": ",".join(coding.reasons) if coding else "",
                "single_exon": single,
                "cds_nt": coding.cds_nt if coding else 0,
                "protein_exact_cds": protein,
                "rna_cds_compatible_chain": rna_chain,
                "rna_cds_compatible_evidence_ids": "|".join(rna_witnesses),
                "rna_span": rna_span,
                "replaced_by": "",
                "candidate": False,
            }
            rows[key] = row
            if keep:
                selected[source.key].add(tid)
                if signature:
                    groups[(signature, chain)].append((source, t))
    for members in groups.values():
        winner = min(
            members,
            key=lambda x: (
                not (x[0].key == "evidence" and transcript_has_utr(x[1])),
                x[0].key != "oriongeno",
                x[1].transcript_id,
            ),
        )
        winner_key = (winner[0].key, winner[1].transcript_id)
        for s, t in members:
            key = (s.key, t.transcript_id)
            if key != winner_key:
                selected[s.key].discard(t.transcript_id)
                rows[key].update(
                    selected=False,
                    reason="same_cds_and_intron_chain_duplicate",
                    replaced_by=":".join(winner_key),
                )

    retained = (TranscriptRef(s, s.annotation.transcripts[tid])
                for s in sources for tid in selected[s.key])
    duplicates = cds_chain_replacements(retained, rows, index)
    for (source, tid), winner in duplicates.items():
        selected[source].remove(tid)
        rows[source, tid].update(selected=False, reason="lower_same_cds_chain_rank",
                                 replaced_by=":".join(winner))
    for row in rows.values():
        previous = tuple(row["replaced_by"].split(":", 1))
        if previous in duplicates:
            row["replaced_by"] = ":".join(duplicates[previous])

    def write_gff(path, chosen):
        provenance = {}
        for s in sources:
            s.drop_indices = records_to_drop_for_unselected(s.annotation, chosen[s.key])
            for tid in chosen[s.key]:
                row = rows[(s.key, tid)]
                provenance[(s.key, tid)] = {
                    "origin_source": s.label,
                    "origin_transcript_id": tid,
                    "selection_policy": "structure_rules_v3",
                    "selection_reason": row["reason"],
                    "confidence_tier": "candidate" if row["candidate"] else "not_calibrated",
                }
        with open(path, "w") as handle:
            handle.write("##gff-version 3\n# opt-in structure rules; no weighted decision score\n")
            write_clustered_annotation_records(
                sources=sources, output_handle=handle, provenance_by_transcript=provenance
            )

    write_gff(output, selected)
    candidates = {"oriongeno": set(), "evidence": set()}
    for (source, tid), row in rows.items():
        if source == "oriongeno" and row["reason"] == "candidate_without_strong_support":
            candidates[source].add(tid)
            row["candidate"] = True
    write_gff(outputs[1], candidates)
    with open(outputs[2], "w") as handle:
        ordered = [rows[k] for k in sorted(rows)]
        writer = csv.DictWriter(handle, fieldnames=list(ordered[0]), delimiter="\t")
        writer.writeheader()
        writer.writerows(ordered)
    manifest = {
        "policy": "structure_rules_v3",
        "parameters": {
            "oriongeno": request.inputs.oriongeno_path,
            "evidence": request.inputs.evidence_path,
            "genome": request.inputs.coding_qc_genome_path,
            "rna_transcripts": request.inputs.rna_transcripts[0].path,
            "protein_alignments": request.inputs.protein_alignments[0].path,
            "output": request.outputs.output_path,
            "min_cds_nt": request.min_cds_nt,
        },
        "inputs": [_fingerprint(p) for p in input_paths],
        "implementation": _fingerprint(__file__),
        "shared_merge_implementation": _fingerprint(merge_provenance.__file__),
        "shared_merge_implementation_sha256": (
            merge_provenance.evidence_merge_implementation_sha256()
        ),
        "outputs": [_fingerprint(p) for p in outputs[:3]],
        "selected": {k: len(v) for k, v in selected.items()},
        "raw_candidates": len(candidates["oriongeno"]),
        "selected_reasons": dict(Counter(r["reason"] for r in rows.values() if r["selected"])),
    }
    outputs[3].write_text(json.dumps(manifest, indent=2) + "\n")
    print(
        json.dumps(
            {k: manifest[k] for k in ("selected", "raw_candidates", "selected_reasons")}, indent=2
        )
    )


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    for name in [
        "oriongeno",
        "evidence",
        "genome",
        "rna-transcripts",
        "protein-alignments",
        "output",
    ]:
        parser.add_argument("--" + name, required=True)
    parser.add_argument("--min-cds-nt", type=int, default=DEFAULT_ORIONGENO_CODING_QC.min_cds_nt)
    args = parser.parse_args(argv)
    if args.min_cds_nt < 3:
        parser.error("CDS length limits must be >=3")
    merge(
        StructureRuleRequest(
            inputs=MergeInputs(
                oriongeno_path=args.oriongeno,
                evidence_path=args.evidence,
                coding_qc_genome_path=args.genome,
                rna_transcripts=[AnnotationInputSpec(args.rna_transcripts, "RNA")],
                protein_alignments=[AnnotationInputSpec(args.protein_alignments, "PROTEIN")],
            ),
            outputs=MergeOutputs(args.output),
            min_cds_nt=args.min_cds_nt,
        )
    )


if __name__ == "__main__":
    main()
