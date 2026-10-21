"""Conservative RNA-only candidate classification; no trained coding-potential claim."""
from __future__ import annotations

from bisect import bisect_right
import csv
from dataclasses import dataclass
import hashlib
import io
import json
import math
from urllib.parse import quote

from .annotation_io import parse_attributes
from .evidence_tools.protein_evidence.candidate_retry import protein_quality
from .evidence_tools.sequence_utils import reverse_complement
from .lncrna_coding_overlap import CodingOverlapIndex
from .lncrna_protein_layers import candidate_protein_layers

COLUMNS = ("transcript_id", "source_id", "locus", "seqid", "strand", "exon_count",
           "transcript_length", "tpm", "sample_count", "longest_atg_orf_nt",
           "same_strand_coding_exon_overlap_nt", "antisense_coding_exon_overlap_nt",
           "classification", "reasons", "coding_potential", "protein_evidence",
           "in_final_annotation", "assigned_protein_id", "CDS_failure_reason",
           "protein_evidence_origin", "strong_protein_support", "CDS_attempts",
           "structural_protein_support", "protein_quality_status", "supporting_protein_ids",
           "protein_alignment_disabling_evidence", "blocking_reasons", "warnings",
           "longest_complete_atg_orf_nt", "longest_partial_atg_orf_nt",
           "longest_partial_complete_codon_nt", "longest_atg_orf_type",
           "same_strand_coding_CDS_overlap_nt", "same_strand_coding_UTR_only_overlap_nt",
           "partial_coding_support", "classification_evidence_origin",
           "coding_overlap_evidence", "protein_quality_details",
           "protein_global_quality_status", "protein_domain_support", "protein_defect_status",
           "protein_review_reasons", "protein_defect_locations", "protein_layered_evidence",
           "protein_layered_evidence_sha256")


@dataclass(frozen=True)
class ORFMetrics:
    longest_nt: int
    complete_nt: int
    partial_nt: int
    partial_codon_nt: int
    longest_type: str


@dataclass(frozen=True)
class LncRNADecision:
    classification: str
    reasons: tuple[str, ...]
    longest_atg_orf_nt: int
    admitted: bool
    protein_evidence: str
    assigned_protein_id: str
    failure_reason: str
    evidence_origin: str
    strong_protein_support: bool
    cds_attempts: str
    structural_protein_support: bool
    protein_quality_status: str
    supporting_protein_ids: str
    alignment_disabling_evidence: str
    warnings: tuple[str, ...]
    orf_metrics: ORFMetrics
    same_cds_overlap_nt: int
    same_utr_overlap_nt: int
    partial_coding_support: bool
    classification_evidence_origin: str
    coding_overlap_evidence: str
    protein_quality_details: str
    protein_global_quality_status: str
    protein_domain_support: str
    protein_defect_status: str
    protein_review_reasons: tuple[str, ...]
    protein_defect_locations: str
    protein_layered_evidence: str
    protein_layered_evidence_sha256: str


def longest_orf(sequence):
    """Longest ATG-started ORF, including terminal stop or partial 3-prime tail."""
    return orf_metrics(sequence).longest_nt


def orf_metrics(sequence):
    complete_nt = 0
    partial_nt = 0
    for frame in range(3):
        start = None
        for offset in range(frame, len(sequence) - 2, 3):
            codon = sequence[offset:offset + 3]
            if start is None and codon == "ATG":
                start = offset
            if codon in {"TAA", "TAG", "TGA"}:
                if start is not None:
                    complete_nt = max(complete_nt, offset + 3 - start)
                start = None
        if start is not None:
            partial_nt = max(partial_nt, len(sequence) - start)
    longest_nt = max(complete_nt, partial_nt)
    longest_type = (
        "none" if not longest_nt else "complete" if complete_nt >= partial_nt
        else "3prime_partial"
    )
    return ORFMetrics(
        longest_nt, complete_nt, partial_nt, partial_nt - partial_nt % 3, longest_type,
    )


def merged_intervals(intervals):
    merged = []
    for start, end in sorted(intervals):
        if merged and start <= merged[-1][1] + 1:
            merged[-1] = (merged[-1][0], max(end, merged[-1][1]))
        else:
            merged.append((start, end))
    return merged


def overlap_bases(exons, other):
    total = 0
    for a, b in exons:
        left = max(0, bisect_right(other, (a, float("inf"))) - 1)
        right = bisect_right(other, (b, float("inf")))
        total += sum(max(0, min(b, d) - max(a, c) + 1) for c, d in other[left:right])
    return total


def number(value):
    try:
        result = float(value)
        return result if math.isfinite(result) and result >= 0 else None
    except (TypeError, ValueError):
        return None


def classify(
    sequence, exons, strand, tpm, minimum_tpm, same_overlap, contained=False,
    *, sample_count=None, require_sample_count=False, protein_conflict=False,
    protein_alignment_uncertain=False,
    protein_alignment_disabling_evidence=False,
    coding_conflict_reasons=(), warnings=None, metrics=None,
):
    reasons = []
    warning_list = warnings if warnings is not None else []
    if len(sequence) < 200:
        reasons.append("short_transcript")
    if strand not in {"+", "-"}:
        reasons.append("unknown_strand")
    if not sequence or set(sequence) - set("ACGT"):
        reasons.append("ambiguous_or_missing_sequence")
    if tpm is None:
        reasons.append("expression_unavailable")
    elif tpm < minimum_tpm:
        reasons.append("low_expression")
    if same_overlap:
        warning_list.append("same_strand_coding_exon_overlap")
    if contained:
        reasons.append("contained_transcript")
    if len(exons) < 2:
        reasons.append("single_exon_requires_support_review" if exons else "missing_exon_structure")
    if require_sample_count:
        if sample_count is None:
            reasons.append("sample_count_unavailable")
        elif sample_count < 2:
            reasons.append("insufficient_sample_support")
    if protein_conflict:
        reasons.append("strong_protein_support_with_failed_CDS")
    if protein_alignment_uncertain:
        reasons.append("aligned_protein_quality_unavailable")
    if protein_alignment_disabling_evidence:
        reasons.append("aligned_protein_disabling_evidence_review")
    reasons.extend(coding_conflict_reasons)
    orf = (metrics or orf_metrics(sequence)).longest_nt
    if orf >= 300:
        warning_list.append("long_orf_requires_coding_review")
    if protein_conflict:
        status = "coding_conflict_unresolved"
    elif coding_conflict_reasons:
        status = (
            "partial_coding_conflict_unresolved"
            if set(coding_conflict_reasons) == {"same_strand_partial_CDS_coding_conflict"}
            else "coding_conflict_unresolved"
        )
    elif not reasons:
        reasons.append("rna_only_passes_basic_filters")
        status = "provisional_lncRNA"
    elif "short_transcript" in reasons:
        status = "not_lncRNA_length"
    else:
        status = "unresolved"
    return status, reasons, orf


def decide_candidate(state, transcript_id, source_id, sequence, exons, strand, tpm,
                     samples, same_overlap, contained, reference_id="", *, coding_overlap=None):
    failure = state.coding_failures.get(transcript_id, {})
    protein_id = str(failure.get("protein_id", state.transcript_cds.get(transcript_id, "")))
    origin = str(failure.get("origin", ""))
    reason = str(failure.get("reason", ""))
    strong_support = failure.get("strong_support") is True
    structural_support = failure.get("structural_support") is True
    quality_status = str(failure.get("quality_status", ""))
    uncertain_alignment = structural_support and quality_status == "unknown"
    disabling_evidence = failure.get("alignment_disabling_evidence", [])
    alignment_defect = structural_support and (
        quality_status == "defective" or bool(disabling_evidence)
    )
    overlap_reasons = coding_overlap.blocking_reasons if coding_overlap else ()
    partial_support = "same_strand_partial_CDS_coding_conflict" in overlap_reasons
    if strong_support:
        protein_evidence = "aligned_protein_support_CDS_unresolved"
    elif overlap_reasons:
        protein_evidence = (
            "aligned_protein_partial_CDS_unresolved" if partial_support
            else "aligned_protein_full_CDS_overlap_unresolved"
        )
    elif alignment_defect:
        protein_evidence = "aligned_protein_support_with_disabling_evidence_CDS_unresolved"
    elif uncertain_alignment:
        protein_evidence = "aligned_protein_support_quality_unavailable_CDS_unresolved"
    elif failure:
        protein_evidence = "RNA_ORF_CDS_validation_failed" if origin == "rna_orf" else "assigned_CDS_validation_failed_support_unresolved"
    elif protein_id:
        protein_evidence = "assigned_CDS_validation_failed_support_unresolved"
    elif reference_id:
        protein_evidence = "structural_reference_overlap_without_assigned_CDS"
    else:
        protein_evidence = "no_assigned_CDS_after_evidence_integration"
    warnings = list(coding_overlap.warnings) if coding_overlap else []
    metrics = orf_metrics(sequence)
    status, reasons, orf = classify(
        sequence, exons, strand, tpm, state.lncRNA_TPM, same_overlap, contained,
        sample_count=samples,
        require_sample_count=source_id.startswith(("MSTRG", "STRG")),
        protein_conflict=strong_support,
        protein_alignment_uncertain=uncertain_alignment,
        protein_alignment_disabling_evidence=alignment_defect,
        coding_conflict_reasons=overlap_reasons, warnings=warnings, metrics=metrics,
    )
    supporting_ids = set(str(identifier) for identifier in failure.get("supporting_protein_ids", []))
    if coding_overlap:
        supporting_ids.update(
            str(partner.get("alignment_model_id") or partner["protein_id"])
            for partner in coding_overlap.partners
            if partner.get("conflict_kind") and partner.get("protein_id")
        )
    quality_details = []
    for identifier in sorted(supporting_ids | ({protein_id} if protein_id else set())):
        if identifier in state.protein:
            metadata = state.protein_alignment_quality.get(identifier)
            quality_details.append({
                "protein_id": identifier,
                **protein_quality(state.protein[identifier], metadata),
                "alignment_quality": metadata,
            })
    layered = candidate_protein_layers(
        state, supporting_ids | ({protein_id} if protein_id else set()), exons, strand, sequence,
        review_required=alignment_defect,
    )
    warnings.extend(layered["warnings"])
    layered_json = json.dumps(layered, sort_keys=True, separators=(",", ":"))
    return LncRNADecision(
        status, tuple(reasons), orf, status == "provisional_lncRNA", protein_evidence,
        protein_id, reason, origin, strong_support or bool(overlap_reasons),
        json.dumps(failure.get("attempts", []), sort_keys=True, separators=(",", ":")),
        structural_support or bool(overlap_reasons), "strong" if overlap_reasons else quality_status,
        "|".join(sorted(supporting_ids)),
        json.dumps(disabling_evidence, sort_keys=True, separators=(",", ":")),
        tuple(dict.fromkeys(warnings)), metrics,
        coding_overlap.same_cds_nt if coding_overlap else 0,
        coding_overlap.same_utr_only_nt if coding_overlap else 0,
        partial_support, "coding_overlap" if overlap_reasons else origin,
        json.dumps(coding_overlap.partners if coding_overlap else (), sort_keys=True, separators=(",", ":")),
        json.dumps(quality_details, sort_keys=True, separators=(",", ":")),
        layered["global_quality_status"], layered["domain_support"], layered["defect_status"],
        layered["review_reasons"], layered["defect_locations"], layered_json,
        hashlib.sha256(layered_json.encode()).hexdigest(),
    )



def group_locus_blocks(blocks, locus):
    """Keep alternative RNA models at their supplied locus, separated by strand."""
    groups = {}
    for block in blocks:
        lines = block.rstrip().splitlines()
        gene_fields = lines[0].split("\t")
        groups.setdefault(gene_fields[6], []).append((gene_fields, lines[1:]))
    output = []
    for strand, models in sorted(groups.items()):
        gene = quote(f"{locus}U_lncRNA_{strand}", safe="._:+-")
        fields = models[0][0][:]
        fields[3] = str(min(int(f[3]) for f, _ in models))
        fields[4] = str(max(int(f[4]) for f, _ in models))
        statuses = {parse_attributes(f[8])["candidate_status"] for f, _ in models}
        status = next(iter(statuses)) if len(statuses) == 1 else "mixed_candidates"
        biotype = "lncRNA" if statuses == {"provisional_lncRNA"} else "ncRNA"
        fields[8] = f"ID={gene};gene_biotype={biotype};candidate_status={status}"
        lines = ["\t".join(fields)]
        for old_fields, children in models:
            old_gene = parse_attributes(old_fields[8])["ID"]
            lines.extend(line.replace(f"Parent={old_gene};", f"Parent={gene};") for line in children)
        output.append("\n".join(lines) + "\n")
    return output


def output_final_candidates(state, result):
    """Preserve every residual RNA model and record every admission decision."""
    coding = CodingOverlapIndex(state, result.k_gff)
    report = io.StringIO()
    writer = csv.DictWriter(report, fieldnames=COLUMNS, delimiter="\t", lineterminator="\n")
    writer.writeheader()
    for locus, ids in sorted(state.transcripts_only_loci.items()):
        all_blocks, admitted_blocks = [], []
        for tid in sorted(set(ids.split())):
            f = state.transcript_u[tid].split("\t")
            attrs = parse_attributes(f[8])
            source = state.original_transcript_name.get(attrs.get("ID", tid), attrs.get("ID", tid))
            metadata = source.rsplit(":", 2)
            samples = number(metadata[1]) if len(metadata) == 3 else None
            tpm = number(metadata[2]) if len(metadata) == 3 else None
            if tpm is None:
                tpm = number(attrs.get("TPM", attrs.get("tpm")))
            exons = merged_intervals([(int(e.split("\t")[3]), int(e.split("\t")[4]))
                                      for e in state.transcript_gff_u.get(tid, [])])
            chrom = state.genome_seqs.get(f[0], "")
            valid = bool(exons) and all(1 <= a <= b <= len(chrom) for a, b in exons)
            seq = "".join(chrom[a - 1:b] for a, b in exons).upper() if valid else ""
            if f[6] == "-":
                seq = reverse_complement(seq)
            overlap = coding.inspect(f[0], f[6], exons, seq)
            same = overlap.same_exon_nt
            anti = overlap.antisense_exon_nt
            decision = decide_candidate(
                state, tid, source, seq, exons, f[6], tpm, samples, same,
                "contained_in" in attrs, attrs.get("cmp_ref", ""),
                coding_overlap=overlap,
            )
            writer.writerow({
                "transcript_id": tid, "source_id": source, "locus": locus,
                "seqid": f[0], "strand": f[6], "exon_count": len(exons),
                "transcript_length": len(seq), "tpm": tpm, "sample_count": samples,
                "longest_atg_orf_nt": decision.longest_atg_orf_nt,
                "same_strand_coding_exon_overlap_nt": same,
                "antisense_coding_exon_overlap_nt": anti,
                "classification": decision.classification,
                "reasons": ";".join(decision.reasons), "coding_potential": "not_assessed",
                "protein_evidence": decision.protein_evidence,
                "in_final_annotation": int(decision.admitted),
                "assigned_protein_id": decision.assigned_protein_id,
                "CDS_failure_reason": decision.failure_reason,
                "protein_evidence_origin": decision.evidence_origin,
                "strong_protein_support": int(decision.strong_protein_support),
                "CDS_attempts": decision.cds_attempts,
                "structural_protein_support": int(decision.structural_protein_support),
                "protein_quality_status": decision.protein_quality_status,
                "supporting_protein_ids": decision.supporting_protein_ids,
                "protein_alignment_disabling_evidence": decision.alignment_disabling_evidence,
                "blocking_reasons": ";".join(
                    reason for reason in decision.reasons if reason != "rna_only_passes_basic_filters"
                ),
                "warnings": ";".join(decision.warnings),
                "longest_complete_atg_orf_nt": decision.orf_metrics.complete_nt,
                "longest_partial_atg_orf_nt": decision.orf_metrics.partial_nt,
                "longest_partial_complete_codon_nt": decision.orf_metrics.partial_codon_nt,
                "longest_atg_orf_type": decision.orf_metrics.longest_type,
                "same_strand_coding_CDS_overlap_nt": decision.same_cds_overlap_nt,
                "same_strand_coding_UTR_only_overlap_nt": decision.same_utr_overlap_nt,
                "partial_coding_support": int(decision.partial_coding_support),
                "classification_evidence_origin": decision.classification_evidence_origin,
                "coding_overlap_evidence": decision.coding_overlap_evidence,
                "protein_quality_details": decision.protein_quality_details,
                "protein_global_quality_status": decision.protein_global_quality_status,
                "protein_domain_support": decision.protein_domain_support,
                "protein_defect_status": decision.protein_defect_status,
                "protein_review_reasons": ";".join(decision.protein_review_reasons),
                "protein_defect_locations": decision.protein_defect_locations,
                "protein_layered_evidence": decision.protein_layered_evidence,
                "protein_layered_evidence_sha256": decision.protein_layered_evidence_sha256,
            })
            if not exons:
                continue
            gene = quote(f"{locus}U_lncRNA_{tid}", safe="._:+-")
            transcript = gene + "-RNA"
            provisional = decision.admitted
            biotype = "lncRNA" if provisional else "ncRNA"
            common = f"candidate_status={decision.classification};classification_reason={','.join(decision.reasons)};protein_evidence={decision.protein_evidence}"
            if decision.warnings:
                common += f";classification_warning={','.join(decision.warnings)}"
            common += (
                f";protein_global_quality_status={decision.protein_global_quality_status}"
                f";protein_domain_support={decision.protein_domain_support}"
                f";protein_defect_status={decision.protein_defect_status}"
                f";protein_layered_evidence_sha256={decision.protein_layered_evidence_sha256}"
            )
            if decision.protein_review_reasons:
                common += f";protein_review_reason={','.join(decision.protein_review_reasons)}"
            if decision.protein_defect_locations:
                common += f";protein_defect_locations={quote(decision.protein_defect_locations, safe='._:|-')}"
            if decision.assigned_protein_id:
                common += f";EvidenceProteinID={quote(decision.assigned_protein_id, safe='._:-')}"
            rows = [f"{f[0]}\tEvidence\tgene\t{exons[0][0]}\t{exons[-1][1]}\t.\t{f[6]}\t.\tID={gene};gene_biotype={biotype};{common}",
                    f"{f[0]}\tEvidence\t{'lnc_RNA' if provisional else 'transcript'}\t{exons[0][0]}\t{exons[-1][1]}\t.\t{f[6]}\t.\tID={transcript};Parent={gene};EvidenceTranscriptID={quote(source, safe='._:-')};{common}"]
            rows.extend(f"{f[0]}\tEvidence\texon\t{a}\t{b}\t.\t{f[6]}\t.\tID={transcript}:exon:{i};Parent={transcript}"
                        for i, (a, b) in enumerate(exons, 1))
            block = "\n".join(rows) + "\n"
            all_blocks.append(block)
            if provisional:
                admitted_blocks.append(block)
        result.lncrna_candidates_gff.extend(group_locus_blocks(all_blocks, locus))
        result.u_gff.extend(group_locus_blocks(admitted_blocks, locus))
    result.lncrna_report = report.getvalue()
