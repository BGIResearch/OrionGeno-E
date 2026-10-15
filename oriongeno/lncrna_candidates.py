"""Conservative RNA-only candidate classification; no trained coding-potential claim."""
from __future__ import annotations

from bisect import bisect_right
import csv
import io
import math
from urllib.parse import quote

from .annotation_io import parse_attributes
from .evidence_tools.sequence_utils import reverse_complement

COLUMNS = ("transcript_id", "source_id", "locus", "seqid", "strand", "exon_count",
           "transcript_length", "tpm", "sample_count", "longest_atg_orf_nt",
           "same_strand_coding_exon_overlap_nt", "antisense_coding_exon_overlap_nt",
           "classification", "reasons", "coding_potential", "protein_evidence",
           "in_final_annotation")


def longest_orf(sequence):
    """Longest ATG-started ORF, including terminal stop or partial 3-prime tail."""
    best = 0
    for frame in range(3):
        start = None
        for i in range(frame, len(sequence) - 2, 3):
            codon = sequence[i:i + 3]
            if start is None and codon == "ATG":
                start = i
            if codon in {"TAA", "TAG", "TGA"}:
                if start is not None:
                    best = max(best, i + 3 - start)
                start = None
        if start is not None:
            best = max(best, len(sequence) - start)
    return best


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


def classify(sequence, exons, strand, tpm, minimum_tpm, same_overlap, contained=False):
    reasons = []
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
        reasons.append("same_strand_coding_exon_overlap")
    if contained:
        reasons.append("contained_transcript")
    orf = longest_orf(sequence)
    if orf >= 300:
        reasons.append("long_orf_requires_coding_review")
    if not reasons:
        reasons.append("rna_only_passes_basic_filters")
        status = "provisional_lncRNA"
    elif "short_transcript" in reasons:
        status = "not_lncRNA_length"
    else:
        status = "unresolved"
    if len(exons) == 1:
        reasons.append("single_exon_requires_support_review")
    return status, reasons, orf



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


def output_final_candidates(state, result, *, emit_annotation=True, admitted_sources=None):
    """Preserve every residual RNA model and record every admission decision."""
    coding = {}
    for block in result.k_gff:
        for line in block.splitlines():
            f = line.split("\t")
            if len(f) == 9 and f[2] in {"exon", "CDS"}:
                coding.setdefault((f[0], f[6]), []).append((int(f[3]), int(f[4])))
    coding = {key: merged_intervals(intervals) for key, intervals in coding.items()}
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
            same = overlap_bases(exons, coding.get((f[0], f[6]), []))
            opposite = "+" if f[6] == "-" else "-"
            anti = overlap_bases(exons, coding.get((f[0], opposite), [])) if f[6] in {"+", "-"} else 0
            status, reasons, orf = classify(seq, exons, f[6], tpm, state.lncRNA_TPM, same,
                                             "contained_in" in attrs)
            writer.writerow(dict(zip(COLUMNS, (tid, source, locus, f[0], f[6], len(exons),
                len(seq), tpm, samples, orf, same, anti, status, ";".join(reasons),
                "not_assessed", "no_assigned_CDS_after_evidence_integration",
                int(source in admitted_sources) if admitted_sources is not None
                else int(status == "provisional_lncRNA")))))
            if not exons:
                continue
            gene = quote(f"{locus}U_lncRNA_{tid}", safe="._:+-")
            transcript = gene + "-RNA"
            provisional = status == "provisional_lncRNA"
            biotype = "lncRNA" if provisional else "ncRNA"
            common = f"candidate_status={status};classification_reason={','.join(reasons)}"
            rows = [f"{f[0]}\tEvidence\tgene\t{exons[0][0]}\t{exons[-1][1]}\t.\t{f[6]}\t.\tID={gene};gene_biotype={biotype};{common}",
                    f"{f[0]}\tEvidence\t{'lnc_RNA' if provisional else 'transcript'}\t{exons[0][0]}\t{exons[-1][1]}\t.\t{f[6]}\t.\tID={transcript};Parent={gene};EvidenceTranscriptID={quote(source, safe='._:-')};{common}"]
            rows.extend(f"{f[0]}\tEvidence\texon\t{a}\t{b}\t.\t{f[6]}\t.\tID={transcript}:exon:{i};Parent={transcript}"
                        for i, (a, b) in enumerate(exons, 1))
            block = "\n".join(rows) + "\n"
            all_blocks.append(block)
            if provisional:
                admitted_blocks.append(block)
        result.lncrna_candidates_gff.extend(group_locus_blocks(all_blocks, locus))
        if emit_annotation:
            result.u_gff.extend(group_locus_blocks(admitted_blocks, locus))
    result.lncrna_report = report.getvalue()
