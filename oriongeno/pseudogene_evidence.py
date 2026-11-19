"""Report sequence defects in homologous candidates without relabeling genes.

CDS length/phase problems are model defects, not proof of genomic frameshifts.
This audits supplied candidates; it is not a genome-wide pseudogene search.
"""
from __future__ import annotations

import argparse
import csv
import json

from .annotation_io import open_annotation_text, parse_attributes
from .evidence_tools.sequence_utils import reverse_complement
from .evidence_tools.streams.pseudogene import pseudogene_label_decision
from .pseudogene_config import load_pseudogene_genome, resolve_pseudogene_config

EXTRA_COLUMNS = ("evidence_status", "defect_reasons", "cds_length_nt",
                 "internal_stop_genomic_positions", "sequence_quality",
                 "frameshift_evidence", "genetic_code")
DECISION_COLUMNS = ("label_decision", "label_decision_reason")


def inspect_cds(segments, genome, genetic_code=1):
    from Bio.Data import CodonTable
    translation_table = CodonTable.unambiguous_dna_by_id[genetic_code]
    stops = set(translation_table.stop_codons)
    reasons = []
    if not segments:
        return ("unresolved", "missing_CDS", 0, "", "unavailable", "not_assessed", genetic_code)
    chrom, strand = segments[0][0], segments[0][6]
    if strand not in {"+", "-"} or any(s[0] != chrom or s[6] != strand for s in segments):
        return ("unresolved", "inconsistent_location", 0, "", "unavailable", "not_assessed", genetic_code)
    segments = sorted(segments, key=lambda s: int(s[3]), reverse=strand == "-")
    intervals = sorted((int(s[3]), int(s[4])) for s in segments)
    if any(b >= c for (_, b), (c, _) in zip(intervals, intervals[1:])):
        reasons.append("overlapping_CDS_segments")
    sequence, coordinates = "", []
    first_phase = 0
    for i, s in enumerate(segments):
        a, b = int(s[3]), int(s[4])
        contig = genome.get(chrom, "")
        if not 1 <= a <= b <= len(contig):
            return ("unresolved", "missing_or_out_of_bounds_sequence", 0, "", "unavailable", "not_assessed", genetic_code)
        if s[7] not in {"0", "1", "2"}:
            reasons.append("unknown_CDS_phase")
            phase = 0
        else:
            phase = int(s[7])
        if i == 0:
            first_phase = phase
        elif phase != (3 - len(sequence) % 3) % 3:
            reasons.append("inconsistent_CDS_phase")
        chunk = contig[a - 1:b].upper()
        positions = list(range(a, b + 1))
        if strand == "-":
            chunk = reverse_complement(chunk)
            positions.reverse()
        if i == 0:
            chunk, positions = chunk[phase:], positions[phase:]
        sequence += chunk
        coordinates.extend(positions)
    ambiguous = bool(set(sequence) - set("ACGT"))
    if ambiguous:
        reasons.append("ambiguous_sequence")
    if first_phase:
        reasons.append("partial_5prime_CDS")
    if len(sequence) % 3:
        reasons.append("CDS_length_not_multiple_of_three")
    internal = [i for i in range(0, len(sequence) - 2, 3)
                if sequence[i:i + 3] in stops and i + 3 < len(sequence)]
    if internal:
        reasons.append("internal_stop")
    positions = ";".join(chrom + ":" + ",".join(map(str, coordinates[i:i + 3])) for i in internal)
    starts = ("ATG",) if genetic_code == 1 else translation_table.start_codons
    if sequence[:3] not in starts:
        reasons.append("non_ATG_or_partial_start")
    if sequence[-3:] not in stops or len(sequence) % 3:
        reasons.append("missing_or_partial_stop")
    status = "homology_without_detected_disabling_evidence"
    if reasons:
        status = "unresolved_model_or_sequence_defect"
    if (internal and not ambiguous and not any("phase" in r for r in reasons)
            and not first_phase and len(sequence) % 3 == 0
            and "overlapping_CDS_segments" not in reasons):
        status = "pseudogene_candidate_with_internal_stop"
    return (status, ";".join(dict.fromkeys(reasons)) or "none", len(sequence), positions,
            "ambiguous" if ambiguous else "unambiguous_reference_sequence",
            "not_assessed_requires_protein_genome_alignment", genetic_code)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--gff", required=True)
    parser.add_argument("--genome", required=True)
    parser.add_argument("--candidates", required=True)
    parser.add_argument("--output", required=True)
    parser.add_argument("--genetic-code", type=int)
    parser.add_argument("--config-json", default="{}")
    parser.add_argument("--mito-contigs")
    parser.add_argument("--protein-alignments", help="Unconverted miniprot --gff output including ##PAF.")
    args = parser.parse_args(argv)
    options = resolve_pseudogene_config(json.loads(args.config_json))
    codes, fallback = options["genetic_codes"], args.genetic_code or 1
    genome, excluded = load_pseudogene_genome(
        args.genome, codes, args.genetic_code, options["excluded_contigs"], args.mito_contigs
    )
    excluded = set(excluded)
    models = {}
    with open_annotation_text(args.gff) as handle:
        for line in handle:
            fields = line.rstrip().split("\t")
            if len(fields) != 9 or fields[2] != "CDS":
                continue
            attrs = parse_attributes(fields[8])
            for parent in attrs.get("Parent", attrs.get("transcript_id", "")).split(","):
                models.setdefault(parent, []).append(fields)
    from .protein_genome_audit import MODEL_COLUMNS, load_alignments, model_support, write_alignment_report
    hits = load_alignments(
        args.protein_alignments, genome, fallback, codes=codes, excluded_contigs=excluded
    ) if args.protein_alignments else []
    # Bins bound lookup cost when reporting every coding model in a genome.
    bins = {}
    for i, hit in enumerate(hits):
        for block in range(hit["start"] // 100000, hit["end"] // 100000 + 1):
            bins.setdefault((hit["seqid"], hit["strand"], block), set()).add(i)

    def support(segments, code):
        indices = set()
        for s in segments:
            for block in range(int(s[3]) // 100000, int(s[4]) // 100000 + 1):
                indices.update(bins.get((s[0], s[6], block), ()))
        return model_support(segments, [hits[i] for i in sorted(indices)], genome, code)

    if args.protein_alignments:
        write_alignment_report(args.output + ".alignments.tsv", hits)
        with open(args.output + ".coding.tsv", "w") as handle:
            writer = csv.DictWriter(handle, fieldnames=["transcript_id", *MODEL_COLUMNS], delimiter="\t", lineterminator="\n")
            writer.writeheader()
            for tid, segments in sorted(models.items()):
                if segments[0][0] not in excluded:
                    writer.writerow(dict(transcript_id=tid, **support(segments, codes.get(segments[0][0], fallback))))
    with open(args.candidates) as source, open(args.output, "w") as output:
        reader = csv.DictReader(source, delimiter="\t")
        writer = csv.DictWriter(output, fieldnames=list(reader.fieldnames or []) + list(EXTRA_COLUMNS) + list(MODEL_COLUMNS) + list(DECISION_COLUMNS),
                                delimiter="\t", lineterminator="\n")
        writer.writeheader()
        for row in reader:
            segments = models.get(row["candidate_transcript_id"], [])
            chrom = segments[0][0] if segments else ""
            code = codes.get(chrom, fallback)
            if chrom in excluded:
                row.update(evidence_status="unresolved", defect_reasons="excluded_contig",
                           label_decision="review", label_decision_reason="excluded_contig")
                writer.writerow(row)
                continue
            row.update(zip(EXTRA_COLUMNS, inspect_cds(segments, genome, code)))
            row.update(support(segments, code))
            if row["protein_alignment_ids"]:
                row["frameshift_evidence"] = "see_protein_alignment_defects"
            row.update(zip(DECISION_COLUMNS, pseudogene_label_decision(row)))
            writer.writerow(row)


if __name__ == "__main__":
    main()
