"""Command adapter for evidence stream transformations."""

import argparse
import json
import sys
from pathlib import Path
from typing import TextIO

from .config import EVIDENCE_DEFAULTS
from .streams.alignment import (
    auto_max_intron_text,
    duplicate_alt_est_sam_lines,
    filter_alt_est_sam_lines,
    filter_by_contig_lines,
    kmer_value_for_file,
    sam_read_ids_for_contig_lines,
)
from .streams.annotation import (
    ensure_gff_strand_lines,
    external_cds_parent_feature_lines,
    external_transcripts_to_genes_lines,
    feature_type_lines,
    fixed_cds_from_bed_lines,
    gff3_gene_id_lines,
    k_gff_to_cds_gff_lines,
    k_std_locus_input_lines,
    names_from_gtf_lines,
    set_feature_source_lines,
    trna_to_gff_lines,
)
from .streams.evaluation import (
    cds_as_exon_lines,
    exact_cds_representative_id_lines,
    matched_query_lines,
    matched_reference_lines,
    protein_coding_transcript_id_lines,
    transcript_cds_group_lines,
)
from .streams.orientation import (
    apply_misoriented_orientation_lines,
    compatible_single_exon_id_lines,
    extract_misoriented_id_lines,
    reverse_single_exon_tlf_lines,
)
from .streams.pseudogene import (
    pseudogene_candidate_lines,
    single_copy_transcript_id_lines,
)
from .streams.readthrough import (
    k_gff_readthrough_input_lines,
    readthrough_equal_transcript_lines,
)
from .streams.records import (
    read_first_int,
    read_lines,
    write_lines,
)
from .streams.splice import (
    filter_tlf_by_dynamic_splice_score_lines,
    filter_tlf_by_splice_score_lines,
    filter_unused_by_splice_score_lines,
    junction_bed_from_tlf_lines,
    reliable_transcript_protein_lines,
)
from .streams.transcripts import (
    filter_annotated_by_ids_lines,
    filter_stringtie_tpm_lines,
    junction_protein_id_lines,
    multi_tissue_merge_gtf_lines,
    single_tissue_merge_gtf_lines,
    write_tissue_support,
)


def main(
    argv: list[str] | None = None, stdin: TextIO | None = None, stdout: TextIO | None = None
) -> None:
    parser = argparse.ArgumentParser(
        description="OrionGeno evidence helpers for inline workflow filters"
    )
    sub = parser.add_subparsers(dest="command", required=True)
    p = sub.add_parser("auto-max-intron")
    p.add_argument("ploidy")
    p = sub.add_parser("kmer-value")
    p.add_argument("genome")
    sub.add_parser("filter-alt-est-sam")
    sub.add_parser("duplicate-alt-est-sam")
    single = sub.add_parser("single-tissue-merge-gtf")
    p = sub.add_parser("multi-tissue-merge-gtf")
    p.add_argument("samples")
    p.add_argument("num_tissues", type=int)
    p.add_argument("--global-only", action="store_true", help="Use only the global and TPM filters")
    for command in (single, p):
        command.add_argument("--tissue-labels", type=json.loads, default=(),
                             help="JSON array of tissue labels in gffcompare query order")
        command.add_argument("--tissue-support-out", default="", help="Filtered RNA structures and library indices")
    sub.add_parser("ensure-gff-strand")
    sub.add_parser("external-cds-parent-features")
    sub.add_parser("external-transcripts-to-genes")
    sub.add_parser("reverse-single-exon-tlf")
    sub.add_parser("compatible-single-exon-ids")
    sub.add_parser("extract-misoriented-ids")
    p = sub.add_parser("apply-misoriented-orientations")
    p.add_argument("misoriented")
    p.add_argument("merged_gtf")
    sub.add_parser("k-gff-to-cds-gff")
    sub.add_parser("k-std-locus-input")
    p = sub.add_parser("junction-bed")
    p.add_argument("mode", choices=["training", "gene", "cds"])
    p.add_argument("--numbered", action="store_true")
    p.add_argument("--name", default="JUNC")
    sub.add_parser("reliable-transcripts-proteins")
    sub.add_parser("readthrough-equal-transcripts")
    p = sub.add_parser("filter-tlf-by-splice-scores")
    p.add_argument("num_introns")
    p.add_argument("scores")
    p.add_argument("reliable")
    p.add_argument("junction_threshold", type=float)
    p = sub.add_parser("filter-tlf-by-dynamic-splice-scores")
    p.add_argument("num_introns")
    p.add_argument("scores")
    p.add_argument("reliable")
    p.add_argument("threshold_output")
    p.add_argument("--fallback-threshold", type=float, default=EVIDENCE_DEFAULTS["wam_fallback_threshold"])
    p = sub.add_parser("filter-annotated-by-ids")
    p.add_argument("ids")
    sub.add_parser("k-gff-readthrough-input")
    p = sub.add_parser("feature-type")
    p.add_argument("old")
    p.add_argument("new")
    p = sub.add_parser("filter-unused-by-splice-scores")
    p.add_argument("num_introns")
    p.add_argument("scores")
    p.add_argument("junction_threshold", type=float)
    sub.add_parser("junction-protein-ids")
    sub.add_parser("gff3-gene-ids")
    p = sub.add_parser("set-feature-source")
    p.add_argument("source")
    p = sub.add_parser("fixed-cds-from-bed")
    p.add_argument("blastp")
    sub.add_parser("names-from-gtf")
    sub.add_parser("single-copy-transcript-ids")
    p = sub.add_parser("pseudogene-candidates")
    p.add_argument("--min-identity", type=float, default=80.0)
    p.add_argument("--min-query-coverage", type=float, default=0.8)
    p = sub.add_parser("label-pseudogenes")
    p.add_argument("gff")
    p.add_argument("--defects", required=True, help="Audited pseudogene defects TSV; homology alone cannot label genes.")
    p.add_argument("--min-identity", type=float, default=80.0)
    p.add_argument("--min-query-coverage", type=float, default=0.8)
    sub.add_parser("trna-to-gff")
    p = sub.add_parser("filter-by-contigs")
    p.add_argument("contigs")
    p = sub.add_parser("sam-read-ids-for-contigs")
    p.add_argument("contigs")
    p = sub.add_parser("filter-stringtie-tpm")
    p.add_argument("min_tpm", type=float)
    sub.add_parser("cds-as-exons")
    sub.add_parser("protein-coding-transcript-ids")
    sub.add_parser("transcript-cds-groups")
    sub.add_parser("exact-cds-representative-ids")
    p = sub.add_parser("matched-reference")
    p.add_argument("reference_table", type=Path)
    p.add_argument("--reference-groups", type=Path)
    p.add_argument("--query-groups", type=Path)
    p = sub.add_parser("matched-query")
    p.add_argument("query_table", type=Path)
    p.add_argument("--query-groups", type=Path)
    args = parser.parse_args(argv)
    input_handle = sys.stdin if stdin is None else stdin
    output_handle = sys.stdout if stdout is None else stdout

    if args.command == "auto-max-intron":
        output_handle.write(auto_max_intron_text(input_handle, args.ploidy))
    elif args.command == "kmer-value":
        output_handle.write(kmer_value_for_file(args.genome))
    elif args.command == "filter-alt-est-sam":
        write_lines(filter_alt_est_sam_lines(input_handle), output_handle)
    elif args.command == "duplicate-alt-est-sam":
        write_lines(duplicate_alt_est_sam_lines(input_handle), output_handle)
    elif args.command == "single-tissue-merge-gtf":
        lines = single_tissue_merge_gtf_lines(input_handle)
        if args.tissue_support_out:
            write_tissue_support(args.tissue_support_out, lines, args.tissue_labels)
        write_lines(lines, output_handle)
    elif args.command == "multi-tissue-merge-gtf":
        with open(args.samples, encoding="utf-8") as samples:
            write_lines(
                multi_tissue_merge_gtf_lines(input_handle, samples, args.num_tissues, args.tissue_labels,
                                             global_only=args.global_only, support_path=args.tissue_support_out),
                output_handle,
            )
    elif args.command == "ensure-gff-strand":
        write_lines(ensure_gff_strand_lines(input_handle), output_handle)
    elif args.command == "external-cds-parent-features":
        write_lines(external_cds_parent_feature_lines(input_handle), output_handle)
    elif args.command == "external-transcripts-to-genes":
        write_lines(external_transcripts_to_genes_lines(input_handle), output_handle)
    elif args.command == "reverse-single-exon-tlf":
        write_lines(reverse_single_exon_tlf_lines(input_handle), output_handle)
    elif args.command == "compatible-single-exon-ids":
        write_lines(compatible_single_exon_id_lines(input_handle), output_handle)
    elif args.command == "extract-misoriented-ids":
        write_lines(extract_misoriented_id_lines(input_handle), output_handle)
    elif args.command == "apply-misoriented-orientations":
        write_lines(
            apply_misoriented_orientation_lines(
                input_handle, read_lines(args.misoriented), read_lines(args.merged_gtf)
            ),
            output_handle,
        )
    elif args.command == "k-gff-to-cds-gff":
        write_lines(k_gff_to_cds_gff_lines(input_handle), output_handle)
    elif args.command == "k-std-locus-input":
        write_lines(k_std_locus_input_lines(input_handle), output_handle)
    elif args.command == "junction-bed":
        write_lines(
            junction_bed_from_tlf_lines(input_handle, args.mode, args.numbered, args.name),
            output_handle,
        )
    elif args.command == "reliable-transcripts-proteins":
        write_lines(reliable_transcript_protein_lines(input_handle), output_handle)
    elif args.command == "readthrough-equal-transcripts":
        write_lines(readthrough_equal_transcript_lines(input_handle), output_handle)
    elif args.command == "filter-tlf-by-splice-scores":
        write_lines(
            filter_tlf_by_splice_score_lines(
                input_handle,
                read_lines(args.scores),
                read_lines(args.reliable),
                read_first_int(args.num_introns),
                args.junction_threshold,
            ),
            output_handle,
        )
    elif args.command == "filter-tlf-by-dynamic-splice-scores":
        filtered, threshold = filter_tlf_by_dynamic_splice_score_lines(
            input_handle,
            read_lines(args.scores),
            read_lines(args.reliable),
            read_first_int(args.num_introns),
            args.fallback_threshold,
        )
        Path(args.threshold_output).write_text(f"{threshold:.15g}\n", encoding="utf-8")
        write_lines(filtered, output_handle)
    elif args.command == "filter-annotated-by-ids":
        write_lines(
            filter_annotated_by_ids_lines(input_handle, read_lines(args.ids)), output_handle
        )
    elif args.command == "k-gff-readthrough-input":
        write_lines(k_gff_readthrough_input_lines(input_handle), output_handle)
    elif args.command == "feature-type":
        write_lines(feature_type_lines(input_handle, args.old, args.new), output_handle)
    elif args.command == "filter-unused-by-splice-scores":
        write_lines(
            filter_unused_by_splice_score_lines(
                input_handle,
                read_lines(args.scores),
                read_first_int(args.num_introns),
                args.junction_threshold,
            ),
            output_handle,
        )
    elif args.command == "junction-protein-ids":
        write_lines(junction_protein_id_lines(input_handle), output_handle)
    elif args.command == "gff3-gene-ids":
        write_lines(gff3_gene_id_lines(input_handle), output_handle)
    elif args.command == "set-feature-source":
        write_lines(set_feature_source_lines(input_handle, args.source), output_handle)
    elif args.command == "fixed-cds-from-bed":
        write_lines(fixed_cds_from_bed_lines(input_handle, read_lines(args.blastp)), output_handle)
    elif args.command == "names-from-gtf":
        write_lines(names_from_gtf_lines(input_handle), output_handle)
    elif args.command == "single-copy-transcript-ids":
        write_lines(single_copy_transcript_id_lines(input_handle), output_handle)
    elif args.command == "pseudogene-candidates":
        write_lines(pseudogene_candidate_lines(input_handle, min_identity=args.min_identity,
            min_query_coverage=args.min_query_coverage), output_handle)
    elif args.command == "label-pseudogenes":
        parser.error("label-pseudogenes is retired. Use python -m oriongeno.pseudogene_discovery with pre-label models.")
    elif args.command == "trna-to-gff":
        write_lines(trna_to_gff_lines(input_handle), output_handle)
    elif args.command == "filter-by-contigs":
        write_lines(filter_by_contig_lines(input_handle, read_lines(args.contigs)), output_handle)
    elif args.command == "sam-read-ids-for-contigs":
        write_lines(
            sam_read_ids_for_contig_lines(input_handle, read_lines(args.contigs)), output_handle
        )
    elif args.command == "filter-stringtie-tpm":
        write_lines(filter_stringtie_tpm_lines(input_handle, args.min_tpm), output_handle)
    elif args.command == "cds-as-exons":
        write_lines(cds_as_exon_lines(input_handle), output_handle)
    elif args.command == "protein-coding-transcript-ids":
        write_lines(protein_coding_transcript_id_lines(input_handle), output_handle)
    elif args.command == "transcript-cds-groups":
        write_lines(transcript_cds_group_lines(input_handle), output_handle)
    elif args.command == "exact-cds-representative-ids":
        write_lines(exact_cds_representative_id_lines(input_handle), output_handle)
    elif args.command == "matched-reference":
        write_lines(
            matched_reference_lines(
                input_handle,
                args.reference_table,
                args.reference_groups,
                args.query_groups,
            ),
            output_handle,
        )
    elif args.command == "matched-query":
        write_lines(
            matched_query_lines(input_handle, args.query_table, args.query_groups),
            output_handle,
        )


if __name__ == "__main__":
    main()
