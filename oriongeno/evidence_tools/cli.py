"""Command dispatcher for OrionGeno external-evidence helper tools."""

from __future__ import annotations

import sys
from collections.abc import Callable


def _run_main(module_name: str, argv: list[str]) -> None:
    module = __import__(f"oriongeno.evidence_tools.{module_name}", fromlist=["main"])
    module.main(argv)


def _run_no_argv_main(module_name: str, argv: list[str]) -> None:
    sys.argv = [module_name, *argv]
    module = __import__(f"oriongeno.evidence_tools.{module_name}", fromlist=["main"])
    module.main()


def _run_functional_annotation_gff(argv: list[str]) -> None:
    from .functional_annotation import gff_main

    gff_main(argv)


def _run_functional_annotation_fasta(argv: list[str]) -> None:
    from .functional_annotation import fasta_main

    fasta_main(argv)


def _run_orf_long(argv: list[str]) -> None:
    from .orf_predictor import main

    main(["long-orfs", *argv])


def _run_orf_predict(argv: list[str]) -> None:
    from .orf_predictor import main

    main(["predict", *argv])


def _run_evidence_inline(argv: list[str]) -> None:
    from .evidence_inline import main

    main(argv)


def _run_fasta_tool(argv: list[str]) -> None:
    from .fasta_tool import main

    main(argv)


def _run_prediction_splice_qc(argv: list[str]) -> None:
    from .prediction_splice_qc import main

    main(argv)


def _run_bam_preflight(argv: list[str]) -> None:
    from .bam_preflight import main

    main(argv)


def _run_junction_read_stats(argv: list[str]) -> None:
    from .junction_read_stats import main

    main(argv)


def _run_splice_training(argv: list[str]) -> None:
    from .splice_training import main

    main(argv)


def _run_snap_tools(argv: list[str]) -> None:
    from .snap_tools import main

    main(argv)


def _run_detect_readthrough_exons(argv: list[str]) -> None:
    from .readthrough_tools import detect_readthrough_exons_main

    detect_readthrough_exons_main(argv)


def _run_detect_readthroughs(argv: list[str]) -> None:
    from .readthrough_tools import detect_readthroughs_main

    sys.argv = ["detect_readthroughs", *argv]
    detect_readthroughs_main()


def _run_remove_readthrough_exons(argv: list[str]) -> None:
    from .readthrough_tools import remove_readthrough_exons_main

    sys.argv = ["remove_readthrough_exons", *argv]
    remove_readthrough_exons_main()


def _run_compute_junction_counts(argv):
    from .junction_tools import compute_junction_counts_main
    sys.argv = ["compute_junction_counts", *argv]
    compute_junction_counts_main()

def _run_compute_junction_scores(argv):
    from .junction_tools import compute_junction_scores_main
    sys.argv = ["compute_junction_scores", *argv]
    compute_junction_scores_main()

def _run_compute_junction_scores_bed(argv):
    from .junction_tools import compute_junction_scores_bed_main
    compute_junction_scores_bed_main(argv)

def _run_filter_junctions(argv):
    from .junction_tools import filter_junctions_main
    filter_junctions_main(argv)

def _run_fix_splice_junctions(argv):
    from .junction_tools import fix_splice_junctions_main
    sys.argv = ["fix_splice_junctions", *argv]
    fix_splice_junctions_main()

def _run_get_splice_sites(argv):
    from .junction_tools import get_splice_sites_main
    get_splice_sites_main(argv)


def _run_extract_utr_transcripts(argv):
    from .transcript_tools import extract_utr_transcripts_main
    sys.argv = ["extract_utr_transcripts", *argv]
    extract_utr_transcripts_main()

def _run_reassign_transcripts(argv):
    from .transcript_tools import reassign_transcripts_main
    reassign_transcripts_main(argv)

def _run_score_transcripts_with_hmms(argv):
    from .transcript_tools import score_transcripts_with_hmms_main
    sys.argv = ["score_transcripts_with_hmms", *argv]
    score_transcripts_with_hmms_main()


def _run_deduplicate_proteins(argv):
    from oriongeno.evidence_tools.protein_evidence.deduplication import deduplicate_proteins_main
    deduplicate_proteins_main(argv)

def _run_filter_unused_proteins(argv):
    from oriongeno.evidence_tools.protein_evidence.unused import filter_unused_proteins_main
    sys.argv = ["filter_unused_proteins", *argv]
    filter_unused_proteins_main()

def _run_combine_gene_protein_gff(argv):
    from oriongeno.evidence_tools.protein_evidence.combine import combine_gene_protein_gff_main
    sys.argv = ["combine_gene_protein_gff", *argv]
    combine_gene_protein_gff_main()

def _run_convert_miniprot_gff(argv):
    from oriongeno.evidence_tools.protein_evidence.miniprot import convert_miniprot_gff_main
    sys.argv = ["convert_miniprot_gff", *argv]
    convert_miniprot_gff_main()


def _run_add_cds_to_gff(argv):
    from .gff_annotation_tools import add_cds_to_gff_main
    sys.argv = ["add_cds_to_gff", *argv]
    add_cds_to_gff_main()

def _run_add_features(argv):
    from .gff_annotation_tools import add_features_main
    add_features_main(argv)

def _run_assign_class_code(argv):
    from .gff_annotation_tools import assign_class_code_main
    sys.argv = ["assign_class_code", *argv]
    assign_class_code_main()

def _run_filter_by_class_code(argv):
    from .gff_annotation_tools import filter_by_class_code_main
    filter_by_class_code_main(argv)

def _run_filter_by_local_abundance(argv):
    from .gff_annotation_tools import filter_by_local_abundance_main
    sys.argv = ["filter_by_local_abundance", *argv]
    filter_by_local_abundance_main()

def _run_fix_palign_splice_sites(argv):
    from .gff_annotation_tools import fix_palign_splice_sites_main
    fix_palign_splice_sites_main(argv)

def _run_fix_suspect_introns(argv):
    from .gff_annotation_tools import fix_suspect_introns_main
    sys.argv = ["fix_suspect_introns", *argv]
    fix_suspect_introns_main()

def _run_tbl_to_gff(argv):
    from .gff_annotation_tools import tbl_to_gff_main
    tbl_to_gff_main(argv)


def _command_map() -> dict[str, Callable[[list[str]], None]]:
    return {
        "add-cds-to-gff": _run_add_cds_to_gff,
        "add-features": _run_add_features,
        "assign-class-code": _run_assign_class_code,
        "bam-preflight": _run_bam_preflight,
        "check-cds": lambda argv: _run_no_argv_main("check_cds", argv),
        "combine-gene-protein-gff": _run_combine_gene_protein_gff,
        "compute-junction-counts": _run_compute_junction_counts,
        "compute-junction-scores": _run_compute_junction_scores,
        "compute-junction-scores-bed": _run_compute_junction_scores_bed,
        "convert-miniprot-gff": _run_convert_miniprot_gff,
        "deduplicate-proteins": _run_deduplicate_proteins,
        "detect-readthrough-exons": _run_detect_readthrough_exons,
        "detect-readthroughs": _run_detect_readthroughs,
        "evidence-inline": _run_evidence_inline,
        "splice-training": _run_splice_training,
        "extract-utr-transcripts": _run_extract_utr_transcripts,
        "fasta-tool": _run_fasta_tool,
        "filter-by-class-code": _run_filter_by_class_code,
        "filter-by-local-abundance": _run_filter_by_local_abundance,
        "filter-junctions": _run_filter_junctions,
        "filter-unused-proteins": _run_filter_unused_proteins,
        "fix-palign-splice-sites": _run_fix_palign_splice_sites,
        "fix-splice-junctions": _run_fix_splice_junctions,
        "fix-suspect-introns": _run_fix_suspect_introns,
        "get-splice-sites": _run_get_splice_sites,
        "junction-read-stats": _run_junction_read_stats,
        "functional-annotation-fasta": _run_functional_annotation_fasta,
        "functional-annotation-gff": _run_functional_annotation_gff,
        "orf-long": _run_orf_long,
        "orf-predict": _run_orf_predict,
        "prediction-splice-qc": _run_prediction_splice_qc,
        "reassign-transcripts": _run_reassign_transcripts,
        "remove-readthrough-exons": _run_remove_readthrough_exons,
        "rnaseq-manifest": lambda argv: _run_main("rnaseq_manifest", argv),
        "score-transcripts-with-hmms": _run_score_transcripts_with_hmms,
        "snap-tools": _run_snap_tools,
        "tbl-to-gff": _run_tbl_to_gff,
    }


def main(argv: list[str] | None = None) -> None:
    args = sys.argv[1:] if argv is None else list(argv)
    commands = _command_map()
    names = "\n  ".join(sorted(commands))
    usage = f"Usage: oriongeno evidence-helper COMMAND [ARGS...]\n\nCommands:\n  {names}"
    if args and args[0] in {"-h", "--help"}:
        print(usage)
        return
    if not args:
        raise SystemExit(usage)
    command, command_args = args[0], args[1:]
    try:
        runner = commands[command]
    except KeyError as exc:
        raise SystemExit(f"Unknown OrionGeno evidence helper command: {command}") from exc
    runner(command_args)


if __name__ == "__main__":
    main()
