"""Command-line adapter for the public annotation merge API."""

from __future__ import annotations

import argparse
import logging
from pathlib import Path

from oriongeno.merge.config import MergePolicy
from oriongeno.merge.request import MergeInputs, MergeOutputs, MergeRequest

from ..merge_modes import MERGE_MODE_ORIGINAL, MERGE_MODES, normalize_merge_mode
from .annotation import (
    parse_annotation_cli_spec,
)
from .config import (
    coding_qc_from_namespace,
    decision_gating_from_namespace,
)
from .constants import (
    SOURCE_ROLE_CANDIDATE,
    SOURCE_ROLE_TRUSTED,
    SOURCE_ROLE_UTR,
)
from .engine import (
    merge_annotation_files,
)
from .options import add_policy_arguments


def _parse_merge_mode(value: str) -> str:
    try:
        return normalize_merge_mode(value)
    except ValueError as exc:
        raise argparse.ArgumentTypeError(str(exc)) from exc


def build_evidence_merge_parser(prog: str = "main.py evidence-merge") -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog=prog,
        description=(
            "Merge OrionGeno prediction GFF/GTF with external evidence annotations. "
            "Original (default) retains structures and applies same-CDS UTR replacement. "
            "Linear and Nonlinear select eligible prediction CDS candidates using a fitted "
            "logistic regression or gradient boosting model and matched feature table."
        ),
    )
    parser.add_argument("--oriongeno", required=True, help="OrionGeno gene GFF path.")
    parser.add_argument("--evidence", required=True, help="External evidence GFF path.")
    parser.add_argument("--output", required=True, help="Merged GFF output path.")
    parser.add_argument("--summary", default="", help="Optional merge summary JSON path.")
    parser.add_argument(
        "--mode",
        type=_parse_merge_mode,
        choices=sorted(MERGE_MODES),
        default=MERGE_MODE_ORIGINAL,
        help="Merge mode. Default: Original.",
    )
    parser.add_argument(
        "--trusted-annotation",
        action="append",
        default=[],
        metavar="LABEL=PATH",
        help=(
            "Additional trusted GFF/GTF annotation. Can be repeated. Requires --mode Linear or Nonlinear."
        ),
    )
    parser.add_argument(
        "--candidate-annotation",
        action="append",
        default=[],
        metavar="LABEL=PATH",
        help=(
            "Candidate GFF/GTF annotation for agreement rescue or optional full prediction processing. Can be repeated. "
            "Requires --mode Linear or Nonlinear."
        ),
    )
    parser.add_argument(
        "--utr-annotation",
        action="append",
        default=[],
        metavar="LABEL=PATH",
        help=(
            "Transcript GFF/GTF used only for same-CDS UTR decoration. Can be repeated. "
            "Requires --mode Linear or Nonlinear."
        ),
    )
    parser.add_argument(
        "--rna-transcripts",
        action="append",
        default=[],
        metavar="LABEL=PATH",
        help="RNA transcript GTF/GFF evidence for Linear or Nonlinear. Can be repeated.",
    )
    parser.add_argument(
        "--protein-alignments",
        action="append",
        default=[],
        metavar="LABEL=PATH",
        help="Protein alignment GFF evidence for Linear or Nonlinear. Can be repeated.",
    )
    parser.add_argument(
        "--rna-junction-stats",
        action="append",
        default=[],
        metavar="LABEL=PATH",
        help=(
            "Standardized read-level junction stats TSV for decision artifacts. "
            "Can be repeated; does not change the production rule score."
        ),
    )
    parser.add_argument(
        "--splice-qc-scores",
        default="",
        help="OrionGeno splice QC score TSV for Linear or Nonlinear.",
    )
    parser.add_argument(
        "--decision-summary",
        default="",
        help="Learned-mode transcript scoring and selection TSV path.",
    )
    parser.add_argument(
        "--provenance-tsv",
        default="",
        help=(
            "Transcript-to-evidence provenance TSV path. Defaults to "
            "<output>.provenance.tsv and is produced in all merge modes."
        ),
    )
    parser.add_argument(
        "--run-manifest",
        default="",
        help=("SHA-256 run manifest JSON path. Defaults to <output>.run_manifest.json."),
    )
    parser.add_argument(
        "--manifest-input",
        action="append",
        default=[],
        metavar="LABEL=PATH",
        help=(
            "Additional run-context file to fingerprint, such as the genome or "
            "resolved workflow config. Can be repeated."
        ),
    )
    parser.add_argument(
        "--genome",
        default="",
        help="Optional assembly FASTA for Original annotation coordinate checks.",
    )
    parser.add_argument(
        "--coding-qc-genome",
        default="",
        help="Genome FASTA used to validate annotation coordinates and prediction CDS integrity in Linear/Nonlinear.",
    )
    parser.add_argument("--tissue-support", default="",
                        help="Filtered RNA structures and library indices from the workflow transcript merge.")
    add_policy_arguments(parser)
    parser.add_argument("--merge-model", default="", help="Fitted model.pkl for Linear or Nonlinear.")
    parser.add_argument("--merge-features", default="", help="Reference-free complete-evidence features.tsv matching all declared annotations and evidence.")
    parser.add_argument("--merge-features-manifest", default="", help="Feature manifest; defaults to completion.json beside the feature table.")
    parser.add_argument("--quiet", action="store_true", help="Suppress merge summary logging.")
    return parser


def run_evidence_merge(args: argparse.Namespace) -> dict[str, object]:
    trusted_annotations = [
        parse_annotation_cli_spec(value, role=SOURCE_ROLE_TRUSTED, index=index)
        for index, value in enumerate(args.trusted_annotation, start=1)
    ]
    candidate_annotations = [
        parse_annotation_cli_spec(value, role=SOURCE_ROLE_CANDIDATE, index=index)
        for index, value in enumerate(args.candidate_annotation, start=1)
    ]
    utr_annotations = [
        parse_annotation_cli_spec(value, role=SOURCE_ROLE_UTR, index=index)
        for index, value in enumerate(args.utr_annotation, start=1)
    ]
    rna_transcripts = [
        parse_annotation_cli_spec(value, role=SOURCE_ROLE_CANDIDATE, index=index)
        for index, value in enumerate(args.rna_transcripts, start=1)
    ]
    rna_junction_stats = [
        parse_annotation_cli_spec(value, role=SOURCE_ROLE_CANDIDATE, index=index)
        for index, value in enumerate(args.rna_junction_stats, start=1)
    ]
    protein_alignments = [
        parse_annotation_cli_spec(value, role=SOURCE_ROLE_CANDIDATE, index=index)
        for index, value in enumerate(args.protein_alignments, start=1)
    ]
    manifest_inputs = [
        parse_annotation_cli_spec(value, role=SOURCE_ROLE_CANDIDATE, index=index)
        for index, value in enumerate(args.manifest_input, start=1)
    ]
    summary = merge_annotation_files(
        MergeRequest(
            MergeInputs(
                oriongeno_path=args.oriongeno,
                evidence_path=args.evidence,
                trusted_annotations=trusted_annotations,
                candidate_annotations=candidate_annotations,
                utr_annotations=utr_annotations,
                rna_transcripts=rna_transcripts,
                rna_junction_stats=rna_junction_stats,
                protein_alignments=protein_alignments,
                splice_qc_scores_path=args.splice_qc_scores or None,
                manifest_inputs=manifest_inputs,
                coding_qc_genome_path=args.coding_qc_genome or None,
                merge_model_path=args.merge_model or None,
                merge_features_path=args.merge_features or None,
                merge_features_manifest_path=args.merge_features_manifest or None,
                reference_genome_path=args.genome or None,
                tissue_support_path=args.tissue_support or None,
            ),
            MergeOutputs(
                output_path=args.output,
                summary_path=args.summary or None,
                decision_summary_path=args.decision_summary or None,
                provenance_tsv_path=args.provenance_tsv or None,
                run_manifest_path=args.run_manifest or None,
            ),
            MergePolicy(
                mode=args.mode,
                candidate_min_support_sources=args.candidate_min_support_sources,
                decision_min_score=args.decision_min_score,
                decision_gating=decision_gating_from_namespace(args),
                oriongeno_coding_qc=coding_qc_from_namespace(args),
                candidate_processing=args.candidate_processing,
            ),
        )
    )
    if not args.quiet:
        logging.info(
            "Merged %s records into %s.",
            summary["records"],
            Path(args.output).resolve(),
        )
    return summary
