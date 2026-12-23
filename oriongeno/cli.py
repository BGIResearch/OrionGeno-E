"""OrionGeno command-line entry point."""

from __future__ import annotations

import logging
import sys

from . import __version__

_PREDICTION_COMMANDS = {"predict", "prediction"}
_COMMAND_ALIASES = {
    "multi",
    "evidence-merge",
    "merge-evidence",
    "evidence-export",
    "export-evidence",
    "evidence",
    "external-evidence",
    "dropped-transcripts",
    "project-train",
    "project-update",
    "tissue-annotate",
    "rna-search",
    "rna-download",
    "protein-search",
    "protein-download",
}


def _unknown_command_error(command: str) -> SystemExit:
    commands = ", ".join(sorted(_COMMAND_ALIASES | _PREDICTION_COMMANDS))
    return SystemExit(
        f"Unknown OrionGeno command: {command}. "
        f"Known commands: {commands}. "
        "Use no command or 'predict' for single-genome prediction."
    )


def main(argv: list[str] | None = None) -> None:
    args = sys.argv[1:] if argv is None else list(argv)
    if args in (["--version"], ["-V"]):
        print(__version__)
        return

    logging.basicConfig(level=logging.INFO, format="%(asctime)s - %(message)s")
    if args and args[0] in {"protein-search", "protein-download"}:
        from .evidence_tools.protein_plan import main as protein_main

        protein_main(args)
        return
    if args and args[0] in {"rna-search", "rna-download"}:
        from .evidence_tools.rna_search import main as rna_main

        rna_main(args)
        return
    if args and args[0] == "tissue-annotate":
        from .tissue_annotation import main as tissue_main

        tissue_main(args[1:])
        return
    if args and args[0] in {"project-train", "project-update"}:
        from .project_training.cli import main as project_main

        project_main(args)
        return
    if args and args[0] in _PREDICTION_COMMANDS:
        from . import prediction_runner

        parser = prediction_runner.build_predict_parser()
        prediction_runner.run_prediction(parser.parse_args(args[1:]))
        return
    if args and args[0] == "multi":
        from .multi_predict import build_multi_parser, run_multi_prediction

        parser = build_multi_parser()
        run_multi_prediction(parser.parse_args(args[1:]))
        return
    if args and args[0] in {"evidence-merge", "merge-evidence"}:
        from .merge.cli import build_evidence_merge_parser, run_evidence_merge

        parser = build_evidence_merge_parser()
        run_evidence_merge(parser.parse_args(args[1:]))
        return
    if args and args[0] in {"evidence-export", "export-evidence"}:
        from .evidence_export import build_evidence_export_parser, run_evidence_export

        parser = build_evidence_export_parser()
        run_evidence_export(parser.parse_args(args[1:]))
        return
    if args and args[0] in {"evidence", "external-evidence"}:
        from .evidence_runner import build_evidence_parser, run_evidence

        parser = build_evidence_parser()
        run_evidence(parser.parse_args(args[1:]))
        return
    if args and args[0] == "dropped-transcripts":
        from .dropped_transcripts import (
            build_dropped_transcripts_parser,
            run_dropped_transcripts_export,
        )

        parser = build_dropped_transcripts_parser()
        run_dropped_transcripts_export(parser.parse_args(args[1:]))
        return
    if args and not args[0].startswith("-"):
        raise _unknown_command_error(args[0])

    from . import prediction_runner

    parser = prediction_runner.build_predict_parser()
    prediction_runner.run_prediction(parser.parse_args(args))


if __name__ == "__main__":
    main()
