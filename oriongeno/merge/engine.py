"""Coordinate validated integration stages and artifact publication."""

import os
import shutil
import tempfile
from dataclasses import replace

from ..merge_modes import MERGE_MODE_ORIGINAL
from .annotation import open_text
from .integration import integrate_learned, integrate_structures
from .gff_attributes import compact_annotation
from .preparation import prepare_request
from .request import MergeRequest
from .run_artifacts import finalize_artifacts, initialize_summary, write_header


def merge_annotation_files(request: MergeRequest) -> dict[str, object]:
    """Integrate annotations from a typed request and return the run summary."""
    request, coding_qc_genome = prepare_request(request)
    summary = initialize_summary(request)
    integrate = (
        integrate_structures
        if request.policy.mode == MERGE_MODE_ORIGINAL
        else integrate_learned
    )
    output_path = os.fspath(request.outputs.output_path)
    directories = []
    staged_paths = {}
    staged_outputs = {}
    cleanup = True
    try:
        for name, path in vars(request.outputs).items():
            if not path:
                continue
            destination = os.fspath(path)
            if os.path.lexists(destination) and not (
                os.path.isfile(destination) or os.path.islink(destination)
            ):
                raise ValueError(f"Merge output must be a regular file: {destination}")
            parent = os.path.dirname(os.path.abspath(destination))
            os.makedirs(parent, exist_ok=True)
            directory = tempfile.mkdtemp(prefix=".merge-", dir=parent)
            directories.append(directory)
            staged = os.path.join(directory, "new.gz" if destination.endswith(".gz") else "new")
            staged_paths[destination] = staged
            staged_outputs[name] = staged
        staged_request = replace(request, outputs=replace(request.outputs, **staged_outputs))
        with open_text(staged_paths[output_path], "wt") as output_handle:
            write_header(output_handle)
            source_stats, provenance_rows = integrate(staged_request, output_handle, summary, coding_qc_genome)
        summary["gff_attributes"] = compact_annotation(
            staged_paths[output_path], staged_request.outputs.attributes_tsv_path,
        )
        if summary.get("decision_summary"):
            summary["decision_summary"] = os.fspath(request.outputs.decision_summary_path)
        summary = finalize_artifacts(request, summary, source_stats, provenance_rows,
                                     artifact_paths=staged_paths)
        manifest = os.fspath(request.outputs.run_manifest_path)
        destinations = [path for path in staged_paths if path != manifest]
        backups = {}
        cleanup = False
        try:
            # Hide the old completion marker first; publish the new marker last.
            for destination in [manifest, *destinations]:
                if os.path.lexists(destination):
                    backup = os.path.join(os.path.dirname(staged_paths[destination]), "previous")
                    backups[destination] = backup
                    os.replace(destination, backup)
            for destination in [*destinations, manifest]:
                os.replace(staged_paths[destination], destination)
        except BaseException:
            # Preserve recovery files if restoring the previous bundle also fails.
            for destination, staged in staged_paths.items():
                if not os.path.exists(staged) and os.path.lexists(destination):
                    os.unlink(destination)
            for destination, backup in reversed(backups.items()):
                if os.path.lexists(backup):
                    os.replace(backup, destination)
            cleanup = True
            raise
        cleanup = True
        return summary
    finally:
        if cleanup:
            for directory in directories:
                shutil.rmtree(directory)
