"""Coordinate validated integration stages and artifact publication."""

import os
import tempfile

from ..merge_modes import MERGE_MODE_ORIGINAL
from .annotation import open_text
from .integration import integrate_learned, integrate_structures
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
    # Invalid models/features must not truncate a previous successful annotation.
    output_path = os.fspath(request.outputs.output_path)
    suffix = ".gff.gz" if output_path.endswith(".gz") else ".gff"
    fd, staged = tempfile.mkstemp(prefix=".merge-", suffix=suffix,
                                  dir=os.path.dirname(os.path.abspath(output_path)))
    os.close(fd)
    try:
        with open_text(staged, "wt") as output_handle:
            write_header(output_handle)
            source_stats, provenance_rows = integrate(request, output_handle, summary, coding_qc_genome)
        os.replace(staged, output_path)
    finally:
        if os.path.exists(staged):
            os.unlink(staged)
    return finalize_artifacts(request, summary, source_stats, provenance_rows)
