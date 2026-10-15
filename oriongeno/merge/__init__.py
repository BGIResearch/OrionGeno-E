"""Public API for merging prediction and evidence annotations.

Call ``merge_annotation_files(MergeRequest(inputs, outputs, policy))`` with
``MergeInputs``, ``MergeOutputs``, and optional ``AnnotationInputSpec`` sources. ``DecisionGating`` and ``OrionGenoCodingQc``
hold the scoring and coding policies; their defaults are defined in ``config``.
The function returns the existing summary mapping and writes the existing GFF,
decision, provenance, and run-manifest formats.

Shared annotation operations are public in ``annotation``, ``transcripts``,
``coding``, ``evidence``, and ``writer``. CLI parsing belongs to ``cli``.
"""

from .config import DecisionGating, MergePolicy, OrionGenoCodingQc
from .engine import merge_annotation_files
from .models import AnnotationInputSpec
from .request import MergeInputs, MergeOutputs, MergeRequest, StructureRuleRequest

__all__ = [
    "MergeInputs",
    "MergeOutputs",
    "MergePolicy",
    "MergeRequest",
    "StructureRuleRequest",
    "AnnotationInputSpec",
    "DecisionGating",
    "OrionGenoCodingQc",
    "merge_annotation_files",
]
