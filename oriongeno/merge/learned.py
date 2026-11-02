"""Frozen, calibrated CDS selectors; prediction never reads reference labels.

Feature tables use the reference-free conditional-merge experiment schema. They
are explicit inputs, rather than silently running a different feature extractor
or substituting missing evidence with zero. Completion manifests bind the table
to its annotation, genome and evidence dependencies by content hash.
"""

from __future__ import annotations

import csv
import json
import math
import pickle
from pathlib import Path

from ..merge_modes import MERGE_MODE_LINEAR
from .provenance import _sha256_file
from .transcripts import transcript_orf_signature, transcript_ref_key
from .predictions import is_prediction_source, prediction_queries, query_registry


from .learned_schema import FEATURE_COLUMNS


def feature_manifest_path(inputs):
    return Path(inputs.merge_features_manifest_path) if inputs.merge_features_manifest_path else (
        Path(inputs.merge_features_path).parent / "completion.json"
    )


def read_feature_manifest(inputs):
    manifest_path = feature_manifest_path(inputs)
    with manifest_path.open(encoding="utf-8") as handle:
        manifest = json.load(handle)
    if not isinstance(manifest, dict) or manifest.get("reference_labels_read") is not False:
        raise ValueError("Merge features must have a reference-free completion manifest.")
    recorded = manifest.get("inputs")
    if not isinstance(recorded, dict) or not recorded or any(
        not isinstance(path, str) or not path or not isinstance(digest, str) or not digest
        for path, digest in recorded.items()
    ):
        raise ValueError("Merge features require input fingerprints in their completion manifest.")
    return manifest


def validate_feature_manifest(inputs):
    manifest = read_feature_manifest(inputs)
    if manifest.get("features_sha256") != _sha256_file(inputs.merge_features_path):
        raise ValueError("Merge feature table SHA-256 does not match its manifest.")
    recorded = manifest["inputs"]
    hashes = set(recorded.values())
    current = [
        ("current raw OrionGeno annotation", inputs.oriongeno_path),
        ("current raw Evidence annotation", inputs.evidence_path),
        ("current Coding-QC genome", inputs.coding_qc_genome_path),
        ("current splice-QC scores", inputs.splice_qc_scores_path),
    ]
    for label, specs in (
        ("RNA transcripts", inputs.rna_transcripts),
        ("protein alignments", inputs.protein_alignments),
        ("trusted annotation", inputs.trusted_annotations),
        ("candidate annotation", inputs.candidate_annotations),
        ("UTR annotation", inputs.utr_annotations),
    ):
        current.extend((f"current {label} {spec.label}", spec.path) for spec in (specs or ()))

    checked = {}

    def fingerprint(path):
        key = Path(path).resolve()
        if key not in checked:
            checked[key] = _sha256_file(path)
        return checked[key]

    verified = set()
    for label, path in current:
        if not path:
            continue
        try:
            digest = fingerprint(path)
        except OSError as exc:
            raise ValueError(f"Merge features cannot validate the {label}: {path}") from exc
        if digest not in hashes:
            raise ValueError(f"Merge features do not match the {label}; regenerate the features.")
        verified.add(digest)
    # Declared merge inputs may move without changing content. Other generation
    # dependencies (sample GTFs/junctions, search proteins and PWM) must still be
    # available at their recorded paths and match their fingerprints.
    for path, expected in recorded.items():
        if expected in verified:
            continue
        try:
            digest = fingerprint(path)
        except OSError as exc:
            raise ValueError(
                f"Merge features recorded input is unavailable: {path}; regenerate the features."
            ) from exc
        if digest != expected:
            raise ValueError(
                f"Merge features recorded input has changed: {path}; regenerate the features."
            )
    return manifest


class LearnedSelector:
    """One predictor per merge, with CDS representatives fixed before repairs."""

    def __init__(self, inputs, mode, sources, *, full=False):
        # Keep sklearn optional for Original. Loading an explicitly supplied model
        # is the only deserialization boundary; never download a model implicitly.
        try:
            import numpy as np
            from sklearn.ensemble import HistGradientBoostingClassifier
            from sklearn.isotonic import IsotonicRegression
            from sklearn.linear_model import LogisticRegression
            from sklearn.pipeline import Pipeline
            from threadpoolctl import threadpool_limits
        except ImportError as exc:
            raise ValueError(
                "Linear/Nonlinear require the merge dependency: pip install '.[merge]'."
            ) from exc

        manifest = validate_feature_manifest(inputs)
        if (manifest.get("candidate_processing", "rules") == "full") != full:
            raise ValueError("Merge feature candidate_processing differs from this run; regenerate features.")
        with open(inputs.merge_model_path, "rb") as handle:
            bundle = pickle.load(handle)
        if not isinstance(bundle, dict) or not {
            "model", "calibrator", "threshold", "feature_columns"
        } <= bundle.keys():
            raise ValueError("Merge model must contain model, calibrator, threshold and feature_columns.")
        model = bundle["model"]
        estimator = model.steps[-1][1] if isinstance(model, Pipeline) else model
        expected = LogisticRegression if mode == MERGE_MODE_LINEAR else HistGradientBoostingClassifier
        if not isinstance(estimator, expected):
            raise ValueError(f"{mode} requires a {expected.__name__} model, got {type(estimator).__name__}.")
        calibrator = bundle["calibrator"]
        if not isinstance(calibrator, IsotonicRegression):
            raise ValueError("Merge model requires its fitted isotonic calibrator.")
        self.threshold = float(bundle["threshold"])
        if not math.isfinite(self.threshold) or not 0 <= self.threshold <= 1:
            raise ValueError("Learned threshold must be a finite probability in [0, 1].")
        columns = list(bundle["feature_columns"])
        if len(columns) != len(FEATURE_COLUMNS) or set(columns) != set(FEATURE_COLUMNS):
            raise ValueError("Merge model does not use the complete evidence feature schema.")
        if list(model.classes_) != [0, 1]:
            raise ValueError("Merge model must classify strict CDS mismatch=0 / match=1.")
        with open(inputs.merge_features_path, encoding="utf-8", newline="") as handle:
            reader = csv.DictReader(handle, delimiter="\t")
            if (len(reader.fieldnames or []) != len(columns) + 1
                    or set(reader.fieldnames or []) != {"transcript_id", *columns}):
                raise ValueError("Merge feature table has missing, duplicate or unexpected columns.")
            rows = list(reader)
        self.features = {}
        for row in rows:
            tid = row["transcript_id"]
            if not tid or tid in self.features or None in row or None in row.values():
                raise ValueError(f"Invalid or duplicate merge feature row: {tid!r}.")
            values = {key: float(row[key]) if row[key] != "" else math.nan for key in columns}
            if any(math.isinf(value) for value in values.values()):
                raise ValueError(f"Infinite merge feature value for {tid}.")
            if any(not math.isfinite(values[key]) for key in (
                "log_cds_nt", "single_exon", "log_intron_count", "original_decision_score",
                "rna_structure_category", "protein_structure_category", "protein_has_hit", "rna_sample_count"
            )):
                raise ValueError(f"Missing mandatory merge features for {tid}.")
            self.features[tid] = values
        raw_models = sources[0].annotation.transcripts
        cds_models = {tid: m for tid, m in raw_models.items() if m.cds_segments}
        self.ref_queries = {(sources[0].key, tid): tid for tid in cds_models}
        self.splice_qc = {}
        if full:
            queries = prediction_queries(sources)
            if manifest.get("prediction_queries") != query_registry(queries):
                raise ValueError("Full prediction feature identities differ from the current sources; regenerate features.")
            cds_models = {query: model for query, (_, model) in queries.items()}
            self.ref_queries = {(source.key, model.transcript_id): query for query, (source, model) in queries.items()}
            self.splice_qc = manifest.get("prediction_splice_qc", {})
            if set(self.splice_qc) != set(queries) or any(not isinstance(row, dict) for row in self.splice_qc.values()):
                raise ValueError("Full prediction features require per-query splice-QC records.")
        if set(self.features) != set(cds_models) or manifest.get("rows") != len(rows):
            target = "prediction" if full else "OrionGeno"
            raise ValueError(f"Merge features must cover every raw {target} CDS transcript exactly once.")
        self.raw_signatures = {tid: transcript_orf_signature(m) for tid, m in cds_models.items()}
        self.evidence_signatures = {
            transcript_orf_signature(m) for m in sources[1].annotation.transcripts.values()
            if m.cds_segments
        }
        representatives = {}
        self.representatives = {}
        for tid, sig in self.raw_signatures.items():
            self.representatives[tid] = representatives.setdefault(sig, tid)
        tids = list(representatives.values())
        if tids:
            matrix = np.array([[self.features[tid][key] for key in columns] for tid in tids])
            # Small tabular inference must not claim all available CPU threads.
            with threadpool_limits(limits=1):
                probabilities = calibrator.predict(model.predict_proba(matrix)[:, 1])
            if not np.all(np.isfinite(probabilities)) or np.any((probabilities < 0) | (probabilities > 1)):
                raise ValueError("Merge model returned invalid calibrated probabilities.")
            self.probabilities = dict(zip(tids, map(float, probabilities)))
        else:
            self.probabilities = {}
        self.mode = mode
        self.metadata = {
            "method": mode, "estimator": type(estimator).__name__,
            "threshold": self.threshold, "calibrator": type(calibrator).__name__,
            "feature_columns": columns, "model_sha256": _sha256_file(inputs.merge_model_path),
            "features_sha256": manifest["features_sha256"],
            "scope": "Coding-valid unrepaired OrionGeno CDS absent from raw Evidence; shared structure handling and locus ranking remain fixed.",
            "reference_labels_read": False,
        }
        if full:
            self.metadata.update(
                candidate_processing="full", prediction_sources=[source.label for source in sources if source.prediction],
                scope="Coding-valid unrepaired prediction CDS absent from raw Evidence; shared CDS representatives across prediction sources.",
                model_training_scope=bundle.get("training_prediction_scope", "OrionGeno"),
            )

    def applies(self, ref, coding_result, repair):
        tid = self.ref_queries.get(transcript_ref_key(ref))
        return (
            is_prediction_source(ref.source)
            and tid in self.raw_signatures
            and self.raw_signatures[tid] not in self.evidence_signatures
            and coding_result is not None and coding_result.status == "pass"
            and repair is None
        )

    def admit(self, ref, metrics, selected):
        tid = self.ref_queries[transcript_ref_key(ref)]
        # These three predictors originate in the live evidence index. Reject an
        # obsolete cache instead of mixing evidence conditions or score policies.
        current = {
            "original_decision_score": round(float(metrics["decision_score"]), 3),
            "rna_structure_category": {"none": 0, "span": 1, "partial_splice": 2, "complete_splice": 3}[metrics["rna_support_level"]],
            "protein_structure_category": {"none": 0, "partial_intron": 1, "exact_cds": 2}[metrics["protein_support_level"]],
        }
        for key, value in current.items():
            if not math.isclose(self.features[tid][key], value, abs_tol=1e-9):
                raise ValueError(f"Merge feature {key} for {tid} disagrees with current evidence/policy.")
        representative = self.representatives[tid]
        probability = self.probabilities[representative]
        keep = probability >= self.threshold
        key = transcript_ref_key(ref)
        if keep:
            selected.add(key)
        else:
            selected.discard(key)
        metrics.update({
            "merge_method": self.mode, "learned_eligible": True,
            "learned_representative_id": representative,
            "learned_cds_probability": probability, "learned_threshold": self.threshold,
            "learned_admission": "select" if keep else "drop",
            "action": "select" if keep else "drop",
            "reason": self.mode.lower() + ("_cds_retained" if keep else "_cds_rejected"),
        })
