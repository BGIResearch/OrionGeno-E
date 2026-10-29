"""Small fitted bundles for testing the public learned-merge boundary."""

import csv
import json
import math
import pickle
from dataclasses import replace
from pathlib import Path

import numpy as np
from sklearn.ensemble import HistGradientBoostingClassifier
from sklearn.isotonic import IsotonicRegression
from sklearn.linear_model import LogisticRegression
from threadpoolctl import threadpool_limits

from oriongeno.merge.annotation import read_annotation
from oriongeno.merge.evidence import build_decision_evidence_index, source_records_by_signature, source_support_by_signature
from oriongeno.merge.learned_schema import FEATURE_COLUMNS
from oriongeno.merge.models import SourceAnnotation
from oriongeno.merge.provenance import _sha256_file
from oriongeno.merge.scoring import decision_metrics_for_ref
from oriongeno.merge.selection_coding import collect_transcript_refs
from oriongeno.merge.transcripts import transcript_intron_signature, transcript_orf_signature


def make_learned_request(request, *, mode="Linear", probability=0.8, threshold=0.5):
    directory = Path(request.outputs.output_path).parent
    directory.mkdir(parents=True, exist_ok=True)
    inputs = request.inputs
    sources = [
        SourceAnnotation("oriongeno", "OrionGeno", "OrionGeno", read_annotation(inputs.oriongeno_path)),
        SourceAnnotation("evidence", "Evidence", "Evidence", read_annotation(inputs.evidence_path), role="candidate", order=1),
    ]
    refs = collect_transcript_refs(sources)
    evidence = build_decision_evidence_index(
        rna_transcripts=inputs.rna_transcripts, rna_junction_stats=inputs.rna_junction_stats,
        protein_alignments=inputs.protein_alignments, splice_qc_scores=inputs.splice_qc_scores_path,
    )
    rows = []
    for ref in refs:
        if ref.source.key != "oriongeno" or not ref.transcript.cds_segments:
            continue
        metrics = decision_metrics_for_ref(
            ref, source_cds_support=source_support_by_signature(refs, transcript_orf_signature),
            source_cds_records=source_records_by_signature(refs, transcript_orf_signature),
            source_intron_support=source_support_by_signature(refs, transcript_intron_signature),
            source_labels={s.key: s.label for s in sources}, evidence=evidence,
            gating=request.policy.decision_gating,
        )
        row = dict.fromkeys(FEATURE_COLUMNS, 0.0)
        row.update(
            transcript_id=ref.transcript.transcript_id,
            log_cds_nt=math.log1p(sum(end-start+1 for _, _, start, end in ref.transcript.cds_segments)),
            single_exon=float(len(set(ref.transcript.exon_segments or ref.transcript.cds_segments)) == 1),
            original_decision_score=round(float(metrics["decision_score"]), 3),
            rna_structure_category={"none": 0, "span": 1, "partial_splice": 2, "complete_splice": 3}[metrics["rna_support_level"]],
            protein_structure_category={"none": 0, "partial_intron": 1, "exact_cds": 2}[metrics["protein_support_level"]],
        )
        rows.append(row)
    features = directory / "features.tsv"
    with features.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=["transcript_id", *FEATURE_COLUMNS], delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)
    manifest = directory / "completion.json"
    dependency_paths = [inputs.oriongeno_path, inputs.evidence_path]
    dependency_paths.extend(path for path in (
        inputs.coding_qc_genome_path, inputs.splice_qc_scores_path,
    ) if path)
    for specs in (inputs.rna_transcripts, inputs.protein_alignments,
                  inputs.trusted_annotations, inputs.candidate_annotations,
                  inputs.utr_annotations):
        dependency_paths.extend(spec.path for spec in specs)
    manifest.write_text(json.dumps({
        "rows": len(rows), "reference_labels_read": False,
        "features_sha256": _sha256_file(features),
        "inputs": {str(path): _sha256_file(path) for path in dependency_paths},
    }))
    with threadpool_limits(limits=1):
        x = np.zeros((20, len(FEATURE_COLUMNS)))
        y = np.array([0, 1] * 10)
        model = (LogisticRegression() if mode == "Linear" else
                 HistGradientBoostingClassifier(max_iter=2, min_samples_leaf=2)).fit(x, y)
        calibrator = IsotonicRegression(out_of_bounds="clip").fit([0, 1], [probability, probability])
    model_path = directory / "model.pkl"
    with model_path.open("wb") as handle:
        pickle.dump({"model": model, "calibrator": calibrator, "threshold": threshold,
                     "feature_columns": list(FEATURE_COLUMNS)}, handle)
    return replace(request, inputs=replace(inputs, merge_model_path=model_path, merge_features_path=features),
                   policy=replace(request.policy, mode=mode))
