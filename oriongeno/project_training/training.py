"""Grouped, calibrated fitting and portable model export; no inference changes."""

from __future__ import annotations

import csv
import hashlib
import json
import pickle
from collections import Counter

from ..merge.learned_schema import FEATURE_COLUMNS


def assign_splits(rows, seed, previous_links=None):
    """Keep genes, identical reference proteins and identical candidate CDS together.

    Updates keep all previously assigned links in their original partitions. A new
    connection across old partitions is an error, rather than validation leakage.
    """
    previous_links = previous_links or {}
    parents = {}

    def root(key):
        parents.setdefault(key, key)
        while parents[key] != key:
            parents[key] = parents[parents[key]]
            key = parents[key]
        return key

    usable = [row for row in rows if row["label"] is not None]
    for row in usable:
        keys = row["links"]
        for key in keys[1:]:
            left, right = root(keys[0]), root(key)
            parents[max(left, right)] = min(left, right)
    components = {}
    for key in list(parents):
        components.setdefault(root(key), set()).add(key)
    for row in usable:
        row["group"] = root(row["links"][0])
    frozen = {}
    for group, links in components.items():
        choices = {previous_links[link] for link in links if link in previous_links}
        if len(choices) > 1:
            raise ValueError("New data connect previous training/calibration/validation groups; "
                             "create a separate project to repartition without leakage.")
        if choices:
            frozen[group] = choices.pop()
    for attempt in range(256):
        partitions = {}
        for group, links in components.items():
            digest = hashlib.sha256(f"{seed}:{attempt}:{min(links)}".encode()).hexdigest()
            fraction = int(digest[:8], 16) / 2**32
            partitions[group] = frozen.get(group, "train" if fraction < 0.6 else (
                "calibration" if fraction < 0.8 else "validation"
            ))
        counts = {name: Counter(row["label"] for row in usable if partitions[row["group"]] == name)
                  for name in ("train", "calibration", "validation")}
        if all(count[0] >= 2 and count[1] >= 2 for count in counts.values()):
            for row in rows:
                row["split"] = partitions[row["group"]] if row["label"] is not None else "excluded"
            return {link: partitions[group] for group, links in components.items() for link in links}
    raise ValueError("Insufficient independent reference groups: train, calibration and validation "
                     "each require at least two positive and two negative CDS. Add complete annotated "
                     "loci/assemblies; no model was published.")


def _metrics(labels, probabilities, threshold):
    from sklearn.metrics import (
        average_precision_score, brier_score_loss, confusion_matrix,
        f1_score, precision_score, recall_score, roc_auc_score,
    )

    predicted = probabilities >= threshold
    return {
        "rows": len(labels), "positive": int(sum(labels)),
        "precision": float(precision_score(labels, predicted, zero_division=0)),
        "recall": float(recall_score(labels, predicted, zero_division=0)),
        "f1": float(f1_score(labels, predicted, zero_division=0)),
        "roc_auc": float(roc_auc_score(labels, probabilities)) if len(set(labels)) == 2 else None,
        "average_precision": float(average_precision_score(labels, probabilities)) if sum(labels) else None,
        "brier_score": float(brier_score_loss(labels, probabilities)),
        "confusion_matrix_true_rows_0_1": confusion_matrix(labels, predicted, labels=[0, 1]).tolist(),
    }


def fit_models(rows, modes, output, seed):
    import numpy as np
    import sklearn
    from sklearn.ensemble import HistGradientBoostingClassifier
    from sklearn.impute import SimpleImputer
    from sklearn.isotonic import IsotonicRegression
    from sklearn.linear_model import LogisticRegression
    from sklearn.pipeline import make_pipeline
    from sklearn.preprocessing import StandardScaler
    from sklearn.metrics import precision_recall_curve
    from threadpoolctl import threadpool_limits

    if sklearn.__version__ != "1.7.2":
        raise ValueError("Project models require scikit-learn==1.7.2, matching merge inference.")
    datasets = {}
    for name in ("train", "calibration", "validation"):
        selected = [row for row in rows if row["split"] == name]
        datasets[name] = (np.array([row["values"] for row in selected], dtype=float),
                          np.array([row["label"] for row in selected]))
    train_x, train_y = datasets["train"]
    cal_x, cal_y = datasets["calibration"]
    reports = {}
    with threadpool_limits(limits=1):
        for mode in modes:
            model = make_pipeline(
                SimpleImputer(strategy="median", keep_empty_features=True), StandardScaler(),
                LogisticRegression(max_iter=2000, random_state=seed),
            ) if mode == "Linear" else HistGradientBoostingClassifier(
                max_iter=150, max_leaf_nodes=15, min_samples_leaf=max(2, min(20, len(train_y) // 20)),
                l2_regularization=1.0, early_stopping=False, random_state=seed,
            )
            model.fit(train_x, train_y)
            raw_cal = model.predict_proba(cal_x)[:, 1]
            calibrator = IsotonicRegression(out_of_bounds="clip").fit(raw_cal, cal_y)
            calibrated = calibrator.predict(raw_cal)
            # Select only on calibration data; validation never selects a model or cutoff.
            precision, recall, thresholds = precision_recall_curve(cal_y, calibrated)
            candidates = [(float(t), float(p), float(r)) for t, p, r in zip(thresholds, precision, recall)]
            at_half = _metrics(cal_y, calibrated, 0.5)
            candidates.append((0.5, at_half["precision"], at_half["recall"]))
            threshold, _, _ = max(candidates, key=lambda value: (
                2 * value[1] * value[2] / (value[1] + value[2]) if value[1] + value[2] else 0,
                value[1], value[0],
            ))
            report = {"threshold": threshold, "partitions": {}}
            for name, (matrix, labels) in datasets.items():
                probabilities = calibrator.predict(model.predict_proba(matrix)[:, 1])
                if not np.isfinite(probabilities).all():
                    raise ValueError(f"{mode} returned invalid calibrated probabilities.")
                report["partitions"][name] = _metrics(labels, probabilities, threshold)
            if any("source_key" in row for row in rows):
                validation = [row for row in rows if row["split"] == "validation"]
                report["validation_by_source"] = {}
                for label in sorted({row.get("source_label", "OrionGeno") for row in validation}):
                    selected = [row for row in validation if row.get("source_label", "OrionGeno") == label]
                    matrix = np.array([row["values"] for row in selected])
                    probabilities = calibrator.predict(model.predict_proba(matrix)[:, 1])
                    report["validation_by_source"][label] = _metrics(np.array([row["label"] for row in selected]), probabilities, threshold)
            report["estimator"] = type(model.steps[-1][1] if hasattr(model, "steps") else model).__name__
            with (output / f"{mode.lower()}.pkl").open("wb") as stream:
                bundle = {"model": model, "calibrator": calibrator, "threshold": threshold,
                          "feature_columns": list(FEATURE_COLUMNS)}
                if any("source_key" in row for row in rows):
                    bundle["training_prediction_scope"] = "all_predictions"
                    bundle["training_prediction_sources"] = sorted({row.get("source_label", "OrionGeno") for row in rows if row["label"] is not None})
                pickle.dump(bundle, stream, protocol=4)
            reports[mode] = report
    return reports


def write_training_table(rows, path):
    identity = ["assembly", "transcript_id", "label", "reason", "group", "split"]
    if any("source_key" in row for row in rows):
        identity.extend(["source_key", "source_label", "query_id"])
    columns = [*identity, *FEATURE_COLUMNS]
    with path.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=columns, delimiter="\t")
        writer.writeheader()
        for row in rows:
            value = {key: row.get(key, "") for key in identity}
            value.update(zip(FEATURE_COLUMNS, ("" if number != number else number for number in row["values"])))
            writer.writerow(value)


def save_json(path, value):
    path.write_text(json.dumps(value, indent=2, ensure_ascii=False, allow_nan=False) + "\n", encoding="utf-8")
