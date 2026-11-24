"""Build the complete merge feature table from a run's evidence products."""

import argparse
import csv
import json
import math
import os
import shutil
import tempfile
from pathlib import Path

from oriongeno.evidence_tools.fasta_io import load_genome
from oriongeno.merge.annotation import (
    normalize_annotation_spec,
    open_text,
    parse_annotation_cli_spec,
    read_source_annotation,
)
from oriongeno.merge.config import (
    DECISION_OPTION_NAMES,
    DecisionGating,
    MergePolicy,
    OrionGenoCodingQc,
    resolve_merge_config,
)
from oriongeno.merge.evidence import (
    build_decision_evidence_index,
    source_records_by_signature,
    source_support_by_signature,
)
from oriongeno.merge.learned_schema import FEATURE_COLUMNS, LOCAL_COLUMNS, PROTEIN_COLUMNS
from oriongeno.merge.models import AnnotationInputSpec
from oriongeno.merge.provenance import _sha256_file
from oriongeno.merge.scoring import decision_metrics_for_ref
from oriongeno.merge.selection_coding import prepare_coding_decisions
from oriongeno.merge.transcripts import transcript_intron_signature, transcript_orf_signature
from .common import annotation_models, save
from .protein import extract_protein
from .rna import extract_rna
from .splice import extract_splice


def specs(values, role="candidate"):
    return [AnnotationInputSpec(value["path"], value.get("label", f"{role.upper()}{i}"), role)
            if isinstance(value, dict) else parse_annotation_cli_spec(value, role=role, index=i)
            for i, value in enumerate(values)]


def structural_metrics(config, genome):
    inputs = [
        AnnotationInputSpec(config["oriongeno"], "OrionGeno", "trusted", "oriongeno", "OrionGeno"),
        AnnotationInputSpec(config["evidence"], "Evidence", "candidate", "evidence", "Evidence"),
    ]
    for key, role in (
        ("trusted_annotations", "trusted"),
        ("candidate_annotations", "candidate"),
        ("utr_annotations", "utr"),
    ):
        inputs.extend(specs(config.get(key, []), role))
    sources = [
        read_source_annotation(
            normalize_annotation_spec(
                spec,
                fallback_key=f"source_{i}",
                fallback_label=f"SOURCE{i}",
                fallback_prefix=f"SOURCE{i}",
                order=i,
            ),
            order=i,
        )
        for i, spec in enumerate(inputs)
    ]
    values = resolve_merge_config(config.get("policy", {}))
    policy = MergePolicy(
        candidate_min_support_sources=values["candidate_min_support_sources"],
        decision_min_score=values["decision_min_score"],
        decision_gating=DecisionGating(
            **{field: values[key] for field, key in DECISION_OPTION_NAMES.items()}
        ),
        oriongeno_coding_qc=OrionGenoCodingQc(**config["coding_qc"]),
    )
    evidence = build_decision_evidence_index(
        rna_junction_stats=[],
        rna_transcripts=specs(config.get("rna_transcripts", [])),
        protein_alignments=specs(config.get("protein_alignments", [])),
        splice_qc_scores=config["splice_qc_scores"],
    )
    refs, _ = prepare_coding_decisions(sources, genome, policy.oriongeno_coding_qc)
    shared = {
        "source_cds_support": source_support_by_signature(refs, transcript_orf_signature),
        "source_cds_records": source_records_by_signature(refs, transcript_orf_signature),
        "source_intron_support": source_support_by_signature(refs, transcript_intron_signature),
        "source_labels": {source.key: source.label for source in sources},
    }
    # Only the raw OrionGeno rows need predictors. No admission or locus merge is
    # needed here; final selection runs after the feature table is complete.
    return {
        ref.transcript.transcript_id: decision_metrics_for_ref(
            ref, **shared, evidence=evidence, gating=policy.decision_gating
        )
        for ref in refs
        if ref.source.key == sources[0].key
    }


def number(value):
    return float(value) if value not in ("", None) else ""


def assemble(models, decisions, protein, rna, splice):
    rows = []
    for tid, model in models.items():
        if not model["CDS"]:
            continue
        d, p, r, s = decisions[tid], protein[tid], rna[tid], splice[tid]
        row = dict.fromkeys(FEATURE_COLUMNS, "")
        row.update(
            transcript_id=tid,
            log_cds_nt=math.log1p(s["cds_nt"]),
            single_exon=int(s["exon_count"] == 1),
            log_intron_count=math.log1p(s["intron_count"]),
            cds_gc_fraction=number(s["cds_gc_fraction"]),
            cds_ambiguous_fraction=number(s["cds_ambiguous_fraction"]),
            original_decision_score=round(float(d["decision_score"]), 3),
            rna_structure_category={
                "none": 0,
                "span": 1,
                "partial_splice": 2,
                "complete_splice": 3,
            }[d["rna_support_level"]],
            protein_structure_category={"none": 0, "partial_intron": 1, "exact_cds": 2}[
                d["protein_support_level"]
            ],
            pwm_minimum=number(s["pwm_minimum"]),
            pwm_noncanonical_fraction=number(s["pwm_noncanonical_fraction"]),
            protein_has_hit=int(p["protein_search_status"] == "searched_hit"),
        )
        for key in LOCAL_COLUMNS[:-1]:
            row[key] = number(s[key])
        row["pwm_log_low_count"] = (
            math.log1p(float(s["pwm_low_count"])) if s["pwm_low_count"] != "" else ""
        )
        for key in PROTEIN_COLUMNS[1:]:
            row[key] = number(p[key])
        for key in FEATURE_COLUMNS:
            if key.startswith("rna_") and key != "rna_structure_category":
                row[key] = number(r[key])
        for key in (
            "junction_seen_fraction",
            "junction_reads_ge2_fraction",
            "junction_all_seen_sample_fraction",
        ):
            row[key] = number(r[key])
        for suffix in ("min", "mean"):
            value = r["junction_total_reads_" + suffix]
            row["junction_log_total_reads_" + suffix] = (
                math.log1p(float(value)) if value != "" else ""
            )
            value = r["junction_sample_breadth_" + suffix]
            row["junction_sample_breadth_" + suffix + "_fraction"] = (
                float(value) / r["rna_sample_count"] if value != "" else ""
            )
        scores = [float(x) for x in s["pwm_scores_genomic_order"].split(",") if x]
        counts = [int(x) for x in r["junction_reads_genomic_order"].split(",") if x]
        breadth = [int(x) for x in r["junction_sample_breadth_genomic_order"].split(",") if x]
        junctions_available = r["junction_count"] != ""
        if junctions_available and (len(scores) != len(counts) or len(scores) != len(breadth)):
            raise ValueError(f"Inconsistent junction feature lengths for {tid}.")
        low = [i for i, score in enumerate(scores) if score <= 4] if junctions_available else []
        if low:
            row.update(
                pwm_low_unseen_fraction=sum(counts[i] == 0 for i in low) / len(low),
                pwm_low_log_min_reads=math.log1p(min(counts[i] for i in low)),
                pwm_low_min_sample_fraction=min(breadth[i] for i in low) / r["rna_sample_count"],
            )
        rows.append(row)
    return rows


def input_paths(config):
    paths = [config[key] for key in ("oriongeno", "evidence", "genome", "pwm", "splice_qc_scores")]
    if config.get("proteins"):
        paths.append(config["proteins"])
    if config.get("policy", {}).get("candidate_processing") == "full":
        count_path = config.get("prediction_splice_qc", {}).get("training_introns")
        if count_path:
            paths.append(count_path)
    for sample in config["samples"]:
        paths.extend([sample["gtf"], *sample.get("junctions", [])])
    for key in (
        "rna_transcripts",
        "protein_alignments",
        "trusted_annotations",
        "candidate_annotations",
        "utr_annotations",
    ):
        paths.extend(spec.path for spec in specs(config.get(key, [])))
    return sorted(set(map(str, paths)))


def prepare_features(config, features_path, manifest_path, threads=1):
    features_path, manifest_path = Path(features_path), Path(manifest_path)
    if features_path.resolve() == manifest_path.resolve():
        raise ValueError("Feature and manifest output paths must differ.")
    paths = input_paths(config)
    if {features_path.resolve(), manifest_path.resolve()} & {Path(p).resolve() for p in paths}:
        raise ValueError("Feature outputs must not overwrite inputs.")
    fingerprints = {p: _sha256_file(p) for p in paths}
    features_path.parent.mkdir(parents=True, exist_ok=True)
    manifest_path.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix=".features-", dir=features_path.parent) as work:
        work = Path(work)
        with open_text(config["genome"]) as stream:
            genome = load_genome(stream)
        models = annotation_models(config["oriongeno"])
        protein = {}
        extra = {}
        if config.get("policy", {}).get("candidate_processing") == "full":
            from .predictions import build_full_rows

            rows, protein, extra = build_full_rows(
                config, genome, work, threads, protein_directory=features_path.parent / "protein",
                input_fingerprints=fingerprints,
            )
        elif any(m["CDS"] for m in models.values()):
            protein = extract_protein(
                config["oriongeno"], config["genome"], config.get("proteins", ""),
                features_path.parent / "protein", threads, input_fingerprints=fingerprints,
            )
            rows = assemble(
                models,
                structural_metrics(config, genome),
                protein,
                extract_rna(config["oriongeno"], config["samples"]),
                extract_splice(
                    config["oriongeno"], genome, config["pwm"], config["splice_qc_scores"]
                ),
            )
        else:
            rows = []
        staged = work / "features.tsv"
        with staged.open("w", newline="", encoding="utf-8") as stream:
            writer = csv.DictWriter(
                stream, fieldnames=["transcript_id", *FEATURE_COLUMNS], delimiter="\t"
            )
            writer.writeheader()
            writer.writerows(rows)
        if fingerprints != {p: _sha256_file(p) for p in paths}:
            raise ValueError("An evidence input changed during feature preparation.")
        manifest = {
            **extra,
            "reference_labels_read": False,
            "tool_sha256": {
                name: _sha256_file(shutil.which(name))
                for name in ("diamond", "gffread")
                if shutil.which(name)
            },
            "rows": len(rows),
            "inputs": fingerprints,
            "features_sha256": _sha256_file(staged),
            "feature_columns": list(FEATURE_COLUMNS),
            "policy": config.get("policy", {}),
            "protein_search_status": {
                tid: row["protein_search_status"] for tid, row in protein.items()
            },
            "samples": config["samples"],
            "protein_search": {
                "provided": bool(config.get("proteins")),
                "sensitivity": "sensitive",
                "evalue": 1e-5,
                "max_target_seqs": 25,
                "max_hsps": 1,
            },
            "preparation_code_sha256": {
                p.name: _sha256_file(p) for p in Path(__file__).parent.glob("*.py")
            },
        }
        # A manifest is the completion marker: replace it only after the table.
        fd, staged_manifest = tempfile.mkstemp(dir=manifest_path.parent, prefix=".completion-")
        os.close(fd)
        try:
            save(staged_manifest, manifest)
            os.replace(staged, features_path)
            os.replace(staged_manifest, manifest_path)
        finally:
            if os.path.exists(staged_manifest):
                os.unlink(staged_manifest)
    return manifest


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", required=True)
    parser.add_argument("--features", required=True)
    parser.add_argument("--manifest", required=True)
    parser.add_argument("--threads", type=int, default=1)
    args = parser.parse_args()
    if args.threads < 1:
        parser.error("--threads must be positive")
    prepare_features(
        json.loads(Path(args.config).read_text()), args.features, args.manifest, args.threads
    )


if __name__ == "__main__":
    main()
