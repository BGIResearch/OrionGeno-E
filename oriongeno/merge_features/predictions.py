"""Generate the same predictors for a source-preserving pool of raw predictions."""

import csv
from dataclasses import asdict

from oriongeno.evidence_tools.prediction_splice_qc import _read_training_intron_count, build_splice_qc_rows
from oriongeno.merge.config import DECISION_OPTION_NAMES, DecisionGating, OrionGenoCodingQc, resolve_merge_config
from oriongeno.merge.evidence import build_decision_evidence_index, source_records_by_signature, source_support_by_signature
from oriongeno.merge.predictions import configured_sources, configure_evidence, prediction_queries, query_registry, unique_specs
from oriongeno.merge.scoring import decision_metrics_for_ref
from oriongeno.merge.selection_coding import prepare_coding_decisions
from oriongeno.merge.transcripts import transcript_intron_signature, transcript_orf_signature, transcript_ref_key
from .common import annotation_models
from .protein import extract_protein
from .rna import extract_rna
from .splice import extract_splice


def _write_pool(path, queries):
    with path.open("w", encoding="utf-8") as stream:
        for query, (_, model) in queries.items():
            segments = model.exon_segments or model.cds_segments
            chrom, strand = segments[0][:2]
            start, end = min(s[2] for s in segments), max(s[3] for s in segments)
            stream.write(f"{chrom}\tprediction\tmRNA\t{start}\t{end}\t.\t{strand}\t.\tID={query}\n")
            for feature, blocks in (("exon", [(*s, ".") for s in segments]), ("CDS", model.cds_phase_segments)):
                for chrom, strand, start, end, phase in blocks:
                    stream.write(f"{chrom}\tprediction\t{feature}\t{start}\t{end}\t.\t{strand}\t{phase}\tParent={query}\n")


def _decisions(config, genome, sources, queries, qc):
    from .prepare import specs

    values = resolve_merge_config(config.get("policy", {}))
    gating = DecisionGating(**{field: values[key] for field, key in DECISION_OPTION_NAMES.items()})
    prediction_paths = [source.annotation.path for source in sources if source.prediction]
    evidence = build_decision_evidence_index(
        rna_junction_stats=[], rna_transcripts=unique_specs(specs(config.get("rna_transcripts", [])), exclude=prediction_paths),
        protein_alignments=unique_specs(specs(config.get("protein_alignments", [])), exclude=prediction_paths),
        splice_qc_scores=config["splice_qc_scores"],
    )
    configure_evidence(evidence, sources, queries, qc)
    refs, _ = prepare_coding_decisions(sources, genome, OrionGenoCodingQc(**config["coding_qc"]))
    shared = {
        "source_cds_support": source_support_by_signature(refs, transcript_orf_signature),
        "source_cds_records": source_records_by_signature(refs, transcript_orf_signature),
        "source_intron_support": source_support_by_signature(refs, transcript_intron_signature),
        "source_labels": {source.key: source.label for source in sources},
    }
    identities = {(source.key, model.transcript_id): query for query, (source, model) in queries.items()}
    return {
        identities[transcript_ref_key(ref)]: decision_metrics_for_ref(ref, **shared, evidence=evidence, gating=gating)
        for ref in refs if transcript_ref_key(ref) in identities
    }


def build_full_rows(config, genome, directory, threads, *, protein_directory=None, input_fingerprints=None):
    from oriongeno.merge.annotation import open_text
    from .prepare import assemble

    sources = configured_sources(config)
    queries = prediction_queries(sources)
    for _, (source, model) in queries.items():
        for chrom, _, start, end in model.cds_segments + model.exon_segments:
            if chrom not in genome or not 1 <= start <= end <= len(genome[chrom]):
                raise ValueError(f"Prediction coordinates do not match genome: {source.label}/{model.transcript_id}")
    registry = query_registry(queries)
    pool, qc_path = directory / "queries.gff", directory / "queries.qc.tsv"
    _write_pool(pool, queries)
    options = config.get("prediction_splice_qc", {})
    count = options.get("training_intron_count")
    count = _read_training_intron_count(options.get("training_introns"), int(count) if count not in (None, "") else None)
    with pool.open(encoding="utf-8") as stream, open_text(config["pwm"]) as hmm:
        _, qc_rows, _ = build_splice_qc_rows(
            stream, (), hmm, genome=genome, training_intron_count=count,
            junction_threshold=float(options.get("junction_threshold", 4)),
            high_margin=float(options.get("high_margin", 4)),
        )
    qc = {row.transcript_id: {key: str(value) for key, value in asdict(row).items()} for row in qc_rows}
    # Keep an explicitly supplied primary QC report, while candidate IDs have
    # their own scores even when they reuse a primary transcript identifier.
    with open(config["splice_qc_scores"], encoding="utf-8", newline="") as stream:
        primary_qc = {row["transcript_id"]: row for row in csv.DictReader(stream, delimiter="\t")}
    for query, (source, model) in queries.items():
        if (source.order == 0 and model.transcript_id in primary_qc
                and primary_qc[model.transcript_id].get("intron_count") == qc[query]["intron_count"]):
            qc[query] = dict(primary_qc[model.transcript_id], transcript_id=query)
    # The splice extractor validates scores from this same complete report.
    with qc_path.open("w", encoding="utf-8", newline="") as stream:
        columns = list(asdict(qc_rows[0])) if qc_rows else ["transcript_id"]
        writer = csv.DictWriter(stream, fieldnames=columns, delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        writer.writerows(qc.values())
    protein = {}
    rows = []
    if queries:
        protein = extract_protein(
            pool, config["genome"], config.get("proteins", ""),
            protein_directory if protein_directory is not None else directory, threads,
            input_fingerprints=input_fingerprints,
        )
        rows = assemble(
            annotation_models(pool), _decisions(config, genome, sources, queries, qc), protein,
            extract_rna(pool, config["samples"]), extract_splice(pool, genome, config["pwm"], qc_path),
        )
    return rows, protein, {"candidate_processing": "full", "prediction_queries": registry, "prediction_splice_qc": qc,
                          "prediction_splice_policy": {**options, "resolved_training_intron_count": count}}
