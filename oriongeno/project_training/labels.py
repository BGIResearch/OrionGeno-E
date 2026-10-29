"""Conservative reference labels for the existing learned-admission scope."""

from __future__ import annotations

import csv
import hashlib
import math
from collections import defaultdict
from dataclasses import replace

from Bio.Seq import Seq

from ..annotation_io import attribute_values
from ..cds_conventions import merge_stop_codons_into_cds
from ..evidence_tools.fasta_io import load_genome
from ..merge.annotation import open_text, read_annotation
from ..merge.biotypes import explicit_annotation_class
from ..merge.coding import _assemble_cds_sequence, evaluate_transcript_coding_qc
from ..merge.config import OrionGenoCodingQc
from ..merge.learned_schema import FEATURE_COLUMNS
from ..merge.models import SourceAnnotation, TranscriptBundle, TranscriptRef
from ..merge.transcripts import transcript_orf_signature
from ..merge.predictions import configured_sources, prediction_queries


def sequence_key(sequence):
    return hashlib.sha256(sequence.encode("ascii")).hexdigest()


def read_features(path):
    with open(path, encoding="utf-8", newline="") as stream:
        reader = csv.DictReader(stream, delimiter="\t")
        if reader.fieldnames != ["transcript_id", *FEATURE_COLUMNS]:
            raise ValueError("Training requires the current complete merge feature schema.")
        result = {}
        for row in reader:
            tid = row["transcript_id"]
            if not tid or tid in result or None in row or None in row.values():
                raise ValueError(f"Invalid or duplicate training feature row: {tid!r}")
            values = [float(row[key]) if row[key] != "" else math.nan for key in FEATURE_COLUMNS]
            if any(math.isinf(value) for value in values):
                raise ValueError(f"Infinite training feature value for {tid}.")
            for key in ("log_cds_nt", "single_exon", "log_intron_count", "original_decision_score",
                        "rna_structure_category", "protein_structure_category", "protein_has_hit", "rna_sample_count"):
                if not math.isfinite(values[FEATURE_COLUMNS.index(key)]):
                    raise ValueError(f"Missing mandatory training feature {key} for {tid}.")
            result[tid] = values
    return result


def _reference_models(annotation):
    """Expand shared GFF3 child records; the merge reader keeps their first parent."""
    for index, record in enumerate(annotation.records):
        if record.fields[2] in {"pseudogene", "ncRNA_gene"} and record.record_id:
            annotation.gene_records.setdefault(record.record_id, set()).add(index)
        if record.fields[2] not in {"CDS", "exon", "stop_codon"}:
            continue
        for tid in record.parents[1:]:
            model = annotation.transcripts.setdefault(tid, TranscriptBundle(tid))
            model.record_indices.add(index)
            segment = (record.fields[0], record.fields[6], int(record.fields[3]), int(record.fields[4]))
            if record.fields[2] == "CDS":
                model.cds_segments.append(segment)
                model.cds_phase_segments.append((*segment, record.fields[7]))
            elif record.fields[2] == "exon":
                model.exon_segments.append(segment)
    return annotation.transcripts.values()


def _complete_reference(model, annotation, genome, qc):
    indices = model.record_indices | annotation.gene_records.get(model.gene_id, set())
    for index in indices:
        record = annotation.records[index]
        attrs = attribute_values(record.fields[8])
        if record.fields[2] in {"pseudogene", "ncRNA_gene", "pseudogenic_transcript"}:
            return None
        if any("pseudogene" in value.lower() or ("rna" in value.lower() and value.lower() not in {"mrna", "protein_coding"})
               for key in ("gene_type", "transcript_type") for value in attrs.get(key, [])):
            return None
        if any(value.lower() in {"1", "true", "yes"} for value in attrs.get("partial", [])):
            return None
        if any(value in {"cds_start_NF", "cds_end_NF", "mRNA_start_NF", "mRNA_end_NF"}
               for value in attrs.get("tag", [])):
            return None
        if any("." in value for key in ("start_range", "end_range") for value in attrs.get(key, [])):
            return None
    source = SourceAnnotation("reference", "Reference", "", annotation)
    if explicit_annotation_class(TranscriptRef(source, model)):
        return None
    original = sorted(set(model.cds_phase_segments), key=lambda s: s[2], reverse=(
        bool(model.cds_segments) and model.cds_segments[0][1] == "-"
    ))
    cumulative = 0
    for *_, start, end, phase in original:
        if phase not in {".", str((3 - cumulative % 3) % 3)}:
            return None
        cumulative += end - start + 1
    stops = [
        (record.fields[0], record.fields[6], int(record.fields[3]), int(record.fields[4]))
        for index in model.record_indices
        if (record := annotation.records[index]).fields[2] == "stop_codon"
    ]
    normalized = merge_stop_codons_into_cds(model.cds_phase_segments, stops)
    segments = [(chrom, strand, start, end) for chrom, strand, start, end, _ in normalized]
    if len({s[:2] for s in segments}) != 1 or not segments or segments[0][1] not in {"+", "-"}:
        return None
    # Separate stop rows may add at most the terminal three bases.
    added = sum(end - start + 1 for _, _, start, end in segments) - sum(
        end - start + 1 for _, _, start, end, _ in original
    )
    if not 0 <= added <= 3:
        return None
    if stops:
        stop_positions = {(chrom, strand, position) for chrom, strand, start, end in stops
                          for position in range(start, end + 1)}
        terminal = []
        for chrom, strand, start, end in (list(reversed(segments)) if segments[0][1] == "+" else segments):
            positions = range(end, start - 1, -1) if strand == "+" else range(start, end + 1)
            for position in positions:
                terminal.append((chrom, strand, position))
                if len(terminal) == 3:
                    break
            if len(terminal) == 3:
                break
        if stop_positions != set(terminal):
            return None
    normalized_model = replace(model, cds_segments=segments)
    sequence, _ = _assemble_cds_sequence(normalized_model, genome)
    if set(sequence) - set("ACGT") or evaluate_transcript_coding_qc(normalized_model, genome, qc).status != "pass":
        return None
    return normalized_model, sequence


def _union(intervals):
    result = []
    for start, end in sorted(intervals):
        if result and start <= result[-1][1] + 1:
            result[-1] = (result[-1][0], max(end, result[-1][1]))
        else:
            result.append((start, end))
    return result


def build_labels(assembly_id, reference, spec, features_path):
    """Unannotated/ambiguous loci never become negative examples."""
    with open_text(spec["genome"]) as stream:
        genome = load_genome(stream)
    qc = OrionGenoCodingQc(**spec["coding_qc"])
    if not qc.enabled:
        raise ValueError("Project training requires enabled coding QC.")
    reference_qc = replace(qc, require_start_codon=True, require_stop_codon=True)
    annotation = read_annotation(reference)
    genes, blocked, exact, bins = {}, set(), defaultdict(set), defaultdict(set)
    for model in _reference_models(annotation):
        if not model.cds_segments:
            continue
        gene = model.gene_id or model.transcript_id
        key = f"gene:{assembly_id}:{gene}"
        segments = model.cds_segments
        span = model.transcript_span
        chrom, strand = segments[0][:2]
        if any(segment[0] not in genome for segment in segments):
            raise ValueError(f"Reference contig not found in genome: {model.transcript_id}")
        start = min(s[2] for s in segments)
        end = max(s[3] for s in segments)
        if span and span[:2] == (chrom, strand):
            start, end = min(start, span[2]), max(end, span[3])
        entry = genes.setdefault(key, {"intervals": [], "links": {key}, "spans": []})
        entry["spans"].append((chrom, strand, start, end))
        for number in range(start // 100000, end // 100000 + 1):
            bins[chrom, strand, number].add(key)
        complete = _complete_reference(model, annotation, genome, reference_qc)
        if complete is None:
            blocked.add(key)
            continue
        normalized, sequence = complete
        exact[transcript_orf_signature(normalized)].add(key)
        entry["intervals"].extend((a, b) for _, _, a, b in normalized.cds_segments)
        entry["links"].add("protein:" + sequence_key(str(Seq(sequence[:-3]).translate())))
    for key, entry in genes.items():
        if len({span[:2] for span in entry["spans"]}) != 1:
            raise ValueError(f"Reference gene id occurs on multiple contigs/strands: {key}")
        entry["intervals"] = _union(entry["intervals"])
    if not set(genes) - blocked:
        raise ValueError(f"No complete, unambiguous reference coding genes in {reference}.")

    raw = read_annotation(spec["oriongeno"])
    evidence = read_annotation(spec["evidence"])
    shared = {transcript_orf_signature(m) for m in evidence.transcripts.values() if m.cds_segments}
    features = read_features(features_path)
    full = spec.get("policy", {}).get("candidate_processing") == "full"
    models = {tid: (None, model) for tid, model in raw.transcripts.items() if model.cds_segments}
    if full:
        sources = configured_sources(spec)
        models = prediction_queries(sources)
        shared = {transcript_orf_signature(model) for model in sources[1].annotation.transcripts.values() if model.cds_segments}
    if set(features) != set(models):
        target = "prediction" if full else "OrionGeno"
        raise ValueError(f"Training features must cover every raw {target} CDS exactly once.")
    seen, rows = set(), []
    for query, (source, model) in models.items():
        tid = model.transcript_id
        signature = transcript_orf_signature(model)
        row = {"assembly": assembly_id, "transcript_id": tid, "label": None,
               "reason": "", "links": [], "values": features[query]}
        if full:
            row.update(source_key=source.key, source_label=source.label, query_id=query)
        rows.append(row)
        if full and explicit_annotation_class(TranscriptRef(source, model)):
            row["reason"] = "declared_noncoding_or_pseudogene"
            continue
        if signature in shared:
            row["reason"] = "shared_with_raw_evidence"
            continue
        if signature in seen:
            row["reason"] = "duplicate_raw_cds"
            continue
        seen.add(signature)
        if evaluate_transcript_coding_qc(model, genome, qc).status != "pass":
            row["reason"] = "raw_coding_qc_failed"
            continue
        sequence, _ = _assemble_cds_sequence(model, genome)
        if set(sequence) - set("ACGT"):
            row["reason"] = "ambiguous_coding_sequence"
            continue
        normalized = merge_stop_codons_into_cds(model.cds_phase_segments, [])
        canonical = tuple((c, s, a, b) for c, s, a, b, _ in normalized)
        chrom, strand = signature[0][:2]
        start, end = min(s[2] for s in signature), max(s[3] for s in signature)
        nearby = set().union(*(bins[chrom, strand, n] for n in range(start // 100000, end // 100000 + 1)))
        overlapping = {
            key for key in nearby
            if any(c == chrom and s == strand and a <= end and b >= start
                   for c, s, a, b in genes[key]["spans"])
        }
        if not overlapping:
            row["reason"] = "outside_reference_coding_locus"
            continue
        if overlapping & blocked or len(overlapping) != 1:
            row["reason"] = "ambiguous_or_incomplete_reference_locus"
            continue
        gene = next(iter(overlapping))
        entry = genes[gene]
        overlap = sum(max(0, min(b, d) - max(a, c) + 1)
                      for _, _, a, b in signature for c, d in entry["intervals"])
        matched = gene in exact.get(canonical, ())
        if not matched and overlap / len(sequence) < 0.8:
            row["reason"] = "insufficient_reference_coding_overlap"
            continue
        row.update(label=int(matched), reason="exact_reference_cds" if matched else "reference_cds_mismatch",
                   links=sorted(entry["links"] | {"candidate:" + sequence_key(sequence)}))
    return rows
