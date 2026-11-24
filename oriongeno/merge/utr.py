"""Select and apply evidence-supported UTR decorations."""

from __future__ import annotations

import re

from .annotation import (
    read_annotation,
)
from .constants import (
    EVIDENCE_SOURCE_LABEL,
    TRANSCRIPT_FEATURES,
    UTR_FEATURES,
)
from .models import (
    AnnotationRecord,
    ParsedAnnotation,
)
from .transcripts import (
    same_molecule_segments,
    transcript_has_utr,
    transcript_orf_signature,
)
from .predictions import is_prediction_source


def evidence_utr_replacements(
    oriongeno_annotation: ParsedAnnotation,
    evidence_annotation: ParsedAnnotation,
) -> tuple[dict[str, str], dict[str, object]]:
    evidence_by_orf: dict[tuple[tuple[str, str, int, int], ...], list[str]] = {}
    evidence_candidates = 0
    for transcript in evidence_annotation.transcripts.values():
        signature = transcript_orf_signature(transcript)
        if signature is None or not transcript_has_utr(transcript):
            continue
        evidence_by_orf.setdefault(signature, []).append(transcript.transcript_id)
        evidence_candidates += 1

    replacements: dict[str, str] = {}
    for transcript in oriongeno_annotation.transcripts.values():
        signature = transcript_orf_signature(transcript)
        if signature is None:
            continue
        evidence_matches = evidence_by_orf.get(signature)
        if evidence_matches:
            replacements[transcript.transcript_id] = evidence_matches[0]

    stats: dict[str, object] = {
        "evidence_transcripts_with_same_orf_rule": evidence_candidates,
        "oriongeno_transcripts_replaced": len(replacements),
        "replacement_examples": [
            {
                "oriongeno_transcript": oriongeno_tx,
                "evidence_transcript": evidence_tx,
            }
            for oriongeno_tx, evidence_tx in list(replacements.items())[:20]
        ],
    }
    return replacements, stats


def decorate_selected_oriongeno_utrs(sources, selected, rna_specs, decision_rows):
    """Decorate selected prediction models from one CDS-compatible RNA molecule.

    Selection scores remain pre-decoration evidence. CDS records and phases are
    untouched. RNA abundance ranks donors; endpoint distance breaks ties before
    source order and transcript ID. No reference annotation is consulted.
    """
    import copy
    import math

    donors = []
    by_junction = {}
    by_exon_bin = {}
    for order, spec in enumerate(rna_specs):
        annotation = read_annotation(spec.path)
        for tid, t in annotation.transcripts.items():
            exons = same_molecule_segments(t.exon_segments)
            if not exons or exons[0][1] not in {"+", "-"}:
                continue
            if any(a[3] >= b[2] for a, b in zip(exons, exons[1:])):
                continue
            abundance = {"TPM": 0.0, "cov": 0.0}
            for i in t.record_indices:
                record = annotation.records[i]
                if record.fields[2] not in TRANSCRIPT_FEATURES:
                    continue
                for name in abundance:
                    match = re.search(
                        r"(?:^|;)\s*" + name + r'(?:=|\s+")([^;" ]+)', record.fields[8]
                    )
                    if match:
                        try:
                            value = float(match.group(1))
                            if math.isfinite(value) and value >= 0:
                                abundance[name] = value
                        except ValueError:
                            pass
            index = len(donors)
            donors.append((exons, spec, tid, order, abundance))
            for chrom, strand, start, end in exons:
                for bucket in range(start // 16384, end // 16384 + 1):
                    by_exon_bin.setdefault((chrom, strand, bucket), set()).add(index)
            for a, z in zip(exons, exons[1:]):
                key = (a[0], a[1], a[3] + 1, z[2] - 1)
                by_junction.setdefault(key, set()).add(index)
    rows = {(x["source_key"], x["transcript_id"]): x for x in decision_rows}
    updated = 0
    for source in sources:
        if not is_prediction_source(source):
            continue
        for tid in sorted(selected[source.key]):
            t = source.annotation.transcripts[tid]
            cds = same_molecule_segments(t.cds_segments)
            if not cds or cds[0][1] not in {"+", "-"}:
                continue
            start, end = cds[0][2], cds[-1][3]
            candidates = by_exon_bin.get((*cds[0][:2], start // 16384), ())
            if len(cds) > 1:
                sets = [
                    by_junction.get((a[0], a[1], a[3] + 1, z[2] - 1), set())
                    for a, z in zip(cds, cds[1:])
                ]
                candidates = set.intersection(*sets)
            compatible = []
            old_start = min(x[2] for x in (t.exon_segments or cds))
            old_end = max(x[3] for x in (t.exon_segments or cds))
            for i in candidates:
                exons, spec, donor_id, order, abundance = donors[i]
                # A CDS-only RNA cannot replace a prediction's existing UTRs.
                if t.has_explicit_utr and exons == cds:
                    continue
                clipped = [
                    (c, strand, max(a, start), min(z, end))
                    for c, strand, a, z in exons
                    if z >= start and a <= end
                ]
                if clipped == cds:
                    compatible.append(
                        (
                            (
                                -abundance["TPM"],
                                -abundance["cov"],
                                abs(exons[0][2] - old_start) + abs(exons[-1][3] - old_end),
                                order,
                                donor_id,
                            ),
                            i,
                        )
                    )
            if not compatible:
                continue
            _, winner = min(compatible)
            exons, spec, donor_id, _, _ = donors[winner]
            same_exons = exons == same_molecule_segments(t.exon_segments)
            if same_exons and not t.has_explicit_utr:
                continue
            row = rows[(source.key, tid)]
            row.update(
                rna_utr_source=str(spec.label or "RNA"),
                rna_utr_transcript_id=donor_id,
                rna_utr_source_path=str(spec.path),
                rna_utr_compatible_count=len(compatible),
            )
            if same_exons:
                row["utr_source"] = EVIDENCE_SOURCE_LABEL
                continue
            # Retire only this transcript's exon/UTR records. Shared records
            # remain available to siblings with their Parent list detached.
            annotation = source.annotation
            for i in list(t.record_indices):
                record = annotation.records[i]
                feature = record.fields[2]
                if feature == "exon" or feature in UTR_FEATURES:
                    others = tuple(x for x in record.parents if x != tid)
                    if others:
                        record.parents = others
                        record.fields[8] = re.sub(
                            r"(^|;)\s*Parent=[^;]*",
                            lambda m: m[1] + "Parent=" + ",".join(others),
                            record.fields[8],
                        )
                    else:
                        source.drop_indices.add(i)
                    t.record_indices.discard(i)
                elif feature in TRANSCRIPT_FEATURES:
                    replacement = copy.deepcopy(record)
                    replacement.fields[3:5] = [str(exons[0][2]), str(exons[-1][3])]
                    annotation.records[i] = replacement

            def add_feature(feature, segment, number):
                chrom, strand, a, z = segment
                rid = f"{tid}.rna_{feature}_{number}"
                fields = [
                    chrom,
                    source.label,
                    feature,
                    str(a),
                    str(z),
                    ".",
                    strand,
                    ".",
                    f"ID={rid};Parent={tid}",
                ]
                annotation.records.append(
                    AnnotationRecord(
                        fields, len(annotation.records) + 1, rid, (tid,), t.gene_id, tid
                    )
                )
                t.record_indices.add(len(annotation.records) - 1)

            utr_count = 0
            for n, segment in enumerate(exons, 1):
                add_feature("exon", segment, n)
                chrom, strand, a, z = segment
                for left, right, side in [
                    (a, min(z, start - 1), "left"),
                    (max(a, end + 1), z, "right"),
                ]:
                    if left <= right:
                        utr_count += 1
                        feature = (
                            "five_prime_UTR"
                            if (side == "left") == (strand == "+")
                            else "three_prime_UTR"
                        )
                        add_feature(feature, (chrom, strand, left, right), utr_count)
            t.exon_segments = list(exons)
            t.transcript_span = (*exons[0][:2], exons[0][2], exons[-1][3])
            t.has_explicit_utr = utr_count > 0
            if utr_count:
                row["utr_source"] = EVIDENCE_SOURCE_LABEL
            row.update(
                rna_utr_updated="true",
                rna_utr_original_span=f"{old_start}-{old_end}",
                rna_utr_final_span=f"{exons[0][2]}-{exons[-1][3]}",
            )
            updated += 1
    return {"rna_utr_updated_transcripts": updated}
