"""Discover genomic pseudogene candidates from pre-repair protein alignments.

RefSeq labels are never inputs. Raw events nominate loci independently of ORFs.
Existing CDS features are preserved: overlapping or contradictory evidence is
reported as a conflict, not used to remove a coding transcript.
"""

from __future__ import annotations

import argparse
from collections import Counter, defaultdict
import csv
import hashlib
import json
from pathlib import Path

from .annotation_io import open_annotation_text, parse_attributes
from .evidence_tools.streams.pseudogene import pseudogene_label_decision
from .lncrna_candidates import merged_intervals, overlap_bases
from .protein_genome_audit import CIGAR, parse_paf
from .pseudogene_config import load_pseudogene_genome, resolve_pseudogene_config
from .pseudogene_dna import MIN_FRACTION, MIN_READS, dna_index_path, read_support, validate_dna_bam

BIN = 100000
RAW_COLUMNS = (
    "candidate_gene_id",
    "candidate_transcript_id",
    "classification",
    "candidate_reason",
    "candidate_source",
    "seqid",
    "start",
    "end",
    "strand",
    "aligned_blocks",
    "parent_protein_ids",
    "query_coverage",
    "identity",
    "protein_support",
    "event_consensus",
    "disabling_events",
    "coding_conflicts",
    "external_CDS_conflicts",
    "raw_intact_conflicts",
    "raw_projection_records",
    "post_repair_CDS",
    "label_decision",
    "label_decision_reason",
    "raw_candidate_ids",
)


def _write_tsv(path, rows, columns):
    with open(path, "w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(
            handle, fieldnames=columns, delimiter="\t", lineterminator="\n", extrasaction="ignore"
        )
        writer.writeheader()
        writer.writerows(rows)


def _read_tsv(path):
    if not path:
        return []
    csv.field_size_limit(16 * 1024 * 1024)
    with open(path, encoding="utf-8-sig", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def _digest(path):
    result = hashlib.sha256()
    with open(path, "rb") as handle:
        for block in iter(lambda: handle.read(8 * 1024 * 1024), b""):
            result.update(block)
    return result.hexdigest()


def _length(blocks):
    return sum(b - a + 1 for a, b in blocks)


def _blocks_json(text):
    return [tuple(pair) for pair in json.loads(text)]


def _event_key(event):
    return event["kind"], tuple(sorted(event["genomic_positions"]))


def _metadata(line):
    fields = line.removeprefix("##PAF").lstrip("\t ").rstrip().split("\t")
    if len(fields) < 12:
        raise ValueError("Protein PAF requires 12 columns")
    qlen, qs, qe, start, end = (
        int(fields[1]),
        int(fields[2]),
        int(fields[3]),
        int(fields[7]),
        int(fields[8]),
    )
    if (
        fields[4] not in {"+", "-"}
        or not 0 <= qs < qe <= qlen
        or not 0 <= start < end <= int(fields[6])
    ):
        raise ValueError("Invalid protein PAF coordinates")
    tags = {
        k: v for k, _, v in (item.split(":", 2) for item in fields[12:] if item.count(":") >= 2)
    }
    ops = CIGAR.findall(tags.get("cg", ""))
    if not ops or "".join(n + op for n, op in ops) != tags.get("cg"):
        raise ValueError("Missing or invalid protein CIGAR")
    cursor, aa, blocks = 0, qs, []
    for text, op in ops:
        n = int(text)
        if n <= 0 or (op in "UV" and n < 3):
            raise ValueError("Invalid protein CIGAR operation")
        consume = n * 3 if op in "MD" else 0 if op == "I" else n
        parts = []
        if op in "MDFG":
            parts.append((cursor, cursor + consume - 1))
        elif op in "UV":
            left = 1 if op == "U" else 2
            parts.extend([(cursor, cursor + left - 1), (cursor + n - (3 - left), cursor + n - 1)])
        for a, b in parts:
            blocks.append(
                (start + a + 1, start + b + 1) if fields[4] == "+" else (end - b, end - a)
            )
        cursor += consume
        aa += n if op in "MI" else 1 if op in "GUV" else 0
    if cursor != end - start or aa != qe:
        raise ValueError("Protein CIGAR and PAF span disagree")
    return dict(
        alignment_id=f"{fields[0]}:{fields[5]}:{start + 1}-{end}:{fields[4]}",
        protein_id=fields[0],
        seqid=fields[5],
        target_length=int(fields[6]),
        strand=fields[4],
        start=start + 1,
        end=end,
        query_length=qlen,
        query_start=qs,
        query_end=qe,
        query_coverage=(qe - qs) / qlen,
        identity=int(fields[9]) / max(1, int(fields[10])),
        alignment_score=int(tags.get("AS", 0)),
        blocks=merged_intervals(blocks),
        possible_defect=(any(op in "FGD" for n, op in ops) or tags.get("st") != "0"),
        intact_projection=not any(op in "FG" for n, op in ops)
        and tags.get("st") == "0"
        and tags.get("fs", "0") == "0",
    )


def read_raw(paths, genome, options, genetic_code=1, excluded_contigs=()):
    """Stream once; decode genomic sequence only for qualifying defective hits."""
    seeds, controls, counts = [], [], Counter()
    genetic_codes = options.get("genetic_codes", {})
    seen = set()
    for item in paths:
        path, source = item if isinstance(item, tuple) else (item, "raw")
        with open_annotation_text(path) as handle:
            for line in handle:
                if not line.startswith("##PAF") and (
                    line.startswith("#") or len(line.split("\t")) < 12
                ):
                    continue
                counts["input_alignments"] += 1
                try:
                    meta = _metadata(line)
                except (ValueError, IndexError):
                    counts["invalid_alignment"] += 1
                    continue
                if meta["seqid"] in excluded_contigs:
                    counts["excluded_contig"] += 1
                    continue
                if len(genome.get(meta["seqid"], "")) != meta["target_length"]:
                    counts["genome_length_mismatch"] += 1
                    continue
                if (
                    meta["query_coverage"] < options["alignment_min_query_coverage"]
                    or meta["identity"] < options["alignment_min_identity"]
                    or meta["query_end"] - meta["query_start"] < options["minimum_aligned_aa"]
                    or meta["alignment_score"] <= 0
                ):
                    counts["below_alignment_threshold"] += 1
                    continue
                signature = (
                    meta["protein_id"],
                    meta["seqid"],
                    meta["strand"],
                    tuple(meta["blocks"]),
                    meta["query_start"],
                    meta["query_end"],
                )
                if signature in seen:
                    counts["duplicate_alignment"] += 1
                    continue
                seen.add(signature)
                meta["source"] = source
                code = genetic_codes.get(meta["seqid"], genetic_code)
                if not meta["possible_defect"] and code == 1:
                    controls.append(meta)
                    continue
                try:
                    hit = parse_paf(line, genome, code)
                except (ValueError, IndexError):
                    counts["invalid_sequence_projection"] += 1
                    continue
                if hit["analysis_status"] != "complete" or hit["sequence_quality"] != "unambiguous":
                    counts["unresolved_sequence_projection"] += 1
                    continue
                # A normal terminal stop is not a disabling event.
                events = [
                    event
                    for event in hit["defects"]
                    if event["kind"] in {"frameshift_F", "frameshift_G", "in_frame_stop"}
                    and (
                        event["kind"] != "in_frame_stop"
                        or event["protein_position"] < meta["query_length"]
                    )
                ]
                if not events:
                    counts["no_internal_disabling_event"] += 1
                    meta["intact_projection"] = True
                    controls.append(meta)
                    continue
                meta.update(events=events, sequence_quality=hit["sequence_quality"])
                seeds.append(meta)
    counts.update(
        qualified_defective_alignments=len(seeds), intact_control_alignments=len(controls)
    )
    return seeds, controls, dict(counts)


def _compatible(left, right, overlap, join_gap, event_overlap=1.0):
    if left["seqid"] != right["seqid"] or left["strand"] != right["strand"]:
        return False
    fraction = overlap_bases(left["blocks"], right["blocks"]) / max(
        1, _length(left["blocks"]), _length(right["blocks"])
    )
    if fraction >= overlap:
        return True
    if fraction >= event_overlap and (
        {_event_key(e) for e in left.get("events", [])}
        & {_event_key(e) for e in right.get("events", [])}
    ):
        return True
    if left["protein_id"] != right["protein_id"]:
        return False
    a, b = sorted((left, right), key=lambda row: row["query_start"])
    qgap = b["query_start"] - a["query_end"]
    gap = b["start"] - a["end"] - 1 if a["strand"] == "+" else a["start"] - b["end"] - 1
    return 0 <= qgap <= 100 and 0 <= gap <= join_gap


def cluster_seeds(seeds, options):
    """Representative-based clustering prevents long transitive overlap bridges."""
    groups, index = [], defaultdict(set)
    for seed in sorted(seeds, key=lambda row: (-row["alignment_score"], row["alignment_id"])):
        choices = set()
        for block in range(
            max(0, seed["start"] - options["fragment_join_gap"]) // BIN,
            (seed["end"] + options["fragment_join_gap"]) // BIN + 1,
        ):
            choices.update(index.get((seed["seqid"], seed["strand"], block), ()))
        compatible = [
            i
            for i in choices
            if _compatible(
                groups[i][0],
                seed,
                options["cluster_overlap"],
                options["fragment_join_gap"],
                options["event_cluster_overlap"],
            )
        ]
        if compatible:
            # Exactly one group: a new alignment cannot bridge existing loci.
            selected = max(
                compatible,
                key=lambda i: (overlap_bases(groups[i][0]["blocks"], seed["blocks"]), -i),
            )
            groups[selected].append(seed)
        else:
            selected = len(groups)
            groups.append([seed])
            for block in range(seed["start"] // BIN, seed["end"] // BIN + 1):
                index[(seed["seqid"], seed["strand"], block)].add(selected)
    return groups


def read_models(path):
    genes, transcripts, children = {}, {}, defaultdict(lambda: defaultdict(list))
    if not path:
        return genes, transcripts
    with open_annotation_text(path) as handle:
        for line in handle:
            if line.startswith("#"):
                continue
            fields = line.rstrip().split("\t")
            if len(fields) != 9:
                continue
            attrs = parse_attributes(fields[8])
            if fields[2] in {"gene", "pseudogene"}:
                genes[attrs["ID"]] = dict(
                    seqid=fields[0],
                    start=int(fields[3]),
                    end=int(fields[4]),
                    strand=fields[6],
                    exons=[],
                )
            elif fields[2] in {"mRNA", "transcript", "lnc_RNA", "pseudogenic_transcript"}:
                transcripts[attrs["ID"]] = dict(
                    seqid=fields[0],
                    strand=fields[6],
                    gene=attrs.get("Parent", ""),
                    exons=[],
                    cds=[],
                )
            elif fields[2] in {"exon", "CDS"}:
                for parent in attrs.get("Parent", "").split(","):
                    children[parent][fields[2]].append((int(fields[3]), int(fields[4])))
    for tid, model in transcripts.items():
        model["exons"] = merged_intervals(children[tid]["exon"])
        model["cds"] = merged_intervals(children[tid]["CDS"])
        if model["gene"] in genes:
            genes[model["gene"]]["exons"].extend(model["exons"])
    for gene in genes.values():
        gene["exons"] = merged_intervals(gene["exons"])
    return genes, transcripts


def project_pseudogene_labels(path, *, stale_only=False):
    """Identify labels written by the classical labeler or an earlier catalog."""
    legacy, discovered = set(), set()
    if path:
        with open_annotation_text(path) as handle:
            for line in handle:
                if line.startswith("##FASTA"):
                    raise ValueError("Embedded FASTA is not supported in the annotation input")
                if line.startswith("#") or not any(
                    tag in line for tag in ("processed_pseudogene", "candidate_status=supported_pseudogene")
                ):
                    continue
                fields = line.rstrip().split("\t")
                if len(fields) != 9:
                    continue
                attrs = parse_attributes(fields[8])
                identifier = attrs.get("ID", "")
                if attrs.get("candidate_status") == "supported_pseudogene" and (
                    not stale_only or ("PGRAW_" in identifier and attrs.get("independent_DNA_support") != "confirmed")
                ):
                    discovered.add(identifier)
                if attrs.get("pseudo") == "true" and any(
                    attrs.get(key) == "processed_pseudogene"
                    for key in ("gene_biotype", "transcript_biotype", "biotype")
                ) and (not stale_only or (fields[1] == "Evidence" and "geneID" in attrs)):
                    legacy.add(identifier)
    return legacy, discovered


def external_cds_models(paths, genome):
    models = {}
    for source, path in enumerate(paths, 1):
        found = False
        with open_annotation_text(path) as handle:
            for line in handle:
                if line.startswith("##FASTA"):
                    break
                fields = line.rstrip().split("\t")
                if line.startswith("#") or len(fields) != 9 or fields[2] != "CDS":
                    continue
                seqid, strand = fields[0], fields[6]
                start, end = int(fields[3]), int(fields[4])
                if strand not in {"+", "-"} or not 1 <= start <= end <= len(genome.get(seqid, "")):
                    raise ValueError(f"External CDS does not match the target genome: {path}: {seqid}:{start}-{end}:{strand}")
                attrs = parse_attributes(fields[8])
                name = attrs.get("Parent") or attrs.get("transcript_id") or attrs.get("ID") or f"{start}-{end}"
                identifier = f"external_CDS:{source}:{seqid}:{strand}:{name}"
                model = models.setdefault(identifier, dict(seqid=seqid, strand=strand, cds=[]))
                model["cds"].append((start, end))
                found = True
        if not found:
            raise ValueError(f"No CDS features found in coding annotation: {path}")
    for model in models.values():
        model["cds"] = merged_intervals(model["cds"])
    return models


def nominate(groups, controls, transcripts, options, external_cds):
    control_bins, cds_bins = defaultdict(set), defaultdict(set)
    for i, control in enumerate(controls):
        for block in range(control["start"] // BIN, control["end"] // BIN + 1):
            control_bins[(control["seqid"], control["strand"], block)].add(i)
    coding_models = transcripts | external_cds
    for tid, model in coding_models.items():
        for a, b in model["cds"]:
            for block in range(a // BIN, b // BIN + 1):
                cds_bins[(model["seqid"], model["strand"], block)].add(tid)
    candidates = []
    for group in groups:
        anchor = group[0]
        blocks = merged_intervals([part for hit in group for part in hit["blocks"]])
        events, event_support = {}, defaultdict(set)
        for hit in group:
            for event in hit["events"]:
                key = _event_key(event)
                events[key] = event
                event_support[key].add(hit["protein_id"])
        local = set()
        for block in range(blocks[0][0] // BIN, blocks[-1][1] // BIN + 1):
            local.update(control_bins.get((anchor["seqid"], anchor["strand"], block), ()))
        intact = {
            controls[i]["protein_id"]
            for i in local
            if controls[i]["intact_projection"]
            and (
                _compatible(anchor, controls[i], options["cluster_overlap"], 1)
                or any(all(any(a <= pos <= b for a, b in controls[i]["blocks"]) for pos in positions)
                       for _, positions in events)
            )
        }
        proteins = {hit["protein_id"] for hit in group}
        denominator = len(proteins | intact)
        best_support = max(map(len, event_support.values()))
        consensus = best_support / max(1, denominator)
        conflicts = set()
        for a, b in blocks:
            for block in range(a // BIN, b // BIN + 1):
                for tid in cds_bins.get((anchor["seqid"], anchor["strand"], block), ()):
                    if overlap_bases(blocks, coding_models[tid]["cds"]):
                        conflicts.add(tid)
        external_conflicts = conflicts & external_cds.keys()
        reasons = []
        if conflicts - external_conflicts:
            reasons.append("existing_coding_CDS_overlap")
        if external_conflicts:
            reasons.append("external_coding_CDS_overlap")
        if intact:
            reasons.append("competing_intact_raw_projection")
        if best_support < options["minimum_protein_support"]:
            reasons.append("insufficient_distinct_protein_support")
        if consensus < options["minimum_consensus"]:
            reasons.append("inconsistent_disabling_event")
        signature = json.dumps([anchor["seqid"], anchor["strand"], blocks], separators=(",", ":"))
        identifier = "PGRAW_" + hashlib.sha256(signature.encode()).hexdigest()[:16]
        row = dict(
            candidate_gene_id=identifier,
            candidate_transcript_id=identifier + ".t1",
            classification="pseudogene_candidate",
            candidate_reason="raw_protein_genome_disabling_event",
            candidate_source=",".join(sorted({hit["source"] for hit in group})),
            seqid=anchor["seqid"],
            start=blocks[0][0],
            end=blocks[-1][1],
            strand=anchor["strand"],
            aligned_blocks=json.dumps(blocks, separators=(",", ":")),
            parent_protein_ids=",".join(sorted(proteins)),
            query_coverage=max(hit["query_coverage"] for hit in group),
            identity=max(hit["identity"] for hit in group),
            protein_support=best_support,
            event_consensus=consensus,
            disabling_events=json.dumps(
                [
                    dict(events[key], supporting_proteins=sorted(event_support[key]),
                         protein_consensus=len(event_support[key]) / denominator)
                    for key in sorted(events)
                ],
                separators=(",", ":"),
            ),
            coding_conflicts=",".join(sorted(conflicts - external_conflicts)),
            external_CDS_conflicts=",".join(sorted(external_conflicts)),
            raw_intact_conflicts=",".join(sorted(intact)),
            raw_projection_records=json.dumps(
                [
                    {
                        key: hit[key]
                        for key in (
                            "alignment_id",
                            "protein_id",
                            "source",
                            "query_length",
                            "query_start",
                            "query_end",
                            "query_coverage",
                            "identity",
                            "blocks",
                            "events",
                        )
                    }
                    for hit in group
                ],
                separators=(",", ":"),
            ),
            post_repair_CDS=json.dumps(
                {tid: coding_models[tid]["cds"] for tid in sorted(conflicts)}, separators=(",", ":")
            ),
            label_decision="review",
            label_decision_reason=";".join(reasons),
            raw_candidate_ids=identifier,
        )
        candidates.append(row)
    return sorted(
        candidates,
        key=lambda row: (row["seqid"], row["start"], row["end"], row["candidate_gene_id"]),
    )


def audit_dna_support(rows, bam, bam_index, genome, options, bam_contigs):
    eligible = []
    for row in rows:
        if row["label_decision_reason"]:
            continue
        events = json.loads(row["disabling_events"])
        qualifying = [event for event in events
                      if len(event["supporting_proteins"]) >= options["minimum_protein_support"]
                      and event["protein_consensus"] >= options["minimum_consensus"]]
        eligible.append((row, events, qualifying))
    support = read_support(bam, bam_index, genome, [
        (row["seqid"], _event_key(event)[1])
        for row, _, qualifying in eligible if row["seqid"] in bam_contigs for event in qualifying
    ]) if bam else {}
    for row, events, qualifying in eligible:
        confirmed = informative = False
        for event in qualifying:
            matching, total = support.get((row["seqid"], _event_key(event)[1]), (0, 0))
            if bam:
                event.update(dna_matching_templates=matching, dna_informative_templates=total)
            informative |= total > 0
            confirmed |= matching >= MIN_READS and matching / total >= MIN_FRACTION
        row["disabling_events"] = json.dumps(events, separators=(",", ":"))
        if confirmed:
            row.update(label_decision="supported_pseudogene",
                       label_decision_reason="validated_disabling_event_with_independent_DNA_support")
        elif not bam:
            row["label_decision_reason"] = "independent_DNA_evidence_unavailable"
        elif row["seqid"] not in bam_contigs:
            row["label_decision_reason"] = "independent_DNA_contig_missing"
        elif not informative:
            row["label_decision_reason"] = "no_informative_independent_DNA_templates"
        else:
            row["label_decision_reason"] = "insufficient_independent_DNA_support"


def merge_catalog(legacy, audit, raw, genes, transcripts, overlap=0.8, event_overlap=0.5):
    audit_index = {(r.get("candidate_gene_id"), r.get("candidate_transcript_id")): r for r in audit}
    catalog = []
    for row in legacy:
        merged = dict(
            row,
            **audit_index.get(
                (row.get("candidate_gene_id"), row.get("candidate_transcript_id")), {}
            ),
        )
        gene = genes.get(row["candidate_gene_id"])
        if gene:
            merged.update({key: gene[key] for key in ("seqid", "start", "end", "strand")})
        transcript = transcripts.get(row["candidate_transcript_id"], {})
        merged["aligned_blocks"] = json.dumps(transcript.get("exons", []), separators=(",", ":"))
        merged["candidate_source"] = "blastp"
        decision, reason = pseudogene_label_decision(merged)
        merged["legacy_audit_decision"] = decision
        merged["legacy_audit_reason"] = reason
        if decision == "processed_pseudogene":
            decision, reason = "review", "awaiting_validated_genomic_disabling_event"
        merged.update(label_decision=decision, label_decision_reason=reason)
        catalog.append(merged)
    appended = []
    for row in raw:
        blocks = _blocks_json(row["aligned_blocks"])
        matches = []
        for candidate in catalog:
            if not candidate.get("candidate_source", "").startswith("blastp") or (
                candidate.get("seqid"),
                candidate.get("strand"),
            ) != (row["seqid"], row["strand"]):
                continue
            other = _blocks_json(candidate.get("aligned_blocks", "[]"))
            fraction = overlap_bases(blocks, other) / max(1, _length(blocks), _length(other))
            shared_event_region = any(
                a <= position <= b
                for event in json.loads(row["disabling_events"])
                for position in event["genomic_positions"]
                for a, b in other
            )
            if fraction >= overlap or (fraction >= event_overlap and shared_event_region):
                matches.append(candidate)
        if matches:
            if row["label_decision"] == "supported_pseudogene" and any(
                match["legacy_audit_decision"] == "retain_coding"
                or match["legacy_audit_reason"] == "conflicting_coding_support" for match in matches
            ):
                row.update(label_decision="review", label_decision_reason="conflicting_legacy_coding_support")
            target = max(
                matches, key=lambda r: overlap_bases(blocks, _blocks_json(r["aligned_blocks"]))
            )
            sources = set(target["candidate_source"].split(",")) | set(
                row["candidate_source"].split(",")
            )
            target["candidate_source"] = "blastp," + ",".join(sorted(sources - {"blastp"}))
            for key, values in [
                ("raw_candidate_ids", row["candidate_gene_id"]),
                ("parent_protein_ids", row["parent_protein_ids"]),
                ("coding_conflicts", row["coding_conflicts"]),
                ("external_CDS_conflicts", row["external_CDS_conflicts"]),
                ("raw_intact_conflicts", row["raw_intact_conflicts"]),
                ("raw_label_decision", row["label_decision"]),
            ]:
                target[key] = ",".join(
                    sorted(set(filter(None, target.get(key, "").split(",") + values.split(","))))
                )
            for key in ("disabling_events", "raw_projection_records"):
                records = json.loads(target.get(key) or "[]") + json.loads(row[key])
                unique = {json.dumps(record, sort_keys=True): record for record in records}
                target[key] = json.dumps(list(unique.values()), separators=(",", ":"))
            cds = json.loads(target.get("post_repair_CDS") or "{}")
            cds.update(json.loads(row["post_repair_CDS"]))
            target["post_repair_CDS"] = json.dumps(cds, separators=(",", ":"))
            target["raw_label_decision_reason"] = ";".join(
                sorted(
                    set(
                        filter(
                            None,
                            target.get("raw_label_decision_reason", "").split(";")
                            + row["label_decision_reason"].split(";"),
                        )
                    )
                )
            )
            if row["label_decision"] == "supported_pseudogene":
                target.update({key: row[key] for key in (
                    "label_decision", "label_decision_reason", "protein_support", "event_consensus",
                )})
        else:
            catalog.append(row)
        if row["label_decision"] == "supported_pseudogene":
            appended.append(row)
    return catalog, appended


def candidate_gff(rows, supported_only=False):
    for row in rows:
        supported = row["label_decision"] == "supported_pseudogene"
        if supported_only and not supported:
            continue
        gid, tid = row["candidate_gene_id"], row["candidate_transcript_id"]
        extra = (
            f"candidate_status={row['label_decision']};candidate_source={row['candidate_source']}"
        )
        if supported:
            extra += ";gene_biotype=pseudogene;pseudo=true;independent_DNA_support=confirmed"
        # The locus merger rebuilds gene roots; a standalone pseudogene feature
        # would survive as an orphan in addition to that rebuilt locus.
        feature = "gene"
        transcript = "pseudogenic_transcript" if supported else "transcript"
        prefix = [
            row["seqid"],
            "OrionGeno",
            feature,
            str(row["start"]),
            str(row["end"]),
            ".",
            row["strand"],
            ".",
        ]
        yield "\t".join(prefix + [f"ID={gid};{extra}"]) + "\n"
        prefix[2] = transcript
        yield "\t".join(prefix + [f"ID={tid};Parent={gid};{extra}"]) + "\n"
        for i, (a, b) in enumerate(json.loads(row["aligned_blocks"]), 1):
            prefix[2:5] = ["exon", str(a), str(b)]
            yield "\t".join(prefix + [f"ID={tid}.exon{i};Parent={tid}"]) + "\n"


def run_discovery(
    *,
    genome_path,
    raw_paths,
    models,
    prefix,
    search_paths=(),
    legacy_candidates=None,
    legacy_audit=None,
    annotation=None,
    dna_bam=None,
    coding_paths=(),
    options=None,
    genetic_code=None,
    excluded_contigs=(),
    mito_contigs=None,
    decoded_alignments=None,
):
    options = resolve_pseudogene_config(options)
    excluded_contigs = sorted(set(excluded_contigs) | set(options["excluded_contigs"]))
    source_paths = [(path, "raw") for path in raw_paths] + [
        (path, "search") for path in search_paths
    ]
    prefix = Path(prefix)
    prefix.parent.mkdir(parents=True, exist_ok=True)
    annotation_input = annotation or models
    bam_index = dna_index_path(dna_bam) if dna_bam else None
    genome = {}
    bam_contigs, bam_validation = set(), None
    if (source_paths or dna_bam or coding_paths or mito_contigs
            or genetic_code is not None or options["genetic_codes"] or decoded_alignments is not None):
        genome, excluded_contigs = load_pseudogene_genome(
            genome_path, options["genetic_codes"], genetic_code, excluded_contigs, mito_contigs
        )
    if dna_bam:
        bam_contigs, bam_validation = validate_dna_bam(dna_bam, bam_index, genome)
    legacy_ids, discovered_ids = project_pseudogene_labels(annotation_input)
    if models and models != annotation_input and any(project_pseudogene_labels(models)):
        raise ValueError("Re-evaluating generated pseudogene labels requires pre-label models (--models)")
    if legacy_ids or discovered_ids:
        if not models or models == annotation_input:
            raise ValueError("Re-evaluating generated pseudogene labels requires pre-label models (--models)")
        annotation_input = models
    genes, transcripts = read_models(models or annotation_input)
    if legacy_ids - genes.keys() - transcripts.keys():
        raise ValueError("Pre-label models are missing IDs from the old pseudogene annotation")
    coding_transcripts = transcripts
    if models and annotation_input and annotation_input != models:
        _, extra_transcripts = read_models(annotation_input)
        coding_transcripts = transcripts | {"annotation:" + tid: model for tid, model in extra_transcripts.items()}
    seeds, controls, stats = [], [], {}
    if decoded_alignments is not None:
        cached_seeds, cached_controls, stats = decoded_alignments
        excluded = set(excluded_contigs)
        seeds = [hit for hit in cached_seeds if hit["seqid"] not in excluded]
        controls = [hit for hit in cached_controls if hit["seqid"] not in excluded]
    elif source_paths:
        seeds, controls, stats = read_raw(
            source_paths, genome, options, genetic_code or 1, excluded_contigs
        )
    groups = cluster_seeds(seeds, options)
    raw = nominate(groups, controls, coding_transcripts, options, external_cds_models(coding_paths, genome))
    audit_dna_support(raw, dna_bam, bam_index, genome, options, bam_contigs)
    catalog, appended = merge_catalog(
        _read_tsv(legacy_candidates),
        _read_tsv(legacy_audit),
        raw,
        genes,
        transcripts,
        options["cluster_overlap"],
        options["event_cluster_overlap"],
    )
    columns = list(RAW_COLUMNS)
    for row in catalog:
        columns.extend(k for k in row if k not in columns)
    _write_tsv(str(prefix) + ".candidates.tsv", catalog, columns)
    selected = [
        row
        for row in catalog
        if row["candidate_source"].startswith("blastp")
        or row["label_decision"] == "supported_pseudogene"
    ]
    _write_tsv(str(prefix) + ".selected.tsv", selected, columns)
    _write_tsv(str(prefix) + ".raw.tsv", raw, RAW_COLUMNS)
    event_rows = [
        dict(candidate_gene_id=r["candidate_gene_id"], seqid=r["seqid"], strand=r["strand"], **e)
        for r in raw
        for e in json.loads(r["disabling_events"])
    ]
    _write_tsv(
        str(prefix) + ".events.tsv",
        event_rows,
        [
            "candidate_gene_id",
            "seqid",
            "strand",
            "kind",
            "genomic_positions",
            "protein_position",
            "supporting_proteins",
            "protein_consensus",
            "dna_matching_templates",
            "dna_informative_templates",
        ],
    )
    with open(str(prefix) + ".models.gff3", "w", encoding="utf-8", newline="") as handle:
        handle.write("##gff-version 3\n")
        handle.writelines(candidate_gff(raw))
    with open(str(prefix) + ".gff3", "w", encoding="utf-8", newline="") as handle:
        last_line = ""
        if annotation_input:
            with open_annotation_text(annotation_input) as source:
                for line in source:
                    if line.startswith("##FASTA"):
                        raise ValueError("Embedded FASTA is not supported in the annotation input")
                    handle.write(line)
                    last_line = line
        else:
            handle.write("##gff-version 3\n")
        if appended and last_line and not last_line.endswith(("\r", "\n")):
            handle.write("\n")
        handle.writelines(candidate_gff(appended, supported_only=True))
    summary = dict(
        reference_annotation_used=bool(coding_paths),
        reference_pseudogene_labels_used=False,
        external_cds_protection_used=bool(coding_paths),
        external_cds_protection_sources=[str(path) for path in coding_paths],
        dna_bam_validation=bam_validation,
        options=options,
        genetic_code=genetic_code or 1,
        genetic_codes=options["genetic_codes"],
        excluded_contigs=list(excluded_contigs),
        input_alignment_statistics=stats,
        raw_candidate_loci=len(raw),
        raw_decisions=dict(Counter(row["label_decision"] for row in raw)),
        canonical_candidate_loci=len(catalog),
        selected_candidate_loci=len(selected),
        newly_appended_pseudogene_loci=len(appended),
        legacy_labeled_feature_ids_rebuilt=len(legacy_ids),
        prior_discovery_feature_ids_rebuilt=len(discovered_ids),
        existing_coding_features_preserved=True,
        support_definition="Distinct protein IDs nominate an event. Independent DNA read templates must corroborate its assembly allele.",
        minimum_dna_matching_templates=MIN_READS,
        minimum_dna_matching_fraction=MIN_FRACTION,
        sources=[
            dict(path=str(p), sha256=_digest(p))
            for p in [
                genome_path,
                *raw_paths,
                *search_paths,
                models,
                legacy_candidates,
                legacy_audit,
                annotation,
                dna_bam,
                bam_index,
                *coding_paths,
                mito_contigs,
            ]
            if p
        ],
    )
    Path(str(prefix) + ".manifest.json").write_text(
        json.dumps(summary, indent=2) + "\n", encoding="utf-8"
    )
    return summary


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--genome", required=True)
    parser.add_argument("--raw", action="append", default=[])
    parser.add_argument("--search-raw", action="append", default=[])
    parser.add_argument("--models")
    parser.add_argument("--annotation")
    parser.add_argument("--legacy-candidates")
    parser.add_argument("--legacy-audit")
    parser.add_argument("--dna-bam", help="Indexed independent genomic DNA BAM mapped to --genome")
    parser.add_argument("--coding-gff", action="append", default=[], help="Additional CDS protection in target coordinates")
    parser.add_argument("--output-prefix", required=True)
    parser.add_argument("--config-json", default="{}")
    parser.add_argument("--genetic-code", type=int, help="Explicit fallback NCBI translation table")
    parser.add_argument("--mito-contigs", help="Mitochondrial sequence IDs, one per line")
    parser.add_argument("--exclude-contig", action="append", default=[])
    args = parser.parse_args(argv)
    print(
        json.dumps(
            run_discovery(
                genome_path=args.genome,
                raw_paths=args.raw,
                models=args.models,
                prefix=args.output_prefix,
                search_paths=args.search_raw,
                legacy_candidates=args.legacy_candidates,
                legacy_audit=args.legacy_audit,
                annotation=args.annotation,
                dna_bam=args.dna_bam,
                coding_paths=args.coding_gff,
                options=json.loads(args.config_json),
                genetic_code=args.genetic_code,
                excluded_contigs=args.exclude_contig,
                mito_contigs=args.mito_contigs,
            ),
            indent=2,
        )
    )


if __name__ == "__main__":
    main()
