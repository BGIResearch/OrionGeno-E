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
from .evidence_tools.fasta_io import load_genome
from .lncrna_candidates import merged_intervals, overlap_bases
from .protein_genome_audit import CIGAR, parse_paf
from .pseudogene_config import resolve_pseudogene_config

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
                if not meta["possible_defect"]:
                    controls.append(meta)
                    continue
                try:
                    hit = parse_paf(line, genome, genetic_code)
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
                compatible, key=lambda i: overlap_bases(groups[i][0]["blocks"], seed["blocks"])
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


def nominate(groups, controls, transcripts, options):
    control_bins, cds_bins = defaultdict(set), defaultdict(set)
    for i, control in enumerate(controls):
        for block in range(control["start"] // BIN, control["end"] // BIN + 1):
            control_bins[(control["seqid"], control["strand"], block)].add(i)
    for tid, model in transcripts.items():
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
            and _compatible(anchor, controls[i], options["cluster_overlap"], 1)
        }
        proteins = {hit["protein_id"] for hit in group}
        denominator = len(proteins | intact)
        best_support = max(map(len, event_support.values()))
        consensus = best_support / max(1, denominator)
        conflicts = set()
        for a, b in blocks:
            for block in range(a // BIN, b // BIN + 1):
                for tid in cds_bins.get((anchor["seqid"], anchor["strand"], block), ()):
                    if overlap_bases(blocks, transcripts[tid]["cds"]):
                        conflicts.add(tid)
        reasons = []
        if conflicts:
            reasons.append("existing_coding_CDS_overlap")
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
                    dict(events[key], supporting_proteins=sorted(event_support[key]))
                    for key in sorted(events)
                ],
                separators=(",", ":"),
            ),
            coding_conflicts=",".join(sorted(conflicts)),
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
                {tid: transcripts[tid]["cds"] for tid in sorted(conflicts)}, separators=(",", ":")
            ),
            label_decision="review" if reasons else "supported_pseudogene",
            label_decision_reason=";".join(reasons)
            if reasons
            else "validated_raw_disabling_event_consensus",
            raw_candidate_ids=identifier,
        )
        candidates.append(row)
    return sorted(
        candidates,
        key=lambda row: (row["seqid"], row["start"], row["end"], row["candidate_gene_id"]),
    )


def merge_catalog(legacy, audit, raw, genes, overlap=0.8, event_overlap=0.5):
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
            merged["aligned_blocks"] = json.dumps(gene["exons"], separators=(",", ":"))
        merged["candidate_source"] = "blastp"
        if not merged.get("label_decision"):
            from .evidence_tools.streams.pseudogene import pseudogene_label_decision

            merged["label_decision"], merged["label_decision_reason"] = pseudogene_label_decision(
                merged
            )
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
            # An independent raw hit never silently overrides a coding decision.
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
            extra += ";gene_biotype=pseudogene;pseudo=true"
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
    options=None,
    genetic_code=1,
    excluded_contigs=(),
    decoded_alignments=None,
):
    options = resolve_pseudogene_config(options)
    excluded_contigs = sorted(set(excluded_contigs) | set(options["excluded_contigs"]))
    source_paths = [(path, "raw") for path in raw_paths] + [
        (path, "search") for path in search_paths
    ]
    prefix = Path(prefix)
    prefix.parent.mkdir(parents=True, exist_ok=True)
    genes, transcripts = read_models(models)
    seeds, controls, stats = [], [], {}
    if decoded_alignments is not None:
        seeds, controls, stats = decoded_alignments
    elif source_paths:
        with open_annotation_text(genome_path) as handle:
            genome = load_genome(handle)
        seeds, controls, stats = read_raw(
            source_paths, genome, options, genetic_code, excluded_contigs
        )
    groups = cluster_seeds(seeds, options)
    raw = nominate(groups, controls, transcripts, options)
    catalog, appended = merge_catalog(
        _read_tsv(legacy_candidates),
        _read_tsv(legacy_audit),
        raw,
        genes,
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
        ],
    )
    with open(str(prefix) + ".models.gff3", "w", encoding="utf-8", newline="") as handle:
        handle.write("##gff-version 3\n")
        handle.writelines(candidate_gff(raw))
    with open(str(prefix) + ".gff3", "w", encoding="utf-8", newline="") as handle:
        last_line = ""
        if annotation or models:
            with open_annotation_text(annotation or models) as source:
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
        reference_annotation_used=False,
        options=options,
        genetic_code=genetic_code,
        excluded_contigs=list(excluded_contigs),
        input_alignment_statistics=stats,
        raw_candidate_loci=len(raw),
        raw_decisions=dict(Counter(row["label_decision"] for row in raw)),
        canonical_candidate_loci=len(catalog),
        selected_candidate_loci=len(selected),
        newly_appended_pseudogene_loci=len(appended),
        existing_coding_features_preserved=True,
        support_definition="Distinct protein IDs supporting the same genomic event; not independent experiments or orthology.",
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
    parser.add_argument("--output-prefix", required=True)
    parser.add_argument("--config-json", default="{}")
    parser.add_argument("--genetic-code", type=int, default=1)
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
                options=json.loads(args.config_json),
                genetic_code=args.genetic_code,
                excluded_contigs=args.exclude_contig,
            ),
            indent=2,
        )
    )


if __name__ == "__main__":
    main()
