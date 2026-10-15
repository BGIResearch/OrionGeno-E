"""Per-sample transcript coverage, abundance, and junction counts."""

from bisect import bisect_right
from collections import defaultdict
from pathlib import Path
import math
import re
from .common import annotation_models


def union(intervals):
    merged = []
    for a, b in sorted(set(intervals)):
        if merged and a <= merged[-1][1] + 1:
            merged[-1] = (merged[-1][0], max(b, merged[-1][1]))
        else:
            merged.append((a, b))
    return merged


def overlap(a, b):
    i = j = total = 0
    while i < len(a) and j < len(b):
        total += max(0, min(a[i][1], b[j][1]) - max(a[i][0], b[j][0]) + 1)
        if a[i][1] < b[j][1]:
            i += 1
        else:
            j += 1
    return total


def introns(exons):
    ordered = sorted(set(exons))
    return [(first[1], second[0] - 1) for first, second in zip(ordered, ordered[1:])]


def parse_gtf(path):
    models = {}
    children = defaultdict(list)
    with Path(path).open() as stream:
        for line in stream:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) != 9 or f[2] not in ["transcript", "exon"]:
                continue
            attrs = dict(re.findall('(\\S+)\\s+"([^"]*)"', f[8]))
            tid = attrs["transcript_id"]
            if f[2] == "transcript":
                if not tid not in models:
                    raise ValueError("Invalid feature input: tid not in models")
                value = attrs.get("TPM")
                models[tid] = {
                    "seq": f[0],
                    "strand": f[6],
                    "tpm": float(value) if value is not None else None,
                }
            else:
                children[tid].append((int(f[3]), int(f[4])))
    for tid, m in models.items():
        m["exon"] = union(children[tid])
        if not m["exon"]:
            raise ValueError((path, tid))
        m["introns"] = set(introns(m["exon"]))
    return models


class Index:
    def __init__(self, models):
        groups = defaultdict(list)
        for tid, m in models.items():
            exons = m["exon"]
            groups[m["seq"], m["strand"]].append((exons[0][0], exons[-1][1], tid))
        self.groups = {}
        for key, rows in groups.items():
            rows.sort()
            maximum = []
            current = 0
            for _, end, _ in rows:
                current = max(current, end)
                maximum.append(current)
            self.groups[key] = (rows, [r[0] for r in rows], maximum)

    def query(self, chrom, strand, start, end):
        if (chrom, strand) not in self.groups:
            return
        rows, starts, maximum = self.groups[chrom, strand]
        i = bisect_right(starts, end) - 1
        while i >= 0 and maximum[i] >= start:
            if rows[i][1] >= start:
                yield rows[i][2]
            i -= 1


def junctions(path):
    result = defaultdict(int)
    with Path(path).open() as stream:
        for line in stream:
            if not line.strip() or line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if not len(f) >= 6:
                raise ValueError("Invalid feature input: len(f) >= 6")
            start, end, count = (int(f[1]), int(f[2]), int(f[4]))
            if not (start >= 0 and end >= start and (count >= 0)):
                raise ValueError(
                    "Invalid feature input: start >= 0 and end >= start and (count >= 0)"
                )
            result[f[0], f[5], start, end] += count
    return result


def extract_rna(query, paths):
    if not paths:
        raise ValueError("RNA feature extraction requires at least one sample.")
    models = annotation_models(query)
    candidates = {
        tid: {
            "model": m,
            "cds": union(m["CDS"]),
            "introns": introns(m["exon"] or m["CDS"]),
            "samples": [],
            "reads": [0] * len(introns(m["exon"] or m["CDS"])),
            "breadth": [0] * len(introns(m["exon"] or m["CDS"])),
        }
        for tid, m in models.items()
        if m["CDS"]
    }
    diagnostics = []
    for sample_index, sample_input in enumerate(paths, 1):
        gtf, beds = (sample_input["gtf"], sample_input.get("junctions", []))
        transcripts = parse_gtf(gtf)
        index = Index(transcripts)
        counts = defaultdict(int)
        for bed in beds:
            for key, count in junctions(bed).items():
                counts[key] += count
        rna_introns = {
            (m["seq"], m["strand"], a, b) for m in transcripts.values() for a, b in m["introns"]
        }
        exact = sum((key in counts for key in rna_introns))
        shifted = {
            shift: sum(
                ((c, strand, a + shift, b + shift) in counts for c, strand, a, b in rna_introns)
            )
            for shift in [-1, 1]
        }
        diagnostics.append(
            {
                "sample": sample_index,
                "transcripts": len(transcripts),
                "junction_keys": len(counts),
                "assembled_intron_keys": len(rna_introns),
                "exact_junction_matches": exact,
                "shifted_junction_matches": shifted,
            }
        )
        for tid, candidate in candidates.items():
            m, cds, ints = (candidate["model"], candidate["cds"], candidate["introns"])
            nt = sum((b - a + 1 for a, b in cds))
            sample = {}
            for label, strand in [("stranded", m["strand"]), ("unknown_strand", ".")]:
                best = (0.0, -1.0, "")
                weighted_tpm = 0.0
                full_chain_tpm = 0.0
                quant_seen = False
                for rid in index.query(m["seq"], strand, cds[0][0], cds[-1][1]):
                    r = transcripts[rid]
                    covered = overlap(cds, r["exon"]) / nt
                    if covered <= 0:
                        continue
                    tpm = r["tpm"]
                    quant_seen |= tpm is not None
                    value = tpm if tpm is not None else -1.0
                    best = max(best, (covered, value, rid))
                    if tpm is not None:
                        weighted_tpm = max(weighted_tpm, covered * tpm)
                        if ints and set(ints) <= r["introns"]:
                            full_chain_tpm = max(full_chain_tpm, tpm)
                sample[label + "_coverage"] = best[0]
                sample[label + "_best_rna"] = best[2]
                sample[label + "_weighted_tpm"] = weighted_tpm
                sample[label + "_full_chain_tpm"] = full_chain_tpm
                sample[label + "_quant_seen"] = quant_seen
            observed = [counts.get((m["seq"], m["strand"], a, b), 0) for a, b in ints]
            unknown = [counts.get((m["seq"], ".", a, b), 0) for a, b in ints]
            for j, count in enumerate(observed):
                candidate["reads"][j] += count
                candidate["breadth"][j] += count > 0
            sample["all_junctions_seen"] = bool(observed) and min(observed) > 0
            sample["unknown_strand_junctions_seen"] = sum((n > 0 for n in unknown))
            candidate["samples"].append(sample)
    rows = []
    for tid, candidate in candidates.items():
        samples, counts, breadth = (candidate["samples"], candidate["reads"], candidate["breadth"])
        row = {"transcript_id": tid, "rna_sample_count": len(paths)}
        for label in ["stranded", "unknown_strand"]:
            coverage = [s[label + "_coverage"] for s in samples]
            tpm = [s[label + "_weighted_tpm"] for s in samples]
            row.update(
                {
                    f"rna_{label}_cds_coverage_max": max(coverage),
                    f"rna_{label}_cds_coverage_mean": sum(coverage) / len(paths),
                    f"rna_{label}_coverage80_sample_fraction": sum((x >= 0.8 for x in coverage))
                    / len(paths),
                    f"rna_{label}_weighted_log_tpm_max": max((math.log1p(x) for x in tpm)),
                    f"rna_{label}_weighted_log_tpm_mean": sum((math.log1p(x) for x in tpm))
                    / len(paths),
                    f"rna_{label}_full_chain_log_tpm_max": math.log1p(
                        max((s[label + "_full_chain_tpm"] for s in samples))
                    ),
                    f"rna_{label}_quant_seen_sample_fraction": sum(
                        (s[label + "_quant_seen"] for s in samples)
                    )
                    / len(paths),
                }
            )
        row.update(
            {
                "junction_count": len(counts),
                "junction_total_reads_min": min(counts) if counts else "",
                "junction_total_reads_mean": sum(counts) / len(counts) if counts else "",
                "junction_seen_fraction": sum((c > 0 for c in counts)) / len(counts)
                if counts
                else "",
                "junction_reads_ge2_fraction": sum((c >= 2 for c in counts)) / len(counts)
                if counts
                else "",
                "junction_sample_breadth_min": min(breadth) if breadth else "",
                "junction_sample_breadth_mean": sum(breadth) / len(breadth) if breadth else "",
                "junction_all_seen_sample_fraction": sum((s["all_junctions_seen"] for s in samples))
                / len(paths)
                if counts
                else "",
                "junction_reads_genomic_order": ",".join(map(str, counts)),
                "junction_sample_breadth_genomic_order": ",".join(map(str, breadth)),
            }
        )
        rows.append(row)
    if any((not sample.get("junctions") for sample in paths)):
        for row in rows:
            for key in row:
                if key.startswith("junction_"):
                    row[key] = ""
    return {row["transcript_id"]: row for row in rows}
