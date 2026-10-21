"""Coordinate-aware evidence layers for existing miniprot alignments."""

from __future__ import annotations

import math
import re
from collections.abc import Iterable, Mapping


_CIGAR = re.compile(r"(\d+)([MIDFGNUV])")
_CS = re.compile(r":\d+|\*[acgtn]+[A-Z*]|\+(?:[A-Z]|\*(?![acgtn]))+|-[acgtn]+|~[acgtn]{2}\d+[acgtn]{2}")
_STOPS = {"TAA", "TAG", "TGA"}


def _number(value: object) -> float | None:
    try:
        number = float(value)
    except (ValueError, TypeError, OverflowError):
        return None
    return number if math.isfinite(number) and number >= 0 else None


def _integer(value: object) -> int:
    number = _number(value)
    if number is None or not number.is_integer():
        raise ValueError("invalid_integer_coordinate")
    return int(number)


def _global_status(metadata: Mapping) -> str:
    identity = _number(metadata.get("conservative_identity"))
    coverage = _number(metadata.get("query_coverage"))
    if any(value is not None and value < 0.8 for value in (identity, coverage)):
        return "weak"
    return "strong" if all(value is not None and value <= 1 for value in (identity, coverage)) else "unknown"


def _reported_defects(metadata: Mapping) -> str:
    counts = [_number(metadata.get(key)) for key in ("frameshifts", "stops")]
    if any(value is not None and value > 0 for value in counts):
        return "defective"
    return "clear" if all(value == 0 for value in counts) else "unknown"


def _merge(intervals: Iterable[tuple[int, int]]) -> list[list[int]]:
    result = []
    for start, end in sorted(intervals):
        if start >= end:
            continue
        if result and start <= result[-1][1]:
            result[-1][1] = max(result[-1][1], end)
        else:
            result.append([start, end])
    return result


def _overlap(intervals: Iterable, start: int, end: int) -> int:
    return sum(max(0, min(right, end) - max(left, start)) for left, right in intervals)


def _genomic(paf: Mapping, start: int, end: int) -> list[int]:
    if paf["strand"] == "+":
        return [paf["genome_start"] + start, paf["genome_start"] + end - 1]
    return [paf["genome_end"] - end + 1, paf["genome_end"] - start]


def _tokens(paf: Mapping) -> tuple[list, list]:
    cigar_text, cs_text = paf.get("cg"), paf.get("cs")
    if not isinstance(cigar_text, str) or not isinstance(cs_text, str) or not cigar_text or not cs_text:
        raise ValueError("missing_cg_or_cs")
    cigar = [(int(length), operation) for length, operation in _CIGAR.findall(cigar_text)]
    cs = _CS.findall(cs_text)
    if "".join(f"{length}{operation}" for length, operation in cigar) != cigar_text or any(length == 0 for length, _operation in cigar):
        raise ValueError("invalid_cg")
    if "".join(cs) != cs_text or any(token == ":0" for token in cs):
        raise ValueError("invalid_cs")
    return cigar, cs


def _decode(paf: Mapping) -> dict:
    cigar, cs = _tokens(paf)
    token_index, nucleotide, query = 0, 0, paf["query_start"]
    events, exact, ambiguous, gaps, blocks = [], [], [], [], []
    block_start = 0

    def take(marker: str, length: int | None = None) -> str:
        nonlocal token_index
        if token_index >= len(cs) or not cs[token_index].startswith(marker):
            raise ValueError("cg_cs_operation_mismatch")
        token = cs[token_index]
        token_index += 1
        body = token[1:]
        if length is not None and len(body) != length:
            raise ValueError("cg_cs_length_mismatch")
        return body

    def event(kind: str, operation: str, start: int, end: int, query_start: int, query_end: int, bases: str, target_aa: str, intervals=None) -> None:
        delta = end - start - (query_end - query_start) * 3 if kind == "frameshift" else 0
        events.append({
            "type": kind, "cg_op": operation,
            "genomic_intervals": intervals or [_genomic(paf, start, end)],
            "query_start0": query_start, "query_end0": query_end,
            "bases": bases.upper(), "target_aa": target_aa,
            "frame_delta_nt": delta, "frame_delta_mod3": delta % 3,
        })

    for length, operation in cigar:
        label = f"{length}{operation}"
        if operation == "M":
            remaining = length
            while remaining:
                if token_index >= len(cs):
                    raise ValueError("truncated_cs")
                if cs[token_index].startswith(":"):
                    count = int(take(":"))
                    if count > remaining:
                        raise ValueError("cg_cs_match_overrun")
                    exact.append((query, query + count))
                else:
                    body = take("*", 4)
                    count = 1
                    if body[:3].upper() in _STOPS:
                        event("internal_stop", label, nucleotide, nucleotide + 3, query, query + 1, body[:3], body[3])
                remaining -= count
                nucleotide += count * 3
                query += count
        elif operation == "I":
            take("+", length)
            query += length
        elif operation in ("D", "F"):
            consumed = length * 3 if operation == "D" else length
            body = take("-", consumed)
            gaps.append({"query_offset0": query, "nt": consumed, "cg_op": label})
            if operation == "F":
                event("frameshift", label, nucleotide, nucleotide + consumed, query, query, body, "")
            else:
                for offset in range(0, consumed, 3):
                    if body[offset:offset + 3].upper() in _STOPS:
                        event("internal_stop", label, nucleotide + offset, nucleotide + offset + 3, query, query, body[offset:offset + 3], "")
            nucleotide += consumed
        elif operation == "G":
            body = take("*", length + 1)
            event("frameshift", label, nucleotide, nucleotide + length, query, query + 1, body[:-1], body[-1])
            nucleotide += length
            query += 1
        else:
            left = 0 if operation == "N" else 1 if operation == "U" else 2
            right = 0 if not left else 3 - left
            split_bases, target_aa = "", ""
            if left:
                body = take("*", left + 1)
                split_bases, target_aa = body[:-1], body[-1]
            intron = take("~")
            match = re.fullmatch(r"[acgtn]{2}(\d+)[acgtn]{2}", intron)
            if match is None or int(match.group(1)) != length - left - right or int(match.group(1)) < 4:
                raise ValueError("cg_cs_intron_mismatch")
            if right:
                split_bases += take("-", right)
                ambiguous.append((query, query + 1))
                if split_bases.upper() in _STOPS:
                    event("internal_stop", label, nucleotide, nucleotide + length, query, query + 1, split_bases, target_aa, [_genomic(paf, nucleotide, nucleotide + left), _genomic(paf, nucleotide + length - right, nucleotide + length)])
            if block_start < nucleotide + left:
                blocks.append((block_start, nucleotide + left))
            block_start = nucleotide + length - right
            nucleotide += length
            query += bool(left)
    if block_start < nucleotide:
        blocks.append((block_start, nucleotide))
    if token_index != len(cs) or nucleotide != paf["genome_end"] - paf["genome_start"] + 1 or query != paf["query_end"]:
        raise ValueError("cg_cs_paf_span_mismatch")
    for key, kind in (("frameshifts", "frameshift"), ("stops", "internal_stop")):
        reported = _number(paf.get(key))
        if reported is not None and reported != sum(entry["type"] == kind for entry in events):
            raise ValueError(f"reported_{key}_event_count_mismatch")
    return {
        "events": events, "exact_query_segments": _merge(exact),
        "ambiguous_exact_query_segments": _merge(ambiguous), "genomic_only_gaps": gaps,
        "coding_intervals": [_genomic(paf, start, end) for start, end in blocks],
    }


def _domain_layers(domains: Iterable[Mapping], layers: Mapping) -> list[dict]:
    result = []
    for domain in domains:
        entry = dict(domain)
        entry.update({"coverage_scope": "annotated_locatable_region", "query_coverage": None, "identity": None, "quality_status": "unknown", "event_indices": []})
        try:
            start, end = _integer(entry["start1"]) - 1, _integer(entry["end1"])
            if not 0 <= start < end <= layers.get("query_length", 0):
                raise ValueError("invalid_domain_interval")
            if layers["parse_status"] != "valid":
                raise ValueError("alignment_unavailable")
            covered = max(0, min(end, layers["query_end0"]) - max(start, layers["query_start0"]))
            exact = _overlap(layers["exact_query_segments"], start, end)
            unknown = _overlap(layers["ambiguous_exact_query_segments"], start, end)
            identity = exact / covered if covered else None
            upper = (exact + unknown) / covered if covered else None
            coverage = covered / (end - start)
            quality = "strong" if identity is not None and identity >= 0.8 and coverage >= 0.8 else "weak" if covered and upper is not None and (upper < 0.8 or coverage < 0.8) else "unknown"
            entry.update({
                "query_coverage": coverage, "identity": identity, "identity_upper_bound": upper,
                "identity_is_lower_bound": bool(unknown), "aligned_query_aa": covered,
                "exact_query_aa": exact, "unknown_exact_query_aa": unknown,
                "quality_status": quality,
                "genomic_only_gap_nt": sum(gap["nt"] for gap in layers["genomic_only_gaps"] if start < gap["query_offset0"] < end),
                "event_indices": [index for index, event in enumerate(layers["events"]) if (event["query_start0"] < end and event["query_end0"] > start) or (event["query_start0"] == event["query_end0"] and start <= event["query_start0"] < end)],
            })
        except (ValueError, TypeError, KeyError, OverflowError) as error:
            entry["issues"] = [str(error)]
        result.append(entry)
    return result


def alignment_evidence_layers(metadata: Mapping | None, *, domains: Iterable[Mapping] = ()) -> dict:
    metadata = metadata or {}
    result = {
        "schema_version": 1, "parse_status": "unknown", "parse_issues": [],
        "global_quality_status": _global_status(metadata),
        "reported_defect_status": _reported_defects(metadata), "defect_status": "unknown",
        "events": [], "exact_query_segments": [], "ambiguous_exact_query_segments": [],
        "genomic_only_gaps": [], "coding_intervals": [], "terminal_stops": [],
        "domain_status": "unavailable", "domains": [],
    }
    try:
        if metadata.get("match_status") == "conflicting_raw_quality":
            raise ValueError("conflicting_raw_quality")
        if metadata.get("paf_matched") is False:
            raise ValueError("raw_paf_not_matched")
        paf = dict(metadata.get("paf") or {})
        for key in ("query_length", "query_start", "query_end", "genome_start", "genome_end"):
            paf[key] = _integer(paf.get(key))
        if not (0 <= paf["query_start"] < paf["query_end"] <= paf["query_length"] and 0 < paf["genome_start"] <= paf["genome_end"] and paf.get("strand") in ("+", "-") and paf.get("seqid") and paf.get("target")):
            raise ValueError("invalid_paf_coordinates")
        for key in ("target", "seqid", "strand"):
            if metadata.get(key) is not None and metadata[key] != paf[key]:
                raise ValueError(f"metadata_paf_{key}_mismatch")
        for key in ("frameshifts", "stops"):
            known, reported = _number(metadata.get(key)), _number(paf.get(key))
            if known is not None and reported is not None and known != reported:
                raise ValueError(f"metadata_paf_{key}_mismatch")
        decoded = _decode(paf)
        result.update(decoded)
        result.update({
            "parse_status": "valid", "target": paf["target"], "seqid": paf["seqid"],
            "strand": paf["strand"], "query_length": paf["query_length"],
            "query_start0": paf["query_start"], "query_end0": paf["query_end"],
            "aligned_query_aa": paf["query_end"] - paf["query_start"],
            "query_coverage": (paf["query_end"] - paf["query_start"]) / paf["query_length"],
            "exact_query_aa": sum(end - start for start, end in decoded["exact_query_segments"]),
            "defect_status": "defective" if decoded["events"] else "clear" if all(_number(paf.get(key)) == 0 for key in ("frameshifts", "stops")) else "unknown",
        })
        for interval in metadata.get("terminal_stop_intervals", ()):
            start, end = map(_integer, interval)
            adjacent = (start == paf["genome_end"] + 1 if paf["strand"] == "+" else end == paf["genome_start"] - 1)
            result["terminal_stops"].append({"genomic_intervals": [[start, end]], "type": "terminal_stop", "excluded_from_internal_stop_count": True, "adjacent_to_alignment": adjacent and end - start == 2})
    except (ValueError, TypeError, KeyError, OverflowError) as error:
        result.update({"parse_status": "unknown", "parse_issues": [str(error)], "defect_status": "unknown", "events": [], "exact_query_segments": [], "ambiguous_exact_query_segments": [], "coding_intervals": [], "genomic_only_gaps": []})
    result["domains"] = _domain_layers(domains, result)
    if result["domains"]:
        result["domain_status"] = "provided"
    return result


def _rna_segments(intervals: Iterable, exons: list, strand: str) -> tuple[list, int]:
    projected, covered, cursor = [], 0, 0
    for left, right in sorted(exons, reverse=strand == "-"):
        for start, end in intervals:
            begin, finish = max(left, start), min(right, end)
            if begin <= finish:
                offset = begin - left if strand == "+" else right - finish
                projected.append((cursor + offset, cursor + offset + finish - begin + 1))
                covered += finish - begin + 1
        cursor += right - left + 1
    return _merge(projected), covered


def _atg_orfs(sequence: str) -> list[dict]:
    result = []
    for frame in range(3):
        starts = []
        for position in range(frame, len(sequence) - 2, 3):
            codon = sequence[position:position + 3]
            if codon == "ATG":
                starts.append(position)
            if codon in _STOPS:
                result.extend({"start0": start, "end0": position + 3, "complete": True} for start in starts)
                starts = []
        result.extend({"start0": start, "end0": len(sequence), "complete": False} for start in starts)
    return result


def project_alignment_events(layers: Mapping, rna_exons: Iterable, strand: str, sequence: str) -> dict:
    result = {"projection_status": "unknown", "events": [], "terminal_stops": [], "summary": {"events_in_RNA": 0, "events_exonic_any": 0, "events_outside_RNA": 0, "boundary_compatible": None}}
    try:
        exons = sorted((_integer(start), _integer(end)) for start, end in rna_exons)
        if strand not in ("+", "-") or strand != layers.get("strand"):
            raise ValueError("strand_mismatch")
        if not exons or any(start <= 0 or start > end for start, end in exons) or any(first[1] >= second[0] for first, second in zip(exons, exons[1:])):
            raise ValueError("invalid_rna_exons")
        sequence = sequence.upper()
        if len(sequence) != sum(end - start + 1 for start, end in exons):
            raise ValueError("RNA_sequence_length_mismatch")
        if layers.get("parse_status") != "valid":
            raise ValueError("alignment_unavailable")
        orfs = _atg_orfs(sequence)
        longest = max((entry for entry in orfs if entry["complete"]), key=lambda entry: entry["end0"] - entry["start0"], default=None)
        coding = sorted(layers.get("coding_intervals", ()))
        junctions = {(first[1], second[0]) for first, second in zip(exons, exons[1:])}
        contained = all(any(left <= start <= end <= right for left, right in exons) for start, end in coding)
        boundary = bool(coding) and contained and all((first[1], second[0]) in junctions for first, second in zip(coding, coding[1:]))
        for key in ("events", "terminal_stops"):
            for event in layers.get(key, ()):
                entry = dict(event)
                intervals = entry["genomic_intervals"]
                projected, covered = _rna_segments(intervals, exons, strand)
                total = sum(end - start + 1 for start, end in intervals)
                complete = covered == total and len(projected) == 1
                bases = "".join(sequence[start:end] for start, end in projected)
                expected = entry.get("bases")
                same = bases == expected.upper() if expected and complete else None
                entry.update({"rna_intervals": projected, "rna_covered_nt": covered, "event_nt": total, "exonic_fraction": covered / total if total else None, "sequence_match": same, "projection_status": "complete" if complete else "partial" if covered else "outside", "same_frame_atg_orfs": {"count": 0, "longest_nt": None, "first_start0": None}})
                if complete:
                    start, end = projected[0]
                    related = [orf for orf in orfs if orf["start0"] <= start and orf["end0"] >= end and (start - orf["start0"]) % 3 == 0 and (entry.get("type") != "internal_stop" or orf["complete"] and orf["end0"] == end)]
                    entry["same_frame_atg_orfs"] = {"count": len(related), "longest_nt": max((orf["end0"] - orf["start0"] for orf in related), default=None), "first_start0": min((orf["start0"] for orf in related), default=None)}
                    entry["overlaps_longest_complete_atg_orf"] = bool(longest and longest["start0"] < end and longest["end0"] > start)
                    entry["phase_in_longest_complete_atg_orf"] = (start - longest["start0"]) % 3 if entry["overlaps_longest_complete_atg_orf"] else None
                    if entry.get("type") == "terminal_stop":
                        entry["bases"] = bases
                        entry["normal_terminal_stop_triplet"] = bases in _STOPS
                result[key].append(entry)
        result["projection_status"] = "valid"
        result["summary"] = {
            "events_in_RNA": sum(entry["projection_status"] == "complete" for entry in result["events"]),
            "events_exonic_any": sum(entry["rna_covered_nt"] > 0 for entry in result["events"]),
            "events_outside_RNA": sum(entry["rna_covered_nt"] == 0 for entry in result["events"]),
            "events_sequence_mismatch": sum(entry["sequence_match"] is False for entry in result["events"]),
            "boundary_compatible": boundary,
            "longest_complete_atg_orf": longest,
        }
    except (ValueError, TypeError, KeyError, OverflowError) as error:
        result["issues"] = [str(error)]
    return result
