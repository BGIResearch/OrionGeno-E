"""GFF annotation tools: CDS addition, feature merging, class code assignment, and filtering."""

from __future__ import annotations

import math
import re
import subprocess
import sys
from collections.abc import Iterator
from dataclasses import dataclass
from pathlib import Path
from typing import Iterable, TextIO

from ..annotation_io import parse_attributes
from .fasta_io import load_genome, load_transcripts_gff
from .sequence_utils import reverse_complement, compat_substr


@dataclass(frozen=True)
class RawProteinAlignmentQuality:
    target: str
    seqid: str
    strand: str
    cds_coords: tuple[tuple[int, int], ...]
    cds_phases: tuple[str, ...]
    metadata: dict[str, object]


def _quality_number(value: str | None) -> float | None:
    try:
        number = float(value) if value is not None else None
    except (TypeError, ValueError):
        return None
    return number if number is not None and math.isfinite(number) and number >= 0 else None


def _raw_paf_fields(line: str) -> dict[str, object] | None:
    fields = line.split()
    if len(fields) < 13:
        return None
    try:
        query_length, query_start, query_end = map(int, fields[2:5])
        target_start, target_end = map(int, fields[8:10])
    except ValueError:
        return None
    if not (query_length > 0 and 0 <= query_start < query_end <= query_length):
        return None
    tags = {}
    for field in fields[13:]:
        tag = field.split(":", 2)
        if len(tag) == 3:
            tags[tag[0]] = tag[2]
    return {
        "target": fields[1], "query_length": query_length,
        "query_start": query_start, "query_end": query_end,
        "strand": fields[5], "seqid": fields[6],
        "genome_start": target_start + 1, "genome_end": target_end,
        "frameshifts": _quality_number(tags.get("fs")),
        "stops": _quality_number(tags.get("st")),
        "cg": tags.get("cg"), "cs": tags.get("cs"),
    }


def _finish_raw_protein_quality(
    fields: list[str],
    cds: list[tuple[int, int, str]],
    paf: dict[str, object] | None,
    source: str,
    line_number: int,
    terminal_stops: list[tuple[int, int]] | None = None,
) -> RawProteinAlignmentQuality | None:
    attributes = parse_attributes(fields[8])
    target_fields = attributes.get("Target", "").split()
    if len(target_fields) < 3 or not cds:
        return None
    try:
        query_start, query_end = int(target_fields[1]), int(target_fields[2])
        genome_start, genome_end = int(fields[3]), int(fields[4])
    except ValueError:
        return None
    paf_matches = bool(
        paf is not None
        and paf["target"] == target_fields[0]
        and paf["seqid"] == fields[0]
        and paf["strand"] == fields[6]
        and paf["query_start"] == query_start - 1
        and paf["query_end"] == query_end
        and abs(int(paf["genome_start"]) - genome_start) <= 3
        and abs(int(paf["genome_end"]) - genome_end) <= 3
    )
    raw_identity = _quality_number(attributes.get("Identity"))
    positive = _quality_number(attributes.get("Positive"))
    identity = raw_identity if raw_identity is not None and raw_identity <= 1 else None
    if identity is not None and positive is not None and positive <= 1:
        identity = min(identity, positive)
    frameshifts = _quality_number(attributes.get("Frameshift"))
    stops = _quality_number(attributes.get("StopCodon"))
    coverage = None
    if paf_matches and paf is not None:
        coverage = (int(paf["query_end"]) - int(paf["query_start"])) / int(paf["query_length"])
        for key, previous in (("frameshifts", frameshifts), ("stops", stops)):
            known = [value for value in (previous, paf[key]) if value is not None]
            if key == "frameshifts":
                frameshifts = max(known) if known else None
            else:
                stops = max(known) if known else None
    reasons = []
    if any(value is not None and value > 0 for value in (frameshifts, stops)):
        status = "defective"
        reasons.extend(key for key, value in (("frameshifts", frameshifts), ("stops", stops)) if value is not None and value > 0)
    elif any(value is not None and value < 0.8 for value in (identity, coverage)):
        status = "weak"
        reasons.extend(key for key, value in (("identity_below_0.8", identity), ("query_coverage_below_0.8", coverage)) if value is not None and value < 0.8)
    elif all(value is not None for value in (identity, coverage, frameshifts, stops)):
        status = "strong"
    else:
        status = "unknown"
    missing = [key for key, value in (("conservative_identity", identity), ("query_coverage", coverage), ("frameshifts", frameshifts), ("stops", stops)) if value is None]
    global_status = (
        "weak" if any(value is not None and value < 0.8 for value in (identity, coverage))
        else "strong" if identity is not None and coverage is not None else "unknown"
    )
    defect_status = (
        "defective" if any(value is not None and value > 0 for value in (frameshifts, stops))
        else "clear" if frameshifts is not None and stops is not None else "unknown"
    )
    ordered_cds = sorted(cds)
    return RawProteinAlignmentQuality(
        target_fields[0], fields[0], fields[6],
        tuple((start, end) for start, end, _phase in ordered_cds),
        tuple(phase for _start, _end, phase in ordered_cds),
        {
            "quality_status": status,
            "global_quality_status": global_status, "defect_status": defect_status,
            "eligibility": "eligible" if status == "strong" else "unknown" if status == "unknown" else "ineligible",
            "conservative_identity": identity, "query_coverage": coverage,
            "frameshifts": frameshifts, "stops": stops,
            "fail_reasons": reasons, "missing_fields": missing,
            "source": source, "raw_line": line_number,
            "raw_alignment_id": attributes.get("ID", ""),
            "raw_target": attributes.get("Target", ""),
            "raw_identity": raw_identity, "raw_positive": positive,
            "raw_attributes": attributes, "paf_matched": paf_matches,
            "paf": paf if paf_matches else None,
            "paf_status": "matched" if paf_matches else "absent" if paf is None else "mismatch",
            "terminal_stop_intervals": tuple(terminal_stops or ()),
        },
    )


def iter_raw_protein_alignment_quality(
    lines: Iterable[str], *, source: str = "<memory>"
) -> Iterator[RawProteinAlignmentQuality]:
    current_fields = None
    current_cds: list[tuple[int, int, str]] = []
    current_paf = None
    pending_paf = None
    current_line = 0
    current_invalid = False
    current_terminal_stops: list[tuple[int, int]] = []
    for line_number, raw_line in enumerate(lines, 1):
        line = raw_line.rstrip("\r\n")
        if line.startswith("##PAF"):
            pending_paf = _raw_paf_fields(line)
            continue
        fields = line.split("\t")
        if len(fields) < 9:
            continue
        if fields[2] == "mRNA":
            if current_fields is not None and not current_invalid:
                record = _finish_raw_protein_quality(current_fields, current_cds, current_paf, source, current_line, current_terminal_stops)
                if record is not None:
                    yield record
            current_fields, current_cds = fields, []
            current_paf, pending_paf = pending_paf, None
            current_line = line_number
            current_invalid = False
            current_terminal_stops = []
        elif fields[2].upper() == "CDS" and current_fields is not None:
            attributes = parse_attributes(fields[8])
            current_id = parse_attributes(current_fields[8]).get("ID", "")
            if attributes.get("Parent") != current_id:
                continue
            if fields[0] != current_fields[0] or fields[6] != current_fields[6]:
                current_invalid = True
                continue
            try:
                start, end = int(fields[3]), int(fields[4])
            except ValueError:
                current_invalid = True
                continue
            if 0 < start <= end:
                current_cds.append((start, end, fields[7]))
            else:
                current_invalid = True
        elif fields[2] == "stop_codon" and current_fields is not None:
            attributes = parse_attributes(fields[8])
            current_id = parse_attributes(current_fields[8]).get("ID", "")
            if attributes.get("Parent") != current_id or fields[0] != current_fields[0] or fields[6] != current_fields[6]:
                continue
            try:
                start, end = int(fields[3]), int(fields[4])
            except ValueError:
                continue
            if 0 < start <= end:
                current_terminal_stops.append((start, end))
    if current_fields is not None and not current_invalid:
        record = _finish_raw_protein_quality(current_fields, current_cds, current_paf, source, current_line, current_terminal_stops)
        if record is not None:
            yield record


# --- add_cds_to_gff ---
CDS_RE = re.compile(r"CDS=(\d+):(\d+);CDSphase=")


def _inherited_fds_for_path(path: Path) -> tuple[int, ...]:
    path_text = str(path)
    for prefix in ("/dev/fd/", "/proc/self/fd/"):
        if path_text.startswith(prefix):
            fd_text = path_text[len(prefix) :]
            if fd_text.isdigit():
                return (int(fd_text),)
    return ()


def _run_gffread_tlf(path: Path) -> list[str]:
    kwargs: dict[str, tuple[int, ...]] = {}
    inherited_fds = _inherited_fds_for_path(path)
    if inherited_fds:
        kwargs["pass_fds"] = inherited_fds
    result = subprocess.run(
        ["gffread", "--tlf", str(path)],
        text=True,
        check=True,
        capture_output=True,
        **kwargs,
    )
    return result.stdout.splitlines(True)


def _parse_exons(exons_attr: str) -> list[tuple[int, int]]:
    exon_line = exons_attr[6:]
    exons: list[tuple[int, int]] = []
    for exon in exon_line.split(","):
        start, end = exon.split("-", 1)
        exons.append((int(start), int(end)))
    return exons


def find_cds_start_end(exons_attr: str, strand: str, cds_start: int, cds_end: int) -> tuple[int, int]:
    exons = _parse_exons(exons_attr)
    transcript_length = sum(end - start + 1 for start, end in exons)
    if strand == "-":
        cds_start, cds_end = transcript_length - cds_end + 1, transcript_length - cds_start + 1

    offset = 1
    genomic_start = 0
    for start, end in exons:
        if cds_start <= end - start + offset:
            genomic_start = start + cds_start - offset
            break
        offset += end - start + 1

    offset = 1
    genomic_end = 0
    for start, end in exons:
        if offset <= cds_end <= end - start + offset:
            genomic_end = start + cds_end - offset
            break
        offset += end - start + 1

    return genomic_start, genomic_end


def _load_transdecoder_cds(lines: Iterable[str]) -> dict[str, tuple[int, int]]:
    cds_by_id: dict[str, tuple[int, int]] = {}
    for raw_line in lines:
        fields = raw_line.split("\t")
        if len(fields) < 9:
            continue
        match = CDS_RE.search(fields[8])
        if match:
            cds_by_id[fields[0]] = (int(match.group(1)), int(match.group(2)))
    return cds_by_id


def add_cds_to_tlf_lines(transdecoder_tlf_lines: Iterable[str], input_tlf_lines: Iterable[str]) -> list[str]:
    cds_by_id = _load_transdecoder_cds(transdecoder_tlf_lines)
    output: list[str] = []

    for raw_line in input_tlf_lines:
        line = raw_line.rstrip("\n")
        fields = line.split("\t")
        if len(fields) < 9:
            output.append(line + "\n")
            continue

        attrs = fields[8].split(";")
        transcript_id = attrs[0][3:]
        if transcript_id in cds_by_id:
            cds_start, cds_end = cds_by_id[transcript_id]
            genomic_start, genomic_end = find_cds_start_end(attrs[2], fields[6], cds_start, cds_end)
            output.append(
                "\t".join(fields[:8])
                + "\t"
                + ";".join(attrs[:3])
                + f";CDS={genomic_start}:{genomic_end};CDSphase=0;{attrs[3]}\n"
            )
        else:
            output.append(line + "\n")

    return output


def add_cds_to_gff_main(argv: list[str] | None = None, stdout: TextIO | None = None) -> None:
    args = sys.argv[1:] if argv is None else list(argv)
    if len(args) != 2:
        raise SystemExit("Usage: add_cds_to_gff.py TRANSDECODER_GFF INPUT_GFF")

    output_handle = sys.stdout if stdout is None else stdout
    transdecoder_tlf = _run_gffread_tlf(Path(args[0]))
    input_tlf = _run_gffread_tlf(Path(args[1]))
    for line in add_cds_to_tlf_lines(transdecoder_tlf, input_tlf):
        output_handle.write(line)



# --- add_features ---
@dataclass
class GeneSpan:
    chrom: str
    start: int
    end: int
    strand: str


def _gene_key(chrom: str, start: int, strand: str) -> str:
    if strand == "+":
        return f"{chrom} {start}"
    return f"{chrom} {start + 0.5:g}"


def _sort_key(gene_key: str) -> tuple[str, float]:
    chrom, coord = gene_key.split()
    return chrom, float(coord)


def _split_gff_line(line: str) -> list[str]:
    return line.split("\t")


def _is_contained_by_existing_gene(gene: GeneSpan, genes: list[GeneSpan]) -> bool:
    for existing in genes:
        if (
            gene.chrom == existing.chrom
            and gene.strand == existing.strand
            and (
                existing.start <= gene.start <= existing.end
                or existing.start <= gene.end <= existing.end
                or (gene.start <= existing.start and gene.end >= existing.end)
            )
        ):
            return True
    return False


def _load_primary_gff(lines: Iterable[str], comments: list[str]) -> tuple[list[str], dict[str, str], list[GeneSpan]]:
    gene_keys: list[str] = []
    gene_records: dict[str, str] = {}
    genes: list[GeneSpan] = []
    current_key = ""

    for raw_line in lines:
        line = raw_line.rstrip("\n")
        if line.startswith("#"):
            comments.append(line + "\n")
            continue

        fields = _split_gff_line(line)
        if len(fields) >= 7 and fields[2] == "gene":
            gene = GeneSpan(fields[0], int(fields[3]), int(fields[4]), fields[6])
            genes.append(gene)
            current_key = _gene_key(gene.chrom, gene.start, gene.strand)
            gene_keys.append(current_key)

        gene_records[current_key] = gene_records.get(current_key, "") + line + "\n"

    return gene_keys, gene_records, genes


def _append_external_features(
    lines: Iterable[str],
    gene_keys: list[str],
    gene_records: dict[str, str],
    primary_genes: list[GeneSpan],
    *,
    preserve_current_overlap_behavior: bool,
) -> None:
    contain = False
    current_key = ""
    current_gene = GeneSpan("", 0, 0, "")

    for raw_line in lines:
        line = raw_line.rstrip("\n")
        fields = _split_gff_line(line)

        if len(fields) >= 7 and fields[2] == "gene":
            current_gene = GeneSpan(fields[0], int(fields[3]), int(fields[4]), fields[6])
            contain = False
            if not preserve_current_overlap_behavior:
                contain = _is_contained_by_existing_gene(current_gene, primary_genes)

            if not contain:
                current_key = _gene_key(current_gene.chrom, current_gene.start, current_gene.strand)
                gene_keys.append(current_key)
                gene_records[current_key] = gene_records.get(current_key, "") + line + "\n"
            continue

        if (
            not contain
            and len(fields) >= 7
            and fields[0] == current_gene.chrom
            and int(fields[3]) >= current_gene.start
            and int(fields[4]) <= current_gene.end
            and fields[6] == current_gene.strand
        ):
            gene_records[current_key] = gene_records.get(current_key, "") + line + "\n"


def add_feature_lines(
    gff_lines: Iterable[str],
    external_lines: Iterable[str],
    *,
    preserve_current_overlap_behavior: bool = True,
) -> list[str]:
    # Keep the current compatibility behavior by default; its overlap check is unreachable.
    comments: list[str] = []
    gene_keys, gene_records, primary_genes = _load_primary_gff(gff_lines, comments)
    _append_external_features(
        external_lines,
        gene_keys,
        gene_records,
        primary_genes,
        preserve_current_overlap_behavior=preserve_current_overlap_behavior,
    )

    output = list(comments)
    emitted: set[str] = set()
    for gene_key in sorted(gene_keys, key=_sort_key):
        if gene_key in emitted:
            continue
        output.append(gene_records.get(gene_key, ""))
        emitted.add(gene_key)
    return output


def add_features_main(argv: list[str] | None = None, stdout: TextIO | None = None) -> None:
    args = sys.argv[1:] if argv is None else list(argv)
    if len(args) != 2:
        raise SystemExit("Usage: add_features.py GFF_FILE EXTRA_GFF")

    output_handle = sys.stdout if stdout is None else stdout
    gff_path = Path(args[0])
    external_path = Path(args[1])
    with gff_path.open(encoding="utf-8") as gff_handle, external_path.open(encoding="utf-8") as external_handle:
        for line in add_feature_lines(gff_handle, external_handle):
            output_handle.write(line)



# --- assign_class_code ---
CODE_PRIORITY = {
    "=": 7000000000,
    "c": 6000000000,
    "k": 5000000000,
    "j": 4000000000,
    "n": 3000000000,
    "m": 2000000000,
    "e": 1000000000,
    "o": 1000000000,
    "y": 1000000000,
    "i": 1000000000,
}


def _finalize_match(
    transcript: str,
    matches: list[tuple[float, str, str, str]],
    transcript_cds: dict[str, str],
    transcript_class: dict[str, str],
    transcript_ori: dict[str, str],
) -> None:
    if not transcript or not matches:
        return
    _score, class_code, cds, orientation = sorted(matches, key=lambda item: item[0], reverse=True)[0]
    transcript_cds[transcript] = cds
    transcript_class[transcript] = class_code
    transcript_ori[transcript] = orientation


def _load_trmap(lines: Iterable[str]) -> tuple[dict[str, str], dict[str, str], dict[str, str]]:
    transcript_cds: dict[str, str] = {}
    transcript_class: dict[str, str] = {}
    transcript_ori: dict[str, str] = {}
    transcript = ""
    tbeg = 0
    tend = 0
    junctions: list[str] = []
    matches: list[tuple[float, str, str, str]] = []
    for raw_line in lines:
        line = raw_line.rstrip("\n")
        if line.startswith(">"):
            _finalize_match(transcript, matches, transcript_cds, transcript_class, transcript_ori)
            fields = line.split()
            transcript = fields[0][1:]
            coords = fields[3].split("-") if len(fields) > 3 else ["0"]
            tbeg = int(coords[0])
            tend = int(coords[-1])
            junctions = coords[1:-1]
            matches = []
        else:
            fields = line.split("\t")
            if len(fields) < 7:
                continue
            coords = fields[6].split("-")
            pbeg = int(coords[0])
            pend = int(coords[-1])
            overhang_length = 0
            if pbeg < tbeg:
                overhang_length = tbeg - pbeg
                pbeg = tbeg
            if pend > tend:
                overhang_length = pend - tend
                pend = tend
            match_length = pend - pbeg
            common_junctions = sum(1 for coord in coords[1:-1] for junction in junctions if coord == junction)
            if fields[0] in CODE_PRIORITY:
                score = CODE_PRIORITY[fields[0]] + common_junctions * 100000 + overhang_length + match_length
                matches.append((score, fields[0], fields[5], fields[2]))
            else:
                score = int(fields[4]) - int(fields[3]) + common_junctions * 100000 + overhang_length + match_length
                matches.append((score, "N", fields[5], fields[2]))
    _finalize_match(transcript, matches, transcript_cds, transcript_class, transcript_ori)
    return transcript_cds, transcript_class, transcript_ori


def assign_class_code_lines(trmap_lines: Iterable[str], gtf_lines: Iterable[str]) -> list[str]:
    transcript_cds, transcript_class, transcript_ori = _load_trmap(trmap_lines)
    output: list[str] = []
    current_tid = ""
    for raw_line in gtf_lines:
        line = raw_line.rstrip("\n")
        fields = line.split("\t")
        if len(fields) < 9:
            output.append(line + "\n")
            continue
        if fields[2] == "transcript":
            if not fields[8].endswith(";"):
                fields[8] += ";"
            match = re.search(r'transcript_id "(\S+)";', fields[8])
            current_tid = match.group(1) if match else ""
            if current_tid in transcript_class:
                fields[8] += f' class_code "{transcript_class[current_tid]}"; cmp_ref "{transcript_cds[current_tid]}";'
                if fields[6] == ".":
                    fields[6] = transcript_ori[current_tid]
            else:
                fields[8] += ' class_code "u";'
        elif fields[6] == "." and current_tid in transcript_ori:
            fields[6] = transcript_ori[current_tid]
        output.append("\t".join(fields) + "\n")
    return output


def assign_class_code_main(argv: list[str] | None = None, stdin: TextIO | None = None, stdout: TextIO | None = None) -> None:
    args = sys.argv[1:] if argv is None else argv
    if len(args) != 1:
        raise SystemExit("Usage: assign_class_code.py TRMAP < GTF")
    input_handle = sys.stdin if stdin is None else stdin
    output_handle = sys.stdout if stdout is None else stdout
    with Path(args[0]).open(encoding="utf-8") as trmap_handle:
        for line in assign_class_code_lines(trmap_handle, input_handle):
            output_handle.write(line)



# --- filter_by_class_code ---
EXT_LENGTH = 300
KEEP_CLASS_RE = re.compile(r"[k=uiyox]")
NEAR_CLASS_RE = re.compile(r"[njm]")


@dataclass
class ProteinSpan:
    start: int
    end: int
    line: str


def _load_protein_spans(lines: Iterable[str]) -> dict[str, ProteinSpan]:
    proteins: dict[str, ProteinSpan] = {}
    current_id = ""
    current_start = 0
    current_end = 0

    for raw_line in lines:
        line = raw_line.rstrip("\n")
        fields = line.split("\t")
        if len(fields) < 9 or fields[2] != "gene":
            continue
        if current_id:
            proteins[current_id] = ProteinSpan(current_start, current_end, proteins[current_id].line)
        protein_id = parse_attributes(fields[8]).get("ID", "")
        if protein_id in proteins:
            raise ValueError(f"Protein {protein_id} is already defined.")
        current_id = protein_id
        current_start = int(fields[3])
        current_end = int(fields[4])
        proteins[protein_id] = ProteinSpan(current_start, current_end, line)

    if current_id:
        proteins[current_id] = ProteinSpan(current_start, current_end, proteins[current_id].line)
    return proteins


def filter_annotated_lines(
    protein_gff_lines: Iterable[str],
    annotated_gtf_lines: Iterable[str],
    *,
    ext_length: int = EXT_LENGTH,
) -> list[str]:
    proteins = _load_protein_spans(protein_gff_lines)
    output: list[str] = []
    printflag = False

    for raw_line in annotated_gtf_lines:
        line = raw_line.rstrip("\n")
        fields = line.split("\t")
        if len(fields) < 9:
            continue

        if fields[2] == "transcript":
            tstart = int(fields[3])
            tend = int(fields[4])
            attrs = parse_attributes(fields[8])
            gene_id = attrs.get("transcript_id", "")
            protein_id = attrs.get("cmp_ref", "")
            class_code = attrs.get("class_code", "")

            keep = bool(KEEP_CLASS_RE.search(class_code))
            if not keep and NEAR_CLASS_RE.search(class_code):
                protein = proteins.get(protein_id)
                keep = (
                    protein is not None
                    and protein.start > tstart - ext_length
                    and protein.end < tend + ext_length
                )

            if keep and protein_id not in proteins and class_code != "u":
                raise ValueError(
                    f"Protein {protein_id} is not defined for protein coding transcript {gene_id}"
                )
            printflag = keep

        if printflag:
            output.append(line + "\n")

    return output


def filter_by_class_code_main(argv: list[str] | None = None, stdin: TextIO | None = None, stdout: TextIO | None = None) -> None:
    args = sys.argv[1:] if argv is None else list(argv)
    if len(args) != 1:
        raise SystemExit("Usage: filter_by_class_code.py ANNOTATED_GTF < PROTEIN_GFF")
    input_handle = sys.stdin if stdin is None else stdin
    output_handle = sys.stdout if stdout is None else stdout
    with open(args[0], encoding="utf-8") as annotated_handle:
        for line in filter_annotated_lines(input_handle, annotated_handle):
            output_handle.write(line)



# --- filter_by_local_abundance ---
CLASS_FACTOR = {"=": 20.0, "k": 22.0, "j": 3.0, "q": 2.0}


def _weight(count: str, tpm: str, class_code: str) -> float:
    return float(count) * math.log(float(tpm) + 1.0) * CLASS_FACTOR.get(class_code, 0.5)


def _split_transcript_record(record: str) -> tuple[str, str, str, str]:
    parts = record.split(":")
    while len(parts) < 4:
        parts.append("")
    return parts[0], parts[1], parts[2], parts[3]


def filter_by_local_abundance_lines(
    complete_gff_lines: Iterable[str],
    gtf_lines: Iterable[str],
    stderr: TextIO | None = None,
) -> list[str]:
    full_cds_transcripts: set[str] = set()
    for raw_line in complete_gff_lines:
        match = re.search(r"EvidenceTranscriptID=(\S+:\S+:\S+);Start", raw_line)
        if match:
            full_cds_transcripts.add(match.group(1))
    groups: dict[tuple[str, str], str] = {}
    output: list[str] = []
    for raw_line in gtf_lines:
        line = raw_line.rstrip("\n")
        if line.startswith("#"):
            continue
        fields = line.split("\t")
        if len(fields) < 9 or fields[2] != "transcript":
            continue
        id_match = re.search(r'transcript_id "(\S+)";', fields[8])
        xloc_match = re.search(r'gene_id "(\S+)";', fields[8])
        protein_match = re.search(r'cmp_ref "(\S+)";', fields[8])
        class_match = re.search(r'class_code "(\S+)";', fields[8])
        transcript_id = id_match.group(1) if id_match else ""
        xloc = xloc_match.group(1) if xloc_match else ""
        protein = protein_match.group(1) if protein_match else ""
        class_code = class_match.group(1) if class_match else ""
        if not transcript_id.startswith(("MSTRG", "STRG")):
            output.append(f"{transcript_id}\n")
        elif any(code in class_code for code in "iyuox") and transcript_id:
            key = (xloc, "u")
            groups[key] = groups.get(key, "") + f"{transcript_id}:{class_code} "
        elif transcript_id and xloc and protein and class_code:
            if transcript_id in full_cds_transcripts and not any(code in class_code for code in "kj="):
                class_code = "p"
            key = (xloc, protein)
            groups[key] = groups.get(key, "") + f"{transcript_id}:{class_code} "
    for key, value in groups.items():
        transcripts = sorted(value.split(), key=lambda record: _weight(*_split_transcript_record(record)[1:]), reverse=True)
        top_tr, top_count, top_tpm, top_class = _split_transcript_record(transcripts[0])
        _xloc, protein = key
        power = 0.75 if protein == "u" else 0.5
        top_weight = _weight(top_count, top_tpm, top_class)
        threshold = min(top_weight, top_weight ** power)
        for record in transcripts:
            transcript, count, tpm, class_code = _split_transcript_record(record)
            weight = _weight(count, tpm, class_code)
            if weight >= threshold:
                output.append(f"{transcript}:{count}:{tpm}\n")
            elif stderr is not None:
                stderr.write(f"DISCARD {transcript}:{count}:{tpm} {threshold} {weight} {count},{tpm},{class_code}\n")
    return output


def filter_by_local_abundance_main(argv: list[str] | None = None, stdin: TextIO | None = None, stdout: TextIO | None = None) -> None:
    args = sys.argv[1:] if argv is None else argv
    if len(args) != 1:
        raise SystemExit("Usage: filter_by_local_abundance.py COMPLETE_GFF < GTF")
    input_handle = sys.stdin if stdin is None else stdin
    output_handle = sys.stdout if stdout is None else stdout
    with Path(args[0]).open(encoding="utf-8") as complete_handle:
        for line in filter_by_local_abundance_lines(complete_handle, input_handle, sys.stderr):
            output_handle.write(line)



# --- fix_palign_splice_sites ---

SCORE_FIX_THRESHOLD = 5
SCORE_THRESHOLD = 5
FIX_RANGE = 4
CODE = {"A": 0, "a": 0, "C": 1, "c": 1, "G": 2, "g": 2, "T": 3, "t": 3, "N": 4, "n": 4}

def _load_hmm(lines: Iterable[str]) -> tuple[list[list[float]], list[list[float]]]:
    iterator = iter(lines)
    donor: list[list[float]] = []
    acceptor: list[list[float]] = []
    first_line = next(iterator, "")
    if not first_line.startswith("zoeHMM"):
        return donor, acceptor

    for raw_line in iterator:
        line = raw_line.rstrip("\n")
        if line.startswith("Donor"):
            next(iterator, "")
            for freq_line in iterator:
                if "NN TRM" in freq_line:
                    break
                values = freq_line.strip().split()
                donor.append([float(values[i]) for i in range(4)] + [0.0])
        elif line.startswith("Acceptor"):
            next(iterator, "")
            for freq_line in iterator:
                if "NN TRM" in freq_line:
                    break
                values = freq_line.strip().split()
                acceptor.append([float(values[i]) for i in range(4)] + [0.0])
        elif line.startswith("Start"):
            next(iterator, "")
            for freq_line in iterator:
                if "NNN TRM" in freq_line:
                    break
    return donor, acceptor

def _score_seq(seq: str, matrix: list[list[float]], length: int) -> float:
    score = 0.0
    for index in range(length):
        base = seq[index] if index < len(seq) else ""
        code = CODE.get(base, 4)
        if index < len(matrix) and code < len(matrix[index]):
            score += matrix[index][code]
    return score

def _score_donor(seq: str, donor: list[list[float]]) -> float:
    return _score_seq(seq, donor, 9)

def _score_acceptor(seq: str, acceptor: list[list[float]]) -> float:
    return _score_seq(seq, acceptor, 30)

def _as_number_text(value: float) -> str:
    if value == int(value):
        return str(int(value))
    return str(value)

def _fix_with_hmm(
    gene_id: str,
    exons: list[str],
    genome: dict[str, str],
    donor_freq: list[list[float]],
    acceptor_freq: list[list[float]],
    output: list[str],
) -> None:
    transcript_junction_score = 10000.0
    for index in range(1, len(exons)):
        fields = exons[index].split("\t")
        if fields[0] not in genome:
            raise RuntimeError(f"Genome sequence {fields[0]} needed for transcript {gene_id} not found!")

        prev_fields = exons[index - 1].split("\t")
        seq = genome[fields[0]]
        if fields[6] == "+":
            donor_seq = compat_substr(seq, int(prev_fields[4]) - 3, 9).upper()
            acceptor_seq = compat_substr(seq, int(fields[3]) - 28, 30).upper()
        else:
            donor_seq = reverse_complement(compat_substr(seq, int(fields[3]) - 7, 9)).upper()
            acceptor_seq = reverse_complement(compat_substr(seq, int(prev_fields[4]) - 3, 30)).upper()

        donor_score = _score_donor(donor_seq, donor_freq)
        acceptor_score = _score_acceptor(acceptor_seq, acceptor_freq)
        junction_score = donor_score + acceptor_score
        output.append(
            f"DEBUG {gene_id} {fields[6]} {donor_seq} {acceptor_seq} "
            f"{_as_number_text(donor_score)} {_as_number_text(acceptor_score)}\n"
        )

        if junction_score < SCORE_THRESHOLD:
            if donor_score < acceptor_score:
                output.append(
                    f"DEBUG trying to improve donor junction with score {_as_number_text(donor_score)} seq {donor_seq}\n"
                )
                if fields[6] == "+":
                    for offset in range(-FIX_RANGE, FIX_RANGE + 1):
                        if offset == 0 or compat_substr(seq, int(prev_fields[4]) + offset, 2).upper() != "GT":
                            continue
                        new_seq = compat_substr(seq, int(prev_fields[4]) - 3 + offset, 9).upper()
                        new_score = _score_donor(new_seq, donor_freq)
                        if new_score > donor_score and acceptor_score + new_score >= SCORE_FIX_THRESHOLD:
                            output.append(
                                "DEBUG suggest new donor junction in "
                                f"{gene_id} {offset} {_as_number_text(donor_score)} {_as_number_text(new_score)} "
                                f"{new_seq} {donor_seq} {fields[6]}\n"
                            )
                            prev_fields[4] = str(int(prev_fields[4]) + offset)
                            exons[index - 1] = "\t".join(prev_fields)
                            junction_score = acceptor_score + new_score
                            break
                else:
                    for offset in range(-FIX_RANGE, FIX_RANGE + 1):
                        if offset == 0 or compat_substr(seq, int(fields[3]) + offset - 3, 2).upper() != "AC":
                            continue
                        new_seq = reverse_complement(
                            compat_substr(seq, int(fields[3]) - 7 + offset, 9)
                        ).upper()
                        new_score = _score_donor(new_seq, donor_freq)
                        if new_score > donor_score and acceptor_score + new_score >= SCORE_FIX_THRESHOLD:
                            output.append(
                                "DEBUG suggest new donor junction in "
                                f"{gene_id} {offset} {_as_number_text(donor_score)} {_as_number_text(new_score)} "
                                f"{new_seq} {donor_seq} {fields[6]}\n"
                            )
                            fields[3] = str(int(fields[3]) + offset)
                            exons[index] = "\t".join(fields)
                            junction_score = acceptor_score + new_score
                            break
            elif fields[6] == "+":
                for offset in range(-FIX_RANGE, FIX_RANGE):
                    if offset == 0 or compat_substr(seq, int(fields[3]) + offset - 3, 2).upper() != "AG":
                        continue
                    new_seq = compat_substr(seq, int(fields[3]) - 28 + offset, 30).upper()
                    new_score = _score_acceptor(new_seq, acceptor_freq)
                    if new_score > acceptor_score and donor_score + new_score >= SCORE_FIX_THRESHOLD:
                        output.append(
                            "DEBUG suggest new acceptor junction in "
                            f"{gene_id} {offset} {_as_number_text(acceptor_score)} {_as_number_text(new_score)} "
                            f"{new_seq} {acceptor_seq} {fields[6]}\n"
                        )
                        fields[3] = str(int(fields[3]) + offset)
                        exons[index] = "\t".join(fields)
                        junction_score = new_score + donor_score
                        break
            else:
                for offset in range(-FIX_RANGE, FIX_RANGE + 1):
                    if offset == 0 or compat_substr(seq, int(prev_fields[4]) + offset, 2).upper() != "CT":
                        continue
                    new_seq = reverse_complement(
                        compat_substr(seq, int(prev_fields[4]) - 3 + offset, 30)
                    ).upper()
                    new_score = _score_acceptor(new_seq, acceptor_freq)
                    if new_score > acceptor_score and donor_score + new_score >= SCORE_FIX_THRESHOLD:
                        output.append(
                            "DEBUG suggest new acceptor junction in "
                            f"{gene_id} {offset} {_as_number_text(acceptor_score)} {_as_number_text(new_score)} "
                            f"{new_seq} {acceptor_seq} {fields[6]}\n"
                        )
                        prev_fields[4] = str(int(prev_fields[4]) + offset)
                        exons[index - 1] = "\t".join(prev_fields)
                        junction_score = new_score + donor_score
                        break

        if transcript_junction_score > junction_score:
            transcript_junction_score = junction_score

def fix_palign_splice_site_lines(
    palign_gff_lines: Iterable[str],
    genome_lines: Iterable[str],
    hmm_lines: Iterable[str] | None = None,
) -> list[str]:
    transcript, transcript_gff = load_transcripts_gff(palign_gff_lines, return_headers=True, feature_types=("gene",))
    genome = load_genome(genome_lines)
    output: list[str] = []

    if hmm_lines is not None:
        donor_freq, acceptor_freq = _load_hmm(hmm_lines)
        for gene_id, exons in transcript_gff.items():
            _fix_with_hmm(gene_id, exons, genome, donor_freq, acceptor_freq, output)
    else:
        for gene_id, exons in transcript_gff.items():
            for index in range(1, len(exons)):
                fields = exons[index].split("\t")
                if fields[0] not in genome:
                    raise RuntimeError(f"Genome sequence {fields[0]} needed for transcript {gene_id} not found!")

    for gene_id, exons in transcript_gff.items():
        output.append(transcript[gene_id] + "\n")
        for exon in exons:
            output.append(exon + "\n")
        for exon in exons:
            fields = exon.split("\t")
            output.append("\t".join(fields[:2]) + "\tcds\t" + "\t".join(fields[3:]) + "\n")
    return output

def fix_palign_splice_sites_main(argv: list[str] | None = None, stdout: TextIO | None = None) -> None:
    args = sys.argv[1:] if argv is None else list(argv)
    if len(args) not in {2, 3}:
        raise SystemExit("Usage: fix_palign_splice_sites.py PALIGN_GFF GENOME_FA [SNAP_HMM]")

    output_handle = sys.stdout if stdout is None else stdout
    with (
        Path(args[0]).open(encoding="utf-8") as palign_handle,
        Path(args[1]).open(encoding="utf-8") as genome_handle,
    ):
        if len(args) == 3:
            with Path(args[2]).open(encoding="utf-8") as hmm_handle:
                lines = fix_palign_splice_site_lines(palign_handle, genome_handle, hmm_handle)
        else:
            lines = fix_palign_splice_site_lines(palign_handle, genome_handle)
    for line in lines:
        output_handle.write(line)


# --- fix_suspect_introns ---
SUSPECT_INTRON_SIZES = set(range(7, 40, 3))


def _load_reference_introns(lines: Iterable[str]) -> set[str]:
    introns: set[str] = set()
    previous_feature = ""
    previous_end = 0

    for raw_line in lines:
        fields = raw_line.rstrip("\n").split("\t")
        if len(fields) > 4 and fields[2] == "exon" and previous_feature == "exon":
            introns.add(f"{fields[0]} {previous_end + 1} {int(fields[3]) - 1}")
        previous_feature = fields[2] if len(fields) > 2 else ""
        previous_end = int(fields[4]) if len(fields) > 4 else 0

    return introns


def _normalize_phase(fields: list[str]) -> None:
    if len(fields) < 8:
        fields.extend([""] * (8 - len(fields)))
    fields[7] = "."


def _emit_cds_and_exon(fields: list[str], output: list[str]) -> None:
    output.append("\t".join(fields) + "\n")
    output.append("\t".join(fields[:2]) + "\texon\t" + "\t".join(fields[3:]) + "\n")


def fix_suspect_intron_lines(reference_gtf_lines: Iterable[str], palign_gff_lines: Iterable[str]) -> list[str]:
    intron_db = _load_reference_introns(reference_gtf_lines)
    output: list[str] = []
    current_cds: list[str] | None = None
    previous_intron_good = True

    for raw_line in palign_gff_lines:
        fields = raw_line.rstrip("\n").split("\t")
        _normalize_phase(fields)
        feature = fields[2] if len(fields) > 2 else ""

        if feature == "gene":
            if current_cds is not None:
                _emit_cds_and_exon(current_cds, output)
            output.append("\t".join(fields) + "\n")
            previous_intron_good = False
            current_cds = None
        elif feature.upper() == "CDS":
            if current_cds is None:
                current_cds = fields
                previous_intron_good = False
            elif previous_intron_good:
                _emit_cds_and_exon(current_cds, output)
                current_cds = fields
            elif fields[6] == "+":
                current_cds = current_cds[:4] + fields[4:]
            else:
                current_cds = fields[:4] + current_cds[4:]
        elif feature == "intron":
            intron_size = int(fields[4]) - int(fields[3])
            intron_key = f"{fields[0]} {fields[3]} {fields[4]}"
            previous_intron_good = not (
                intron_size in SUSPECT_INTRON_SIZES and intron_key not in intron_db
            )

    if current_cds is not None:
        _emit_cds_and_exon(current_cds, output)
    return output


def fix_suspect_introns_main(argv: list[str] | None = None, stdin: TextIO | None = None, stdout: TextIO | None = None) -> None:
    args = sys.argv[1:] if argv is None else list(argv)
    if len(args) != 1:
        raise SystemExit("Usage: fix_suspect_introns.py REFERENCE_GTF < PALIGN_GFF")

    input_handle = sys.stdin if stdin is None else stdin
    output_handle = sys.stdout if stdout is None else stdout
    with Path(args[0]).open(encoding="utf-8") as reference_handle:
        for line in fix_suspect_intron_lines(reference_handle, input_handle):
            output_handle.write(line)



# --- tbl_to_gff ---
def tbl_to_gff_lines(lines: Iterable[str]) -> list[str]:
    output: list[str] = []
    counter = 0
    for raw_line in lines:
        line = raw_line.rstrip("\n")
        fields = line.split()
        if len(fields) < 17:
            continue
        if int(fields[0]) < 1 or any(token in fields[1] for token in ("archaea", "bacteria", "microsporidia")):
            continue
        if fields[12] != "no":
            continue
        full_line = " ".join(fields)
        feature_type = ""
        if "spliceosomal RNA" in full_line:
            feature_type = "snRNA"
        elif "ribosomal RNA" in full_line:
            feature_type = "rRNA"
        elif "Small nucleolar RNA" in full_line:
            feature_type = "snoRNA"
        elif "micro RNA" in full_line or "microRNA" in full_line:
            feature_type = "miRNA"
        if feature_type and float(fields[16]) > 55:
            if int(fields[9]) < int(fields[10]):
                start = fields[9]
                end = fields[10]
                direction = "+"
            else:
                start = fields[10]
                end = fields[9]
                direction = "-"
            feature_id = f"{feature_type}-{counter}"
            note = "_".join(fields[26:]) if len(fields) > 26 else ""
            output.append(
                f"{fields[3]}\tcmsearch\tgene\t{start}\t{end}\t{fields[16]}\t{direction}\t.\t"
                f"ID=gene-{feature_id};gene_biotype={feature_type};Note={note}\n"
            )
            output.append(
                f"{fields[3]}\tcmsearch\t{feature_type}\t{start}\t{end}\t{fields[16]}\t{direction}\t.\t"
                f"ID={feature_id};Parent=gene-{feature_id}\n"
            )
            output.append(
                f"{fields[3]}\tcmsearch\texon\t{start}\t{end}\t{fields[16]}\t{direction}\t.\t"
                f"ID=exon-{feature_id};Parent={feature_id}\n"
            )
            counter += 1
    return output


def tbl_to_gff_main(argv: list[str] | None = None, stdin: TextIO | None = None, stdout: TextIO | None = None) -> None:
    args = sys.argv[1:] if argv is None else argv
    if args:
        raise SystemExit("Usage: tbl_to_gff.py < TBL")
    input_handle = sys.stdin if stdin is None else stdin
    output_handle = sys.stdout if stdout is None else stdout
    for line in tbl_to_gff_lines(input_handle):
        output_handle.write(line)


if __name__ == "__main__":
    raise SystemExit(
        "Use python -m oriongeno.evidence_tools.cli COMMAND; "
        "gff_annotation_tools groups multiple commands."
    )
