"""Records operations for protein evidence."""

from __future__ import annotations

from ...annotation_io import parse_attributes


def format_number(value: float) -> str:
    return f"{value:.15g}"


def sort_key(record_key: str) -> tuple[str, float]:
    chrom, coord = record_key.split()
    return chrom, float(coord)


def record_key(chrom: str, coord: int | float) -> str:
    if isinstance(coord, float) and coord.is_integer():
        return f"{chrom} {int(coord)}"
    return f"{chrom} {coord}"


def first_attr_id(line: str) -> str:
    fields = line.split("\t")
    return parse_attributes(fields[8]).get("ID", "") if len(fields) > 8 else ""


def append_key_string(mapping: dict[str, str], key: str, value: str) -> None:
    mapping[key] = mapping.get(key, "") + value + " "
