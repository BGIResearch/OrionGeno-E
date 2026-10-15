"""Records operations for streams."""

from __future__ import annotations

import re
import sys
from typing import Iterable, TextIO

TRANSCRIPT_ID_RE = re.compile(r'transcript_id "(\S+)";')


def tracking_transcript_id(value: str) -> str:
    return value.split("|", 1)[0]


def line_fields(raw_line: str) -> list[str]:
    return raw_line.rstrip("\n").split("\t")


def emit(fields: list[object]) -> str:
    return "\t".join(str(field) for field in fields) + "\n"


def to_float(value: object, default: float = 0.0) -> float:
    try:
        return float(value)
    except (TypeError, ValueError):
        return default


def to_int(value: object, default: int = 0) -> int:
    try:
        return int(float(str(value).strip()))
    except (TypeError, ValueError):
        return default


def midpoint_text(start: str, end: str) -> str:
    numerator = int(start) + int(end)
    if numerator % 2 == 0:
        return str(numerator // 2)
    return f"{numerator // 2}.5"


def read_lines(path: str) -> list[str]:
    with open(path, encoding="utf-8") as handle:
        return handle.readlines()


def read_first_int(path: str) -> int:
    with open(path, encoding="utf-8") as handle:
        first = handle.readline().strip()
    return to_int(first)


def write_lines(lines: Iterable[str], stdout: TextIO | None = None) -> None:
    handle = sys.stdout if stdout is None else stdout
    for line in lines:
        handle.write(line)
