"""Build a structured manifest for OrionGeno RNA/EST evidence inputs."""

from __future__ import annotations

import argparse
import json
import sys
from collections.abc import Iterable
from dataclasses import asdict, dataclass
from typing import TextIO


KNOWN_TAGS = {"fastq", "fasta", "bam", "bam_isoseq", "isoseq", "mix", "bam_mix"}


class RnaseqManifestError(ValueError):
    """Raised when an RNA-seq manifest record cannot be interpreted."""


@dataclass
class ExpectedProducts:
    gtf: str
    short_bam: str
    long_bam: str | None = None
    raw_bam: str | None = None
    raw_long_bam: str | None = None
    error_log: str | None = None


@dataclass
class EvidenceSample:
    sample_index: int
    sample_id: str
    source: str
    tag: str
    files: list[str]
    layout: str
    short_alignment: str | None
    long_alignment: str | None
    stringtie_mode: str
    requires_hisat2_index: bool
    expected: ExpectedProducts
    tissue: str = ""


def _expected_products(sample_id: str, *, mixed: bool = False) -> ExpectedProducts:
    return ExpectedProducts(
        gtf=f"{sample_id}.bam.sorted.bam.gtf",
        short_bam=f"{sample_id}.bam.sorted.bam",
        long_bam=f"{sample_id}_lr.bam.sorted.bam" if mixed else None,
        raw_bam=f"{sample_id}.bam",
        raw_long_bam=f"{sample_id}_lr.bam" if mixed else None,
        error_log=f"{sample_id}.err",
    )


def _sample_from_record(sample_index: int, fields: list[str]) -> EvidenceSample | None:
    if not fields:
        return None

    sample_id = f"tissue{sample_index}"
    tag = ""
    data_fields = fields
    if fields[-1] in KNOWN_TAGS:
        tag = fields[-1]
        data_fields = fields[:-1]
    elif len(fields) == 2:
        tag = "fastq"
    elif len(fields) == 1:
        tag = "fastq"
    else:
        return None

    if tag == "mix" and len(data_fields) == 3:
        return EvidenceSample(
            sample_index=sample_index,
            sample_id=sample_id,
            source="rnaseq",
            tag=tag,
            files=data_fields,
            layout="paired_short_plus_long_read",
            short_alignment="hisat2",
            long_alignment="minimap2",
            stringtie_mode="mix",
            requires_hisat2_index=True,
            expected=_expected_products(sample_id, mixed=True),
        )

    if tag == "bam_mix" and len(data_fields) == 2:
        return EvidenceSample(
            sample_index=sample_index,
            sample_id=sample_id,
            source="rnaseq",
            tag=tag,
            files=data_fields,
            layout="short_bam_plus_long_bam",
            short_alignment="provided_bam",
            long_alignment="provided_bam",
            stringtie_mode="mix",
            requires_hisat2_index=False,
            expected=_expected_products(sample_id, mixed=True),
        )

    if tag in {"fastq", "fasta"} and len(data_fields) in {1, 2}:
        return EvidenceSample(
            sample_index=sample_index,
            sample_id=sample_id,
            source="rnaseq",
            tag=tag,
            files=data_fields,
            layout="paired_short_reads" if len(data_fields) == 2 else "single_short_read",
            short_alignment="hisat2",
            long_alignment=None,
            stringtie_mode="short",
            requires_hisat2_index=True,
            expected=_expected_products(sample_id),
        )

    if tag == "bam" and len(data_fields) == 1:
        return EvidenceSample(
            sample_index=sample_index,
            sample_id=sample_id,
            source="rnaseq",
            tag=tag,
            files=data_fields,
            layout="short_bam",
            short_alignment="provided_bam",
            long_alignment=None,
            stringtie_mode="short",
            requires_hisat2_index=False,
            expected=_expected_products(sample_id),
        )

    if tag == "bam_isoseq" and len(data_fields) == 1:
        return EvidenceSample(
            sample_index=sample_index,
            sample_id=sample_id,
            source="rnaseq",
            tag=tag,
            files=data_fields,
            layout="long_bam",
            short_alignment=None,
            long_alignment="provided_bam",
            stringtie_mode="long",
            requires_hisat2_index=False,
            expected=_expected_products(sample_id),
        )

    if tag == "isoseq" and len(data_fields) == 1:
        return EvidenceSample(
            sample_index=sample_index,
            sample_id=sample_id,
            source="rnaseq",
            tag=tag,
            files=data_fields,
            layout="long_read",
            short_alignment=None,
            long_alignment="minimap2",
            stringtie_mode="long",
            requires_hisat2_index=False,
            expected=_expected_products(sample_id),
        )

    return None


def parse_rnaseq_records(lines: Iterable[str]) -> list[EvidenceSample]:
    samples: list[EvidenceSample] = []
    next_index = 1
    for line_number, raw_line in enumerate(lines, start=1):
        line = raw_line.lstrip("\ufeff").strip()
        if not line or line.startswith("#"):
            continue
        fields = line.split()
        sample = _sample_from_record(next_index, fields)
        if sample is None and len(fields) >= 3 and fields[-2] in KNOWN_TAGS:
            if not fields[-1].startswith("#"):
                sample = _sample_from_record(next_index, fields[:-1])
                if sample is not None:
                    sample.tissue = fields[-1]
        if sample is None:
            supported = ", ".join(sorted(KNOWN_TAGS))
            raise RnaseqManifestError(
                f"Invalid RNA-seq record on line {line_number}: {line!r}. "
                "Expected one or two FASTQ/FASTA fields, one BAM/long-read field, "
                f"or a supported explicit tag ({supported}) with the correct number of files. "
                "An optional tissue label follows the explicit tag, e.g. reads.fastq.gz fastq brain."
            )
        samples.append(sample)
        next_index += 1
    return samples


def _est_sample(est_path: str) -> EvidenceSample:
    return EvidenceSample(
        sample_index=0,
        sample_id="tissue0",
        source="est",
        tag="est",
        files=[est_path],
        layout="related_species_transcripts",
        short_alignment=None,
        long_alignment="minimap2",
        stringtie_mode="est",
        requires_hisat2_index=False,
        expected=_expected_products("tissue0"),
    )


def build_manifest(rnaseq_list: str | None, est: str | None) -> dict[str, object]:
    samples: list[EvidenceSample] = []
    if est:
        samples.append(_est_sample(est))
    if rnaseq_list:
        with open(rnaseq_list, encoding="utf-8") as handle:
            samples.extend(parse_rnaseq_records(handle))

    rnaseq_samples = [sample for sample in samples if sample.source == "rnaseq"]
    return {
        "rnaseq_list": rnaseq_list or "",
        "est": est or "",
        "sample_count": len(samples),
        "rnaseq_sample_count": len(rnaseq_samples),
        "requires_hisat2_index": any(sample.requires_hisat2_index for sample in samples),
        "expected_gtfs": [sample.expected.gtf for sample in samples],
        "samples": [asdict(sample) for sample in samples],
    }


def main(argv: list[str] | None = None, stdout: TextIO | None = None) -> None:
    parser = argparse.ArgumentParser(description="Write a JSON manifest for OrionGeno RNA/EST evidence.")
    parser.add_argument("--rnaseq-list", default="", help="RNA-seq list file. Optional when --est is set.")
    parser.add_argument("--est", default="", help="Related-species EST/transcript FASTA. Optional.")
    args = parser.parse_args(argv)

    if not args.rnaseq_list and not args.est:
        raise SystemExit("At least one of --rnaseq-list or --est is required.")

    output_handle = sys.stdout if stdout is None else stdout
    json.dump(build_manifest(args.rnaseq_list or None, args.est or None), output_handle, indent=2)
    output_handle.write("\n")


if __name__ == "__main__":
    main()
