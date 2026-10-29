"""Splice-site QC for OrionGeno prediction GFF/GTF models."""

from __future__ import annotations

import argparse
import csv
from dataclasses import dataclass, field
from pathlib import Path
from typing import Iterable

from .sequence_utils import reverse_complement
from urllib.parse import quote

from oriongeno.genome_annotation import parse_gtf_attributes

from .transcript_tools import _load_hmms, _score_transcripts
from .fasta_io import load_genome

CANONICAL_JUNCTIONS = {("GT", "AG"), ("GC", "AG"), ("AT", "AC")}


@dataclass
class FeatureRow:
    fields: list[str]
    row_index: int

    @property
    def start(self) -> int:
        return int(self.fields[3])

    @property
    def end(self) -> int:
        return int(self.fields[4])


@dataclass
class TranscriptModel:
    transcript_id: str
    gene_id: str
    seqid: str = ""
    source: str = "OrionGeno"
    strand: str = "."
    start: int | None = None
    end: int | None = None
    transcript_rows: list[int] = field(default_factory=list)
    gene_rows: list[int] = field(default_factory=list)
    exons: list[FeatureRow] = field(default_factory=list)
    cds: list[FeatureRow] = field(default_factory=list)

    def add_feature(self, feature: FeatureRow) -> None:
        if not self.seqid:
            self.seqid = feature.fields[0]
        if self.strand == ".":
            self.strand = feature.fields[6]
        if not self.source:
            self.source = feature.fields[1]
        if self.start is None or feature.start < self.start:
            self.start = feature.start
        if self.end is None or feature.end > self.end:
            self.end = feature.end
        if feature.fields[2] == "exon":
            self.exons.append(feature)
        elif feature.fields[2] == "CDS":
            self.cds.append(feature)

    def scoring_features(self) -> tuple[str, list[FeatureRow]]:
        if self.exons:
            return "exon", sorted(self.exons, key=lambda feature: (feature.start, feature.end))
        return "CDS", sorted(self.cds, key=lambda feature: (feature.start, feature.end))


@dataclass
class SpliceQcRow:
    gene_id: str
    transcript_id: str
    seqid: str
    strand: str
    feature_source: str
    exon_count: int
    intron_count: int
    canonical_introns: int
    noncanonical_introns: int
    score_column: str
    selected_score: str
    fix: str
    junction0: str
    junction1: str
    junction2: str
    donor2: str
    acceptor2: str
    confidence: str
    reason: str

    def as_tsv_row(self) -> list[str]:
        return [
            self.gene_id,
            self.transcript_id,
            self.seqid,
            self.strand,
            self.feature_source,
            str(self.exon_count),
            str(self.intron_count),
            str(self.canonical_introns),
            str(self.noncanonical_introns),
            self.score_column,
            self.selected_score,
            self.fix,
            self.junction0,
            self.junction1,
            self.junction2,
            self.donor2,
            self.acceptor2,
            self.confidence,
            self.reason,
        ]


def _score_column(training_intron_count: int | None) -> str:
    if training_intron_count is None:
        return "junction2"
    if training_intron_count >= 4096:
        return "junction2"
    if training_intron_count >= 1024:
        return "junction1"
    return "junction0"


def _format_score(value: float | None) -> str:
    if value is None:
        return "NA"
    return f"{value:.6g}"


def _first_csv_value(value: str) -> str:
    return value.split(",", 1)[0].strip() if value else ""


def _annotation_id(fields: list[str], parsed: dict[str, str], line_number: int) -> str:
    return (
        parsed.get("ID")
        or parsed.get("transcript_id")
        or parsed.get("gene_id")
        or f"{fields[0]}:{fields[3]}-{fields[4]}:{fields[6]}:{line_number}"
    )


def _ensure_transcript(
    transcripts: dict[str, TranscriptModel],
    transcript_id: str,
    *,
    gene_id: str = "",
    fields: list[str] | None = None,
) -> TranscriptModel:
    if transcript_id not in transcripts:
        transcripts[transcript_id] = TranscriptModel(
            transcript_id=transcript_id,
            gene_id=gene_id or transcript_id,
        )
    model = transcripts[transcript_id]
    if gene_id and (not model.gene_id or model.gene_id == model.transcript_id):
        model.gene_id = gene_id
    if fields is not None:
        model.seqid = fields[0]
        model.source = fields[1]
        model.strand = fields[6]
        model.start = int(fields[3])
        model.end = int(fields[4])
    return model


def parse_prediction_annotation(
    lines: Iterable[str],
) -> tuple[list[str], dict[str, TranscriptModel]]:
    original_lines: list[str] = []
    rows: list[tuple[int, list[str], dict[str, str]]] = []
    gene_rows: dict[str, list[int]] = {}
    gene_to_transcripts: dict[str, list[str]] = {}
    transcripts: dict[str, TranscriptModel] = {}

    for line_number, raw_line in enumerate(lines):
        original_lines.append(raw_line if raw_line.endswith("\n") else raw_line + "\n")
        line = raw_line.rstrip("\n")
        if not line or line.startswith("#"):
            continue
        fields = line.split("\t")
        if len(fields) < 9:
            continue
        parsed = parse_gtf_attributes(fields[8])
        rows.append((line_number, fields, parsed))
        if fields[2] == "gene":
            gene_id = _annotation_id(fields, parsed, line_number)
            gene_rows.setdefault(gene_id, []).append(line_number)
        elif fields[2] in {"mRNA", "transcript"}:
            transcript_id = (
                parsed.get("ID")
                or parsed.get("transcript_id")
                or _annotation_id(fields, parsed, line_number)
            )
            gene_id = (
                _first_csv_value(parsed.get("Parent", "")) or parsed.get("gene_id") or transcript_id
            )
            model = _ensure_transcript(transcripts, transcript_id, gene_id=gene_id, fields=fields)
            model.transcript_rows.append(line_number)
            gene_to_transcripts.setdefault(gene_id, [])
            if transcript_id not in gene_to_transcripts[gene_id]:
                gene_to_transcripts[gene_id].append(transcript_id)

    for gene_id, transcript_ids in gene_to_transcripts.items():
        if len(transcript_ids) == 1 and gene_id in gene_rows:
            transcripts[transcript_ids[0]].gene_rows.extend(gene_rows[gene_id])

    for line_number, fields, parsed in rows:
        if fields[2] not in {"exon", "CDS"}:
            continue
        transcript_ids: list[str] = []
        if parsed.get("transcript_id"):
            transcript_ids.append(parsed["transcript_id"])
        elif parsed.get("Parent"):
            for parent in parsed["Parent"].split(","):
                parent = parent.strip()
                if parent in transcripts:
                    transcript_ids.append(parent)
                elif parent in gene_to_transcripts and len(gene_to_transcripts[parent]) == 1:
                    transcript_ids.append(gene_to_transcripts[parent][0])
                elif parent:
                    transcript_ids.append(parent)
        elif parsed.get("gene_id") and parsed["gene_id"] in gene_to_transcripts:
            transcript_ids.extend(gene_to_transcripts[parsed["gene_id"]])

        if not transcript_ids:
            fallback_id = parsed.get("gene_id") or _annotation_id(fields, parsed, line_number)
            transcript_ids.append(fallback_id)

        for transcript_id in transcript_ids:
            gene_id = parsed.get("gene_id", "")
            if not gene_id:
                gene_id = transcripts.get(
                    transcript_id, TranscriptModel(transcript_id, transcript_id)
                ).gene_id
            model = _ensure_transcript(transcripts, transcript_id, gene_id=gene_id)
            model.add_feature(FeatureRow(fields=fields, row_index=line_number))

    for model in transcripts.values():
        if (
            model.gene_id in gene_rows
            and not model.gene_rows
            and len(gene_to_transcripts.get(model.gene_id, [])) == 1
        ):
            model.gene_rows.extend(gene_rows[model.gene_id])
    return original_lines, transcripts


def _normalized_transcript_gff(transcripts: dict[str, TranscriptModel]) -> dict[str, list[str]]:
    transcript_gff: dict[str, list[str]] = {}
    for transcript_id, model in transcripts.items():
        _feature_source, features = model.scoring_features()
        if not features:
            transcript_gff[transcript_id] = []
            continue
        rows: list[str] = []
        for index, feature in enumerate(features, 1):
            fields = list(feature.fields)
            fields[2] = "exon"
            fields[8] = f"ID={transcript_id}.exon{index};Parent={transcript_id}"
            rows.append("\t".join(fields))
        transcript_gff[transcript_id] = rows
    return transcript_gff


def _junction_motifs(model: TranscriptModel, genome: dict[str, str]) -> tuple[int, int]:
    _feature_source, features = model.scoring_features()
    if len(features) < 2 or model.seqid not in genome:
        return 0, 0
    seq = genome[model.seqid].upper()
    canonical = 0
    noncanonical = 0
    for index in range(1, len(features)):
        previous = features[index - 1]
        current = features[index]
        if model.strand == "+":
            donor = seq[previous.end : previous.end + 2]
            acceptor = seq[current.start - 3 : current.start - 1]
        else:
            donor = reverse_complement(seq[current.start - 3 : current.start - 1])
            acceptor = reverse_complement(seq[previous.end : previous.end + 2])
        if len(donor) != 2 or len(acceptor) != 2:
            noncanonical += 1
        elif (donor, acceptor) in CANONICAL_JUNCTIONS:
            canonical += 1
        else:
            noncanonical += 1
    return canonical, noncanonical


# Conservative guard against sparse PWM estimates; not a calibrated accuracy cutoff.
MIN_TRAINING_SPLICE_SITES = 100


def _confidence(
    selected_score: float | None,
    intron_count: int,
    exon_count: int,
    threshold: float,
    high_margin: float,
    training_intron_count: int | None = None,
) -> tuple[str, str]:
    if exon_count == 0:
        return "no_feature", "no exon/CDS features available for splice scoring"
    if intron_count == 0:
        return "single_exon_no_splice_score", "single-exon transcript has no splice junctions"
    if training_intron_count is None:
        return "training_unknown", "training sample count unavailable; PWM is diagnostic only"
    if training_intron_count < MIN_TRAINING_SPLICE_SITES:
        return "training_insufficient", (
            f"training count {training_intron_count} below {MIN_TRAINING_SPLICE_SITES}; "
            "PWM is diagnostic only"
        )
    if selected_score is None:
        return "unscored", "selected splice score is unavailable"
    if selected_score <= threshold:
        return "low", "selected splice score is at or below threshold"
    if selected_score >= threshold + high_margin:
        return "high", "selected splice score exceeds high-confidence margin"
    return "medium", "selected splice score passes threshold"


def build_splice_qc_rows(
    annotation_lines: Iterable[str],
    genome_lines: Iterable[str],
    hmm_lines: Iterable[str] | None,
    *,
    training_intron_count: int | None = None,
    junction_threshold: float = 4.0,
    high_margin: float = 4.0,
    genome: dict[str, str] | None = None,
) -> tuple[list[str], list[SpliceQcRow], dict[str, int | str | float]]:
    original_lines, transcripts = parse_prediction_annotation(annotation_lines)
    genome = load_genome(genome_lines) if genome is None else genome
    hmms = _load_hmms(hmm_lines) if (hmm_lines is not None) else None
    transcript_gff = _normalized_transcript_gff(transcripts)
    raw_scores = _score_transcripts(
        transcript_gff,
        genome,
        hmms,
        {},
    )
    score_column = _score_column(training_intron_count)

    rows: list[SpliceQcRow] = []
    confidence_counts: dict[str, int] = {}
    feature_counts: dict[str, int] = {}
    for transcript_id in sorted(transcripts):
        model = transcripts[transcript_id]
        feature_source, features = model.scoring_features()
        exon_count = len(features)
        intron_count = max(0, exon_count - 1)
        canonical, noncanonical = _junction_motifs(model, genome)
        feature_counts[feature_source if exon_count else "none"] = (
            feature_counts.get(
                feature_source if exon_count else "none",
                0,
            )
            + 1
        )
        score_values = raw_scores.get(transcript_id, {})
        selected = score_values.get(score_column) if intron_count else None
        confidence, reason = _confidence(
            selected, intron_count, exon_count, junction_threshold, high_margin,
            training_intron_count,
        )
        confidence_counts[confidence] = confidence_counts.get(confidence, 0) + 1
        row = SpliceQcRow(
            gene_id=model.gene_id,
            transcript_id=transcript_id,
            seqid=model.seqid,
            strand=model.strand,
            feature_source=feature_source if exon_count else "none",
            exon_count=exon_count,
            intron_count=intron_count,
            canonical_introns=canonical,
            noncanonical_introns=noncanonical,
            score_column=score_column,
            selected_score=_format_score(selected),
            fix=_format_score(score_values.get("fix") if intron_count else None),
            junction0=_format_score(score_values.get("junction0") if intron_count else None),
            junction1=_format_score(score_values.get("junction1") if intron_count else None),
            junction2=_format_score(score_values.get("junction2") if intron_count else None),
            donor2=_format_score(score_values.get("donor2") if intron_count else None),
            acceptor2=_format_score(score_values.get("acceptor2") if intron_count else None),
            confidence=confidence,
            reason=reason,
        )
        rows.append(row)

    summary: dict[str, int | str | float] = {
        "total_transcripts": len(rows),
        "multi_exon_transcripts": sum(1 for row in rows if row.intron_count > 0),
        "single_exon_transcripts": sum(1 for row in rows if row.exon_count == 1),
        "unscored_no_feature_transcripts": sum(1 for row in rows if row.exon_count == 0),
        "score_column": score_column,
        "training_intron_count": "NA" if training_intron_count is None else training_intron_count,
        "minimum_training_splice_sites": MIN_TRAINING_SPLICE_SITES,
        "junction_threshold": junction_threshold,
        "high_confidence_margin": high_margin,
    }
    for confidence, count in sorted(confidence_counts.items()):
        summary[f"confidence_{confidence}"] = count
    for feature_source, count in sorted(feature_counts.items()):
        summary[f"feature_source_{feature_source}"] = count
    return original_lines, rows, summary


def annotate_prediction_lines(original_lines: list[str], rows: list[SpliceQcRow]) -> list[str]:
    _original_lines, transcripts = parse_prediction_annotation(original_lines)
    by_transcript = {row.transcript_id: row for row in rows}
    by_gene = {row.gene_id: row for row in rows if row.gene_id}
    row_to_qc: dict[int, SpliceQcRow] = {}
    for transcript_id, model in transcripts.items():
        row = by_transcript.get(transcript_id)
        if row is None:
            continue
        for row_index in model.transcript_rows:
            row_to_qc[row_index] = row
        for row_index in model.gene_rows:
            if model.gene_id in by_gene:
                row_to_qc[row_index] = row

    annotated: list[str] = []
    for row_index, raw_line in enumerate(original_lines):
        qc_row = row_to_qc.get(row_index)
        if qc_row is None or raw_line.startswith("#"):
            annotated.append(raw_line if raw_line.endswith("\n") else raw_line + "\n")
            continue
        fields = raw_line.rstrip("\n").split("\t")
        if len(fields) < 9:
            annotated.append(raw_line if raw_line.endswith("\n") else raw_line + "\n")
            continue
        attrs = {
            "splice_qc_confidence": qc_row.confidence,
            "splice_qc_score": qc_row.selected_score,
            "splice_qc_score_column": qc_row.score_column,
            "splice_qc_introns": str(qc_row.intron_count),
            "splice_qc_reason": qc_row.reason,
        }
        for key, value in attrs.items():
            fields[8] = _append_attribute(fields[8], key, value)
        annotated.append("\t".join(fields) + "\n")
    return annotated


def _append_attribute(attribute_text: str, key: str, value: str) -> str:
    stripped = attribute_text.strip()
    if _looks_like_gtf_attributes(stripped):
        prefix = "" if stripped.endswith(";") else ";"
        return f'{stripped}{prefix} {key} "{value}";'.strip()
    escaped = quote(value, safe=":._+-")
    if stripped in {"", "."}:
        return f"{key}={escaped}"
    return f"{stripped};{key}={escaped}"


def _looks_like_gtf_attributes(attribute_text: str) -> bool:
    first = attribute_text.split(";", 1)[0].strip()
    return " " in first and "=" not in first


def write_scores(path: str | Path, rows: list[SpliceQcRow]) -> None:
    output_path = Path(path)
    output_path.parent.mkdir(parents=True, exist_ok=True)
    with output_path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(
            [
                "gene_id",
                "transcript_id",
                "seqid",
                "strand",
                "feature_source",
                "exon_count",
                "intron_count",
                "canonical_introns",
                "noncanonical_introns",
                "score_column",
                "selected_score",
                "fix",
                "junction0",
                "junction1",
                "junction2",
                "donor2",
                "acceptor2",
                "confidence",
                "reason",
            ]
        )
        for row in rows:
            writer.writerow(row.as_tsv_row())


def write_summary(path: str | Path, summary: dict[str, int | str | float]) -> None:
    output_path = Path(path)
    output_path.parent.mkdir(parents=True, exist_ok=True)
    with output_path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(["metric", "value"])
        for key in sorted(summary):
            writer.writerow([key, summary[key]])


def _read_training_intron_count(path: str | None, value: int | None) -> int | None:
    if value is not None:
        return value
    if not path:
        return None
    with Path(path).open(encoding="utf-8") as handle:
        text = handle.readline().strip()
    return int(text) if text else None


def main(argv: list[str] | None = None) -> None:
    parser = argparse.ArgumentParser(
        description="Score OrionGeno prediction splice-site confidence."
    )
    parser.add_argument("--gff", required=True, help="OrionGeno prediction GFF3/GTF.")
    parser.add_argument("--genome", required=True, help="Genome FASTA used for prediction.")
    parser.add_argument("--hmm", help="Splice HMM/PWM produced by external evidence (PWM only).")
    parser.add_argument("--scores", required=True, help="Output per-transcript TSV report.")
    parser.add_argument("--summary", required=True, help="Output metric summary TSV.")
    parser.add_argument(
        "--annotated-gff", required=True, help="Output GFF/GTF with splice QC attributes."
    )
    parser.add_argument("--training-introns", help="File containing the training intron count.")
    parser.add_argument("--training-intron-count", type=int, help="Training intron count.")
    parser.add_argument("--junction-threshold", type=float, default=4.0)
    parser.add_argument("--high-margin", type=float, default=4.0)
    args = parser.parse_args(argv)
    if not args.hmm:
        parser.error("--hmm is required for PWM scoring")

    training_intron_count = _read_training_intron_count(
        args.training_introns, args.training_intron_count
    )
    with Path(args.gff).open(encoding="utf-8") as annotation_handle:
        annotation_lines = annotation_handle.readlines()
    with Path(args.genome).open(encoding="utf-8") as genome_handle:
        genome_lines = genome_handle.readlines()
    hmm_lines = None
    if args.hmm:
        with Path(args.hmm).open(encoding="utf-8") as hmm_handle:
            hmm_lines = hmm_handle.readlines()

    original_lines, rows, summary = build_splice_qc_rows(
        annotation_lines,
        genome_lines,
        hmm_lines,
        training_intron_count=training_intron_count,
        junction_threshold=args.junction_threshold,
        high_margin=args.high_margin,
    )
    write_scores(args.scores, rows)
    write_summary(args.summary, summary)
    annotated_path = Path(args.annotated_gff)
    annotated_path.parent.mkdir(parents=True, exist_ok=True)
    annotated_path.write_text(
        "".join(annotate_prediction_lines(original_lines, rows)), encoding="utf-8"
    )


if __name__ == "__main__":
    main()
