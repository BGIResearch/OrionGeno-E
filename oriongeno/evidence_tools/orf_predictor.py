"""ORF predictor used by the OrionGeno evidence workflow.

This module intentionally implements only the TransDecoder-compatible surface
that the evidence workflow consumes: a LongOrfs-like peptide file and a
Predict-like GFF3/BED projection for BLAST-retained ORFs.
"""

from __future__ import annotations

import argparse
from dataclasses import dataclass, replace
import json
import math
import os
from pathlib import Path
import sys
from typing import Iterable, TextIO

from oriongeno import __version__

from ..fasta_io import iter_fasta_entries, open_fasta_text
# Aliased to avoid clashing with the module-local reverse-complement helper.
from .sequence_utils import reverse_complement as _reverse_complement

VERSION = f"OrionGeno ORF predictor {__version__}"
DEFAULT_MIN_AA = 100
DEFAULT_MAX_ORFS_PER_TRANSCRIPT = 20
STOP_CODONS = {"TAA", "TAG", "TGA"}
TYPE_RANK = {
    "complete": 0,
    "5prime_partial": 1,
    "3prime_partial": 2,
    "internal": 3,
}

GENETIC_CODE = {
    "TTT": "F",
    "TTC": "F",
    "TTA": "L",
    "TTG": "L",
    "TCT": "S",
    "TCC": "S",
    "TCA": "S",
    "TCG": "S",
    "TAT": "Y",
    "TAC": "Y",
    "TAA": "*",
    "TAG": "*",
    "TGT": "C",
    "TGC": "C",
    "TGA": "*",
    "TGG": "W",
    "CTT": "L",
    "CTC": "L",
    "CTA": "L",
    "CTG": "L",
    "CCT": "P",
    "CCC": "P",
    "CCA": "P",
    "CCG": "P",
    "CAT": "H",
    "CAC": "H",
    "CAA": "Q",
    "CAG": "Q",
    "CGT": "R",
    "CGC": "R",
    "CGA": "R",
    "CGG": "R",
    "ATT": "I",
    "ATC": "I",
    "ATA": "I",
    "ATG": "M",
    "ACT": "T",
    "ACC": "T",
    "ACA": "T",
    "ACG": "T",
    "AAT": "N",
    "AAC": "N",
    "AAA": "K",
    "AAG": "K",
    "AGT": "S",
    "AGC": "S",
    "AGA": "R",
    "AGG": "R",
    "GTT": "V",
    "GTC": "V",
    "GTA": "V",
    "GTG": "V",
    "GCT": "A",
    "GCC": "A",
    "GCA": "A",
    "GCG": "A",
    "GAT": "D",
    "GAC": "D",
    "GAA": "E",
    "GAG": "E",
    "GGT": "G",
    "GGC": "G",
    "GGA": "G",
    "GGG": "G",
}

@dataclass(frozen=True)
class FastaRecord:
    identifier: str
    description: str
    sequence: str

@dataclass(frozen=True)
class OrfCandidate:
    transcript_id: str
    query_id: str
    sequence_length: int
    start: int
    end: int
    orf_type: str
    aa_length: int
    rank: int
    record_order: int
    cds_score: float = 0.0
    score_1: float = 0.0
    score_2: float = 0.0
    score_3: float = 0.0
    score_4: float = 0.0
    score_5: float = 0.0
    score_6: float = 0.0

@dataclass(frozen=True)
class BlastHit:
    query_id: str
    subject_id: str
    identity: str
    evalue: str
    bitscore: float
    order: int
    label: str = ""

def read_fasta(path: str | os.PathLike[str]) -> list[FastaRecord]:
    with open_fasta_text(os.fspath(path)) as handle:
        return [
            FastaRecord(entry.identifier, entry.description, entry.sequence)
            for entry in iter_fasta_entries(handle)
            if entry.identifier
        ]

def _normalise_sequence(sequence: str) -> str:
    return "".join(base if base in "ACGT" else "N" for base in sequence.upper().replace("U", "T"))

def _aa_length(start: int, end: int, has_stop: bool) -> int:
    codons = max(0, (end - start) // 3)
    return max(0, codons - 1) if has_stop else codons

def _orf_type(sequence: str, start: int, end: int) -> str:
    starts_with_atg = sequence[start : start + 3] == "ATG"
    has_terminal_stop = end <= len(sequence) and sequence[end - 3 : end] in STOP_CODONS
    if starts_with_atg and has_terminal_stop:
        return "complete"
    if starts_with_atg:
        return "3prime_partial"
    if has_terminal_stop:
        return "5prime_partial"
    return "internal"

def find_orf_candidates(
    transcript_id: str,
    sequence: str,
    *,
    min_aa: int = DEFAULT_MIN_AA,
    max_orfs: int = DEFAULT_MAX_ORFS_PER_TRANSCRIPT,
    record_order: int = 0,
) -> list[OrfCandidate]:
    """Return ranked ORF candidates on the transcript's sense strand."""

    seq = _normalise_sequence(sequence)
    sequence_length = len(seq)
    raw_candidates: list[tuple[int, int, str, int, int]] = []
    starts = {0, 1, 2}
    stops: set[int] = {sequence_length, sequence_length - 1, sequence_length - 2}

    for pos in range(0, max(0, sequence_length - 2)):
        codon = seq[pos : pos + 3]
        if codon == "ATG":
            starts.add(pos)
        if codon in STOP_CODONS:
            stops.add(pos)

    starts = {pos for pos in starts if 0 <= pos < sequence_length and seq[pos : pos + 3] not in STOP_CODONS}
    stops = {pos for pos in stops if pos >= 0}
    last_stop_by_frame = {0: -1, 1: -1, 2: -1}

    for start in sorted(starts):
        frame = start % 3
        for stop in sorted(stops):
            if stop <= start or (stop - start) % 3 != 0 or start <= last_stop_by_frame[frame]:
                continue
            last_stop_by_frame[frame] = stop
            end = stop + 3
            raw_nt_length = end - start
            if end > sequence_length:
                end -= 3
            if end <= start:
                continue
            orf_type = _orf_type(seq, start, end)
            has_terminal_stop = orf_type in {"complete", "5prime_partial"}
            aa_len = _aa_length(start, end, has_terminal_stop)
            transdecoder_len = raw_nt_length // 3
            if transdecoder_len >= min_aa:
                raw_candidates.append((start, end, orf_type, aa_len, raw_nt_length))
            break

    deduped: dict[tuple[int, int, str], tuple[int, int, str, int, int]] = {}
    for start, end, orf_type, aa_len, raw_nt_length in raw_candidates:
        deduped[(start, end, orf_type)] = (start, end, orf_type, aa_len, raw_nt_length)

    ranked = sorted(
        deduped.values(),
        key=lambda item: (-item[4], item[0], item[1]),
    )[:max_orfs]

    return [
        OrfCandidate(
            transcript_id=transcript_id,
            query_id=f"{transcript_id}.p{index}",
            sequence_length=sequence_length,
            start=start,
            end=end,
            orf_type=orf_type,
            aa_length=aa_len,
            rank=index,
            record_order=record_order,
        )
        for index, (start, end, orf_type, aa_len, _raw_nt_length) in enumerate(ranked, start=1)
    ]

def find_all_orfs(
    records: Iterable[FastaRecord],
    *,
    min_aa: int = DEFAULT_MIN_AA,
    max_orfs: int = DEFAULT_MAX_ORFS_PER_TRANSCRIPT,
) -> list[OrfCandidate]:
    candidates: list[OrfCandidate] = []
    for record_order, record in enumerate(records):
        candidates.extend(
            find_orf_candidates(
                record.identifier,
                record.sequence,
                min_aa=min_aa,
                max_orfs=max_orfs,
                record_order=record_order,
            )
        )
    return candidates

def _state_dir(transcripts: str | os.PathLike[str]) -> Path:
    return Path(str(transcripts) + ".transdecoder_dir")

def _state_path(transcripts: str | os.PathLike[str]) -> Path:
    return _state_dir(transcripts) / "oriongeno_orfs.json"

def _output_prefix(transcripts: str | os.PathLike[str]) -> str:
    return str(transcripts) + ".transdecoder"

def _wrap_sequence(sequence: str, width: int = 60) -> list[str]:
    if not sequence:
        return [""]
    return [sequence[index : index + width] for index in range(0, len(sequence), width)]

def _translate(sequence: str, start: int, end: int, orf_type: str) -> str:
    cds = _normalise_sequence(sequence)[start:end]
    amino_acids: list[str] = []
    for index in range(0, len(cds) - 2, 3):
        amino_acids.append(GENETIC_CODE.get(cds[index : index + 3], "X"))
    return "".join(amino_acids)

def _candidate_sequence_map(records: Iterable[FastaRecord]) -> dict[str, str]:
    return {record.identifier: record.sequence for record in records}

def _serialise_candidates(candidates: Iterable[OrfCandidate], min_aa: int, max_orfs: int) -> dict[str, object]:
    return {
        "version": VERSION,
        "min_aa": min_aa,
        "max_orfs": max_orfs,
        "candidates": [candidate.__dict__ for candidate in candidates],
    }

def _load_state(transcripts: str | os.PathLike[str]) -> tuple[list[OrfCandidate], int, int] | None:
    path = _state_path(transcripts)
    if not path.exists():
        return None
    data = json.loads(path.read_text(encoding="utf-8"))
    candidates = [OrfCandidate(**item) for item in data.get("candidates", [])]
    return candidates, int(data.get("min_aa", DEFAULT_MIN_AA)), int(data.get("max_orfs", DEFAULT_MAX_ORFS_PER_TRANSCRIPT))

def _base_frequencies(records: Iterable[FastaRecord], top_strand_only: bool = True) -> dict[str, float]:
    counts = {base: 0 for base in "ACGT"}
    for record in records:
        for base in _normalise_sequence(record.sequence):
            if base in counts:
                counts[base] += 1
    if not top_strand_only:
        counts = {
            "A": counts["A"] + counts["T"],
            "C": counts["C"] + counts["G"],
            "G": counts["G"] + counts["C"],
            "T": counts["T"] + counts["A"],
        }
    total = sum(counts.values())
    if total == 0:
        return {base: 0.25 for base in "ACGT"}
    # TransDecoder stores base probabilities with sprintf("%.3f") and then
    # parses those rounded values when computing hexamer likelihoods.
    return {base: float(f"{counts[base] / total:.3f}") for base in "ACGT"}

def _translate_cds_for_training(sequence: str) -> str:
    amino_acids: list[str] = []
    seq = _normalise_sequence(sequence)
    for index in range(0, len(seq) - 2, 3):
        amino_acids.append(GENETIC_CODE.get(seq[index : index + 3], "X"))
    return "".join(amino_acids)

def _get_top_longest_entries(
    cds_by_id: dict[str, str],
    num_longest: int,
    *,
    max_len: int = -1,
) -> list[tuple[str, str]]:
    entries = list(cds_by_id.items())
    # The historical ORF ranking sorted by length and then reversed the result;
    # ties therefore keep the reverse input order.
    entries = list(reversed(sorted(entries, key=lambda item: len(item[1]))))
    selected: list[tuple[str, str]] = []
    for identifier, sequence in entries:
        if max_len > 0 and len(sequence) > max_len:
            continue
        selected.append((identifier, sequence))
        if len(selected) >= num_longest:
            break
    return selected

def _exclude_similar_cds(entries: Iterable[tuple[str, str]]) -> list[tuple[str, str]]:
    wmer_size = 5
    max_per_id = 80.0
    captured: dict[str, list[str]] = {}
    seq_data = list(entries)
    seq_data = list(reversed(sorted(seq_data, key=lambda item: len(item[1]))))
    retained: list[tuple[str, str]] = []

    for accession, sequence in seq_data:
        protein = _translate_cds_for_training(sequence)
        spaced_wmers = {protein[index : index + wmer_size] for index in range(0, len(protein) - wmer_size + 1, wmer_size)}
        if not spaced_wmers:
            continue
        seen_counts: dict[str, int] = {}
        for wmer in spaced_wmers:
            for seen_accession in captured.get(wmer, []):
                seen_counts[seen_accession] = seen_counts.get(seen_accession, 0) + 1

        pct_unique_wmers = float(f"{(len(spaced_wmers) / (len(protein) / wmer_size) * 100):.2f}") if protein else 0.0
        if pct_unique_wmers < 30:
            continue

        proxy_per_id = 0.0
        if seen_counts:
            max_seen_count = max(seen_counts.values())
            proxy_per_id = float(f"{(max_seen_count / len(spaced_wmers) * 100):.2f}")

        if proxy_per_id <= max_per_id:
            retained.append((accession, sequence))
            overlapping_wmers = {protein[index : index + wmer_size] for index in range(0, len(protein) - wmer_size + 1)}
            for wmer in overlapping_wmers:
                captured.setdefault(wmer, []).append(accession)

    return retained

def _top_training_cds(cds_by_id: dict[str, str], top_n: int = 500, max_len: int = 5000) -> list[str]:
    red_num = top_n * 10
    top_redundant = _get_top_longest_entries(cds_by_id, red_num, max_len=max_len)
    nonredundant = _exclude_similar_cds(top_redundant)
    return [sequence for _identifier, sequence in _get_top_longest_entries(dict(nonredundant), top_n)]

def _build_hexamer_scores(training_sequences: Iterable[str], base_freqs: dict[str, float]) -> dict[str, float]:
    framed_kmers: dict[str, int] = {}
    for sequence in training_sequences:
        seq = _normalise_sequence(sequence)
        seq_len = len(seq)
        for markov_order in range(6):
            for index in range(markov_order, seq_len):
                frame = index % 3
                if index == seq_len - 3 and frame == 0 and seq[index : index + 3] in STOP_CODONS:
                    break
                if markov_order == 0:
                    framed_kmers[f"FRAME-{frame}"] = framed_kmers.get(f"FRAME-{frame}", 0) + 1
                kmer = seq[index - markov_order : index + 1]
                framed_kmers[f"{kmer}-{frame}"] = framed_kmers.get(f"{kmer}-{frame}", 0) + 1

    scores: dict[str, float] = {}
    for framed_kmer, count in framed_kmers.items():
        if framed_kmer.startswith("FRAME-"):
            continue
        kmer, frame_text = framed_kmer.rsplit("-", 1)
        if any(base not in "GATC" for base in kmer):
            continue
        frame = int(frame_text)
        prev_frame = frame - 1
        if prev_frame < 0:
            prev_frame = 2
        if len(kmer) > 1:
            prefix = kmer[:-1]
            prefix_count = framed_kmers.get(f"{prefix}-{prev_frame}", 0)
        else:
            prefix_count = framed_kmers.get(f"FRAME-{prev_frame}", 0)
        markov_prob = (count + 1) / (prefix_count + 4)
        background = base_freqs.get(kmer[-1], 0.25) or 0.25
        scores[framed_kmer] = __import__("math").log(markov_prob / background)
    return scores

def _score_markov(sequence: str, hexamer_scores: dict[str, float], markov_order: int = 5) -> float:
    seq = _normalise_sequence(sequence)
    seq_len = len(seq)
    if seq_len < markov_order + 1:
        return 0.0
    score = 0.0
    for index in range(seq_len):
        frame = index % 3
        if index == seq_len - 3 and frame == 0 and seq[index : index + 3] in STOP_CODONS:
            break
        markov_use = min(index, markov_order)
        kmer = seq[index - markov_use : index + 1]
        score += hexamer_scores.get(f"{kmer}-{frame}", 0.0)
    return score

def _six_frame_scores(sequence: str, hexamer_scores: dict[str, float]) -> tuple[float, float, float, float, float, float]:
    seq = _normalise_sequence(sequence)
    rev = _reverse_complement(seq)
    return (
        _score_markov(seq, hexamer_scores),
        _score_markov(seq[1:], hexamer_scores),
        _score_markov(seq[2:], hexamer_scores),
        _score_markov(rev, hexamer_scores),
        _score_markov(rev[1:], hexamer_scores),
        _score_markov(rev[2:], hexamer_scores),
    )

def assign_coding_scores(
    candidates: list[OrfCandidate],
    records: Iterable[FastaRecord],
) -> tuple[list[OrfCandidate], dict[str, tuple[float, float, float, float, float, float]]]:
    record_list = list(records)
    sequences = _candidate_sequence_map(record_list)
    cds_by_id: dict[str, str] = {}
    for candidate in candidates:
        cds_by_id[candidate.query_id] = _normalise_sequence(sequences[candidate.transcript_id])[
            candidate.start : candidate.end
        ]
    training = _top_training_cds(cds_by_id)
    if not training:
        return candidates, {}
    hexamer_scores = _build_hexamer_scores(training, _base_frequencies(record_list, top_strand_only=True))
    rescored: list[OrfCandidate] = []
    score_table: dict[str, tuple[float, float, float, float, float, float]] = {}
    for candidate in candidates:
        scores = _six_frame_scores(cds_by_id[candidate.query_id], hexamer_scores)
        score_table[candidate.query_id] = scores
        score_1, score_2, score_3, _score_4, _score_5, _score_6 = scores
        cds_score = score_1 if score_1 > 0 and score_1 > max(score_2, score_3) else 0.0
        rescored.append(
            OrfCandidate(
                transcript_id=candidate.transcript_id,
                query_id=candidate.query_id,
                sequence_length=candidate.sequence_length,
                start=candidate.start,
                end=candidate.end,
                orf_type=candidate.orf_type,
                aa_length=candidate.aa_length,
                rank=candidate.rank,
                record_order=candidate.record_order,
                cds_score=cds_score,
                score_1=score_1,
                score_2=score_2,
                score_3=score_3,
                score_4=_score_4,
                score_5=_score_5,
                score_6=_score_6,
            )
        )
    return rescored, score_table

def write_long_orfs(
    transcripts: str | os.PathLike[str],
    *,
    min_aa: int = DEFAULT_MIN_AA,
    max_orfs: int = DEFAULT_MAX_ORFS_PER_TRANSCRIPT,
) -> list[OrfCandidate]:
    records = read_fasta(transcripts)
    sequences = _candidate_sequence_map(records)
    candidates, score_table = assign_coding_scores(find_all_orfs(records, min_aa=min_aa, max_orfs=max_orfs), records)
    state_dir = _state_dir(transcripts)
    state_dir.mkdir(parents=True, exist_ok=True)
    (_state_path(transcripts)).write_text(
        json.dumps(_serialise_candidates(candidates, min_aa, max_orfs), indent=2, sort_keys=True) + "\n",
        encoding="utf-8",
    )

    pep_path = state_dir / "longest_orfs.pep"
    cds_path = state_dir / "longest_orfs.cds"
    scores_path = state_dir / "longest_orfs.cds.scores"
    with (
        pep_path.open("w", encoding="utf-8") as pep_handle,
        cds_path.open("w", encoding="utf-8") as cds_handle,
        scores_path.open("w", encoding="utf-8") as scores_handle,
    ):
        scores_handle.write("#acc\tMarkov_order\tseq_length\tscore_1\tscore_2\tscore_3\tscore_4\tscore_5\tscore_6\n")
        for candidate in candidates:
            sequence = sequences[candidate.transcript_id]
            peptide = _translate(sequence, candidate.start, candidate.end, candidate.orf_type)
            cds = _normalise_sequence(sequence)[candidate.start : candidate.end]
            header = (
                f"{candidate.query_id} type:{candidate.orf_type} "
                f"len:{candidate.aa_length} coords:{candidate.start + 1}-{candidate.end}"
            )
            pep_handle.write(f">{header}\n")
            for chunk in _wrap_sequence(peptide):
                pep_handle.write(chunk + "\n")
            cds_handle.write(f">{header}\n")
            for chunk in _wrap_sequence(cds):
                cds_handle.write(chunk + "\n")
            scores = score_table.get(candidate.query_id, (0.0, 0.0, 0.0, 0.0, 0.0, 0.0))
            scores_handle.write(
                f"{candidate.query_id}\t5\t{len(cds)}\t"
                + "\t".join(f"{score:.2f}" for score in scores)
                + "\n"
            )
    return candidates

def _parse_float(value: str, default: float = 0.0) -> float:
    try:
        return float(value)
    except ValueError:
        return default

def parse_blast_hits(path: str | os.PathLike[str]) -> dict[str, BlastHit]:
    best: dict[str, BlastHit] = {}
    labels: dict[str, str] = {}
    if not path:
        return best
    with open(path, encoding="utf-8") as handle:
        for order, raw_line in enumerate(handle):
            if not raw_line.strip():
                continue
            fields = raw_line.rstrip("\n").split("\t")
            if len(fields) < 12:
                fields = raw_line.split()
            if len(fields) < 12:
                continue
            hit = BlastHit(
                query_id=fields[0],
                subject_id=fields[1],
                identity=fields[2],
                evalue=fields[10],
                bitscore=_parse_float(fields[11]),
                order=order,
            )
            labels[hit.query_id] = labels.get(hit.query_id, "") + f",{hit.subject_id}|{hit.identity}|{hit.evalue}"
            current = best.get(hit.query_id)
            if current is None or (hit.bitscore, -hit.order) > (current.bitscore, -current.order):
                best[hit.query_id] = hit
    return {query_id: replace(hit, label=labels.get(query_id, "")) for query_id, hit in best.items()}

def _hit_label(hit: BlastHit | None) -> str:
    if hit is None:
        return ""
    if hit.label:
        return hit.label
    return f",{hit.subject_id}|{hit.identity}|{hit.evalue}"

def _candidate_score(candidate: OrfCandidate) -> float:
    return candidate.score_1

def select_predict_orfs(
    candidates: Iterable[OrfCandidate],
    hits: dict[str, BlastHit],
    *,
    retain_blast_hits: bool,
    single_best_only: bool,
) -> list[tuple[OrfCandidate, BlastHit | None]]:
    by_transcript: dict[str, tuple[OrfCandidate, BlastHit | None]] = {}
    selected: list[tuple[OrfCandidate, BlastHit | None]] = []

    for candidate in candidates:
        hit = hits.get(candidate.query_id)
        if retain_blast_hits and hit is None:
            if candidate.cds_score <= 0:
                continue
        if not single_best_only:
            selected.append((candidate, hit))
            continue

        current = by_transcript.get(candidate.transcript_id)
        if current is None:
            by_transcript[candidate.transcript_id] = (candidate, hit)
            continue

        current_candidate, current_hit = current
        current_homology = 1 if current_hit is not None else 0
        candidate_homology = 1 if hit is not None else 0
        candidate_key = (
            candidate_homology,
            candidate.aa_length,
        )
        current_key = (
            current_homology,
            current_candidate.aa_length,
        )
        if candidate_key > current_key:
            by_transcript[candidate.transcript_id] = (candidate, hit)

    if single_best_only:
        winners = {candidate.query_id for candidate, _hit in by_transcript.values()}
        selected = [(candidate, hits.get(candidate.query_id)) for candidate in candidates if candidate.query_id in winners]
    return selected

class StartPwm:
    def __init__(self) -> None:
        self.pos_freqs: list[dict[str, int]] = []
        self.pos_probs: list[dict[str, float]] = []

    @property
    def length(self) -> int:
        return len(self.pos_probs) if self.pos_probs else len(self.pos_freqs)

    def add_feature(self, feature: str) -> None:
        feature = feature.upper()
        if any(base not in "GATC" for base in feature):
            return
        if self.length and len(feature) != self.length:
            raise ValueError(f"PWM length {self.length} and feature length {len(feature)} differ")
        while len(self.pos_freqs) < len(feature):
            self.pos_freqs.append({})
        for index, base in enumerate(feature):
            self.pos_freqs[index][base] = self.pos_freqs[index].get(base, 0) + 1

    def remove_feature(self, feature: str) -> None:
        feature = feature.upper()
        if any(base not in "GATC" for base in feature):
            return
        for index, base in enumerate(feature):
            self.pos_freqs[index][base] = self.pos_freqs[index].get(base, 0) - 1

    def build(self) -> None:
        self.pos_probs = []
        for freqs in self.pos_freqs:
            total = sum(freqs.values())
            probs: dict[str, float] = {}
            for base in "GATC":
                probs[base] = float(f"{(freqs.get(base, 0) + 0.1) / (total + 0.4):.6f}")
            self.pos_probs.append(probs)

    def score_plus_minus(
        self,
        feature: str,
        minus_pwm: "StartPwm",
        pwm_range: tuple[int, int] | None = None,
    ) -> float | None:
        feature = feature.upper()
        if any(base not in "GATC" for base in feature):
            return None
        if len(feature) != self.length:
            raise ValueError(f"PWM length {self.length} and feature length {len(feature)} differ")
        start, end = pwm_range if pwm_range is not None else (0, self.length - 1)
        score = 0.0
        for index in range(start, end + 1):
            base = feature[index]
            prob = self.pos_probs[index].get(base, 0.0)
            prob_rand = minus_pwm.pos_probs[index].get(base, 0.0)
            if not prob or not prob_rand:
                return None
            score += math.log(prob / prob_rand)
        return score

    def write(self, path: Path) -> None:
        with path.open("w", encoding="utf-8") as handle:
            handle.write("pos\tG\tA\tT\tC\n")
            for index, probs in enumerate(self.pos_probs):
                handle.write(
                    "\t".join([str(index), *(str(probs.get(base, 0.0)) for base in "GATC")]) + "\n"
                )

def _feature_seq(sequence: str, start_index: int, pwm_left: int = 20, pwm_right: int = 10) -> str | None:
    pwm_length = pwm_left + 3 + pwm_right
    begin = start_index - pwm_left
    end = begin + pwm_length
    if begin < 0 or end > len(sequence):
        return None
    return sequence[begin:end]

def _top_training_candidates(
    candidates: Iterable[OrfCandidate],
    sequences: dict[str, str],
    top_n: int = 500,
    max_len: int = 5000,
) -> list[OrfCandidate]:
    by_id = {candidate.query_id: candidate for candidate in candidates}
    cds_by_id = {
        candidate.query_id: _normalise_sequence(sequences[candidate.transcript_id])[candidate.start : candidate.end]
        for candidate in by_id.values()
    }
    top_redundant = _get_top_longest_entries(cds_by_id, top_n * 10, max_len=max_len)
    nonredundant = _exclude_similar_cds(top_redundant)
    top_ids = [identifier for identifier, _sequence in _get_top_longest_entries(dict(nonredundant), top_n)]
    return [by_id[identifier] for identifier in top_ids]

def _build_start_features(
    training_candidates: Iterable[OrfCandidate],
    sequences: dict[str, str],
) -> tuple[list[str], list[str]]:
    plus_features: list[str] = []
    minus_features: list[str] = []
    for candidate in training_candidates:
        sequence = _normalise_sequence(sequences[candidate.transcript_id])
        start = candidate.start
        if sequence[start : start + 3] != "ATG":
            continue
        feature = _feature_seq(sequence, start)
        if feature is not None:
            plus_features.append(feature)

        downstream = sequence[start + 2 :]
        search_start = downstream.find("ATG")
        while search_start != -1:
            minus_feature = _feature_seq(downstream, search_start)
            if minus_feature is not None:
                minus_features.append(minus_feature)
            search_start = downstream.find("ATG", search_start + 1)
    return plus_features, minus_features

def _build_pwm(features: Iterable[str]) -> StartPwm:
    pwm = StartPwm()
    for feature in features:
        pwm.add_feature(feature)
    pwm.build()
    return pwm

class _Drand48:
    def __init__(self, seed: int = 1) -> None:
        self._state = (seed << 16) + 0x330E

    def random(self) -> float:
        self._state = (0x5DEECE66D * self._state + 0xB) & ((1 << 48) - 1)
        return self._state / float(1 << 48)

def _deterministic_shuffle(items: Iterable[str], rng: _Drand48 | None = None) -> list[str]:
    shuffled = list(items)
    rand = rng if rng is not None else _Drand48(1)
    for index in range(len(shuffled) - 1, 0, -1):
        swap_index = int(rand.random() * (index + 1))
        shuffled[index], shuffled[swap_index] = shuffled[swap_index], shuffled[index]
    return shuffled

def _deplete_feature_noise(plus_features: list[str], minus_pwm: StartPwm) -> tuple[StartPwm, list[str]]:
    if not plus_features:
        return _build_pwm([]), []
    features = _deterministic_shuffle(plus_features)
    num_incorporate = max(1, int(len(features) * 30 / 100))
    init_features: list[str] = []
    pwm_plus = StartPwm()
    for _index in range(min(num_incorporate, len(features))):
        feature = features.pop()
        init_features.append(feature)
        pwm_plus.add_feature(feature)
    pwm_plus.build()

    scored_features: list[dict[str, object]] = []
    for feature in init_features:
        score = pwm_plus.score_plus_minus(feature, minus_pwm)
        if score is not None:
            scored_features.append({"score": score, "seq": feature})
    scored_features.sort(key=lambda item: float(item["score"]))
    if not scored_features:
        return pwm_plus, init_features

    for feature in features:
        score = pwm_plus.score_plus_minus(feature, minus_pwm)
        if score is None:
            continue
        worst_score = float(scored_features[0]["score"])
        if score > worst_score:
            purge = scored_features.pop(0)
            scored_features.append({"score": score, "seq": feature})
            pwm_plus.remove_feature(str(purge["seq"]))
            pwm_plus.add_feature(feature)
            pwm_plus.build()
            for scored in scored_features:
                rescored = pwm_plus.score_plus_minus(str(scored["seq"]), minus_pwm)
                scored["score"] = -math.inf if rescored is None else rescored
            scored_features.sort(key=lambda item: float(item["score"]))

    retained_features: list[str] = []
    for scored in scored_features:
        if float(scored["score"]) > 0:
            retained_features.append(str(scored["seq"]))
        else:
            pwm_plus.remove_feature(str(scored["seq"]))
    if retained_features:
        pwm_plus.build()
    return pwm_plus, retained_features

def _score_start_features(
    plus_features: list[str],
    minus_features: list[str],
    *,
    atg_position: int = 20,
    rounds: int = 5,
    fraction_train: float = 0.75,
    max_feature_select: int = 1000,
) -> list[tuple[str, str, float]]:
    if not plus_features or not minus_features:
        return []
    pwm_length = len(plus_features[0])
    upstream_max = atg_position
    downstream_max = pwm_length - (atg_position + 1 + 2)
    combos = [(up, down) for up in range(1, upstream_max + 1) for down in range(1, downstream_max + 1)]
    compat_rng = _Drand48(1)
    rows: list[tuple[str, str, float]] = []

    def sample(features: list[str]) -> tuple[list[str], list[str]]:
        shuffled = _deterministic_shuffle(features, compat_rng)
        train_count = int(fraction_train * len(shuffled))
        return shuffled[:train_count], shuffled[train_count:]

    for _round in range(rounds):
        plus_train, plus_test = sample(plus_features)
        minus_train, minus_test = sample(minus_features)
        if not plus_train or not minus_train or not plus_test or not minus_test:
            return []
        pwm_plus = _build_pwm(plus_train)
        pwm_minus = _build_pwm(minus_train)
        for up, down in combos:
            range_left = atg_position - up
            range_right = atg_position + 2 + down
            local_len = up + down
            category = f"{up},{down}"
            for label, feature_set in (("pos", plus_test), ("neg", minus_test)):
                for feature in feature_set[:max_feature_select]:
                    score = pwm_plus.score_plus_minus(feature, pwm_minus, (range_left, range_right))
                    if score is not None:
                        rows.append((category, label, float(f"{score / local_len:.3f}")))
    return rows

def _compute_roc_params(rows: list[tuple[str, str, float]]) -> tuple[tuple[int, int], float] | None:
    if not rows:
        return None
    min_val = min(score for _category, _label, score in rows)
    max_val = max(score for _category, _label, score in rows)
    delta = (max_val - min_val) / 10
    if delta == 0:
        return None
    by_category: dict[str, list[tuple[str, float]]] = {}
    for category, label, score in rows:
        by_category.setdefault(category, []).append((label, score))

    roc_by_category: dict[str, list[tuple[float, float, float, float]]] = {}
    best_auc = -1.0
    best_category = ""
    for category in sorted(by_category):
        thresholds: list[tuple[float, float, float, float]] = []
        threshold = min_val
        while threshold < max_val:
            tp = tn = fp = fn = 0
            for label, score in by_category[category]:
                if label == "pos":
                    if score >= threshold:
                        tp += 1
                    else:
                        fn += 1
                else:
                    if score >= threshold:
                        fp += 1
                    else:
                        tn += 1
            tpr = tp / (tp + fn) if tp + fn else 0.0
            fpr = fp / (fp + tn) if fp + tn else 0.0
            f1 = (2 * tp) / (2 * tp + fp + fn) if 2 * tp + fp + fn else 0.0
            thresholds.append((threshold, tpr, fpr, f1))
            threshold += delta
        vals = [(0.0, 0.0), *sorted((fpr, tpr) for _threshold, tpr, fpr, _f1 in thresholds), (1.0, 1.0)]
        auc = 0.0
        for (x1, y1), (x2, y2) in zip(vals, vals[1:]):
            auc += (x2 - x1) * min(y1, y2) + 0.5 * (x2 - x1) * abs(y2 - y1)
        roc_by_category[category] = thresholds
        if auc > best_auc:
            best_auc = auc
            best_category = category

    if not best_category:
        return None
    best_threshold = None
    best_f1 = -1.0
    for threshold, _tpr, _fpr, f1 in roc_by_category[best_category]:
        if f1 > best_f1:
            best_f1 = f1
            best_threshold = threshold
    if best_threshold is None:
        return None
    left, right = (int(value) for value in best_category.split(","))
    return (left, right), best_threshold

def _write_start_refinement_debug(
    state_dir: Path,
    plus_features: list[str],
    minus_features: list[str],
    plus_pwm: StartPwm,
    minus_pwm: StartPwm,
    enhanced_plus_features: list[str],
    enhanced_plus_pwm: StartPwm,
) -> None:
    (state_dir / "start_refinement.+.features").write_text("\n".join(plus_features) + ("\n" if plus_features else ""), encoding="utf-8")
    (state_dir / "start_refinement.-.features").write_text("\n".join(minus_features) + ("\n" if minus_features else ""), encoding="utf-8")
    (state_dir / "start_refinement.enhanced.+.features").write_text(
        "\n".join(enhanced_plus_features) + ("\n" if enhanced_plus_features else ""),
        encoding="utf-8",
    )
    plus_pwm.write(state_dir / "start_refinement.+.pwm")
    minus_pwm.write(state_dir / "start_refinement.-.pwm")
    enhanced_plus_pwm.write(state_dir / "start_refinement.enhanced.+.pwm")

def refine_start_codons(
    selected: Iterable[tuple[OrfCandidate, BlastHit | None]],
    candidates: Iterable[OrfCandidate],
    sequences: dict[str, str],
    state_dir: Path,
) -> list[tuple[OrfCandidate, BlastHit | None]]:
    selected_list = list(selected)
    training_candidates = _top_training_candidates(candidates, sequences)
    plus_features, minus_features = _build_start_features(training_candidates, sequences)
    if not plus_features or not minus_features:
        return selected_list

    plus_pwm = _build_pwm(plus_features)
    minus_pwm = _build_pwm(minus_features)
    enhanced_plus_pwm, enhanced_plus_features = _deplete_feature_noise(plus_features, minus_pwm)
    if not enhanced_plus_features:
        enhanced_plus_pwm = plus_pwm
        enhanced_plus_features = plus_features
    params = _compute_roc_params(_score_start_features(enhanced_plus_features, minus_features))
    if params is None:
        return selected_list
    (range_left_count, range_right_count), threshold = params
    pwm_range = (20 - range_left_count - 1, 20 + 2 + range_right_count - 1)
    _write_start_refinement_debug(
        state_dir,
        plus_features,
        minus_features,
        plus_pwm,
        minus_pwm,
        enhanced_plus_features,
        enhanced_plus_pwm,
    )

    refined: list[tuple[OrfCandidate, BlastHit | None]] = []
    alt_score_lines: list[str] = []
    for candidate, hit in selected_list:
        sequence = _normalise_sequence(sequences[candidate.transcript_id])
        if sequence[candidate.start : candidate.start + 3] == "ATG":
            refined.append((candidate, hit))
            continue

        orf_len = candidate.end - candidate.start
        max_search_pos = max(candidate.start + 30, candidate.start + int(15 * orf_len / 100))
        alt_scores: list[str] = []
        best_start: int | None = None
        best_score: float | None = None
        pos = sequence.find("ATG")
        while pos != -1:
            if pos > max_search_pos:
                break
            if pos > candidate.start and (pos - candidate.start) % 3 == 0:
                feature_start = pos - 20
                if feature_start > 0:
                    feature = sequence[feature_start : feature_start + enhanced_plus_pwm.length]
                    if len(feature) == enhanced_plus_pwm.length:
                        score = enhanced_plus_pwm.score_plus_minus(feature, minus_pwm, pwm_range)
                        if score is not None:
                            rounded_score = float(f"{score:.3f}")
                            short_peptide = _translate_cds_for_training(sequence[pos : pos + 15])
                            alt_scores.append(f"{pos}_{short_peptide}_{rounded_score:.3f}")
                            if rounded_score >= threshold and (
                                best_score is None or rounded_score > best_score
                            ):
                                best_start = pos
                                best_score = rounded_score
            pos = sequence.find("ATG", pos + 1)

        if alt_scores:
            gene_id = f"GENE.{candidate.transcript_id}~~{candidate.query_id}"
            alt_score_lines.append("\t".join([candidate.transcript_id, gene_id, *alt_scores]))

        if best_start is None:
            refined.append((candidate, hit))
            continue

        new_type = candidate.orf_type
        if new_type == "internal":
            new_type = "3prime_partial"
        elif new_type == "5prime_partial":
            new_type = "complete"
        has_terminal_stop = new_type in {"complete", "5prime_partial"}
        refined_candidate = replace(
            candidate,
            start=best_start,
            orf_type=new_type,
            aa_length=_aa_length(best_start, candidate.end, has_terminal_stop),
        )
        refined.append((refined_candidate, hit))

    (state_dir / "start_refinement.alt_start_scores").write_text(
        "\n".join(alt_score_lines) + ("\n" if alt_score_lines else ""),
        encoding="utf-8",
    )
    return refined

def _gff_attr(value: str) -> str:
    return value.replace(";", "_").replace('"', "_").replace("\t", "_")

def write_predict_outputs(
    transcripts: str | os.PathLike[str],
    selected: Iterable[tuple[OrfCandidate, BlastHit | None]],
    sequences: dict[str, str],
) -> None:
    prefix = _output_prefix(transcripts)
    gff_path = Path(prefix + ".gff3")
    bed_path = Path(prefix + ".bed")
    pep_path = Path(prefix + ".pep")
    cds_path = Path(prefix + ".cds")
    gff_path.parent.mkdir(parents=True, exist_ok=True)

    with (
        gff_path.open("w", encoding="utf-8") as gff_handle,
        bed_path.open("w", encoding="utf-8") as bed_handle,
        pep_path.open("w", encoding="utf-8") as pep_handle,
        cds_path.open("w", encoding="utf-8") as cds_handle,
    ):
        bed_handle.write(f"track name='{gff_path.name}'\n")
        for candidate, hit in selected:
            seq_len = candidate.sequence_length
            if candidate.end <= candidate.start or seq_len <= 0:
                continue
            gene_id = f"GENE.{candidate.transcript_id}~~{candidate.query_id}"
            score = _candidate_score(candidate)
            hit_label = _hit_label(hit)
            name = _gff_attr(f"ORF type:{candidate.orf_type} (+),score={score:.2f}{hit_label}")
            gff_handle.write(
                "\t".join(
                    [
                        candidate.transcript_id,
                        "OrionGeno_ORF",
                        "gene",
                        "1",
                        str(seq_len),
                        ".",
                        "+",
                        ".",
                        f'ID={gene_id};Name="{name}"',
                    ]
                )
                + "\n"
            )
            gff_handle.write(
                "\t".join(
                    [
                        candidate.transcript_id,
                        "OrionGeno_ORF",
                        "mRNA",
                        "1",
                        str(seq_len),
                        ".",
                        "+",
                        ".",
                        f'ID={candidate.query_id};Parent={gene_id};Name="{name}"',
                    ]
                )
                + "\n"
            )
            gff_handle.write(
                "\t".join(
                    [
                        candidate.transcript_id,
                        "OrionGeno_ORF",
                        "exon",
                        "1",
                        str(seq_len),
                        ".",
                        "+",
                        ".",
                        f"ID={candidate.query_id}.exon1;Parent={candidate.query_id}",
                    ]
                )
                + "\n"
            )
            gff_handle.write(
                "\t".join(
                    [
                        candidate.transcript_id,
                        "OrionGeno_ORF",
                        "CDS",
                        str(candidate.start + 1),
                        str(candidate.end),
                        ".",
                        "+",
                        "0",
                        f"ID=cds.{candidate.query_id};Parent={candidate.query_id}",
                    ]
                )
                + "\n\n"
            )

            bed_name = (
                f"ID={candidate.query_id};{gene_id};"
                f"ORF_type:{candidate.orf_type}_(+),score={score:.2f}{hit_label}"
            )
            bed_handle.write(
                "\t".join(
                    [
                        candidate.transcript_id,
                        "0",
                        str(seq_len),
                        bed_name,
                        "0",
                        "+",
                        str(candidate.start),
                        str(candidate.end),
                        "0",
                        "1",
                        str(seq_len),
                        "0",
                    ]
                )
                + "\n"
            )

            sequence = sequences[candidate.transcript_id]
            peptide = _translate(sequence, candidate.start, candidate.end, candidate.orf_type)
            cds = _normalise_sequence(sequence)[candidate.start : candidate.end]
            pep_handle.write(f">{candidate.query_id}\n")
            for chunk in _wrap_sequence(peptide):
                pep_handle.write(chunk + "\n")
            cds_handle.write(f">{candidate.query_id}\n")
            for chunk in _wrap_sequence(cds):
                cds_handle.write(chunk + "\n")

def run_long_orfs(argv: list[str], stdout: TextIO | None = None) -> None:
    parser = argparse.ArgumentParser(description="Find sense-strand long ORFs in transcript FASTA.")
    parser.add_argument("-t", "--transcripts", required=True)
    parser.add_argument("-m", "--min_protein_length", type=int, default=DEFAULT_MIN_AA)
    parser.add_argument("--max-orfs-per-transcript", type=int, default=DEFAULT_MAX_ORFS_PER_TRANSCRIPT)
    args = parser.parse_args(argv)

    candidates = write_long_orfs(
        args.transcripts,
        min_aa=args.min_protein_length,
        max_orfs=args.max_orfs_per_transcript,
    )
    out = sys.stdout if stdout is None else stdout
    out.write(f"OrionGeno ORF predictor wrote {len(candidates)} ORFs for {args.transcripts}\n")

def run_predict(argv: list[str], stdout: TextIO | None = None) -> None:
    parser = argparse.ArgumentParser(description="Project retained ORFs back onto transcript FASTA.")
    parser.add_argument("-t", "--transcripts", required=True)
    parser.add_argument("--single_best_only", action="store_true")
    parser.add_argument("--retain_blastp_hits", default="")
    parser.add_argument("--max-orfs-per-transcript", type=int, default=DEFAULT_MAX_ORFS_PER_TRANSCRIPT)
    args = parser.parse_args(argv)

    records = read_fasta(args.transcripts)
    sequences = _candidate_sequence_map(records)
    state = _load_state(args.transcripts)
    if state is None:
        candidates, _score_table = assign_coding_scores(find_all_orfs(records, max_orfs=args.max_orfs_per_transcript), records)
    else:
        candidates, _min_aa, _max_orfs = state
    hits = parse_blast_hits(args.retain_blastp_hits) if args.retain_blastp_hits else {}
    selected = select_predict_orfs(
        candidates,
        hits,
        retain_blast_hits=bool(args.retain_blastp_hits),
        single_best_only=args.single_best_only,
    )
    selected = refine_start_codons(selected, candidates, sequences, _state_dir(args.transcripts))
    write_predict_outputs(args.transcripts, selected, sequences)
    out = sys.stdout if stdout is None else stdout
    out.write(f"OrionGeno ORF predictor retained {len(selected)} ORFs for {args.transcripts}\n")

def main(argv: list[str] | None = None) -> None:
    args = sys.argv[1:] if argv is None else list(argv)
    program = os.path.basename(sys.argv[0]).lower()
    if not args and ("long" in program or "predict" in program):
        args = ["long-orfs" if "long" in program else "predict"]
    elif args and args[0] in {"--version", "-V"}:
        print(VERSION)
        return
    elif "long" in program and (not args or args[0] not in {"long-orfs", "predict"}):
        args = ["long-orfs", *args]
    elif "predict" in program and (not args or args[0] not in {"long-orfs", "predict"}):
        args = ["predict", *args]

    if len(args) >= 2 and args[1] in {"--version", "-V"}:
        print(VERSION)
        return

    parser = argparse.ArgumentParser(description="OrionGeno ORF prediction commands.")
    sub = parser.add_subparsers(dest="command", required=True)
    sub.add_parser("long-orfs", add_help=False)
    sub.add_parser("predict", add_help=False)
    parsed = parser.parse_args(args[:1])
    command_args = args[1:]

    if parsed.command == "long-orfs":
        run_long_orfs(command_args)
    elif parsed.command == "predict":
        run_predict(command_args)
    else:
        raise SystemExit(f"Unknown command: {parsed.command}")

if __name__ == "__main__":
    main()
