"""Translate CDS candidates and search the configured homologous proteins."""

import hashlib
import json
import logging
import math
import os
import shutil
from pathlib import Path
from oriongeno.merge.provenance import _sha256_file
from .common import annotation_models, execute, fasta, save

FIELDS = [
    "qseqid",
    "sseqid",
    "pident",
    "length",
    "qstart",
    "qend",
    "sstart",
    "send",
    "evalue",
    "bitscore",
    "qlen",
    "slen",
    "qcovhsp",
    "scovhsp",
]


def extract_protein(query, genome, proteins, directory, threads, *, input_fingerprints=None):
    """Reuse protein predictors independently of RNA inputs and merge policy."""
    directory = Path(directory)
    directory.mkdir(parents=True, exist_ok=True)
    inputs = [query, genome] + ([proteins] if proteins else [])
    known = input_fingerprints or {}
    tools = ["gffread"] + (["diamond"] if proteins else [])
    executables = {name: shutil.which(name) for name in tools}
    for name, executable in executables.items():
        if executable is None:
            raise FileNotFoundError(f"Required protein feature tool is unavailable: {name}")
    package = Path(__file__).resolve().parents[1]
    code = [Path(__file__), Path(__file__).with_name("common.py"),
            package / "merge/annotation.py", package / "annotation_io.py",
            package / "fasta_io.py", package / "cds_conventions.py"]
    signature = {
        "inputs": [known.get(os.fspath(path)) or _sha256_file(path) for path in inputs],
        "tools": {name: _sha256_file(executable) for name, executable in executables.items()},
        "threads": threads,
        "code": {str(path.relative_to(package)): _sha256_file(path) for path in code},
    }
    result_path = directory / "protein_features.json"
    try:
        cached = json.loads(result_path.read_text(encoding="utf-8"))
        rows = cached["rows"]
        digest = hashlib.sha256(json.dumps(rows, sort_keys=True).encode()).hexdigest()
        if cached["signature"] == signature and cached["sha256"] == digest:
            logging.info("Reusing protein features: %s", result_path)
            return rows
    except (OSError, ValueError, KeyError, TypeError):
        pass
    rows = _extract_protein(query, genome, proteins, directory, threads)
    if signature["inputs"] != [_sha256_file(path) for path in inputs]:
        raise ValueError("A protein feature input changed during preparation.")
    digest = hashlib.sha256(json.dumps(rows, sort_keys=True).encode()).hexdigest()
    temporary = result_path.with_suffix(".json.tmp")
    save(temporary, {"signature": signature, "rows": rows, "sha256": digest})
    os.replace(temporary, result_path)
    return rows


def _extract_protein(query, genome, proteins, directory, threads):
    translate = ["gffread", query, "-g", genome, "-S", "-y", directory / "translated.fa"]
    execute(translate, directory / "translation.log")
    sequences = {}
    with (directory / "queries.fa").open("w") as stream:
        for tid, sequence in fasta(directory / "translated.fa"):
            if not tid not in sequences:
                raise ValueError("Invalid feature input: tid not in sequences")
            sequence = sequence.upper()
            terminal_stop = sequence.endswith("*")
            sequence = sequence[:-1] if terminal_stop else sequence
            internal_stops = sequence.count("*")
            valid = len(sequence) > 0 and internal_stops == 0
            sequences[tid] = {
                "transcript_id": tid,
                "translated_aa_length": len(sequence),
                "translated_terminal_stop": terminal_stop,
                "translated_internal_stops": internal_stops,
                "protein_search_status": "searched_no_hit" if valid else "translation_invalid",
            }
            if valid:
                stream.write(f">{tid}\n{sequence}\n")
    for tid, model in annotation_models(query).items():
        if model["CDS"] and tid not in sequences:
            sequences[tid] = {
                "transcript_id": tid,
                "translated_aa_length": 0,
                "protein_search_status": "translation_invalid",
            }
    if proteins and (directory / "queries.fa").stat().st_size:
        make = [
            "diamond",
            "makedb",
            "--in",
            proteins,
            "--db",
            directory / "homologs",
            "--threads",
            threads,
        ]
        execute(make, directory / "makedb.log")
        search = [
            "diamond",
            "blastp",
            "--db",
            directory / "homologs",
            "--query",
            directory / "queries.fa",
            "--out",
            directory / "alignments.tsv",
            "--threads",
            threads,
            "--sensitive",
            "--evalue",
            "1e-5",
            "--max-target-seqs",
            "25",
            "--max-hsps",
            "1",
            "--outfmt",
            "6",
            *FIELDS,
        ]
        save(
            directory / "commands.json",
            {
                "translation": list(map(str, translate)),
                "makedb": list(map(str, make)),
                "search": list(map(str, search)),
                "threads": threads,
            },
        )
        execute(search, directory / "search.log")
    else:
        (directory / "alignments.tsv").write_text("")
        for row in sequences.values():
            if not proteins:
                row["protein_search_status"] = "not_provided"
    hits = {}
    with (directory / "alignments.tsv").open() as stream:
        for line in stream:
            f = dict(zip(FIELDS, line.rstrip("\n").split("\t")))
            if not len(f) == len(FIELDS):
                raise ValueError("Invalid feature input: len(f) == len(FIELDS)")
            tid = f["qseqid"]
            if tid not in sequences:
                raise ValueError("Invalid feature input: tid in sequences")
            x = {k: float(v) for k, v in f.items() if k not in ["qseqid", "sseqid"]}
            if not int(x["qlen"]) == sequences[tid]["translated_aa_length"]:
                raise ValueError(
                    "Invalid feature input: int(x['qlen']) == sequences[tid]['translated_aa_length']"
                )
            if not (
                0 <= x["qcovhsp"] <= 100 and 0 <= x["scovhsp"] <= 100 and (0 <= x["pident"] <= 100)
            ):
                raise ValueError(
                    "Invalid feature input: 0 <= x['qcovhsp'] <= 100 and 0 <= x['scovhsp'] <= 100 and (0 <= x['pident'] <= 100)"
                )
            expected_q = 100 * (x["qend"] - x["qstart"] + 1) / x["qlen"]
            expected_s = 100 * (x["send"] - x["sstart"] + 1) / x["slen"]
            if not abs(expected_q - x["qcovhsp"]) <= 0.11:
                raise ValueError("Invalid feature input: abs(expected_q - x['qcovhsp']) <= 0.11")
            if not abs(expected_s - x["scovhsp"]) <= 0.11:
                raise ValueError("Invalid feature input: abs(expected_s - x['scovhsp']) <= 0.11")
            candidate = {
                "subject_id": f["sseqid"],
                **x,
                "balanced_identity": min(x["qcovhsp"], x["scovhsp"]) * x["pident"] / 10000,
                "negative_log10_evalue": -math.log10(max(x["evalue"], 1e-300)),
                "bits_per_aligned_aa": x["bitscore"] / x["length"],
            }
            group = hits.setdefault(
                tid, {"subjects": set(), "best_bits": candidate, "best_balanced": candidate}
            )
            group["subjects"].add(f["sseqid"])
            for kind, key in [("best_bits", "bitscore"), ("best_balanced", "balanced_identity")]:
                if (candidate[key], candidate["bitscore"]) > (
                    group[kind][key],
                    group[kind]["bitscore"],
                ):
                    group[kind] = candidate
    rows = []
    columns = [
        "subject_id",
        *FIELDS[2:],
        "balanced_identity",
        "negative_log10_evalue",
        "bits_per_aligned_aa",
    ]
    for tid, row in sequences.items():
        group = hits.get(tid)
        if group:
            row["protein_search_status"] = "searched_hit"
        row["protein_hit_subjects_up_to_25"] = len(group["subjects"]) if group else 0
        for kind in ["best_bits", "best_balanced"]:
            for key in columns:
                row["protein_" + kind + "_" + key] = group[kind][key] if group else ""
        rows.append(row)
    return {row["transcript_id"]: row for row in rows}
