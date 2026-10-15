#!/usr/bin/env python3
"""Regenerate portable UTR round-trip truth with the pinned processing branch.

The processing checkout is an explicit input; it is never downloaded or modified.
Optionally pass the pinned original main checkout to regenerate *actual legacy*
GFF output. Without it, --check retains the already recorded legacy artifacts
and independently rebuilds processing truth, H5 orientation, phases, and hashes.
No checkpoint, neural inference, or HMM decoding is exercised by this tool.
"""
from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path
import subprocess
import sys
import tempfile

import h5py
import numpy as np


PROCESSING_COMMIT = "73d7225543e578d0f76a35269cc384ae13878f7d"
LEGACY_MAIN_COMMIT = "90442a2899172c7bdd2bbda19d81c8853082cdb4"
DEFAULT_OUTPUT = Path(__file__).with_name("processing_utr_roundtrip.json")


def sha256(value: str | bytes) -> str:
    return hashlib.sha256(value.encode("utf-8") if isinstance(value, str) else value).hexdigest()


def canonical_json(value: object) -> str:
    return json.dumps(value, ensure_ascii=False, sort_keys=True, separators=(",", ":"))


def assert_checkout(path: Path, expected: str) -> None:
    actual = subprocess.check_output(
        ["git", "-C", str(path), "rev-parse", "HEAD"], text=True
    ).strip()
    if actual != expected:
        raise ValueError(f"Expected checkout {expected}, got {actual}: {path}")
    changed = subprocess.check_output(
        ["git", "-C", str(path), "status", "--porcelain", "--untracked-files=no"], text=True
    ).strip()
    if changed:
        raise ValueError(f"Tracked source files are modified in fixture input: {path}")


def structure(gff3: str) -> dict[str, object]:
    rows = [line.split("\t") for line in gff3.splitlines() if line and not line.startswith("#")]
    exons = sorted([int(row[3]), int(row[4])] for row in rows if row[2] == "exon")
    cds = sorted([int(row[3]), int(row[4]), int(row[7])] for row in rows if row[2] == "CDS")
    return {
        "exons": exons,
        "introns": [[left[1] + 1, right[0] - 1] for left, right in zip(exons, exons[1:])],
        "cds_with_phase": cds,
        "transcript_count": sum(row[2] in {"mRNA", "transcript"} for row in rows),
        "gene_count": sum(row[2] == "gene" for row in rows),
    }


def fixture_definitions() -> list[dict[str, object]]:
    five = {"length": 128, "exons": [[5, 12], [21, 44]], "cds": [[25, 42]]}
    three = {"length": 128, "exons": [[5, 28], [37, 44]], "cds": [[7, 24]]}
    mixed = {
        "length": 128,
        "exons": [[5, 12], [21, 35], [44, 63], [72, 82], [91, 98]],
        "cds": [[25, 35], [44, 63], [72, 79]],
    }
    edge = {"length": 64, "exons": [[1, 8], [17, 40], [49, 64]], "cds": [[21, 38]]}
    return [
        {"id": "plus_five_prime_utr_intron", "group": "plus_5utr", "strand": "+", **five},
        {"id": "plus_three_prime_utr_intron", "group": "plus_3utr", "strand": "+", **three},
        {"id": "minus_five_prime_utr_intron", "group": "minus_5utr", "strand": "-", **five},
        {"id": "minus_three_prime_utr_intron", "group": "minus_3utr", "strand": "-", **three},
        {"id": "multiple_utr_introns", "group": "multiple_utr_introns", "strand": "+",
         "length": 128, "exons": [[5, 12], [21, 28], [37, 68], [77, 84], [93, 100]],
         "cds": [[41, 64]]},
        {"id": "plus_cds_and_utr_introns", "group": "cds_and_utr", "strand": "+", **mixed},
        {"id": "minus_cds_and_utr_introns", "group": "cds_and_utr", "strand": "-", **mixed},
        {"id": "plus_contig_and_window_edges", "group": "contig_window_edge", "strand": "+", **edge},
        {"id": "minus_contig_and_window_edges", "group": "contig_window_edge", "strand": "-", **edge},
    ]


def build_source(definition: dict[str, object]) -> dict[str, object]:
    length = int(definition["length"])
    exons = [list(interval) for interval in definition["exons"]]
    cds = [list(interval) for interval in definition["cds"]]
    sequence = list("A" * length)
    coding_length = sum(end - start + 1 for start, end in cds)
    assert coding_length >= 6 and coding_length % 3 == 0
    coding_sequence = "ATG" + "GCC" * ((coding_length - 6) // 3) + "TAA"
    offset = 0
    phased_cds = []
    for start, end in cds:
        segment_length = end - start + 1
        sequence[start - 1:end] = coding_sequence[offset:offset + segment_length]
        phased_cds.append([start, end, (-offset) % 3])
        offset += segment_length
    sequence = "".join(sequence)
    if definition["strand"] == "-":
        sequence = sequence.translate(str.maketrans("ACGT", "TGCA"))[::-1]
        exons = sorted([length - end + 1, length - start + 1] for start, end in exons)
        phased_cds = sorted([length - end + 1, length - start + 1, phase]
                            for start, end, phase in phased_cds)
    strand = str(definition["strand"])
    chrom = "chr_fixture"
    rows = ["##gff-version 3"]
    rows.extend([
        f"{chrom}\tfixture\tgene\t{exons[0][0]}\t{exons[-1][1]}\t.\t{strand}\t.\tID=g1",
        f"{chrom}\tfixture\tmRNA\t{exons[0][0]}\t{exons[-1][1]}\t.\t{strand}\t.\tID=t1;Parent=g1",
    ])
    rows.extend(f"{chrom}\tfixture\texon\t{start}\t{end}\t.\t{strand}\t.\tParent=t1"
                for start, end in exons)
    rows.extend(f"{chrom}\tfixture\tCDS\t{start}\t{end}\t.\t{strand}\t{phase}\tParent=t1"
                for start, end, phase in phased_cds)
    gff3 = "\n".join(rows) + "\n"
    fasta = f">{chrom}\n{sequence}\n"
    return {
        **definition, "chrom": chrom, "sequence": sequence,
        "source_fasta": fasta, "source_gff3": gff3,
        "source_sha256": {"fasta": sha256(fasta), "gff3": sha256(gff3)},
        "original_structure": structure(gff3),
        "window_sizes": [length, 8, 4, 2, 1] if definition["group"] == "contig_window_edge" else [length],
    }


def run_legacy(case: dict[str, object], output_dir: Path) -> list[dict[str, object]]:
    from oriongeno.prediction_annotator import PredictionAnnotator
    from oriongeno.prediction_format import write_prediction_annotation

    outputs = []
    length = len(case["sequence"])
    states = np.asarray(case["oriented_state_ids"], dtype=np.uint8)
    for width in case["window_sizes"]:
        labels = states.reshape(-1, width).copy()
        coords = []
        for start in range(0, length, width):
            left, right = start + 1, start + width
            if case["strand"] == "-":
                left, right = length - start - width + 1, length - start
            coords.append([case["chrom"], case["strand"], left, right])
        predictor = PredictionAnnotator(batch_size=1)
        annotation, _ = predictor.create_gene_annotation(
            labels, coords, np.zeros((*labels.shape, 5), dtype=np.uint8),
            strand=case["strand"], filt=False, allow_boundary_reprediction=False,
        )
        annotation.norm_tx_format()
        annotation.find_genes()
        output_path = output_dir / f"legacy_{case['id']}_{width}.gff3"
        write_prediction_annotation(annotation, str(output_path), genome={case["chrom"]: case["sequence"]})
        gff3 = output_path.read_text(encoding="utf-8")
        outputs.append({"window_size": width, "gff3": gff3,
                        "gff3_sha256": sha256(gff3), "structure": structure(gff3)})
    return outputs


def regenerate(processing_root: Path, legacy_main_root: Path | None, existing: dict | None) -> dict:
    assert_checkout(processing_root, PROCESSING_COMMIT)
    sys.path.insert(0, str(processing_root))
    from gene_annotation.build_label_h5 import build_h5_files

    processing_hashes = {
        path.relative_to(processing_root).as_posix(): sha256(path.read_bytes())
        for path in sorted((processing_root / "gene_annotation").glob("*.py"))
    }
    if legacy_main_root is not None:
        assert_checkout(legacy_main_root, LEGACY_MAIN_COMMIT)
        sys.path.insert(0, str(legacy_main_root))
        import oriongeno.prediction_annotator as legacy_module
        if Path(legacy_module.__file__).resolve().parent.parent != legacy_main_root:
            raise RuntimeError("Unexpected oriongeno import; run this generator in a fresh Python process")
        legacy_hashes = {
            relative: sha256((legacy_main_root / relative).read_bytes())
            for relative in (
                "oriongeno/prediction_annotator.py", "oriongeno/genome_annotation.py",
                "oriongeno/prediction_format.py", "oriongeno/data_processing/window_stitching.py",
            )
        }
    elif existing is not None:
        legacy_hashes = existing["provenance"]["legacy_main_source_sha256"]
    else:
        raise ValueError("First generation requires --legacy-main-root")

    cases = []
    old_cases = {case["id"]: case for case in existing["cases"]} if existing else {}
    with tempfile.TemporaryDirectory(prefix="orion_utr_fixtures_") as directory:
        work = Path(directory)
        for definition in fixture_definitions():
            case = build_source(definition)
            fasta_path = work / f"{case['id']}.fa"
            gff_path = work / f"{case['id']}.gff3"
            fasta_path.write_text(case["source_fasta"], encoding="utf-8", newline="\n")
            gff_path.write_text(case["source_gff3"], encoding="utf-8", newline="\n")
            artifacts = build_h5_files(
                fasta_path=str(fasta_path), annotation_path=str(gff_path), annotation_format="gff3",
                repeat_gff3=None, repeat_source="softmask_fasta", output_root=str(work / "processing"),
                species_name=case["id"], min_seq_len=1,
            )
            gold_gff3 = Path(artifacts["gold_annotation"]).read_text(encoding="utf-8")
            gold_structure = structure(gold_gff3)
            if gold_structure != case["original_structure"]:
                raise ValueError(f"Processing changed or rejected fixture truth: {case['id']}")
            direction = "forward" if case["strand"] == "+" else "backward"
            h5_path = work / "processing" / case["id"] / "chromosome_h5" / f"{case['id']}_{case['chrom']}_{direction}.h5"
            with h5py.File(h5_path, "r") as handle:
                gene_one_hot = np.asarray(handle["anno"][:, :20], dtype=np.uint8)
                if not np.all(gene_one_hot.sum(axis=1) == 1):
                    raise ValueError("Processing produced non-one-hot primary states")
                state_ids = gene_one_hot.argmax(axis=1).astype(np.uint8)
                oriented_sequence = handle["seq"][:].tobytes().decode("ascii")
                h5_contract = {
                    key: int(handle.attrs[key]) for key in
                    ("gene_label_dim", "anno_dim", "repeat_channel_count", "aux_channel_count", "repeat_annotated")
                }
            case.update({
                "oriented_sequence": oriented_sequence,
                "oriented_state_ids": state_ids.tolist(),
                "oriented_state_ids_sha256": sha256(state_ids.tobytes()),
                "h5_contract": h5_contract,
                "processing_gold_gff3": gold_gff3,
                "processing_gold_sha256": sha256(gold_gff3),
                "corrected_expected": gold_structure,
            })
            case["legacy_outputs"] = (run_legacy(case, work) if legacy_main_root else old_cases[case["id"]]["legacy_outputs"])
            for legacy in case["legacy_outputs"]:
                if legacy["structure"]["cds_with_phase"] != gold_structure["cds_with_phase"]:
                    raise ValueError("UTR-only fixture unexpectedly changed legacy CDS")
                if legacy["structure"]["exons"] == gold_structure["exons"]:
                    raise ValueError("Fixture does not expose the original UTR boundary error")
            cases.append(case)
    payload = {
        "schema_version": 1,
        "scope": "Actual processing H5 truth -> main state assembly -> public GFF; no checkpoint or neural/HMM inference",
        "provenance": {
            "processing_commit": PROCESSING_COMMIT, "processing_source_sha256": processing_hashes,
            "legacy_main_commit": LEGACY_MAIN_COMMIT, "legacy_main_source_sha256": legacy_hashes,
            "legacy_capture": "Real PredictionAnnotator.create_gene_annotation and write_prediction_annotation from pinned original main",
            "corrected_expectation": "Original input structures verified against real processing gold GFF, including CDS phases",
        },
        "cases": cases,
    }
    return {**payload, "fixture_payload_sha256": sha256(canonical_json(payload))}


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--processing-root", type=Path, required=True)
    parser.add_argument("--legacy-main-root", type=Path)
    parser.add_argument("--output", type=Path, default=DEFAULT_OUTPUT)
    parser.add_argument("--check", action="store_true", help="Rebuild and compare without changing the fixture")
    args = parser.parse_args()
    existing = json.loads(args.output.read_text(encoding="utf-8")) if args.output.exists() else None
    fixture = regenerate(args.processing_root.resolve(),
                         args.legacy_main_root.resolve() if args.legacy_main_root else None, existing)
    if args.check:
        if fixture != existing:
            print("Processing UTR fixture differs from regenerated truth", file=sys.stderr)
            return 1
        print(f"Verified {len(fixture['cases'])} processing cases at {PROCESSING_COMMIT}")
    else:
        args.output.parent.mkdir(parents=True, exist_ok=True)
        args.output.write_text(json.dumps(fixture, ensure_ascii=False, indent=2, sort_keys=True) + "\n",
                               encoding="utf-8", newline="\n")
        print(f"Wrote {len(fixture['cases'])} cases to {args.output}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
