"""CDS sequence composition and local splice-score distribution."""

import csv
import math
import statistics
from pathlib import Path
from .common import annotation_models
from oriongeno.evidence_tools.transcript_tools import _load_hmms, _score_transcripts


def extract_splice(query, genome, pwm, qc):
    pwm, qc = (Path(pwm), Path(qc))
    with qc.open() as stream:
        expected = {r["transcript_id"]: r for r in csv.DictReader(stream, delimiter="\t")}
    with pwm.open() as stream:
        hmms = _load_hmms(stream)
    models = annotation_models(query)
    rows = []
    for tid, m in sorted(
        models.items(), key=lambda item: (item[1]["seq"], (item[1]["CDS"] or item[1]["exon"])[0])
    ):
        if not m["CDS"]:
            continue
        exons = sorted(set(m["exon"] or m["CDS"]))
        cds_sequence = "".join((genome[m["seq"]][a - 1 : b] for a, b in m["CDS"])).upper()
        valid_bases = sum((cds_sequence.count(base) for base in "ACGT"))
        row = {
            "transcript_id": tid,
            "cds_nt": len(cds_sequence),
            "exon_count": len(exons),
            "intron_count": len(exons) - 1,
            "cds_gc_fraction": (cds_sequence.count("G") + cds_sequence.count("C")) / valid_bases
            if valid_bases
            else "",
            "cds_ambiguous_fraction": 1 - valid_bases / len(cds_sequence),
            "pwm_minimum": "",
            "pwm_median": "",
            "pwm_q25": "",
            "pwm_standard_deviation": "",
            "pwm_low_count": "",
            "pwm_low_fraction": "",
            "pwm_scores_genomic_order": "",
            "pwm_noncanonical_fraction": "",
            "pwm_status": "not_applicable_single_exon",
        }
        if len(exons) > 1:
            lines = [
                f"{m['seq']}\tO\texon\t{a}\t{b}\t.\t{m['strand']}\t.\tParent={tid}"
                for a, b in exons
            ]
            pairs = {str(i): [lines[i - 1], lines[i]] for i in range(1, len(lines))}
            scored = _score_transcripts(pairs, genome, hmms, {})
            e = expected[tid]
            scores = [scored[str(i)][e["score_column"]] for i in range(1, len(lines))]
            if not len(scores) == int(e["intron_count"]):
                raise ValueError("Invalid feature input: len(scores) == int(e['intron_count'])")
            if not math.isclose(
                min(scores), float(e["selected_score"]), rel_tol=1e-05, abs_tol=1e-06
            ):
                raise ValueError((tid,))
            low = sum((s <= 4 for s in scores))
            ordered = sorted(scores)
            index = (len(ordered) - 1) * 0.25
            lower, fraction = (int(index), index - int(index))
            q25 = (
                ordered[lower] * (1 - fraction)
                + ordered[min(lower + 1, len(ordered) - 1)] * fraction
            )
            row.update(
                pwm_minimum=min(scores),
                pwm_median=statistics.median(scores),
                pwm_q25=q25,
                pwm_standard_deviation=statistics.pstdev(scores),
                pwm_low_count=low,
                pwm_low_fraction=low / len(scores),
                pwm_scores_genomic_order=",".join((format(s, ".8g") for s in scores)),
                pwm_noncanonical_fraction=int(e["noncanonical_introns"]) / len(scores),
                pwm_status="scored",
            )
        rows.append(row)
    return {row["transcript_id"]: row for row in rows}
