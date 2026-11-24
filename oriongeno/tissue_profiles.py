"""Gene-level tissue profiles and explicit evidence boundaries."""

from __future__ import annotations

import csv
import math
import statistics
from collections import defaultdict
from pathlib import Path

from .merge.annotation import read_annotation, validate_annotation_reference
from .merge_features.rna import Index


def prepare_reference(annotation_path, reference_path, lengths):
    """Export explicit exons, preserving IDs; do not pretend CDS-only models are full transcripts."""
    annotation = read_annotation(annotation_path)
    validate_annotation_reference(annotation, lengths)
    for record in annotation.records:
        if record.fields[2] == "exon" and len(record.parents) > 1:
            for parent in record.parents[1:]:
                if parent not in annotation.transcripts:
                    raise ValueError(f"Exon references an undefined transcript: {parent}")
                annotation.transcripts[parent].exon_segments.append(
                    (record.fields[0], record.fields[6], int(record.fields[3]), int(record.fields[4]))
                )
    genes = {gene: {"status": "no_exon_model", "transcripts": []} for gene in annotation.gene_records}
    rows = []
    chains = defaultdict(set)
    single_exons = defaultdict(list)
    max_intron = 0
    for tid, transcript in sorted(annotation.transcripts.items()):
        gid = transcript.gene_id
        if not gid:
            raise ValueError(f"Transcript {tid!r} has no gene/Parent identifier.")
        if any(c in tid + gid for c in ('"', "\\", "\t", "\n", "\r")):
            raise ValueError(f"Identifier cannot be represented safely in GTF: {tid!r}, {gid!r}")
        gene = genes.setdefault(gid, {"status": "no_exon_model", "transcripts": []})
        gene["transcripts"].append(tid)
        exons = sorted(set(transcript.exon_segments), key=lambda segment: segment[2])
        if not exons:
            gene["status"] = "incomplete_exon_models"
            continue
        if len({segment[:2] for segment in exons}) != 1 or exons[0][1] not in {"+", "-"}:
            raise ValueError(f"Transcript {tid} has inconsistent contig/strand or unknown strand.")
        if any(a[3] >= b[2] for a, b in zip(exons, exons[1:])):
            raise ValueError(f"Transcript {tid} has overlapping exons.")
        seqid, strand = exons[0][:2]
        attributes = f'gene_id "{gid}"; transcript_id "{tid}";'
        rows.append(f"{seqid}\tOrionGeno\ttranscript\t{exons[0][2]}\t{exons[-1][3]}\t.\t{strand}\t.\t{attributes}\n")
        rows.extend(f"{seqid}\tOrionGeno\texon\t{start}\t{end}\t.\t{strand}\t.\t{attributes}\n"
                    for _, _, start, end in exons)
        chain = tuple((a[3] + 1, b[2] - 1) for a, b in zip(exons, exons[1:]))
        if chain:
            chains[(seqid, strand, chain)].add(gid)
            max_intron = max(max_intron, *(end - start + 1 for start, end in chain))
        else:
            single_exons[(seqid, strand)].append((exons[0][2], exons[0][3], gid))
        if gene["status"] == "no_exon_model":
            gene["status"] = "quantifiable"
    if not genes:
        raise ValueError("Annotation contains no identifiable genes.")
    if not rows:
        raise ValueError("Annotation contains no explicit exon models for quantification.")
    text = "".join(rows)
    destination = Path(reference_path)
    if not destination.exists() or destination.read_text(encoding="utf-8") != text:
        destination.write_text(text, encoding="utf-8")
    return genes, dict(chains), dict(single_exons), max_intron


def read_gene_abundance(path, genes):
    """Unreported genes are NA, not invented zeroes; StringTie -A supplies explicit zeroes."""
    values = {gene: None for gene in genes}
    with open(path, encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if not {"Gene ID", "TPM"}.issubset(reader.fieldnames or []):
            raise ValueError(f"Not a StringTie gene abundance table: {path}")
        seen = set()
        for row in reader:
            gid = row["Gene ID"]
            if gid not in genes or gid in seen:
                raise ValueError(f"Unknown or duplicate gene ID {gid!r} in {path}")
            seen.add(gid)
            value = float(row["TPM"])
            if not math.isfinite(value) or value < 0:
                raise ValueError(f"Invalid TPM for {gid} in {path}")
            if genes[gid]["status"] == "quantifiable":
                values[gid] = value
    if not seen:
        raise ValueError(f"Gene abundance table is empty: {path}")
    return values


def tissue_metrics(expression, detection_tpm=1.0, low_tpm=5.0, enrichment_fold=4.0):
    """HPA-inspired descriptive rules on mean TPM, with log1p Tau."""
    if not 0 < detection_tpm <= low_tpm or enrichment_fold <= 1:
        raise ValueError("Require 0 < detection TPM <= low TPM and enrichment fold > 1.")
    if any(value is not None and (not math.isfinite(value) or value < 0) for value in expression.values()):
        raise ValueError("Expression values must be nonnegative finite numbers or None.")
    tissues = sorted(expression)
    values = [expression[tissue] for tissue in tissues]
    result = {"tau": None, "specificity_class": "not_evaluable", "enriched_tissue": "",
              "fold_vs_second": None, "fold_is_lower_bound": False, "labels": {}, "folds": {}}
    for tissue, value in expression.items():
        result["labels"][tissue] = ("not_evaluable" if value is None else "not_detected"
                                    if value < detection_tpm else "low" if value < low_tpm else "expressed")
        result["folds"][tissue] = (None, False)
    if any(value is None for value in values):
        return result
    if max(values, default=0) < detection_tpm:
        result["specificity_class"] = "not_detected"
        return result
    if len(values) < 2:
        result["specificity_class"] = "insufficient_tissues"
        return result
    transformed = [math.log1p(value) for value in values]
    result["tau"] = sum(1 - value / max(transformed) for value in transformed) / (len(values) - 1)
    top, second = sorted(values, reverse=True)[:2]
    result["fold_vs_second"] = top / max(second, detection_tpm)
    result["fold_is_lower_bound"] = second < detection_tpm
    result["specificity_class"] = "low_tissue_specificity"
    for tissue, value in expression.items():
        other = max(expression[key] for key in tissues if key != tissue)
        result["folds"][tissue] = (value / max(other, detection_tpm), other < detection_tpm)
        if value >= low_tpm and value >= enrichment_fold * max(other, detection_tpm):
            result["labels"][tissue] = "enriched"
            result["enriched_tissue"] = tissue
            result["specificity_class"] = "tissue_enriched"
    return result


def expression_tables(genes, libraries, abundances, *, detection_tpm, low_tpm, enrichment_fold):
    sample_rows, tissue_rows, summary_rows = [], [], []
    assays = defaultdict(list)
    for library in libraries:
        if library.data_type != "isoform":
            assays[library.assay].append(library)
    for assay, members in sorted(assays.items()):
        groups = defaultdict(list)
        for member in members:
            groups[member.tissue].append(member)
        for gid, gene in sorted(genes.items()):
            means, group_values = {}, {}
            for tissue, group in sorted(groups.items()):
                values = [abundances[item.library_id][gid] for item in group]
                group_values[tissue] = values
                means[tissue] = statistics.mean(values) if all(v is not None for v in values) else None
                for member, value in zip(group, values):
                    sample_rows.append({"gene_id": gid, "library_id": member.library_id,
                                        "tissue": tissue, "assay": assay, "TPM": value,
                                        "quant_status": "ok" if value is not None else "not_evaluable"})
            metrics = tissue_metrics(means, detection_tpm, low_tpm, enrichment_fold)
            for tissue, values in group_values.items():
                valid = [value for value in values if value is not None]
                fold, bound = metrics["folds"][tissue]
                tissue_rows.append({"gene_id": gid, "tissue": tissue, "assay": assay,
                                    "mean_TPM": means[tissue],
                                    "median_TPM": statistics.median(valid) if len(valid) == len(values) else None,
                                    "sd_TPM": statistics.stdev(valid) if len(valid) == len(values) and len(valid) > 1 else None,
                                    "n_libraries": len(values), "n_quantified_libraries": len(valid),
                                    "n_detected_libraries": sum(v >= detection_tpm for v in valid),
                                    "expression_label": metrics["labels"][tissue],
                                    "fold_vs_max_other": fold, "fold_is_lower_bound": bound,
                                    "reference_status": gene["status"]})
            summary_rows.append({"gene_id": gid, "assay": assay,
                                 "specificity_class": metrics["specificity_class"],
                                 "enriched_tissue": metrics["enriched_tissue"], "tau": metrics["tau"],
                                 "tau_transform": "log1p(mean_TPM)",
                                 "fold_vs_second": metrics["fold_vs_second"],
                                 "fold_is_lower_bound": metrics["fold_is_lower_bound"],
                                 "n_tissues_tested": len(groups), "tissues_tested": ";".join(sorted(groups)),
                                 "n_tissues_evaluable": sum(value is not None for value in means.values()),
                                 "evidence_level": "descriptive_replicates_unverified",
                                 "summary": "; ".join(f"{t}: {metrics['labels'][t]}" for t in sorted(groups))})
    return sample_rows, tissue_rows, summary_rows


def long_read_support(sam_lines, chains, single_exons):
    """Count primary records matching a chain, not expression or proven transcript ends."""
    import re

    models = {}
    for (chrom, strand), intervals in single_exons.items():
        for left, right, gid in intervals:
            models[len(models)] = {"seq": chrom, "strand": strand, "exon": [(left, right)], "gene_id": gid}
    index = Index(models)
    supported = defaultdict(lambda: {"exact_intron_chain_records": 0, "single_exon_overlap_records": 0})
    for line in sam_lines:
        if line.startswith("@") or not line.strip():
            continue
        fields = line.rstrip("\n").split("\t")
        if len(fields) < 11:
            raise ValueError("Malformed SAM record in long-read evidence.")
        flag, position, mapq = int(fields[1]), int(fields[3]), int(fields[4])
        if flag & (4 | 256 | 512 | 2048) or mapq < 20:
            continue
        operations = re.findall(r"(\d+)([MIDNSHP=X])", fields[5])
        if "".join(length + op for length, op in operations) != fields[5]:
            raise ValueError(f"Invalid CIGAR: {fields[5]}")
        tags = {part[:2]: part[5:] for part in fields[11:] if len(part) >= 6}
        strand = tags.get("XS")
        if strand not in {"+", "-"}:
            # Minimap2 ts is relative to the read, whereas XS is genomic transcript strand.
            ts = tags.get("ts")
            strand = ("-" if bool(flag & 16) ^ (ts == "-") else "+") if ts in {"+", "-"} else None
        if strand is None:
            continue
        start, introns = position, []
        for length, operation in operations:
            length = int(length)
            if operation == "N":
                introns.append((position, position + length - 1))
            if operation in "MDN=X":
                position += length
        if introns:
            matches = chains.get((fields[2], strand, tuple(introns)), ())
            metric = "exact_intron_chain_records"
        else:
            # shortcut: single-exon support is overlap only; use end-specific assays for boundaries.
            matches = set()
            for key in index.query(fields[2], strand, start, position - 1):
                model = models[key]
                left, right = model["exon"][0]
                if min(position - 1, right) - max(start, left) + 1 >= 0.8 * max(position - start, right - left + 1):
                    matches.add(model["gene_id"])
            metric = "single_exon_overlap_records"
        for gid in matches:
            supported[gid][metric] += 1
    return dict(supported)


def write_tsv(path, rows, columns):
    with open(path, "w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=columns, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        for row in rows:
            writer.writerow({key: "NA" if value is None else format(value, ".8g") if isinstance(value, float)
                             else str(value).lower() if isinstance(value, bool) else value
                             for key, value in row.items()})
