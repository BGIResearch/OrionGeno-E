"""Output operations for protein evidence."""

from __future__ import annotations

from .models import (
    CombineResult,
    CombineState,
)
from .records import (
    first_attr_id,
    record_key,
    sort_key,
)


def _check_overlap(state: CombineState, chrom: str, locus_start: int, locus_end: int) -> int:
    for index, out_chrom in enumerate(state.output_loc_chr):
        if out_chrom == chrom and (
            (
                locus_start <= state.output_loc_end[index]
                and locus_start >= state.output_loc_beg[index]
            )
            or (
                locus_end <= state.output_loc_end[index]
                and locus_end >= state.output_loc_beg[index]
            )
        ):
            return 1
    return 0


def output_coding_loci(state: CombineState, result: CombineResult) -> None:
    result.k_gff.append("##gff-version 3\n# Evidence automated annotation\n")
    gene_records: dict[str, str] = {}
    gene_record_keys: list[str] = []
    for locus, transcript_string in state.transcripts_cds_loci.items():
        state.stdout.append(
            f"DEBUG working on locus {locus} with transcripts {transcript_string}\n"
        )
        output: list[str] = []
        transcripts_at_loci = transcript_string.split()
        if not transcripts_at_loci:
            continue
        locus_fields = state.transcript[transcripts_at_loci[0]].split("\t")
        locus_start = int(locus_fields[3])
        locus_end = int(locus_fields[4])
        gene_id = locus
        parent = gene_id + "-mRNA-"
        transcript_index = 0
        for source in ("StringTie", "EvidenceP"):
            for class_code in ("=", "k", "j", "m", "n"):
                for transcript_id in transcripts_at_loci:
                    if state.transcript_class.get(transcript_id) != class_code:
                        continue
                    if state.transcript_source.get(transcript_id) != source:
                        continue
                    protein_id = state.transcript_cds[transcript_id]
                    state.stdout.append(
                        f"DEBUG considering transcript {transcript_id} class {state.transcript_class[transcript_id]} "
                        f"protein {protein_id} locus {locus} source {source}\n"
                    )
                    if source == "EvidenceP" and protein_id in state.used_proteins:
                        state.stdout.append(
                            f"DEBUG protein {protein_id} was already used in a transcript\n"
                        )
                        continue
                    state.used_proteins.add(protein_id)
                    transcript_fields = state.transcript[transcript_id].split("\t")
                    transcript_source_id = first_attr_id(state.transcript[transcript_id])
                    transcript_source_id = state.original_transcript_name.get(
                        transcript_source_id, transcript_source_id
                    )
                    start_cds = state.transcript_cds_start[transcript_id]
                    end_cds = state.transcript_cds_end[transcript_id]
                    transcript_start = (
                        int(transcript_fields[3])
                        if int(transcript_fields[3]) <= start_cds
                        else start_cds
                    )
                    transcript_end = (
                        int(transcript_fields[4])
                        if int(transcript_fields[4]) >= end_cds
                        else end_cds
                    )
                    transcript_cds_start_index = 0
                    transcript_cds_end_index = len(state.transcript_gff[transcript_id]) - 1
                    locus_start = (
                        transcript_start if transcript_start < locus_start else locus_start
                    )
                    locus_end = transcript_end if transcript_end > locus_end else locus_end
                    for index, exon in enumerate(state.transcript_gff[transcript_id]):
                        fields = exon.split("\t")
                        if int(fields[4]) >= start_cds and int(fields[3]) <= start_cds:
                            transcript_cds_start_index = index
                            break
                    for index in range(len(state.transcript_gff[transcript_id]) - 1, -1, -1):
                        fields = state.transcript_gff[transcript_id][index].split("\t")
                        if int(fields[3]) <= end_cds and int(fields[4]) >= end_cds:
                            transcript_cds_end_index = index
                            break
                    if source == "EvidenceP":
                        intron_chain = _intron_chain(
                            state.transcript_gff[transcript_id],
                            transcript_cds_start_index,
                            transcript_cds_end_index,
                            start_cds,
                            end_cds,
                        )
                        state.stdout.append(
                            f"DEBUG checking intron chain for transcript {transcript_id} protein {protein_id} "
                            f"source {source} chain {intron_chain}\n"
                        )
                        if intron_chain in state.used_protein_intron_chains:
                            state.stdout.append(
                                f"DEBUG transcript {transcript_id} protein {protein_id} source {source} "
                                "CDS has been output, skipping\n"
                            )
                            continue
                        state.used_protein_intron_chains.add(intron_chain)
                    transcript_index += 1
                    state.stdout.append(
                        f"DEBUG output transcript {transcript_id} class {state.transcript_class[transcript_id]} "
                        f"protein {protein_id}\n"
                    )
                    evidence_type = "complete"
                    if source == "EvidenceP":
                        evidence_type = "protein_only"
                    if protein_id.startswith("XLOC_"):
                        evidence_type = "transcript_only"
                    evidence_prot_id = protein_id.split(":")[0]
                    if evidence_prot_id in state.protein_func:
                        evidence_prot_id += ":" + state.protein_func[evidence_prot_id]
                    output.append(
                        f"{locus_fields[0]}\tEvidence\tmRNA\t{transcript_start}\t{transcript_end}\t"
                        + "\t".join(transcript_fields[5:8])
                        + f"\tID={parent}{transcript_index};Parent={gene_id};EvidenceProteinID={evidence_prot_id};"
                        + f"EvidenceTranscriptID={transcript_source_id};StartCodon={state.transcript_cds_start_codon[transcript_id]};"
                        + f"StopCodon={state.transcript_cds_end_codon[transcript_id]};Class={class_code};Evidence={evidence_type};"
                        + f"Num_exons={len(state.transcript_gff[transcript_id])}"
                    )
                    _append_coding_features(
                        state,
                        output,
                        transcript_id,
                        parent,
                        transcript_index,
                        start_cds,
                        end_cds,
                        transcript_cds_start_index,
                        transcript_cds_end_index,
                        locus_fields[6],
                    )
                    state.stdout.append(
                        f"DEBUG finished transcript {transcript_id} class {state.transcript_class[transcript_id]} "
                        f"protein {protein_id}\n"
                    )
        if output:
            dir_factor = 0.5 if locus_fields[6] == "-" else 0
            key = record_key(locus_fields[0], locus_start + dir_factor)
            gene_records[key] = (
                f"{locus_fields[0]}\tEvidence\tgene\t{locus_start}\t{locus_end}\t"
                + "\t".join(locus_fields[5:8])
                + f"\tID={gene_id};geneID={gene_id};gene_biotype=protein_coding\n"
                + "\n".join(output)
                + "\n"
            )
            gene_record_keys.append(key)
            state.output_loc_chr.append(locus_fields[0])
            state.output_loc_beg.append(locus_start)
            state.output_loc_end.append(locus_end)
            state.output_loc_dir.append(locus_fields[6])
    seen: set[str] = set()
    for key in sorted(gene_record_keys, key=sort_key):
        if key not in seen:
            result.k_gff.append(gene_records[key])
            seen.add(key)


def _intron_chain(
    exons: list[str], start_index: int, end_index: int, start_cds: int, end_cds: int
) -> str:
    if start_index < end_index:
        fields = exons[start_index].split("\t")
        chain = f"{fields[0]} {fields[6]} {start_cds} {fields[4]}"
        for index in range(start_index + 1, end_index):
            fields = exons[index].split("\t")
            chain += f" {fields[3]} {fields[4]}"
        fields = exons[end_index].split("\t")
        chain += f" {fields[3]} {end_cds}"
        return chain
    fields = exons[start_index].split("\t")
    return f"{fields[0]} {fields[6]} {start_cds} {end_cds}"


def _append_coding_features(
    state: CombineState,
    output: list[str],
    transcript_id: str,
    parent: str,
    transcript_index: int,
    start_cds: int,
    end_cds: int,
    start_index: int,
    end_index: int,
    locus_strand: str,
) -> None:
    exons = state.transcript_gff[transcript_id]
    for item_index, exon in enumerate(exons, start=1):
        fields = exon.split("\t")
        if len(exons) == 1:
            exon_start = int(fields[3])
            exon_end = int(fields[4])
            if exon_start > start_cds:
                exon_start = start_cds
            if exon_end < end_cds:
                exon_end = end_cds
            output.append(
                f"{fields[0]}\tEvidence\texon\t{exon_start}\t{exon_end}\t"
                + "\t".join(fields[5:8])
                + f"\tID={parent}{transcript_index}:exon:{item_index};Parent={parent}{transcript_index}"
            )
        else:
            output.append(
                f"{fields[0]}\tEvidence\texon\t"
                + "\t".join(fields[3:8])
                + f"\tID={parent}{transcript_index}:exon:{item_index};Parent={parent}{transcript_index}"
            )
    first_utr = "five_prime_UTR"
    first_utr_label = "5UTR"
    second_utr = "three_prime_UTR"
    second_utr_label = "3UTR"
    if locus_strand == "-":
        first_utr = "three_prime_UTR"
        first_utr_label = "3UTR"
        second_utr = "five_prime_UTR"
        second_utr_label = "5UTR"
    item_index = 1
    for exon_index in range(0, start_index + 1):
        fields = exons[exon_index].split("\t")
        if exon_index == start_index:
            if start_cds > int(fields[3]):
                output.append(
                    f"{fields[0]}\tEvidence\t{first_utr}\t{fields[3]}\t{start_cds - 1}\t"
                    + "\t".join(fields[5:8])
                    + f"\tID={parent}{transcript_index}:{first_utr_label}:{item_index};Parent={parent}{transcript_index}"
                )
        else:
            output.append(
                f"{fields[0]}\tEvidence\t{first_utr}\t"
                + "\t".join(fields[3:8])
                + f"\tID={parent}{transcript_index}:{first_utr_label}:{item_index};Parent={parent}{transcript_index}"
            )
        item_index += 1
    item_index = 1
    if start_index < end_index:
        fields = exons[start_index].split("\t")
        intron_chain = f"{fields[0]} {fields[6]} {start_cds} {fields[4]}"
        output.append(
            f"{fields[0]}\tEvidence\tCDS\t{start_cds}\t"
            + "\t".join(fields[4:8])
            + f"\tID={parent}{transcript_index}:cds:{item_index};Parent={parent}{transcript_index}"
        )
        item_index += 1
        for exon_index in range(start_index + 1, end_index):
            fields = exons[exon_index].split("\t")
            output.append(
                f"{fields[0]}\tEvidence\tCDS\t"
                + "\t".join(fields[3:8])
                + f"\tID={parent}{transcript_index}:cds:{item_index};Parent={parent}{transcript_index}"
            )
            intron_chain += f" {fields[3]} {fields[4]}"
            item_index += 1
        fields = exons[end_index].split("\t")
        output.append(
            f"{fields[0]}\tEvidence\tCDS\t{fields[3]}\t{end_cds}\t"
            + "\t".join(fields[5:8])
            + f"\tID={parent}{transcript_index}:cds:{item_index};Parent={parent}{transcript_index}"
        )
        intron_chain += f" {fields[3]} {end_cds}"
        state.stdout.append(f"DEBUG in transcript {transcript_id} used CDS |{intron_chain}|\n")
        state.used_protein_intron_chains.add(intron_chain)
    else:
        fields = exons[start_index].split("\t")
        output.append(
            f"{fields[0]}\tEvidence\tCDS\t{start_cds}\t{end_cds}\t"
            + "\t".join(fields[5:8])
            + f"\tID={parent}{transcript_index}:cds:{item_index};Parent={parent}{transcript_index}"
        )
        state.stdout.append(
            f"DEBUG in transcript {transcript_id} used CDS |{fields[0]} {fields[6]} {start_cds} {end_cds}|\n"
        )
        state.used_protein_intron_chains.add(f"{fields[0]} {fields[6]} {start_cds} {end_cds}")
    item_index = 1
    for exon_index in range(end_index, len(exons)):
        fields = exons[exon_index].split("\t")
        if exon_index == end_index:
            if end_cds < int(fields[4]):
                output.append(
                    f"{fields[0]}\tEvidence\t{second_utr}\t{end_cds + 1}\t"
                    + "\t".join(fields[4:8])
                    + f"\tID={parent}{transcript_index}:{second_utr_label}:{item_index};Parent={parent}{transcript_index}"
                )
        else:
            output.append(
                f"{fields[0]}\tEvidence\t{second_utr}\t"
                + "\t".join(fields[3:8])
                + f"\tID={parent}{transcript_index}:{second_utr_label}:{item_index};Parent={parent}{transcript_index}"
            )
        item_index += 1


def output_lnc_loci(state: CombineState, result: CombineResult) -> None:
    admitted_sources: set[str] = set()
    gene_records: dict[str, str] = {}
    gene_record_keys: list[str] = []
    for locus, transcript_string in state.transcripts_only_loci.items():
        state.stdout.append(
            f"DEBUG lncRNA at locus {locus} {transcript_string} protein {state.transcripts_cds_loci.get(locus, '')}\n"
        )
        output: list[str] = []
        transcripts_at_loci = transcript_string.split()
        if not transcripts_at_loci:
            continue
        locus_fields = state.transcript_u[transcripts_at_loci[0]].split("\t")
        locus_start = int(locus_fields[3])
        locus_end = int(locus_fields[4])
        skip = 0
        gene_id = locus + "U_lncRNA"
        parent = gene_id + "-mRNA-"
        transcript_index = 0
        distinct_introns: set[str] = set()
        total_introns = 1
        junction_score = 0.0
        if len(transcripts_at_loci) > 1:
            for transcript_id in transcripts_at_loci:
                if len(state.transcript_gff_u.get(transcript_id, [])) < 2:
                    continue
                transcript_fields = state.transcript_u[transcript_id].split("\t")
                if int(transcript_fields[3]) < locus_start:
                    locus_start = int(transcript_fields[3])
                if int(transcript_fields[4]) > locus_end:
                    locus_end = int(transcript_fields[4])
                skip = _check_overlap(state, transcript_fields[0], locus_start, locus_end)
                exons = state.transcript_gff_u[transcript_id]
                for index in range(1, len(exons)):
                    current = exons[index].split("\t")
                    previous = exons[index - 1].split("\t")
                    distinct_introns.add(f"{previous[4]} {current[3]}")
                    total_introns += 1
            junction_score = len(distinct_introns) / total_introns
        if skip:
            continue
        if junction_score > 0.66:
            continue
        for transcript_id in transcripts_at_loci:
            if len(state.transcript_gff_u.get(transcript_id, [])) < 2:
                continue
            transcript_fields = state.transcript_u[transcript_id].split("\t")
            if "contained_in" in transcript_fields[8]:
                continue
            transcript_source_id = first_attr_id(state.transcript_u[transcript_id])
            transcript_source_id = state.original_transcript_name.get(
                transcript_source_id, transcript_source_id
            )
            parts = transcript_source_id.split(":")
            original_name = parts[0] if len(parts) > 0 else ""
            num_samples = parts[1] if len(parts) > 1 else ""
            tpm = parts[2] if len(parts) > 2 else ""
            state.stdout.append(
                f"DEBUG u {1 if state.final_pass else 0} transcript {first_attr_id(state.transcript_u[transcript_id])} "
                f"original {transcript_source_id} {original_name},{num_samples},{tpm}\n"
            )
            numeric_tpm = float(tpm) if tpm else 0.0
            numeric_samples = float(num_samples) if num_samples else 0.0
            if (
                (numeric_tpm < state.lncRNA_TPM or numeric_samples < 2)
                and transcript_source_id.startswith(("MSTRG", "STRG"))
                and state.final_pass
            ):
                continue
            state.stdout.append(
                f"DEBUG output u transcript {first_attr_id(state.transcript_u[transcript_id])} "
                f"original {transcript_source_id} {original_name},{num_samples},{tpm}\n"
            )
            transcript_index += 1
            admitted_sources.add(transcript_source_id)
            feature_type = "lnc_RNA" if state.final_pass else "mRNA"
            output.append(
                f"{transcript_fields[0]}\tEvidence\t{feature_type}\t"
                + "\t".join(transcript_fields[3:8])
                + f"\tID={parent}{transcript_index};Parent={gene_id};EvidenceTranscriptID={transcript_source_id};geneID={gene_id}"
            )
            for exon_index, exon in enumerate(state.transcript_gff_u[transcript_id], start=1):
                fields = exon.split("\t")
                output.append(
                    f"{transcript_fields[0]}\tEvidence\t"
                    + "\t".join(fields[2:8])
                    + f"\tID={parent}{transcript_index}:exon:{exon_index};Parent={parent}{transcript_index}"
                )
        if transcript_index > 0:
            dir_factor = 0.5 if locus_fields[6] == "-" else 0
            key = record_key(locus_fields[0], locus_start + dir_factor)
            gene_records[key] = (
                f"{locus_fields[0]}\tEvidence\tgene\t{locus_start}\t{locus_end}\t"
                + "\t".join(locus_fields[5:8])
                + f"\tID={gene_id};geneID={gene_id};gene_biotype=lncRNA\n"
                + "\n".join(output)
                + "\n"
            )
            gene_record_keys.append(key)
    seen: set[str] = set()
    for key in sorted(gene_record_keys, key=sort_key):
        if key not in seen:
            result.u_gff.append(gene_records[key])
            seen.add(key)
    if state.final_pass:
        from ...lncrna_candidates import output_final_candidates

        output_final_candidates(
            state, result, emit_annotation=False, admitted_sources=admitted_sources
        )


def output_unused_proteins(state: CombineState, result: CombineResult) -> None:
    for protein_id, protein_line in state.protein.items():
        if protein_id in state.used_proteins:
            continue
        protein_fields = protein_line.split("\t")
        result.unused_proteins_gff.append(
            f"{protein_fields[0]}\tEvidenceP\t" + "\t".join(protein_fields[2:]) + "\n"
        )
        for cds_line in state.protein_cds[protein_id]:
            cds_fields = cds_line.split("\t")
            result.unused_proteins_gff.append(
                f"{cds_fields[0]}\tEvidenceP\texon\t" + "\t".join(cds_fields[3:]) + "\n"
            )
            result.unused_proteins_gff.append(
                f"{cds_fields[0]}\tEvidenceP\tCDS\t" + "\t".join(cds_fields[3:]) + "\n"
            )
