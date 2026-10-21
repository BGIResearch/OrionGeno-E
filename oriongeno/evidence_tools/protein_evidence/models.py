"""Models operations for protein evidence."""

from __future__ import annotations

from dataclasses import dataclass, field

from ..config import STANDALONE_COMBINE_LNCRNA_TPM


@dataclass
class CombineResult:
    stdout: list[str] = field(default_factory=list)
    k_gff: list[str] = field(default_factory=list)
    u_gff: list[str] = field(default_factory=list)
    unused_proteins_gff: list[str] = field(default_factory=list)
    lncrna_candidates_gff: list[str] = field(default_factory=list)
    lncrna_report: str = ""
    coding_retry_report: str = ""


@dataclass
class CombineState:
    stdout: list[str] = field(default_factory=list)
    protein: dict[str, str] = field(default_factory=dict)
    protein_cds: dict[str, list[str]] = field(default_factory=dict)
    protein_start: dict[str, int] = field(default_factory=dict)
    protein_end: dict[str, int] = field(default_factory=dict)
    transcript: dict[str, str] = field(default_factory=dict)
    transcript_u: dict[str, str] = field(default_factory=dict)
    transcript_gff: dict[str, list[str]] = field(default_factory=dict)
    transcript_gff_u: dict[str, list[str]] = field(default_factory=dict)
    transcript_cds: dict[str, str] = field(default_factory=dict)
    transcript_source: dict[str, str] = field(default_factory=dict)
    transcript_contained: dict[str, int] = field(default_factory=dict)
    transcript_class: dict[str, str] = field(default_factory=dict)
    transcript_ori: dict[str, str] = field(default_factory=dict)
    transcript_cds_start: dict[str, int] = field(default_factory=dict)
    transcript_cds_end: dict[str, int] = field(default_factory=dict)
    transcript_cds_start_codon: dict[str, str] = field(default_factory=dict)
    transcript_cds_end_codon: dict[str, str] = field(default_factory=dict)
    transcript_cds_modified: dict[str, int] = field(default_factory=dict)
    transcripts_cds_loci: dict[str, str] = field(default_factory=dict)
    transcripts_only_loci: dict[str, str] = field(default_factory=dict)
    reassign_locus: dict[str, str] = field(default_factory=dict)
    original_transcript_name: dict[str, str] = field(default_factory=dict)
    transcript_cds_start_on_transcript: dict[str, int] = field(default_factory=dict)
    transcript_cds_stop_on_transcript: dict[str, int] = field(default_factory=dict)
    genome_seqs: dict[str, str] = field(default_factory=dict)
    protein_func: dict[str, str] = field(default_factory=dict)
    transcript_seqs: dict[str, str] = field(default_factory=dict)
    transcript_seqs_5pext: dict[str, str] = field(default_factory=dict)
    transcript_seqs_3pext: dict[str, str] = field(default_factory=dict)
    transcript_seqs_5pext_actual: dict[str, str] = field(default_factory=dict)
    transcript_seqs_3pext_actual: dict[str, str] = field(default_factory=dict)
    start_pwm: list[list[float]] = field(default_factory=lambda: [[0.0] * 5 for _ in range(12)])
    donor_freq: list[list[float]] = field(default_factory=list)
    acceptor_freq: list[list[float]] = field(default_factory=list)
    donor_length: int = 0
    acceptor_length: int = 0
    mito_contigs: set[str] = field(default_factory=set)
    used_proteins: set[str] = field(default_factory=set)
    used_protein_intron_chains: set[str] = field(default_factory=set)
    output_loc_chr: list[str] = field(default_factory=list)
    output_loc_beg: list[int] = field(default_factory=list)
    output_loc_end: list[int] = field(default_factory=list)
    output_loc_dir: list[str] = field(default_factory=list)
    gcode: int = 0
    ext_length: int = 48
    pwms_defined: bool = False
    keep_contains: bool = False
    discard_contains: bool = True
    final_pass: bool = False
    output_partial: int = 0
    lncRNA_TPM: float = STANDALONE_COMBINE_LNCRNA_TPM
    transcript_original_bounds: dict[str, tuple[int, int]] = field(default_factory=dict)
    coding_rna_originals: dict[str, tuple[str, list[str], str]] = field(default_factory=dict)
    coding_failures: dict[str, dict[str, object]] = field(default_factory=dict)
    protein_alignment_quality: dict[str, dict[str, object]] = field(default_factory=dict)
    protein_domain_evidence: dict[str, dict[str, object]] = field(default_factory=dict)
    protein_alignment_layers: dict[str, dict[str, object]] = field(default_factory=dict)
