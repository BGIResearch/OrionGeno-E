"""Frozen reference-free feature and output column names."""

BASE_COLUMNS = (
    "log_cds_nt", "single_exon", "log_intron_count", "cds_gc_fraction",
    "cds_ambiguous_fraction", "original_decision_score", "rna_structure_category",
    "protein_structure_category", "pwm_minimum", "pwm_noncanonical_fraction",
)
PROTEIN_COLUMNS = ("protein_has_hit",) + tuple(
    f"protein_{kind}_{key}"
    for kind in ("best_bits", "best_balanced")
    for key in ("pident", "qcovhsp", "scovhsp", "balanced_identity",
                "negative_log10_evalue", "bits_per_aligned_aa")
)
RNA_COLUMNS = ("rna_sample_count",) + tuple(
    f"rna_{strand}_{key}"
    for strand in ("stranded", "unknown_strand")
    for key in ("cds_coverage_max", "cds_coverage_mean", "coverage80_sample_fraction",
                "full_chain_log_tpm_max", "quant_seen_sample_fraction",
                "weighted_log_tpm_max", "weighted_log_tpm_mean")
) + (
    "junction_log_total_reads_min", "junction_log_total_reads_mean",
    "junction_seen_fraction", "junction_reads_ge2_fraction",
    "junction_sample_breadth_min_fraction", "junction_sample_breadth_mean_fraction",
    "junction_all_seen_sample_fraction",
)
LOCAL_COLUMNS = ("pwm_median", "pwm_q25", "pwm_standard_deviation",
                 "pwm_low_fraction", "pwm_log_low_count")
JOINT_COLUMNS = ("pwm_low_unseen_fraction", "pwm_low_log_min_reads",
                 "pwm_low_min_sample_fraction")
FEATURE_COLUMNS = BASE_COLUMNS + PROTEIN_COLUMNS + RNA_COLUMNS + LOCAL_COLUMNS + JOINT_COLUMNS
LEARNED_COLUMNS = (
    "merge_method", "learned_eligible", "learned_representative_id",
    "learned_cds_probability", "learned_threshold", "learned_admission",
)
