"""Workflow rules for the OrionGeno external-evidence stage."""

import os
import sys

sys.path.insert(0, os.fspath(globals().get("REPO_ROOT", os.getcwd())))
from oriongeno.evidence_tools.config import JUNCTION_READ_DEFAULTS, EVIDENCE_DEFAULTS, TOOL_MEMORY_DEFAULTS
from oriongeno.evidence_tools.rnaseq_manifest import build_manifest
from oriongeno.pseudogene_config import resolve_pseudogene_config
from runtime_resources import alignment_threads, hisat2_index_components, hisat2_index_extension


EVIDENCE_WORK_DIR = EVIDENCE_CONFIG.get("work_dir", EVIDENCE_DEFAULTS["work_dir"])
EVIDENCE_LOG_DIR = EVIDENCE_CONFIG.get("stage_log_dir", EVIDENCE_DEFAULTS["stage_log_dir"])
PSEUDOGENE_OPTIONS = resolve_pseudogene_config(EVIDENCE_CONFIG.get("pseudogene", {}))
PSEUDOGENE_CATALOG_PREFIX = EVIDENCE_CONFIG.get("pseudogene_catalog_prefix", EVIDENCE_PSEUDOGENE_CANDIDATES + ".catalog")
EVIDENCE_INTEGRATED_PSEUDOGENE_GFF = PSEUDOGENE_CATALOG_PREFIX + ".gff3"
EVIDENCE_PSEUDOGENE_SEARCH_RAW = os.path.join(EVIDENCE_WORK_DIR, "pseudogene_search.raw.gff")


EVIDENCE_JUNCTION_THRESHOLD = EVIDENCE_CONFIG.get("junction_threshold", EVIDENCE_DEFAULTS["junction_threshold"])
EVIDENCE_SPLICE_EXON_BASES = int(EVIDENCE_CONFIG.get("splice_exon_bases", EVIDENCE_DEFAULTS["splice_exon_bases"]))
EVIDENCE_WAM_FALLBACK_THRESHOLD = float(
    EVIDENCE_CONFIG.get("wam_fallback_threshold", EVIDENCE_DEFAULTS["wam_fallback_threshold"])
)
EVIDENCE_MIN_PROTEIN_LENGTH = int(
    EVIDENCE_CONFIG.get("min_protein_length", "") or EVIDENCE_DEFAULTS["min_protein_length"]
)
EVIDENCE_LNCRNA_MIN_TPM = float(EVIDENCE_CONFIG.get("lncrna_min_tpm", "") or EVIDENCE_DEFAULTS["lncrna_min_tpm"])
# External evidence uses independently trained PWM splice scores only.
EVIDENCE_STRINGTIE_EXTRA_ARGS = EVIDENCE_CONFIG.get("stringtie_extra_args", EVIDENCE_DEFAULTS["stringtie_extra_args"])
EVIDENCE_BAM_REQUIRE_COMPLETE_DICTIONARY = _as_bool(
    EVIDENCE_CONFIG.get("bam_require_complete_dictionary", EVIDENCE_DEFAULTS["bam_require_complete_dictionary"])
)
EVIDENCE_DEFAULT_THREADS = int(EVIDENCE_CONFIG.get("threads", THREADS))
EVIDENCE_TOOL_THREADS = EVIDENCE_CONFIG.get("tool_threads", {}) or {}
if not isinstance(EVIDENCE_TOOL_THREADS, dict):
    raise ValueError("external_evidence.tool_threads must be a mapping when configured")
EVIDENCE_TOOL_MEMORY_MB = EVIDENCE_CONFIG.get("tool_memory_mb", {}) or {}
if not isinstance(EVIDENCE_TOOL_MEMORY_MB, dict):
    raise ValueError("external_evidence.tool_memory_mb must be a mapping when configured")


def _tool_threads(name, default=None):
    """Return a positive thread count for one external evidence tool family."""
    fallback = EVIDENCE_DEFAULT_THREADS if default is None else default
    value = EVIDENCE_TOOL_THREADS.get(
        name,
        EVIDENCE_CONFIG.get(f"{name}_threads", fallback),
    )
    if value in (None, ""):
        value = fallback
    try:
        count = int(value)
    except (TypeError, ValueError) as exc:
        raise ValueError(f"Invalid thread count for external_evidence.tool_threads.{name}: {value}") from exc
    if count < 1:
        raise ValueError(f"Thread count for external_evidence.tool_threads.{name} must be >= 1")
    return count


def _scaled_tool_threads(configured_threads):
    def _scale(wildcards, threads):
        return min(int(configured_threads), int(threads))

    return _scale


def _alignment_tool_threads(align_requested, tool):
    def _scale(wildcards, threads):
        align, sort = alignment_threads(threads, align_requested, EVIDENCE_SAMTOOLS_SORT_THREADS)
        return align if tool == "align" else sort - 1

    return _scale


def _sort_extra_threads(wildcards, threads):
    return max(0, min(EVIDENCE_SAMTOOLS_SORT_THREADS, int(threads)) - 1)


def _tool_memory_mb(name, default):
    value = EVIDENCE_TOOL_MEMORY_MB.get(
        name,
        EVIDENCE_CONFIG.get(f"{name}_memory_mb", default),
    )
    if value in (None, ""):
        value = default
    try:
        count = int(value)
    except (TypeError, ValueError) as exc:
        raise ValueError(f"Invalid memory for external_evidence.tool_memory_mb.{name}: {value}") from exc
    if count < 1:
        raise ValueError(f"Memory for external_evidence.tool_memory_mb.{name} must be >= 1")
    return count


EVIDENCE_HISAT2_BUILD_THREADS = _tool_threads("hisat2_build")
EVIDENCE_HISAT2_THREADS = _tool_threads("hisat2")
EVIDENCE_MINIMAP2_THREADS = _tool_threads("minimap2")
EVIDENCE_SAMTOOLS_SORT_THREADS = _tool_threads("samtools_sort")
EVIDENCE_STRINGTIE_THREADS = _tool_threads("stringtie")
EVIDENCE_GFFCOMPARE_THREADS = _tool_threads("gffcompare", 1)
EVIDENCE_MINIPROT_THREADS = _tool_threads("miniprot")
EVIDENCE_DIAMOND_THREADS = _tool_threads("diamond")
EVIDENCE_EXPORT_THREADS = _tool_threads("export", 1)

EVIDENCE_HISAT2_BUILD_MEM_MB = _tool_memory_mb("hisat2_build", TOOL_MEMORY_DEFAULTS["hisat2_build"])
EVIDENCE_HISAT2_MEM_MB = _tool_memory_mb("hisat2", TOOL_MEMORY_DEFAULTS["hisat2"])
EVIDENCE_MINIMAP2_MEM_MB = _tool_memory_mb("minimap2", TOOL_MEMORY_DEFAULTS["minimap2"])
EVIDENCE_SAMTOOLS_SORT_MEM_MB = _tool_memory_mb(
    "samtools_sort",
    max(2048, EVIDENCE_SAMTOOLS_SORT_THREADS * 1024 + 1024),
)
EVIDENCE_STRINGTIE_MEM_MB = _tool_memory_mb("stringtie", TOOL_MEMORY_DEFAULTS["stringtie"])
EVIDENCE_GFFCOMPARE_MEM_MB = _tool_memory_mb("gffcompare", TOOL_MEMORY_DEFAULTS["gffcompare"])
EVIDENCE_MINIPROT_MEM_MB = _tool_memory_mb("miniprot", TOOL_MEMORY_DEFAULTS["miniprot"])
EVIDENCE_DIAMOND_MEM_MB = _tool_memory_mb("diamond", TOOL_MEMORY_DEFAULTS["diamond"])
EVIDENCE_EXPORT_MEM_MB = _tool_memory_mb("export", TOOL_MEMORY_DEFAULTS["export"])

EVIDENCE_SHORT_ALIGN_RULE_THREADS = EVIDENCE_HISAT2_THREADS + EVIDENCE_SAMTOOLS_SORT_THREADS
EVIDENCE_LONG_ALIGN_RULE_THREADS = EVIDENCE_MINIMAP2_THREADS + EVIDENCE_SAMTOOLS_SORT_THREADS
EVIDENCE_SHORT_ALIGN_RULE_MEM_MB = EVIDENCE_HISAT2_MEM_MB + EVIDENCE_SAMTOOLS_SORT_MEM_MB
EVIDENCE_LONG_ALIGN_RULE_MEM_MB = EVIDENCE_MINIMAP2_MEM_MB + EVIDENCE_SAMTOOLS_SORT_MEM_MB
RUN_CONFIGURED_PROTEIN_EVIDENCE = EVIDENCE_CONFIG.get("proteins", "") not in (None, "")
RUN_CDS_EVIDENCE = EVIDENCE_CONFIG.get("cds", "") not in (None, "")
RUN_SWISSPROT_PROTEIN_EVIDENCE = (
    not RUN_CONFIGURED_PROTEIN_EVIDENCE and not RUN_CDS_EVIDENCE
)
RUN_PROTEIN_DEDUPLICATE = (
    RUN_CONFIGURED_PROTEIN_EVIDENCE or RUN_SWISSPROT_PROTEIN_EVIDENCE
)
RUN_DIRECT_EMPTY_PROTEIN_ALIGNMENT = (not RUN_PROTEIN_DEDUPLICATE) and RUN_CDS_EVIDENCE
RUN_FUNCTIONAL_EVIDENCE = _as_bool(EVIDENCE_CONFIG.get("functional", EVIDENCE_DEFAULTS["functional"]))
RUN_EXTRA_FEATURES = EVIDENCE_CONFIG.get("extra_gff", "") not in (None, "")


def _basename(value, default=""):
    if value in (None, ""):
        return default
    return os.path.basename(os.fspath(value))


def _work_file(filename):
    return os.path.join(EVIDENCE_WORK_DIR, filename)


def _shared_file(filename):
    return os.path.join(config.get("_shared_evidence_dir", EVIDENCE_WORK_DIR), filename)


def _benchmark_file(filename):
    return os.path.join(EVIDENCE_LOG_DIR, f"{filename}.benchmark.tsv")


def _driver_protein_prefix():
    proteins = EVIDENCE_CONFIG.get("proteins", "")
    cds = EVIDENCE_CONFIG.get("cds", "")
    if proteins not in (None, ""):
        return _basename(proteins)
    if cds not in (None, ""):
        return ""
    return _basename(EVIDENCE_CONFIG.get("swissprot", ""), "uniprot_sprot.fasta")


def _load_transcript_manifest_data():
    rnaseq_list = EVIDENCE_CONFIG.get("rnaseq_list", "")
    est = EVIDENCE_CONFIG.get("est", "")
    if rnaseq_list in (None, "") and est in (None, ""):
        return {"samples": [], "expected_gtfs": [], "requires_hisat2_index": False}
    if rnaseq_list not in (None, "") and not os.path.exists(os.fspath(rnaseq_list)):
        return {"samples": [], "expected_gtfs": [], "requires_hisat2_index": False}
    if est not in (None, "") and not os.path.exists(os.fspath(est)):
        return {"samples": [], "expected_gtfs": [], "requires_hisat2_index": False}
    return build_manifest(rnaseq_list or None, est or None)


def _is_direct_short_read_sample(sample):
    return (
        sample.get("source") == "rnaseq"
        and sample.get("tag") in {"fastq", "fasta"}
        and sample.get("layout") in {"paired_short_reads", "single_short_read"}
        and len(sample.get("files", [])) in {1, 2}
    )


def _is_direct_provided_bam_sample(sample):
    return (
        sample.get("source") == "rnaseq"
        and sample.get("tag") in {"bam", "bam_isoseq"}
        and len(sample.get("files", [])) == 1
    )


def _is_direct_mix_sample(sample):
    return (
        sample.get("source") == "rnaseq"
        and sample.get("tag") == "mix"
        and len(sample.get("files", [])) == 3
    )


def _is_direct_bam_mix_sample(sample):
    return (
        sample.get("source") == "rnaseq"
        and sample.get("tag") == "bam_mix"
        and len(sample.get("files", [])) == 2
    )


def _is_direct_isoseq_sample(sample):
    return (
        sample.get("source") == "rnaseq"
        and sample.get("tag") == "isoseq"
        and len(sample.get("files", [])) == 1
    )


def _is_direct_est_sample(sample):
    return (
        sample.get("source") == "est"
        and sample.get("tag") == "est"
        and len(sample.get("files", [])) == 1
    )


def _is_direct_transcript_sample(sample):
    return (
        _is_direct_short_read_sample(sample)
        or _is_direct_provided_bam_sample(sample)
        or _is_direct_mix_sample(sample)
        or _is_direct_bam_mix_sample(sample)
        or _is_direct_isoseq_sample(sample)
        or _is_direct_est_sample(sample)
    )


EVIDENCE_GENOME_PREFIX = _basename(config["genome"])
EVIDENCE_PROTEIN_PREFIX = _driver_protein_prefix()
EVIDENCE_CDS_PREFIX = _basename(EVIDENCE_CONFIG.get("cds", ""), "external_cds.gff")
EVIDENCE_TRANSCRIPT_INPUT_FILES = _configured_input_files(
    EVIDENCE_CONFIG.get("rnaseq_list", ""),
    EVIDENCE_CONFIG.get("est", ""),
)
EVIDENCE_TRANSCRIPT_MANIFEST_DATA = _load_transcript_manifest_data()
EVIDENCE_TRANSCRIPT_SAMPLES = EVIDENCE_TRANSCRIPT_MANIFEST_DATA.get("samples", [])
if dna_bam := EVIDENCE_CONFIG.get("pseudogene_dna_bam"):
    # Compare against both supplied RNA BAMs and BAM paths produced by this workflow.
    dna_path = Path(dna_bam)
    for sample in EVIDENCE_TRANSCRIPT_SAMPLES:
        rna_bams = [*sample["files"]] if sample["tag"] in {"bam", "bam_mix", "bam_isoseq"} else []
        rna_bams.extend(
            _work_file(sample["expected"][key]) for key in ("short_bam", "long_bam", "raw_bam", "raw_long_bam")
            if sample["expected"].get(key)
        )
        for rna_bam in map(Path, rna_bams):
            if dna_path.resolve() == rna_bam.resolve() or (
                dna_path.is_file() and rna_bam.is_file() and dna_path.samefile(rna_bam)
            ):
                raise ValueError(f"pseudogene_dna_bam points to an RNA evidence BAM: {rna_bam}")
EVIDENCE_TRANSCRIPT_SAMPLE_BY_ID = {
    sample["sample_id"]: sample for sample in EVIDENCE_TRANSCRIPT_SAMPLES
}
EVIDENCE_TRANSCRIPT_SAMPLE_IDS = [
    sample["sample_id"] for sample in EVIDENCE_TRANSCRIPT_SAMPLES
]
EVIDENCE_DIRECT_SHORT_READ_SAMPLE_IDS = [
    sample["sample_id"]
    for sample in EVIDENCE_TRANSCRIPT_SAMPLES
    if _is_direct_short_read_sample(sample)
]
EVIDENCE_PAIRED_SHORT_READ_SAMPLE_IDS = [
    sample["sample_id"]
    for sample in EVIDENCE_TRANSCRIPT_SAMPLES
    if _is_direct_short_read_sample(sample) and sample.get("layout") == "paired_short_reads"
]
EVIDENCE_SINGLE_SHORT_READ_SAMPLE_IDS = [
    sample["sample_id"]
    for sample in EVIDENCE_TRANSCRIPT_SAMPLES
    if _is_direct_short_read_sample(sample) and sample.get("layout") == "single_short_read"
]
EVIDENCE_PROVIDED_PRIMARY_BAM_SAMPLE_IDS = [
    sample["sample_id"]
    for sample in EVIDENCE_TRANSCRIPT_SAMPLES
    if sample.get("tag") in {"bam", "bam_isoseq", "bam_mix"}
]
EVIDENCE_SHORT_STRINGTIE_SAMPLE_IDS = [
    sample["sample_id"]
    for sample in EVIDENCE_TRANSCRIPT_SAMPLES
    if sample.get("tag") in {"fastq", "fasta", "bam"}
]
EVIDENCE_LONG_READ_SAMPLE_IDS = [
    sample["sample_id"]
    for sample in EVIDENCE_TRANSCRIPT_SAMPLES
    if _is_direct_isoseq_sample(sample)
]
EVIDENCE_PROVIDED_LONG_BAM_SAMPLE_IDS = [
    sample["sample_id"]
    for sample in EVIDENCE_TRANSCRIPT_SAMPLES
    if sample.get("tag") == "bam_isoseq"
]
EVIDENCE_MIX_SAMPLE_IDS = [
    sample["sample_id"]
    for sample in EVIDENCE_TRANSCRIPT_SAMPLES
    if _is_direct_mix_sample(sample)
]
EVIDENCE_BAM_MIX_SAMPLE_IDS = [
    sample["sample_id"]
    for sample in EVIDENCE_TRANSCRIPT_SAMPLES
    if _is_direct_bam_mix_sample(sample)
]
EVIDENCE_PRIMARY_BAM_PREFLIGHT = _work_file("{sample}.provided_primary_bam.preflight.json")
EVIDENCE_LONG_BAM_PREFLIGHT = _work_file("{sample}.provided_long_bam.preflight.json")
EVIDENCE_BAM_PREFLIGHT_REPORTS = (
    expand(EVIDENCE_PRIMARY_BAM_PREFLIGHT, sample=EVIDENCE_PROVIDED_PRIMARY_BAM_SAMPLE_IDS)
    + expand(EVIDENCE_LONG_BAM_PREFLIGHT, sample=EVIDENCE_BAM_MIX_SAMPLE_IDS)
)
EVIDENCE_LONG_STRINGTIE_SAMPLE_IDS = EVIDENCE_LONG_READ_SAMPLE_IDS + EVIDENCE_PROVIDED_LONG_BAM_SAMPLE_IDS
EVIDENCE_MIX_STRINGTIE_SAMPLE_IDS = EVIDENCE_MIX_SAMPLE_IDS + EVIDENCE_BAM_MIX_SAMPLE_IDS
EVIDENCE_EST_SAMPLE_IDS = [
    sample["sample_id"]
    for sample in EVIDENCE_TRANSCRIPT_SAMPLES
    if _is_direct_est_sample(sample)
]
EVIDENCE_DIRECT_TRANSCRIPT_SAMPLE_IDS = [
    sample["sample_id"]
    for sample in EVIDENCE_TRANSCRIPT_SAMPLES
    if _is_direct_transcript_sample(sample)
]
EVIDENCE_JUNCTION_READ_STATS_CONFIG = EVIDENCE_CONFIG.get(
    "junction_read_stats", {}
) or {}
RUN_JUNCTION_READ_STATS = _as_bool(
    EVIDENCE_JUNCTION_READ_STATS_CONFIG.get("enabled", JUNCTION_READ_DEFAULTS["enabled"])
)


def _junction_primary_library_for_sample(sample):
    return "long" if sample.get("tag") in {"isoseq", "bam_isoseq"} else "short"


EVIDENCE_PRIMARY_JUNCTION_SAMPLE_IDS = [
    sample["sample_id"]
    for sample in EVIDENCE_TRANSCRIPT_SAMPLES
    if sample.get("source") == "rnaseq"
]
RUN_NEGATIVE_WAM = bool(EVIDENCE_PRIMARY_JUNCTION_SAMPLE_IDS)
EVIDENCE_SHORT_JUNCTION_SAMPLE_IDS = [
    sample_id
    for sample_id in EVIDENCE_PRIMARY_JUNCTION_SAMPLE_IDS
    if _junction_primary_library_for_sample(
        EVIDENCE_TRANSCRIPT_SAMPLE_BY_ID[sample_id]
    ) == "short"
]
EVIDENCE_LONG_PRIMARY_JUNCTION_SAMPLE_IDS = [
    sample_id
    for sample_id in EVIDENCE_PRIMARY_JUNCTION_SAMPLE_IDS
    if _junction_primary_library_for_sample(
        EVIDENCE_TRANSCRIPT_SAMPLE_BY_ID[sample_id]
    ) == "long"
]
EVIDENCE_EXTRA_LONG_JUNCTION_SAMPLE_IDS = [
    sample["sample_id"]
    for sample in EVIDENCE_TRANSCRIPT_SAMPLES
    if sample.get("source") == "rnaseq" and sample.get("tag") in {"mix", "bam_mix"}
]
EVIDENCE_LONG_JUNCTION_SAMPLE_IDS = (
    EVIDENCE_LONG_PRIMARY_JUNCTION_SAMPLE_IDS
    + EVIDENCE_EXTRA_LONG_JUNCTION_SAMPLE_IDS
)


def _junction_long_bam(wildcards):
    if wildcards.sample in EVIDENCE_EXTRA_LONG_JUNCTION_SAMPLE_IDS:
        return _long_sorted_bam(wildcards)
    return _primary_sorted_bam(wildcards)


def _junction_stats_file(sample_id, library_type):
    return _shared_file(f"{sample_id}.{library_type}.junction_read_stats.tsv")


def _junction_stats_summary_file(sample_id, library_type):
    return _work_file(f"{sample_id}.{library_type}.junction_read_stats.summary.json")


EVIDENCE_JUNCTION_STATS_SPECS = []
if RUN_JUNCTION_READ_STATS:
    for sample_id in EVIDENCE_PRIMARY_JUNCTION_SAMPLE_IDS:
        library_type = _junction_primary_library_for_sample(
            EVIDENCE_TRANSCRIPT_SAMPLE_BY_ID[sample_id]
        )
        EVIDENCE_JUNCTION_STATS_SPECS.append(
            f"{sample_id}.{library_type}={_junction_stats_file(sample_id, library_type)}"
        )
    for sample_id in EVIDENCE_EXTRA_LONG_JUNCTION_SAMPLE_IDS:
        EVIDENCE_JUNCTION_STATS_SPECS.append(
            f"{sample_id}.long={_junction_stats_file(sample_id, 'long')}"
        )
RUN_DIRECT_TRANSCRIPT_ASSEMBLY = (
    bool(EVIDENCE_TRANSCRIPT_SAMPLES)
    and len(EVIDENCE_DIRECT_TRANSCRIPT_SAMPLE_IDS) == len(EVIDENCE_TRANSCRIPT_SAMPLES)
)

EVIDENCE_RNASEQ_MANIFEST = _work_file("rnaseq_manifest.json")
EVIDENCE_MAX_INTRON_TXT = _work_file("max_intron.txt")
EVIDENCE_HISAT2_INDEX_PREFIX = _work_file(f"{EVIDENCE_GENOME_PREFIX}.hst")
EVIDENCE_HISAT2_INDEX_FORMAT = f"{EVIDENCE_HISAT2_INDEX_PREFIX}.format.txt"


def _hisat2_index_inputs(wildcards):
    decision = checkpoints.oriongeno_evidence_hisat2_index_format.get().output.format
    with open(decision, encoding="utf-8") as handle:
        extension = handle.read().strip()
    return hisat2_index_components(EVIDENCE_HISAT2_INDEX_PREFIX, extension)


EVIDENCE_TRANSCRIPT_SAMPLE_GTFS = [
    _shared_file(sample["expected"]["gtf"]) for sample in EVIDENCE_TRANSCRIPT_SAMPLES
]
EVIDENCE_MARKER_TRANSCRIPT_ASSEMBLY = os.path.join(EVIDENCE_WORK_DIR, "transcripts_assemble.success")

EVIDENCE_MERGED_TRANSCRIPTS_GTF = _work_file(f"{EVIDENCE_GENOME_PREFIX}.merged.gtf")
EVIDENCE_GLOBAL_GTF = ""
EVIDENCE_TISSUE_SUPPORT = (
    EVIDENCE_MERGED_TRANSCRIPTS_GTF + ".tissue.tsv"
    if any(sample.get("tissue") for sample in EVIDENCE_TRANSCRIPT_SAMPLES) else ""
)
if not GLOBAL_BRANCH and EVIDENCE_TISSUE_SUPPORT:
    GLOBAL_CONFIG = global_annotation_config(config)
    EVIDENCE_GLOBAL_GTF = os.path.join(
        GLOBAL_CONFIG["external_evidence"]["work_dir"], os.path.basename(EVIDENCE_MERGED_TRANSCRIPTS_GTF)
    )
EVIDENCE_JUNCTION_COUNT_SAMPLE_BEDS = [
    _work_file(f"{sample_id}.bam.sorted.bam.junc.bed")
    for sample_id in EVIDENCE_PRIMARY_JUNCTION_SAMPLE_IDS
]
EVIDENCE_JUNCTION_BED = _shared_file(f"{EVIDENCE_GENOME_PREFIX}.junc.bed")
EVIDENCE_DEDUPLICATED_PROTEINS = _shared_file(f"{EVIDENCE_PROTEIN_PREFIX}.uniq")
EVIDENCE_PROTEIN_ALIGNMENT_GFF = _shared_file(
    f"{EVIDENCE_GENOME_PREFIX}.{EVIDENCE_PROTEIN_PREFIX}.uniq.palign.gff"
)
EVIDENCE_RAW_PROTEIN_ALIGNMENT = f"{EVIDENCE_PROTEIN_ALIGNMENT_GFF}.raw.gff"
EVIDENCE_EXTERNAL_CDS_GFF = _shared_file(f"{EVIDENCE_CDS_PREFIX}.normalized.gff")
EVIDENCE_CDS_PROTEINS = _shared_file(f"{EVIDENCE_CDS_PREFIX}.proteins.fasta")
EVIDENCE_COMBINED_PROTEINS = _shared_file(f"{EVIDENCE_PROTEIN_PREFIX}.all")
EVIDENCE_FIXED_ALIGNMENT_GFF = _work_file(f"{EVIDENCE_GENOME_PREFIX}.palign.fixed.gff")
EVIDENCE_ORIENTED_RAW_TRANSCRIPTS_GTF = _work_file(
    f"{EVIDENCE_GENOME_PREFIX}.oriented.raw.gtf"
)
EVIDENCE_ORIENTED_TRANSCRIPTS_GTF = _work_file(f"{EVIDENCE_GENOME_PREFIX}.gtf")
EVIDENCE_REVERSED_TRANSCRIPTS_GTF = _work_file(f"{EVIDENCE_GENOME_PREFIX}.merged.rev.gtf")
EVIDENCE_MISORIENTED_TRANSCRIPTS = _work_file(f"{EVIDENCE_GENOME_PREFIX}.misoriented_transcripts.txt")
EVIDENCE_PROTREF_INITIAL_ANNOTATED_GTF = _work_file(
    f"{EVIDENCE_GENOME_PREFIX}.protref.initial.annotated.gtf"
)
EVIDENCE_PROTREF_REVERSED_ANNOTATED_GTF = _work_file(
    f"{EVIDENCE_GENOME_PREFIX}.protref.rev.annotated.gtf"
)
EVIDENCE_PROTREF_ANNOTATED_GTF = _work_file(f"{EVIDENCE_GENOME_PREFIX}.protref.annotated.gtf")
EVIDENCE_INITIAL_KEPT_GFF = _work_file(f"{EVIDENCE_GENOME_PREFIX}.initial.k.gff")
EVIDENCE_UTRS_GFF = _work_file(f"{EVIDENCE_GENOME_PREFIX}.utrs.gff")
EVIDENCE_CDS_GFF = _work_file(f"{EVIDENCE_GENOME_PREFIX}.cds.gff")
EVIDENCE_NUM_INTRONS = _work_file(f"{EVIDENCE_GENOME_PREFIX}.num_introns.txt")
EVIDENCE_POSITIVE_WAM_SITES = _work_file(f"{EVIDENCE_GENOME_PREFIX}.coding.sites.tsv")
EVIDENCE_NEGATIVE_WAM_SITES = _work_file(f"{EVIDENCE_GENOME_PREFIX}.negative.sites.tsv")
EVIDENCE_PWM = _work_file(f"{EVIDENCE_GENOME_PREFIX}.coding.pwm")
EVIDENCE_NEGATIVE_PWM = _work_file(f"{EVIDENCE_GENOME_PREFIX}.neg.pwm")
EVIDENCE_WAM_THRESHOLD = _work_file(f"{EVIDENCE_GENOME_PREFIX}.WAM_THRESHOLD.txt")
EVIDENCE_TRANSCRIPT_SPLICE_SCORES = _work_file(
    f"{EVIDENCE_GENOME_PREFIX}.transcript_splice_scores.txt"
)
EVIDENCE_RELIABLE_TRANSCRIPTS_PROTEINS = _work_file(
    f"{EVIDENCE_GENOME_PREFIX}.reliable_transcripts_proteins.txt"
)
EVIDENCE_SPLICE_FILTERED_GTF = _work_file(f"{EVIDENCE_GENOME_PREFIX}.spliceFiltered.gtf")
EVIDENCE_READTHROUGH_FIXED_ANNOTATED_GTF = _work_file(f"{EVIDENCE_GENOME_PREFIX}.readthrough1.annotated.gtf")
EVIDENCE_READTHROUGH_CDS_ANNOTATED_GTF = _work_file(f"{EVIDENCE_GENOME_PREFIX}.readthrough2.annotated.gtf")
EVIDENCE_READTHROUGH_FILTER_INPUT_TLF = _work_file(
    f"{EVIDENCE_GENOME_PREFIX}.readthrough_filter_input.tlf"
)
EVIDENCE_PROTREF_SPLICE_FILTERED_RAW_ANNOTATED_GTF = _work_file(
    f"{EVIDENCE_GENOME_PREFIX}.protref.spliceFiltered.raw.annotated.gtf"
)
EVIDENCE_PROTREF_SPLICE_FILTERED_ANNOTATED_GTF = _work_file(
    f"{EVIDENCE_GENOME_PREFIX}.protref.spliceFiltered.annotated.gtf"
)
EVIDENCE_TRANSCRIPTS_TO_KEEP = _work_file(f"{EVIDENCE_GENOME_PREFIX}.transcripts_to_keep.txt")
EVIDENCE_SPLICE_COMBINED_KEPT_GFF = _work_file(f"{EVIDENCE_GENOME_PREFIX}.spliceFiltered.k.gff")
EVIDENCE_SPLICE_COMBINED_UNUSED_GFF = _work_file(f"{EVIDENCE_GENOME_PREFIX}.spliceFiltered.u.gff")
EVIDENCE_SPLICE_COMBINED_UNUSED_PROTEINS_GFF = _work_file(
    f"{EVIDENCE_GENOME_PREFIX}.spliceFiltered.unused_proteins.gff"
)
EVIDENCE_READTHROUGHS = _work_file(f"{EVIDENCE_GENOME_PREFIX}.readthroughs.txt")
EVIDENCE_ABUNDANCE_FILTERED_SPLICE_FILTERED_GTF = _work_file(
    f"{EVIDENCE_GENOME_PREFIX}.abundanceFiltered.spliceFiltered.gtf"
)
EVIDENCE_PROTEIN_SPLICE_SCORES = _work_file(f"{EVIDENCE_GENOME_PREFIX}.protein_splice_scores.txt")
EVIDENCE_UNUSED_PROTEINS_SPLICE_FILTERED_GFF = _work_file(
    f"{EVIDENCE_GENOME_PREFIX}.unused_proteins.spliceFiltered.gff"
)
EVIDENCE_READTHROUGH_PROTEINS = _work_file(f"{EVIDENCE_GENOME_PREFIX}.readthrough_proteins.txt")
EVIDENCE_BEST_UNUSED_PROTEINS_GFF = _work_file(f"{EVIDENCE_GENOME_PREFIX}.best_unused_proteins.gff")
EVIDENCE_JUNCTION_PROTEINS_GTF = _work_file(f"{EVIDENCE_GENOME_PREFIX}.j_proteins.gtf")
EVIDENCE_UNUSED_TRANSCRIPT_FASTA = _work_file(f"{EVIDENCE_GENOME_PREFIX}.lncRNA.fa")
EVIDENCE_UNUSED_TRANSCRIPT_LONGEST_ORFS = (
    f"{EVIDENCE_UNUSED_TRANSCRIPT_FASTA}.transdecoder_dir/longest_orfs.pep"
)
EVIDENCE_UNUSED_TRANSCRIPT_PROTEIN_BLASTP = _work_file(f"{EVIDENCE_GENOME_PREFIX}.proteins.blastp")
EVIDENCE_UNUSED_TRANSCRIPT_ORF_GFF3 = _work_file(f"{EVIDENCE_GENOME_PREFIX}.lncRNA.fa.transdecoder.gff3")
EVIDENCE_UNUSED_TRANSCRIPT_CDS_GFF = _work_file(f"{EVIDENCE_GENOME_PREFIX}.u.cds.gff")
EVIDENCE_ALL_COMBINED_GTF = _work_file(f"{EVIDENCE_GENOME_PREFIX}.all.combined.gtf")
EVIDENCE_ALL_ALIGNMENT_GFF = _work_file(f"{EVIDENCE_GENOME_PREFIX}.palign.all.gff")
EVIDENCE_PROTREF_ALL_ANNOTATED_GTF = _work_file(
    f"{EVIDENCE_GENOME_PREFIX}.protref.all.annotated.gtf"
)
EVIDENCE_PROTREF_ALL_ANNOTATED_CLASS_GFF = _work_file(
    f"{EVIDENCE_GENOME_PREFIX}.protref.all.annotated.class.gff"
)
EVIDENCE_GOOD_CDS_FASTA = _work_file(f"{EVIDENCE_GENOME_PREFIX}.good_cds.fa")
EVIDENCE_BROKEN_CDS_FASTA = _work_file(f"{EVIDENCE_GENOME_PREFIX}.broken_cds.fa")
EVIDENCE_BROKEN_REF_IDS = _work_file(f"{EVIDENCE_GENOME_PREFIX}.broken_ref.txt")
EVIDENCE_BROKEN_REF_FASTA = _work_file(f"{EVIDENCE_GENOME_PREFIX}.broken_ref.faa")
EVIDENCE_BROKEN_CDS_BLASTP = _work_file(f"{EVIDENCE_GENOME_PREFIX}.broken_cds.blastp")
EVIDENCE_BROKEN_CDS_BED = _work_file(f"{EVIDENCE_GENOME_PREFIX}.broken_cds.fa.transdecoder.bed")
EVIDENCE_FIXED_CDS_TXT = _work_file(f"{EVIDENCE_GENOME_PREFIX}.fixed_cds.txt")
EVIDENCE_PRE_SNAP_KEPT_GFF = _work_file(f"{EVIDENCE_GENOME_PREFIX}.pre_snap.k.gff")
EVIDENCE_PRE_SNAP_UNUSED_GFF = _work_file(f"{EVIDENCE_GENOME_PREFIX}.pre_snap.u.gff")
EVIDENCE_SNAP_DIR = os.path.join(EVIDENCE_WORK_DIR, "ab_initio")
EVIDENCE_SNAP_TRAINING_FASTA = os.path.join(
    EVIDENCE_SNAP_DIR, f"{EVIDENCE_GENOME_PREFIX}.training.fa"
)
EVIDENCE_SNAP_TRAINING_GFF = os.path.join(
    EVIDENCE_SNAP_DIR, f"{EVIDENCE_GENOME_PREFIX}.training.gff"
)
EVIDENCE_SNAP_TRAINING_ZFF = os.path.join(
    EVIDENCE_SNAP_DIR, f"{EVIDENCE_GENOME_PREFIX}.k.zff"
)
EVIDENCE_SNAP_HMM = os.path.join(EVIDENCE_SNAP_DIR, "Org.hmm")
EVIDENCE_SPLICE_FILTERED_NOMATCH_GTF = _work_file(
    f"{EVIDENCE_GENOME_PREFIX}.spliceFiltered.nomatch.gtf"
)
EVIDENCE_SNAP_MASKED_FASTA = os.path.join(
    EVIDENCE_SNAP_DIR, f"{EVIDENCE_GENOME_PREFIX}.masked.fa"
)
EVIDENCE_SNAP_COMBINED_GTF = _work_file(f"{EVIDENCE_GENOME_PREFIX}.snap.combined.gtf")
EVIDENCE_SNAP_FILTERED_GFF = _work_file(f"{EVIDENCE_GENOME_PREFIX}.snap.filtered.gff")
EVIDENCE_SNAPREF_ANNOTATED_GTF = _work_file(
    f"{EVIDENCE_GENOME_PREFIX}.snapref.annotated.gtf"
)
EVIDENCE_SNAP_COMBINE_ANNOTATED_GFF = _work_file(
    f"{EVIDENCE_GENOME_PREFIX}.snap.combine.annotated.gff"
)
EVIDENCE_KEPT_GFF = _work_file(f"{EVIDENCE_GENOME_PREFIX}.k.gff")
EVIDENCE_UNUSED_GFF = _work_file(f"{EVIDENCE_GENOME_PREFIX}.u.gff")
EVIDENCE_STANDARD_KEPT_GFF = _work_file(f"{EVIDENCE_GENOME_PREFIX}.k.std.gff")
EVIDENCE_LOCUS_TRANSCRIPTS = _work_file(f"{EVIDENCE_GENOME_PREFIX}.locus_transcripts")
EVIDENCE_LOCUS_GFF = _work_file(f"{EVIDENCE_GENOME_PREFIX}.gff")
EVIDENCE_PSEUDOGENE_CHECK_PROTEINS = _work_file(
    f"{EVIDENCE_GENOME_PREFIX}.pseudogene_check.proteins.fasta"
)
EVIDENCE_MULTI_EXON_TRANSCRIPT_IDS = _work_file(
    f"{EVIDENCE_GENOME_PREFIX}.multi_exon_transcript_ids.txt"
)
EVIDENCE_SINGLE_EXON_TRANSCRIPT_IDS = _work_file(
    f"{EVIDENCE_GENOME_PREFIX}.single_exon_transcript_ids.txt"
)
EVIDENCE_MULTI_EXON_PROTEINS = _work_file(f"{EVIDENCE_GENOME_PREFIX}.proteins.mex.fasta")
EVIDENCE_SINGLE_EXON_PROTEINS = _work_file(f"{EVIDENCE_GENOME_PREFIX}.proteins.sex.fasta")
EVIDENCE_PSEUDOGENE_BLASTP = _work_file(f"{EVIDENCE_GENOME_PREFIX}.sex2mex.blastp")
EVIDENCE_PSEUDOGENE_DB_PREFIX = _work_file(f"{EVIDENCE_GENOME_PREFIX}.proteins.mex")
EVIDENCE_STAGE_PROTEINS = _work_file(f"{EVIDENCE_GENOME_PREFIX}.proteins.fasta")
EVIDENCE_STAGE_TRANSCRIPTS = _work_file(f"{EVIDENCE_GENOME_PREFIX}.transcripts.fasta")
EVIDENCE_FUNCTIONAL_GFF = _work_file(f"{EVIDENCE_GENOME_PREFIX}.functional_note.pseudo_label.gff")
EVIDENCE_FUNCTIONAL_PROTEINS = _work_file(f"{EVIDENCE_GENOME_PREFIX}.functional_note.proteins.fasta")
EVIDENCE_FUNCTIONAL_TRANSCRIPTS = _work_file(
    f"{EVIDENCE_GENOME_PREFIX}.functional_note.transcripts.fasta"
)
EVIDENCE_FUNCTIONAL_UNIPROT = (
    EVIDENCE_CONFIG.get("swissprot", "")
    if EVIDENCE_CONFIG.get("swissprot", "") not in (None, "")
    else _shared_file("uniprot_sprot.fasta")
)
EVIDENCE_PROTEIN_SOURCE_FASTA = (
    EVIDENCE_CONFIG.get("proteins", "")
    if RUN_CONFIGURED_PROTEIN_EVIDENCE
    else EVIDENCE_FUNCTIONAL_UNIPROT if RUN_SWISSPROT_PROTEIN_EVIDENCE else ""
)
EVIDENCE_EFFECTIVE_PROTEIN_SOURCE_FASTA = (
    EVIDENCE_COMBINED_PROTEINS
    if RUN_CDS_EVIDENCE and RUN_PROTEIN_DEDUPLICATE
    else EVIDENCE_CDS_PROTEINS if RUN_CDS_EVIDENCE else EVIDENCE_PROTEIN_SOURCE_FASTA
)
EVIDENCE_ORF_REFERENCE_PROTEINS = (
    EVIDENCE_COMBINED_PROTEINS
    if RUN_CDS_EVIDENCE and RUN_PROTEIN_DEDUPLICATE
    else EVIDENCE_CDS_PROTEINS if RUN_CDS_EVIDENCE else EVIDENCE_DEDUPLICATED_PROTEINS
)
EVIDENCE_FUNCTIONAL_DB_PREFIX = _shared_file("uniprot")
EVIDENCE_FUNCTIONAL_DIAMOND_DB = f"{EVIDENCE_FUNCTIONAL_DB_PREFIX}.dmnd"
EVIDENCE_FUNCTIONAL_BLASTP = _work_file(f"{EVIDENCE_GENOME_PREFIX}.functional_annotation.blastp")
EVIDENCE_EXTRA_GFF = _work_file(
    f"{EVIDENCE_GENOME_PREFIX}.functional_note.pseudo_label.extra.gff"
    if RUN_FUNCTIONAL_EVIDENCE
    else f"{EVIDENCE_GENOME_PREFIX}.pseudo_label.extra.gff"
)
EVIDENCE_EXTRA_BASE_GFF = (
    EVIDENCE_FUNCTIONAL_GFF if RUN_FUNCTIONAL_EVIDENCE else EVIDENCE_INTEGRATED_PSEUDOGENE_GFF
)

EVIDENCE_FINAL_GFF = EVIDENCE_EXTRA_GFF if RUN_EXTRA_FEATURES else (
    EVIDENCE_FUNCTIONAL_GFF if RUN_FUNCTIONAL_EVIDENCE else EVIDENCE_INTEGRATED_PSEUDOGENE_GFF
)
EVIDENCE_FINAL_PROTEINS = (
    EVIDENCE_FUNCTIONAL_PROTEINS if RUN_FUNCTIONAL_EVIDENCE else EVIDENCE_STAGE_PROTEINS
)
EVIDENCE_FINAL_TRANSCRIPTS = (
    EVIDENCE_FUNCTIONAL_TRANSCRIPTS if RUN_FUNCTIONAL_EVIDENCE else EVIDENCE_STAGE_TRANSCRIPTS
)


RUN_DIRECT_FIXED_ALIGNMENT = RUN_PROTEIN_DEDUPLICATE or RUN_CDS_EVIDENCE
RUN_SNAP_EVIDENCE = RUN_DIRECT_FIXED_ALIGNMENT and _as_bool(
    EVIDENCE_CONFIG.get("run_snap", EVIDENCE_DEFAULTS["run_snap"])
)
RUN_DIRECT_TRANSCRIPT_ORIENTATION = RUN_DIRECT_FIXED_ALIGNMENT
RUN_DIRECT_INITIAL_GENE_MODEL_EVIDENCE = RUN_DIRECT_TRANSCRIPT_ORIENTATION
RUN_SWISSPROT_DOWNLOAD = (
    (RUN_FUNCTIONAL_EVIDENCE or RUN_SWISSPROT_PROTEIN_EVIDENCE)
    and EVIDENCE_CONFIG.get("swissprot", "") in (None, "")
)
EVIDENCE_EXTRA_LOG = os.path.join(
    EVIDENCE_LOG_DIR,
    "18_extra_features.log" if RUN_FUNCTIONAL_EVIDENCE else "14_extra_features.log",
)


def _abs_optional_cli(flag, value):
    if value in (None, ""):
        return ""
    return _optional_cli(flag, os.path.abspath(os.fspath(value)))


def _transcript_sample(wildcards):
    return EVIDENCE_TRANSCRIPT_SAMPLE_BY_ID[wildcards.sample]


def _transcript_sample_file(index):
    def _path(wildcards):
        return _transcript_sample(wildcards)["files"][index]

    return _path


def _transcript_sample_path(suffix):
    def _path(wildcards):
        return _work_file(f"{wildcards.sample}{suffix}")

    return _path


def _wildcard_choices(values):
    return "|".join(values) if values else "(?!)"


def _short_read_format_flag(wildcards):
    return "-f" if _transcript_sample(wildcards)["tag"] == "fasta" else ""


def _short_read_first_char(wildcards):
    return ">" if _transcript_sample(wildcards)["tag"] == "fasta" else "@"


def _long_read_minimap_preset(wildcards):
    return "splice:hq" if _transcript_sample(wildcards)["tag"] == "isoseq" else "splice"


def _primary_sorted_bam(wildcards):
    return _work_file(f"{wildcards.sample}.bam.sorted.bam")


def _long_sorted_bam(wildcards):
    return _work_file(f"{wildcards.sample}_lr.bam.sorted.bam")



if not GLOBAL_BRANCH:
    include: "evidence_transcripts.smk"
include: "evidence_models.smk"
include: "evidence_locus.smk"
include: "evidence_pseudogene_discovery.smk"
include: "evidence_outputs.smk"
