"""Shared external-evidence defaults for workflow, runner, and reports."""

from dataclasses import asdict, dataclass
from types import MappingProxyType


@dataclass(frozen=True)
class EvidenceDefaults:
    threads: int = 8
    work_dir: str = "work/evidence"
    stage_log_dir: str = "logs/evidence"
    junction_threshold: int = 4
    splice_exon_bases: int = 3
    wam_fallback_threshold: float = -0.5
    min_protein_length: int = 75
    lncrna_min_tpm: float = 0.5
    stringtie_extra_args: str = ""
    bam_require_complete_dictionary: bool = False
    functional: bool = False
    run_snap: bool = False
    partial: bool = False


EVIDENCE_DEFAULTS = MappingProxyType(asdict(EvidenceDefaults()))


@dataclass(frozen=True)
class JunctionReadDefaults:
    enabled: bool = False
    samtools_threads: int = 2
    unique_mapq_threshold: int = 20
    high_mapq_threshold: int = 30
    exclude_duplicates: bool = True
    include_secondary: bool = False
    include_supplementary: bool = False


JUNCTION_READ_DEFAULTS = MappingProxyType(asdict(JunctionReadDefaults()))

# Standalone helpers retain their own defaults; the workflow passes its
# stage-specific settings explicitly.
STANDALONE_JUNCTION_THREADS = 1
STANDALONE_COMBINE_LNCRNA_TPM = 1.0

TOOL_MEMORY_DEFAULTS = MappingProxyType(
    {
        "hisat2_build": 16000,
        "hisat2": 16000,
        "minimap2": 16000,
        "stringtie": 8000,
        "gffcompare": 4000,
        "miniprot": 32000,
        "diamond": 32000,
        "export": 4000,
    }
)
