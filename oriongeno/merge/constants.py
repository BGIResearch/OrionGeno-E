"""Annotation vocabulary and stable output identifiers."""

from __future__ import annotations

ID_ATTRIBUTE_KEYS = {
    "gene_id",
    "transcript_id",
    "ID",
    "Parent",
}


STALE_GENE_ATTRIBUTE_RENAMES = {
    "geneID": "original_geneID",
    "gene": "original_gene",
    "gene_name": "original_gene_name",
    "tissue": "original_tissue",
    "tissue_support": "original_tissue_support",
}


SOURCE_ATTRIBUTE_KEY = "evidence_source"


TRANSCRIPT_FEATURES = {
    "transcript",
    "mRNA",
    "lnc_RNA",
    "ncRNA",
    "miRNA",
    "rRNA",
    "snRNA",
    "snoRNA",
    "tRNA",
    "pseudogenic_transcript",
}


CDS_FEATURE = "CDS"

PSEUDOGENE_CDS_CONFLICT = "pseudogene_final_cds_conflict_review"


EXON_FEATURE = "exon"


UTR_FEATURES = {"five_prime_UTR", "three_prime_UTR", "5UTR", "3UTR", "UTR"}


CODING_SOURCE_FEATURES = {CDS_FEATURE, "start_codon", "stop_codon"}


ANNOTATION_INPUT_SUFFIXES = {".gff", ".gff3", ".gtf"}


LOCUS_CLUSTER_CDS_TRIM_BP = 8


ORIONGENO_SOURCE_LABEL = "OrionGeno"


# External evidence uses a neutral Evidence source label in the GFF source column.
# The identifier prefix remains EVIDENCE for backward-compatible merged IDs.
EVIDENCE_SOURCE_LABEL = "Evidence"


MERGED_SOURCE_LABEL = "OrionGeno"


ORIONGENO_ID_PREFIX = "OrionGeno"


EVIDENCE_ID_PREFIX = "EVIDENCE"


MERGED_GENE_PREFIX = "OREV"


SOURCE_ROLE_TRUSTED = "trusted"


SOURCE_ROLE_CANDIDATE = "candidate"


SOURCE_ROLE_UTR = "utr"


SOURCE_ROLES = {SOURCE_ROLE_TRUSTED, SOURCE_ROLE_CANDIDATE, SOURCE_ROLE_UTR}
