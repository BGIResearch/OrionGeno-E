#!/usr/bin/env bash
# Evaluate gene and transcript annotations with a canonical gffread/trmap method.
# Input adaptation accepts GTF, GFF/GFF3, and gzip-compressed variants.

set -euo pipefail

export LC_ALL=C
export LANG=C

usage() {
    cat <<'EOF'
Usage: evaluate_gffcompare.sh [options]

Required options:
  -r, --reference FILE   Reference annotation (GTF, GFF, GFF3, optionally .gz)
  -q, --query FILE       Query annotation (GTF, GFF, GFF3, optionally .gz)
  -g, --genome FILE      Genome FASTA (FASTA/FNA, optionally .gz)

Optional:
  -o, --output-dir DIR   Directory for metrics and intermediate outputs
                         (default: current directory)
  -h, --help             Show this help message

Compressed inputs are expanded into an isolated temporary directory. GTF
annotations are converted to canonical GFF3 before the gffread/trmap matching
and counting steps are run. Source files are not changed.

Transcript matches require the same complete intron chain while allowing
different terminal exon lengths. Single-exon transcripts use the default
trmap overlap criteria. CDS matches retain strict boundary matching.
EOF
}

die() {
    echo "ERROR: $*" >&2
    exit 1
}

require_command() {
    command -v "$1" >/dev/null 2>&1 || die "required command not found: $1"
}

absolute_existing_path() {
    readlink -f -- "$1"
}

unpack_input() {
    local source=$1
    local destination=$2
    case "${source,,}" in
        *.gz|*.gzip|*.bgz|*.bgzf)
            gzip -cd -- "$source" > "$destination"
            ;;
        *)
            cp -- "$source" "$destination"
            ;;
    esac
}

is_gtf() {
    local annotation=$1
    awk -F '\t' '
        /^#gtf-version/ { found=1; exit }
        /^#/ || NF < 9 { next }
        {
            if ($9 ~ /(^|;)[[:space:]]*gene_id[[:space:]]+"/) found=1
            exit
        }
        END { exit(found ? 0 : 1) }
    ' "$annotation"
}

prepare_annotation() {
    local source=$1
    local raw=$2
    local output=$3
    local label=$4

    unpack_input "$source" "$raw"
    [[ -s "$raw" ]] || die "$label annotation is empty after decompression: $source"

    if is_gtf "$raw"; then
        local transcript_rows
        transcript_rows="${raw}.transcript_rows.gtf"
        awk -F '\t' 'BEGIN { OFS="\t" }
            /^#/ { print; next }
            NF < 9 { next }
            $7 == "?" { next }
            {
                feature=tolower($3)
                if (feature != "gene" && feature != "transcript" &&
                    feature != "mrna" && feature != "lnc_rna" &&
                    feature != "primary_transcript") print
            }
        ' "$raw" > "$transcript_rows"
        [[ -s "$transcript_rows" ]] || die "$label GTF has no child features"
        echo "Preparing $label annotation: GTF -> GFF3" >&2
        gffread -F "$transcript_rows" -o "$output"
    else
        echo "Preparing $label annotation: GFF/GFF3" >&2
        cp -- "$raw" "$output"
    fi

    [[ -s "$output" ]] || die "failed to prepare $label annotation: $source"
}

REF=""
QRY=""
GENOME=""
OUTPUT_DIR="."

while (($# > 0)); do
    case "$1" in
        -r|--reference)
            (($# >= 2)) || die "$1 requires a file"
            REF=$2
            shift 2
            ;;
        -q|--query)
            (($# >= 2)) || die "$1 requires a file"
            QRY=$2
            shift 2
            ;;
        -g|--genome)
            (($# >= 2)) || die "$1 requires a file"
            GENOME=$2
            shift 2
            ;;
        -o|--output-dir)
            (($# >= 2)) || die "$1 requires a directory"
            OUTPUT_DIR=$2
            shift 2
            ;;
        -h|--help|-u|--usage)
            usage
            exit 0
            ;;
        *)
            die "unknown option: $1"
            ;;
    esac
done

[[ -n "$REF" ]] || die "--reference is required"
[[ -n "$QRY" ]] || die "--query is required"
[[ -n "$GENOME" ]] || die "--genome is required"
[[ -s "$REF" ]] || die "reference annotation is empty or missing: $REF"
[[ -s "$QRY" ]] || die "query annotation is empty or missing: $QRY"
[[ -s "$GENOME" ]] || die "genome FASTA is empty or missing: $GENOME"

for command_name in awk cat cp gffread gzip mktemp python readlink sort trmap uniq wc; do
    require_command "$command_name"
done

# Resolve helper modules from this checkout without changing caller-relative paths.
SCRIPT_DIR=$(dirname -- "$(readlink -f -- "${BASH_SOURCE[0]}")")
PROJECT_ROOT=$(dirname -- "$SCRIPT_DIR")
export PYTHONPATH="$PROJECT_ROOT${PYTHONPATH:+:$PYTHONPATH}"

REF=$(absolute_existing_path "$REF")
QRY=$(absolute_existing_path "$QRY")
GENOME=$(absolute_existing_path "$GENOME")
mkdir -p -- "$OUTPUT_DIR"
OUTPUT_DIR=$(readlink -f -- "$OUTPUT_DIR")

TMP_PARENT=${TMPDIR:-$OUTPUT_DIR}
mkdir -p -- "$TMP_PARENT"
WORK_DIR=$(mktemp -d "$TMP_PARENT/evaluate_gffcompare.XXXXXX")
cleanup() {
    rm -rf -- "$WORK_DIR"
}
trap cleanup EXIT

REF_RAW="$WORK_DIR/reference.input"
QRY_RAW="$WORK_DIR/query.input"
GENOME_FASTA="$WORK_DIR/genome.fasta"
REF_GFF="$WORK_DIR/reference.gff3"
QRY_GFF="$WORK_DIR/query.gff3"

prepare_annotation "$REF" "$REF_RAW" "$REF_GFF" "reference"
prepare_annotation "$QRY" "$QRY_RAW" "$QRY_GFF" "query"
echo "Preparing genome: FASTA -> uncompressed FASTA" >&2
unpack_input "$GENOME" "$GENOME_FASTA"
[[ -s "$GENOME_FASTA" ]] || die "genome FASTA is empty after decompression: $GENOME"

REFL=$(basename -- "$REF")
QRYL=$(basename -- "$QRY")
REFL=${REFL%.gz}
REFL=${REFL%.gzip}
QRYL=${QRYL%.gz}
QRYL=${QRYL%.gzip}

QRY_FIX="$OUTPUT_DIR/${QRYL}.fix"
REF_FILTERED="$OUTPUT_DIR/${REFL}.gene_transcript_lncRNA.gff"
REF_TABLE="$OUTPUT_DIR/${REFL}.locus_gene_transcript"
QRY_TABLE="$OUTPUT_DIR/${QRYL}.gene_transcript"
REF_CDS="$OUTPUT_DIR/${REFL}.gene_transcript_lncRNA.CDSasEXONS.gff"
QRY_CDS="$OUTPUT_DIR/${QRYL}.fix.CDSasEXONS.gff"
MATCHED_TRANSCRIPT="$OUTPUT_DIR/${REFL}.matched_locus_gene_transcript"
MATCHED_CDS="$OUTPUT_DIR/${REFL}.matched_locus_gene_CDS"
MATCHED_QRY="$OUTPUT_DIR/${QRYL}.matched_locus_transcriptORCDS"
REF_IDS="$WORK_DIR/reference.ids"
REF_EXACT_CDS_IDS="$WORK_DIR/reference.exact_cds.ids"
QRY_EXACT_CDS_IDS="$WORK_DIR/query.exact_cds.ids"

# Compute query loci.
gffread -M --cluster-only -F --keep-genes "$QRY_GFF" > "$QRY_FIX"

# Select protein-coding and lncRNA reference transcripts, excluding the same
# pseudogene and RefSeq exception classes used by the canonical evaluator.
awk -F '\t' '
    function attr(text, key, fields, n, i, item, prefix) {
        n=split(text, fields, ";")
        prefix=key "="
        for (i=1; i<=n; i++) {
            item=fields[i]
            sub(/^[[:space:]]+/, "", item)
            if (index(item, prefix)==1) return substr(item, length(prefix)+1)
        }
        return ""
    }
    /^#/ || NF < 9 { next }
    $3=="lnc_RNA" || $3=="mRNA" || $3=="transcript" || $3=="primary_transcript" {
        if ($9 ~ /pseudo=true|exception=dicistronic gene|exception=trans-splicing|exception=RNA editing/) next
        id=attr($9, "ID")
        if (id != "") print id
    }
' "$REF_GFF" > "$REF_IDS"
[[ -s "$REF_IDS" ]] || die "no reference transcripts were found after format normalization"

awk -F '\t' '$7 != "?" { print }' "$REF_GFF" |
    gffread --cluster-only -F -J -g "$GENOME_FASTA" --ids "$REF_IDS" - > "$REF_FILTERED"
[[ -s "$REF_FILTERED" ]] || die "no valid reference transcripts remained after gffread filtering"

# Produce reference locus/gene/transcript and query gene/transcript tables.
awk -F '\t' '
    function attr(text, key, fields, n, i, item, prefix) {
        n=split(text, fields, ";")
        prefix=key "="
        for (i=1; i<=n; i++) {
            item=fields[i]
            sub(/^[[:space:]]+/, "", item)
            if (index(item, prefix)==1) return substr(item, length(prefix)+1)
        }
        return ""
    }
    /^#/ || NF < 9 { next }
    $3=="locus" { locus=attr($9, "ID"); next }
    $3=="lnc_RNA" || $3=="mRNA" || $3=="transcript" || $3=="primary_transcript" {
        tid=attr($9, "ID")
        gid=attr($9, "Parent")
        if (gid=="") gid=attr($9, "geneID")
        if (gid=="") gid=locus
        if (locus!="" && gid!="" && tid!="") print locus, gid, tid
    }
' "$REF_FILTERED" > "$REF_TABLE"

awk -F '\t' '
    function attr(text, key, fields, n, i, item, prefix) {
        n=split(text, fields, ";")
        prefix=key "="
        for (i=1; i<=n; i++) {
            item=fields[i]
            sub(/^[[:space:]]+/, "", item)
            if (index(item, prefix)==1) return substr(item, length(prefix)+1)
        }
        return ""
    }
    /^#/ || NF < 9 { next }
    $3=="gene" { gene=attr($9, "ID"); next }
    $3=="locus" { locus=attr($9, "ID"); next }
    $3=="lnc_RNA" || $3=="mRNA" || $3=="transcript" || $3=="primary_transcript" {
        tid=attr($9, "ID")
        gid=attr($9, "Parent")
        if (gid=="") gid=attr($9, "geneID")
        if (gid=="") gid=gene
        if (gid=="") gid=locus
        if (gid!="" && tid!="") print gid, tid
    }
' "$QRY_FIX" > "$QRY_TABLE"

[[ -s "$REF_TABLE" ]] || die "reference locus/gene/transcript table is empty"
[[ -s "$QRY_TABLE" ]] || die "query gene/transcript table is empty"

# Keep each full transcript model as a separate transcript-metric entry.
# Transcripts with identical CDS coordinates but different UTRs must remain
# distinct here; CDS metrics are deduplicated separately below.

# Select one representative for each exact seqid/strand/CDS-coordinate
# signature. Do not use gffread -M here: it also merges contained models with
# the same intron chain even when their terminal CDS coordinates differ.
python -m oriongeno.evidence_tools.evidence_inline exact-cds-representative-ids \
    < "$REF_FILTERED" > "$REF_EXACT_CDS_IDS"
python -m oriongeno.evidence_tools.evidence_inline exact-cds-representative-ids \
    < "$QRY_FIX" > "$QRY_EXACT_CDS_IDS"
[[ -s "$REF_EXACT_CDS_IDS" ]] || die "reference has no CDS models"
[[ -s "$QRY_EXACT_CDS_IDS" ]] || die "query has no CDS models"

# Produce exact-deduplicated CDS-only annotations by treating CDS intervals as
# exons. --cluster-only computes loci without performing another deduplication.
gffread -C --ids "$REF_EXACT_CDS_IDS" "$REF_FILTERED" |
    python -m oriongeno.evidence_tools.evidence_inline cds-as-exons |
    gffread --cluster-only > "$REF_CDS"

gffread -C --ids "$QRY_EXACT_CDS_IDS" "$QRY_FIX" |
    python -m oriongeno.evidence_tools.evidence_inline cds-as-exons |
    gffread --cluster-only > "$QRY_CDS"

# Match complete intron chains while allowing different terminal exon lengths.
# Single-exon transcripts use the default overlap criteria; CDS remains strict.
trmap -c '=' "$REF_FILTERED" "$QRY_FIX" |
    python -m oriongeno.evidence_tools.evidence_inline \
        matched-reference "$REF_TABLE" \
    > "$MATCHED_TRANSCRIPT"

trmap -c '=' --strict-match "$REF_CDS" "$QRY_CDS" |
    python -m oriongeno.evidence_tools.evidence_inline \
        matched-reference "$REF_TABLE" \
    > "$MATCHED_CDS"

cat "$MATCHED_TRANSCRIPT" "$MATCHED_CDS" |
    python -m oriongeno.evidence_tools.evidence_inline \
        matched-query "$QRY_TABLE" \
    > "$MATCHED_QRY"

# Compute counts.
N_REF_TRANSCRIPTS=$(awk '{print $3}' "$REF_TABLE" | sort -u | wc -l)
N_REF_GENES=$(awk '{print $2}' "$REF_TABLE" | sort -u | wc -l)
N_MATCHING_REF_TRANSCRIPTS=$(awk '{print $3}' "$MATCHED_TRANSCRIPT" | sort -u | wc -l)
N_MATCHING_REF_CDS=$(awk '{print $3}' "$MATCHED_CDS" | sort -u | wc -l)
N_MATCHING_REF_GENES=$(cat "$MATCHED_TRANSCRIPT" "$MATCHED_CDS" | awk '{print $2}' | sort -u | wc -l)
N_REF_CDS=$(awk -F '\t' '$3=="transcript" || $3=="mRNA" || $3=="lnc_RNA" || $3=="primary_transcript"' "$REF_CDS" | wc -l)
N_QRY_TRANSCRIPTS=$(awk '{print $2}' "$QRY_TABLE" | sort -u | wc -l)
N_QRY_LOCI=$(awk '{print $1}' "$QRY_TABLE" | sort -u | wc -l)
N_MATCHING_QRY_LOCI=$(awk '{print $1}' "$MATCHED_QRY" | sort -u | wc -l)
N_MATCHING_QRY_TRANSCRIPTS=$(awk '{print $4}' "$MATCHED_TRANSCRIPT" | sort -u | wc -l)
N_MATCHING_QRY_CDS=$(awk '{print $4}' "$MATCHED_CDS" | sort -u | wc -l)
N_QRY_CDS=$(awk -F '\t' '$3=="transcript" || $3=="mRNA" || $3=="lnc_RNA"' "$QRY_CDS" | wc -l)

# Print sensitivity, precision, and F1 with the original one-decimal convention.
awk 'BEGIN {
    print "Transcript/CDS and gene evaluations:"
    print "Reference Transcripts: '"$N_REF_TRANSCRIPTS"' Reference genes: '"$N_REF_GENES"'"
    tsn=pct('"$N_MATCHING_REF_TRANSCRIPTS"','"$N_REF_TRANSCRIPTS"')
    tpr=pct('"$N_MATCHING_QRY_TRANSCRIPTS"','"$N_QRY_TRANSCRIPTS"')
    csn=pct('"$N_MATCHING_REF_CDS"','"$N_REF_CDS"')
    cpr=pct('"$N_MATCHING_QRY_CDS"','"$N_QRY_CDS"')
    gsn=pct('"$N_MATCHING_REF_GENES"','"$N_REF_GENES"')
    gpr=pct('"$N_MATCHING_QRY_LOCI"','"$N_QRY_LOCI"')
    print "Correct transcripts: '"$N_MATCHING_QRY_TRANSCRIPTS"' Matched reference transcripts: '"$N_MATCHING_REF_TRANSCRIPTS"' Total query transcripts: '"$N_QRY_TRANSCRIPTS"'"
    print "Correct CDS: '"$N_MATCHING_QRY_CDS"' Matched Reference CDS: '"$N_MATCHING_REF_CDS"' Total unique query CDS: '"$N_QRY_CDS"' Total unique reference CDS: '"$N_REF_CDS"'"
    print "Correct gene loci: '"$N_MATCHING_QRY_LOCI"' Total query gene loci: '"$N_QRY_LOCI"'"
    print "Transcript Sensitivity: " tsn " Precision: " tpr " F1: " f1(tsn,tpr)
    print "CDS Sensitivity: " csn " Precision: " cpr " F1: " f1(csn,cpr)
    print "Gene Sensitivity: " gsn " Precision: " gpr " F1: " f1(gsn,gpr)
}
function pct(n,d) { return d ? int(n/d*1000+0.5)/10 : 0 }
function f1(sn,pr) { return (sn+pr) ? int(2*sn*pr/(sn+pr)*10+0.5)/10 : 0 }
'
