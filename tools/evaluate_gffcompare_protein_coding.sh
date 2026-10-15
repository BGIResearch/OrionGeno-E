#!/usr/bin/env bash
# Evaluate only protein-coding annotations by filtering both inputs before
# delegating all matching and metric calculations to evaluate_gffcompare.sh.

set -euo pipefail

export LC_ALL=C
export LANG=C

usage() {
    cat <<'EOF'
Usage: evaluate_gffcompare_protein_coding.sh [options]

Required options:
  -r, --reference FILE   Reference annotation (GTF, GFF, GFF3, optionally .gz)
  -q, --query FILE       Query annotation (GTF, GFF, GFF3, optionally .gz)
  -g, --genome FILE      Genome FASTA (FASTA/FNA, optionally .gz)

Optional:
  -o, --output-dir DIR   Directory for metrics and intermediate outputs
                         (default: current directory)
  -h, --help             Show this help message

A transcript is retained only when it has at least one CDS feature. Explicit
lncRNA, other non-protein-coding biotypes, and pseudogene annotations override
the CDS fallback and are excluded. If biotype attributes are absent, CDS
presence is used as the protein-coding criterion. Features whose strand is
"?" are excluded from a temporary evaluation copy; input files are unchanged.
Transcript matching allows different terminal exon lengths with an identical
intron chain; single-exon overlap and strict CDS matching use the base evaluator.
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

for command_name in awk cp gffread gzip mktemp python readlink wc; do
    require_command "$command_name"
done

REF=$(absolute_existing_path "$REF")
QRY=$(absolute_existing_path "$QRY")
GENOME=$(absolute_existing_path "$GENOME")
mkdir -p -- "$OUTPUT_DIR"
OUTPUT_DIR=$(readlink -f -- "$OUTPUT_DIR")

# Resolve helper modules from this checkout without changing caller-relative paths.
SCRIPT_DIR=$(dirname -- "$(readlink -f -- "${BASH_SOURCE[0]}")")
PROJECT_ROOT=$(dirname -- "$SCRIPT_DIR")
export PYTHONPATH="$PROJECT_ROOT${PYTHONPATH:+:$PYTHONPATH}"
BASE_EVALUATOR="$SCRIPT_DIR/evaluate_gffcompare.sh"
[[ -f "$BASE_EVALUATOR" ]] || die "base evaluator is missing: $BASE_EVALUATOR"

TMP_PARENT=${TMPDIR:-$OUTPUT_DIR}
mkdir -p -- "$TMP_PARENT"
WORK_DIR=$(mktemp -d "$TMP_PARENT/evaluate_protein_coding.XXXXXX")
cleanup() {
    rm -rf -- "$WORK_DIR"
}
trap cleanup EXIT

SUMMARY="$OUTPUT_DIR/protein_coding_filter_summary.tsv"
printf 'annotation\tinput\tselected_transcripts\n' > "$SUMMARY"

prepare_protein_coding_annotation() {
    local label=$1
    local source=$2
    local raw="$WORK_DIR/${label}.input"
    local known_strand="$WORK_DIR/${label}.known_strand"
    local ids="$WORK_DIR/${label}.protein_coding.ids"
    local output=$3
    local excluded_unknown_strand
    local selected

    unpack_input "$source" "$raw"
    [[ -s "$raw" ]] || die "$label annotation is empty after decompression: $source"

    # gffread rejects the GFF/GTF unknown-strand marker "?". Apply the same
    # rule as the base evaluator to a temporary copy before selecting IDs so
    # reference and query annotations are filtered symmetrically.
    awk -F '\t' '$7 != "?" { print }' "$raw" > "$known_strand"
    [[ -s "$known_strand" ]] || die "$label annotation has no known-strand features"
    excluded_unknown_strand=$(awk -F '\t' '$7 == "?" { count++ } END { print count + 0 }' "$raw")
    if ((excluded_unknown_strand > 0)); then
        echo "Excluded $excluded_unknown_strand unknown-strand (strand=?) $label feature lines from the evaluation copy" >&2
    fi

    python -m oriongeno.evidence_tools.evidence_inline protein-coding-transcript-ids \
        < "$known_strand" > "$ids"
    [[ -s "$ids" ]] || die "$label annotation has no protein-coding transcripts with CDS"

    local gffread_input="$known_strand"
    if is_gtf "$known_strand"; then
        # NCBI GTF gene rows commonly carry transcript_id ""; gffread
        # rejects those rows. Keep child features only, matching the base
        # evaluator's GTF normalization while leaving the source unchanged.
        gffread_input="$WORK_DIR/${label}.child_features.gtf"
        awk -F '\t' '
            BEGIN { OFS="\t" }
            /^#/ { print; next }
            NF < 9 { next }
            {
                feature=tolower($3)
                if (feature != "gene" && feature != "transcript" &&
                    feature != "mrna" && feature != "lnc_rna" &&
                    feature != "primary_transcript") print
            }
        ' "$known_strand" > "$gffread_input"
        [[ -s "$gffread_input" ]] || die "$label GTF has no child features"
    fi

    gffread -F -C --keep-genes --ids "$ids" "$gffread_input" -o "$output"
    [[ -s "$output" ]] || die "failed to prepare protein-coding $label annotation"

    selected=$(wc -l < "$ids")
    printf '%s\t%s\t%s\n' "$label" "$source" "$selected" >> "$SUMMARY"
    echo "Selected $selected protein-coding $label transcripts" >&2
}

REF_CODING="$WORK_DIR/reference.protein_coding.gff3"
QRY_CODING="$WORK_DIR/query.protein_coding.gff3"
# Direct calls preserve errexit so helper failures retain their original error.
prepare_protein_coding_annotation "reference" "$REF" "$REF_CODING"
prepare_protein_coding_annotation "query" "$QRY" "$QRY_CODING"

bash "$BASE_EVALUATOR" \
    --reference "$REF_CODING" \
    --query "$QRY_CODING" \
    --genome "$GENOME" \
    --output-dir "$OUTPUT_DIR"
