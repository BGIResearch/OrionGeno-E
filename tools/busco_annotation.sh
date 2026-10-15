#!/usr/bin/env bash
# Run BUSCO on proteins translated from the longest CDS isoform per gene.

set -euo pipefail

QUERY=""
GENOME=""
LINEAGE=""
OUTDIR=""
THREADS="${THREADS:-32}"
RUNNAME=""

usage() {
    cat <<'EOF'
Usage: busco_annotation.sh [options]

Required:
  -q FILE   Annotation file (GFF3 or GTF, optionally .gz)
  -g FILE   Genome FASTA (optionally .gz)
  -b DIR    Downloaded BUSCO lineage directory
  -o DIR    Output directory

Optional:
  -c INT    CPU cores (default: 32 or $THREADS)
  -n NAME   Run label (default: annotation filename)
  -h        Show this help
EOF
}

die() {
    echo "Error: $*" >&2
    exit 1
}

while [[ $# -gt 0 ]]; do
    case "$1" in
        -q|-g|-b|-o|-c|-n)
            (($# >= 2)) || die "$1 requires a value"
            case "$1" in
                -q) QUERY=$2 ;;
                -g) GENOME=$2 ;;
                -b) LINEAGE=$2 ;;
                -o) OUTDIR=$2 ;;
                -c) THREADS=$2 ;;
                -n) RUNNAME=$2 ;;
            esac
            shift 2
            ;;
        -h|--help)
            usage
            exit 0
            ;;
        *)
            usage >&2
            die "unknown option: $1"
            ;;
    esac
done

[[ -n "$QUERY" ]] || die "-q (annotation) is required"
[[ -n "$GENOME" ]] || die "-g (genome) is required"
[[ -n "$LINEAGE" ]] || die "-b (lineage) is required"
[[ -n "$OUTDIR" ]] || die "-o (output directory) is required"
[[ "$THREADS" =~ ^[1-9][0-9]*$ ]] || die "-c must be a positive integer"

[[ -s "$QUERY" ]] || die "annotation file not found or empty: $QUERY"
[[ -s "$GENOME" ]] || die "genome FASTA not found or empty: $GENOME"
[[ -d "$LINEAGE" ]] || die "BUSCO lineage directory not found: $LINEAGE"

for command_name in awk basename busco find gffread grep gzip mktemp python3; do
    command -v "$command_name" >/dev/null 2>&1 ||
        die "required command not found in PATH: $command_name"
done

PROTEIN_DIR="${OUTDIR}/proteins"
BUSCO_DIR="${OUTDIR}/busco"
mkdir -p "$PROTEIN_DIR" "$BUSCO_DIR"

# Derive a run tag from the annotation filename
# (can be overridden with -n)
TAG=$(basename "$QUERY")
TAG="${TAG%.gz}"
TAG="${TAG%.gff3}"
TAG="${TAG%.gff}"
TAG="${TAG%.gtf}"
[[ -n "$RUNNAME" ]] && TAG="$RUNNAME"
[[ "$TAG" =~ ^[A-Za-z0-9._-]+$ ]] ||
    die "run label must contain only letters, numbers, dot, underscore, or hyphen"

LONGEST_IDS="${PROTEIN_DIR}/${TAG}.longest_ids.txt"
LONGEST_FAA="${PROTEIN_DIR}/${TAG}.longest_isoform.faa"

WORK_QUERY="$QUERY"
WORK_GENOME="$GENOME"
TMPDIR_LOCAL=$(mktemp -d)
trap 'rm -rf "$TMPDIR_LOCAL"' EXIT

if [[ "$QUERY" == *.gz ]]; then
    echo "Decompressing annotation..."
    WORK_QUERY="${TMPDIR_LOCAL}/annotation"
    gzip -cd "$QUERY" > "$WORK_QUERY"
fi
if [[ "$GENOME" == *.gz ]]; then
    echo "Decompressing genome..."
    WORK_GENOME="${TMPDIR_LOCAL}/genome.fna"
    gzip -cd "$GENOME" > "$WORK_GENOME"
fi

echo "--- Selecting longest CDS isoform per gene ---"
python3 - "$WORK_QUERY" "$LONGEST_IDS" << 'PYEOF'
import re
import sys
from collections import defaultdict

gff_path, out_ids = sys.argv[1], sys.argv[2]

def parse_attrs(raw):
    """Parse GFF3 (key=value) or GTF (key "value") attribute strings."""
    attrs = {}
    if "=" in raw:
        for part in raw.strip().split(";"):
            part = part.strip()
            if not part or "=" not in part:
                continue
            k, v = part.split("=", 1)
            attrs[k.strip()] = v.strip()
    else:
        for m in re.finditer(r'(\w+)\s+"([^"]+)"', raw):
            attrs[m.group(1)] = m.group(2)
    return attrs

tx_to_gene = {}
cds_len    = defaultdict(int)

with open(gff_path, encoding="utf-8") as fh:
    for line in fh:
        if line.startswith("#") or not line.strip():
            continue
        cols = line.rstrip("\n").split("\t")
        if len(cols) < 9:
            continue
        if cols[6] == "?":            # skip unknown-strand features
            continue
        feat  = cols[2]
        attrs = parse_attrs(cols[8])
        if feat in {"mRNA", "transcript"}:
            tx  = attrs.get("ID")          or attrs.get("transcript_id")
            gid = attrs.get("Parent")      or attrs.get("gene_id")
            if tx and gid:
                tx_to_gene[tx] = gid.split(",")[0]
        elif feat == "CDS":
            parent = attrs.get("Parent") or attrs.get("transcript_id")
            if not parent:
                continue
            gid = attrs.get("gene_id")
            length = int(cols[4]) - int(cols[3]) + 1
            for tx in parent.split(","):
                if tx:
                    if gid and tx not in tx_to_gene:
                        tx_to_gene[tx] = gid
                    cds_len[tx] += length

best = {}
for tx, gid in tx_to_gene.items():
    ln = cds_len.get(tx, 0)
    if ln <= 0:
        continue
    if gid not in best or ln > best[gid][0]:
        best[gid] = (ln, tx)

with open(out_ids, "w", encoding="utf-8") as out:
    for gid in sorted(best):
        out.write(best[gid][1] + "\n")

print(f"Wrote {len(best)} transcript IDs to {out_ids}")
PYEOF

if [[ ! -s "$LONGEST_IDS" ]]; then
    echo "Error: no CDS transcripts found in annotation. Check format."
    exit 1
fi

echo "--- Extracting protein sequences ---"
FILTERED_QUERY="${TMPDIR_LOCAL}/annotation.nostrand"
awk -F'\t' '$7 != "?"' "$WORK_QUERY" > "$FILTERED_QUERY"

gffread --ids "$LONGEST_IDS" \
        -g  "$WORK_GENOME"  \
        -y  "$LONGEST_FAA"  \
        "$FILTERED_QUERY"

SEQ_COUNT=$(grep -c '^>' "$LONGEST_FAA" 2>/dev/null || true)
SEQ_COUNT=${SEQ_COUNT:-0}
echo "Extracted ${SEQ_COUNT} protein sequences -> ${LONGEST_FAA}"
if [[ "$SEQ_COUNT" -eq 0 ]]; then
    echo "Error: protein FASTA is empty."
    exit 1
fi

echo "--- Running BUSCO ---"
busco -i  "$LONGEST_FAA" \
      -m  protein        \
      -c  "$THREADS"     \
      -l  "$LINEAGE"     \
      -o  "$TAG"         \
      --out_path "$BUSCO_DIR" \
      --offline \
      -f

SUMMARY=$(find "${BUSCO_DIR}/${TAG}" -maxdepth 2 -name 'short_summary*.txt' -print -quit 2>/dev/null || true)
if [[ -n "$SUMMARY" ]]; then
    echo ""
    echo "--- BUSCO summary ---"
    cat "$SUMMARY"
fi

echo ""
echo "Done. Results in: ${OUTDIR}"
