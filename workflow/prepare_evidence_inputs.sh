#!/usr/bin/env bash
set -euo pipefail

if [[ "$#" -ne 1 ]]; then
  echo "Usage: $0 TEST_DATA_DIR" >&2
  exit 2
fi

test_dir="$(cd "$1" && pwd)"
reads_dir="$test_dir/rna_short_reads"
proteins_dir="$test_dir/protein_closest_relatives"
rnaseq_list="$test_dir/oriongeno_evidence_rnaseq.list"
proteins_fasta="$test_dir/protein_closest_relatives.faa"

if [[ ! -d "$reads_dir" ]]; then
  echo "RNA-seq directory not found: $reads_dir" >&2
  exit 2
fi
if [[ ! -d "$proteins_dir" ]]; then
  echo "Protein directory not found: $proteins_dir" >&2
  exit 2
fi

rnaseq_tmp="${rnaseq_list}.tmp"
proteins_tmp="${proteins_fasta}.tmp"
trap 'rm -f "$rnaseq_tmp" "$proteins_tmp"' EXIT
: > "$rnaseq_tmp"

pair_count=0
shopt -s nullglob
for read1 in "$reads_dir"/*_1.fastq.gz; do
  read2="${read1%_1.fastq.gz}_2.fastq.gz"
  if [[ ! -f "$read2" ]]; then
    echo "Missing paired read for $read1: $read2" >&2
    exit 2
  fi
  printf '%s %s fastq\n' "$read1" "$read2" >> "$rnaseq_tmp"
  pair_count=$((pair_count + 1))
done

if [[ "$pair_count" -eq 0 ]]; then
  echo "No *_1.fastq.gz files found in $reads_dir" >&2
  exit 2
fi

protein_files=()
while IFS= read -r -d '' protein_file; do
  protein_files+=("$protein_file")
done < <(
  find "$proteins_dir" -type f \( -name '*.faa' -o -name '*.faa.gz' \) -print0 |
    sort -z
)

if [[ "${#protein_files[@]}" -eq 0 ]]; then
  echo "No .faa or .faa.gz files found under $proteins_dir" >&2
  exit 2
fi

: > "$proteins_tmp"
for protein_file in "${protein_files[@]}"; do
  if [[ "$protein_file" == *.faa.gz ]]; then
    gzip -cd -- "$protein_file" >> "$proteins_tmp"
  else
    cat -- "$protein_file" >> "$proteins_tmp"
  fi
  printf '\n' >> "$proteins_tmp"
done

if ! grep -q '^>' "$proteins_tmp"; then
  echo "Merged protein FASTA contains no sequence headers." >&2
  exit 2
fi

mv "$rnaseq_tmp" "$rnaseq_list"
mv "$proteins_tmp" "$proteins_fasta"
trap - EXIT

echo "Wrote $pair_count RNA-seq pairs to $rnaseq_list"
echo "Merged ${#protein_files[@]} protein FASTA files into $proteins_fasta"
