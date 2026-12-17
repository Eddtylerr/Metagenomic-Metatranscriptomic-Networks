#!/usr/bin/env bash
set -euo pipefail

DATA_ROOT="${DATA_ROOT:-$PWD}"
RESULT_ROOT="$DATA_ROOT/results/markers/kofamscan/chunk_results"
FINAL_ROOT="$DATA_ROOT/results/markers/kofamscan"

mkdir -p "$FINAL_ROOT"

awk -F '\t' 'NR>1 && $5=="yes"{print $3}' "$DATA_ROOT/metadata/ags_paired_conditions.tsv" |
while IFS= read -r sample; do
  sample_dir="$RESULT_ROOT/$sample"
  if [[ ! -d "$sample_dir" ]]; then
    echo "[ERROR] Missing chunk result dir for $sample: $sample_dir" >&2
    exit 1
  fi

  expected="$(find "$DATA_ROOT/results/markers/kofamscan/chunks/$sample" -name '*.faa' | wc -l | tr -d ' ')"
  observed="$(find "$sample_dir" -name '*.detail.tsv' | wc -l | tr -d ' ')"
  echo "[INFO] $sample chunks: $observed/$expected"
  if [[ "$expected" != "$observed" ]]; then
    echo "[ERROR] Incomplete chunks for $sample" >&2
    exit 1
  fi

  cat "$sample_dir"/*.detail.tsv > "$FINAL_ROOT/${sample}.detail.tsv"
done

Rscript "$DATA_ROOT/cluster_scripts/ags_summarize_marker_inputs.R" \
  --data-root="$DATA_ROOT" \
  --catalog="$DATA_ROOT/resources/environmental_marker_ko_catalog.tsv" \
  --out-dir="$DATA_ROOT/results/network_inputs"

echo "[INFO] Marker matrices:"
ls -lh "$DATA_ROOT/results/network_inputs/marker_dna_abundance.tsv" "$DATA_ROOT/results/network_inputs/marker_rna_expression.tsv"
