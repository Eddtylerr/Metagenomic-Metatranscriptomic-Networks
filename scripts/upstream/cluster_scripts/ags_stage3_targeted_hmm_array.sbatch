#!/bin/bash
#SBATCH --job-name=ags_hmm_stage3
#SBATCH --partition=cm4_inter
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --time=02:00:00
#SBATCH --output=logs/ags_hmm_stage3_%A_%a.out
#SBATCH --error=logs/ags_hmm_stage3_%A_%a.err

set -euo pipefail

DATA_ROOT="${DATA_ROOT:-$PWD}"
LAKE_RESOURCES="${LAKE_RESOURCES:-$DATA_ROOT/resources}"
KOFAM_PROFILES="${KOFAM_PROFILES:-$LAKE_RESOURCES/kofam/profiles}"
MARKER_CATALOG="${MARKER_CATALOG:-$LAKE_RESOURCES/environmental_marker_ko_catalog.tsv}"
TARGETED_HMM_EVALUE="${TARGETED_HMM_EVALUE:-1e-5}"
TASKS="$DATA_ROOT/metadata/ags_hmm_tasks.tsv"
KO_IDS="$DATA_ROOT/results/markers/kofam_marker_subset/marker_ko_ids.txt"

mkdir -p "$DATA_ROOT/logs" "$(dirname "$KO_IDS")"

if [[ -n "${CONDA_ENV_NAME:-}" ]]; then
  if command -v conda >/dev/null 2>&1; then
    # shellcheck disable=SC1091
    source "$(conda info --base)/etc/profile.d/conda.sh"
    conda activate "$CONDA_ENV_NAME"
  fi
fi

command -v hmmsearch >/dev/null 2>&1 || { echo "[ERROR] Missing tool: hmmsearch" >&2; exit 1; }

if [[ ! -s "$KO_IDS" ]]; then
  grep -oE 'K[0-9]{5}' "$MARKER_CATALOG" | sort -u > "$KO_IDS"
fi

idx="${SLURM_ARRAY_TASK_ID:-1}"
line="$(awk -F '\t' -v i="$idx" 'NR>1 && $1==i{print; exit}' "$TASKS")"
sample="$(printf '%s\n' "$line" | awk -F '\t' '{print $2}')"
chunk="$(printf '%s\n' "$line" | awk -F '\t' '{print $3}')"
result="$(printf '%s\n' "$line" | awk -F '\t' '{print $4}')"

if [[ -z "$sample" || -z "$chunk" || -z "$result" ]]; then
  echo "[ERROR] No HMM task for array task $idx" >&2
  exit 1
fi

if [[ -s "$result" ]]; then
  echo "[INFO] Result exists, skipping: $result"
  exit 0
fi

tmp_dir="$DATA_ROOT/results/markers/kofamscan/tmp/${sample}_$(basename "$chunk" .faa)"
tmp_result="${result}.tmp"
mkdir -p "$(dirname "$result")" "$tmp_dir"
rm -f "$tmp_result"
: > "$tmp_result"

echo "[INFO] HMM task $idx"
echo "[INFO] sample=$sample"
echo "[INFO] chunk=$chunk"
echo "[INFO] result=$result"
echo "[INFO] KO count=$(wc -l < "$KO_IDS")"

while IFS= read -r ko; do
  profile="$KOFAM_PROFILES/${ko}.hmm"
  [[ -s "$profile" ]] || continue
  tbl="$tmp_dir/${ko}.tblout"
  hmmsearch --noali --cpu 1 --tblout "$tbl" "$profile" "$chunk" >/dev/null
  awk -v ko="$ko" -v evalue="$TARGETED_HMM_EVALUE" '
    $0 !~ /^#/ && $5 <= evalue { print $1 "\t" ko "\t" $6 "\t" $5 }
  ' "$tbl" >> "$tmp_result"
done < "$KO_IDS"

mv "$tmp_result" "$result"
echo "[INFO] Completed HMM task $idx: $result"
