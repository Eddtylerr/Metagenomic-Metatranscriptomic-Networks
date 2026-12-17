#!/bin/bash
#SBATCH --job-name=ags_taxa
#SBATCH --partition=cm4_inter
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=120G
#SBATCH --time=08:00:00
#SBATCH --output=logs/ags_taxa_%j.out
#SBATCH --error=logs/ags_taxa_%j.err

set -euo pipefail

DATA_ROOT="${DATA_ROOT:-$PWD}"
SCRIPT_DIR="${SCRIPT_DIR:-$DATA_ROOT/cluster_scripts}"
THREADS="${SLURM_CPUS_PER_TASK:-8}"
METAPHLAN_DB="${METAPHLAN_DB:-$DATA_ROOT/resources/metaphlan_db}"
TAXON_RANK="${TAXON_RANK:-g}"
PROFILE_DIR="$DATA_ROOT/results/taxonomy/metaphlan"
NETWORK_INPUT_DIR="$DATA_ROOT/results/network_inputs"

mkdir -p "$DATA_ROOT/logs" "$PROFILE_DIR" "$NETWORK_INPUT_DIR"

echo "[INFO] Job: ${SLURM_JOB_ID:-manual}"
echo "[INFO] DATA_ROOT=$DATA_ROOT"
echo "[INFO] METAPHLAN_DB=$METAPHLAN_DB"
echo "[INFO] TAXON_RANK=$TAXON_RANK"
df -h "$DATA_ROOT" || true

if [[ -n "${MODULES_TO_LOAD:-}" ]]; then
  module purge || true
  for module_name in ${MODULES_TO_LOAD}; do
    module load "$module_name"
  done
fi

if [[ -n "${CONDA_ENV_NAME:-}" ]]; then
  if command -v conda >/dev/null 2>&1; then
    # shellcheck disable=SC1091
    source "$(conda info --base)/etc/profile.d/conda.sh"
    conda activate "$CONDA_ENV_NAME"
  fi
fi

command -v metaphlan >/dev/null 2>&1 || { echo "[ERROR] metaphlan not found." >&2; exit 1; }
command -v Rscript >/dev/null 2>&1 || { echo "[ERROR] Rscript not found." >&2; exit 1; }

if [[ ! -s "$DATA_ROOT/metadata/ags_samples.tsv" ]]; then
  export DATA_ROOT
  bash "$SCRIPT_DIR/ags_make_manifests.sh"
fi

manifest="$DATA_ROOT/metadata/ags_samples.tsv"
pairs="$DATA_ROOT/metadata/ags_paired_conditions.tsv"

awk -F '\t' 'NR==FNR && NR>1 && $5=="yes"{keep[$3]=1; next} NR>1 && $2=="metagenome" && ($1 in keep){print}' "$pairs" "$manifest" |
while IFS= read -r line; do
  sample="$(printf '%s\n' "$line" | awk -F '\t' '{print $1}')"
  r1="$(printf '%s\n' "$line" | awk -F '\t' '{print $6}')"
  r2="$(printf '%s\n' "$line" | awk -F '\t' '{print $7}')"
  profile="$PROFILE_DIR/${sample}.profile.tsv"
  mapout="$PROFILE_DIR/${sample}.bowtie2.bz2"

  if [[ -s "$profile" ]]; then
    echo "[INFO] MetaPhlAn profile exists, skipping: $sample"
    continue
  fi

  echo "[INFO] Running MetaPhlAn: $sample"
  metaphlan "${r1},${r2}" \
    --input_type fastq \
    --db_dir "$METAPHLAN_DB" \
    --mapout "$mapout" \
    --nproc "$THREADS" \
    -o "$profile"
done

Rscript "$SCRIPT_DIR/ags_merge_metaphlan_taxa.R" \
  --data-root="$DATA_ROOT" \
  --profile-dir="$PROFILE_DIR" \
  --out-dir="$NETWORK_INPUT_DIR" \
  --rank="$TAXON_RANK"

echo "[INFO] Taxonomic matrix completed:"
echo "[INFO] $NETWORK_INPUT_DIR/taxa_abundance.tsv"
