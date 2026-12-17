#!/bin/bash
#SBATCH --job-name=ags_mt_stage2
#SBATCH --partition=cm4_inter
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=120G
#SBATCH --time=08:00:00
#SBATCH --output=logs/ags_mt_stage2_%A_%a.out
#SBATCH --error=logs/ags_mt_stage2_%A_%a.err

set -euo pipefail

DATA_ROOT="${DATA_ROOT:-$PWD}"
THREADS="${SLURM_CPUS_PER_TASK:-8}"

mkdir -p "$DATA_ROOT/logs"

if [[ -n "${CONDA_ENV_NAME:-}" ]]; then
  if command -v conda >/dev/null 2>&1; then
    # shellcheck disable=SC1091
    source "$(conda info --base)/etc/profile.d/conda.sh"
    conda activate "$CONDA_ENV_NAME"
  fi
fi

for tool in bowtie2 samtools; do
  command -v "$tool" >/dev/null 2>&1 || { echo "[ERROR] Missing tool: $tool" >&2; exit 1; }
done

idx="${SLURM_ARRAY_TASK_ID:-1}"
line="$(awk -F '\t' -v i="$idx" 'NR>1 && $5=="yes"{n++; if(n==i){print; exit}}' "$DATA_ROOT/metadata/ags_paired_conditions.tsv")"
mg_sample="$(printf '%s\n' "$line" | awk -F '\t' '{print $3}')"
mt_sample="$(printf '%s\n' "$line" | awk -F '\t' '{print $4}')"
if [[ -z "$mg_sample" || -z "$mt_sample" ]]; then
  echo "[ERROR] No pair for array task $idx" >&2
  exit 1
fi

mt_line="$(awk -F '\t' -v s="$mt_sample" 'NR>1 && $1==s{print; exit}' "$DATA_ROOT/metadata/ags_samples.tsv")"
r1="$(printf '%s\n' "$mt_line" | awk -F '\t' '{print $6}')"
r2="$(printf '%s\n' "$mt_line" | awk -F '\t' '{print $7}')"

idx_prefix="$DATA_ROOT/results/genes_index/$mg_sample"
mapping_dir="$DATA_ROOT/results/mapping/metatranscriptome"
bam="$mapping_dir/${mt_sample}.sorted.bam"
idxstats="$mapping_dir/${mt_sample}.idxstats.tsv"

mkdir -p "$mapping_dir"

echo "[INFO] Stage 2 RNA mapping: $mt_sample -> $mg_sample"
df -h "$DATA_ROOT" || true

if [[ ! -s "${idx_prefix}.1.bt2" && ! -s "${idx_prefix}.1.bt2l" ]]; then
  echo "[ERROR] Missing Bowtie2 index for matched metagenome: $idx_prefix" >&2
  exit 1
fi

if [[ ! -s "$idxstats" ]]; then
  bowtie2 -x "$idx_prefix" -1 "$r1" -2 "$r2" -p "$THREADS" \
    | samtools sort -@ "$THREADS" -o "$bam" -
  samtools index "$bam"
  samtools idxstats "$bam" > "$idxstats"
else
  echo "[INFO] RNA idxstats exists: $idxstats"
fi

echo "[INFO] Stage 2 completed: $mt_sample"
