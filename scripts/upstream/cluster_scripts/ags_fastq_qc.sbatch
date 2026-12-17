#!/bin/bash
#SBATCH --job-name=ags_fastq_qc
#SBATCH --partition=cm4_inter
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=120G
#SBATCH --time=08:00:00
#SBATCH --output=logs/ags_fastq_qc_%j.out
#SBATCH --error=logs/ags_fastq_qc_%j.err

set -euo pipefail

# Usage on the cluster:
#   cd /path/to/Activated_sludge
#   export DATA_ROOT="$PWD"
#   sbatch cluster_scripts/ags_fastq_qc.sbatch
#
# DATA_ROOT must contain:
#   Metagenomics/
#   Metatranscriptomics/
#
# Optional:
#   export CONDA_ENV_NAME=microcystis-cooccurrence
#   export MODULES_TO_LOAD="miniforge3"

DATA_ROOT="${DATA_ROOT:-$PWD}"
SCRIPT_DIR="${SCRIPT_DIR:-$DATA_ROOT/cluster_scripts}"
OUTDIR="${OUTDIR:-$DATA_ROOT/results/fastq_qc}"
MANIFEST_DIR="${MANIFEST_DIR:-$DATA_ROOT/metadata}"
THREADS="${SLURM_CPUS_PER_TASK:-8}"

mkdir -p "$OUTDIR" "$MANIFEST_DIR" logs

echo "[INFO] Job: ${SLURM_JOB_ID:-manual}"
echo "[INFO] DATA_ROOT=$DATA_ROOT"
echo "[INFO] OUTDIR=$OUTDIR"
echo "[INFO] THREADS=$THREADS"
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
  else
    echo "[ERROR] CONDA_ENV_NAME was set but conda is not available." >&2
    exit 1
  fi
fi

export DATA_ROOT
export OUTDIR="$MANIFEST_DIR"
bash "$SCRIPT_DIR/ags_make_manifests.sh"

MANIFEST="$MANIFEST_DIR/ags_samples.tsv"
QC_DIR="$OUTDIR"
mkdir -p "$QC_DIR"/{fastp,fastqc,multiqc,stats}

count_reads_gz() {
  local fq="$1"
  local lines
  lines="$(gzip -cd "$fq" | wc -l | tr -d ' ')"
  echo $(( lines / 4 ))
}

echo -e "sample_id\tassay\tcondition\treplicate\tlayout\tread1_count\tread2_count\tsingle_count" > "$QC_DIR/stats/read_counts.tsv"

tail -n +2 "$MANIFEST" | while IFS= read -r manifest_line; do
  sample="$(printf '%s\n' "$manifest_line" | awk -F '\t' '{print $1}')"
  assay="$(printf '%s\n' "$manifest_line" | awk -F '\t' '{print $2}')"
  condition="$(printf '%s\n' "$manifest_line" | awk -F '\t' '{print $3}')"
  replicate="$(printf '%s\n' "$manifest_line" | awk -F '\t' '{print $4}')"
  layout="$(printf '%s\n' "$manifest_line" | awk -F '\t' '{print $5}')"
  r1="$(printf '%s\n' "$manifest_line" | awk -F '\t' '{print $6}')"
  r2="$(printf '%s\n' "$manifest_line" | awk -F '\t' '{print $7}')"
  single="$(printf '%s\n' "$manifest_line" | awk -F '\t' '{print $8}')"
  note="$(printf '%s\n' "$manifest_line" | awk -F '\t' '{print $9}')"

  echo "[INFO] Processing $sample ($assay, $condition, $replicate, $layout)"

  if [[ "$layout" == "paired" ]]; then
    r1_count="$(count_reads_gz "$r1")"
    r2_count="$(count_reads_gz "$r2")"
    echo -e "$sample\t$assay\t$condition\t$replicate\t$layout\t$r1_count\t$r2_count\t" >> "$QC_DIR/stats/read_counts.tsv"

    if command -v fastp >/dev/null 2>&1; then
      mkdir -p "$QC_DIR/fastp/$assay"
      fastp \
        --in1 "$r1" \
        --in2 "$r2" \
        --out1 "$QC_DIR/fastp/$assay/${sample}_R1.fastq.gz" \
        --out2 "$QC_DIR/fastp/$assay/${sample}_R2.fastq.gz" \
        --thread "$THREADS" \
        --html "$QC_DIR/fastp/$assay/${sample}.fastp.html" \
        --json "$QC_DIR/fastp/$assay/${sample}.fastp.json"
    else
      echo "[WARN] fastp not found; skipping trimming for $sample"
    fi

    if command -v fastqc >/dev/null 2>&1; then
      mkdir -p "$QC_DIR/fastqc/$assay"
      fastqc -t "$THREADS" -o "$QC_DIR/fastqc/$assay" "$r1" "$r2"
    else
      echo "[WARN] fastqc not found; skipping FastQC for $sample"
    fi

  else
    single_count="$(count_reads_gz "$single")"
    echo -e "$sample\t$assay\t$condition\t$replicate\t$layout\t\t\t$single_count" >> "$QC_DIR/stats/read_counts.tsv"

    # This branch is intended for the ONT/single metagenome. We do not run fastp by default.
    if command -v fastqc >/dev/null 2>&1; then
      mkdir -p "$QC_DIR/fastqc/$assay"
      fastqc -t "$THREADS" -o "$QC_DIR/fastqc/$assay" "$single"
    else
      echo "[WARN] fastqc not found; skipping FastQC for $sample"
    fi
  fi
done

if command -v multiqc >/dev/null 2>&1; then
  multiqc "$QC_DIR" -o "$QC_DIR/multiqc"
else
  echo "[WARN] multiqc not found; skipping MultiQC."
fi

echo "[INFO] Completed FASTQ QC/statistics."
echo "[INFO] Manifest: $MANIFEST"
echo "[INFO] Read counts: $QC_DIR/stats/read_counts.tsv"
