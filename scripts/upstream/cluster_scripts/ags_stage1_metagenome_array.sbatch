#!/bin/bash
#SBATCH --job-name=ags_mg_stage1
#SBATCH --partition=cm4_inter
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=120G
#SBATCH --time=08:00:00
#SBATCH --output=logs/ags_mg_stage1_%A_%a.out
#SBATCH --error=logs/ags_mg_stage1_%A_%a.err

set -euo pipefail

DATA_ROOT="${DATA_ROOT:-$PWD}"
SCRIPT_DIR="${SCRIPT_DIR:-$DATA_ROOT/cluster_scripts}"
THREADS="${SLURM_CPUS_PER_TASK:-8}"
MIN_CONTIG_LEN="${MIN_CONTIG_LEN:-1000}"

mkdir -p "$DATA_ROOT/logs"

if [[ -n "${CONDA_ENV_NAME:-}" ]]; then
  if command -v conda >/dev/null 2>&1; then
    # shellcheck disable=SC1091
    source "$(conda info --base)/etc/profile.d/conda.sh"
    conda activate "$CONDA_ENV_NAME"
  fi
fi

for tool in megahit prodigal bowtie2 bowtie2-build samtools; do
  command -v "$tool" >/dev/null 2>&1 || { echo "[ERROR] Missing tool: $tool" >&2; exit 1; }
done

if [[ ! -s "$DATA_ROOT/metadata/ags_samples.tsv" ]]; then
  export DATA_ROOT
  bash "$SCRIPT_DIR/ags_make_manifests.sh"
fi

mapfile -t samples < <(awk -F '\t' 'NR==FNR && NR>1 && $5=="yes"{keep[$3]=1; next} NR>1 && $2=="metagenome" && ($1 in keep){print $1}' \
  "$DATA_ROOT/metadata/ags_paired_conditions.tsv" \
  "$DATA_ROOT/metadata/ags_samples.tsv")

idx="${SLURM_ARRAY_TASK_ID:-1}"
sample="${samples[$((idx - 1))]:-}"
if [[ -z "$sample" ]]; then
  echo "[ERROR] No sample for array task $idx" >&2
  exit 1
fi

line="$(awk -F '\t' -v s="$sample" 'NR>1 && $1==s{print; exit}' "$DATA_ROOT/metadata/ags_samples.tsv")"
r1="$(printf '%s\n' "$line" | awk -F '\t' '{print $6}')"
r2="$(printf '%s\n' "$line" | awk -F '\t' '{print $7}')"

assembly_dir="$DATA_ROOT/results/assembly/$sample"
contigs="$assembly_dir/final.contigs.fa"
gene_dir="$DATA_ROOT/results/genes"
index_dir="$DATA_ROOT/results/genes_index"
mapping_dir="$DATA_ROOT/results/mapping/metagenome"
faa="$gene_dir/${sample}.faa"
ffn="$gene_dir/${sample}.ffn"
gff="$gene_dir/${sample}.gff"
idx_prefix="$index_dir/$sample"
bam="$mapping_dir/${sample}.sorted.bam"
idxstats="$mapping_dir/${sample}.idxstats.tsv"

mkdir -p "$gene_dir" "$index_dir" "$mapping_dir"

echo "[INFO] Stage 1 metagenome sample: $sample"
echo "[INFO] r1=$r1"
echo "[INFO] r2=$r2"
df -h "$DATA_ROOT" || true

if [[ ! -s "$contigs" ]]; then
  if [[ -d "$assembly_dir" ]]; then
    mv "$assembly_dir" "${assembly_dir}.incomplete.$(date +%Y%m%d%H%M%S)"
  fi
  megahit -1 "$r1" -2 "$r2" --min-contig-len "$MIN_CONTIG_LEN" -t "$THREADS" -o "$assembly_dir"
else
  echo "[INFO] Assembly exists: $contigs"
fi

if [[ ! -s "$faa" || ! -s "$ffn" ]]; then
  prodigal -i "$contigs" -a "$faa" -d "$ffn" -o "$gff" -p meta
else
  echo "[INFO] Gene files exist: $faa $ffn"
fi

if [[ ! -s "${idx_prefix}.1.bt2" && ! -s "${idx_prefix}.1.bt2l" ]]; then
  bowtie2-build "$ffn" "$idx_prefix"
else
  echo "[INFO] Bowtie2 index exists: $idx_prefix"
fi

if [[ ! -s "$idxstats" ]]; then
  bowtie2 -x "$idx_prefix" -1 "$r1" -2 "$r2" -p "$THREADS" \
    | samtools sort -@ "$THREADS" -o "$bam" -
  samtools index "$bam"
  samtools idxstats "$bam" > "$idxstats"
else
  echo "[INFO] DNA idxstats exists: $idxstats"
fi

echo "[INFO] Stage 1 completed: $sample"
