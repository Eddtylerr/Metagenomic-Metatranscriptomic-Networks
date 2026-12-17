#!/usr/bin/env bash
#SBATCH --job-name=ags_vmag_catalog
#SBATCH --partition=cm4_inter
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --time=02:00:00
#SBATCH --output=logs/ags_vmag_catalog_%j.out
#SBATCH --error=logs/ags_vmag_catalog_%j.err

set -euo pipefail

DATA_ROOT="${DATA_ROOT:-$PWD}"
CONDA_ENV_NAME="${CONDA_ENV_NAME:-microcystis-cooccurrence}"
INPUT_FASTA="${VMAG_FASTA:-$DATA_ROOT/results/ares_genome/virus-b-finish/01_inputs/high_confidence_vMAGs.fna}"
VMAG_METADATA="${VMAG_METADATA:-$DATA_ROOT/results/ares_genome/viral/filtered/recovered_vMAG_taxonomy_with_checkv.tsv}"
OUT_ROOT="${VMAG_CATALOG_ROOT:-$DATA_ROOT/cluster_scripts/results/vmag_catalog_manuscript_v2}"
THREADS="${SLURM_CPUS_PER_TASK:-16}"

mkdir -p "$DATA_ROOT/logs" "$OUT_ROOT/blast_db"

if [[ -n "${CONDA_EXE:-}" ]]; then
  # shellcheck disable=SC1091
  source "$(dirname "$(dirname "$CONDA_EXE")")/etc/profile.d/conda.sh"
  conda activate "$CONDA_ENV_NAME"
fi

for tool in makeblastdb blastn seqkit; do
  command -v "$tool" >/dev/null 2>&1 || {
    echo "[ERROR] Missing required tool: $tool" >&2
    exit 1
  }
done

anicalc_cmd="$(command -v anicalc || command -v anicalc.py || true)"
aniclust_cmd="$(command -v aniclust || command -v aniclust.py || true)"
[[ -n "$anicalc_cmd" && -n "$aniclust_cmd" ]] || {
  echo "[ERROR] CheckV anicalc/aniclust utilities are required" >&2
  exit 1
}

if [[ -s "$OUT_ROOT/votu_representatives.fna" && -s "$OUT_ROOT/vmag_catalog_summary.tsv" ]]; then
  echo "[INFO] Completed vMAG catalog already exists; leaving it unchanged."
  cat "$OUT_ROOT/vmag_catalog_summary.tsv"
  exit 0
fi

python3 "$DATA_ROOT/cluster_scripts/ags_select_primary_vmags.py" \
  --input-fasta "$INPUT_FASTA" \
  --metadata "$VMAG_METADATA" \
  --output-fasta "$OUT_ROOT/quality_filtered_contamination_le10.fna" \
  --selection-table "$OUT_ROOT/vmag_primary_selection.tsv" \
  --max-contamination 10

makeblastdb \
  -in "$OUT_ROOT/quality_filtered_contamination_le10.fna" \
  -dbtype nucl \
  -out "$OUT_ROOT/blast_db/vmags"

blastn \
  -query "$OUT_ROOT/quality_filtered_contamination_le10.fna" \
  -db "$OUT_ROOT/blast_db/vmags" \
  -outfmt '6 std qlen slen' \
  -max_target_seqs 10000 \
  -num_threads "$THREADS" \
  -out "$OUT_ROOT/all_vs_all.blastn.tsv"

"$anicalc_cmd" \
  -i "$OUT_ROOT/all_vs_all.blastn.tsv" \
  -o "$OUT_ROOT/all_vs_all.ani.tsv"

"$aniclust_cmd" \
  --fna "$OUT_ROOT/quality_filtered_contamination_le10.fna" \
  --ani "$OUT_ROOT/all_vs_all.ani.tsv" \
  --out "$OUT_ROOT/votu_clusters.tsv" \
  --min_ani 95 \
  --min_tcov 85 \
  --min_qcov 0

cut -f1 "$OUT_ROOT/votu_clusters.tsv" | sort -u > "$OUT_ROOT/votu_representative_ids.txt"
seqkit grep \
  -f "$OUT_ROOT/votu_representative_ids.txt" \
  "$OUT_ROOT/quality_filtered_contamination_le10.fna" \
  -o "$OUT_ROOT/votu_representatives.fna"

{
  printf 'metric\tvalue\n'
  printf 'input_quality_filtered_vmags\t%s\n' "$(seqkit seq -n "$INPUT_FASTA" | wc -l)"
  printf 'primary_contamination_le10_vmags\t%s\n' "$(seqkit seq -n "$OUT_ROOT/quality_filtered_contamination_le10.fna" | wc -l)"
  printf 'votu_representatives_95ANI_85AF\t%s\n' "$(seqkit seq -n "$OUT_ROOT/votu_representatives.fna" | wc -l)"
  printf 'votu_ani_threshold\t95\n'
  printf 'votu_alignment_fraction_threshold\t85\n'
} > "$OUT_ROOT/vmag_catalog_summary.tsv"

cat "$OUT_ROOT/vmag_catalog_summary.tsv"
echo "[OK] $OUT_ROOT/votu_representatives.fna"
