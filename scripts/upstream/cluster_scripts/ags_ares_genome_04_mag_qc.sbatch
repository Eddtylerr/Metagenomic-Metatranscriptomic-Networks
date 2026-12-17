#!/usr/bin/env bash
#SBATCH --job-name=ares_magqc
#SBATCH --partition=cm4_inter
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=24
#SBATCH --mem=180G
#SBATCH --time=08:00:00
#SBATCH --output=logs/ares_magqc_%A_%a.out
#SBATCH --error=logs/ares_magqc_%A_%a.err

set -euo pipefail
DATA_ROOT="${DATA_ROOT:-$PWD}"
SCRIPT_DIR="${SCRIPT_DIR:-$DATA_ROOT/cluster_scripts}"
# shellcheck source=/dev/null
source "$SCRIPT_DIR/ags_ares_genome_00_config.sh"

manifest="$(assembly_manifest)"
idx="${SLURM_ARRAY_TASK_ID:-1}"
line="$(awk -F '\t' -v i="$idx" 'NR>1 {n++; if(n==i){print; exit}}' "$manifest")"
if [[ -z "$line" ]]; then
  echo "[ERROR] No assembly for array task $idx" >&2
  exit 1
fi

assembly_id="$(awk -F '\t' '{print $1}' <<< "$line")"
bin_root="$ARES_ROOT/bins/$assembly_id"
qc_root="$ARES_ROOT/mag_qc/$assembly_id"
mkdir -p "$qc_root"/{bins,checkm2,gunc,gtdbtk,coverm}

collect_bins() {
  local copied=0
  if compgen -G "$bin_root/dastool/dastool_DASTool_bins/*.fa" >/dev/null; then
    find "$bin_root/dastool/dastool_DASTool_bins" -maxdepth 1 -name '*.fa' -type f | sort
    return 0
  fi
  find "$bin_root" -maxdepth 3 \( -name '*.fa' -o -name '*.fasta' -o -name '*.fna' \) -type f | sort | while read -r bin; do
    case "$bin" in
      *contigs_10k.fa|*final.contigs.fa) ;;
      *) printf '%s\n' "$bin"; copied=1 ;;
    esac
  done
}

mapfile -t bins < <(collect_bins)
if [[ "${#bins[@]}" -eq 0 ]]; then
  echo "[ERROR] No MAG bin FASTA files found for $assembly_id under $bin_root" >&2
  exit 1
fi

for bin in "${bins[@]}"; do
  base="$(basename "$bin")"
  cp -n "$bin" "$qc_root/bins/${assembly_id}__${base}"
done

if have checkm2 && [[ ! -s "$qc_root/checkm2/quality_report.tsv" ]]; then
  checkm2 predict --threads "$THREADS" --input "$qc_root/bins" --output-directory "$qc_root/checkm2"
else
  echo "[WARN] checkm2 not available or already complete; skipping CheckM2." >&2
fi

if have gunc && [[ ! -s "$qc_root/gunc/GUNC.progenomes_2.1.maxCSS_level.tsv" ]]; then
  gunc run --input_dir "$qc_root/bins" --out_dir "$qc_root/gunc" --threads "$THREADS" || true
else
  echo "[WARN] GUNC not available or already complete; skipping GUNC." >&2
fi

if have gtdbtk && [[ ! -s "$qc_root/gtdbtk/gtdbtk.bac120.summary.tsv" && ! -s "$qc_root/gtdbtk/gtdbtk.ar53.summary.tsv" ]]; then
  gtdbtk classify_wf --genome_dir "$qc_root/bins" --out_dir "$qc_root/gtdbtk" --cpus "$THREADS" --extension fa || true
else
  echo "[WARN] GTDB-Tk not available or already complete; skipping GTDB-Tk." >&2
fi

if have coverm && compgen -G "$ARES_ROOT/mapping/bam/$assembly_id/*.sorted.bam" >/dev/null && [[ ! -s "$qc_root/coverm/mag_relative_abundance.tsv" ]]; then
  coverm genome --genome-fasta-directory "$qc_root/bins" \
    --bam-files "$ARES_ROOT/mapping/bam/$assembly_id"/*.sorted.bam \
    --threads "$THREADS" --methods relative_abundance mean covered_fraction \
    --output-file "$qc_root/coverm/mag_relative_abundance.tsv" || true
else
  echo "[WARN] CoverM not available, BAMs missing, or already complete; skipping CoverM." >&2
fi

python3 "$SCRIPT_DIR/ags_ares_genome_summarize_mag_qc.py" \
  --assembly-id "$assembly_id" \
  --qc-root "$qc_root" \
  --out "$qc_root/MAG_quality_table.tsv"

echo "[INFO] MAG QC completed for $assembly_id"
