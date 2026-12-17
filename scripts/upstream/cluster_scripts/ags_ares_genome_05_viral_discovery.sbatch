#!/usr/bin/env bash
#SBATCH --job-name=ares_viral
#SBATCH --partition=cm4_inter
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=24
#SBATCH --mem=180G
#SBATCH --time=08:00:00
#SBATCH --output=logs/ares_viral_%A_%a.out
#SBATCH --error=logs/ares_viral_%A_%a.err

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
contigs="$(awk -F '\t' '{print $4}' <<< "$line")"
out_root="$ARES_ROOT/viral/$assembly_id"
mkdir -p "$out_root"/{filtered_contigs,genomad,virsorter2,checkv,candidates}

filtered="$out_root/filtered_contigs/${assembly_id}.min${MIN_VIRAL_CONTIG_LEN}.fa"
if [[ ! -s "$filtered" ]]; then
  awk -v min="$MIN_VIRAL_CONTIG_LEN" '
    /^>/ {
      if (seq && length(seq) >= min) print header "\n" seq
      header=$0; seq=""; next
    }
    { seq=seq $0 }
    END { if (seq && length(seq) >= min) print header "\n" seq }
  ' "$contigs" > "$filtered"
fi

if have genomad && [[ ! -e "$out_root/genomad/.done" ]]; then
  db="${GENOMAD_DB:-${AGS_VIRUS_GENOMAD_DB:-}}"
  if [[ -n "$db" ]]; then
    genomad end-to-end --threads "$THREADS" "$filtered" "$out_root/genomad" "$db"
  else
    genomad end-to-end --threads "$THREADS" "$filtered" "$out_root/genomad"
  fi
  touch "$out_root/genomad/.done"
else
  echo "[WARN] geNomad not available or already complete; skipping geNomad." >&2
fi

if have virsorter && [[ ! -e "$out_root/virsorter2/.done" ]]; then
  virsorter run -w "$out_root/virsorter2" -i "$filtered" --min-length "$MIN_VIRAL_CONTIG_LEN" -j "$THREADS" all || true
  touch "$out_root/virsorter2/.done"
else
  echo "[WARN] VirSorter2 not available or already complete; skipping VirSorter2." >&2
fi

candidate="$out_root/candidates/${assembly_id}.viral_candidates.fa"
if [[ ! -s "$candidate" ]]; then
  : > "$candidate"
  find "$out_root/genomad" "$out_root/virsorter2" -type f \( -name '*virus*.fna' -o -name '*viral*.fna' -o -name 'final-viral-combined.fa' \) 2>/dev/null | sort -u | while read -r fa; do
    cat "$fa" >> "$candidate"
  done
  if [[ ! -s "$candidate" ]]; then
    cp "$filtered" "$candidate"
    echo "[WARN] No caller FASTA found; using length-filtered contigs as low-confidence CheckV input." >&2
  fi
fi

if have checkv && [[ ! -s "$out_root/checkv/quality_summary.tsv" ]]; then
  db="${CHECKVDB:-${AGS_VIRUS_CHECKV_DB:-}}"
  if [[ -n "$db" ]]; then
    checkv end_to_end "$candidate" "$out_root/checkv" -t "$THREADS" -d "$db"
  else
    checkv end_to_end "$candidate" "$out_root/checkv" -t "$THREADS"
  fi
else
  echo "[WARN] CheckV not available or already complete; skipping CheckV." >&2
fi

python3 "$SCRIPT_DIR/ags_ares_genome_summarize_viral.py" \
  --assembly-id "$assembly_id" \
  --viral-root "$out_root" \
  --out "$out_root/vMAG_quality_table.tsv"

echo "[INFO] Viral discovery completed for $assembly_id"
