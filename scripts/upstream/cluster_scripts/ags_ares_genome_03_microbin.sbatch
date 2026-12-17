#!/usr/bin/env bash
#SBATCH --job-name=ares_bin
#SBATCH --partition=cm4_inter
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=24
#SBATCH --mem=180G
#SBATCH --time=08:00:00
#SBATCH --output=logs/ares_bin_%A_%a.out
#SBATCH --error=logs/ares_bin_%A_%a.err

set -euo pipefail
DATA_ROOT="${DATA_ROOT:-$PWD}"
SCRIPT_DIR="${SCRIPT_DIR:-$DATA_ROOT/cluster_scripts}"
# shellcheck source=/dev/null
source "$SCRIPT_DIR/ags_ares_genome_00_config.sh"

require_cmds metabat2 jgi_summarize_bam_contig_depths
manifest="$(assembly_manifest)"
idx="${SLURM_ARRAY_TASK_ID:-1}"
line="$(awk -F '\t' -v i="$idx" 'NR>1 {n++; if(n==i){print; exit}}' "$manifest")"
if [[ -z "$line" ]]; then
  echo "[ERROR] No assembly for array task $idx" >&2
  exit 1
fi

assembly_id="$(awk -F '\t' '{print $1}' <<< "$line")"
contigs="$(awk -F '\t' '{print $4}' <<< "$line")"
bam_dir="$ARES_ROOT/mapping/bam/$assembly_id"
depth="$ARES_ROOT/mapping/depth/$assembly_id/metabat_depth.tsv"
out_root="$ARES_ROOT/bins/$assembly_id"
mkdir -p "$out_root"/{metabat2,maxbin2,concoct,dastool}

if [[ ! -s "$depth" ]]; then
  if compgen -G "$bam_dir/*.sorted.bam" >/dev/null; then
    mkdir -p "$(dirname "$depth")"
    jgi_summarize_bam_contig_depths --outputDepth "$depth" "$bam_dir"/*.sorted.bam
  else
    echo "[ERROR] No BAMs found for assembly $assembly_id under $bam_dir" >&2
    exit 1
  fi
fi

if [[ ! -e "$out_root/metabat2/.done" ]]; then
  metabat2 -i "$contigs" -a "$depth" -o "$out_root/metabat2/bin" -t "$THREADS" --minContig 1500
  touch "$out_root/metabat2/.done"
fi

if have run_MaxBin.pl && [[ ! -e "$out_root/maxbin2/.done" ]]; then
  # MaxBin2 accepts an abundance table; the MetaBAT2 depth matrix is used here as a practical abundance proxy.
  run_MaxBin.pl -thread "$THREADS" -contig "$contigs" -abund "$depth" -out "$out_root/maxbin2/bin" || true
  touch "$out_root/maxbin2/.done"
else
  echo "[WARN] MaxBin2 not available or already done; skipping MaxBin2." >&2
fi

if have cut_up_fasta.py && have concoct && have concoct_coverage_table.py && [[ ! -e "$out_root/concoct/.done" ]]; then
  cut_up_fasta.py "$contigs" -c 10000 -o 0 --merge_last -b "$out_root/concoct/contigs_10k.bed" > "$out_root/concoct/contigs_10k.fa"
  concoct_coverage_table.py "$out_root/concoct/contigs_10k.bed" "$bam_dir"/*.sorted.bam > "$out_root/concoct/coverage_table.tsv"
  concoct --composition_file "$out_root/concoct/contigs_10k.fa" --coverage_file "$out_root/concoct/coverage_table.tsv" -b "$out_root/concoct/" -t "$THREADS"
  if have merge_cutup_clustering.py && have extract_fasta_bins.py; then
    merge_cutup_clustering.py "$out_root/concoct/clustering_gt1000.csv" > "$out_root/concoct/clustering_merged.csv"
    mkdir -p "$out_root/concoct/fasta_bins"
    extract_fasta_bins.py "$contigs" "$out_root/concoct/clustering_merged.csv" --output_path "$out_root/concoct/fasta_bins"
  fi
  touch "$out_root/concoct/.done"
else
  echo "[WARN] CONCOCT toolchain not available or already done; skipping CONCOCT." >&2
fi

if have DAS_Tool && [[ ! -e "$out_root/dastool/.done" ]]; then
  fasta_to_contig2bin() {
    local indir="$1" out="$2"
    : > "$out"
    find "$indir" -maxdepth 1 \( -name '*.fa' -o -name '*.fasta' -o -name '*.fna' \) -type f | sort | while read -r bin; do
      b="$(basename "$bin")"; b="${b%.*}"
      awk -v b="$b" '/^>/{sub(/^>/,""); split($0,a,/ /); print a[1] "\t" b}' "$bin" >> "$out"
    done
  }
  inputs=()
  labels=()
  fasta_to_contig2bin "$out_root/metabat2" "$out_root/dastool/metabat2.scaffolds2bin.tsv"
  if [[ -s "$out_root/dastool/metabat2.scaffolds2bin.tsv" ]]; then inputs+=("$out_root/dastool/metabat2.scaffolds2bin.tsv"); labels+=("metabat2"); fi
  fasta_to_contig2bin "$out_root/maxbin2" "$out_root/dastool/maxbin2.scaffolds2bin.tsv"
  if [[ -s "$out_root/dastool/maxbin2.scaffolds2bin.tsv" ]]; then inputs+=("$out_root/dastool/maxbin2.scaffolds2bin.tsv"); labels+=("maxbin2"); fi
  if [[ -s "$out_root/concoct/clustering_merged.csv" ]]; then
    awk -F ',' 'NR>1{print $1 "\t" $2}' "$out_root/concoct/clustering_merged.csv" > "$out_root/dastool/concoct.scaffolds2bin.tsv"
    inputs+=("$out_root/dastool/concoct.scaffolds2bin.tsv"); labels+=("concoct")
  fi
  if [[ "${#inputs[@]}" -gt 0 ]]; then
    DAS_Tool -i "$(IFS=,; echo "${inputs[*]}")" -l "$(IFS=,; echo "${labels[*]}")" \
      -c "$contigs" -o "$out_root/dastool/dastool" --threads "$THREADS" --write_bins
  fi
  touch "$out_root/dastool/.done"
else
  echo "[WARN] DAS Tool not available or already done; using individual binner outputs only." >&2
fi

echo "[INFO] Binning completed for $assembly_id"
