#!/usr/bin/env bash
#SBATCH --job-name=ares_cov
#SBATCH --partition=cm4_inter
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=96G
#SBATCH --time=08:00:00
#SBATCH --output=logs/ares_cov_%A_%a.out
#SBATCH --error=logs/ares_cov_%A_%a.err

set -euo pipefail
DATA_ROOT="${DATA_ROOT:-$PWD}"
SCRIPT_DIR="${SCRIPT_DIR:-$DATA_ROOT/cluster_scripts}"
# shellcheck source=/dev/null
source "$SCRIPT_DIR/ags_ares_genome_00_config.sh"

require_cmds bowtie2 bowtie2-build samtools
ensure_manifests
manifest="$(assembly_manifest)"

pairs_manifest="$ARES_ROOT/manifests/assembly_sample_pairs.tsv"
if [[ ! -s "$pairs_manifest" ]]; then
  {
    printf 'assembly_id\tcontigs\tsample_id\tcondition\tr1\tr2\n'
    tail -n +2 "$manifest" | while IFS=$'\t' read -r assembly_id _type _cond contigs; do
      paired_metagenome_samples | while IFS=$'\t' read -r sample cond r1 r2; do
        printf '%s\t%s\t%s\t%s\t%s\t%s\n' "$assembly_id" "$contigs" "$sample" "$cond" "$r1" "$r2"
      done
    done
  } > "$pairs_manifest"
fi

idx="${SLURM_ARRAY_TASK_ID:-1}"
line="$(awk -F '\t' -v i="$idx" 'NR>1 {n++; if(n==i){print; exit}}' "$pairs_manifest")"
if [[ -z "$line" ]]; then
  echo "[ERROR] No assembly/sample pair for array task $idx" >&2
  exit 1
fi

assembly_id="$(awk -F '\t' '{print $1}' <<< "$line")"
contigs="$(awk -F '\t' '{print $2}' <<< "$line")"
sample="$(awk -F '\t' '{print $3}' <<< "$line")"
r1="$(awk -F '\t' '{print $5}' <<< "$line")"
r2="$(awk -F '\t' '{print $6}' <<< "$line")"

index_dir="$ARES_ROOT/mapping/indices/$assembly_id"
map_dir="$ARES_ROOT/mapping/bam/$assembly_id"
depth_dir="$ARES_ROOT/mapping/depth/$assembly_id"
idx_prefix="$index_dir/contigs"
bam="$map_dir/${sample}.sorted.bam"

mkdir -p "$index_dir" "$map_dir" "$depth_dir"

if [[ ! -s "${idx_prefix}.1.bt2" && ! -s "${idx_prefix}.1.bt2l" ]]; then
  bowtie2-build "$contigs" "$idx_prefix"
fi

if [[ ! -s "$bam.bai" ]]; then
  echo "[INFO] Mapping sample=$sample to assembly=$assembly_id"
  bowtie2 -x "$idx_prefix" -1 "$r1" -2 "$r2" -p "$THREADS" \
    | samtools sort -@ "$THREADS" -o "$bam" -
  samtools index "$bam"
fi

if have jgi_summarize_bam_contig_depths; then
  all_expected="$(awk -F '\t' -v a="$assembly_id" 'NR>1 && $1==a{n++} END{print n+0}' "$pairs_manifest")"
  all_present="$(find "$map_dir" -maxdepth 1 -name '*.sorted.bam' -type f | wc -l | tr -d ' ')"
  depth="$depth_dir/metabat_depth.tsv"
  if [[ "$all_present" -ge "$all_expected" && ! -s "$depth" ]]; then
    jgi_summarize_bam_contig_depths --outputDepth "$depth" "$map_dir"/*.sorted.bam
  fi
else
  echo "[WARN] jgi_summarize_bam_contig_depths not found; MetaBAT2 depth table will not be built in this step." >&2
fi

echo "[INFO] Coverage mapping completed for $assembly_id / $sample"
