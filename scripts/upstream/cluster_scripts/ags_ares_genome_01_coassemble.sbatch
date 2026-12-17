#!/usr/bin/env bash
#SBATCH --job-name=ares_coasm
#SBATCH --partition=cm4_inter
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=32
#SBATCH --mem=480G
#SBATCH --time=08:00:00
#SBATCH --output=logs/ares_coasm_%A_%a.out
#SBATCH --error=logs/ares_coasm_%A_%a.err

set -euo pipefail
DATA_ROOT="${DATA_ROOT:-$PWD}"
SCRIPT_DIR="${SCRIPT_DIR:-$DATA_ROOT/cluster_scripts}"
# shellcheck source=/dev/null
source "$SCRIPT_DIR/ags_ares_genome_00_config.sh"

require_cmds megahit
ensure_manifests

TARGETS="${ARES_COASSEMBLY_TARGETS:-Influent Effluent global}"
mapfile -t targets < <(tr ' ' '\n' <<< "$TARGETS" | awk 'NF')
idx="${SLURM_ARRAY_TASK_ID:-1}"
target="${targets[$((idx - 1))]:-}"
if [[ -z "$target" ]]; then
  echo "[ERROR] No coassembly target for array task $idx" >&2
  exit 1
fi

safe_target="${target// /_}"
outdir="$ARES_ROOT/assemblies/${safe_target}_coassembly"
[[ "$target" == "global" ]] && outdir="$ARES_ROOT/assemblies/global_coassembly"
contigs="$outdir/final.contigs.fa"

if [[ -s "$contigs" ]]; then
  echo "[INFO] Coassembly exists: $contigs"
  exit 0
fi

tmp_manifest="$ARES_ROOT/manifests/${safe_target}_coassembly_reads.tsv"
if [[ "$target" == "global" ]]; then
  paired_metagenome_samples > "$tmp_manifest"
else
  paired_metagenome_samples | awk -F '\t' -v c="$target" '$2==c' > "$tmp_manifest"
fi

if [[ ! -s "$tmp_manifest" ]]; then
  echo "[ERROR] No paired metagenome reads found for target: $target" >&2
  exit 1
fi

r1_list="$(awk -F '\t' '{print $3}' "$tmp_manifest" | paste -sd, -)"
r2_list="$(awk -F '\t' '{print $4}' "$tmp_manifest" | paste -sd, -)"

echo "[INFO] Coassembly target=$target"
echo "[INFO] Reads manifest=$tmp_manifest"
echo "[INFO] Output=$outdir"
df -h "$DATA_ROOT" || true

[[ ! -e "$outdir.tmp" ]] || { echo "Existing temporary path: $outdir.tmp" >&2; exit 1; }
megahit -1 "$r1_list" -2 "$r2_list" --min-contig-len "$MIN_CONTIG_LEN" -t "$THREADS" -o "$outdir.tmp"
mv "$outdir.tmp" "$outdir"

assembly_manifest >/dev/null
echo "[INFO] Completed coassembly: $contigs"
