#!/usr/bin/env bash
# Shared configuration for ARES-GENOME cluster jobs.

set -euo pipefail

DATA_ROOT="${DATA_ROOT:-$PWD}"
SCRIPT_DIR="${SCRIPT_DIR:-$DATA_ROOT/cluster_scripts}"
ARES_ROOT="${ARES_ROOT:-$DATA_ROOT/results/ares_genome}"
METADATA="${METADATA:-$DATA_ROOT/metadata/ags_samples.tsv}"
PAIRS="${PAIRS:-$DATA_ROOT/metadata/ags_paired_conditions.tsv}"
THREADS="${SLURM_CPUS_PER_TASK:-${THREADS:-16}}"
MIN_CONTIG_LEN="${MIN_CONTIG_LEN:-1000}"
MIN_VIRAL_CONTIG_LEN="${MIN_VIRAL_CONTIG_LEN:-5000}"
CONDITIONS="${CONDITIONS:-Influent Effluent}"
MODULES_TO_LOAD="${MODULES_TO_LOAD:-}"
CONDA_ENV_NAME="${CONDA_ENV_NAME:-}"

mkdir -p "$DATA_ROOT/logs" "$ARES_ROOT"/{assemblies,mapping,bins,mag_qc,viral,annotations,integration,manifests}

if [[ -n "$MODULES_TO_LOAD" ]]; then
  # shellcheck disable=SC2086
  module load $MODULES_TO_LOAD
fi

if [[ -n "$CONDA_ENV_NAME" ]]; then
  if command -v conda >/dev/null 2>&1; then
    eval "$(conda shell.bash hook)"
    conda activate "$CONDA_ENV_NAME"
  else
    echo "[WARN] CONDA_ENV_NAME was set but conda is unavailable." >&2
  fi
fi

have() {
  command -v "$1" >/dev/null 2>&1
}

require_cmds() {
  local missing=0
  for tool in "$@"; do
    if ! have "$tool"; then
      echo "[ERROR] Missing required command: $tool" >&2
      missing=1
    fi
  done
  [[ "$missing" -eq 0 ]]
}

ensure_manifests() {
  if [[ ! -s "$METADATA" || ! -s "$PAIRS" ]]; then
    bash "$SCRIPT_DIR/ags_make_manifests.sh"
  fi
}

sample_field() {
  local sample="$1" field="$2"
  awk -F '\t' -v s="$sample" -v f="$field" '
    NR == 1 { for (i = 1; i <= NF; i++) idx[$i] = i; next }
    $1 == s { print $idx[f]; exit }
  ' "$METADATA"
}

paired_metagenome_samples() {
  ensure_manifests
  awk -F '\t' 'NR==FNR && NR>1 && $5=="yes"{keep[$3]=1; cond[$3]=$1; next}
    NR>1 && $2=="metagenome" && $5=="paired" && ($1 in keep){print $1 "\t" cond[$1] "\t" $6 "\t" $7}' \
    "$PAIRS" "$METADATA"
}

assembly_manifest() {
  local out="$ARES_ROOT/manifests/assembly_manifest.tsv"
  {
    printf 'assembly_id\tassembly_type\tcondition\tcontigs\n'
    find "$DATA_ROOT/results/assembly" -mindepth 2 -maxdepth 2 -name final.contigs.fa 2>/dev/null | sort | while read -r contigs; do
      sample="$(basename "$(dirname "$contigs")")"
      cond="$(awk -F '\t' -v s="$sample" 'NR>1 && $3==s{print $1; exit}' "$PAIRS")"
      [[ -n "$cond" ]] || cond="unknown"
      printf '%s\tindividual\t%s\t%s\n' "$sample" "$cond" "$contigs"
    done
    find "$ARES_ROOT/assemblies" -mindepth 2 -maxdepth 2 -name final.contigs.fa 2>/dev/null | sort | while read -r contigs; do
      assembly_id="$(basename "$(dirname "$contigs")")"
      cond="${assembly_id%_coassembly}"
      [[ "$assembly_id" == "global_coassembly" ]] && cond="global"
      printf '%s\tcoassembly\t%s\t%s\n' "$assembly_id" "$cond" "$contigs"
    done
  } > "$out"
  printf '%s\n' "$out"
}
