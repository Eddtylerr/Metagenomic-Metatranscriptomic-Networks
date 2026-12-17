#!/usr/bin/env bash
set -euo pipefail

DATA_ROOT="${DATA_ROOT:-$PWD}"
KOFAM_CHUNK_SIZE="${KOFAM_CHUNK_SIZE:-500}"

TASKS="$DATA_ROOT/metadata/ags_hmm_tasks.tsv"
CHUNK_ROOT="$DATA_ROOT/results/markers/kofamscan/chunks"
RESULT_ROOT="$DATA_ROOT/results/markers/kofamscan/chunk_results"

mkdir -p "$DATA_ROOT/metadata" "$CHUNK_ROOT" "$RESULT_ROOT"

split_faa() {
  local sample="$1"
  local faa="$2"
  local chunk_dir="$CHUNK_ROOT/$sample"
  mkdir -p "$chunk_dir"

  if compgen -G "$chunk_dir/${sample}.chunk_"'*.faa' >/dev/null; then
    return 0
  fi

  awk -v outdir="$chunk_dir" -v sample="$sample" -v chunk_size="$KOFAM_CHUNK_SIZE" '
    BEGIN {
      chunk = 1
      seq_count = 0
      file = sprintf("%s/%s.chunk_%04d.faa", outdir, sample, chunk)
    }
    /^>/ {
      if (seq_count > 0 && seq_count % chunk_size == 0) {
        close(file)
        chunk++
        file = sprintf("%s/%s.chunk_%04d.faa", outdir, sample, chunk)
      }
      seq_count++
    }
    { print >> file }
  ' "$faa"
}

printf 'task_id\tsample_id\tchunk_faa\tchunk_result\n' > "$TASKS"
task_id=0

awk -F '\t' 'NR>1 && $5=="yes"{print $3}' "$DATA_ROOT/metadata/ags_paired_conditions.tsv" |
while IFS= read -r sample; do
  faa="$DATA_ROOT/results/genes/${sample}.faa"
  if [[ ! -s "$faa" ]]; then
    echo "[ERROR] Missing protein FASTA for sample: $sample ($faa)" >&2
    exit 1
  fi

  split_faa "$sample" "$faa"
  mkdir -p "$RESULT_ROOT/$sample"

  for chunk in "$CHUNK_ROOT/$sample"/*.faa; do
    task_id=$((task_id + 1))
    result="$RESULT_ROOT/$sample/$(basename "$chunk" .faa).detail.tsv"
    printf '%s\t%s\t%s\t%s\n' "$task_id" "$sample" "$chunk" "$result" >> "$TASKS"
  done
done

echo "[OK] Wrote $TASKS"
echo "[OK] HMM tasks: $(($(wc -l < "$TASKS") - 1))"
