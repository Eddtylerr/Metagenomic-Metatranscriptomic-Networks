#!/usr/bin/env bash
set -euo pipefail
out=build/marker-refit
mkdir -p "$out"
for file in data/trees/viral/*.study_and_references.faa; do
  marker=$(basename "$file" .study_and_references.faa)
  target="$out/$marker"
  mkdir "$target"
  mafft --quiet --localpair --maxiterate 1000 --thread 4 "$file" > "$target/aligned.faa"
  trimal -in "$target/aligned.faa" -out "$target/trimmed.faa" -automated1
  iqtree3 -s "$target/trimmed.faa" -m MFP -B 1000 --alrt 1000 --bnni -T AUTO --seed 20260817 --prefix "$target/ml"
done
