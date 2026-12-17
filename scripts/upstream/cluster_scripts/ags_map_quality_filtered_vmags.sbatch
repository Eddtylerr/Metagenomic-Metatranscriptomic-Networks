#!/usr/bin/env bash
#SBATCH --job-name=ags_vmag_map_v2
#SBATCH --partition=cm4_inter
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=96G
#SBATCH --time=08:00:00
#SBATCH --output=logs/ags_vmag_map_v2_%j.out
#SBATCH --error=logs/ags_vmag_map_v2_%j.err

set -euo pipefail

DATA_ROOT="${DATA_ROOT:-$PWD}"
THREADS="${SLURM_CPUS_PER_TASK:-16}"
CONDA_ENV_NAME="${CONDA_ENV_NAME:-microcystis-cooccurrence}"
VMAG_FASTA="${VMAG_FASTA:-$DATA_ROOT/cluster_scripts/results/vmag_catalog_manuscript_v2/votu_representatives.fna}"
SAMPLE_MANIFEST="${SAMPLE_MANIFEST:-$DATA_ROOT/metadata/ags_samples.tsv}"
OUT_ROOT="${VMAG_MAPPING_ROOT:-$DATA_ROOT/cluster_scripts/results/vmag_mapping_manuscript_v2}"
MIN_IDENTITY="${VMAG_READ_MIN_IDENTITY:-0.95}"
MIN_ALIGNED_BP="${VMAG_READ_MIN_ALIGNED_BP:-100}"
MIN_MAPQ="${VMAG_READ_MIN_MAPQ:-20}"

mkdir -p "$DATA_ROOT/logs" "$OUT_ROOT/index" "$OUT_ROOT/bam" "$OUT_ROOT/recruitment"

if [[ -n "${CONDA_EXE:-}" ]]; then
  # shellcheck disable=SC1091
  source "$(dirname "$(dirname "$CONDA_EXE")")/etc/profile.d/conda.sh"
  conda activate "$CONDA_ENV_NAME"
fi

for tool in bowtie2 bowtie2-build samtools awk; do
  command -v "$tool" >/dev/null 2>&1 || {
    echo "[ERROR] Missing required tool: $tool" >&2
    exit 1
  }
done

test -s "$VMAG_FASTA"
test -s "$SAMPLE_MANIFEST"

index="$OUT_ROOT/index/quality_filtered_vmags"
if [[ ! -s "${index}.1.bt2" && ! -s "${index}.1.bt2l" ]]; then
  echo "[INFO] Building Bowtie2 index for quality-filtered vMAGs"
  bowtie2-build --threads "$THREADS" "$VMAG_FASTA" "$index"
fi

printf 'parameter\tvalue\n' > "$OUT_ROOT/mapping_parameters.tsv"
printf 'reference_fasta\t%s\n' "$VMAG_FASTA" >> "$OUT_ROOT/mapping_parameters.tsv"
printf 'min_identity\t%s\n' "$MIN_IDENTITY" >> "$OUT_ROOT/mapping_parameters.tsv"
printf 'min_aligned_bp\t%s\n' "$MIN_ALIGNED_BP" >> "$OUT_ROOT/mapping_parameters.tsv"
printf 'min_mapq\t%s\n' "$MIN_MAPQ" >> "$OUT_ROOT/mapping_parameters.tsv"
printf 'alignment_mode\tvery-sensitive_end_to_end_competitive\n' >> "$OUT_ROOT/mapping_parameters.tsv"

awk -F '\t' '
  NR == 1 {
    for (i = 1; i <= NF; i++) col[$i] = i
    next
  }
  $(col["assay"]) == "metagenome" && $(col["layout"]) == "paired" {
    print $(col["sample_id"]) "\t" $(col["condition"]) "\t" $(col["r1"]) "\t" $(col["r2"])
  }
' "$SAMPLE_MANIFEST" |
while IFS=$'\t' read -r sample condition r1 r2; do
  test -s "$r1"
  test -s "$r2"
  raw_bam="$OUT_ROOT/bam/${sample}.raw.bam"
  bam="$OUT_ROOT/bam/${sample}.strict.bam"
  recruitment="$OUT_ROOT/recruitment/${sample}.recruitment.tsv"
  log="$OUT_ROOT/recruitment/${sample}.bowtie2.log"

  if [[ -s "$recruitment" ]]; then
    echo "[INFO] Completed output exists; skipping $sample"
    continue
  fi

  echo "[INFO] Mapping $sample ($condition)"
  bowtie2 --very-sensitive --no-unal -p "$THREADS" -x "$index" \
    -1 "$r1" -2 "$r2" 2> "$log" |
    samtools view -@ "$THREADS" -bS - |
    samtools sort -@ "$THREADS" -o "$raw_bam" -

  samtools view -h -q "$MIN_MAPQ" -F 2308 "$raw_bam" |
    awk -v min_bp="$MIN_ALIGNED_BP" -v min_id="$MIN_IDENTITY" '
      BEGIN { OFS = "\t" }
      /^@/ { print; next }
      {
        cigar = $6
        nm = -1
        for (i = 12; i <= NF; i++) {
          if ($i ~ /^NM:i:/) {
            split($i, a, ":")
            nm = a[3] + 0
            break
          }
        }
        if (nm < 0 || cigar == "*") next
        rest = cigar
        aligned_query = 0
        identity_denominator = 0
        while (match(rest, /^[0-9]+[MIDNSHP=X]/)) {
          token = substr(rest, RSTART, RLENGTH)
          op = substr(token, length(token), 1)
          n = substr(token, 1, length(token) - 1) + 0
          if (op == "M" || op == "=" || op == "X") {
            aligned_query += n
            identity_denominator += n
          } else if (op == "I" || op == "D") {
            identity_denominator += n
          }
          rest = substr(rest, RLENGTH + 1)
        }
        if (aligned_query < min_bp || identity_denominator <= 0) next
        identity = 1 - (nm / identity_denominator)
        if (identity + 1e-12 < min_id) next
        print
      }
    ' |
    samtools view -b - |
    samtools sort -@ "$THREADS" -o "$bam" -

  samtools index -@ "$THREADS" "$bam"
  samtools idxstats "$bam" > "$OUT_ROOT/recruitment/${sample}.idxstats.tsv"
  samtools depth "$bam" |
    awk -v OFS='\t' '{covered[$1]++} END {for (id in covered) print id, covered[id]}' |
    sort -k1,1 > "$OUT_ROOT/recruitment/${sample}.covered_bases.tsv"

  awk -v OFS='\t' -v sample="$sample" -v condition="$condition" '
    FNR == NR {covered[$1] = $2; next}
    BEGIN {
      print "sample_id", "condition", "vmag_id", "reference_length",
            "mapped_alignments", "covered_bases", "breadth_fraction"
    }
    $1 != "*" {
      cov = ($1 in covered ? covered[$1] : 0)
      breadth = ($2 > 0 ? cov / $2 : 0)
      print sample, condition, $1, $2, $3, cov, breadth
    }
  ' "$OUT_ROOT/recruitment/${sample}.covered_bases.tsv" \
    "$OUT_ROOT/recruitment/${sample}.idxstats.tsv" > "$recruitment"

  echo "[OK] $recruitment"
done

echo "[OK] Strict competitive vMAG mapping completed."
