#!/usr/bin/env bash
set -euo pipefail

# Build sample manifests for Mohamed et al. AGS metagenomes/metatranscriptomes.
# Expected transferred cluster structure:
#   Activated_sludge/
#     Metagenomics/{Influen,Effluent,Excess_sludge}/*.fastq.gz
#     Metatranscriptomics/{Influen,Effluent,Excess_sludge}/*.fastq.gz
#
# If your transfer kept a nested fastq/ folder, this is also accepted:
#     Metagenomics/{Influen,Effluent,Excess_sludge}/fastq/*.fastq.gz
#     Metatranscriptomics/{Influen,Effluent,Excess_sludge}/fastq/*.fastq.gz
#
# Set DATA_ROOT to the Activated_sludge folder. The script also accepts
# "Influent" and "Excess sludge" as fallback folder names for local testing.

DATA_ROOT="${DATA_ROOT:-$PWD}"
OUTDIR="${OUTDIR:-$DATA_ROOT/metadata}"
mkdir -p "$OUTDIR"

MANIFEST="$OUTDIR/ags_samples.tsv"
PAIRS="$OUTDIR/ags_paired_conditions.tsv"

q() {
  # Print a path without normalizing spaces. Kept small so this script stays portable.
  printf '%s\n' "$1"
}

condition_dir() {
  local assay_root="$1"
  local canonical="$2"
  shift 2
  local candidate

  for candidate in "$@"; do
    if [[ -d "$assay_root/$candidate" ]]; then
      printf '%s\n' "$assay_root/$candidate"
      return 0
    fi
  done

  echo "[ERROR] Could not find folder for condition '$canonical' under $assay_root" >&2
  echo "[ERROR] Tried: $*" >&2
  exit 1
}

fastq_dir() {
  local condition_path="$1"
  if compgen -G "$condition_path"/*.fastq.gz >/dev/null; then
    printf '%s\n' "$condition_path"
    return 0
  fi
  if [[ -d "$condition_path/fastq" ]] && compgen -G "$condition_path/fastq"/*.fastq.gz >/dev/null; then
    printf '%s\n' "$condition_path/fastq"
    return 0
  fi
  echo "[ERROR] No .fastq.gz files found in $condition_path or $condition_path/fastq" >&2
  exit 1
}

require_file() {
  local path="$1"
  if [[ ! -s "$path" ]]; then
    echo "[ERROR] Missing expected file: $path" >&2
    exit 1
  fi
}

write_row() {
  local assay="$1"
  local condition="$2"
  local replicate="$3"
  local sample_id="$4"
  local layout="$5"
  local r1="$6"
  local r2="$7"
  local single="$8"
  local note="$9"

  [[ -n "$r1" ]] && require_file "$r1"
  [[ -n "$r2" ]] && require_file "$r2"
  [[ -n "$single" ]] && require_file "$single"

  printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' \
    "$sample_id" "$assay" "$condition" "$replicate" "$layout" \
    "$r1" "$r2" "$single" "$note" >> "$MANIFEST"
}

cat > "$MANIFEST" <<'EOF'
sample_id	assay	condition	replicate	layout	r1	r2	single	note
EOF

MG="$DATA_ROOT/Metagenomics"
MT="$DATA_ROOT/Metatranscriptomics"

if [[ ! -d "$MG" || ! -d "$MT" ]]; then
  echo "[ERROR] DATA_ROOT must point to the Activated_sludge folder containing Metagenomics and Metatranscriptomics." >&2
  echo "[ERROR] Current DATA_ROOT: $DATA_ROOT" >&2
  exit 1
fi

MG_IN="$(condition_dir "$MG" Influent Influen Influent)"
MG_EF="$(condition_dir "$MG" Effluent Effluent)"
MG_ES="$(condition_dir "$MG" "Excess sludge" Excess_sludge "Excess sludge")"
MT_IN="$(condition_dir "$MT" Influent Influen Influent)"
MT_EF="$(condition_dir "$MT" Effluent Effluent)"
MT_ES="$(condition_dir "$MT" "Excess sludge" Excess_sludge "Excess sludge")"

MG_IN_FQ="$(fastq_dir "$MG_IN")"
MG_EF_FQ="$(fastq_dir "$MG_EF")"
MG_ES_FQ="$(fastq_dir "$MG_ES")"
MT_IN_FQ="$(fastq_dir "$MT_IN")"
MT_EF_FQ="$(fastq_dir "$MT_EF")"
MT_ES_FQ="$(fastq_dir "$MT_ES")"

# Metagenomics: Influent, three Illumina paired-end replicates.
write_row metagenome Influent R1 AGS_G_IN_R1 paired \
  "$(q "$MG_IN_FQ/SRR32867071_AGS_G_IN_R1_1.fastq.gz")" \
  "$(q "$MG_IN_FQ/SRR32867071_AGS_G_IN_R1_2.fastq.gz")" "" "Illumina paired-end WGS"
write_row metagenome Influent R2 AGS_G_IN_R2 paired \
  "$(q "$MG_IN_FQ/SRR32867050_AGS_G_IN_R2_1.fastq.gz")" \
  "$(q "$MG_IN_FQ/SRR32867050_AGS_G_IN_R2_2.fastq.gz")" "" "Illumina paired-end WGS"
write_row metagenome Influent R3 AGS_G_IN_R3 paired \
  "$(q "$MG_IN_FQ/SRR32867087_AGS_G_IN_R3_1.fastq.gz")" \
  "$(q "$MG_IN_FQ/SRR32867087_AGS_G_IN_R3_2.fastq.gz")" "" "Illumina paired-end WGS"

# Metagenomics: Effluent, three Illumina paired-end replicates.
write_row metagenome Effluent R1 AGS_G_EF_R1 paired \
  "$(q "$MG_EF_FQ/SRR32867060_AGS_G_EF_R1_1.fastq.gz")" \
  "$(q "$MG_EF_FQ/SRR32867060_AGS_G_EF_R1_2.fastq.gz")" "" "Illumina paired-end WGS"
write_row metagenome Effluent R2 AGS_G_EF_R2 paired \
  "$(q "$MG_EF_FQ/SRR32867092_AGS_G_EF_R2_1.fastq.gz")" \
  "$(q "$MG_EF_FQ/SRR32867092_AGS_G_EF_R2_2.fastq.gz")" "" "Illumina paired-end WGS"
write_row metagenome Effluent R3 AGS_G_EF_R3 paired \
  "$(q "$MG_EF_FQ/SRR32867086_AGS_G_EF_R3_1.fastq.gz")" \
  "$(q "$MG_EF_FQ/SRR32867086_AGS_G_EF_R3_2.fastq.gz")" "" "Illumina paired-end WGS"

# Metagenomics: Excess sludge. R3 is long-read/single in SRA, not Illumina paired-end.
write_row metagenome "Excess sludge" R1 AGS_G_ES_R1 paired \
  "$(q "$MG_ES_FQ/SRR32867054_AGS_G_ES_R1_1.fastq.gz")" \
  "$(q "$MG_ES_FQ/SRR32867054_AGS_G_ES_R1_2.fastq.gz")" "" "Illumina paired-end WGS"
write_row metagenome "Excess sludge" R2 AGS_G_ES_R2 paired \
  "$(q "$MG_ES_FQ/SRR32867091_AGS_G_ES_R2_1.fastq.gz")" \
  "$(q "$MG_ES_FQ/SRR32867091_AGS_G_ES_R2_2.fastq.gz")" "" "Illumina paired-end WGS"
write_row metagenome "Excess sludge" R3 AGS_G_ES_R3 single "" "" \
  "$(q "$MG_ES_FQ/SRR32867085_AGS_G_ES_R3.fastq.gz")" \
  "ONT/single-end WGS; do not mix with Illumina abundance replicates without an explicit normalization decision"

# Metatranscriptomics: all selected samples are paired-end.
write_row metatranscriptome Influent R1 AGS_T_IN_R1 paired \
  "$(q "$MT_IN_FQ/SRR27548868_AGS_MT_IN_R1_1.fastq.gz")" \
  "$(q "$MT_IN_FQ/SRR27548868_AGS_MT_IN_R1_2.fastq.gz")" "" "Illumina paired-end RNA-seq"
write_row metatranscriptome Influent R2 AGS_T_IN_R2 paired \
  "$(q "$MT_IN_FQ/SRR27548867_AGS_MT_IN_R2_1.fastq.gz")" \
  "$(q "$MT_IN_FQ/SRR27548867_AGS_MT_IN_R2_2.fastq.gz")" "" "Illumina paired-end RNA-seq"
write_row metatranscriptome Influent R3 AGS_T_IN_R3 paired \
  "$(q "$MT_IN_FQ/SRR27548866_AGS_MT_IN_R3_1.fastq.gz")" \
  "$(q "$MT_IN_FQ/SRR27548866_AGS_MT_IN_R3_2.fastq.gz")" "" "Illumina paired-end RNA-seq"

write_row metatranscriptome Effluent R1 AGS_T_EF_R1 paired \
  "$(q "$MT_EF_FQ/SRR27548865_AGS_MT_EF_R1_1.fastq.gz")" \
  "$(q "$MT_EF_FQ/SRR27548865_AGS_MT_EF_R1_2.fastq.gz")" "" "Illumina paired-end RNA-seq"
write_row metatranscriptome Effluent R2 AGS_T_EF_R2 paired \
  "$(q "$MT_EF_FQ/SRR27548864_AGS_MT_EF_R2_1.fastq.gz")" \
  "$(q "$MT_EF_FQ/SRR27548864_AGS_MT_EF_R2_2.fastq.gz")" "" "Illumina paired-end RNA-seq"
write_row metatranscriptome Effluent R3 AGS_T_EF_R3 paired \
  "$(q "$MT_EF_FQ/SRR27548863_AGS_MT_EF_R3_1.fastq.gz")" \
  "$(q "$MT_EF_FQ/SRR27548863_AGS_MT_EF_R3_2.fastq.gz")" "" "Illumina paired-end RNA-seq"

write_row metatranscriptome "Excess sludge" R1 AGS_T_ES_R1 paired \
  "$(q "$MT_ES_FQ/SRR27548861_AGS_MT_ES_R1_1.fastq.gz")" \
  "$(q "$MT_ES_FQ/SRR27548861_AGS_MT_ES_R1_2.fastq.gz")" "" "Illumina paired-end RNA-seq"
write_row metatranscriptome "Excess sludge" R2 AGS_T_ES_R2 paired \
  "$(q "$MT_ES_FQ/SRR27548860_AGS_MT_ES_R2_1.fastq.gz")" \
  "$(q "$MT_ES_FQ/SRR27548860_AGS_MT_ES_R2_2.fastq.gz")" "" "Illumina paired-end RNA-seq"
write_row metatranscriptome "Excess sludge" R3 AGS_T_ES_R3 paired \
  "$(q "$MT_ES_FQ/SRR27548859_AGS_MT_ES_R3_1.fastq.gz")" \
  "$(q "$MT_ES_FQ/SRR27548859_AGS_MT_ES_R3_2.fastq.gz")" "" "Illumina paired-end RNA-seq"

cat > "$PAIRS" <<'EOF'
condition	replicate	metagenome_sample	metatranscriptome_sample	use_for_balanced_illumina_network	note
Influent	R1	AGS_G_IN_R1	AGS_T_IN_R1	yes	paired Illumina DNA/RNA replicate
Influent	R2	AGS_G_IN_R2	AGS_T_IN_R2	yes	paired Illumina DNA/RNA replicate
Influent	R3	AGS_G_IN_R3	AGS_T_IN_R3	yes	paired Illumina DNA/RNA replicate
Effluent	R1	AGS_G_EF_R1	AGS_T_EF_R1	yes	paired Illumina DNA/RNA replicate
Effluent	R2	AGS_G_EF_R2	AGS_T_EF_R2	yes	paired Illumina DNA/RNA replicate
Effluent	R3	AGS_G_EF_R3	AGS_T_EF_R3	yes	paired Illumina DNA/RNA replicate
Excess sludge	R1	AGS_G_ES_R1	AGS_T_ES_R1	partial	paired Illumina DNA/RNA replicate
Excess sludge	R2	AGS_G_ES_R2	AGS_T_ES_R2	partial	paired Illumina DNA/RNA replicate
Excess sludge	R3	AGS_G_ES_R3	AGS_T_ES_R3	no	DNA is ONT/single, RNA is Illumina paired-end
EOF

echo "[OK] Wrote $MANIFEST"
echo "[OK] Wrote $PAIRS"
echo
column -t -s $'\t' "$PAIRS" || cat "$PAIRS"
