#!/usr/bin/env bash
set -euo pipefail

PROJECT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
INPUT_DIR="$PROJECT_DIR/results/checkm2/input_aureus_genomes"
OUT_DIR="$PROJECT_DIR/results/checkm2/aureus"
MASTER="$PROJECT_DIR/results/master_table/tabla_maestra_staphylococcus.tsv"

CHECKM2_BIN="${CHECKM2_BIN:-checkm2}"
command -v "$CHECKM2_BIN" >/dev/null 2>&1 || {
  echo "ERROR: checkm2 is not available in the active environment." >&2
  echo "Install/activate CheckM2 first, or set CHECKM2_BIN=/path/to/checkm2." >&2
  exit 127
}

mkdir -p "$INPUT_DIR" "$OUT_DIR"

awk -F '\t' '
  NR == 1 {
    for (i = 1; i <= NF; i++) {
      if ($i == "wgs_sample") sample_col = i
      if ($i == "wgs_species_call") species_col = i
    }
    next
  }
  $species_col == "Staphylococcus aureus" && $sample_col != "" { print $sample_col }
' "$MASTER" | while read -r sample; do
  fasta=""
  for candidate in \
    "$PROJECT_DIR/results/medaka/$sample/consensus.fasta" \
    "$PROJECT_DIR/results/flye/$sample/assembly.fasta" \
    "$PROJECT_DIR/results/bakta/$sample/$sample.fna"
  do
    if [[ -s "$candidate" ]]; then
      fasta="$candidate"
      break
    fi
  done
  if [[ -s "$fasta" ]]; then
    ln -sf "$fasta" "$INPUT_DIR/${sample}.fna"
  else
    echo "WARNING: missing usable FASTA for $sample" >&2
  fi
done

extra_args=()
if [[ "${CHECKM2_LOW_MEM:-0}" == "1" ]]; then
  extra_args+=(--lowmem)
fi

cmd=(
  "$CHECKM2_BIN" predict
  --input "$INPUT_DIR"
  --output-directory "$OUT_DIR"
  --threads "${THREADS:-4}"
  --extension fna
  --force
)

if (( ${#extra_args[@]} > 0 )); then
  cmd+=("${extra_args[@]}")
fi

"${cmd[@]}"

echo "CheckM2 output: $OUT_DIR"
