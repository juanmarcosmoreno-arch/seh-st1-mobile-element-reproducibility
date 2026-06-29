#!/usr/bin/env bash
set -euo pipefail

PROJECT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
NANOPORE_ENV="$PROJECT_DIR/.micromamba/envs/gridion_nanopore"
METADATA="$PROJECT_DIR/metadata/barcode_muestras.tsv"
THREADS="${THREADS:-4}"
ONLY_BARCODE="${ONLY_BARCODE:-}"
RUN_NANOPLOT="${RUN_NANOPLOT:-0}"

export PATH="$NANOPORE_ENV/bin:$PATH"

mkdir -p "$PROJECT_DIR/results/qc_fastqc" "$PROJECT_DIR/results/qc_nanoplot" "$PROJECT_DIR/results/qc_seqkit" "$PROJECT_DIR/logs"

resolve_fastq() {
  local requested="$1"
  local direct="$PROJECT_DIR/$requested"
  local gz="${direct}.gz"

  if [[ -s "$direct" ]]; then
    printf '%s\n' "$direct"
  elif [[ -s "$gz" ]]; then
    printf '%s\n' "$gz"
  else
    return 1
  fi
}

tail -n +2 "$METADATA" | while IFS=$'\t' read -r barcode_num barcode_id muestra_id fastq estado notas; do
  if [[ "$estado" != "asignado" ]]; then
    echo "Saltando $barcode_id: $estado"
    continue
  fi

  if [[ -n "$ONLY_BARCODE" && "$barcode_id" != "$ONLY_BARCODE" ]]; then
    continue
  fi

  input="$(resolve_fastq "$fastq")" || {
    echo "No existe FASTQ para $barcode_id: $PROJECT_DIR/$fastq o $PROJECT_DIR/$fastq.gz" >&2
    exit 1
  }
  sample="cepa_${muestra_id}_${barcode_id}"

  echo "QC $sample"
  fastqc \
    --java "$NANOPORE_ENV/lib/jvm/bin/java" \
    --threads "$THREADS" \
    --outdir "$PROJECT_DIR/results/qc_fastqc" \
    "$input" \
    > "$PROJECT_DIR/logs/${sample}.fastqc.log" 2>&1

  seqkit stats -a -T "$input" > "$PROJECT_DIR/results/qc_seqkit/${sample}.seqkit_stats.tsv"

  if [[ "$RUN_NANOPLOT" == "1" ]]; then
    NanoPlot \
      --fastq "$input" \
      --outdir "$PROJECT_DIR/results/qc_nanoplot/$sample" \
      --prefix "$sample" \
      --threads "$THREADS" \
      > "$PROJECT_DIR/logs/${sample}.nanoplot.log" 2>&1
  else
    echo "NanoPlot desactivado para $sample. Usar RUN_NANOPLOT=1 para intentarlo."
  fi
done
