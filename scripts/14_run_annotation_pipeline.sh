#!/usr/bin/env bash
set -euo pipefail

PROJECT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
METADATA="$PROJECT_DIR/metadata/barcode_muestras.tsv"

THREADS="${THREADS:-4}"
ONLY_BARCODE="${ONLY_BARCODE:-}"
START_BARCODE="${START_BARCODE:-}"
END_BARCODE="${END_BARCODE:-}"
RUN_BAKTA="${RUN_BAKTA:-1}"
RUN_AMRFINDER="${RUN_AMRFINDER:-1}"
RUN_MOB="${RUN_MOB:-1}"
RUN_PLATON="${RUN_PLATON:-0}"

if [[ -d "/Volumes/JM/bakta_db/db" ]]; then
  export BAKTA_DB="${BAKTA_DB:-/Volumes/JM/bakta_db/db}"
fi

mkdir -p "$PROJECT_DIR/logs" "$PROJECT_DIR/results/reports"

timestamp="$(date +%Y%m%d_%H%M%S)"
main_log="$PROJECT_DIR/logs/annotation_pipeline_${timestamp}.log"
status_tsv="$PROJECT_DIR/results/reports/annotation_pipeline_status_${timestamp}.tsv"

log() {
  printf '[%s] %s\n' "$(date '+%Y-%m-%d %H:%M:%S')" "$*" | tee -a "$main_log"
}

run_step() {
  local step="$1"
  local barcode="$2"
  local cmd="$3"

  log "Iniciando: $step $barcode"
  if ONLY_BARCODE="$barcode" THREADS="$THREADS" bash -lc "$cmd" >> "$main_log" 2>&1; then
    log "OK: $step $barcode"
    return 0
  else
    log "ERROR: $step $barcode"
    return 1
  fi
}

barcode_number() {
  local barcode="$1"
  local digits="${barcode#barcode}"
  printf '%d' "$((10#$digits))"
}

in_range() {
  local barcode="$1"
  local n start_n end_n
  n="$(barcode_number "$barcode")"

  if [[ -n "$START_BARCODE" ]]; then
    start_n="$(barcode_number "$START_BARCODE")"
    if (( n < start_n )); then
      return 1
    fi
  fi

  if [[ -n "$END_BARCODE" ]]; then
    end_n="$(barcode_number "$END_BARCODE")"
    if (( n > end_n )); then
      return 1
    fi
  fi

  return 0
}

printf 'sample\tbarcode\tbakta\tamrfinder\tmob_recon\tplaton\tnotes\n' > "$status_tsv"

log "========================================"
log "Pipeline de anotacion iniciado"
log "THREADS=$THREADS"
log "ONLY_BARCODE=${ONLY_BARCODE:-all}"
log "START_BARCODE=${START_BARCODE:-none}"
log "END_BARCODE=${END_BARCODE:-none}"
log "RUN_BAKTA=$RUN_BAKTA RUN_AMRFINDER=$RUN_AMRFINDER RUN_MOB=$RUN_MOB RUN_PLATON=$RUN_PLATON"
log "Log: $main_log"
log "Estado: $status_tsv"
log "========================================"

tail -n +2 "$METADATA" | while IFS=$'\t' read -r barcode_num barcode_id muestra_id fastq estado notas; do
  if [[ "$estado" != "asignado" ]]; then
    log "Saltando $barcode_id: $estado"
    continue
  fi

  if [[ -n "$ONLY_BARCODE" && "$barcode_id" != "$ONLY_BARCODE" ]]; then
    continue
  fi

  if ! in_range "$barcode_id"; then
    continue
  fi

  sample="cepa_${muestra_id}_${barcode_id}"
  consensus="$PROJECT_DIR/results/medaka/$sample/consensus.fasta"
  bakta_status="SKIP"
  amrfinder_status="SKIP"
  mob_status="SKIP"
  platon_status="SKIP"
  sample_notes=""

  log "========================================"
  log "Muestra: $sample"
  log "Consenso: $consensus"

  if [[ ! -s "$consensus" ]]; then
    log "Sin consenso Medaka, se salta: $sample"
    sample_notes="sin_consenso_medaka"
    printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\n' \
      "$sample" "$barcode_id" "$bakta_status" "$amrfinder_status" "$mob_status" "$platon_status" "$sample_notes" \
      >> "$status_tsv"
    continue
  fi

  if [[ "$RUN_BAKTA" == "1" ]]; then
    if run_step "Bakta" "$barcode_id" "$PROJECT_DIR/scripts/06_annotate.sh"; then
      bakta_status="OK"
    else
      bakta_status="ERROR"
      sample_notes="${sample_notes};bakta_error"
    fi
  fi

  if [[ "$RUN_AMRFINDER" == "1" ]]; then
    if [[ "$bakta_status" == "ERROR" ]]; then
      log "AMRFinderPlus no se corre porque Bakta fallo: $sample"
      amrfinder_status="SKIP_BAKTA_ERROR"
    elif run_step "AMRFinderPlus" "$barcode_id" "$PROJECT_DIR/scripts/11_amrfinder_plus.sh"; then
      amrfinder_status="OK"
    else
      amrfinder_status="ERROR"
      sample_notes="${sample_notes};amrfinder_error"
    fi
  fi

  if [[ "$RUN_MOB" == "1" ]]; then
    if run_step "MOB-recon" "$barcode_id" "$PROJECT_DIR/scripts/12_mob_recon.sh"; then
      mob_status="OK"
    else
      mob_status="ERROR"
      sample_notes="${sample_notes};mob_recon_error"
    fi
  fi

  if [[ "$RUN_PLATON" == "1" ]]; then
    if run_step "Platon" "$barcode_id" "$PROJECT_DIR/scripts/13_platon.sh"; then
      platon_status="OK"
    else
      platon_status="ERROR"
      sample_notes="${sample_notes};platon_error"
    fi
  fi

  sample_notes="${sample_notes#;}"
  if [[ -z "$sample_notes" ]]; then
    sample_notes="ok"
  fi

  printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\n' \
    "$sample" "$barcode_id" "$bakta_status" "$amrfinder_status" "$mob_status" "$platon_status" "$sample_notes" \
    >> "$status_tsv"

  log "Muestra terminada: $sample"
done

log "========================================"
log "Pipeline de anotacion terminado"
log "Estado final: $status_tsv"
