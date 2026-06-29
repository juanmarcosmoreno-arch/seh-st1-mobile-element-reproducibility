#!/usr/bin/env bash
set -euo pipefail

PROJECT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
CHECKM2_ENV="$PROJECT_DIR/.micromamba/envs/gridion_checkm2"
NANOPORE_ENV="$PROJECT_DIR/.micromamba/envs/gridion_nanopore"
METADATA="$PROJECT_DIR/metadata/barcode_muestras.tsv"
THREADS="${THREADS:-4}"
ONLY_BARCODE="${ONLY_BARCODE:-}"
CHECKM2_DB="${CHECKM2_DB:-$PROJECT_DIR/databases/checkm2_db}"

export PATH="$CHECKM2_ENV/bin:$NANOPORE_ENV/bin:$PATH"
export CHECKM2DB="$CHECKM2_DB"

mkdir -p "$PROJECT_DIR/results/checkm2" "$PROJECT_DIR/results/mash" "$PROJECT_DIR/logs"

# --- CheckM2: completitud y contaminacion por muestra ---
tail -n +2 "$METADATA" | while IFS=$'\t' read -r barcode_num barcode_id muestra_id fastq estado notas; do
  if [[ "$estado" != "asignado" ]]; then
    echo "Saltando $barcode_id: $estado"
    continue
  fi

  if [[ -n "$ONLY_BARCODE" && "$barcode_id" != "$ONLY_BARCODE" ]]; then
    continue
  fi

  sample="cepa_${muestra_id}_${barcode_id}"
  assembly="$PROJECT_DIR/results/medaka/$sample/consensus.fasta"

  if [[ ! -s "$assembly" ]]; then
    echo "No existe ensamblaje Medaka para $sample: $assembly" >&2
    exit 1
  fi

  echo "CheckM2 $sample"
  checkm2 predict \
    --input "$assembly" \
    --output-directory "$PROJECT_DIR/results/checkm2/$sample" \
    --threads "$THREADS" \
    --force \
    > "$PROJECT_DIR/logs/${sample}.checkm2.log" 2>&1
done

# --- Mash: sketch + distancias entre todos los ensamblajes disponibles ---
echo "Mash: recolectando ensamblajes disponibles"
mash_inputs=()
while IFS=$'\t' read -r barcode_num barcode_id muestra_id fastq estado notas; do
  if [[ "$estado" != "asignado" ]]; then continue; fi
  sample="cepa_${muestra_id}_${barcode_id}"
  assembly="$PROJECT_DIR/results/medaka/$sample/consensus.fasta"
  if [[ -s "$assembly" ]]; then
    mash_inputs+=("$assembly")
  fi
done < <(tail -n +2 "$METADATA")

if [[ ${#mash_inputs[@]} -ge 2 ]]; then
  echo "Mash sketch de ${#mash_inputs[@]} ensamblajes"
  mash sketch -o "$PROJECT_DIR/results/mash/all_assemblies" "${mash_inputs[@]}"
  mash triangle "$PROJECT_DIR/results/mash/all_assemblies.msh" \
    > "$PROJECT_DIR/results/mash/mash_triangle_all.tsv"
  echo "Mash triangle guardado en results/mash/mash_triangle_all.tsv"
else
  echo "Menos de 2 ensamblajes disponibles, Mash triangle omitido (se necesitan al menos 2)."
fi
