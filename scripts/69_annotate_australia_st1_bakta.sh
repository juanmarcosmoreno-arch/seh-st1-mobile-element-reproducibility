#!/usr/bin/env bash
set -euo pipefail

cd /Users/juanmoreno/Documents/R/GridION

export PATH="/Users/juanmoreno/Documents/R/GridION/.micromamba/envs/gridion_bakta/bin:$PATH"
export BAKTA_DB="/Volumes/JM/bakta_db/db"

FASTA_DIR="results/st1_negative_search/prjna323745_australia_raw_milk/fasta_genome_only"
OUTDIR="results/st1_negative_search/prjna323745_australia_raw_milk/bakta_st1"
LOGDIR="logs/australia_st1_bakta"

mkdir -p "$OUTDIR" "$LOGDIR"

for accession in GCA_001680935.1 GCA_001681155.1
do
  fasta="${FASTA_DIR}/${accession}.fna"
  echo "Annotating ${accession}"

  bakta \
    --db "$BAKTA_DB" \
    --output "${OUTDIR}/${accession}" \
    --prefix "$accession" \
    --threads 4 \
    --genus Staphylococcus \
    --species aureus \
    --strain "$accession" \
    --skip-ori \
    --skip-plot \
    --force \
    "$fasta" \
    > "${LOGDIR}/${accession}.bakta.log" 2>&1
done

python3 scripts/68_build_seh_phylogenomics_set.py
