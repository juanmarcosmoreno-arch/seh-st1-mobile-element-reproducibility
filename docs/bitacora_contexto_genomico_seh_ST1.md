# Bitacora de analisis - Contexto genomico de seh en linajes ST1 bovinos

Fecha de corte de esta bitacora: 2026-06-05.

Objetivo del trabajo: evaluar si el gen `seh` en aislamientos bovinos de *Staphylococcus aureus* ST1 aparece como un gen aislado o dentro de un contexto genomico conservado asociado a una transposasa IS3. La observacion central a documentar es el arreglo `IS3/transposase - 654 bp - seh`, comparando aislamientos locales de Uruguay con genomas publicos bovinos y comparadores no bovinos.

## 1. Datos locales generados por GridION

### 1.1 Entrada inicial

Se partio de FASTQ de Nanopore/GridION por barcode, ubicados en:

`secuencias_fastq/`

La asignacion local de barcodes a cepas esta en:

`metadata/barcode_muestras.tsv`

Barcodes asignados:

- `barcode01` a `barcode23`: 23 muestras asignadas.
- `barcode24`: sin asignar.

Las muestras locales asignadas fueron:

`cepa_17_barcode01`, `cepa_18_barcode02`, `cepa_21_barcode03`, `cepa_27_barcode04`, `cepa_28_barcode05`, `cepa_30_barcode06`, `cepa_35_barcode07`, `cepa_38_barcode08`, `cepa_52_barcode09`, `cepa_53_barcode10`, `cepa_58_barcode11`, `cepa_78_barcode12`, `cepa_84_barcode13`, `cepa_91_barcode14`, `cepa_94_barcode15`, `cepa_98_barcode16`, `cepa_101_barcode17`, `cepa_103_barcode18`, `cepa_107_barcode19`, `cepa_108_barcode20`, `cepa_202_barcode21`, `cepa_205_barcode22`, `cepa_207_barcode23`.

### 1.2 Filtrado de lecturas

Script usado:

`scripts/02_filter_filtlong.sh`

Entrada:

`secuencias_fastq/barcodeXX.fastq` o `secuencias_fastq/barcodeXX.fastq.gz`

Salida:

`results/filtered_fastq/<sample>.filtered.fastq.gz`

Parametros usados por defecto en el script:

- `MIN_LENGTH=1000`
- `KEEP_PERCENT=90`
- `TARGET_BASES=500000000`

Comando base aplicado por muestra:

```bash
filtlong \
  --min_length 1000 \
  --keep_percent 90 \
  --target_bases 500000000 \
  input.fastq(.gz) | gzip > results/filtered_fastq/<sample>.filtered.fastq.gz
```

### 1.3 Ensamblado

Script usado:

`scripts/03_assemble_flye.sh`

Entrada:

`results/filtered_fastq/<sample>.filtered.fastq.gz`

Salida:

`results/flye/<sample>/assembly.fasta`

Comando base:

```bash
flye \
  --nano-raw results/filtered_fastq/<sample>.filtered.fastq.gz \
  --out-dir results/flye/<sample> \
  --threads 4
```

Version recuperada desde logs:

- Flye `2.9.6-b1802`

### 1.4 Pulido del ensamblado

Script usado:

`scripts/04_polish_medaka.sh`

Entrada:

- Lecturas filtradas: `results/filtered_fastq/<sample>.filtered.fastq.gz`
- Ensamblado Flye: `results/flye/<sample>/assembly.fasta`

Salida:

`results/medaka/<sample>/consensus.fasta`

Comando base:

```bash
medaka_consensus \
  -i results/filtered_fastq/<sample>.filtered.fastq.gz \
  -d results/flye/<sample>/assembly.fasta \
  -o results/medaka/<sample> \
  -t 4 \
  -m r1041_e82_400bps_sup_v5.2.0
```

Version recuperada desde logs:

- Medaka `2.1.1`

Modelo usado:

- `r1041_e82_400bps_sup_v5.2.0`

### 1.5 Control de especie por ANI

Los consensos pulidos fueron evaluados contra un panel de referencias de especies de *Staphylococcus* mediante ANI. La tabla resumida del pipeline local esta en:

`results/reports/pipeline_summary.tsv`

Esta tabla contiene por muestra: metricas de lectura cruda, lectura filtrada, ensamblado Flye, consenso Medaka, especie mas cercana por ANI, porcentaje ANI y referencia mas cercana.

Resultado general local:

- 23 genomas locales procesados.
- 17 fueron clasificados como *Staphylococcus aureus*.
- 5 fueron clasificados como *Staphylococcus chromogenes*.
- 1 fue clasificado como *Staphylococcus agnetis*.

### 1.6 MLST local

Script usado:

`scripts/25_run_mlst.R`

Salida:

`results/mlst/mlst_summary.tsv`

Herramienta:

- `mlst` v2.33.1

Resultado en los 17 *S. aureus* locales:

- ST1: 7 aislamientos.
- ST2187: 5 aislamientos.
- ST188: 3 aislamientos.
- ST20: 1 aislamiento.
- Perfil completo pero sin ST asignado: 1 aislamiento.

Aislamientos locales ST1 usados como set principal Uruguay:

- `cepa_17_barcode01`
- `cepa_21_barcode03`
- `cepa_30_barcode06`
- `cepa_52_barcode09`
- `cepa_98_barcode16`
- `cepa_107_barcode19`
- `cepa_202_barcode21`

Comparador local especial no-ST1:

- `cepa_18_barcode02`, ST2187, *S. aureus*, `seh+`, con modulo IS3-spacer-`seh` comparable.

## 2. Anotacion de genomas locales

Herramienta:

- Bakta v1.11.4

Base de datos Bakta:

`/Volumes/JM/bakta_db/db`

Ambiente usado:

`.micromamba/envs/gridion_bakta`

Comando general usado para anotacion local:

```bash
bakta \
  --db /Volumes/JM/bakta_db/db \
  --output results/bakta/<sample> \
  --prefix <sample> \
  --threads 2-4 \
  --genus Staphylococcus \
  --skip-ori \
  --skip-plot \
  --force \
  results/medaka/<sample>/consensus.fasta
```

Archivos de salida usados para este paper:

- `results/bakta/<sample>/<sample>.tsv`
- `results/bakta/<sample>/<sample>.gff3`
- `results/bakta/<sample>/<sample>.gbff`
- `results/bakta/<sample>/<sample>.fna`
- `results/bakta/<sample>/<sample>.faa`
- `results/bakta/<sample>/<sample>.ffn`
- `results/bakta/<sample>/<sample>.json`

Dependencias reportadas por Bakta en logs:

- Python 3.10.20
- tRNAscan-SE v2.0.12
- Aragorn v1.2.41
- CMscan v1.1.5
- PilerCR v1.6.0
- Pyrodigal v3.7.1
- AMRFinderPlus v4.2.7
- Pyhmmer v0.12.1
- Diamond v2.2.0

## 3. Genomas publicos usados para el paper seh-ST1

### 3.1 Referencia bovina ST1 23EV612

Referencia incluida:

- `23EV612`
- Accession usado en la tabla de locus: `CP160024`
- Pais: Nueva Zelanda
- Hospedero/fuente: bovino, leche/mastitis
- ST: ST1
- Estado: `seh+`

Anotacion Bakta:

`results/voss_2025_msphere_st1/bakta/23EV612/23EV612.tsv`

### 3.2 Voss 2025, Nueva Zelanda, ST1 bovinos

Se trabajo con el proyecto Voss 2025 / PRJNA1130542. Se identifico un conjunto grande de 196 runs bovinos `seh+`:

`results/voss_2025_msphere_st1/metadata/voss_2025_prjna1130542_bovine_seh_positive_196_runs.txt`

Para la fase piloto del paper se seleccionaron 20 ST1 bovinos `seh+`:

`metadata/voss_2025_phase1_pilot_20_bovine_seh_positive_runs.txt`

Descarga de FASTQ:

Script:

`scripts/51_download_voss_2025_fastqs_from_ena.py`

Salida:

`results/voss_2025_msphere_st1/download/phase1_pilot_fastq`

Ensamblado de los 20 runs piloto:

Script:

`scripts/54_assemble_voss_phase1_pilot_spades.sh`

Anotacion Bakta:

Script:

`scripts/55_annotate_voss_phase1_pilot_bakta.sh`

Salida:

`results/voss_2025_msphere_st1/bakta/phase1_pilot/<run>/<run>.tsv`

Los 20 Voss/Nueva Zelanda incluidos en el analisis de locus `seh` fueron:

- `SRR29759017`
- `SRR29759131`
- `SRR29759077`
- `SRR29759140`
- `SRR29758407`
- `SRR29758914`
- `SRR29758790`
- `SRR29758869`
- `SRR29758872`
- `SRR29758886`
- `SRR29758882`
- `SRR29758893`
- `SRR29758539`
- `SRR29758423`
- `SRR29758876`
- `SRR29758644`
- `SRR29758888`
- `SRR29758568`
- `SRR29758702`
- `SRR29758696`

### 3.3 Genomas publicos ST1 bovinos de China

Se incluyeron genomas ST1 de China asociados a leche/bulk tank milk:

Archivo de accessions:

`metadata/seh_st1_bovine_china_pending_accessions.tsv`

Genomas evaluados:

- `GCF_051259035.1`
- `GCF_051990345.1`
- `GCF_051990445.1`
- `GCF_051990565.1`

En el resumen de locus:

- `GCF_051990345.1`, `GCF_051990445.1` y `GCF_051990565.1` tuvieron locus completo recuperable con IS3 y `seh`.
- `GCF_051259035.1` tuvo `seh` en borde de contig, por lo que se marco como `seh_at_contig_edge`.

Anotacion Bakta:

`results/public_context_regional/bakta/<accession>/<accession>.tsv`

### 3.4 Genomas ST1 bovinos de Australia

Se reviso PRJNA323745, asociado a leche/leche filtrada de Australia. Se encontraron 2 genomas ST1 y ambos fueron `seh+` con modulo completo:

- `GCA_001680935.1`, strain `Sa12-002`, bovine milk, Australia, 2012.
- `GCA_001681155.1`, strain `Sa14-001`, bovine milk filter, Australia, 2014.

Archivo resumen:

`results/st1_negative_search/prjna323745_australia_raw_milk/seh_screen/australia_st1_seh_status.tsv`

Estado:

- 2/2 ST1 Australia: `seh+`.
- Modulo `seh`/IS3 detectado con cobertura completa.

Estos genomas son candidatos para sumarse al set bovino extendido o a tabla suplementaria, segun el diseno final de figuras.

## 4. Busquedas de ST1 seh-negativos y controles negativos

Se intento encontrar un ST1 `seh-` para usar como control negativo dentro del mismo linaje.

### 4.1 Busqueda regional/publica ya descargada

Archivo:

`results/st1_negative_search/existing_regional_st1_seh_screen/st1_seh_status.tsv`

Resultado:

- 14 ST1 evaluados.
- 14/14 fueron `seh+`.

### 4.2 Canada PRJNA609123

Se revisaron 30 ensamblados bovinos/mastitis de Canada.

Resultado:

- No se identificaron ST1.
- No aportaron control ST1 `seh-`.

Carpeta:

`results/st1_negative_search/prjna609123_bovine_mastitis/`

### 4.3 Pakistan PRJNA854047

Se revisaron 5 ensamblados de leche bovina/bufalina de Pakistan.

Resultado:

- No se identificaron ST1.
- No aportaron control ST1 `seh-`.

Carpeta:

`results/st1_negative_search/prjna854047_pakistan_bovine_milk/`

### 4.4 Meroni 2026, bovine mastitis, Italia

Se descargaron y revisaron genomas del trabajo Meroni 2026 / Antibiotics 15:98.

Metadata:

`metadata/seh_paper_context_meroni_2026_bovine_mastitis.tsv`

Resultado:

- No se encontraron ST1.
- No se detecto `seh` en ese set.
- No se incluyo como set principal del paper `seh` ST1.

### 4.5 ST1 humanos de Voss anotados como seh-negativos

Se revisaron dos candidatos humanos ST1 inicialmente sugeridos como `seh=0`:

- `SRR5714674`
- `SRR5714677`

Resultado:

- Ambos confirmados como ST1 por MLST.
- No fueron controles `seh-` limpios.
- Mostraron evidencia de locus parcial/truncado o baja cobertura en `seh`, con region IS3/spacer presente.

Archivo resumen:

`results/st1_negative_search/voss_human_st1_seh_negative/seh_module_screen/human_st1_candidate_status_summary.tsv`

Conclusion:

- No usar como ST1 `seh-` limpios.
- Se pueden mencionar solo como evidencia exploratoria de locus incompleto, si fuera necesario.

### 4.6 Busqueda amplia NCBI de genomas etiquetados como ST1

Se uso NCBI Datasets para buscar genomas de *S. aureus* asociados a ST1.

Herramienta:

- NCBI Datasets CLI v18.29.1

Consulta principal:

```bash
datasets summary genome taxon "Staphylococcus aureus" --search ST1 --limit 500 --as-json-lines
```

Resultados:

- 500 registros iniciales.
- Filtrado por regex para evitar falsos positivos tipo ST105.
- 94 candidatos exactos descargados.
- 91/94 confirmados como ST1 por MLST local.
- 91/91 ST1 confirmados fueron `seh+` completos o casi completos.
- 0 ST1 `seh-` limpios encontrados.

Archivos:

- `results/st1_negative_search/ncbi_st1_broad_search_summary.jsonl`
- `results/st1_negative_search/ncbi_st1_broad_exact_candidates.tsv`
- `results/st1_negative_search/ncbi_st1_broad/mlst_screen/mlst_summary.tsv`
- `results/st1_negative_search/ncbi_st1_broad/seh_module_screen/st1_seh_negative_search_summary.tsv`

Resultado del screen:

- `seh`: 100% cobertura en 91/91.
- Identidad minima de `seh`: 99.862%.
- Modulo 2009 bp: 100% cobertura en 91/91.
- Identidad minima del modulo 2009 bp: 99.9%.

## 5. Comparadores ST1 no bovinos seleccionados

De los 91 ST1 publicos `seh+`, se seleccionaron 12 comparadores no bovinos para no sobrecargar el analisis principal. Criterios:

- Calidad de ensamblado.
- Metadata disponible.
- Diversidad de pais.
- Diversidad de hospedero/fuente.
- Presencia completa de `seh` y modulo IS3-spacer-`seh`.

Archivo:

`results/st1_negative_search/selected_12_non_bovine_st1_comparators/selected_12_non_bovine_st1_comparators.tsv`

Comparadores seleccionados:

1. `GCA_024360105.1` - humano, feces, Netherlands, 2008.
2. `GCA_024360085.1` - humano, blood culture, Netherlands, 2014.
3. `GCA_024360145.1` - humano, feces, Netherlands, 2008.
4. `GCA_030734435.1` - perro, anterior nares, Australia, 2016.
5. `GCA_030725665.1` - perro, skin lesion, Australia, 2018.
6. `GCA_029415515.1` - asociado a `Sus scrofa`, Spain, 2021.
7. `GCA_054561055.1` - humano, pleural fluid, South Korea, 2024.
8. `GCA_054558875.1` - humano, whole blood, South Korea, 2024.
9. `GCA_042841285.1` - humano, skin/soft tissue, China Shanghai, 2020.
10. `GCA_042841385.1` - humano, urine, China Shanghai, 2017.
11. `GCA_042840485.1` - humano, sputum, China Shanghai, 2018.
12. `GCA_042841405.1` - humano, secretion, China Shanghai, 2008.

Estado Bakta:

- 12/12 comparadores no bovinos anotados con Bakta.

Extraccion de locus `seh` en los 12 comparadores no bovinos:

- Carpeta: `results/st1_negative_search/selected_12_non_bovine_st1_comparators/seh_locus_context/`
- Resumen: `selected_12_non_bovine_seh_locus_summary.tsv`
- Features: `selected_12_non_bovine_seh_locus_features.tsv`
- Flancos: `selected_12_non_bovine_seh_flanks_10kb.fasta` y `selected_12_non_bovine_seh_flanks_20kb.fasta`
- Spacer: `selected_12_non_bovine_is3_seh_between_features.fasta`
- Tabla spacer: `selected_12_non_bovine_is3_seh_intergenic_summary.tsv`

Resultado:

- 12/12 comparadores no bovinos ST1 fueron `seh+`.
- 12/12 tuvieron una transposasa IS3 cercana.
- 12/12 tuvieron distancia coordenada IS3-`seh` de 654 bp.
- 12/12 tuvieron una secuencia intergenica estricta de 653 nt.

## 6. Extraccion y analisis del locus seh

### 6.1 Manifest del set principal

Archivo:

`metadata/seh_st1_bovine_accessions.tsv`

Incluye:

- 7 ST1 locales Uruguay.
- Referencia 23EV612.
- Genomas bovinos publicos de Nueva Zelanda y China.
- 20 ST1 bovinos piloto de Voss 2025.

### 6.2 Extraccion del locus

Script:

`scripts/48_extract_seh_st1_bovine_loci.py`

Salida:

`results/seh_st1_bovine/seh_locus_summary.tsv`

Campos principales:

- `sample_id`
- `dataset`
- `country`
- `host`
- `source`
- `seh_contig`
- `seh_start`
- `seh_end`
- `seh_strand`
- `nearest_is3_locus_tag`
- `nearest_is3_product`
- `nearest_is3_strand`
- `nearest_is3_coordinate_gap_bp`
- `mobile_signature`
- `status`

Resumen actual:

- 33 loci `seh+` evaluados en el set principal.
- 31 con locus completo y estado `ok`.
- 2 con `seh` en borde de contig (`seh_at_contig_edge`).

Distribucion por dataset en `seh_locus_summary.tsv`:

- `local_bovine`: 7
- `voss_2025_reference`: 1
- `public_bovine`: 5
- `voss_2025_phase1_pilot`: 20

### 6.3 Extraccion de flancos y region intergenica IS3-seh

Script:

`scripts/58_extract_seh_flanks_and_intergenic.py`

Salidas:

- `results/seh_st1_bovine/flanks/seh_flanks_10kb.fasta`
- `results/seh_st1_bovine/flanks/seh_flanks_20kb.fasta`
- `results/seh_st1_bovine/flanks/is3_seh_between_features.fasta`
- `results/seh_st1_bovine/flanks/is3_seh_intergenic_summary.tsv`

Resultado clave:

- 31 loci con IS3 y `seh` completos y medibles.
- 31/31 tuvieron distancia coordenada IS3-`seh` de 654 bp.
- La secuencia estrictamente entre features fue de 653 nt en 31/31.

Nota de interpretacion:

- La distancia "654 bp" corresponde al gap coordenado entre fin/inicio de features.
- La secuencia intergenica extraida entre features mide 653 nt por convencion de coordenadas inclusivas.

### 6.4 Comparacion de spacer IS3-seh

Script:

`scripts/59_compare_is3_seh_spacers.py`

Salida:

`results/seh_st1_bovine/flanks/is3_seh_spacer_identity_vs_23EV612.tsv`

Objetivo:

- Comparar la region intergenica IS3-`seh` contra la referencia 23EV612.

### 6.5 BLAST de seh y modulo IS3-spacer-seh

Herramienta:

- BLAST+ / `blastn` v2.16.0+

Consultas usadas:

- `results/seh_st1_bovine/meroni_2026_seh_context_screen/queries/23EV612_seh.fasta`
- `results/seh_st1_bovine/meroni_2026_seh_context_screen/queries/23EV612_is3_seh_spacer.fasta`
- `results/st1_negative_search/prjna323745_australia_raw_milk/seh_screen/queries/23EV612_seh_spacer_IS3_2009bp.fasta`

Metricas registradas:

- Porcentaje de identidad.
- Longitud alineada.
- Cobertura de query.
- Contig.
- Coordenadas en sujeto.
- E-value.
- Bitscore.

### 6.6 Comparacion de sintenia ST1 bovino, ST1 no bovino y ST2187

Se genero una comparacion normalizada del contexto de `seh`, orientando todos los loci como `IS3 -> spacer -> seh` para comparar los genes flanqueantes en una misma direccion biologica.

Carpeta:

`results/seh_st1_bovine/synteny_comparison/`

Archivos generados:

- `combined_seh_synteny_summary.tsv`
- `combined_seh_synteny_features_normalized.tsv`
- `combined_seh_synteny_group_conservation.tsv`
- `representative_IS3_seh_synteny.svg`

Figuras actuales para el manuscrito:

- `results/seh_st1_bovine/figures/figure1_bovine_ST1_IS3_seh_synteny.svg`
- `results/seh_st1_bovine/figures/figure2_cross_host_ST1_ST2187_IS3_seh_synteny.svg`
- `results/seh_st1_bovine/figures/figure3_flanking_context_conservation_by_group.svg`
- `results/seh_st1_bovine/figures/figureS1_all_loci_IS3_seh_gap_overview.svg`
- `results/seh_st1_bovine/figures/figure_captions_current_stage.txt`

Version mejorada con R/gggenes:

- Script: `scripts/67_make_seh_synteny_figures_gggenes.R`
- Carpeta: `results/seh_st1_bovine/figures_gggenes/`
- Figure 1: `figure1_bovine_ST1_IS3_seh_synteny_gggenes.pdf/png/svg`
- Figure 2: `figure2_cross_host_ST1_ST2187_IS3_seh_synteny_gggenes.pdf/png/svg`
- Figure 3: `figure3_flanking_context_conservation_by_group_ggplot.pdf/png/svg`
- Figure S1: `figureS1_all_loci_IS3_seh_gap_overview_ggplot.pdf/png/svg`
- Captions: `figure_captions_gggenes.txt`

Nota: las figuras exploratorias SVG hechas manualmente quedan como borradores. Para el manuscrito se recomienda usar la version `figures_gggenes`, porque controla mejor flechas, etiquetas y exportacion vectorial.

Contenido:

- `combined_seh_synteny_summary.tsv`: resumen por genoma con coordenadas de `seh`, coordenadas de IS3, distancia, orientacion normalizada, genes flanqueantes y score de conservacion contra 23EV612.
- `combined_seh_synteny_features_normalized.tsv`: tabla larga de features codificantes en la region, con posicion normalizada y categoria (`IS3`, `seh`, `mobile`, `gene`).
- `combined_seh_synteny_group_conservation.tsv`: resumen por grupo del score de similitud de genes flanqueantes contra la referencia 23EV612.
- `representative_IS3_seh_synteny.svg`: figura esquematica con representantes bovinos, no bovinos y ST2187.

Resultado resumido:

- Se integraron 44 loci con `seh` e IS3 medible.
- Todos los grupos evaluados mantuvieron el modulo central IS3-spacer-`seh`.
- Los ST1 bovinos de Nueva Zelanda fueron los mas similares a 23EV612 en contexto extendido.
- Los ST1 no bovinos conservaron el modulo central y parte del contexto inmediato, pero mostraron variacion en los bordes.
- El comparador ST2187 local tambien conservo el modulo central y parte del contexto, apoyando la hipotesis de un bloque movil o recombinable.

## 7. Comparador ST2187 local

Se identifico que `cepa_18_barcode02`, un *S. aureus* ST2187 local, es `seh+` y conserva el modulo central IS3-spacer-`seh`.

Scripts/carpetas:

- `scripts/62_screen_local_nonst1_aureus_seh_context.py`
- `scripts/63_compare_st1_st2187_seh_module.py`
- `scripts/64_render_st2187_synteny_svg.py`
- `scripts/65_formalize_st2187_comparison_levels.py`
- `results/seh_st1_bovine/st2187_comparator/`

Uso propuesto:

- No forma parte del set ST1 principal.
- Se usa como comparador especial para evaluar si el modulo puede aparecer fuera de ST1.

Comparacion conceptual definida:

- Nucleo minimo: spacer de aproximadamente 654 bp + `seh`.
- Modulo movil: IS3 + spacer + `seh`.
- Contexto extendido: `seh +/- 20 kb`.

## 8. Herramientas y versiones confirmadas

Herramientas principales:

- Filtlong: usado para filtrado; version no recuperada en esta sesion, parametros documentados en `scripts/02_filter_filtlong.sh`.
- Flye `2.9.6-b1802`.
- Medaka `2.1.1`.
- Modelo Medaka: `r1041_e82_400bps_sup_v5.2.0`.
- Bakta `1.11.4`.
- Bakta DB: `/Volumes/JM/bakta_db/db`.
- MLST `2.33.1`.
- BLAST+ / blastn `2.16.0+`.
- NCBI Datasets CLI `18.29.1`.
- SPAdes: usado para ensamblar FASTQ publicos de Voss; version no recuperada en esta bitacora.
- Python: Bakta reporto Python `3.10.20` en el entorno de anotacion.
- R: usado para scripts locales de MLST/tablas/figuras; version no recuperada en esta bitacora.

Dependencias Bakta reportadas:

- tRNAscan-SE `v2.0.12`
- Aragorn `v1.2.41`
- CMscan `v1.1.5`
- PilerCR `v1.6.0`
- Pyrodigal `v3.7.1`
- AMRFinderPlus `v4.2.7`
- Pyhmmer `v0.12.1`
- Diamond `v2.2.0`

## 9. Archivos clave para retomar el analisis en otro chat

Entrada local:

- `metadata/barcode_muestras.tsv`
- `results/reports/pipeline_summary.tsv`
- `results/mlst/mlst_summary.tsv`

Set principal paper `seh` ST1:

- `metadata/seh_st1_bovine_accessions.tsv`
- `results/seh_st1_bovine/seh_locus_summary.tsv`
- `results/seh_st1_bovine/seh_locus_features.tsv`
- `results/seh_st1_bovine/flanks/is3_seh_intergenic_summary.tsv`
- `results/seh_st1_bovine/flanks/is3_seh_spacer_identity_vs_23EV612.tsv`
- `results/seh_st1_bovine/flanks/seh_flanks_10kb.fasta`
- `results/seh_st1_bovine/flanks/seh_flanks_20kb.fasta`

Genomas Voss/Nueva Zelanda:

- `results/voss_2025_msphere_st1/metadata/voss_2025_prjna1130542_bovine_seh_positive_196_runs.txt`
- `metadata/voss_2025_phase1_pilot_20_bovine_seh_positive_runs.txt`
- `results/voss_2025_msphere_st1/bakta/phase1_pilot/`
- `results/voss_2025_msphere_st1/bakta/23EV612/`

Busqueda ST1 `seh-`:

- `results/st1_negative_search/ncbi_st1_broad/seh_module_screen/st1_seh_negative_search_summary.tsv`
- `results/st1_negative_search/existing_regional_st1_seh_screen/st1_seh_status.tsv`
- `results/st1_negative_search/voss_human_st1_seh_negative/seh_module_screen/human_st1_candidate_status_summary.tsv`

Comparadores no bovinos:

- `results/st1_negative_search/selected_12_non_bovine_st1_comparators/selected_12_non_bovine_st1_comparators.tsv`
- `results/st1_negative_search/selected_12_non_bovine_st1_comparators/fasta/`
- `results/st1_negative_search/selected_12_non_bovine_st1_comparators/bakta/`

Comparador ST2187:

- `results/seh_st1_bovine/st2187_comparator/`

Dashboard/tabla metadata:

- `results/seh_st1_bovine/dashboard/seh_st1_bovine_dashboard.html`
- `results/seh_st1_bovine/tables/genomes_used_uruguay_newzealand_china_metadata.tsv`
- `results/seh_st1_bovine/tables/genomes_used_uruguay_newzealand_china_metadata.md`

## 10. Estado biologico resumido al corte

Hallazgo central:

- En 31/31 loci evaluables del set principal ST1 bovino `seh+`, la distancia coordenada entre transposasa IS3 y `seh` fue de 654 bp.
- La region intergenica estricta extraida fue de 653 nt.
- El patron se observo en ST1 locales de Uruguay, referencia 23EV612, ST1 bovinos de Nueva Zelanda y ST1 bovinos publicos de China.
- Dos loci adicionales fueron `seh+` pero quedaron en borde de contig, por lo que no se pudo medir todo el contexto.

Interpretacion de trabajo:

- `seh` en ST1 bovino no aparece como un gen aislado al azar.
- El gen se encuentra embebido en un modulo conservado asociado a IS3.
- Esto sugiere herencia de un locus estable asociado al linaje o adquisicion/movilizacion mediada por elemento movil en un ancestro o sublinaje relacionado.
- La presencia de un modulo similar en ST2187 local abre la posibilidad de recombinacion o movilidad fuera de ST1.

Diseno recomendado del paper:

- Figura principal: ST1 bovinos Uruguay + Nueva Zelanda + China + referencia 23EV612.
- Figura o panel suplementario: Australia ST1 bovinos, ST1 no bovinos seleccionados, y ST2187 local.
- Tabla suplementaria: todos los ST1 publicos `seh+` evaluados, incluyendo los 91 ST1 confirmados por MLST en la busqueda amplia NCBI.

## 11. Proximos pasos pendientes

1. Anotar con Bakta los 2 ST1 bovinos de Australia para poder incorporarlos tambien al flujo GFF/Panaroo.
2. Correr el arbol filogenomico/core-genome para distinguir conservacion por linaje vs convergencia/movilidad.
3. Cruzar el arbol con el estado del locus: `ok`, `seh_at_contig_edge`, `module_present_by_blast_not_reannotated`.
4. Pulir la tabla final de loci con: sample/accession, ST, host, source, country, year, contig, coordenadas `seh`, coordenadas IS3, distancia, orientacion, estado completo/truncado.

## 12. Set filogenomico armado

Se preparo un set de trabajo para filogenomica en:

- `results/seh_st1_bovine/phylogenomics_set/seh_st1_phylogenomics_set.tsv`
- `results/seh_st1_bovine/phylogenomics_set/assemblies/`
- `results/seh_st1_bovine/phylogenomics_set/gff3/`

Script reproducible:

- `scripts/68_build_seh_phylogenomics_set.py`

Composicion actual:

- 48 genomas totales.
- 47 ST1 y 1 ST2187 local como comparador especial.
- 33 ST1 bovinos primarios: Uruguay, referencia 23EV612, Nueva Zelanda piloto Voss 2025, China/NZ publicos.
- 12 ST1 no bovinos seleccionados como comparadores.
- 2 ST1 bovinos de Australia agregados como comparadores geograficos.
- 48/48 FASTA disponibles.
- 46/48 GFF3 disponibles.
- Los 2 GFF3 faltantes corresponden a Australia: `GCA_001680935.1` y `GCA_001681155.1`.

Scripts preparados:

- `scripts/69_annotate_australia_st1_bakta.sh`: anota los dos ST1 australianos con Bakta y reconstruye el set filogenomico.
- `scripts/70_run_panaroo_iqtree_seh_st1.sh`: corre Panaroo e IQ-TREE cuando esas herramientas esten disponibles en el ambiente.

Ambiente para filogenomica/pangenoma:

- `gridion_pangenome_pip`
- Panaroo 1.6.1
- MAFFT v7.526 (2024/Apr/26)
- IQ-TREE 3.1.2
- Python 3.10.20

Archivo de versiones:

- `results/seh_st1_bovine/phylogenomics_set/panaroo_iqtree_versions.txt`

## 13. Figura del arbol core-genome

Se genero una figura profesional del arbol core-genome en R usando `ggplot2` y un parser Newick local, sin depender de `ggtree/ape`.

Script reproducible:

- `scripts/71_plot_seh_core_tree_R.R`

Carpeta de salida:

- `results/seh_st1_bovine/phylogenomics_set/tree_figures_R/`

Archivos principales:

- `figure4_core_genome_tree_cladogram_ST1_ST2187.pdf`
- `figure4_core_genome_tree_cladogram_ST1_ST2187.svg`
- `figure4_core_genome_tree_cladogram_ST1_ST2187.png`
- `figure4_core_genome_tree_phylogram_ST1_ST2187.pdf`
- `figure4_core_genome_tree_phylogram_ST1_ST2187.svg`
- `figure4_core_genome_tree_phylogram_ST1_ST2187.png`
- `figure4_core_genome_tree_tip_order.tsv`
- `figure4_core_genome_tree_caption.txt`

Recomendacion:

- Usar el cladograma como figura principal porque muestra mejor la topologia y la relacion entre grupos.
- Usar el phylogram como suplementaria o control, porque conserva las longitudes de rama reales y muestra la rama larga de ST2187.

## 14. Integracion final locus + arbol

Se realizo extraccion formal del locus `seh` directamente desde los TSV de Bakta para los 48 genomas del set filogenomico, incluyendo los 2 ST1 bovinos de Australia.

Script reproducible:

- `scripts/72_build_final_locus_tree_table.py`

Tablas generadas:

- `results/seh_st1_bovine/final_tables/final_genome_locus_tree_table.tsv`
- `results/seh_st1_bovine/final_tables/australia_formal_seh_locus_summary.tsv`
- `results/seh_st1_bovine/final_tables/supplementary_table_genomes_loci_tree.tsv`

Resultado final:

- 48 genomas evaluados.
- 48/48 `seh+`.
- 46/48 con locus formalmente completo y distancia IS3-`seh` de 654 bp.
- 46/48 con region estricta entre features de 653 nt.
- 2/48 en borde de contig: `GCF_041729565.1` y `GCF_051259035.1`.
- Los 2 ST1 bovinos de Australia quedaron confirmados por Bakta:
  - `GCA_001680935.1`: `ok`, IS3-`seh` 654 bp, region intergenica 653 nt.
  - `GCA_001681155.1`: `ok`, IS3-`seh` 654 bp, region intergenica 653 nt.

La figura del arbol se regenero para usar el estado formal del locus cuando esta tabla final existe; por eso Australia queda como locus completo en la banda de estado.

## 15. Cruce arbol + sintenia y borrador de Resultados

Se cruzaron la filogenia core-genome, la tabla formal de locus y la sintenia comparativa.

Script reproducible:

- `scripts/73_interpret_tree_vs_synteny.py`

Archivos generados:

- `results/seh_st1_bovine/final_tables/tree_synteny_interpretation_summary.tsv`
- `results/seh_st1_bovine/final_tables/tree_tip_order_blocks.tsv`
- `results/seh_st1_bovine/manuscript_results_draft.md`

Interpretacion al corte:

- El modulo IS3-654 bp-`seh` aparece en multiples fondos del arbol, no solo en un clado local uruguayo.
- Los 7 ST1 bovinos uruguayos forman un cluster local, todos con locus completo y gap 654 bp.
- Los ST1 bovinos de Nueva Zelanda forman un bloque bovino amplio con 23EV612; uno queda en borde de contig.
- Los ST1 bovinos de China forman un bloque propio; uno queda en borde de contig.
- Los 2 ST1 bovinos de Australia tienen locus completo con gap 654 bp.
- Los 12 ST1 no bovinos seleccionados tambien tienen locus completo con gap 654 bp.
- La cepa local ST2187 conserva el modulo completo con gap 654 bp, pero no cae dentro del cluster ST1 uruguayo.

Lectura biologica prudente:

- Los datos no prueban por si solos inserciones independientes recurrentes.
- Si apoyan que `seh` esta embebido en un modulo IS3-asociado altamente conservado, con contexto extendido variable.
- Esto es compatible con herencia de un locus accesorio estable en fondos ST1 relacionados y/o recombinacion/movilidad de un modulo conservado.

## 16. Figuras de sintenia actualizadas con Australia

Se integraron formalmente los 2 ST1 bovinos de Australia a las tablas combinadas de sintenia y se regeneraron las figuras `gggenes`.

Script nuevo:

- `scripts/74_add_australia_to_synteny_tables.py`

Tablas actualizadas:

- `results/seh_st1_bovine/synteny_comparison/combined_seh_synteny_summary.tsv`
- `results/seh_st1_bovine/synteny_comparison/combined_seh_synteny_features_normalized.tsv`
- `results/seh_st1_bovine/synteny_comparison/combined_seh_synteny_group_conservation.tsv`

Backups de las tablas previas:

- `combined_seh_synteny_summary.tsv.pre_australia_backup`
- `combined_seh_synteny_features_normalized.tsv.pre_australia_backup`
- `combined_seh_synteny_group_conservation.tsv.pre_australia_backup`

Figuras regeneradas:

- `results/seh_st1_bovine/figures_gggenes/figure1_bovine_ST1_IS3_seh_synteny_gggenes.pdf`
- `results/seh_st1_bovine/figures_gggenes/figure1_bovine_ST1_IS3_seh_synteny_gggenes.png`
- `results/seh_st1_bovine/figures_gggenes/figure1_bovine_ST1_IS3_seh_synteny_gggenes.svg`
- `results/seh_st1_bovine/figures_gggenes/figure3_flanking_context_conservation_by_group_ggplot.pdf`
- `results/seh_st1_bovine/figures_gggenes/figure3_flanking_context_conservation_by_group_ggplot.png`
- `results/seh_st1_bovine/figures_gggenes/figure3_flanking_context_conservation_by_group_ggplot.svg`

Resultado:

- `GCA_001680935.1`: modulo completo, IS3-`seh` 654 bp, Jaccard flanqueante vs 23EV612 = 0.765.
- `GCA_001681155.1`: modulo completo, IS3-`seh` 654 bp, Jaccard flanqueante vs 23EV612 = 0.714.
- Grupo Australia ST1 bovino: n=2, Jaccard medio vs 23EV612 = 0.740, gap IS3-`seh` = 654 bp.
- La Figura 1 ahora incluye Uruguay, Nueva Zelanda, China y Australia.
- La Figura 3 ahora incluye Australia como grupo separado.

## 17. Seccion Results con llamadas a figuras

Se transformo el borrador de resultados en una seccion de manuscrito con llamadas a figuras y tabla suplementaria.

Archivo:

- `results/seh_st1_bovine/manuscript_results_section.md`

Estructura:

- Comparative genome set and core-genome phylogeny
- The IS3-associated seh module is conserved across bovine ST1 genomes
- The central module is conserved beyond bovine ST1, but the extended context varies
- Phylogeny and synteny support a conserved mobile-element-associated locus
- Figure and table callouts

Numeracion propuesta:

- Fig. 1: sintenia ST1 bovino, Uruguay/NZ/China/Australia.
- Fig. 2: arbol core-genome coloreado por grupo y estado del locus.
- Fig. 3: comparacion ST1 no bovinos + ST2187.
- Fig. 4: conservacion del contexto extendido por grupo.
- Fig. S1: todos los loci evaluables IS3-`seh`.
- Table S1: metadata final integrada genoma/locus/arbol.

Tambien se corrigieron captions para que la numeracion sea consistente y para que el arbol ya no mencione Australia como pendiente de extraccion formal.

## 18. Figuras finales de paper en R

Se genero una version final y consistente de las cuatro figuras principales del manuscrito, en formato vectorial y raster, usando R.

Script:

- `scripts/75_make_final_paper_figures.R`

Carpeta de salida:

- `results/seh_st1_bovine/final_paper_figures/`

Figuras finales:

- `Figure1_core_genome_tree_locus_status.pdf/png/svg`: arbol core-genome con columnas laterales de ST, origen, pais, estado de `seh` y presencia del modulo IS3-654 bp-`seh`.
- `Figure2_bovine_ST1_seh_locus_synteny.pdf/png/svg`: sintenia del locus `seh` en ST1 bovinos de Uruguay, Nueva Zelanda, China y Australia, incluyendo 23EV612.
- `Figure3_cross_background_IS3_seh_module.pdf/png/svg`: comparacion cruzada de ST1 no bovinos y el comparador local ST2187, mostrando conservacion del modulo central y variacion de flancos.
- `Figure4_extended_flanking_context_conservation.pdf/png/svg`: conservacion del contexto extendido relativo a 23EV612 mediante similitud Jaccard por grupo.

Captions:

- `results/seh_st1_bovine/final_paper_figures/final_figure_captions.txt`

Notas de QA visual:

- La Figura 1 se reviso para evitar confundir `Non-bovine` con `bovine`; las fuentes no bovinas quedan separadas como human/dog/swine/non-bovine.
- La Figura 2 muestra el modulo IS3-654 bp-`seh` con bandas verticales y etiquetas legibles.
- La Figura 3 mantiene el foco en el modulo central y deja visible la variacion de genes flanqueantes.
- La Figura 4 fue ajustada para evitar superposicion de etiquetas en los rangos.

## 19. Figura suplementaria S1: distancia IS3-`seh`

Se genero una figura suplementaria para mostrar explicitamente la distribucion de distancias coordenadas entre la transposasa IS3 mas cercana y `seh` en todos los loci completos.

Script:

- `scripts/76_make_supplementary_distance_figure.R`

Archivos:

- `results/seh_st1_bovine/final_paper_figures/FigureS1_IS3_seh_coordinate_distance_distribution.pdf`
- `results/seh_st1_bovine/final_paper_figures/FigureS1_IS3_seh_coordinate_distance_distribution.png`
- `results/seh_st1_bovine/final_paper_figures/FigureS1_IS3_seh_coordinate_distance_distribution.svg`

Resultado:

- Loci completos incluidos: n=46.
- Loci excluidos por borde de contig/incompletos: n=2.
- Todos los loci completos tuvieron un gap coordenado IS3-`seh` de 654 bp.
- Todos los loci completos tuvieron una secuencia estrictamente inter-feature de 653 nt.

La leyenda de Figure S1 fue agregada a:

- `results/seh_st1_bovine/final_paper_figures/final_figure_captions.txt`

## 20. Tabla suplementaria GT de genomas usados

Se genero una tabla tipo paper con R y el paquete `gt`, usando el set final de 48 genomas incluidos en el analisis comparativo.

Script:

- `scripts/77_make_gt_genomes_used_table.R`

Fuente:

- `results/seh_st1_bovine/tables/all_genomes_used_minimal_metadata.tsv`

Archivos generados:

- `results/seh_st1_bovine/tables/TableS1_genomes_used_minimal_metadata_gt.html`
- `results/seh_st1_bovine/tables/TableS1_genomes_used_minimal_metadata_gt.rtf`
- `results/seh_st1_bovine/tables/TableS1_genomes_used_minimal_metadata_gt.tex`
- `results/seh_st1_bovine/tables/TableS1_genomes_used_minimal_metadata_gt.png`
- `results/seh_st1_bovine/tables/TableS1_genomes_used_minimal_metadata_gt_cropped.png`

Contenido:

- ID de genoma/aislado.
- ST.
- Accession/run.
- Grupo/dataset.
- Año.
- Origen/fuente de muestra.
- Pais/localidad.
- Especie.

Los grupos se muestran con encabezados y conteos: Uruguay ST1 bovino, comparador Uruguay ST2187, ST1 bovino Nueva Zelanda, ST1 bovino China, ST1 bovino Australia y ST1 no bovino.

## 21. Seccion de reproducibilidad: herramientas, versiones y parametros

Se preparo una seccion breve para Materiales y Metodos con versiones confirmadas y parametros clave del flujo bioinformatico.

Archivo:

- `results/seh_st1_bovine/manuscript_methods/software_versions_reproducibility.md`

Incluye:

- FastQC v0.12.1.
- SeqKit v2.13.0.
- Filtlong v0.3.1.
- Flye v2.9.6-b1802.
- Medaka v2.1.1 y modelo `r1041_e82_400bps_sup_v5.2.0`.
- Bakta v1.11.4 y base local `/Volumes/JM/bakta_db/db`.
- `mlst` v2.33.1.
- BLAST+ / `blastn` v2.16.0+.
- NCBI Datasets CLI v18.29.1.
- Panaroo v1.6.1.
- MAFFT v7.526.
- IQ-TREE v3.1.2.
- Python v3.10.20.
- R v4.5.1.

Tambien documenta parametros clave de Filtlong, Flye, Medaka, Panaroo e IQ-TREE.

## 22. Metodo para figuras de sintenia

Se preparo un parrafo especifico para Materiales y Metodos indicando con que herramienta se hicieron las figuras de sintenia.

Archivo:

- `results/seh_st1_bovine/manuscript_methods/synteny_figure_methods.md`

Contenido clave:

- Figuras de sintenia generadas con scripts propios en R.
- Paquetes usados: `gggenes` v0.6.0 y `ggplot2` v4.0.0.
- Entrada: anotaciones uniformes de Bakta.
- Las regiones se normalizaron para mostrar la transposasa IS3 mas cercana aguas arriba de `seh`.
- Script final: `scripts/75_make_final_paper_figures.R`.
