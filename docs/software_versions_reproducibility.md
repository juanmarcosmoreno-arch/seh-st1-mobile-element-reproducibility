### 2.X. Software versions and key parameters

All local analyses were performed with custom Bash, Python and R scripts maintained in the project `scripts/` directory. Raw Nanopore reads were assessed with FastQC v0.12.1 and SeqKit v2.13.0, with read statistics summarized using `seqkit stats -a -T`. Reads were filtered with Filtlong v0.3.1 using a minimum read length of 1,000 bp, retaining the best 90% of reads by quality and targeting up to 500 Mb per isolate (`--min_length 1000 --keep_percent 90 --target_bases 500000000`). Filtered reads from local Uruguayan isolates were assembled with Flye v2.9.6-b1802 using Nanopore raw-read mode (`--nano-raw`) and polished with Medaka v2.1.1 using model `r1041_e82_400bps_sup_v5.2.0`.

Genome annotation was performed uniformly with Bakta v1.11.4 using the local Bakta database located at `/Volumes/JM/bakta_db/db`. In silico multilocus sequence typing was performed with `mlst` v2.33.1. Public genome searches and downloads were performed with the NCBI Datasets CLI v18.29.1 and ENA/NCBI accessions recorded in the project metadata tables. Sequence similarity searches used BLAST+ v2.16.0+ where nucleotide-level locus comparisons were required. Figures and summary tables were generated with custom R scripts using R v4.5.1; synteny diagrams were drawn with `gggenes` v0.6.0 and `ggplot2` v4.0.0.

For the core-genome phylogenomic analysis, annotated GFF3 files were analyzed with Panaroo v1.6.1 using strict graph cleaning, invalid-gene removal, core-gene alignment generation and MAFFT v7.526 as the aligner (`--clean-mode strict --remove-invalid-genes -a core --aligner mafft`). The resulting core-gene alignment was analyzed with IQ-TREE v3.1.2 using ModelFinder (`-m MFP`), 1,000 ultrafast bootstrap replicates and 1,000 SH-aLRT replicates (`-bb 1000 -alrt 1000`). The best-fit substitution model selected by IQ-TREE was TN+F+I.

| Tool | Version used | Main purpose / key parameters |
|---|---:|---|
| FastQC | 0.12.1 | Raw-read quality assessment |
| SeqKit | 2.13.0 | Read/assembly statistics; `seqkit stats -a -T` |
| Filtlong | 0.3.1 | Nanopore read filtering; `--min_length 1000 --keep_percent 90 --target_bases 500000000` |
| Flye | 2.9.6-b1802 | Local Nanopore assembly; `--nano-raw` |
| Medaka | 2.1.1 | Assembly polishing; model `r1041_e82_400bps_sup_v5.2.0` |
| Bakta | 1.11.4 | Uniform genome annotation; local DB `/Volumes/JM/bakta_db/db` |
| mlst | 2.33.1 | In silico sequence typing |
| BLAST+ / blastn | 2.16.0+ | Nucleotide-level locus/module comparisons |
| NCBI Datasets CLI | 18.29.1 | Public genome search/download metadata |
| Panaroo | 1.6.1 | Pangenome/core-gene alignment; `--clean-mode strict --remove-invalid-genes -a core --aligner mafft` |
| MAFFT | 7.526 | Core-gene alignment backend used by Panaroo |
| IQ-TREE | 3.1.2 | Maximum-likelihood phylogeny; `-m MFP -bb 1000 -alrt 1000`; model TN+F+I |
| Python | 3.10.20 | Custom parsing, locus extraction and metadata integration scripts |
| R | 4.5.1 | Tables, summaries and figures |
| gggenes | 0.6.0 | Gene-arrow synteny diagrams |
| ggplot2 | 4.0.0 | Figure generation and statistical graphics |
