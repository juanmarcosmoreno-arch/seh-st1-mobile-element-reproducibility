# Reproducibility package: IS3-associated `seh` locus in ST1-associated *Staphylococcus aureus*

This folder contains the core scripts, metadata tables and intermediate outputs used to reproduce the analyses for the manuscript on the genomic context of `seh` in bovine-associated ST1 *Staphylococcus aureus* and selected comparator genomes.

The package intentionally does not include raw FASTQ files, full genome assemblies or Bakta annotation directories. Those files are large and should be deposited separately in a sequence archive or Zenodo/OSF if needed. The files included here document the analysis logic, parameters and derived tables needed to audit the manuscript results.

## Main Analysis Order

1. Local Nanopore/GridION read processing and annotation

   Scripts:
   - `scripts/01_qc_nanopore.sh`
   - `scripts/02_filter_filtlong.sh`
   - `scripts/03_assemble_flye.sh`
   - `scripts/04_polish_medaka.sh`
   - `scripts/05_qc_assembly.sh`
   - `scripts/06_annotate.sh`
   - `scripts/14_run_annotation_pipeline.sh`
   - `scripts/40_run_checkm2_for_paper_qc.sh`

   These scripts document the local processing workflow from Nanopore FASTQ files through Filtlong, Flye, Medaka, assembly QC, CheckM2 and Bakta annotation.

2. Public genome selection and registration

   Scripts:
   - `scripts/52_prepare_seh_st1_phase1.py`
   - `scripts/56_register_voss_phase1_pilot_in_seh_manifest.py`
   - `scripts/57_register_china_public_bovine_in_seh_manifest.py`
   - `scripts/60_screen_public_fastas_for_st1.py`
   - `scripts/69_annotate_australia_st1_bakta.sh`

   Key metadata:
   - `metadata/voss_2025_phase1_pilot_20_bovine_seh_positive_runs.txt`
   - `metadata/seh_st1_bovine_china_pending_accessions.tsv`
   - `metadata/public_context_accessions_regional_verified.tsv`
   - `tables/selected_12_non_bovine_st1_comparators.tsv`
   - `tables/st1_seh_negative_search_summary.tsv`

3. `seh` locus detection and extraction

   Scripts:
   - `scripts/48_extract_seh_st1_bovine_loci.py`
   - `scripts/58_extract_seh_flanks_and_intergenic.py`
   - `scripts/72_build_final_locus_tree_table.py`

   These scripts identify `seh`, find the nearest IS3-family transposase, calculate the IS3-`seh` coordinate gap, classify contig-edge loci and extract local flanking regions/spacer sequences.

   Key outputs:
   - `tables/final_genome_locus_tree_table.tsv`
   - `tables/supplementary_table_genomes_loci_tree.tsv`

4. Spacer and `seh` sequence identity

   Scripts:
   - `scripts/59_compare_is3_seh_spacers.py`
   - `scripts/78_compare_final_spacer_and_seh_identity.py`

   Key outputs:
   - `tables/final_spacer_seh_identity_vs_23EV612.tsv`
   - `tables/final_spacer_seh_identity_summary_vs_23EV612.tsv`

5. ST2187 and non-bovine comparator analyses

   Scripts:
   - `scripts/62_screen_local_nonst1_aureus_seh_context.py`
   - `scripts/63_compare_st1_st2187_seh_module.py`
   - `scripts/65_formalize_st2187_comparison_levels.py`

   Key outputs:
   - `tables/local_nonst1_aureus_seh_context_summary.tsv`
   - `tables/selected_12_non_bovine_st1_comparators.tsv`

6. Synteny, flanking-context Jaccard similarity and figures

   Scripts:
   - `scripts/66_build_seh_st1_genome_metadata_table.py`
   - `scripts/67_make_seh_synteny_figures_gggenes.R`
   - `scripts/74_add_australia_to_synteny_tables.py`
   - `scripts/75_make_final_paper_figures.R`
   - `scripts/76_make_supplementary_distance_figure.R`
   - `scripts/77_make_gt_genomes_used_table.R`

   Key outputs:
   - `tables/combined_seh_synteny_summary.tsv`
   - `tables/combined_seh_synteny_features_normalized.tsv`
   - `tables/combined_seh_synteny_group_conservation.tsv`

7. Core-genome phylogenomics

   Scripts:
   - `scripts/68_build_seh_phylogenomics_set.py`
   - `scripts/70_run_panaroo_iqtree_seh_st1.sh`
   - `scripts/71_plot_seh_core_tree_R.R`
   - `scripts/79_plot_rooted_core_tree_ggtree.R`

   IQ-TREE was run with model selection and support estimation:

   ```bash
   iqtree3 -s results/seh_st1_bovine/phylogenomics_set/panaroo_core/core_gene_alignment.aln \
     -m MFP \
     -bb 1000 \
     -alrt 1000 \
     -nt AUTO \
     --prefix results/seh_st1_bovine/phylogenomics_set/iqtree_core/seh_st1_core
   ```

   Key output:
   - `tables/Figure1_core_genome_tree_rooted_ST2187_ggtree_node_support.tsv`

## Software Versions

See:

- `docs/software_versions_reproducibility.md`

Key versions recorded during analysis included:

- FastQC 0.12.1
- SeqKit 2.13.0
- Filtlong 0.3.1
- Flye 2.9.6-b1802
- Medaka 2.1.1
- Bakta 1.11.4
- mlst 2.33.1
- BLAST+ 2.16.0+
- NCBI Datasets CLI 18.29.1
- Panaroo 1.6.1
- MAFFT 7.526
- IQ-TREE 3.1.2
- Python 3.10.20
- R 4.5.1
- gggenes 0.6.0
- ggplot2 4.0.0
- ggtree 3.16.3
- treeio 1.32.0
- ape 5.8-1

## Notes For Reuse

Some scripts contain absolute local paths such as `/Users/juanmoreno/Documents/R/GridION` or Bakta database paths such as `/Volumes/JM/bakta_db/db`. These were the paths used during the original analysis. To rerun elsewhere, edit the path variables at the top of each script.

The final manuscript claims should be audited against:

- `tables/final_genome_locus_tree_table.tsv`
- `tables/final_spacer_seh_identity_summary_vs_23EV612.tsv`
- `tables/combined_seh_synteny_group_conservation.tsv`
- `tables/st1_seh_negative_search_summary.tsv`
- `tables/local_nonst1_aureus_seh_context_summary.tsv`

