#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(dplyr)
  library(gt)
  library(readr)
  library(stringr)
})

root <- "/Users/juanmoreno/Documents/R/GridION"
in_file <- file.path(root, "results/seh_st1_bovine/final_tables/final_genome_locus_tree_table.tsv")
clinical_file <- file.path(root, "results/seh_st1_bovine/tables/uruguay_strains_clinical_metadata_used.tsv")
out_dir <- file.path(root, "results/seh_st1_bovine/tables")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

group_levels <- c(
  "Uruguay ST1 bovine",
  "Uruguay ST2187",
  "New Zealand ST1 bovine",
  "China ST1 bovine",
  "Australia ST1 bovine",
  "Non-bovine ST1"
)

group_labels <- c(
  "Uruguay bovine ST1",
  "Uruguay ST2187 comparator",
  "New Zealand bovine ST1",
  "China bovine ST1",
  "Australia bovine ST1",
  "Non-bovine ST1 comparators"
)
names(group_labels) <- group_levels

clinical_years <- read_tsv(clinical_file, show_col_types = FALSE, na = c("", "NA")) %>%
  mutate(local_year = str_extract(fecha_entrega, "[0-9]{4}")) %>%
  select(sample_id = wgs_sample, local_year)

table_data <- read_tsv(in_file, show_col_types = FALSE, na = c("", "NA", "not_available")) %>%
  left_join(clinical_years, by = "sample_id") %>%
  mutate(
    group = factor(tree_phylo_group, levels = group_levels),
    group_label = unname(group_labels[as.character(group)]),
    ID = if_else(
      str_starts(sample_id, "cepa_"),
      str_replace(sample_id, "_barcode[0-9]+$", ""),
      sample_id
    ),
    accession = if_else(is.na(accession) | accession == "", "local isolate", accession),
    year = coalesce(local_year, as.character(year)),
    year = str_extract(as.character(year), "[0-9]{4}"),
    year = if_else(is.na(year), "Not available", year),
    source = str_replace_all(source, "_", " "),
    country = str_replace_all(country, ":\\s*", ": "),
    species = "*Staphylococcus aureus*"
  ) %>%
  arrange(group, ID) %>%
  group_by(group_label) %>%
  mutate(n_in_group = n()) %>%
  ungroup() %>%
  mutate(group_label = paste0(group_label, " (n=", n_in_group, ")")) %>%
  select(
    group_label,
    ID,
    ST = st,
    Accession = accession,
    Year = year,
    `Sample source` = source,
    Country = country,
    Species = species
  )

gt_table <- table_data %>%
  gt(groupname_col = "group_label") %>%
  tab_header(
    title = md("**Table S1. Genomes included in the comparative analysis of the IS3-associated _seh_ locus**"),
    subtitle = md("Minimal metadata for local Uruguayan isolates and public comparator genomes used in phylogeny and synteny analyses.")
  ) %>%
  cols_label(
    ID = md("**Genome / isolate ID**"),
    ST = md("**ST**"),
    Accession = md("**Accession / run**"),
    Year = md("**Year**"),
    `Sample source` = md("**Sample source**"),
    Country = md("**Country / location**"),
    Species = md("**Species**")
  ) %>%
  fmt_markdown(columns = c(Species)) %>%
  tab_stubhead(label = md("**Dataset group**")) %>%
  tab_options(
    table.font.names = c("Arial", "Helvetica", "sans-serif"),
    table.font.size = px(11),
    heading.title.font.size = px(14),
    heading.subtitle.font.size = px(11),
    heading.align = "left",
    table.border.top.color = "#222222",
    table.border.top.width = px(1.5),
    table.border.bottom.color = "#222222",
    table.border.bottom.width = px(1.5),
    column_labels.border.top.color = "#222222",
    column_labels.border.bottom.color = "#222222",
    column_labels.border.bottom.width = px(1.2),
    row_group.border.top.color = "#A0A0A0",
    row_group.border.bottom.color = "#D0D0D0",
    row_group.font.weight = "bold",
    data_row.padding = px(4),
    source_notes.font.size = px(9)
  ) %>%
  tab_style(
    style = cell_text(weight = "bold", color = "#2B2B2B"),
    locations = cells_row_groups()
  ) %>%
  tab_style(
    style = cell_fill(color = "#F5F7FA"),
    locations = cells_row_groups()
  ) %>%
  tab_style(
    style = cell_text(font = "monospace", size = px(10)),
    locations = cells_body(columns = ID)
  ) %>%
  cols_width(
    ID ~ px(118),
    ST ~ px(62),
    Accession ~ px(128),
    Year ~ px(68),
    `Sample source` ~ px(155),
    Country ~ px(190),
    Species ~ px(135)
  ) %>%
  tab_source_note(
    source_note = md("Species assignment was based on WGS/ANI confirmation in the local pipeline; public genomes were re-annotated uniformly for the _seh_ locus analysis.")
  ) %>%
  tab_source_note(
    source_note = md("Uruguayan years were derived from local sample delivery dates; public genome years were taken from available BioSample/run metadata when present.")
  )

html_out <- file.path(out_dir, "TableS1_genomes_used_minimal_metadata_gt.html")
rtf_out <- file.path(out_dir, "TableS1_genomes_used_minimal_metadata_gt.rtf")
tex_out <- file.path(out_dir, "TableS1_genomes_used_minimal_metadata_gt.tex")

gtsave(gt_table, html_out)
gtsave(gt_table, rtf_out)
gtsave(gt_table, tex_out)

message("Wrote:")
message("  ", html_out)
message("  ", rtf_out)
message("  ", tex_out)
