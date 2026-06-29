#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(ggplot2)
  library(gggenes)
  library(patchwork)
})

`%||%` <- function(x, y) if (is.null(x) || length(x) == 0 || is.na(x)) y else x

script_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
script_path <- if (length(script_arg) > 0) sub("^--file=", "", script_arg[1]) else "scripts/67_make_seh_synteny_figures_gggenes.R"
project_dir <- normalizePath(file.path(dirname(script_path), ".."), mustWork = TRUE)

read_tsv <- function(path) {
  read.delim(path, sep = "\t", header = TRUE, stringsAsFactors = FALSE, check.names = FALSE)
}

features_path <- file.path(project_dir, "results/seh_st1_bovine/synteny_comparison/combined_seh_synteny_features_normalized.tsv")
summary_path <- file.path(project_dir, "results/seh_st1_bovine/synteny_comparison/combined_seh_synteny_summary.tsv")
out_dir <- file.path(project_dir, "results/seh_st1_bovine/figures_gggenes")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

features <- read_tsv(features_path)
summary <- read_tsv(summary_path)

feature_len <- as.numeric(features$raw_end) - as.numeric(features$raw_start) + 1
features$xmin0 <- as.numeric(features$normalized_pos)
features$xmax0 <- features$xmin0 + feature_len

seh_pos <- features[features$category == "seh", c("sample_id", "xmin0")]
names(seh_pos)[2] <- "seh_x"
features <- merge(features, seh_pos, by = "sample_id", all.x = TRUE)
features$xmin <- features$xmin0 - features$seh_x
features$xmax <- features$xmax0 - features$seh_x
features$forward <- features$strand == "+"

summary_small <- summary[, c("sample_id", "group", "country", "coordinate_gap_bp", "flanking_gene_jaccard_vs_23EV612")]
features <- merge(features, summary_small, by = "sample_id", all.x = TRUE, suffixes = c("", "_summary"))

features$category_plot <- ifelse(features$category %in% c("IS3", "seh", "mobile"), features$category, "other CDS")
features$category_plot <- factor(features$category_plot, levels = c("IS3", "seh", "mobile", "other CDS"))

pretty_label <- function(x) {
  out <- x
  out[out == "IS3_transposase"] <- "IS3"
  out[out == "Protein NO VEIN, C-terminal"] <- "NO VEIN"
  out[out == "Zn-dependent hydrolase (Beta-lactam..."] <- "Zn hydrolase"
  out[out == "Acetyltransferase"] <- "acetyltransferase"
  out
}

label_genes <- c(
  "IS3_transposase", "seh", "Protein NO VEIN, C-terminal", "Acetyltransferase",
  "tauE", "cstR", "cstA", "cstB", "sqr", "dus", "rlmH", "adsA",
  "fusC", "phnB", "Restriction endonuclease"
)
features$label_text <- ifelse(features$label %in% label_genes | features$category %in% c("IS3", "seh"),
                              pretty_label(features$label), "")

sample_label_map <- c(
  "23EV612" = "23EV612 ST1 NZ ref",
  "cepa_17_barcode01" = "UY cepa 17 ST1",
  "cepa_21_barcode03" = "UY cepa 21 ST1",
  "cepa_30_barcode06" = "UY cepa 30 ST1",
  "cepa_52_barcode09" = "UY cepa 52 ST1",
  "cepa_98_barcode16" = "UY cepa 98 ST1",
  "cepa_107_barcode19" = "UY cepa 107 ST1",
  "cepa_202_barcode21" = "UY cepa 202 ST1",
  "B1822_S7_L001" = "NZ B1822",
  "B916_S394" = "NZ B916",
  "GCF_051990345.1" = "China SH9",
  "GCF_051990445.1" = "China SH52",
  "GCF_051990565.1" = "China SH43",
  "GCA_001680935.1" = "Australia Sa12-002",
  "GCA_001681155.1" = "Australia Sa14-001",
  "GCA_024360105.1" = "Netherlands human feces",
  "GCA_024360085.1" = "Netherlands human blood",
  "GCA_024360145.1" = "Netherlands human feces 2",
  "GCA_029415515.1" = "Spain swine-associated",
  "GCA_030734435.1" = "Australia dog nares",
  "GCA_030725665.1" = "Australia dog lesion",
  "GCA_042841285.1" = "China human SSTI",
  "GCA_042841385.1" = "China human urine",
  "GCA_042840485.1" = "China human sputum",
  "GCA_042841405.1" = "China human secretion",
  "GCA_054561055.1" = "Korea human pleural",
  "GCA_054558875.1" = "Korea human blood",
  "cepa_18_barcode02" = "UY cepa 18 ST2187"
)

make_y_labels <- function(samples) {
  labs <- sample_label_map[samples]
  labs[is.na(labs)] <- samples[is.na(labs)]
  labs
}

palette <- c(
  "IS3" = "#c43c35",
  "seh" = "#d8a100",
  "mobile" = "#7e62a3",
  "other CDS" = "#9db4cc"
)

base_theme <- theme_minimal(base_size = 10) +
  theme(
    panel.grid.major.y = element_blank(),
    panel.grid.minor = element_blank(),
    panel.grid.major.x = element_line(color = "#e6e9ed", linewidth = 0.35),
    axis.title.y = element_blank(),
    axis.text.y = element_text(size = 8, color = "#20242a"),
    axis.text.x = element_text(size = 8, color = "#65717f"),
    axis.title.x = element_text(size = 9, color = "#30363d"),
    plot.title = element_text(face = "bold", size = 13, color = "#20242a"),
    plot.subtitle = element_text(size = 9, color = "#65717f"),
    legend.position = "bottom",
    legend.title = element_blank()
  )

plot_synteny <- function(samples, title, subtitle, xlim_kb = 10.5) {
  df <- features[features$sample_id %in% samples, ]
  df$sample_id <- factor(df$sample_id, levels = rev(samples), labels = rev(make_y_labels(samples)))
  df <- df[df$xmax >= -xlim_kb * 1000 & df$xmin <= xlim_kb * 1000, ]
  lab_df <- df[df$label_text != "" & df$xmax >= -xlim_kb * 1000 & df$xmin <= xlim_kb * 1000, ]
  lab_df <- lab_df[!(lab_df$label_text %in% c("dus", "sqr", "cstB") & abs(lab_df$xmin) > 8500), ]

  ggplot(df, aes(xmin = xmin / 1000, xmax = xmax / 1000, y = sample_id, fill = category_plot, forward = forward)) +
    geom_gene_arrow(arrowhead_height = unit(3.2, "mm"), arrowhead_width = unit(1.2, "mm"),
                    arrow_body_height = unit(2.9, "mm"), color = "#48525c", linewidth = 0.25) +
    geom_gene_label(data = lab_df, aes(label = label_text), size = 2.2, min.size = 1.4,
                    grow = TRUE, padding.x = unit(0.7, "mm"), padding.y = unit(0.15, "mm")) +
    geom_vline(xintercept = 0, color = "#d8a100", linewidth = 0.45, linetype = "dotted") +
    scale_fill_manual(values = palette, drop = FALSE) +
    scale_x_continuous(limits = c(-xlim_kb, xlim_kb), breaks = seq(-10, 10, by = 5)) +
    labs(title = title, subtitle = subtitle, x = "Position relative to seh start (kb)") +
    base_theme
}

save_plot <- function(plot, stem, width, height) {
  pdf_path <- file.path(out_dir, paste0(stem, ".pdf"))
  png_path <- file.path(out_dir, paste0(stem, ".png"))
  svg_path <- file.path(out_dir, paste0(stem, ".svg"))
  ggsave(pdf_path, plot, width = width, height = height, device = cairo_pdf)
  ggsave(png_path, plot, width = width, height = height, dpi = 300)
  ggsave(svg_path, plot, width = width, height = height)
}

fig1_samples <- c(
  "23EV612",
  "cepa_17_barcode01", "cepa_21_barcode03", "cepa_30_barcode06", "cepa_52_barcode09",
  "cepa_98_barcode16", "cepa_107_barcode19", "cepa_202_barcode21",
  "B1822_S7_L001", "B916_S394",
  "GCF_051990345.1", "GCF_051990445.1", "GCF_051990565.1",
  "GCA_001680935.1", "GCA_001681155.1"
)
fig1_samples <- fig1_samples[fig1_samples %in% unique(features$sample_id)]

fig2_samples <- c(
  "23EV612",
  "GCA_024360105.1", "GCA_024360085.1", "GCA_024360145.1",
  "GCA_029415515.1", "GCA_030734435.1", "GCA_030725665.1",
  "GCA_042841285.1", "GCA_054561055.1",
  "cepa_18_barcode02"
)
fig2_samples <- fig2_samples[fig2_samples %in% unique(features$sample_id)]

fig1 <- plot_synteny(
  fig1_samples,
  "Conserved IS3-spacer-seh architecture in bovine ST1",
  "Uruguay, New Zealand, China and Australia bovine-associated ST1 loci; all rows normalized as IS3 -> seh."
)
save_plot(fig1, "figure1_bovine_ST1_IS3_seh_synteny_gggenes", 11.5, 7.6)

fig2 <- plot_synteny(
  fig2_samples,
  "Cross-host conservation of the IS3-spacer-seh module",
  "Selected non-bovine ST1 comparators and the local ST2187 comparator retain the central module with variable flanks."
)
save_plot(fig2, "figure2_cross_host_ST1_ST2187_IS3_seh_synteny_gggenes", 11.5, 5.7)

group_summary <- read_tsv(file.path(project_dir, "results/seh_st1_bovine/synteny_comparison/combined_seh_synteny_group_conservation.tsv"))
group_summary$group_label <- factor(
  group_summary$group,
  levels = c("voss_2025_reference", "voss_2025_phase1_pilot", "local_bovine", "public_bovine", "public_bovine_australia", "selected_non_bovine_ST1", "local_ST2187_comparator"),
  labels = c("23EV612 ref", "NZ bovine ST1", "Uruguay bovine ST1", "China/NZ public bovine", "Australia bovine ST1", "ST1 non-bovine", "ST2187 comparator")
)
fig3 <- ggplot(group_summary, aes(x = mean_jaccard_vs_23EV612, y = group_label)) +
  geom_col(fill = "#4f79a7", color = "#2f4d6b", width = 0.68) +
  geom_text(aes(label = sprintf("%.3f  (n=%s)", mean_jaccard_vs_23EV612, n)), hjust = -0.05, size = 3) +
  scale_x_continuous(limits = c(0, 1.08), breaks = seq(0, 1, by = 0.25)) +
  labs(
    title = "Extended flanking context conservation by group",
    subtitle = "Mean Jaccard similarity of flanking gene labels versus 23EV612; the central IS3-seh gap is 654 bp in all evaluable loci.",
    x = "Mean Jaccard similarity vs 23EV612",
    y = NULL
  ) +
  base_theme +
  theme(legend.position = "none")
save_plot(fig3, "figure3_flanking_context_conservation_by_group_ggplot", 8.5, 4.1)

gap_df <- summary
gap_df$group_label <- factor(
  gap_df$group,
  levels = c("voss_2025_reference", "local_bovine", "voss_2025_phase1_pilot", "public_bovine", "public_bovine_australia", "selected_non_bovine_ST1", "local_ST2187_comparator"),
  labels = c("23EV612 ref", "Uruguay bovine ST1", "NZ bovine ST1", "China/NZ public bovine", "Australia bovine ST1", "ST1 non-bovine", "ST2187 comparator")
)
gap_df$sample_label <- sample_label_map[gap_df$sample_id]
gap_df$sample_label[is.na(gap_df$sample_label)] <- gap_df$sample_id[is.na(gap_df$sample_label)]
gap_df$sample_label <- factor(gap_df$sample_label, levels = rev(gap_df$sample_label))
figS1 <- ggplot(gap_df, aes(y = sample_label)) +
  geom_segment(aes(x = 0, xend = 1.9, yend = sample_label), linewidth = 1.1, color = "#30363d") +
  geom_point(aes(x = 0), shape = 22, size = 3.4, fill = palette["IS3"], color = "#48525c") +
  geom_point(aes(x = 1.9), shape = 22, size = 3.4, fill = palette["seh"], color = "#48525c") +
  geom_text(aes(x = 0.95, label = paste0(coordinate_gap_bp, " bp")), size = 2.5, vjust = -0.55) +
  facet_grid(group_label ~ ., scales = "free_y", space = "free_y") +
  scale_x_continuous(limits = c(-0.25, 2.3), breaks = c(0, 1.9), labels = c("IS3", "seh")) +
  labs(
    title = "All evaluable loci preserve the 654 bp IS3-seh coordinate gap",
    subtitle = "Each row shows the nearest IS3-family transposase and seh on the same contig; schematic not to genomic scale.",
    x = NULL,
    y = NULL
  ) +
  theme_minimal(base_size = 9) +
  theme(
    panel.grid = element_blank(),
    strip.text.y = element_text(angle = 0, face = "bold", size = 8),
    axis.text.y = element_text(size = 6),
    axis.text.x = element_text(size = 8),
    plot.title = element_text(face = "bold", size = 13),
    plot.subtitle = element_text(size = 9, color = "#65717f")
  )
save_plot(figS1, "figureS1_all_loci_IS3_seh_gap_overview_ggplot", 8.5, 10.5)

captions <- paste(
  "Figure 1. Conserved IS3-spacer-seh architecture in bovine-associated S. aureus ST1. Gene maps were drawn with gggenes and normalized so the nearest IS3-family transposase is shown upstream of seh. Uruguay ST1 isolates, New Zealand bovine ST1 representatives, 23EV612, public Chinese bovine ST1 genomes, and two Australian bovine ST1 genomes preserve the central IS3 - 654 bp - seh arrangement.",
  "",
  "Figure 3. Cross-host comparison of the IS3-spacer-seh locus. Selected non-bovine ST1 genomes from human, dog and swine-associated sources, together with the local ST2187 comparator, retain the same central IS3 - 654 bp - seh module, whereas flanking genes vary across genomic backgrounds.",
  "",
  "Figure 4. Conservation of extended flanking context by group. Bars show mean Jaccard similarity of flanking gene labels relative to 23EV612. The central IS3-seh coordinate gap is 654 bp in all evaluable loci, but the surrounding context shows group-dependent conservation.",
  "",
  "Figure S1. Overview of all evaluable IS3-seh loci. Each row represents one locus with both seh and the nearest IS3-family transposase recovered on the same contig. All evaluable loci preserve a 654 bp coordinate gap.",
  sep = "\n"
)
writeLines(captions, file.path(out_dir, "figure_captions_gggenes.txt"))

message("Wrote gggenes figures to: ", out_dir)
