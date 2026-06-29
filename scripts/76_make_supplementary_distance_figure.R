#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(readr)
  library(stringr)
})

root <- "/Users/juanmoreno/Documents/R/GridION"
out_dir <- file.path(root, "results/seh_st1_bovine/final_paper_figures")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

final_table <- file.path(root, "results/seh_st1_bovine/final_tables/final_genome_locus_tree_table.tsv")

group_levels <- c(
  "23EV612 reference",
  "Uruguay ST1 bovine",
  "New Zealand ST1 bovine",
  "China ST1 bovine",
  "Australia ST1 bovine",
  "Non-bovine ST1",
  "Uruguay ST2187"
)

group_colors <- c(
  "23EV612 reference" = "#4A4A4A",
  "Uruguay ST1 bovine" = "#1F77B4",
  "New Zealand ST1 bovine" = "#2CA25F",
  "China ST1 bovine" = "#D95F02",
  "Australia ST1 bovine" = "#9467BD",
  "Non-bovine ST1" = "#8C6D31",
  "Uruguay ST2187" = "#C51B7D"
)

metadata <- read_tsv(final_table, show_col_types = FALSE, na = c("", "NA")) %>%
  mutate(
    plot_group = case_when(
      sample_id == "23EV612" ~ "23EV612 reference",
      tree_phylo_group == "Uruguay ST1 bovine" ~ "Uruguay ST1 bovine",
      tree_phylo_group == "New Zealand ST1 bovine" ~ "New Zealand ST1 bovine",
      tree_phylo_group == "China ST1 bovine" ~ "China ST1 bovine",
      tree_phylo_group == "Australia ST1 bovine" ~ "Australia ST1 bovine",
      str_detect(tree_phylo_group, "Non-bovine") ~ "Non-bovine ST1",
      tree_phylo_group == "Uruguay ST2187" ~ "Uruguay ST2187",
      TRUE ~ tree_phylo_group
    ),
    plot_group = factor(plot_group, levels = group_levels),
    complete_locus = formal_locus_status == "ok" &
      !is.na(is3_seh_coordinate_gap_bp) &
      !is.na(between_features_sequence_length_bp)
  )

plot_data <- metadata %>%
  filter(complete_locus) %>%
  mutate(
    genome_label = if_else(!is.na(accession), accession, sample_id),
    abs_coordinate_gap_bp = abs(as.numeric(is3_seh_coordinate_gap_bp)),
    between_features_sequence_length_bp = as.numeric(between_features_sequence_length_bp)
  )

excluded_n <- sum(!metadata$complete_locus)
complete_n <- nrow(plot_data)
gap_values <- sort(unique(plot_data$abs_coordinate_gap_bp))
strict_values <- sort(unique(plot_data$between_features_sequence_length_bp))

if (length(gap_values) != 1 || gap_values != 654) {
  stop("Unexpected coordinate gap values in complete loci: ", paste(gap_values, collapse = ", "))
}

if (length(strict_values) != 1 || strict_values != 653) {
  stop("Unexpected strict inter-feature sequence lengths in complete loci: ", paste(strict_values, collapse = ", "))
}

group_counts <- plot_data %>%
  count(plot_group, .drop = FALSE) %>%
  mutate(
    label = if_else(n > 0, paste0(as.character(plot_group), "\n", "n=", n), as.character(plot_group)),
    plot_group = factor(plot_group, levels = group_levels)
  )

plot_data <- plot_data %>%
  left_join(group_counts %>% select(plot_group, axis_label = label), by = "plot_group")

figure_s1 <- ggplot(plot_data, aes(x = plot_group, y = abs_coordinate_gap_bp, color = plot_group)) +
  annotate("rect", xmin = -Inf, xmax = Inf, ymin = 653.5, ymax = 654.5, fill = "#F8E8A6", alpha = 0.45) +
  geom_hline(yintercept = 654, linewidth = 0.55, color = "#2F2F2F") +
  geom_point(
    position = position_jitter(width = 0.22, height = 0, seed = 11),
    size = 2.8,
    alpha = 0.88
  ) +
  scale_color_manual(values = group_colors, drop = FALSE) +
  scale_x_discrete(labels = setNames(group_counts$label, as.character(group_counts$plot_group))) +
  scale_y_continuous(
    breaks = c(652, 653, 654, 655, 656),
    limits = c(651.8, 656.2),
    expand = expansion(mult = c(0.02, 0.08))
  ) +
  labs(
    title = "Distribution of IS3-seh coordinate distances across complete loci",
    subtitle = paste0(
      "Complete loci only (n=", complete_n, "); all show a 654 bp coordinate gap and a 653 nt strict inter-feature sequence."
    ),
    x = NULL,
    y = "Nearest IS3-family transposase to seh coordinate gap (bp)",
    caption = paste0(
      "Each point represents one genome. Contig-edge or incomplete loci excluded from this distance plot: n=", excluded_n, "."
    )
  ) +
  annotate(
    "label",
    x = 5.55,
    y = 655.55,
    label = "Conserved gap: 654 bp\nStrict intervening sequence: 653 nt",
    hjust = 0.5,
    vjust = 0.5,
    size = 3.4,
    linewidth = 0.25,
    label.r = unit(0.08, "lines"),
    fill = "white",
    color = "#2F2F2F"
  ) +
  guides(color = "none") +
  theme_minimal(base_size = 11) +
  theme(
    plot.title = element_text(face = "bold", size = 14, color = "#222222"),
    plot.subtitle = element_text(size = 10.5, color = "#4A4A4A", margin = margin(b = 10)),
    plot.caption = element_text(size = 8.5, color = "#666666", hjust = 0),
    axis.text.x = element_text(size = 9, color = "#333333", lineheight = 0.95),
    axis.text.y = element_text(size = 9, color = "#333333"),
    axis.title.y = element_text(size = 10, color = "#333333", margin = margin(r = 8)),
    panel.grid.major.x = element_blank(),
    panel.grid.minor = element_blank(),
    panel.grid.major.y = element_line(color = "#E6E6E6", linewidth = 0.35),
    plot.margin = margin(14, 18, 12, 18)
  )

base <- file.path(out_dir, "FigureS1_IS3_seh_coordinate_distance_distribution")
ggsave(paste0(base, ".pdf"), figure_s1, width = 10.5, height = 5.8, device = cairo_pdf)
ggsave(paste0(base, ".png"), figure_s1, width = 10.5, height = 5.8, dpi = 450, bg = "white")
ggsave(paste0(base, ".svg"), figure_s1, width = 10.5, height = 5.8, device = svglite::svglite)

caption_path <- file.path(out_dir, "final_figure_captions.txt")
caption_s1 <- paste0(
  "\n\nFigure S1. Distribution of IS3-seh coordinate distances across complete loci. ",
  "Coordinate distance between the nearest IS3-family transposase and seh across all complete loci analyzed. ",
  "Each point represents one genome. All complete loci showed an identical 654 bp coordinate gap, ",
  "corresponding to a 653 nt sequence strictly located between the two annotated features. ",
  "This confirms the conservation of the immediate IS3-seh architecture across the analyzed dataset."
)

existing_caption <- if (file.exists(caption_path)) readLines(caption_path, warn = FALSE) else character()
existing_text <- paste(existing_caption, collapse = "\n")
if (!str_detect(existing_text, fixed("Figure S1. Distribution of IS3-seh coordinate distances"))) {
  cat(caption_s1, file = caption_path, append = TRUE)
}

message("Wrote Figure S1 to: ", out_dir)
message("Complete loci: ", complete_n)
message("Excluded incomplete/edge loci: ", excluded_n)
