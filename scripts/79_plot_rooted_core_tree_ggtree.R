#!/usr/bin/env Rscript

# Rooted ggtree figure for the seh ST1/ST2187 core-genome phylogeny.
# The IQ-TREE tree is unrooted; this script roots it for display using the
# local ST2187 comparator as outgroup and parses internal node labels in the
# IQ-TREE support format "SH-aLRT/UFBoot" (for example, "78.4/93").

required_pkgs <- c("ape", "treeio", "ggtree", "tidyverse")
missing_pkgs <- required_pkgs[!vapply(required_pkgs, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_pkgs) > 0) {
  stop(
    "Missing required R packages: ", paste(missing_pkgs, collapse = ", "), "\n",
    "Install them before running this script. For example:\n",
    "  install.packages(c('ape', 'tidyverse'))\n",
    "  BiocManager::install(c('treeio', 'ggtree'))\n",
    call. = FALSE
  )
}

suppressPackageStartupMessages({
  library(ape)
  library(treeio)
  library(ggtree)
  library(tidyverse)
})

# -----------------------------
# Configurable inputs/outputs
# -----------------------------

root_dir <- "/Users/juanmoreno/Documents/R/GridION"

tree_file <- file.path(
  root_dir,
  "results/seh_st1_bovine/phylogenomics_set/iqtree_core/seh_st1_core.treefile"
)

# Optional metadata. Set to NA_character_ if you do not want metadata.
metadata_file <- file.path(
  root_dir,
  "results/seh_st1_bovine/final_tables/final_genome_locus_tree_table.tsv"
)

out_dir <- file.path(
  root_dir,
  "results/seh_st1_bovine/phylogenomics_set/tree_figures_ggtree"
)

out_prefix <- "Figure1_core_genome_tree_rooted_ST2187_ggtree"

# Outgroup used only for visualization/rooting. IQ-TREE inferred an unrooted ML tree.
outgroup_tip <- "cepa_18_barcode02"

# Support thresholds for marking well-supported internal nodes.
sh_alrt_threshold <- 80
ufboot_threshold <- 95

# Toggle support text. Strong nodes are always marked with points when enabled below.
show_support_text <- TRUE
show_strong_node_points <- TRUE

# Figure dimensions.
fig_width <- 10
fig_height <- 12
png_dpi <- 300

# Tip labels and metadata styling.
tip_label_size <- 2.1
support_label_size <- 1.7
tree_line_width <- 0.32

# Phylogram scale bar. This is in substitutions/site.
scale_bar_width <- 0.001

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# -----------------------------
# Helper functions
# -----------------------------

short_tip_label <- function(sample_id) {
  dplyr::case_when(
    sample_id == "23EV612" ~ "23EV612",
    stringr::str_detect(sample_id, "^cepa_") ~ stringr::str_replace(sample_id, "_barcode", " bc"),
    TRUE ~ sample_id
  )
}

normalise_group <- function(analysis_group, tree_phylo_group, country) {
  dplyr::case_when(
    !is.na(tree_phylo_group) & tree_phylo_group != "" ~ tree_phylo_group,
    analysis_group == "local_ST2187_comparator" ~ "Uruguay ST2187",
    analysis_group == "local_bovine" ~ "Uruguay ST1 bovine",
    analysis_group == "public_bovine_australia" ~ "Australia ST1 bovine",
    analysis_group == "selected_non_bovine_ST1" ~ "Non-bovine ST1",
    stringr::str_detect(country, "China") ~ "China ST1 bovine",
    stringr::str_detect(country, "New Zealand") |
      analysis_group %in% c("voss_2025_reference", "voss_2025_phase1_pilot") ~ "New Zealand ST1 bovine",
    TRUE ~ "Other"
  )
}

# Parse IQ-TREE internal node labels.
#
# IQ-TREE writes support labels as a single string in the internal node label,
# e.g. "78.4/93", where the first number is SH-aLRT support and the second is
# UFBoot support. The regular expression below explicitly captures the numeric
# characters before and after the slash. Empty labels, root labels, tip labels,
# or labels not matching this pattern become NA rather than causing an error.
parse_iqtree_support <- function(node_labels) {
  support_match <- stringr::str_match(
    node_labels %||% NA_character_,
    "^\\s*([0-9]+(?:\\.[0-9]+)?)\\s*/\\s*([0-9]+(?:\\.[0-9]+)?)\\s*$"
  )

  tibble::tibble(
    raw_support = node_labels,
    sh_alrt = suppressWarnings(as.numeric(support_match[, 2])),
    ufboot = suppressWarnings(as.numeric(support_match[, 3]))
  ) |>
    dplyr::mutate(
      support_label = dplyr::if_else(
        !is.na(sh_alrt) & !is.na(ufboot),
        sprintf("%.1f/%d", sh_alrt, as.integer(round(ufboot))),
        NA_character_
      ),
      strong_support = !is.na(sh_alrt) & !is.na(ufboot) &
        sh_alrt >= sh_alrt_threshold & ufboot >= ufboot_threshold
    )
}

`%||%` <- function(x, y) {
  if (is.null(x)) y else x
}

save_tree_plot <- function(plot, stem, width = fig_width, height = fig_height) {
  ggsave(file.path(out_dir, paste0(stem, ".pdf")), plot,
         width = width, height = height, device = cairo_pdf)
  ggsave(file.path(out_dir, paste0(stem, ".png")), plot,
         width = width, height = height, dpi = png_dpi, bg = "white")
}

add_support_layers <- function(plot_obj) {
  if (show_strong_node_points) {
    plot_obj <- plot_obj +
      geom_point2(
        aes(subset = !isTip & strong_support),
        size = 1.7,
        shape = 21,
        stroke = 0.25,
        fill = "#111111",
        color = "white"
      )
  }

  if (show_support_text) {
    plot_obj <- plot_obj +
      geom_text2(
        aes(subset = !isTip & !is.na(support_label), label = support_label),
        hjust = -0.15,
        vjust = -0.35,
        size = support_label_size,
        color = "#333333"
      )
  }

  plot_obj
}

make_tree_plot <- function(tree, layout_name = c("phylogram", "cladogram")) {
  layout_name <- match.arg(layout_name)

  branch_length <- if (layout_name == "phylogram") "branch.length" else "none"

  p <- ggtree(tree, branch.length = branch_length, size = tree_line_width)

  if (nrow(tip_metadata) > 0) {
    p <- p %<+% tip_metadata
  }

  p$data <- p$data |>
    dplyr::left_join(node_support, by = "node")

  if (nrow(tip_metadata) > 0) {
    p <- p +
      geom_tiplab(
        aes(label = tip_label, color = plot_group),
        size = tip_label_size,
        align = TRUE,
        linetype = "dotted",
        linesize = 0.15,
        offset = if (layout_name == "phylogram") 0.00008 else 0.45,
        show.legend = FALSE
      ) +
      geom_tippoint(aes(color = plot_group), size = 1.8, show.legend = TRUE)
  } else {
    p <- p +
      geom_tiplab(
        size = tip_label_size,
        align = TRUE,
        linetype = "dotted",
        linesize = 0.15,
        offset = if (layout_name == "phylogram") 0.00008 else 0.45
      )
  }

  p <- add_support_layers(p)

  if (layout_name == "phylogram") {
    p <- p +
      geom_treescale(
        x = 0,
        y = -1.5,
        width = scale_bar_width,
        fontsize = 2.8,
        linesize = 0.35
      )
  }

  max_x <- max(p$data$x, na.rm = TRUE)
  right_padding <- if (layout_name == "phylogram") 0.0018 else 6.5

  p +
    xlim(0, max_x + right_padding) +
    scale_color_manual(
      values = c(
        "Uruguay ST1 bovine" = "#1F77B4",
        "New Zealand ST1 bovine" = "#4E79A7",
        "China ST1 bovine" = "#E4572E",
        "Australia ST1 bovine" = "#F2A541",
        "Non-bovine ST1" = "#6B8E23",
        "Uruguay ST2187" = "#8E44AD",
        "Other" = "#666666"
      ),
      na.value = "#333333",
      name = "Group"
    ) +
    labs(
      title = if (layout_name == "phylogram") {
        "Core-genome phylogeny rooted with the ST2187 comparator"
      } else {
        "Core-genome cladogram rooted with the ST2187 comparator"
      },
      subtitle = paste0(
        "IQ-TREE ML tree, model TN+F+I; internal labels show SH-aLRT/UFBoot. ",
        "Filled nodes: SH-aLRT >= ", sh_alrt_threshold,
        " and UFBoot >= ", ufboot_threshold, "."
      ),
      caption = paste0(
        "Original IQ-TREE tree was unrooted; rooting with ",
        outgroup_tip,
        " is used for visualization."
      )
    ) +
    theme_tree2(base_size = 9) +
    theme(
      plot.background = element_rect(fill = "white", color = NA),
      panel.background = element_rect(fill = "white", color = NA),
      legend.position = "right",
      plot.margin = margin(6, 36, 6, 6),
      plot.title = element_text(face = "bold", size = 12),
      plot.subtitle = element_text(size = 9, color = "#333333"),
      plot.caption = element_text(size = 8, color = "#555555"),
      axis.title.x = element_blank(),
      axis.title.y = element_blank()
    )
}

# -----------------------------
# Read, root, parse support
# -----------------------------

tree <- ape::read.tree(tree_file)

if (!outgroup_tip %in% tree$tip.label) {
  stop("Outgroup tip not found in tree: ", outgroup_tip, call. = FALSE)
}

rooted_tree <- ape::root(tree, outgroup = outgroup_tip, resolve.root = TRUE)

node_support <- parse_iqtree_support(rooted_tree$node.label)
node_support <- node_support |>
  dplyr::mutate(node = seq_along(rooted_tree$node.label) + length(rooted_tree$tip.label))

# Metadata is optional. It is joined to tips by sample_id == tree tip label.
if (!is.na(metadata_file) && file.exists(metadata_file)) {
  raw_meta <- readr::read_tsv(metadata_file, show_col_types = FALSE)

  tip_metadata <- raw_meta |>
    dplyr::transmute(
      label = sample_id,
      sample_id,
      analysis_group = dplyr::coalesce(analysis_group, NA_character_),
      tree_phylo_group = dplyr::coalesce(tree_phylo_group, NA_character_),
      country = dplyr::coalesce(country, NA_character_),
      host = dplyr::coalesce(host, NA_character_),
      plot_group = normalise_group(analysis_group, tree_phylo_group, country),
      tip_label = short_tip_label(sample_id)
    ) |>
    dplyr::filter(label %in% rooted_tree$tip.label)
} else {
  tip_metadata <- tibble::tibble()
}

missing_meta <- setdiff(rooted_tree$tip.label, tip_metadata$label %||% character())
if (nrow(tip_metadata) > 0 && length(missing_meta) > 0) {
  warning("Tips without metadata: ", paste(missing_meta, collapse = ", "))
}

# -----------------------------
# Build and export figures
# -----------------------------

phylogram_plot <- make_tree_plot(rooted_tree, "phylogram")
cladogram_plot <- make_tree_plot(rooted_tree, "cladogram")

save_tree_plot(phylogram_plot, paste0(out_prefix, "_phylogram"))
save_tree_plot(cladogram_plot, paste0(out_prefix, "_cladogram"))

support_table <- node_support |>
  dplyr::select(node, raw_support, sh_alrt, ufboot, support_label, strong_support)

readr::write_tsv(
  support_table,
  file.path(out_dir, paste0(out_prefix, "_node_support.tsv"))
)

message("Wrote:")
message("  ", file.path(out_dir, paste0(out_prefix, "_phylogram.pdf")))
message("  ", file.path(out_dir, paste0(out_prefix, "_phylogram.png")))
message("  ", file.path(out_dir, paste0(out_prefix, "_cladogram.pdf")))
message("  ", file.path(out_dir, paste0(out_prefix, "_cladogram.png")))
message("  ", file.path(out_dir, paste0(out_prefix, "_node_support.tsv")))
