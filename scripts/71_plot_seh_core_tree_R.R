#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(readr)
  library(stringr)
})

root <- "/Users/juanmoreno/Documents/R/GridION"
tree_file <- file.path(root, "results/seh_st1_bovine/phylogenomics_set/iqtree_core/seh_st1_core.treefile")
meta_file <- file.path(root, "results/seh_st1_bovine/phylogenomics_set/seh_st1_phylogenomics_set.tsv")
final_locus_file <- file.path(root, "results/seh_st1_bovine/final_tables/final_genome_locus_tree_table.tsv")
outdir <- file.path(root, "results/seh_st1_bovine/phylogenomics_set/tree_figures_R")
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

tokenize_newick <- function(x) {
  chars <- strsplit(gsub("\\s+", "", x), "", fixed = TRUE)[[1]]
  tokens <- character()
  i <- 1
  special <- c("(", ")", ",", ":", ";")
  while (i <= length(chars)) {
    ch <- chars[[i]]
    if (ch %in% special) {
      tokens <- c(tokens, ch)
      i <- i + 1
    } else {
      j <- i
      while (j <= length(chars) && !(chars[[j]] %in% special)) {
        j <- j + 1
      }
      tokens <- c(tokens, paste(chars[i:(j - 1)], collapse = ""))
      i <- j
    }
  }
  tokens
}

parse_newick <- function(newick) {
  tokens <- tokenize_newick(newick)
  pos <- 1
  edges <- tibble(parent = integer(), child = integer(), length = numeric())
  nodes <- tibble(node = integer(), label = character(), is_tip = logical())
  next_id <- 0

  new_node <- function(label = "", is_tip = FALSE) {
    next_id <<- next_id + 1
    nodes <<- bind_rows(nodes, tibble(node = next_id, label = label, is_tip = is_tip))
    next_id
  }

  parse_subtree <- function() {
    if (tokens[[pos]] == "(") {
      pos <<- pos + 1
      children <- integer()
      child_lengths <- numeric()
      repeat {
        child <- parse_subtree()
        len <- 0
        if (pos <= length(tokens) && tokens[[pos]] == ":") {
          pos <<- pos + 1
          len <- as.numeric(tokens[[pos]])
          pos <<- pos + 1
        }
        children <- c(children, child)
        child_lengths <- c(child_lengths, len)
        if (tokens[[pos]] == ",") {
          pos <<- pos + 1
          next
        }
        if (tokens[[pos]] == ")") {
          pos <<- pos + 1
          break
        }
      }
      label <- ""
      if (pos <= length(tokens) && !(tokens[[pos]] %in% c(",", ")", ":", ";"))) {
        label <- tokens[[pos]]
        pos <<- pos + 1
      }
      node <- new_node(label, FALSE)
      for (k in seq_along(children)) {
        edges <<- bind_rows(edges, tibble(parent = node, child = children[[k]], length = child_lengths[[k]]))
      }
      node
    } else {
      label <- tokens[[pos]]
      pos <<- pos + 1
      new_node(label, TRUE)
    }
  }

  root_node <- parse_subtree()
  list(nodes = nodes, edges = edges, root = root_node)
}

assign_coordinates <- function(tree) {
  nodes <- tree$nodes
  edges <- tree$edges
  root_node <- tree$root
  children <- split(edges$child, edges$parent)
  edge_len <- setNames(edges$length, paste(edges$parent, edges$child, sep = "_"))

  x <- setNames(rep(NA_real_, nrow(nodes)), nodes$node)
  depth <- setNames(rep(NA_real_, nrow(nodes)), nodes$node)
  y <- setNames(rep(NA_real_, nrow(nodes)), nodes$node)
  x[as.character(root_node)] <- 0
  depth[as.character(root_node)] <- 0

  set_x <- function(node) {
    kid <- children[[as.character(node)]]
    if (!is.null(kid)) {
      for (ch in kid) {
        x[as.character(ch)] <<- x[as.character(node)] + edge_len[[paste(node, ch, sep = "_")]]
        depth[as.character(ch)] <<- depth[as.character(node)] + 1
        set_x(ch)
      }
    }
  }
  set_x(root_node)

  leaf_ids <- nodes %>% filter(is_tip) %>% pull(node)
  leaf_labels <- nodes %>% filter(is_tip) %>% pull(label)
  # Preserve the IQ-TREE/Newick tip order, but draw top-to-bottom in that order.
  for (i in seq_along(leaf_ids)) {
    y[as.character(leaf_ids[[i]])] <- length(leaf_ids) - i + 1
  }

  set_y <- function(node) {
    kid <- children[[as.character(node)]]
    if (!is.null(kid)) {
      for (ch in kid) set_y(ch)
      y[as.character(node)] <<- mean(y[as.character(kid)])
    }
  }
  set_y(root_node)

  coords <- nodes %>%
    mutate(
      x = as.numeric(x[as.character(node)]),
      depth = as.numeric(depth[as.character(node)]),
      y = as.numeric(y[as.character(node)])
    )

  edge_coords <- edges %>%
    left_join(coords %>% select(parent = node, parent_x = x, parent_depth = depth, parent_y = y), by = "parent") %>%
    left_join(coords %>% select(child = node, child_x = x, child_depth = depth, child_y = y, child_label = label), by = "child")

  verticals <- edge_coords %>%
    group_by(parent, parent_x, parent_depth) %>%
    summarise(ymin = min(child_y), ymax = max(child_y), .groups = "drop") %>%
    filter(ymin != ymax)

  list(coords = coords, edge_coords = edge_coords, verticals = verticals)
}

format_tip_label <- function(sample_id) {
  case_when(
    sample_id == "23EV612" ~ "23EV612",
    str_detect(sample_id, "^cepa_") ~ str_replace(sample_id, "_barcode", " bc"),
    str_detect(sample_id, "^GCA_|^GCF_") ~ sample_id,
    TRUE ~ sample_id
  )
}

classify_group <- function(analysis_group, country, st) {
  case_when(
    analysis_group == "local_ST2187_comparator" ~ "Uruguay ST2187",
    analysis_group == "local_bovine" ~ "Uruguay ST1 bovine",
    analysis_group == "public_bovine_australia" ~ "Australia ST1 bovine",
    analysis_group == "selected_non_bovine_ST1" ~ "Non-bovine ST1",
    str_detect(country, "China") ~ "China ST1 bovine",
    str_detect(country, "New Zealand") | analysis_group %in% c("voss_2025_reference", "voss_2025_phase1_pilot") ~ "New Zealand ST1 bovine",
    TRUE ~ "Other ST1 bovine"
  )
}

tree <- parse_newick(read_file(tree_file))
xy <- assign_coordinates(tree)

meta <- read_tsv(meta_file, show_col_types = FALSE) %>%
  {
    if (file.exists(final_locus_file)) {
      final_locus <- read_tsv(final_locus_file, show_col_types = FALSE) %>%
        select(sample_id, formal_locus_status)
      left_join(., final_locus, by = "sample_id")
    } else {
      mutate(., formal_locus_status = locus_status)
    }
  } %>%
  mutate(plot_locus_status = coalesce(formal_locus_status, locus_status)) %>%
  mutate(
    phylo_group = classify_group(analysis_group, country, st),
    locus_status_label = recode(
      plot_locus_status,
      ok = "Complete IS3-seh locus",
      seh_at_contig_edge = "seh at contig edge",
      seh_without_nearby_is3 = "seh without nearby IS3",
      module_present_by_blast_not_reannotated = "Module by BLAST screen",
      .default = plot_locus_status
    ),
    tip_label = format_tip_label(sample_id)
  )

tips <- xy$coords %>%
  filter(is_tip) %>%
  rename(sample_id = label) %>%
  left_join(meta, by = "sample_id") %>%
  arrange(desc(y))

if (any(is.na(tips$phylo_group))) {
  missing <- tips %>% filter(is.na(phylo_group)) %>% pull(sample_id)
  stop("Missing metadata for tips: ", paste(missing, collapse = ", "))
}

group_palette <- c(
  "Uruguay ST1 bovine" = "#1F78B4",
  "New Zealand ST1 bovine" = "#4C78A8",
  "China ST1 bovine" = "#E4572E",
  "Australia ST1 bovine" = "#F2A541",
  "Non-bovine ST1" = "#6B8E23",
  "Uruguay ST2187" = "#8E44AD",
  "Other ST1 bovine" = "#777777"
)

locus_palette <- c(
  "Complete IS3-seh locus" = "#222222",
  "seh at contig edge" = "#FFFFFF",
  "Module by BLAST" = "#BDBDBD"
)

max_x <- max(xy$coords$x, na.rm = TRUE)
label_x <- max_x + 0.000035
tile_x <- max_x + 0.000023
subtitle <- "Core-genome phylogeny from Panaroo core alignment (48 genomes; 1,951 core genes; IQ-TREE TN+F+I; SH-aLRT/UFBoot supports in treefile)"

make_tree_plot <- function(use_depth = FALSE) {
  if (use_depth) {
    edge_plot <- xy$edge_coords %>%
      mutate(plot_parent_x = parent_depth, plot_child_x = child_depth)
    vertical_plot <- xy$verticals %>%
      mutate(plot_parent_x = parent_depth)
    tip_plot <- tips %>%
      mutate(plot_x = depth)
    plot_max_x <- max(tip_plot$plot_x, na.rm = TRUE)
    plot_label_x <- plot_max_x + 0.7
    plot_tile_x <- plot_max_x + 0.38
    plot_xlim <- c(0, plot_label_x + 4.1)
    x_lab <- "Relative branch depth"
    plot_subtitle <- "Topology-focused cladogram view of the IQ-TREE core-genome tree; branch lengths are shown uniformly to improve clade readability"
  } else {
    edge_plot <- xy$edge_coords %>%
      mutate(plot_parent_x = parent_x, plot_child_x = child_x)
    vertical_plot <- xy$verticals %>%
      mutate(plot_parent_x = parent_x)
    tip_plot <- tips %>%
      mutate(plot_x = x)
    plot_max_x <- max(tip_plot$plot_x, na.rm = TRUE)
    plot_label_x <- plot_max_x + 0.000035
    plot_tile_x <- plot_max_x + 0.000023
    plot_xlim <- c(0, plot_label_x + 0.00022)
    x_lab <- "Substitutions per site"
    plot_subtitle <- subtitle
  }

  ggplot() +
  geom_segment(
    data = edge_plot,
    aes(x = plot_parent_x, xend = plot_child_x, y = child_y, yend = child_y),
    linewidth = 0.28,
    color = "#3A3A3A",
    lineend = "round"
  ) +
  geom_segment(
    data = vertical_plot,
    aes(x = plot_parent_x, xend = plot_parent_x, y = ymin, yend = ymax),
    linewidth = 0.28,
    color = "#3A3A3A",
    lineend = "round"
  ) +
  geom_tile(
    data = tip_plot,
    aes(x = plot_tile_x, y = y, fill = locus_status_label),
    width = ifelse(use_depth, 0.22, 0.000006),
    height = 0.66,
    color = "#555555",
    linewidth = 0.12
  ) +
  geom_point(
    data = tip_plot,
    aes(x = plot_x, y = y, color = phylo_group),
    size = 2.25,
    alpha = 0.98
  ) +
  geom_text(
    data = tip_plot,
    aes(x = plot_label_x, y = y, label = tip_label, color = phylo_group),
    hjust = 0,
    size = 2.65,
    family = "Helvetica",
    show.legend = FALSE
  ) +
  scale_color_manual(name = "Genome group", values = group_palette) +
  scale_fill_manual(name = "seh locus status", values = locus_palette) +
  labs(
    title = "Core-genome phylogeny of seh-positive ST1 genomes and ST2187 comparator",
    subtitle = plot_subtitle,
    x = x_lab,
    y = NULL,
    caption = "Tip colors denote sampling/genomic group. The black/white/grey strip marks the status of the IS3-associated seh locus."
  ) +
  coord_cartesian(xlim = plot_xlim, clip = "off") +
  theme_minimal(base_family = "Helvetica", base_size = 10) +
  theme(
    plot.background = element_rect(fill = "white", color = NA),
    panel.background = element_rect(fill = "white", color = NA),
    panel.grid.major.y = element_blank(),
    panel.grid.minor = element_blank(),
    axis.text.y = element_blank(),
    axis.ticks.y = element_blank(),
    axis.text.x = element_text(color = "#333333", size = 8),
    axis.title.x = element_text(color = "#333333", size = 9, margin = margin(t = 8)),
    plot.title = element_text(face = "bold", size = 13, color = "#1F1F1F"),
    plot.subtitle = element_text(size = 8.5, color = "#4A4A4A", margin = margin(b = 8)),
    plot.caption = element_text(size = 7.8, color = "#555555", hjust = 0),
    legend.position = "bottom",
    legend.box = "vertical",
    legend.title = element_text(face = "bold", size = 8),
    legend.text = element_text(size = 8),
    plot.margin = margin(12, 48, 10, 10)
  ) +
  guides(
    color = guide_legend(override.aes = list(size = 3), nrow = 2, byrow = TRUE),
    fill = guide_legend(override.aes = list(color = "#555555"), nrow = 1)
  )
}

phylogram_plot <- make_tree_plot(use_depth = FALSE)
cladogram_plot <- make_tree_plot(use_depth = TRUE)

ggsave(file.path(outdir, "figure4_core_genome_tree_phylogram_ST1_ST2187.pdf"), phylogram_plot, width = 10.5, height = 13.5, device = cairo_pdf)
ggsave(file.path(outdir, "figure4_core_genome_tree_phylogram_ST1_ST2187.svg"), phylogram_plot, width = 10.5, height = 13.5)
ggsave(file.path(outdir, "figure4_core_genome_tree_phylogram_ST1_ST2187.png"), phylogram_plot, width = 10.5, height = 13.5, dpi = 320, bg = "white")

ggsave(file.path(outdir, "figure4_core_genome_tree_cladogram_ST1_ST2187.pdf"), cladogram_plot, width = 10.5, height = 13.5, device = cairo_pdf)
ggsave(file.path(outdir, "figure4_core_genome_tree_cladogram_ST1_ST2187.svg"), cladogram_plot, width = 10.5, height = 13.5)
ggsave(file.path(outdir, "figure4_core_genome_tree_cladogram_ST1_ST2187.png"), cladogram_plot, width = 10.5, height = 13.5, dpi = 320, bg = "white")

tip_table <- tips %>%
  select(sample_id, tip_label, phylo_group, st, host, source, country, year, locus_status_label, x, y) %>%
  arrange(desc(y))
write_tsv(tip_table, file.path(outdir, "figure4_core_genome_tree_tip_order.tsv"))

caption <- paste0(
  "Figure 2. Core-genome phylogeny of seh-positive S. aureus ST1 genomes and the local ST2187 comparator. ",
  "The tree was inferred from the Panaroo core-gene alignment (48 genomes, 1,951 core genes; alignment length 2,138,550 nt) using IQ-TREE under the TN+F+I model. ",
  "Tip colors indicate genome group and the adjacent strip indicates whether the IS3-associated seh locus was complete or located at a contig edge. ",
  "The ST2187 comparator allows assessment of whether the conserved IS3-seh module is restricted to ST1 or occurs in a related non-ST1 genomic background."
)
write_lines(caption, file.path(outdir, "figure4_core_genome_tree_caption.txt"))

message("Wrote tree figures to: ", outdir)
