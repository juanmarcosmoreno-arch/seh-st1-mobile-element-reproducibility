#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(ggplot2)
  library(gggenes)
  library(dplyr)
  library(readr)
  library(stringr)
  library(grid)
})

root <- "/Users/juanmoreno/Documents/R/GridION"
out_dir <- file.path(root, "results/seh_st1_bovine/final_paper_figures")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

tree_file <- file.path(root, "results/seh_st1_bovine/phylogenomics_set/iqtree_core/seh_st1_core.treefile")
final_table <- file.path(root, "results/seh_st1_bovine/final_tables/final_genome_locus_tree_table.tsv")
features_path <- file.path(root, "results/seh_st1_bovine/synteny_comparison/combined_seh_synteny_features_normalized.tsv")
summary_path <- file.path(root, "results/seh_st1_bovine/synteny_comparison/combined_seh_synteny_summary.tsv")
group_summary_path <- file.path(root, "results/seh_st1_bovine/synteny_comparison/combined_seh_synteny_group_conservation.tsv")

save_plot <- function(plot, stem, width, height, dpi = 450) {
  ggsave(file.path(out_dir, paste0(stem, ".pdf")), plot, width = width, height = height, device = cairo_pdf)
  ggsave(file.path(out_dir, paste0(stem, ".svg")), plot, width = width, height = height)
  ggsave(file.path(out_dir, paste0(stem, ".png")), plot, width = width, height = height, dpi = dpi, bg = "white")
}

group_palette <- c(
  "Uruguay ST1 bovine" = "#1F77B4",
  "New Zealand ST1 bovine" = "#4E79A7",
  "China ST1 bovine" = "#E4572E",
  "Australia ST1 bovine" = "#F2A541",
  "Non-bovine ST1" = "#6B8E23",
  "Uruguay ST2187" = "#8E44AD"
)

module_colors <- c(
  "Complete IS3-654 bp-seh" = "#222222",
  "seh at contig edge" = "#FFFFFF"
)

neutral <- "#3A3A3A"
grid_col <- "#E7EBEF"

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
      while (j <= length(chars) && !(chars[[j]] %in% special)) j <- j + 1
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
      lengths <- numeric()
      repeat {
        child <- parse_subtree()
        len <- 0
        if (tokens[[pos]] == ":") {
          pos <<- pos + 1
          len <- as.numeric(tokens[[pos]])
          pos <<- pos + 1
        }
        children <- c(children, child)
        lengths <- c(lengths, len)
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
      if (!(tokens[[pos]] %in% c(",", ")", ":", ";"))) {
        label <- tokens[[pos]]
        pos <<- pos + 1
      }
      node <- new_node(label, FALSE)
      for (k in seq_along(children)) {
        edges <<- bind_rows(edges, tibble(parent = node, child = children[[k]], length = lengths[[k]]))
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

assign_tree_coordinates <- function(tree) {
  nodes <- tree$nodes
  edges <- tree$edges
  children <- split(edges$child, edges$parent)
  edge_len <- setNames(edges$length, paste(edges$parent, edges$child, sep = "_"))
  root_node <- tree$root

  depth <- setNames(rep(NA_real_, nrow(nodes)), nodes$node)
  x <- setNames(rep(NA_real_, nrow(nodes)), nodes$node)
  y <- setNames(rep(NA_real_, nrow(nodes)), nodes$node)
  depth[as.character(root_node)] <- 0
  x[as.character(root_node)] <- 0

  set_x <- function(node) {
    kid <- children[[as.character(node)]]
    if (!is.null(kid)) {
      for (ch in kid) {
        depth[as.character(ch)] <<- depth[as.character(node)] + 1
        x[as.character(ch)] <<- x[as.character(node)] + edge_len[[paste(node, ch, sep = "_")]]
        set_x(ch)
      }
    }
  }
  set_x(root_node)

  leaf_ids <- nodes %>% filter(is_tip) %>% pull(node)
  for (i in seq_along(leaf_ids)) y[as.character(leaf_ids[[i]])] <- length(leaf_ids) - i + 1

  set_y <- function(node) {
    kid <- children[[as.character(node)]]
    if (!is.null(kid)) {
      for (ch in kid) set_y(ch)
      y[as.character(node)] <<- mean(y[as.character(kid)])
    }
  }
  set_y(root_node)

  coords <- nodes %>% mutate(
    x = as.numeric(x[as.character(node)]),
    depth = as.numeric(depth[as.character(node)]),
    y = as.numeric(y[as.character(node)])
  )

  edge_coords <- edges %>%
    left_join(coords %>% select(parent = node, parent_x = x, parent_depth = depth, parent_y = y), by = "parent") %>%
    left_join(coords %>% select(child = node, child_x = x, child_depth = depth, child_y = y, child_label = label), by = "child")

  verticals <- edge_coords %>%
    group_by(parent, parent_depth) %>%
    summarise(ymin = min(child_y), ymax = max(child_y), .groups = "drop") %>%
    filter(ymin != ymax)

  list(coords = coords, edge_coords = edge_coords, verticals = verticals)
}

short_tip_label <- function(sample_id) {
  case_when(
    sample_id == "23EV612" ~ "23EV612",
    str_detect(sample_id, "^cepa_") ~ str_replace(sample_id, "_barcode", " bc"),
    TRUE ~ sample_id
  )
}

country_short <- function(country) {
  case_when(
    str_detect(country, "Uruguay") ~ "UY",
    str_detect(country, "New Zealand") ~ "NZ",
    str_detect(country, "China") ~ "CN",
    str_detect(country, "Australia") ~ "AU",
    str_detect(country, "Netherlands") ~ "NL",
    str_detect(country, "Spain") ~ "ES",
    str_detect(country, "South Korea") ~ "KR",
    TRUE ~ "NA"
  )
}

source_short <- function(host, source, group) {
  case_when(
    group == "Uruguay ST2187" ~ "bovine milk",
    group %in% c("Uruguay ST1 bovine", "New Zealand ST1 bovine", "China ST1 bovine", "Australia ST1 bovine") ~ "bovine milk",
    str_detect(host, "Homo") ~ "human",
    str_detect(host, "Canis") ~ "dog",
    str_detect(host, "Sus") ~ "swine",
    str_detect(source, regex("Sus|swine|pig", ignore_case = TRUE)) ~ "swine",
    TRUE ~ "other"
  )
}

status_label <- function(status, gap) {
  ifelse(status == "ok" & gap == "654", "Complete IS3-654 bp-seh", "seh at contig edge")
}

final <- read_tsv(final_table, show_col_types = FALSE) %>%
  mutate(
    tip_label = short_tip_label(sample_id),
    country_code = country_short(country),
    source_code = source_short(host, source, tree_phylo_group),
    module_status = status_label(formal_locus_status, is3_seh_coordinate_gap_bp),
    seh_code = ifelse(seh_present == "TRUE", "seh+", "seh-"),
    st_code = st
  )

# Figure 1: tree plus annotation columns.
tree <- parse_newick(read_file(tree_file))
xy <- assign_tree_coordinates(tree)
tips <- xy$coords %>%
  filter(is_tip) %>%
  rename(sample_id = label) %>%
  left_join(final, by = "sample_id") %>%
  arrange(desc(y))

edge_plot <- xy$edge_coords %>% mutate(px = parent_depth, cx = child_depth)
vertical_plot <- xy$verticals %>% mutate(px = parent_depth)
max_depth <- max(tips$depth, na.rm = TRUE)
label_x <- max_depth + 0.45

ann_columns <- tibble(
  column = c("ST", "Source", "Country", "seh", "Module"),
  x = c(max_depth + 4.6, max_depth + 5.9, max_depth + 7.35, max_depth + 8.5, max_depth + 9.85)
)

ann <- tips %>%
  transmute(
    sample_id, y,
    ST = st_code,
    Source = source_code,
    Country = country_code,
    seh = seh_code,
    Module = ifelse(module_status == "Complete IS3-654 bp-seh", "complete", "edge")
  ) %>%
  tidyr::pivot_longer(cols = c("ST", "Source", "Country", "seh", "Module"), names_to = "column", values_to = "value") %>%
  left_join(ann_columns, by = "column") %>%
  mutate(
    fill_hex = case_when(
      column == "Module" & value == "complete" ~ "#222222",
      column == "Module" & value == "edge" ~ "#FFFFFF",
      column == "seh" ~ "#F4D35E",
      column == "ST" & value == "ST2187" ~ "#EADCF4",
      column == "ST" ~ "#DCEAF7",
      column == "Country" ~ "#F3F4F6",
      TRUE ~ "#EEF3F7"
    ),
    text_col = ifelse(column == "Module" & value == "complete", "white", "#20242A")
  )

figure1 <- ggplot() +
  geom_segment(data = edge_plot, aes(x = px, xend = cx, y = child_y, yend = child_y), color = neutral, linewidth = 0.28) +
  geom_segment(data = vertical_plot, aes(x = px, xend = px, y = ymin, yend = ymax), color = neutral, linewidth = 0.28) +
  geom_point(data = tips, aes(x = depth, y = y, color = tree_phylo_group), size = 2.15) +
  geom_text(data = tips, aes(x = label_x, y = y, label = tip_label, color = tree_phylo_group), hjust = 0, size = 2.35, show.legend = FALSE) +
  geom_tile(data = ann, aes(x = x, y = y, fill = fill_hex), width = 1.08, height = 0.72, color = "#B8C0C8", linewidth = 0.12) +
  geom_text(data = ann, aes(x = x, y = y, label = value, color = NULL), color = ann$text_col, size = 2.15) +
  geom_text(data = ann_columns, aes(x = x, y = max(tips$y) + 1.35, label = column), size = 2.7, fontface = "bold", color = "#20242A") +
  scale_fill_identity() +
  scale_color_manual(values = group_palette, name = "Genome group") +
  coord_cartesian(xlim = c(0, max_depth + 10.9), ylim = c(0.5, max(tips$y) + 2.2), clip = "off") +
  labs(
    title = "Core-genome phylogeny and IS3-associated seh locus status",
    subtitle = "Panaroo/IQ-TREE core-genome tree of 47 ST1 genomes and one ST2187 comparator; side columns summarize metadata and module recovery.",
    x = "Relative branch depth",
    y = NULL,
    caption = "Module column: complete = IS3-family transposase and seh recovered on the same contig with a 654 bp coordinate gap; edge = seh at contig edge."
  ) +
  theme_minimal(base_size = 10) +
  theme(
    plot.title = element_text(face = "bold", size = 14, color = "#20242A"),
    plot.subtitle = element_text(size = 9, color = "#65717F"),
    plot.caption = element_text(size = 7.5, hjust = 0, color = "#58616B"),
    panel.grid.major.y = element_blank(),
    panel.grid.minor = element_blank(),
    panel.grid.major.x = element_line(color = grid_col, linewidth = 0.35),
    axis.text.y = element_blank(),
    axis.ticks.y = element_blank(),
    axis.title.x = element_text(size = 9, color = "#30363D"),
    axis.text.x = element_text(size = 8, color = "#65717F"),
    legend.position = "bottom",
    legend.title = element_text(face = "bold", size = 8),
    legend.text = element_text(size = 8),
    plot.margin = margin(10, 22, 8, 10)
  ) +
  guides(color = guide_legend(nrow = 2, byrow = TRUE, override.aes = list(size = 3)))

save_plot(figure1, "Figure1_core_genome_tree_locus_status", 13.5, 12.5)

# Shared synteny data prep for Figures 2 and 3.
features <- read_tsv(features_path, show_col_types = FALSE)
summary <- read_tsv(summary_path, show_col_types = FALSE)

feature_len <- as.numeric(features$raw_end) - as.numeric(features$raw_start) + 1
features$xmin0 <- as.numeric(features$normalized_pos)
features$xmax0 <- features$xmin0 + feature_len
seh_pos <- features %>% filter(category == "seh") %>% select(sample_id, seh_x = xmin0)
features <- features %>%
  left_join(seh_pos, by = "sample_id") %>%
  mutate(
    xmin = xmin0 - seh_x,
    xmax = xmax0 - seh_x,
    forward = strand == "+",
    category_plot = case_when(
      category == "IS3" ~ "IS3",
      category == "seh" ~ "seh",
      category == "mobile" ~ "mobile element",
      TRUE ~ "other CDS"
    ),
    category_plot = factor(category_plot, levels = c("IS3", "seh", "mobile element", "other CDS"))
  )

plot_label <- function(x) {
  case_when(
    x == "IS3_transposase" ~ "IS3",
    x == "Protein NO VEIN, C-terminal" ~ "NO VEIN",
    str_detect(x, "Zn-dependent hydrolase") ~ "Zn hydrolase",
    x == "Acetyltransferase" ~ "acetyltransferase",
    TRUE ~ x
  )
}

label_genes <- c("IS3_transposase", "seh", "Protein NO VEIN, C-terminal", "Acetyltransferase", "tauE", "cstR", "cstA", "cstB", "sqr", "dus", "rlmH", "adsA")
features$label_text <- ifelse(features$label %in% label_genes | features$category %in% c("IS3", "seh"), plot_label(features$label), "")

sample_label_map <- c(
  "23EV612" = "23EV612 NZ ref",
  "cepa_17_barcode01" = "UY cepa 17",
  "cepa_21_barcode03" = "UY cepa 21",
  "cepa_30_barcode06" = "UY cepa 30",
  "cepa_52_barcode09" = "UY cepa 52",
  "cepa_98_barcode16" = "UY cepa 98",
  "cepa_107_barcode19" = "UY cepa 107",
  "cepa_202_barcode21" = "UY cepa 202",
  "B1822_S7_L001" = "NZ B1822",
  "B916_S394" = "NZ B916",
  "GCF_051990345.1" = "China SH9",
  "GCF_051990445.1" = "China SH52",
  "GCF_051990565.1" = "China SH43",
  "GCA_001680935.1" = "Australia Sa12-002",
  "GCA_001681155.1" = "Australia Sa14-001",
  "GCA_024360105.1" = "Human feces NL",
  "GCA_024360085.1" = "Human blood NL",
  "GCA_024360145.1" = "Human feces NL 2",
  "GCA_029415515.1" = "Swine-associated ES",
  "GCA_030734435.1" = "Dog nares AU",
  "GCA_030725665.1" = "Dog lesion AU",
  "GCA_042841285.1" = "Human SSTI CN",
  "GCA_042841385.1" = "Human urine CN",
  "GCA_054561055.1" = "Human pleural KR",
  "GCA_054558875.1" = "Human blood KR",
  "cepa_18_barcode02" = "UY cepa 18 ST2187"
)

make_y_labels <- function(samples) {
  labs <- sample_label_map[samples]
  labs[is.na(labs)] <- samples[is.na(labs)]
  labs
}

gene_palette <- c(
  "IS3" = "#C43C35",
  "seh" = "#D8A100",
  "mobile element" = "#7E62A3",
  "other CDS" = "#A8BDD2"
)

base_gene_theme <- theme_minimal(base_size = 10) +
  theme(
    plot.title = element_text(face = "bold", size = 14, color = "#20242A"),
    plot.subtitle = element_text(size = 9, color = "#65717F"),
    panel.grid.major.y = element_blank(),
    panel.grid.minor = element_blank(),
    panel.grid.major.x = element_line(color = grid_col, linewidth = 0.35),
    axis.title.y = element_blank(),
    axis.text.y = element_text(size = 8, color = "#20242A"),
    axis.text.x = element_text(size = 8, color = "#65717F"),
    axis.title.x = element_text(size = 9, color = "#30363D"),
    legend.position = "bottom",
    legend.title = element_blank(),
    plot.margin = margin(10, 12, 8, 10)
  )

plot_synteny <- function(samples, title, subtitle, height_ref = 0.78, label_size = 2.15) {
  df <- features %>% filter(sample_id %in% samples)
  df$sample_id <- factor(df$sample_id, levels = rev(samples), labels = rev(make_y_labels(samples)))
  df <- df %>% filter(xmax >= -10500, xmin <= 10500)
  labs <- df %>%
    filter(label_text != "", xmax >= -10500, xmin <= 10500) %>%
    filter(!(label_text %in% c("dus", "sqr", "cstB") & abs(xmin) > 8500))

  ggplot(df, aes(xmin = xmin / 1000, xmax = xmax / 1000, y = sample_id, fill = category_plot, forward = forward)) +
    annotate("rect", xmin = -1.31, xmax = -0.65, ymin = -Inf, ymax = Inf, fill = "#F5C9C5", alpha = 0.28) +
    annotate("rect", xmin = -0.654, xmax = 0, ymin = -Inf, ymax = Inf, fill = "#F8E5A4", alpha = 0.35) +
    annotate("rect", xmin = 0, xmax = 0.73, ymin = -Inf, ymax = Inf, fill = "#F4D35E", alpha = 0.25) +
    geom_gene_arrow(arrowhead_height = unit(3.0, "mm"), arrowhead_width = unit(1.1, "mm"),
                    arrow_body_height = unit(2.75, "mm"), color = "#48525C", linewidth = 0.23) +
    geom_gene_label(data = labs, aes(label = label_text), size = label_size, min.size = 1.25,
                    grow = TRUE, padding.x = unit(0.65, "mm"), padding.y = unit(0.12, "mm")) +
    annotate("segment", x = -0.654, xend = 0, y = length(samples) + 0.25, yend = length(samples) + 0.25,
             linewidth = 0.45, color = "#8A6D00") +
    annotate("text", x = -0.327, y = length(samples) + 0.50, label = "654 bp spacer", size = 2.7, color = "#6B5400") +
    geom_vline(xintercept = 0, color = "#D8A100", linewidth = 0.45, linetype = "dotted") +
    scale_fill_manual(values = gene_palette, drop = FALSE) +
    scale_x_continuous(limits = c(-10.5, 10.5), breaks = seq(-10, 10, by = 5)) +
    labs(title = title, subtitle = subtitle, x = "Position relative to seh start (kb)") +
    base_gene_theme
}

fig2_samples <- c(
  "23EV612",
  "cepa_17_barcode01", "cepa_21_barcode03", "cepa_30_barcode06", "cepa_52_barcode09",
  "cepa_98_barcode16", "cepa_107_barcode19", "cepa_202_barcode21",
  "B1822_S7_L001", "B916_S394",
  "GCF_051990345.1", "GCF_051990445.1", "GCF_051990565.1",
  "GCA_001680935.1", "GCA_001681155.1"
)
fig2_samples <- fig2_samples[fig2_samples %in% unique(features$sample_id)]
figure2 <- plot_synteny(
  fig2_samples,
  "Bovine ST1 synteny of the seh locus",
  "Uruguay, New Zealand, China and Australia bovine-associated ST1 loci preserve the IS3-654 bp-seh module."
)
save_plot(figure2, "Figure2_bovine_ST1_seh_locus_synteny", 12.8, 7.8)

fig3_samples <- c(
  "23EV612",
  "GCA_024360105.1", "GCA_024360085.1", "GCA_024360145.1",
  "GCA_029415515.1", "GCA_030734435.1", "GCA_030725665.1",
  "GCA_042841285.1", "GCA_042841385.1", "GCA_054561055.1", "GCA_054558875.1",
  "cepa_18_barcode02"
)
fig3_samples <- fig3_samples[fig3_samples %in% unique(features$sample_id)]
figure3 <- plot_synteny(
  fig3_samples,
  "Cross-background conservation of the IS3-seh module",
  "Selected non-bovine ST1 genomes and the local ST2187 comparator retain the central module despite variable flanking context.",
  height_ref = 0.65,
  label_size = 2.05
)
save_plot(figure3, "Figure3_cross_background_IS3_seh_module", 12.8, 6.4)

# Figure 4: extended context conservation, as a dot/range plot.
group_summary <- read_tsv(group_summary_path, show_col_types = FALSE) %>%
  mutate(
    group_label = recode(
      group,
      "voss_2025_reference" = "23EV612 reference",
      "voss_2025_phase1_pilot" = "New Zealand bovine ST1",
      "local_bovine" = "Uruguay bovine ST1",
      "public_bovine_australia" = "Australia bovine ST1",
      "public_bovine" = "China bovine ST1",
      "selected_non_bovine_ST1" = "Non-bovine ST1",
      "local_ST2187_comparator" = "ST2187 comparator"
    ),
    mean = as.numeric(mean_jaccard_vs_23EV612),
    min = as.numeric(min_jaccard_vs_23EV612),
    max = as.numeric(max_jaccard_vs_23EV612),
    n = as.integer(n),
    group_label = factor(group_label, levels = group_label[order(mean)])
  )

figure4 <- ggplot(group_summary, aes(y = group_label)) +
  geom_segment(aes(x = min, xend = max, yend = group_label), linewidth = 2.2, color = "#B8C7D6", lineend = "round") +
  geom_point(aes(x = mean), size = 4.2, shape = 21, fill = "#4E79A7", color = "#253B53", stroke = 0.65) +
  geom_text(aes(x = pmin(max + 0.035, 1.035), label = sprintf("%.3f  (n=%d)", mean, n)), hjust = 0, size = 3.2, color = "#20242A") +
  scale_x_continuous(limits = c(0, 1.12), breaks = seq(0, 1, by = 0.25)) +
  labs(
    title = "Extended flanking-region conservation relative to 23EV612",
    subtitle = "Points show group mean Jaccard similarity of flanking gene labels; horizontal ranges show observed min-max values.",
    x = "Jaccard similarity of extended flanking gene context vs 23EV612",
    y = NULL,
    caption = "The central IS3-654 bp-seh module is conserved in all complete recoverable loci; lower similarity reflects variation in the extended neighborhood."
  ) +
  theme_minimal(base_size = 10) +
  theme(
    plot.title = element_text(face = "bold", size = 14, color = "#20242A"),
    plot.subtitle = element_text(size = 9, color = "#65717F"),
    plot.caption = element_text(size = 7.5, hjust = 0, color = "#58616B"),
    panel.grid.major.y = element_blank(),
    panel.grid.minor = element_blank(),
    panel.grid.major.x = element_line(color = grid_col, linewidth = 0.35),
    axis.text.y = element_text(size = 9, color = "#20242A"),
    axis.text.x = element_text(size = 8, color = "#65717F"),
    axis.title.x = element_text(size = 9, color = "#30363D"),
    plot.margin = margin(10, 18, 8, 10)
  )

save_plot(figure4, "Figure4_extended_flanking_context_conservation", 9.8, 5.2)

captions <- c(
  "Figure 1. Core-genome phylogeny and IS3-associated seh locus status. The tree was inferred from the Panaroo core-gene alignment using IQ-TREE and is shown as a topology-focused cladogram for readability. Tip colors indicate genome group/origin. Side columns show sequence type, source category, country code, seh status and whether the complete IS3-654 bp-seh module was recovered.",
  "",
  "Figure 2. Bovine ST1 synteny of the seh locus. Gene maps were generated from Bakta annotations and normalized so the nearest IS3-family transposase is displayed upstream of seh. Uruguayan bovine ST1 isolates, New Zealand representatives including 23EV612, public Chinese bovine ST1 genomes and two Australian bovine ST1 genomes preserve the IS3-654 bp-seh module.",
  "",
  "Figure 3. Cross-background comparison of the IS3-seh module. Selected non-bovine ST1 genomes and the local ST2187 comparator retain the central IS3-654 bp-seh module, whereas the broader flanking context varies among genomic backgrounds.",
  "",
  "Figure 4. Extended flanking-region conservation relative to 23EV612. Points show mean Jaccard similarity of flanking gene labels by group and horizontal ranges show observed min-max values. The result supports conservation of the central IS3-seh module with group-dependent variation in the extended genomic neighborhood."
)
writeLines(captions, file.path(out_dir, "final_figure_captions.txt"))

message("Wrote final paper figures to: ", out_dir)
