# ==============================================================================
# Core piRNA and RNAi Pathway Gene Expression Across Whole-Body Cell Types
# Reproduces: Fig. S25 (germline vs. ovarian soma vs. non-gonadal soma
#             expression of core piRNA and RNAi pathway genes in whole body).
#
# Non-decontX whole-body Fly Cell Atlas (n = 127,793 nuclei, 24 cell types)
#
# Required input file (included directly in this repository):
#   - data/piRNA_RNAi/body_piRNA_RNAi_viral_expression.rds
#     (compact 18-gene x 127,793-cell normalized expression matrix with
#      barcode-matched ScType cell-type annotations; upstream SoloTE matrices
#      are archived on Zenodo: https://zenodo.org/records/21018118)
#
# Core piRNA (8 genes): piwi, armi, vret, tj, Hen1, aub, squ, vas
#   (excludes AGO1 [miRNA] and AGO3 [ubiquitous intronic snRNA-seq signal])
# RNAi (2 genes): Dcr-2, AGO2
# ==============================================================================

suppressPackageStartupMessages({
  library(tidyverse)
  library(Matrix)
  library(patchwork)
  library(scales)
})

expr_rds_path <- "data/piRNA_RNAi/body_piRNA_RNAi_viral_expression.rds"
out_dir       <- "results/piRNA_response"
csv_out       <- file.path(out_dir, "piRNA_RNAi_somatic_vs_germline_summary.csv")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

pirna_genes      <- c("piwi", "armi", "vret", "tj", "Hen1", "aub", "squ", "vas")
rnai_genes       <- c("Dcr-2", "AGO2")
all_genes        <- c(pirna_genes, rnai_genes)
germline_cts     <- c("germline cell", "spermatocyte")
ovarian_soma_cts <- c("follicle cell")
lineage_levels   <- c("Germline", "Ovarian soma", "Non-gonadal soma")

# ------------------------------------------------------------------------------
# 1. Load precomputed summary CSV if available; otherwise compute from RDS
# ------------------------------------------------------------------------------
if (!file.exists(csv_out)) {
  pi_obj       <- readRDS(expr_rds_path)
  expr_mat     <- pi_obj$expression
  celltype_vec <- pi_obj$metadata$celltype
  stopifnot(identical(colnames(expr_mat), rownames(pi_obj$metadata)))

  expr_df <- as.data.frame(t(as.matrix(expr_mat[all_genes, , drop = FALSE]))) %>%
    as_tibble(rownames = "barcode") %>%
    mutate(
      celltype = celltype_vec,
      lineage  = factor(
        case_when(
          celltype %in% germline_cts     ~ "Germline",
          celltype %in% ovarian_soma_cts ~ "Ovarian soma",
          TRUE                           ~ "Non-gonadal soma"
        ),
        levels = lineage_levels
      ),
      pirna_mean = rowMeans(across(all_of(pirna_genes))),
      rnai_mean  = rowMeans(across(all_of(rnai_genes)))
    )
  rm(pi_obj, expr_mat); gc(verbose = FALSE)

  pw_summary <- expr_df %>%
    select(celltype, lineage, pirna_mean, rnai_mean) %>%
    pivot_longer(c(pirna_mean, rnai_mean), names_to = "pathway_key", values_to = "expr") %>%
    mutate(
      pathway = recode(
        pathway_key,
        "pirna_mean" = "Core piRNA pathway (8 genes)",
        "rnai_mean"  = "RNAi pathway (Dcr-2, AGO2)"
      )
    ) %>%
    group_by(pathway, lineage, celltype) %>%
    summarise(
      n_total        = n(),
      n_expressing   = sum(expr > 0),
      pct_expressing = round(100 * mean(expr > 0), 2),
      mean_expr      = mean(expr),
      sd_expr        = sd(expr),
      sem            = sd_expr / sqrt(n_total),
      ci95           = qt(0.975, df = pmax(n_total - 1, 1)) * sem,
      mean_expr_gt0  = ifelse(n_expressing > 0, mean(expr[expr > 0]), NA_real_),
      .groups        = "drop"
    )

  gene_summary <- expr_df %>%
    select(celltype, lineage, all_of(all_genes)) %>%
    pivot_longer(all_of(all_genes), names_to = "gene", values_to = "expr") %>%
    mutate(pathway = ifelse(gene %in% rnai_genes, "RNAi", "Core piRNA")) %>%
    group_by(pathway, gene, lineage, celltype) %>%
    summarise(
      n_total        = n(),
      n_expressing   = sum(expr > 0),
      pct_expressing = round(100 * mean(expr > 0), 2),
      mean_expr      = mean(expr),
      sd_expr        = sd(expr),
      sem            = sd_expr / sqrt(n_total),
      ci95           = qt(0.975, df = pmax(n_total - 1, 1)) * sem,
      mean_expr_gt0  = ifelse(n_expressing > 0, mean(expr[expr > 0]), NA_real_),
      .groups        = "drop"
    )

  csv_tbl <- bind_rows(
    pw_summary %>%
      transmute(
        level = "Pathway",
        pathway = as.character(pathway),
        gene = ifelse(grepl("piRNA", pathway), "core_piRNA_8gene_mean", "RNAi_2gene_mean"),
        lineage = as.character(lineage),
        celltype = as.character(celltype),
        n_total, n_expressing, pct_expressing,
        mean_expr, sd_expr, sem, ci95, mean_expr_gt0
      ),
    gene_summary %>%
      transmute(
        level = "Gene",
        pathway = paste0(pathway, " pathway"),
        gene = as.character(gene),
        lineage = as.character(lineage),
        celltype = as.character(celltype),
        n_total, n_expressing, pct_expressing,
        mean_expr, sd_expr, sem, ci95, mean_expr_gt0
      )
  )
  write_csv(csv_tbl, csv_out)
} else {
  csv_tbl <- read_csv(csv_out, show_col_types = FALSE)
}

# ------------------------------------------------------------------------------
# 2. Prepare plotting data frames
# ------------------------------------------------------------------------------
pw_summary <- csv_tbl %>%
  filter(level == "Pathway") %>%
  mutate(
    lineage = factor(lineage, levels = lineage_levels),
    pathway_label = ifelse(grepl("piRNA", pathway), "piRNA pathway", "RNAi pathway"),
    pathway_label = factor(pathway_label, levels = c("piRNA pathway", "RNAi pathway"))
  )

ct_levels <- pw_summary %>%
  filter(pathway_label == "piRNA pathway") %>%
  arrange(lineage, desc(mean_expr)) %>%
  pull(celltype)

pw_summary <- pw_summary %>%
  mutate(celltype = factor(celltype, levels = ct_levels)) %>%
  group_by(pathway_label) %>%
  mutate(
    y_max   = max(mean_expr + ci95, na.rm = TRUE),
    label_y = mean_expr + ci95 + 0.03 * y_max,
    n_label = comma(n_expressing)
  ) %>%
  ungroup()

gene_summary <- csv_tbl %>%
  filter(level == "Gene") %>%
  mutate(
    lineage    = factor(lineage, levels = lineage_levels),
    gene       = factor(gene, levels = all_genes),
    celltype   = factor(celltype, levels = ct_levels),
    pw_tag     = ifelse(gene %in% rnai_genes, "RNAi", "piRNA"),
    gene_facet = factor(
      paste0(gene, " (", pw_tag, ")"),
      levels = paste0(all_genes, " (", ifelse(all_genes %in% rnai_genes, "RNAi", "piRNA"), ")")
    )
  ) %>%
  group_by(gene_facet) %>%
  mutate(
    y_max   = max(mean_expr + ci95, na.rm = TRUE),
    label_y = mean_expr + ci95 + 0.035 * y_max,
    y_upper = y_max * 1.40,
    n_label = comma(n_expressing)
  ) %>%
  ungroup()

lineage_colors <- c(
  "Germline"         = "#D95F02",
  "Ovarian soma"     = "#7570B3",
  "Non-gonadal soma" = "#2B6CB0"
)

clean_theme <- theme_classic(base_size = 12) +
  theme(
    axis.line       = element_line(color = "black", linewidth = 0.6),
    axis.ticks      = element_line(color = "black", linewidth = 0.5),
    axis.text.y     = element_text(color = "black", size = 10),
    axis.title      = element_text(color = "black", face = "bold", size = 11.5),
    plot.title      = element_text(color = "black", face = "bold", size = 12.5, hjust = 0),
    legend.position = "top",
    legend.title    = element_blank(),
    legend.text     = element_text(size = 11, color = "black")
  )

# Compute exact cell-level overall mean for each lineage (pooled across all cells)
pw_lineage_ref <- pw_summary %>%
  group_by(pathway_label, lineage) %>%
  summarise(
    lineage_mean = sum(mean_expr * n_total) / sum(n_total),
    .groups      = "drop"
  )

gene_lineage_ref <- gene_summary %>%
  group_by(gene_facet, lineage) %>%
  summarise(
    lineage_mean = sum(mean_expr * n_total) / sum(n_total),
    .groups      = "drop"
  )

# ------------------------------------------------------------------------------
# 3. PLOT 1: Minimal Pathway-Level Figure (A. piRNA pathway, B. RNAi pathway)
# ------------------------------------------------------------------------------
make_simple_panel <- function(pw_label, panel_title, show_x = FALSE) {
  sub_df <- pw_summary %>% filter(pathway_label == pw_label)
  ref_df <- pw_lineage_ref %>% filter(pathway_label == pw_label)
  y_top  <- max(sub_df$label_y, na.rm = TRUE) * 1.30

  g_mean <- ref_df$lineage_mean[ref_df$lineage == "Germline"]
  o_mean <- ref_df$lineage_mean[ref_df$lineage == "Ovarian soma"]
  s_mean <- ref_df$lineage_mean[ref_df$lineage == "Non-gonadal soma"]

  p <- ggplot(sub_df, aes(x = celltype, y = mean_expr, fill = lineage)) +
    geom_hline(yintercept = g_mean, linetype = "dashed", color = lineage_colors["Germline"],         linewidth = 0.6, alpha = 0.65) +
    geom_hline(yintercept = o_mean, linetype = "dashed", color = lineage_colors["Ovarian soma"],     linewidth = 0.6, alpha = 0.65) +
    geom_hline(yintercept = s_mean, linetype = "dashed", color = lineage_colors["Non-gonadal soma"], linewidth = 0.6, alpha = 0.65) +
    geom_col(width = 0.72, color = "black", linewidth = 0.25) +
    geom_errorbar(
      aes(ymin = pmax(mean_expr - ci95, 0), ymax = mean_expr + ci95),
      width = 0.26, color = "black", linewidth = 0.45
    ) +
    geom_text(
      aes(y = label_y, label = n_label),
      angle = 90, hjust = 0, vjust = 0.5, size = 3.1, color = "black",
      show.legend = FALSE
    ) +
    scale_fill_manual(values = lineage_colors) +
    scale_y_continuous(limits = c(0, y_top), expand = c(0, 0)) +
    labs(
      title = panel_title,
      x     = if (show_x) "Cell type" else NULL,
      y     = "Normalized expression"
    ) +
    clean_theme

  if (show_x) {
    p <- p + theme(
      axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1, size = 9.8, color = "black")
    )
  } else {
    p <- p + theme(
      axis.text.x  = element_blank(),
      axis.ticks.x = element_blank()
    )
  }
  p
}

pA <- make_simple_panel("piRNA pathway", "A. piRNA pathway", show_x = FALSE)
pB <- make_simple_panel("RNAi pathway",  "B. RNAi pathway",  show_x = TRUE)

p_pathway <- (guide_area() / pA / pB) +
  plot_layout(guides = "collect", heights = c(0.08, 1, 1.05)) &
  theme(legend.position = "top")

pw_png <- file.path(out_dir, "piRNA_RNAi_somatic_vs_germline_pathway.png")
pw_pdf <- file.path(out_dir, "piRNA_RNAi_somatic_vs_germline_pathway.pdf")
ggsave(pw_png, p_pathway, width = 13.5, height = 9.0, dpi = 300, bg = "white")
ggsave(pw_pdf, p_pathway, width = 13.5, height = 9.0, bg = "white")
cat("Saved pathway figure:\n ", pw_png, "\n ", pw_pdf, "\n")

# ------------------------------------------------------------------------------
# 4. PLOT 2: Minimal Gene-Resolved Figure (8 piRNA + 2 RNAi genes)
# ------------------------------------------------------------------------------
facet_headroom <- gene_summary %>%
  distinct(gene_facet, y_upper) %>%
  mutate(celltype = factor(ct_levels[1], levels = ct_levels))

p_by_gene <- ggplot(gene_summary, aes(x = celltype, y = mean_expr, fill = lineage)) +
  geom_blank(data = facet_headroom, aes(x = celltype, y = y_upper), inherit.aes = FALSE) +
  geom_hline(
    data = gene_lineage_ref,
    aes(yintercept = lineage_mean, color = lineage),
    linetype = "dashed", linewidth = 0.45, alpha = 0.55,
    show.legend = FALSE
  ) +
  geom_col(width = 0.75, color = "black", linewidth = 0.18) +
  geom_errorbar(
    aes(ymin = pmax(mean_expr - ci95, 0), ymax = mean_expr + ci95),
    width = 0.28, color = "black", linewidth = 0.30
  ) +
  geom_text(
    aes(y = label_y, label = n_label),
    angle = 90, hjust = 0, vjust = 0.5, size = 2.4, color = "black",
    show.legend = FALSE
  ) +
  facet_wrap(~ gene_facet, ncol = 2, scales = "free_y") +
  scale_fill_manual(values = lineage_colors) +
  scale_color_manual(values = lineage_colors) +
  scale_y_continuous(expand = c(0, 0)) +
  labs(
    x = "Cell type",
    y = "Normalized expression"
  ) +
  clean_theme +
  theme(
    strip.background = element_blank(),
    strip.text       = element_text(face = "bold", size = 11, color = "black"),
    axis.text.x      = element_text(angle = 50, hjust = 1, vjust = 1, size = 8.5, color = "black"),
    axis.text.y      = element_text(size = 9.0, color = "black"),
    panel.spacing    = unit(0.9, "lines")
  )

gene_png <- file.path(out_dir, "piRNA_RNAi_somatic_vs_germline_by_gene.png")
gene_pdf <- file.path(out_dir, "piRNA_RNAi_somatic_vs_germline_by_gene.pdf")
ggsave(gene_png, p_by_gene, width = 15.5, height = 15.0, dpi = 300, bg = "white")
ggsave(gene_pdf, p_by_gene, width = 15.5, height = 15.0, bg = "white")
cat("Saved gene-level figure:\n ", gene_png, "\n ", gene_pdf, "\n")
