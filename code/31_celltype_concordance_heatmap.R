# ==============================================================================
# Cross-Tissue Viral Enrichment Concordance Across Shared Cell Types
# Reproduces: Fig. S6 (Female/Male heatmaps of mean normalized Drosophila A virus
#             [DAV-gp1] and Nora virus [Nora-gp1] expression across shared cell
#             types in all 16 dissected Fly Cell Atlas tissues).
#
# Required input files (included directly in this repository):
#   - 16 Standard-QC tissue UMAP .rds files in data/tissue_umap_rds/:
#       <tissue>_standard.rds for antenna, body, bodywall, fatbody, gut, haltere,
#       head, heart, leg, malpighiantubule, oenocyte, ovary, proboscis, testis,
#       trachea, wing.
#   - Upstream SoloTE count matrices used to generate these objects are archived
#     on Zenodo: https://zenodo.org/records/21018118
#
# Notes:
#   - Mean normalized expression includes every cell (including zeros).
#   - Dependencies: install.packages(c("Matrix", "SeuratObject", "dplyr", "ggplot2"))
# ==============================================================================
suppressPackageStartupMessages({
  library(Matrix)
  library(SeuratObject)
  library(dplyr)
  library(ggplot2)
})

input_dir <- 'data/tissue_umap_rds'
genes <- c('DAV-gp1', 'Nora-gp1')
min_cells <- 30L
high_top_fraction <- 0.25
min_celltypes_for_consistency <- 4L
min_shared_tissues <- 3L
consistency_threshold <- 0.80
# These last two settings retain the original heatmap's row-ordering rule;
# they do not generate a consistency report or change the plotted values.
tissues <- c('Antenna', 'Body', 'Bodywall', 'Fatbody', 'Gut', 'Haltere',
             'Head', 'Heart', 'Leg', 'Malpighiantubule', 'Oenocyte', 'Ovary',
             'Proboscis', 'Testis', 'Trachea', 'Wing')
files <- setNames(file.path(input_dir, paste0(tolower(tissues), '_standard.rds')), tissues)
stopifnot(all(file.exists(files)))

read_tissue <- function(path, tissue) {
  message('Reading default RDS: ', tissue)
  obj <- readRDS(path)
  if (inherits(obj, 'Seurat')) {
    meta <- obj[[]]
    expr <- GetAssayData(obj, assay = 'RNA', layer = 'data')
    meta <- meta[colnames(expr), , drop = FALSE]
    cell_type <- as.character(meta$cluster_sctype)
    sex <- as.character(meta$type)
  } else if (is.list(obj) && all(c('expression', 'plot_data') %in% names(obj))) {
    expr <- obj$expression
    meta <- obj$plot_data
    # Compact RDS files store expression and plot_data in identical cell order.
    # When cell IDs are present in both, verify and align them explicitly.
    ids <- colnames(expr)
    if (!is.null(ids) && !is.null(rownames(meta))) {
      if (all(ids %in% rownames(meta))) meta <- meta[ids, , drop = FALSE]
      else if (identical(obj$format_version, 1L) &&
               identical(rownames(meta), as.character(seq_len(nrow(meta))))) {
        # Version 1 compact Shiny files omit metadata cell IDs and use the
        # saved row/column order, exactly as their expression plots do.
        stopifnot(nrow(meta) == ncol(expr))
      } else stop(tissue, ': expression cell IDs do not match plot_data row names.')
    }
    cell_type <- as.character(meta$cell_type)
    sex <- as.character(meta$sample_type)
  } else stop('Unsupported RDS structure: ', path)
  stopifnot(length(cell_type) == ncol(expr), length(sex) == ncol(expr))
  present_genes <- intersect(genes, rownames(expr))
  missing_genes <- setdiff(genes, present_genes)
  if (length(missing_genes)) warning(tissue, ': unavailable gene(s): ',
    paste(missing_genes, collapse = ', '), '. Excluded, never treated as zero.')
  availability <- data.frame(tissue = tissue, gene = genes,
                              available = genes %in% present_genes)
  if (anyNA(cell_type) || anyNA(sex) || any(!nzchar(cell_type)) || any(!nzchar(sex))) {
    stop(tissue, ': missing cell type or sex labels; resolve before analysis.')
  }
  # Retain the labels/population already saved in each default RDS.
  # Do not merge tissue-specific cell types just because their names look similar.
  summary <- bind_rows(lapply(present_genes, function(gene) {
    log_value <- as.numeric(expr[gene, ])
    stopifnot(all(is.finite(log_value)), all(log_value >= 0))
    # The RDS expression/data layer stores log1p-normalized expression.
    # mean(expm1(log_value)) differs from expm1(mean(log_value)).
    value <- expm1(log_value)
    stopifnot(all(is.finite(value)))
    data.frame(tissue = tissue, sex = sex, cell_type = cell_type,
               gene = gene, value = value) %>%
      group_by(tissue, sex, cell_type, gene) %>%
      summarise(n_cells = n(), sum_expression = sum(value), .groups = 'drop')
  }))
  list(summary = summary, availability = availability)
}

# Read default files only. Keep small summaries, rather than all objects, in memory.
imported <- lapply(names(files), function(t) read_tissue(files[[t]], t))
availability <- bind_rows(lapply(imported, `[[`, 'availability'))
celltype_summary <- bind_rows(lapply(imported, `[[`, 'summary')) %>%
  mutate(mean_expression = sum_expression / n_cells, eligible = n_cells >= min_cells) %>%
  group_by(gene, sex) %>%
  mutate(rank_across_tissues = min_rank(ifelse(eligible, -mean_expression, NA_real_))) %>%
  ungroup() %>%
  group_by(gene, sex, tissue) %>%
  mutate(n_celltypes_evaluable = sum(eligible),
         rank_within_tissue = min_rank(ifelse(eligible, -mean_expression, NA_real_)),
         # Ties at the cutoff are all retained. All-zero groups are never high.
         high_expression = ifelse(eligible,
           mean_expression > 0 & rank_within_tissue <= ceiling(high_top_fraction * n_celltypes_evaluable), NA),
         evaluable_for_consistency = eligible & n_celltypes_evaluable >= min_celltypes_for_consistency) %>%
  ungroup() %>% arrange(gene, sex, rank_across_tissues)

# Consistency compares matching cell-type labels across tissues, for EACH virus.
# It asks whether a cell type repeatedly has high mean expression within its tissue.
# Generic unannotated/ribosome labels do not define homologous cell populations.
# Absent/undersized cell types and missing genes are NOT counted as low expression.
consistency <- celltype_summary %>%
  filter(evaluable_for_consistency,
         !grepl('unannotated|ribosom|ribo[⁺+]', cell_type, ignore.case = TRUE)) %>%
  group_by(gene, sex, cell_type) %>%
  summarise(n_tissues_evaluable = n_distinct(tissue),
            n_tissues_high = sum(high_expression),
            fraction_tissues_high = mean(high_expression),
            median_mean_expression = median(mean_expression),
            minimum_mean_expression = min(mean_expression),
            maximum_mean_expression = max(mean_expression),
            median_rank_within_tissue = median(rank_within_tissue),
            tissues_evaluable = paste(sort(unique(tissue)), collapse = '; '),
            tissues_high = paste(sort(unique(tissue[high_expression])), collapse = '; '),
            .groups = 'drop') %>%
  mutate(consistent_high_expression = n_tissues_evaluable >= min_shared_tissues &
           fraction_tissues_high >= consistency_threshold) %>%
  arrange(gene, sex, desc(consistent_high_expression), desc(fraction_tissues_high),
          desc(n_tissues_evaluable), desc(median_mean_expression))

# Display up to 25 shared labels, as in the original heatmap.
# Cell types with matching names must be evaluable in >=2 tissues in one sex.
# Unannotated/ribosome-related labels are excluded from this shared-label selection.
# Missing genes/cell types are blank, never treated as zero expression.
wrap_label <- function(x, width = 42) {
  vapply(x, function(s) paste(strwrap(s, width = width), collapse = '\n'), character(1))
}
gene_titles <- c('DAV-gp1' = 'DAV', 'Nora-gp1' = 'Nora')
heatmap_plots <- list()
for (gene_name in genes) {
  # 3. Does the same cell type repeatedly rank highly in different tissues?
  # Show up to 25 shared labels.
  labels <- consistency %>% filter(gene == gene_name, n_tissues_evaluable >= 2) %>%
    arrange(desc(consistent_high_expression), desc(fraction_tissues_high),
            desc(n_tissues_evaluable), desc(median_mean_expression)) %>%
    pull(cell_type) %>% unique() %>% head(25)
  if (length(labels)) {
    d <- celltype_summary %>% filter(gene == gene_name, eligible, cell_type %in% labels)
    plot_title <- if (gene_name %in% names(gene_titles)) gene_titles[[gene_name]] else gene_name
    p <- ggplot(d, aes(tissue, factor(cell_type, levels = rev(labels)),
                       fill = log1p(mean_expression))) +
      geom_tile(color = 'white', linewidth = 0.2) +
      geom_point(data = function(z) filter(z, evaluable_for_consistency, high_expression),
                 shape = 21, color = 'white', fill = 'black', size = 1.8, stroke = 0.3) +
      facet_wrap(~sex, ncol = 2) +
      scale_y_discrete(labels = wrap_label) +
      scale_fill_gradient(low = '#F7FBFF', high = '#08306B') +
      labs(title = plot_title,
           # subtitle = paste0('Dot: top ', 100 * high_top_fraction,
           #   '% by expression within celltypes in tissue\nblank: absent or insufficient cells'),
           x = NULL, y = NULL, fill = 'Normalized expression') +
      theme_classic(base_size = 10) +
      theme(panel.grid = element_blank(), axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5))
    heatmap_plots[[gene_name]] <- p
  }
}


# Display the ordinary ggplot2 heatmaps in the Plots pane after sourcing.
for (p in heatmap_plots) print(p)
# Dots: top 25% by mean expression within tissue and sex; not significance.
# Colors: log1p(mean(expm1(stored log-normalized values))).
# Nora-gp1 is unavailable in the current Trachea RDS and remains blank.
