# ==============================================================================
# Tissue UMAP Cell-Type Landscapes & Viral/TE FeaturePlots
# Reproduces: Figs. 2a-d (whole body, haltere, fat body, oenocyte viral tropism),
#             Figs. 3a-c (whole body, testis, leg TE tropism), and
#             Figs. S4-S5, S9-S10, S16-S20 (additional tissue UMAPs and TE tropism).
#
# Required input files (included directly in this repository):
#   - data/tissue_umap_rds/<tissue>_standard.rds
#     (all 16 tissues: antenna, body, bodywall, fatbody, gut, haltere, head,
#      heart, leg, malpighiantubule, oenocyte, ovary, proboscis, testis,
#      trachea, wing; Moderate and Stringent QC tiers are also included)
#   - Upstream SoloTE count matrices used to generate these objects via
#     code/1_antenna.R - 16_wing.R are archived on Zenodo:
#     https://zenodo.org/records/21018118
#
# Usage: Run from the repository root (fly_viral_atlas/). Change `rds_path`,
#        `tissue_title`, and feature names below to plot any tissue/virus/TE.
# ==============================================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
  library(ggplot2)
  library(dplyr)
  library(ggrepel)
})

rds_path     <- "data/tissue_umap_rds/testis_standard.rds"  # swap for body_standard.rds, haltere_standard.rds, etc.
tissue_title <- "Testis"
out_dir      <- "results/umaps"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# Load either a compact Shiny list(expression, plot_data) or a Seurat object.
load_umap_data <- function(path) {
  obj <- readRDS(path)
  if (inherits(obj, "Seurat")) {
    um   <- Embeddings(obj, "umap")
    expr <- GetAssayData(obj, assay = "RNA", layer = "data")
    md   <- obj@meta.data[colnames(expr), , drop = FALSE]
    ct   <- if ("sctype_classification" %in% names(md)) as.character(md$sctype_classification) else as.character(md$cluster_sctype)
    cl   <- if ("seurat_clusters" %in% names(md)) as.character(md$seurat_clusters) else NA_character_
    df   <- data.frame(umap_1 = as.numeric(um[, 1]), umap_2 = as.numeric(um[, 2]),
                       cell_type = ct, seurat_clusters = cl, stringsAsFactors = FALSE)
  } else if (is.list(obj) && all(c("expression", "plot_data") %in% names(obj))) {
    expr <- obj$expression
    pd   <- obj$plot_data
    df   <- data.frame(umap_1 = as.numeric(pd$umap_1), umap_2 = as.numeric(pd$umap_2),
                       cell_type = as.character(pd$cell_type),
                       seurat_clusters = NA_character_, stringsAsFactors = FALSE)
  } else {
    stop("Unsupported RDS format: ", path)
  }
  list(expr = expr, df = df)
}

dat <- load_umap_data(rds_path)
df  <- dat$df

# Cell-type UMAP plot with repelled labels at cluster centroids
centroids <- df %>%
  group_by(cell_type) %>%
  summarise(umap_1 = median(umap_1), umap_2 = median(umap_2), .groups = "drop")

p_umap <- ggplot(df, aes(x = umap_1, y = umap_2, color = cell_type)) +
  geom_point(size = 0.25, alpha = 0.85) +
  geom_text_repel(data = centroids, aes(label = cell_type),
                  color = "black", size = 3.5, max.overlaps = Inf, show.legend = FALSE) +
  theme_classic() +
  theme(legend.position = "none") +
  labs(title = tissue_title, x = "UMAP_1", y = "UMAP_2")

ggsave(file.path(out_dir, paste0("umap_", tolower(gsub(" ", "_", tissue_title)), ".png")),
       plot = p_umap, width = 9, height = 7, dpi = 300)

# Helper to bin normalized viral or TE expression into display categories
plot_feature_umap <- function(dat_obj, feature_name, title_prefix = tissue_title,
                              legend_title = "Normalized\nexpression") {
  if (!(feature_name %in% rownames(dat_obj$expr))) {
    stop("Feature not found in object: ", feature_name)
  }
  vals <- as.numeric(dat_obj$expr[feature_name, ])
  cats <- ifelse(vals > 3, ">3", ifelse(vals > 0.5, "0.5-3", "Uninfected"))
  plot_df <- dat_obj$df
  plot_df$category <- factor(cats, levels = c("Uninfected", "0.5-3", ">3"))
  # Draw Uninfected first, then 0.5-3, then >3 on top
  plot_df <- plot_df[order(plot_df$category), ]

  custom_colors <- c("Uninfected" = "#D8D8D8", "0.5-3" = "black", ">3" = "maroon1")
  ggplot(plot_df, aes(x = umap_1, y = umap_2, color = category)) +
    geom_point(size = 0.3) +
    scale_color_manual(values = custom_colors, drop = FALSE) +
    theme_classic() +
    labs(title = paste0(title_prefix, " - ", feature_name),
         color = legend_title, x = "UMAP_1", y = "UMAP_2")
}

# Example TE feature plots for Testis (Fig. 3b); swap for viral ORFs (e.g., "DAV-gp1", "Nora-gp2") on Body/Haltere/Fatbody/Oenocyte
for (feat in c("SoloTE-DNAREP1-DM", "SoloTE-ROO-I-int", "SoloTE-TABOR-I-int", "SoloTE-FW-DM")) {
  if (feat %in% rownames(dat$expr)) {
    p_feat <- plot_feature_umap(dat, feat)
    ggsave(file.path(out_dir, paste0(tolower(gsub(" ", "_", tissue_title)), "_", feat, ".png")),
           plot = p_feat, width = 7, height = 6, dpi = 300)
  }
}
