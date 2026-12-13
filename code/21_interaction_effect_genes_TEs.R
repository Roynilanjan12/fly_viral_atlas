# Run DEGs_CellType_load.R first; this script uses CT plus body-level association results.

# Before running, set your working directory to the folder where your data is stored
# with setwd("..."). The file paths below use file names only, so keep the data files there.
library(tidyverse)

# Load body-wide association results and per-virus fold-change summaries.
assoc_results <- readRDS("data/assoc_results_body.rds")
NV_results <- readRDS("data/NV_results.rds")
DAV_results <- readRDS("data/DAV_results.rds")

# These virus-level hits are used for the SoloTE heatmaps.
sig_res_anova_NV <- dplyr::filter(NV_results, NV_padj < 0.05, abs(foldChanges)>0.3) %>%
  dplyr::arrange(NV_padj)

sig_res_anova_DAV <- dplyr::filter(DAV_results, DAV_padj < 0.05, abs(foldChanges)>0.3) %>%
  dplyr::arrange(DAV_padj)

# These interaction hits identify genes whose virus response depends on cell type.
sig_cluster_interaction_NV <- dplyr::filter(assoc_results, NV_clusters_padj < 0.05)

sig_cluster_interaction_DAV <- dplyr::filter(assoc_results, DAV_clusters_padj < 0.05)

CT_body_NV <- dplyr::filter(CT, tissue == "Body" & virus == "NV")
CT_body_NV <- CT_body_NV %>%
  filter(gene %in% sig_cluster_interaction_NV$gene)
CT_body_DAV <- dplyr::filter(CT, tissue == "Body" & virus == "DAV")
CT_body_DAV <- CT_body_DAV %>%
  filter(gene %in% sig_cluster_interaction_DAV$gene)

interaction_genes_NV_DAV <- rbind(CT_body_NV,CT_body_DAV)
interaction_genes_NV_DAV <- interaction_genes_NV_DAV[!grepl("^SoloTE-", interaction_genes_NV_DAV$gene), ]
interaction_genes_NV_DAV <- interaction_genes_NV_DAV[!grepl(":CR", interaction_genes_NV_DAV$gene), ]
interaction_genes_NV_DAV <- interaction_genes_NV_DAV[!grepl("-gp[1234]$", interaction_genes_NV_DAV$gene), ]
interaction_genes_NV_DAV <- interaction_genes_NV_DAV[!grepl(";", interaction_genes_NV_DAV$gene), ]

# First build a host-gene table, then keep only immune genes for the immune-gene view.
immune_set <- read.csv("data/List_of_immune_genes_updated.csv", header=T)
immune_set$gene <- immune_set$Symbol
interaction_genes_NV_DAV <- merge(interaction_genes_NV_DAV, immune_set, by = "gene", all.x = TRUE)
library(IDPmisc)
interaction_genes_NV_DAV<-NaRV.omit(interaction_genes_NV_DAV)


# Rebuild interaction_genes_NV_DAV as a SoloTE-only table for the TE plots below.
CT_body_NV <- dplyr::filter(CT, tissue == "Body" & virus == "NV")
CT_body_NV <- CT_body_NV %>%
  filter(gene %in% sig_res_anova_NV$gene)
CT_body_DAV <- dplyr::filter(CT, tissue == "Body" & virus == "DAV")
CT_body_DAV <- CT_body_DAV %>%
  filter(gene %in% sig_res_anova_DAV$gene)

interaction_genes_NV_DAV <- rbind(CT_body_NV,CT_body_DAV)
interaction_genes_NV_DAV <- interaction_genes_NV_DAV[grepl("^SoloTE-", interaction_genes_NV_DAV$gene), ]


# From here on, interaction_genes_NV_DAV reflects whichever filter block was run last.

library(dplyr)
library(tidyr)
library(tibble) 
library(pheatmap)



# Convert fold changes into a gene-by-celltype-virus matrix for heatmap plotting.
mat <- interaction_genes_NV_DAV %>%
  filter(p_val_adj < 0.05) %>%
  select(gene, celltype, virus, avg_log2FC) %>% 
  distinct() %>% 
  pivot_wider(
    id_cols     = gene,
    names_from  = c(celltype, virus),
    names_sep   = "_",
    values_from = avg_log2FC,
    values_fill = 0
  ) %>% 
  column_to_rownames("gene") %>% 
  as.matrix()

# Separate Nora virus and DAV columns for virus-specific summaries.
nv_cols  <- grep("_NV$",  colnames(mat), value = TRUE)
dav_cols <- grep("_DAV$", colnames(mat), value = TRUE)

# Keep genes that go up in some cell types and down in others.
mixed_nv  <- rownames(mat)[apply(mat[, nv_cols,  drop = FALSE], 1, function(x) any(x > 0) && any(x < 0))]
mixed_dav <- rownames(mat)[apply(mat[, dav_cols, drop = FALSE], 1, function(x) any(x > 0) && any(x < 0))]

# Rank genes by the strongest positive and negative fold changes.
nv_max  <- apply(mat[mixed_nv, nv_cols,  drop = FALSE], 1, max)
nv_min  <- apply(mat[mixed_nv, nv_cols,  drop = FALSE], 1, min)
dav_max <- apply(mat[mixed_dav, dav_cols, drop = FALSE], 1, max)
dav_min <- apply(mat[mixed_dav, dav_cols, drop = FALSE], 1, min)

# Choose genes with the strongest positive and negative cell-type responses for both viruses.
#top25_nv_up   <- names(sort(nv_max,  decreasing = TRUE))[1:15]
#top25_nv_down <- names(sort(nv_min, decreasing = FALSE))[1:15]
#top25_dav_up   <- names(sort(dav_max,  decreasing = TRUE))[1:15]
#top25_dav_down <- names(sort(dav_min, decreasing = FALSE))[1:15]

top25_nv_up   <- names(sort(nv_max,  decreasing = TRUE))
top25_nv_down <- names(sort(nv_min, decreasing = FALSE))
top25_dav_up   <- names(sort(dav_max,  decreasing = TRUE))
top25_dav_down <- names(sort(dav_min, decreasing = FALSE))

# Subset the matrix to the selected genes.
genes_sel <- unique(c(top25_nv_up, top25_nv_down, top25_dav_up, top25_dav_down))
mat_sel   <- mat[genes_sel, , drop = FALSE]

# Build virus annotations for the heatmap columns.
col_parts   <- strsplit(colnames(mat_sel), "_")
celltys     <- sapply(col_parts, `[`, 1)
viruses     <- sapply(col_parts, `[`, 2)
ann_col     <- data.frame(
  Virus     = factor(viruses, levels = c("NV", "DAV")),
  row.names = colnames(mat_sel),
  stringsAsFactors = FALSE
)

# Set colors for the virus annotation bar.
ann_colors <- list(
  Virus = c(NV = "purple", DAV = "orange")
)

# Group columns by virus and then sort cell types.
ord         <- order(ann_col$Virus, celltys)
mat_ord     <- mat_sel[, ord]
ann_col_ord <- ann_col[ord, , drop = FALSE]
celltys_ord <- celltys[ord]

# Center the heatmap colors at zero so up- and down-regulation are balanced.
max_fc <- max(abs(mat_ord))
breaks <- seq(-max_fc, max_fc, length.out = 101)
cols   <- colorRampPalette(c("blue", "white", "red"))(100)

# Count Nora virus columns to place the heatmap gap.
nv_count <- sum(ann_col_ord$Virus == "NV")

# Use that count to separate Nora virus and DAV columns.
pheatmap(
  mat_ord,
  cluster_rows      = TRUE,
  cluster_cols      = FALSE,
  color             = cols,
  breaks            = breaks,
  annotation_col    = ann_col_ord,
  annotation_colors = ann_colors,
  labels_col        = celltys_ord,
  show_colnames     = TRUE,
  gaps_col          = nv_count
)


# Alternate heatmap: rank mixed-response genes by total absolute fold change per virus.

library(dplyr)
library(tidyr)
library(tibble)    # for column_to_rownames()
library(pheatmap)

# Convert fold changes into a gene-by-celltype-virus matrix for heatmap plotting.
mat <- interaction_genes_NV_DAV %>%
  filter(p_val_adj < 0.05) %>%
  select(gene, celltype, virus, avg_log2FC) %>% 
  distinct() %>% 
  pivot_wider(
    id_cols     = gene,
    names_from  = c(celltype, virus),
    names_sep   = "_",
    values_from = avg_log2FC,
    values_fill = 0
  ) %>% 
  column_to_rownames("gene") %>% 
  as.matrix()

# Separate Nora virus and DAV columns for virus-specific summaries.
nv_cols  <- grep("_NV$",  colnames(mat), value = TRUE)
dav_cols <- grep("_DAV$", colnames(mat), value = TRUE)

# Find genes with both positive and negative fold changes within each virus.
mixed_nv  <- rownames(mat)[apply(mat[, nv_cols, drop=FALSE], 1,
                                 function(x) any(x > 0) && any(x < 0))]
mixed_dav <- rownames(mat)[apply(mat[, dav_cols, drop=FALSE], 1,
                                 function(x) any(x > 0) && any(x < 0))]

# Score mixed-response genes by total absolute fold change within each virus.
nv_score  <- rowSums(abs(mat[mixed_nv, nv_cols, drop=FALSE]))
dav_score <- rowSums(abs(mat[mixed_dav, dav_cols, drop=FALSE]))

# Keep the strongest mixed-response genes for each virus.
top25_nv  <- names(sort(nv_score,  decreasing = TRUE))
top25_dav <- names(sort(dav_score, decreasing = TRUE))

# Combine the selected NV and DAV genes before plotting.
genes_sel <- unique(c(top25_nv, top25_dav))
mat_sel   <- mat[genes_sel, ]

# Parse cell type and virus from the matrix column names.
col_parts   <- strsplit(colnames(mat_sel), "_")
celltys     <- sapply(col_parts, `[`, 1)
viruses     <- sapply(col_parts, `[`, 2)

ann_col <- data.frame(
  Virus     = factor(viruses, levels = c("NV", "DAV")),
  row.names = colnames(mat_sel),
  stringsAsFactors = FALSE
)

# Use simple virus colors for the column annotation.
ann_colors <- list(
  Virus = c(NV  = "purple", DAV = "orange")
)

# Group columns by virus and then sort cell types.
ord         <- order(ann_col$Virus, celltys)
mat_ord     <- mat_sel[, ord]
ann_col_ord <- ann_col[ord, , drop = FALSE]
celltys_ord <- celltys[ord]

# Center the heatmap colors at zero so up- and down-regulation are balanced.
max_fc <- max(abs(mat_ord))
breaks <- seq(-max_fc, max_fc, length.out = 101)
cols   <- colorRampPalette(c("blue", "white", "red"))(100)

# Draw the mixed-response heatmap.
pheatmap(
  mat_ord,
  cluster_rows      = TRUE,
  cluster_cols      = FALSE,
  color             = cols,
  breaks            = breaks,
  annotation_col    = ann_col_ord,
  annotation_colors = ann_colors,
  labels_col        = celltys_ord,
  show_colnames     = TRUE
)

# Alternate heatmap: select genes by average fold change across all cell-type and virus columns.

library(dplyr)
library(tidyr)
library(tibble)     # for column_to_rownames()
library(pheatmap)

# Build the same gene-by-celltype-virus matrix for the average-FC selection.
mat <- interaction_genes_NV_DAV %>%
  filter(p_val_adj < 0.05) %>%
  select(gene, celltype, virus, avg_log2FC) %>% 
  distinct() %>% 
  pivot_wider(
    id_cols     = gene,
    names_from  = c(celltype, virus),
    names_sep   = "_",
    values_from = avg_log2FC,
    values_fill = 0
  ) %>% 
  column_to_rownames("gene") %>% 
  as.matrix()

# Average each gene's fold change across all virus and cell-type combinations.
gene_means <- rowMeans(mat)

# Pick the genes with the highest and lowest average fold change.
top_up    <- names(sort(gene_means, decreasing = TRUE))[1:25]
top_down  <- names(sort(gene_means, decreasing = FALSE))[1:25]
genes_sel <- c(top_up, top_down)

# Subset to the selected up- and down-regulated genes.
mat <- mat[genes_sel, , drop = FALSE]

# Build virus annotations for the heatmap columns.
col_parts   <- strsplit(colnames(mat), "_")
celltys     <- sapply(col_parts, `[`, 1)
viruses     <- sapply(col_parts, `[`, 2)

ann_col <- data.frame(
  Virus = factor(viruses, levels = c("NV", "DAV")),
  row.names = colnames(mat),
  stringsAsFactors = FALSE
)

# Use the same virus colors as the other heatmaps.
ann_colors <- list(
  Virus = c(NV = "purple", DAV = "orange")
)

# Group columns by virus and then sort cell types.
ord         <- order(ann_col$Virus, celltys)
mat         <- mat[, ord]
ann_col     <- ann_col[ord, , drop = FALSE]
celltys_ord <- celltys[ord]

# Keep the diverging scale centered at zero for this selected matrix.
max_fc <- max(abs(mat))
breaks <- seq(-max_fc, max_fc, length.out = 101)
cols   <- colorRampPalette(c("blue", "white", "red"))(100)

# Draw the final heatmap.
pheatmap(
  mat,
  cluster_rows      = TRUE,
  cluster_cols      = FALSE,
  color             = cols,
  breaks            = breaks,
  annotation_col    = ann_col,
  annotation_colors = ann_colors,
  labels_col        = celltys_ord,
  show_colnames     = TRUE
)
