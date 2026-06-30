

# Load plotting and Seurat packages for making the body presentation figures.
# Before running, set your working directory to the folder where your data is stored
# with setwd("..."). The file paths below use file names only, so keep the data files there.
library(shiny)
library(Seurat)
library(ggplot2)
library(dplyr)
library(readr)
library(RColorBrewer)
library(ggrepel)

# Load the compact decontX body object and its marker table.
small_obj <- readRDS("testis.rds")       # Seurat object (subset of Fly Cell Atlas)
markers   <- read.csv("markers.csv")      # marker-gene table: columns “gene”, “cluster”

md <- small_obj@meta.data

# Collapse cluster numbers so the legend can show cluster IDs with each ScType label.
cluster_str <- ave(
  as.character(md$seurat_clusters),
  md$sctype_classification,
  FUN = function(x) paste(sort(unique(x)), collapse = ",")
)

# Combine cluster numbers with the ScType label.
md$cluster_sctype <- paste0(cluster_str, "-", md$sctype_classification)

# Write the combined labels back into the Seurat metadata.
small_obj@meta.data <- md

DimPlot(small_obj, reduction = "umap", label = T, repel = TRUE, group.by = 'sctype_classification', label.size = 5)+NoLegend()+ggtitle("Testis")
#DimPlot(small_obj, reduction = "umap", label = F, repel = TRUE, group.by = 'cluster_sctype')

categorize_infection <- function(expression) {
  if (expression >= 0 & expression <= 0.5) {
    return("Uninfected")
  } else if (expression > 0.5 & expression <= 3) {
    return("0.5-3")
  } else if (expression > 3) {
    return(">3")
  }
}

# This helper bins a selected TE or viral feature by normalized expression.
# The bins are used only for display, so each UMAP shows the same three categories.
plot_gene_expression <- function(seurat_obj, gene_name, reduction = 'umap') {
  # Fetch expression for the selected feature.
  gene_expr <- FetchData(seurat_obj, vars = gene_name)
  
  # Store the binned expression category in metadata for DimPlot.
  seurat_obj$virus_infection <- apply(gene_expr, 1, categorize_infection)
  
  # Keep uninfected/low-expression cells grey and high-expression cells red.
  custom_colors <- c(
    "Uninfected" = "#D8D8D8",
    "0.5-3" = "black",
    ">3" = "maroon1"
  )
  
  # Plot high-expression cells on top by putting that factor level first.
  seurat_obj$virus_infection <- factor(
    seurat_obj$virus_infection,
    levels = c(">3", "0.5-3", "Uninfected") # Explicit order
  )
  
  # Draw the UMAP for this selected feature.
  DimPlot(
    seurat_obj, 
    reduction = reduction, 
    raster=T,
    group.by = 'virus_infection', 
    cols = custom_colors
  ) + ggtitle(gene_name)+labs(color = "Normalized\nTE counts")
}

plot_gene_expression(small_obj, "SoloTE-DNAREP1-DM") ## change these to any gene/TE
plot_gene_expression(small_obj, "SoloTE-ROO-I-int")
plot_gene_expression(small_obj, "SoloTE-TABOR-I-int")
plot_gene_expression(small_obj, "SoloTE-FW-DM")



# Draw the cell-type UMAP and overlay the numeric cluster number at each cluster center.
p <- DimPlot(
  small_obj,
  reduction  = "umap",
  group.by   = "cluster_sctype",   # colours & legend by cluster_sctype
  label      = TRUE,               # show on-plot labels
  label.size = 5,
  repel      = TRUE
) +
  # Put numeric cluster labels at cluster centers while keeping the grouped legend.
  geom_text_repel(
    data = data.frame(
      UMAP_1 = Embeddings(small_obj, "umap")[, 1],
      UMAP_2 = Embeddings(small_obj, "umap")[, 2],
      cluster = small_obj$seurat_clusters
    ) %>%
      group_by(cluster) %>%
      summarise(UMAP_1 = median(UMAP_1), UMAP_2 = median(UMAP_2)),
    aes(x = UMAP_1, y = UMAP_2, label = cluster),
    size  = 4,
    color = "black",
    fontface = "bold",
    inherit.aes = FALSE
  )

ggsave("umap_plot_trachea.png", plot = p, width = 12, height = 5, dpi = 300)
