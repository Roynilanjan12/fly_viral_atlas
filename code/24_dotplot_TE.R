# Plot the TE hits from the body interaction analysis as dotplots and heatmaps.
# Run interaction_effect_genes_TEs.R first so interaction_genes_NV_DAV contains the SoloTE subset.

# Load the packages used in this script.
library(dplyr)
library(tidyr)
library(tibble)
library(pheatmap)
library(ggplot2)

# The heatmaps use a centered blue-white-red scale based on the selected TE fold changes.
##   cols   <- colorRampPalette(c("blue","white","red"))(100)
##   breaks <- seq(-max_fc, max_fc, length.out = 101)
# The actual scale is recomputed after the NV and DAV matrices are built.

# Remove the SoloTE prefix to make labels easier to read.
interaction_genes_NV_DAV <- interaction_genes_NV_DAV %>%
  mutate(gene = sub("^SoloTE-", "", gene))

# Pick the strongest significant TE responses separately for Nora virus and DAV.
top20_per_virus <- interaction_genes_NV_DAV %>%
  filter(!(celltype == "gustatory receptor neuron" & virus == "NV")) %>%
  filter(p_val_adj < 0.05) %>%
  group_by(virus, gene) %>%
  summarise(score = max(abs(avg_log2FC), na.rm = TRUE), .groups = "drop") %>%
  group_by(virus) %>%
  slice_max(score, n = 10, with_ties = FALSE) %>%
  ungroup() %>%
  select(virus, gene)

genes_NV  <- top20_per_virus %>% filter(virus == "NV")  %>% pull(gene)
genes_DAV <- top20_per_virus %>% filter(virus == "DAV") %>% pull(gene)

# The dotplot shows effect size by color, expression frequency by size, and FDR by asterisk.

dot_df <- interaction_genes_NV_DAV %>%
  filter(!(celltype == "gustatory receptor neuron" & virus == "NV")) %>%
  semi_join(top20_per_virus, by = c("virus", "gene")) %>%   # keep each virus's top-20
  mutate(
    virus   = factor(virus, levels = c("NV", "DAV")),
    pct_exp = ((pct.1 + pct.2) / 2) * 100,                  # mean of pct.1 and pct.2
    sig     = ifelse(p_val_adj < 0.05, "*", "")
  )

max_fc_dot <- max(abs(dot_df$avg_log2FC), na.rm = TRUE)

celltype_order <- dot_df %>% distinct(celltype) %>% arrange(celltype) %>% pull(celltype)
dot_df <- dot_df %>%
  mutate(celltype = factor(celltype, levels = celltype_order))

virus_labels <- c(NV = "Nora virus", DAV = "Drosophila A virus")

ggplot(dot_df, aes(x = celltype, y = gene)) +
  geom_point(aes(size = pct_exp, color = avg_log2FC)) +
  geom_text(aes(label = sig), color = "black", size = 4, vjust = 0.75) +
  facet_grid(rows = vars(virus), switch = "y",
             scales = "free_y", space = "free_y",
             labeller = labeller(virus = virus_labels)) +
  scale_color_gradientn(
    colours = c("blue", "white", "red"),
    limits  = c(-max_fc_dot, max_fc_dot),
    name    = expression(Log[2]~"fold change (V+/V-)")
  ) +
  scale_size_continuous(range = c(0, 8), name = "% of cells expressing") +
  labs(x = NULL, y = NULL) +
  theme_bw() +
  theme(
    axis.text.x      = element_text(angle = 90, hjust = 1, vjust = 0.5),
    panel.grid       = element_blank(),
    strip.placement  = "outside",
    strip.background = element_rect(fill = "grey95", color = NA),
    text             = element_text(size = 16)
  )

# Use separate heatmap panels so each virus keeps its own top TE list.

# Create paired fold-change and adjusted p-value matrices from the long DEG table.
wide_df <- interaction_genes_NV_DAV %>%
  select(gene, celltype, virus, avg_log2FC, p_val_adj) %>%
  pivot_wider(
    id_cols     = gene,
    names_from  = c(celltype, virus),
    names_sep   = "_",
    values_from = c(avg_log2FC, p_val_adj)
  )

drop <- "gustatory receptor neuron_NV"
wide_df2 <- wide_df %>%
  select(-matches(paste0("_", drop, "$")))

fc_mat <- wide_df2 %>%
  select(gene, starts_with("avg_log2FC_")) %>%
  column_to_rownames("gene") %>% as.matrix()

pval_mat <- wide_df2 %>%
  select(gene, starts_with("p_val_adj_")) %>%
  column_to_rownames("gene") %>% as.matrix()

# Parse cell type and virus from the matrix column names.
tmp_names <- sub("^avg_log2FC_", "", colnames(fc_mat))
viruses   <- sub("^.*_", "", tmp_names)
celltys   <- sub("_(NV|DAV)$", "", tmp_names)

# Sort cell types within each virus panel.
idx_NV_all  <- which(viruses == "NV")
idx_DAV_all <- which(viruses == "DAV")
ord_NV  <- idx_NV_all[order(celltys[idx_NV_all])]
ord_DAV <- idx_DAV_all[order(celltys[idx_DAV_all])]

# Keep only the virus-specific top TE features for the two heatmap panels.
fc_NV_genes  <- intersect(genes_NV,  rownames(fc_mat))
fc_DAV_genes <- intersect(genes_DAV, rownames(fc_mat))

fc_NV  <- fc_mat[fc_NV_genes,  ord_NV,  drop = FALSE]
fc_DAV <- fc_mat[fc_DAV_genes, ord_DAV, drop = FALSE]
pv_NV  <- pval_mat[fc_NV_genes,  ord_NV,  drop = FALSE]
pv_DAV <- pval_mat[fc_DAV_genes, ord_DAV, drop = FALSE]

# Cluster TE rows separately for Nora virus and DAV.
ord_row_NV  <- hclust(dist(replace(fc_NV,  is.na(fc_NV),  0)))$order
ord_row_DAV <- hclust(dist(replace(fc_DAV, is.na(fc_DAV), 0)))$order
fc_NV  <- fc_NV[ord_row_NV,  , drop = FALSE]; pv_NV  <- pv_NV[ord_row_NV,  , drop = FALSE]
fc_DAV <- fc_DAV[ord_row_DAV, , drop = FALSE]; pv_DAV <- pv_DAV[ord_row_DAV, , drop = FALSE]

# Build matching matrices to mark significant cells with asterisks.
sig_NV  <- matrix("", nrow(fc_NV),  ncol(fc_NV),  dimnames = dimnames(fc_NV))
sig_NV[pv_NV  < 0.05] <- "*"
sig_DAV <- matrix("", nrow(fc_DAV), ncol(fc_DAV), dimnames = dimnames(fc_DAV))
sig_DAV[pv_DAV < 0.05] <- "*"

# Use cell-type names as the displayed column labels.
colnames(fc_NV)  <- celltys[ord_NV];  colnames(sig_NV)  <- celltys[ord_NV]
colnames(fc_DAV) <- celltys[ord_DAV]; colnames(sig_DAV) <- celltys[ord_DAV]

# Replace missing fold changes with zero so pheatmap can draw the matrix.
fc_NV[is.na(fc_NV)]   <- 0
fc_DAV[is.na(fc_DAV)] <- 0

# Use one centered color scale across both panels so colors are comparable.
max_fc <- max(abs(c(fc_NV, fc_DAV)))
breaks <- seq(-max_fc, max_fc, length.out = 101)
cols   <- colorRampPalette(c("blue", "white", "red"))(100)

# Draw the Nora virus TE heatmap.
pheatmap(fc_NV,
         color           = cols,
         breaks          = breaks,
         cluster_rows    = FALSE,
         cluster_cols    = FALSE,
         display_numbers = sig_NV,
         number_color    = "black",
         fontsize_number = 14,
         labels_col      = colnames(fc_NV),
         border_color    = NA,
         main            = "Nora virus")

# Draw the DAV TE heatmap with the same color scale.
pheatmap(fc_DAV,
         color           = cols,
         breaks          = breaks,
         cluster_rows    = FALSE,
         cluster_cols    = FALSE,
         display_numbers = sig_DAV,
         number_color    = "black",
         fontsize_number = 14,
         labels_col      = colnames(fc_DAV),
         border_color    = NA,
         main            = "Drosophila A virus")
