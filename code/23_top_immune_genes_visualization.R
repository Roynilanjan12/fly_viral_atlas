# Plot selected immune genes from the body interaction analysis.
# Run interaction_effect_genes_TEs.R first so interaction_genes_NV_DAV is already filtered to the desired gene set.

library(pheatmap)
# Start from the same long interaction table and reshape it for heatmap plotting.
wide_df <- interaction_genes_NV_DAV %>%
  select(gene, celltype, virus, avg_log2FC, p_val_adj) %>%
  pivot_wider(
    id_cols     = gene,
    names_from  = c(celltype, virus),
    names_sep   = "_",
    values_from = c(avg_log2FC, p_val_adj)
  )

# Keep the immune genes that are highlighted in the manuscript figure.
keep_genes <- c("DptA", "Gadd45", "PGRP-LC", "IM14")

drop     <- "gustatory receptor neuron_NV"
wide_df2 <- wide_df %>%
  select(-matches(paste0("_", drop, "$")))

# Build matching fold-change and FDR matrices for these immune genes.
fc_mat2 <- wide_df2 %>%
  filter(gene %in% keep_genes) %>%
  select(gene, starts_with("avg_log2FC")) %>%
  column_to_rownames("gene") %>% as.matrix()

pval_mat2 <- wide_df2 %>%
  filter(gene %in% keep_genes) %>%
  select(gene, starts_with("p_val_adj")) %>%
  column_to_rownames("gene") %>% as.matrix()

# Build the asterisk matrix for significant adjusted p-values.
sig_mat2 <- matrix("", nrow=nrow(fc_mat2), ncol=ncol(fc_mat2),
                   dimnames = dimnames(fc_mat2))
sig_mat2[pval_mat2 < 0.05] <- "*"

# Parse virus and cell-type labels from the matrix columns.
tmp_names <- sub("^avg_log2FC_","", colnames(fc_mat2))
viruses   <- sub("^.*_","", tmp_names)
celltys   <- sub("_(NV|DAV)$","", tmp_names)
ann_col2  <- data.frame(Virus=factor(viruses,levels=c("NV","DAV")),
                        row.names=colnames(fc_mat2))

# Order the columns and replace missing fold changes with zero for plotting.
ord     <- order(ann_col2$Virus, celltys)
fc_ord2 <- fc_mat2[, ord, drop=FALSE]
sig_ord2<- sig_mat2[, ord, drop=FALSE]
ann_col2<- ann_col2[ord, , drop=FALSE]
celltys <- celltys[ord]
fc_ord2[is.na(fc_ord2)] <- 0

# Keep the heatmap colors centered at zero so induction and repression are balanced.
max_fc <- max(abs(fc_ord2))
breaks <- seq(-max_fc, max_fc, length.out = 101)
cols   <- colorRampPalette(c("blue", "white", "red"))(100)

# Draw the immune-gene heatmap with significance asterisks.
pheatmap(mat               = fc_ord2,
         color             = cols,
         breaks            = breaks,
         cluster_rows      = TRUE,
         cluster_cols      = FALSE,
         annotation_col    = ann_col2,
         annotation_colors = ann_colors,
         display_numbers   = sig_ord2,
         number_color      = "black",
         fontsize_number   = 14,
         labels_col        = celltys,
         gaps_col          = sum(ann_col2$Virus=="NV"),
         border_color      = NA)



library(dplyr)
library(ggplot2)
library(forcats)

# Reuse the same genes for a dotplot version of the figure.
keep_genes <- c("DptA", "Gadd45", "PGRP-LC", "IM14")

# The dotplot keeps cell-type-level fold change, detection frequency, and FDR together.
dot_df <- interaction_genes_NV_DAV %>%
  filter(gene %in% keep_genes,
         !(celltype == "gustatory receptor neuron" & virus == "NV")) %>%
  mutate(
    virus   = factor(virus, levels = c("NV", "DAV")),
    pct_exp = ((pct.1 + pct.2) / 2) * 100,   # fraction expressing in the condition group
    sig     = ifelse(p_val_adj < 0.05, "*", "")
  )

max_fc <- max(abs(dot_df$avg_log2FC), na.rm = TRUE)

celltype_order <- dot_df %>% distinct(celltype) %>% arrange(celltype) %>% pull(celltype)

dot_df <- dot_df %>%
  mutate(celltype = factor(celltype, levels = celltype_order),
         gene     = factor(gene, levels = keep_genes))

virus_labels <- c(
  NV  = "Nora virus",
  DAV = "Drosophila A virus"
)

ggplot(dot_df, aes(x = celltype, y = gene)) +
  geom_point(aes(size = pct_exp, color = avg_log2FC)) +
  geom_text(aes(label = sig), color = "black", size = 4, vjust = 0.75) +
  facet_grid(rows = vars(virus), switch = "y",
             labeller = labeller(virus = virus_labels)) +
  scale_color_gradientn(
    colours = c("blue", "white", "red"),
    limits  = c(-max_fc, max_fc),
    name = expression(Log[2]~"fold change (V+/V-)")
  ) +
  scale_size_continuous(range = c(0, 8), name = "% of cells expressing") +
  labs(x = NULL, y = NULL) +
  theme_bw() +
  theme(
    axis.text.x      = element_text(angle = 90, hjust = 1, vjust = 0.5),
    panel.grid.major = element_line(color = "grey90"),
    strip.placement  = "outside",
    strip.background = element_rect(fill = "grey95", color = NA), text = element_text(size = 16)
  )
