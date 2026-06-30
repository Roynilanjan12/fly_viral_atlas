# Run DEGs_CellType_load.R first so CT contains all tissue-level cell-type DEG tables.


# Load the packages used in this script.
library(dplyr)
library(ggplot2)

# Keep significant SoloTE hits outside the body dataset; body TEs are plotted separately.
solo_df <- CT %>%
  filter(
    grepl("^SoloTE-", gene),
    p_val_adj < 0.05,
    tissue != "Body"
  ) %>%
  mutate(gene = sub("^SoloTE-", "", gene))

# Keep every significant TE per virus and tissue so the heatmap shows the full non-body signal.
top_genes <- solo_df %>%
  distinct(virus, tissue, gene)

# Build the plotting table and shorten long olfactory labels before faceting.
dot_df <- solo_df %>%
  semi_join(top_genes, by = c("virus", "tissue", "gene")) %>%
  mutate(
    # shorten just the offending cell type
    celltype = ifelse(
      grepl("olfactory receptor", celltype),
      "olf. receptor neuron",
      celltype
    )
  )

# Set virus and tissue order so the facet layout stays stable across runs.
virus_levels  <- c("NV", "DAV", "DCV", "Newfield")
tissue_levels <- sort(unique(dot_df$tissue))

dot_df <- dot_df %>%
  mutate(
    virus  = factor(virus,  levels = intersect(virus_levels,  unique(dot_df$virus))),
    tissue = factor(tissue, levels = intersect(tissue_levels, unique(dot_df$tissue)))
  )

max_fc <- max(abs(dot_df$avg_log2FC), na.rm = TRUE)

# Plot log2 fold changes for each TE across cell types, viruses, and tissues.
p <- ggplot(dot_df, aes(x = celltype, y = gene, fill = avg_log2FC)) +
  geom_tile(color = "grey85", linewidth = 0.3) +
  facet_grid(
    rows   = vars(virus),
    cols   = vars(tissue),
    scales = "free",
    space  = "free"
  ) +
  scale_fill_gradientn(
    colours  = c("blue", "white", "red"),
    limits   = c(-max_fc, max_fc),
    na.value = "grey90",
    name     = expression(Log[2]~"fold change (V+/V-)")
  ) +
  labs(x = NULL, y = NULL) +
  theme_bw(base_size = 12) +
  theme(
    axis.text.x      = element_text(angle = 90, hjust = 1, size = 8, vjust = 0.5),
    axis.text.y      = element_text(size = 5),   # shrink gene labels
    strip.background = element_rect(fill = "grey92", color = NA),
    strip.text       = element_text(size = 8, face = "bold"),
    panel.spacing    = unit(0.2, "lines"),
    panel.grid       = element_blank(),
    legend.position  = "right"
  )

p

