library(tidyverse)
library(ggrepel)

NV <- readRDS("data/NV_results.rds")
NV <- NV[!grepl("SoloTE-", NV$gene), ]
#NV$gene <- gsub("Nora-gp2", "NV", NV$gene)
NV$gene <- gsub("Met75Ca;Met75Cb", "Met75Ca/Cb", NV$gene)
NV <- NV[!grepl("-gp[1234]$", NV$gene), ]
# --- 1. Prepare the data with an explicit category column ---
NV <- NV %>%
  mutate(
    expression = case_when(
      foldChanges >  0.3 & NV_pvalue < 1e-04 ~ "Upregulated",
      foldChanges < -0.3 & NV_pvalue < 1e-04 ~ "Downregulated",
      TRUE                                   ~ "Not Significant"
    ),
    expression = factor(expression,
                        levels = c("Upregulated",
                                   "Downregulated",
                                   "Not Significant"))
  )

# genes you want labelled
genes_of_interest <- c('Mtk', "apolpp", "Vago", "ref(2)P", "vir-1", "AttB",
                       "NimB1", "AGO2", "lncRNA:roX1", "CG15120",
                       "CG5773", "Met75Ca/Cb", "Yp1", "Yp3", "Cp15")

label_data <- NV %>% filter(gene %in% genes_of_interest)

# --- 2. Build the plot ---
vol_plot <- ggplot(NV, aes(x = foldChanges,
                           y = -log10(NV_pvalue))) +
  # layer points by category
  geom_point(aes(colour = expression),
             size = 1.2, alpha = 0.4) +
  # cutoff lines
  geom_hline(yintercept = -log10(1e-04),
             linetype = "dashed") +
  geom_vline(xintercept = c(-0.3, 0.3),
             linetype = "dashed") +
  # highlight + label the genes of interest on top
  geom_point(data = label_data,
             colour = "black", size = 2, shape = 21,
             aes(fill = expression)) +
  geom_label_repel(data = label_data,
                   aes(label = gene),
                   box.padding = 0.5,
                   max.overlaps = Inf,
                   min.segment.length = 0,
                   force = 2,
                   segment.colour = "black") +
  # colour scheme
  scale_colour_manual(values = c("Upregulated"     = "#e64b35",
                                 "Downregulated"   = "#2C7FB8",
                                 "Not Significant" = "grey60")) +
  scale_fill_manual(values = c("Upregulated"     = "#e64b35",
                               "Downregulated"   = "#2C7FB8",
                               "Not Significant" = "grey60"),
                    guide = "none") +
  labs(x = expression(Log[2]~"fold change (V+/V-)"),
       y = expression(-Log[10]~italic(P)),
       colour = "") +
  guides(colour = guide_legend(override.aes = list(size = 5))) +
  theme_bw() +
  theme(text = element_text(size = 16),
        panel.grid = element_blank())

vol_plot


# --- 3. Plot all genes and TE families ---
NV_all <- readRDS("data/NV_results.rds")
NV_all <- bind_rows(
  NV,
  NV_all %>% filter(grepl("^SoloTE-", gene))
) %>%
  mutate(
    point_type = case_when(
      foldChanges >  0.3 & NV_pvalue < 1e-04 ~ "Upregulated",
      foldChanges < -0.3 & NV_pvalue < 1e-04 ~ "Downregulated",
      grepl("^SoloTE-", gene)                ~ "TE",
      TRUE                                   ~ "Gene"
    ),
    point_type = factor(point_type,
                        levels = c("Upregulated", "Downregulated", "TE", "Gene"))
  )

nv_family_plot <- ggplot(NV_all, aes(x = foldChanges,
                                     y = -log10(NV_pvalue))) +
  geom_point(aes(colour = point_type), size = 1.2, alpha = 0.4) +
  geom_hline(yintercept = -log10(1e-04), linetype = "dashed") +
  geom_vline(xintercept = c(-0.3, 0.3), linetype = "dashed") +
  scale_colour_manual(values = c("Upregulated"   = "#e64b35",
                                 "Downregulated" = "#2C7FB8",
                                 "TE"            = "black",
                                 "Gene"          = "grey60")) +
  labs(title = "NV: all gene and TE families",
       x = expression(Log[2]~"fold change (V+/V-)"),
       y = expression(-Log[10]~italic(P)),
       colour = "") +
  guides(colour = guide_legend(override.aes = list(size = 5))) +
  theme_bw() +
  theme(text = element_text(size = 16),
        panel.grid = element_blank())

nv_family_plot



DAV <- readRDS("data/DAV_results.rds")
DAV <- DAV[!grepl("SoloTE-", DAV$gene), ]
#DAV$gene <- gsub("Nora-gp2", "DAV", DAV$gene)
DAV <- DAV[!grepl("-gp[1234]$", DAV$gene), ]

# --- 1. Prepare the data with an explicit category column ---
DAV <- DAV %>%
  mutate(
    expression = case_when(
      foldChanges >  0.3 & DAV_pvalue < 1e-04 ~ "Upregulated",
      foldChanges < -0.3 & DAV_pvalue < 1e-04 ~ "Downregulated",
      TRUE                                    ~ "Not Significant"
    ),
    expression = factor(expression,
                        levels = c("Upregulated",
                                   "Downregulated",
                                   "Not Significant"))
  )

# genes you want labelled
genes_of_interest <- c('CecA2', "CecC", "lncRNA:roX1", "Mst57Da", "AttB",
                       "ref(2)P", "Mtk", "Dro", "Lst", "CG3376", "CG5773",
                       "Hn", "teq", "cv-d", "llp6", "Akap200", "Irc", "Vago", "CG5966", "Cp15", "Yp2", "Yp1")

label_data <- DAV %>% filter(gene %in% genes_of_interest)

# --- 2. Build the plot ---
vol_plot <- ggplot(DAV, aes(x = foldChanges,
                            y = -log10(DAV_pvalue))) +
  # layer points by category
  geom_point(aes(colour = expression),
             size = 1.2, alpha = 0.4) +
  # cutoff lines
  geom_hline(yintercept = -log10(1e-04),
             linetype = "dashed") +
  geom_vline(xintercept = c(-0.3, 0.3),
             linetype = "dashed") +
  # highlight + label the genes of interest on top
  geom_point(data = label_data,
             colour = "black", size = 2, shape = 21,
             aes(fill = expression)) +
  geom_label_repel(data = label_data,
                   aes(label = gene),
                   box.padding = 0.5,
                   max.overlaps = Inf,
                   min.segment.length = 0,
                   force = 2,
                   segment.colour = "black") +
  # colour scheme
  scale_colour_manual(values = c("Upregulated"     = "#e64b35",
                                 "Downregulated"   = "#2C7FB8",
                                 "Not Significant" = "grey60")) +
  scale_fill_manual(values = c("Upregulated"     = "#e64b35",
                               "Downregulated"   = "#2C7FB8",
                               "Not Significant" = "grey60"),
                    guide = "none") +
  labs(x = expression(Log[2]~"fold change (V+/V-)"),
       y = expression(-Log[10]~italic(P)),
       colour = "") +
  guides(colour = guide_legend(override.aes = list(size = 5))) +
  theme_bw() +
  theme(text = element_text(size = 16),
        panel.grid = element_blank())

vol_plot


DAV_all <- readRDS("data/DAV_results.rds")
DAV_all <- bind_rows(
  DAV,
  DAV_all %>% filter(grepl("^SoloTE-", gene))
) %>%
  mutate(
    point_type = case_when(
      foldChanges >  0.3 & DAV_pvalue < 1e-04 ~ "Upregulated",
      foldChanges < -0.3 & DAV_pvalue < 1e-04 ~ "Downregulated",
      grepl("^SoloTE-", gene)                 ~ "TE",
      TRUE                                    ~ "Gene"
    ),
    point_type = factor(point_type,
                        levels = c("Upregulated", "Downregulated", "TE", "Gene"))
  )

dav_family_plot <- ggplot(DAV_all, aes(x = foldChanges,
                                       y = -log10(DAV_pvalue))) +
  geom_point(aes(colour = point_type), size = 1.2, alpha = 0.4) +
  geom_hline(yintercept = -log10(1e-04), linetype = "dashed") +
  geom_vline(xintercept = c(-0.3, 0.3), linetype = "dashed") +
  scale_colour_manual(values = c("Upregulated"   = "#e64b35",
                                 "Downregulated" = "#2C7FB8",
                                 "TE"            = "black",
                                 "Gene"          = "grey60")) +
  labs(title = "DAV: all gene and TE families",
       x = expression(Log[2]~"fold change (V+/V-)"),
       y = expression(-Log[10]~italic(P)),
       colour = "") +
  guides(colour = guide_legend(override.aes = list(size = 5))) +
  theme_bw() +
  theme(text = element_text(size = 16),
        panel.grid = element_blank())

dav_family_plot
