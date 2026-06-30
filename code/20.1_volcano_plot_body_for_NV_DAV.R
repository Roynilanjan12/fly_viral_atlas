# Before running, set your working directory to the folder where your data is stored
# with setwd("..."). The file paths below use file names only, so keep the data files there.
library(EnhancedVolcano)
library(IDPmisc)
library(tidyverse)

# Load body-level Nora virus results and remove TE and viral-protein rows.
NV <- readRDS("NV_results.rds")
NV <- NV[!grepl("SoloTE-", NV$gene), ]
#NV$gene <- gsub("Nora-gp2", "NV", NV$gene)
NV$gene <- gsub("Met75Ca;Met75Cb", "Met75Ca/Cb", NV$gene)
NV <- NV[!grepl("-gp[1234]$", NV$gene), ]
go <- filter(NV,NV_padj<0.05, abs(foldChanges)>0.3)
immune_set <- read.csv("List_of_immune_genes_updated.csv", header=T)
immune_set$gene <- immune_set$Symbol
immune_go <- merge(go, immune_set, by = "gene", all.x = TRUE)
immune_go<-NaRV.omit(immune_go)


# Color Nora virus points by fold-change direction and nominal p-value.
keyvals <- ifelse(NV$foldChanges < -0.3 & NV$NV_pvalue < 1e-04, 'royalblue',
                  ifelse(NV$foldChanges > 0.3 & NV$NV_pvalue < 1e-04, 'red2',
                         'grey30'))

# Use grey for genes that do not meet a highlight condition.
keyvals[is.na(keyvals)] <- 'grey30'

# Name the color vector so ggplot uses the intended colors.
names(keyvals) <- ifelse(keyvals == 'red2', 'Upregulated',
                         ifelse(keyvals == 'grey30', 'Not Significant',
                                ifelse(keyvals == 'royalblue', 'Downregulated', NA)))


EnhancedVolcano(NV,
                x = 'foldChanges',
                y = 'NV_pvalue',
                lab = NV$gene,
                # selectLab = c('Mtk', "apolpp", "Vago", "ref(2)P","vir-1","AttB", "NimB1", "AGO2", "lncRNA:roX1", "CG15120", "CG5773", "Met75Ca/Cb"),
                xlab = bquote(~Log[2]~ 'fold change'),
                title = '',
                subtitle = "",
                pCutoff = 1e-04,
                FCcutoff = 0.3,
                cutoffLineType = 'twodash',
                cutoffLineWidth = 0.8,
                drawConnectors = TRUE,
                pointSize = 2.0,
                labSize = 4.0,
                widthConnectors = 0.5,
                legendPosition = 'right',
                colCustom = keyvals,
                labCol = 'black',
                boxedLabels = TRUE)


library(tidyverse)
library(ggrepel)

# Add a category column for the custom ggplot version of the Nora virus volcano plot.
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

# Label immune and manuscript-relevant host genes on the Nora virus plot.
genes_of_interest <- c('Mtk', "apolpp", "Vago", "ref(2)P", "vir-1", "AttB",
                       "NimB1", "AGO2", "lncRNA:roX1", "CG15120",
                       "CG5773", "Met75Ca/Cb", "Yp1", "Yp3", "Cp15")

label_data <- NV %>% filter(gene %in% genes_of_interest)

# Draw the Nora virus volcano plot with highlighted labels.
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



library(EnhancedVolcano)
# Load body-level DAV results and remove TE and viral-protein rows.
DAV <- readRDS("DAV_results.rds")
DAV <- DAV[!grepl("SoloTE-", DAV$gene), ]
#DAV$gene <- gsub("Nora-gp2", "DAV", DAV$gene)
DAV <- DAV[!grepl("-gp[1234]$", DAV$gene), ]
go <- filter(DAV,DAV_padj<0.05, abs(foldChanges)>0.3)
immune_set <- read.csv("List_of_immune_genes_updated.csv", header=T)
immune_set$gene <- immune_set$Symbol
immune_go <- merge(go, immune_set, by = "gene", all.x = TRUE)
immune_go<-NaRV.omit(immune_go)


# Color DAV points by fold-change direction and nominal p-value.
keyvals <- ifelse(DAV$foldChanges < -0.3 & DAV$DAV_pvalue < 1e-04, 'royalblue',
                  ifelse(DAV$foldChanges > 0.3 & DAV$DAV_pvalue < 1e-04, 'red2',
                         'grey30'))

# Use grey for genes that do not meet a highlight condition.
keyvals[is.na(keyvals)] <- 'grey30'

# Name the color vector so ggplot uses the intended colors.
names(keyvals) <- ifelse(keyvals == 'red2', 'Upregulated',
                         ifelse(keyvals == 'grey30', 'Not Significant',
                                ifelse(keyvals == 'royalblue', 'Downregulated', NA)))


EnhancedVolcano(DAV,
                x = 'foldChanges',
                y = 'DAV_pvalue',
                lab = DAV$gene,
                # selectLab = c('CecA2', "CecC", "lncRNA:roX1", "Mst57Da","","AttB", "ref(2)P", "Mtk", "Dro", "Lst", "CG3376","CG5773","Hn","teq","cv-d","llp6","Akap200", "Irc","Vago"),
                xlab = bquote(~Log[2]~ 'fold change'),
                title = '',
                subtitle = "",
                pCutoff = 1e-04,
                FCcutoff = 0.3,
                cutoffLineType = 'twodash',
                cutoffLineWidth = 0.8,
                drawConnectors = TRUE,
                pointSize = 2.0,
                labSize = 4.0,
                widthConnectors = 0.5,
                legendPosition = 'right',
                colCustom = keyvals,
                labCol = 'black',
                boxedLabels = TRUE)

library(tidyverse)
library(ggrepel)

# Add a category column for the custom ggplot version of the DAV volcano plot.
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

# Label immune and manuscript-relevant host genes on the DAV plot.
genes_of_interest <- c('CecA2', "CecC", "lncRNA:roX1", "Mst57Da", "AttB",
                       "ref(2)P", "Mtk", "Dro", "Lst", "CG3376", "CG5773",
                       "Hn", "teq", "cv-d", "llp6", "Akap200", "Irc", "Vago", "CG5966", "Cp15", "Yp2", "Yp1")

label_data <- DAV %>% filter(gene %in% genes_of_interest)

# Draw the DAV volcano plot with highlighted labels.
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
