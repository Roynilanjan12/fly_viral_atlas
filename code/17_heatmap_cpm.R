# Load the packages used for reading data, plotting, and summaries.
# Before running, set your working directory to the folder where your data is stored
# with setwd("..."). The file paths below use file names only, so keep the data files there.
library(readxl)
library(dplyr)
library(ggplot2)
library(ggpubr)

# Read the CPM table containing virus genes and TE class summaries by tissue and sex.
cpm_data <- read_excel("CPM_virus_TE_v2.xlsx", sheet = "Sheet2")

# Separate virus genes from broad TE classes before plotting.
virus_genes <- c("Drosophila A Virus",
                 "Newfield Virus",
                 "Nora Virus",
                 "Drosophila C Virus")

te_genes    <- c("DNA Transposons",
                 "LINE",
                 "LTR",
                 "RC")

# Set the display order for viruses and TE classes.
virus_levels <- c("Nora Virus",
                  "Drosophila A Virus",
                  "Drosophila C Virus",
                  "Newfield Virus")
te_levels    <- c("DNA Transposons",
                  "LINE",
                  "LTR",
                  "RC")

# Split the table and add log10(CPM + 1) so low-abundance features remain visible.
virus_df <- cpm_data %>%
  filter(gene %in% virus_genes) %>%
  mutate(
    logCPM = log10(CPM + 1),
    gene   = factor(gene, levels = rev(virus_levels))
  )

te_df <- cpm_data %>%
  filter(gene %in% te_genes) %>%
  mutate(
    logCPM = log10(CPM + 1),
    gene   = factor(gene, levels = rev(te_levels))
  )

# Reusable heatmap function for tissue-by-sex CPM summaries.
make_heatmap <- function(df, low_col, high_col) {
  ggplot(df, aes(x = tissue, y = gene, fill = logCPM)) +
    geom_tile(color = "black", size=0.2) +
    facet_wrap(~ sex, scales = "free_x") +
    scale_fill_gradient(
      name    = expression(Log[10](CPM)),
      low     = low_col,
      high    = high_col
    ) +
    theme_minimal(base_size = 14) +
    theme(
      text             = element_text(size = 18),
      axis.text.x      = element_text(angle = 90, vjust = 0.5, hjust = 1),
      panel.grid.major = element_blank(),
      panel.grid.minor = element_blank()
    ) +
    labs(x = "Tissues", y = NULL)
}

# Make separate heatmaps for viral reads and TE classes.
p_virus <- make_heatmap(
  virus_df,
  low_col  = "white",
  high_col = "red" ###firebrick
)
print(p_virus)

p_te <- make_heatmap(
  te_df,
  low_col  = "white",
  high_col = "darkgreen"
)
print(p_te)


# Compare virus CPM between female and male samples across all tissues.
library(readxl)
library(dplyr)
library(tidyr)

# Reload the CPM table for this summary block.
cpm_data <- read_excel("CPM_virus_TE_v2.xlsx", sheet = "Sheet2")

# Keep only viral features for this sex comparison.
virus_genes <- c("Drosophila A Virus", "Newfield Virus", "Nora Virus", "Drosophila C Virus")

virus_df <- cpm_data %>%
  filter(gene %in% virus_genes) %>%
  mutate(logCPM = log10(CPM + 1))

# Use Wilcoxon tests to compare female and male CPM values for each virus.
# Pool tissues within each sex for this comparison.
wilcox_results <- virus_df %>%
  group_by(gene) %>%
  summarise(
    n_female     = sum(sex == "Female"),
    n_male       = sum(sex == "Male"),
    median_F     = median(CPM[sex == "Female"]),
    median_M     = median(CPM[sex == "Male"]),
    mean_F       = mean(CPM[sex == "Female"]),
    mean_M       = mean(CPM[sex == "Male"]),
    W_statistic  = wilcox.test(
      CPM[sex == "Female"],
      CPM[sex == "Male"],
      exact = FALSE
    )$statistic,
    p_value      = wilcox.test(
      CPM[sex == "Female"],
      CPM[sex == "Male"],
      exact = FALSE
    )$p.value,
    .groups = "drop"
  ) %>%
  mutate(
    p_adj        = p.adjust(p_value, method = "BH"),
    direction    = ifelse(mean_F > mean_M, "Female > Male", "Male > Female"),
    significant  = ifelse(p_adj < 0.05, "*", "ns")
  )

print(wilcox_results)

# Print a compact table with the statistics needed for the manuscript.
wilcox_results %>%
  select(gene, median_F, median_M, direction, W_statistic, p_value, p_adj, significant) %>%
  arrange(p_value) %>%
  print(digits = 4)

wilcox_results %>%
  select(gene, mean_F, mean_M, median_F, median_M, direction, W_statistic, p_value, p_adj, significant) %>%
  arrange(p_value) %>%
  print(digits = 4)

virus_plot_df <- virus_df %>%
  filter(CPM > 1) %>%
  mutate(
    logCPM = log10(CPM),
    gene   = factor(gene, levels = c("Nora Virus",
                                     "Drosophila A Virus",
                                     "Drosophila C Virus",
                                     "Newfield Virus"))
  )

# Assign stable colors to the tissues shown in the boxplot.
tissues_present <- sort(unique(virus_plot_df$tissue))
tissue_colors <- setNames(
  colorRampPalette(RColorBrewer::brewer.pal(12, "Paired"))(length(tissues_present)),
  tissues_present
)

# Plot sex differences while showing tissue-level points.
ggplot(virus_plot_df, aes(x = sex, y = logCPM)) +
  geom_boxplot(outlier.shape = NA, width = 0.5) +
  geom_jitter(aes(color = tissue), width = 0.15, size = 3, alpha = 0.85) +
  facet_wrap(~ gene, scales = "free_y", ncol = 2) +
  scale_color_manual(values = tissue_colors, name = "Tissue") +
  scale_y_continuous(name = expression(Log[10](CPM))) +
  theme_bw(base_size = 14) +
  theme(
    text             = element_text(size = 16),
    axis.title.x     = element_blank(),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    legend.position  = "right"
  )


# Compare TE CPM between female and male samples across all tissues.
library(readxl)
library(dplyr)
library(tidyr)

# Reload the CPM table for this summary block.
cpm_data <- read_excel("CPM_virus_TE_v2.xlsx", sheet = "Sheet2")

# Keep only TE classes for this sex comparison.
virus_genes <- c("DNA Transposons", "LINE", "LTR", "RC")

virus_df <- cpm_data %>%
  filter(gene %in% virus_genes) %>%
  mutate(logCPM = log10(CPM + 1))

# Use Wilcoxon tests to compare female and male CPM values for each TE class.
# Pool tissues within each sex for this comparison.
wilcox_results <- virus_df %>%
  group_by(gene) %>%
  summarise(
    n_female     = sum(sex == "Female"),
    n_male       = sum(sex == "Male"),
    median_F     = median(CPM[sex == "Female"]),
    median_M     = median(CPM[sex == "Male"]),
    mean_F       = mean(CPM[sex == "Female"]),
    mean_M       = mean(CPM[sex == "Male"]),
    W_statistic  = wilcox.test(
      CPM[sex == "Female"],
      CPM[sex == "Male"],
      exact = FALSE
    )$statistic,
    p_value      = wilcox.test(
      CPM[sex == "Female"],
      CPM[sex == "Male"],
      exact = FALSE
    )$p.value,
    .groups = "drop"
  ) %>%
  mutate(
    p_adj        = p.adjust(p_value, method = "BH"),
    direction    = ifelse(mean_F > mean_M, "Female > Male", "Male > Female"),
    significant  = ifelse(p_adj < 0.05, "*", "ns")
  )

print(wilcox_results)

# Print a compact table with the statistics needed for the manuscript.
wilcox_results %>%
  select(gene, median_F, median_M, direction, W_statistic, p_value, p_adj, significant) %>%
  arrange(p_value) %>%
  print(digits = 4)

wilcox_results %>%
  select(gene, mean_F, mean_M, median_F, median_M, direction, W_statistic, p_value, p_adj, significant) %>%
  arrange(p_value) %>%
  print(digits = 4)

virus_plot_df <- virus_df %>%
  filter(CPM > 1) %>%
  mutate(
    logCPM = log10(CPM),
    gene   = factor(gene, levels = c("DNA Transposons", "LINE", "LTR", "RC"))
  )

# Assign stable colors to the tissues shown in the boxplot.
tissues_present <- sort(unique(virus_plot_df$tissue))
tissue_colors <- setNames(
  colorRampPalette(RColorBrewer::brewer.pal(12, "Paired"))(length(tissues_present)),
  tissues_present
)

# Plot sex differences while showing tissue-level points.
ggplot(virus_plot_df, aes(x = sex, y = logCPM)) +
  geom_boxplot(outlier.shape = NA, width = 0.5) +
  geom_jitter(aes(color = tissue), width = 0.15, size = 3, alpha = 0.85) +
  facet_wrap(~ gene, scales = "free_y", ncol = 2) +
  scale_color_manual(values = tissue_colors, name = "Tissue") +
  scale_y_continuous(name = expression(Log[10](CPM))) +
  theme_bw(base_size = 14) +
  theme(
    text             = element_text(size = 16),
    axis.title.x     = element_blank(),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    legend.position  = "right"
  )


# Compare Nora virus CPM from SoloTE against CPM from the Cell Ranger BAM workflow.
library(tidyverse)
library(readxl)
library(ggpubr)
cpm_solote <- read_excel("CPM_virus_TE_v2.xlsx", sheet = "Sheet2")
cpm_cellranger <- read_excel("CPM_virus_TE_v2.xlsx", sheet = "Sheet3_nv")
cpm_combined <- inner_join(cpm_solote, cpm_cellranger, by = c("tissue", "sex", "gene"), suffix = c("_solote", "_cellranger"))

head(cpm_combined)
cpm_combined

ggscatter(
  cpm_combined,
  x = "CPM_solote",
  y = "CPM_cellranger",
  add = "reg.line",
  conf.int = TRUE,
  add.params = list(color = "black", fill = "lightgray"),
  xlab = "CPM (from soloTE output)",
  ylab = "CPM (from cellranger raw bam file)",
  title = "Nora virus CPM"
) +
  facet_wrap(~sex, scales = "free") +
  stat_cor(
    method = "pearson",
    aes(label = paste(..r.label.., ..p.label.., sep = "~`,`~")),
    label.x.npc = 0.05,
    label.y.npc = 0.95,
    size = 4
  ) +
  stat_regline_equation(
    formula = y ~ x,
    aes(label = ..rr.label..),
    label.x.npc = 0.05,
    label.y.npc = 0.85,
    size = 4
  )

library(ggpubr)
library(ggplot2)
library(viridis)  # if not already installed: install.packages("viridis")

ggplot(cpm_combined, aes(x = CPM_solote, y = CPM_cellranger)) +
  geom_smooth(method = "lm", aes(group = 1), color = "black", fill = "lightgray", se = TRUE) +
  geom_point(aes(color = tissue),size=3) +
  facet_wrap(~sex, scales = "free") +
  stat_cor(method = "pearson",
           label.x.npc = 0.05,
           label.y.npc = 0.95,
           size = 4) +
  scale_color_viridis_d(option = "turbo", begin = 0.1, end = 0.9, name = "Tissue") +
  labs(x = "CPM (from soloTE output)",
       y = "CPM (from cellranger raw bam file)",
       title = "Nora virus CPM") +
  theme_pubr() +
  theme(legend.position = "right",
        legend.box.margin = margin(0, 10, 0, 0))


# Repeat the SoloTE versus Cell Ranger CPM check for DAV.
library(tidyverse)
library(readxl)
library(ggpubr)
cpm_solote <- read_excel("CPM_virus_TE_v2.xlsx", sheet = "Sheet2")
cpm_cellranger <- read_excel("CPM_virus_TE_v2.xlsx", sheet = "Sheet4_dav")
cpm_combined <- inner_join(cpm_solote, cpm_cellranger, by = c("tissue", "sex", "gene"), suffix = c("_solote", "_cellranger"))

head(cpm_combined)
cpm_combined

ggscatter(
  cpm_combined,
  x = "CPM_solote",
  y = "CPM_cellranger",
  add = "reg.line",
  conf.int = TRUE,
  add.params = list(color = "black", fill = "lightgray"),
  xlab = "CPM (from soloTE output)",
  ylab = "CPM (from cellranger raw bam file)",
  title = "Drosophila A virus CPM"
) +
  facet_wrap(~sex, scales = "free") +
  stat_cor(
    method = "pearson",
    aes(label = paste(..r.label.., ..p.label.., sep = "~`,`~")),
    label.x.npc = 0.05,
    label.y.npc = 0.95,
    size = 4
  ) +
  stat_regline_equation(
    formula = y ~ x,
    aes(label = ..rr.label..),
    label.x.npc = 0.05,
    label.y.npc = 0.85,
    size = 4
  )

library(ggpubr)
library(ggplot2)
library(viridis)  # if not already installed: install.packages("viridis")

ggplot(cpm_combined, aes(x = CPM_solote, y = CPM_cellranger)) +
  geom_smooth(method = "lm", aes(group = 1), color = "black", fill = "lightgray", se = TRUE) +
  geom_point(aes(color = tissue),size=3) +
  facet_wrap(~sex, scales = "free") +
  stat_cor(method = "pearson",
           label.x.npc = 0.05,
           label.y.npc = 0.95,
           size = 4) +
  scale_color_viridis_d(option = "turbo", begin = 0.1, end = 0.9, name = "Tissue") +
  labs(x = "CPM (from soloTE output)",
       y = "CPM (from cellranger raw bam file)",
       title = "Drosophila A virus CPM") +
  theme_pubr() +
  theme(legend.position = "right",
        legend.box.margin = margin(0, 10, 0, 0))










