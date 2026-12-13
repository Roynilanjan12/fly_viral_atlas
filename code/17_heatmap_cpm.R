#########
# Load required packages
library(readxl)
library(dplyr)
library(ggplot2)
library(ggpubr)

# 1. Read your data
cpm_data <- read_excel("data/CPM_virus_TE_v2.xlsx", sheet = "Sheet2")

# 2. Define your virus vs TE genes
virus_genes <- c("Drosophila A Virus",
                 "Newfield Virus",
                 "Nora Virus",
                 "Drosophila C Virus")

te_genes    <- c("DNA Transposons",
                 "LINE",
                 "LTR",
                 "RC")

# 3. Specify the original ordering vectors
virus_levels <- c("Nora Virus",
                  "Drosophila A Virus",
                  "Drosophila C Virus",
                  "Newfield Virus")
te_levels    <- c("DNA Transposons",
                  "LINE",
                  "LTR",
                  "RC")

# 4. Split AND add a log‐CPM column, reversing the factor order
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

# 5. Heatmap function (shared by CPM and Seurat Avg Normalized plots)
make_heatmap <- function(df, low_col, high_col,
                         fill_var = "logCPM",
                         legend_name = expression(Log[10](CPM))) {
  ggplot(df, aes(x = tissue, y = gene, fill = .data[[fill_var]])) +
    geom_tile(color = "black", linewidth = 0.2) +
    facet_wrap(~ sex, scales = "free_x") +
    scale_fill_gradient(
      name    = legend_name,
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

# 6. Build and display the two plots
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


##### Seurat Avg Normalized heatmaps (from Shiny app mean_data.rds) & CPM concordance
library(tidyr)
library(viridis)
library(patchwork)

shiny_rds_path <- "data/mean_data.rds"
te_map_path    <- "data/TE_subfamily_to_family_class_map.csv"
bed_path       <- "reference/dm6_rmsk.bed"
out_dir        <- "results/heatmap_seurat_concordance"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

mean_data <- readRDS(shiny_rds_path)
stopifnot(identical(mean_data$format_version, 3L))

# Load SoloTE subfamily -> TE class mapping
if (file.exists(te_map_path)) {
  te_class_map <- read.csv(te_map_path, stringsAsFactors = FALSE) %>%
    distinct(subfamily, class)
} else {
  bed_tbl <- read.delim(bed_path, header = FALSE, stringsAsFactors = FALSE)
  te_field <- vapply(strsplit(bed_tbl$V4, "|", fixed = TRUE), `[`, character(1), 4)
  parts <- strsplit(te_field, ":", fixed = TRUE)
  te_class_map <- data.frame(
    subfamily = gsub("_", "-", vapply(parts, `[`, character(1), 1)),
    class     = vapply(parts, `[`, character(1), 3),
    stringsAsFactors = FALSE
  ) %>%
    distinct(subfamily, class)
}

extract_seurat_sex_means <- function(cache, te_map, dataset_filter = "standard") {
  idx_v <- cache$index[
    cache$index$filter == dataset_filter &
      cache$index$feature_type == "virus" &
      cache$index$level == "sex",
    ,
    drop = FALSE
  ]

  virus_rep_map <- c(
    "DAV-gp1"      = "Drosophila A Virus",
    "Nora-gp2"     = "Nora Virus",
    "Newfield-gp1" = "Newfield Virus",
    "DCV-gp1"      = "Drosophila C Virus"
  )

  tissue_sex_grid <- bind_rows(lapply(idx_v$key, function(k) {
    m <- cache$blocks[[k]]$meta
    m$tissue <- unname(cache$tissue_names[m$tissue])
    m[, c("tissue", "sex", "n_cells"), drop = FALSE]
  })) %>%
    distinct(tissue, sex, .keep_all = TRUE)

  v_long <- bind_rows(lapply(idx_v$key, function(k) {
    b <- cache$blocks[[k]]
    df <- b$meta
    df$tissue <- unname(cache$tissue_names[df$tissue])
    vals <- as.data.frame(b$values, check.names = FALSE)
    cbind(df, vals) %>%
      pivot_longer(
        cols = -c(tissue, sex, n_cells),
        names_to = "feature",
        values_to = "seurat_avg"
      )
  })) %>%
    filter(feature %in% names(virus_rep_map)) %>%
    mutate(gene = unname(virus_rep_map[feature])) %>%
    select(tissue, sex, gene, seurat_avg)

  # Absent viral features in a tissue RDS have 0 counts (matching CPM = 0)
  v_complete <- tissue_sex_grid %>%
    crossing(gene = unname(virus_rep_map)) %>%
    left_join(v_long, by = c("tissue", "sex", "gene")) %>%
    mutate(
      seurat_avg = replace_na(seurat_avg, 0),
      group_type = "Virus"
    )

  idx_te <- cache$index[
    cache$index$filter == dataset_filter &
      cache$index$feature_type == "te" &
      cache$index$level == "sex",
    ,
    drop = FALSE
  ]

  te_class_labels <- c(
    "DNA"  = "DNA Transposons",
    "LINE" = "LINE",
    "LTR"  = "LTR",
    "RC"   = "RC"
  )

  # Cache stores linear mean(expm1(data)) per subfamily; summing across subfamilies
  # in a class gives the exact linear mean of total class expression across cells.
  te_long <- bind_rows(lapply(idx_te$key, function(k) {
    b <- cache$blocks[[k]]
    df <- b$meta
    df$tissue <- unname(cache$tissue_names[df$tissue])
    vals <- as.data.frame(b$values, check.names = FALSE)
    cbind(df, vals) %>%
      pivot_longer(
        cols = -c(tissue, sex, n_cells),
        names_to = "feature",
        values_to = "seurat_avg"
      )
  })) %>%
    mutate(subfamily = sub("^SoloTE-", "", feature)) %>%
    left_join(te_map, by = "subfamily") %>%
    filter(class %in% names(te_class_labels)) %>%
    group_by(tissue, sex, class) %>%
    summarise(seurat_avg = sum(seurat_avg, na.rm = TRUE), .groups = "drop") %>%
    mutate(
      gene       = unname(te_class_labels[class]),
      group_type = "TE"
    ) %>%
    select(tissue, sex, n_cells = NULL, gene, seurat_avg, group_type) %>%
    left_join(tissue_sex_grid, by = c("tissue", "sex"))

  bind_rows(v_complete, te_long) %>%
    mutate(seurat_log_norm = log1p(seurat_avg))
}

seurat_df <- extract_seurat_sex_means(mean_data, te_class_map, dataset_filter = "standard")

virus_seurat_df <- seurat_df %>%
  filter(gene %in% virus_genes) %>%
  mutate(gene = factor(gene, levels = rev(virus_levels)))

te_seurat_df <- seurat_df %>%
  filter(gene %in% te_genes) %>%
  mutate(gene = factor(gene, levels = rev(te_levels)))

# Exact same two heatmaps as p_virus and p_te, using Shiny app Seurat Avg Normalized values
p_virus_seurat <- make_heatmap(
  virus_seurat_df,
  low_col     = "white",
  high_col    = "red",
  fill_var    = "seurat_log_norm",
  legend_name = "Avg Expression\n(Seurat Log-Normalized)"
)
print(p_virus_seurat)

p_te_seurat <- make_heatmap(
  te_seurat_df,
  low_col     = "white",
  high_col    = "darkgreen",
  fill_var    = "seurat_log_norm",
  legend_name = "Avg Expression\n(Seurat Log-Normalized)"
)
print(p_te_seurat)

ggsave(file.path(out_dir, "heatmap_virus_CPM.png"), p_virus, width = 11, height = 4.5, dpi = 300, bg = "white")
ggsave(file.path(out_dir, "heatmap_virus_CPM.pdf"), p_virus, width = 11, height = 4.5, bg = "white")
ggsave(file.path(out_dir, "heatmap_TE_CPM.png"), p_te, width = 11, height = 4.5, dpi = 300, bg = "white")
ggsave(file.path(out_dir, "heatmap_TE_CPM.pdf"), p_te, width = 11, height = 4.5, bg = "white")

ggsave(file.path(out_dir, "heatmap_virus_Seurat_Avg_Normalized.png"), p_virus_seurat, width = 11.5, height = 4.5, dpi = 300, bg = "white")
ggsave(file.path(out_dir, "heatmap_virus_Seurat_Avg_Normalized.pdf"), p_virus_seurat, width = 11.5, height = 4.5, bg = "white")
ggsave(file.path(out_dir, "heatmap_TE_Seurat_Avg_Normalized.png"), p_te_seurat, width = 11.5, height = 4.5, dpi = 300, bg = "white")
ggsave(file.path(out_dir, "heatmap_TE_Seurat_Avg_Normalized.pdf"), p_te_seurat, width = 11.5, height = 4.5, bg = "white")

# Concordance comparison & full metric table (Raw UMI, CPM, Seurat Avg Normalized)
raw_umi_data <- read_excel("data/CPM_virus_TE_v2.xlsx", sheet = "Sheet1") %>%
  transmute(tissue, sex, gene, raw_UMI_reads = as.numeric(CPM))

concordance_df <- cpm_data %>%
  inner_join(raw_umi_data, by = c("tissue", "sex", "gene")) %>%
  inner_join(seurat_df, by = c("tissue", "sex", "gene")) %>%
  mutate(
    logCPM          = log10(CPM + 1),
    group_label     = ifelse(group_type == "Virus", "RNA Viruses", "Transposable Elements"),
    group_label     = factor(group_label, levels = c("RNA Viruses", "Transposable Elements")),
    gene_ordered    = factor(gene, levels = c(virus_levels, te_levels))
  )

stopifnot(nrow(concordance_df) == nrow(cpm_data))

concordance_summary <- bind_rows(
  concordance_df %>%
    summarise(
      scope            = "Overall (All Features)",
      group_label      = "All",
      sex              = "All",
      gene             = "All",
      n                = n(),
      pearson_linear_r = cor(CPM, seurat_avg, method = "pearson"),
      pearson_linear_p = cor.test(CPM, seurat_avg, method = "pearson")$p.value,
      pearson_log_r    = cor(logCPM, seurat_log_norm, method = "pearson"),
      pearson_log_p    = cor.test(logCPM, seurat_log_norm, method = "pearson")$p.value,
      spearman_rho     = cor(CPM, seurat_avg, method = "spearman"),
      spearman_p       = cor.test(CPM, seurat_avg, method = "spearman", exact = FALSE)$p.value
    ),
  concordance_df %>%
    group_by(group_label) %>%
    summarise(
      scope            = "By Feature Class",
      sex              = "All",
      gene             = "All",
      n                = n(),
      pearson_linear_r = cor(CPM, seurat_avg, method = "pearson"),
      pearson_linear_p = cor.test(CPM, seurat_avg, method = "pearson")$p.value,
      pearson_log_r    = cor(logCPM, seurat_log_norm, method = "pearson"),
      pearson_log_p    = cor.test(logCPM, seurat_log_norm, method = "pearson")$p.value,
      spearman_rho     = cor(CPM, seurat_avg, method = "spearman"),
      spearman_p       = cor.test(CPM, seurat_avg, method = "spearman", exact = FALSE)$p.value,
      .groups          = "drop"
    ) %>%
    mutate(group_label = as.character(group_label)),
  concordance_df %>%
    group_by(group_label, sex) %>%
    summarise(
      scope            = "By Feature Class & Sex",
      gene             = "All",
      n                = n(),
      pearson_linear_r = cor(CPM, seurat_avg, method = "pearson"),
      pearson_linear_p = cor.test(CPM, seurat_avg, method = "pearson")$p.value,
      pearson_log_r    = cor(logCPM, seurat_log_norm, method = "pearson"),
      pearson_log_p    = cor.test(logCPM, seurat_log_norm, method = "pearson")$p.value,
      spearman_rho     = cor(CPM, seurat_avg, method = "spearman"),
      spearman_p       = cor.test(CPM, seurat_avg, method = "spearman", exact = FALSE)$p.value,
      .groups          = "drop"
    ) %>%
    mutate(group_label = as.character(group_label)),
  concordance_df %>%
    group_by(group_label, gene) %>%
    summarise(
      scope            = "By Feature",
      sex              = "All",
      n                = n(),
      pearson_linear_r = cor(CPM, seurat_avg, method = "pearson"),
      pearson_linear_p = cor.test(CPM, seurat_avg, method = "pearson")$p.value,
      pearson_log_r    = cor(logCPM, seurat_log_norm, method = "pearson"),
      pearson_log_p    = cor.test(logCPM, seurat_log_norm, method = "pearson")$p.value,
      spearman_rho     = cor(CPM, seurat_avg, method = "spearman"),
      spearman_p       = cor.test(CPM, seurat_avg, method = "spearman", exact = FALSE)$p.value,
      .groups          = "drop"
    ) %>%
    mutate(group_label = as.character(group_label))
)

print(concordance_summary, n = 50, digits = 4)

full_table <- concordance_df %>%
  arrange(group_label, gene_ordered, tissue, sex) %>%
  transmute(
    feature_type                 = as.character(group_label),
    feature                      = gene,
    tissue                       = tissue,
    sex                          = sex,
    n_cells                      = n_cells,
    raw_UMI_reads                = raw_UMI_reads,
    CPM                          = CPM,
    log10_CPM_plus_1             = logCPM,
    seurat_avg_normalized_linear = seurat_avg,
    seurat_avg_log_normalized    = seurat_log_norm
  )

expr_counts_path <- file.path(out_dir, "expressing_cell_counts.csv")
if (file.exists(expr_counts_path)) {
  expr_counts <- read.csv(expr_counts_path, stringsAsFactors = FALSE) %>%
    select(feature, tissue, sex, n_cells_expressing)
  full_table <- full_table %>%
    left_join(expr_counts, by = c("feature", "tissue", "sex")) %>%
    mutate(pct_cells_expressing = round(100 * n_cells_expressing / n_cells, 2)) %>%
    select(
      feature_type, feature, tissue, sex,
      n_cells, n_cells_expressing, pct_cells_expressing,
      raw_UMI_reads, CPM, log10_CPM_plus_1,
      seurat_avg_normalized_linear, seurat_avg_log_normalized
    )
}

write.csv(concordance_df, file.path(out_dir, "CPM_vs_Seurat_Avg_Normalized_values.csv"), row.names = FALSE)
write.csv(concordance_summary, file.path(out_dir, "CPM_vs_Seurat_Avg_Normalized_concordance_summary.csv"), row.names = FALSE)
write.csv(full_table, file.path(out_dir, "Viruses_and_TEs_RawUMI_CPM_SeuratAvgNormalized.csv"), row.names = FALSE)

if (requireNamespace("openxlsx", quietly = TRUE)) {
  openxlsx::write.xlsx(
    list(
      All_Features          = full_table,
      RNA_Viruses           = full_table %>% filter(feature_type == "RNA Viruses"),
      Transposable_Elements = full_table %>% filter(feature_type == "Transposable Elements"),
      Concordance_Summary   = concordance_summary
    ),
    file = file.path(out_dir, "Viruses_and_TEs_RawUMI_CPM_SeuratAvgNormalized.xlsx"),
    asTable = TRUE,
    overwrite = TRUE
  )
}

# Helper for correlation label per facet
make_cor_labels <- function(df, x_col, y_col, facet_vars) {
  df %>%
    group_by(across(all_of(facet_vars))) %>%
    summarise(
      r_val   = cor(.data[[x_col]], .data[[y_col]], method = "pearson"),
      rho_val = cor(.data[[x_col]], .data[[y_col]], method = "spearman"),
      label   = sprintf("Pearson r = %.3f\nSpearman \u03c1 = %.3f", r_val, rho_val),
      .groups = "drop"
    )
}

# Concordance Plot 1: Heatmap scale — log10(CPM + 1) vs Seurat Log-Normalized log1p(Avg)
cor_heat_labels <- make_cor_labels(concordance_df, "logCPM", "seurat_log_norm", c("group_label", "sex"))

p_concordance_heatmap_scale <- ggplot(concordance_df, aes(x = logCPM, y = seurat_log_norm)) +
  geom_smooth(method = "lm", color = "black", fill = "lightgray", se = TRUE, linewidth = 0.8) +
  geom_point(aes(color = tissue, shape = gene_ordered), size = 2.6, alpha = 0.9) +
  geom_text(
    data = cor_heat_labels,
    aes(x = -Inf, y = Inf, label = label),
    hjust = -0.06, vjust = 1.15, size = 4, fontface = "bold", inherit.aes = FALSE
  ) +
  facet_wrap(group_label ~ sex, scales = "free", ncol = 2) +
  scale_color_viridis_d(option = "turbo", begin = 0.05, end = 0.95, name = "Tissue") +
  scale_shape_manual(values = c(16, 17, 15, 18, 1, 2, 0, 5), name = "Feature") +
  labs(
    title = "Concordance: CPM vs Seurat Log-Normalized Average Expression",
    subtitle = "Heatmap scales: Log10(CPM + 1) vs log1p(Seurat Avg Normalized)",
    x = expression(Log[10](CPM + 1)),
    y = "Avg Expression (Seurat Log-Normalized)"
  ) +
  theme_pubr(base_size = 13) +
  theme(
    legend.position = "right",
    strip.text = element_text(face = "bold", size = 12)
  )
print(p_concordance_heatmap_scale)

# Concordance Plot 2: Linear scale — CPM vs Seurat Linear Avg
cor_lin_labels <- make_cor_labels(concordance_df, "CPM", "seurat_avg", c("group_label", "sex"))

p_concordance_linear_scale <- ggplot(concordance_df, aes(x = CPM, y = seurat_avg)) +
  geom_smooth(method = "lm", color = "black", fill = "lightgray", se = TRUE, linewidth = 0.8) +
  geom_point(aes(color = tissue, shape = gene_ordered), size = 2.6, alpha = 0.9) +
  geom_text(
    data = cor_lin_labels,
    aes(x = -Inf, y = Inf, label = label),
    hjust = -0.06, vjust = 1.15, size = 4, fontface = "bold", inherit.aes = FALSE
  ) +
  facet_wrap(group_label ~ sex, scales = "free", ncol = 2) +
  scale_color_viridis_d(option = "turbo", begin = 0.05, end = 0.95, name = "Tissue") +
  scale_shape_manual(values = c(16, 17, 15, 18, 1, 2, 0, 5), name = "Feature") +
  labs(
    title = "Concordance: Linear CPM vs Seurat Linear Average Expression",
    subtitle = "Linear scales: CPM (per 10^6) vs Seurat AverageExpression (per 10^4)",
    x = "CPM",
    y = "Seurat Average Expression (Linear)"
  ) +
  theme_pubr(base_size = 13) +
  theme(
    legend.position = "right",
    strip.text = element_text(face = "bold", size = 12)
  )
print(p_concordance_linear_scale)

# Concordance Plot 3: Per-gene concordance (Linear CPM vs Seurat Linear Avg, colored by Tissue, shaped by Sex)
cor_gene_labels <- make_cor_labels(concordance_df, "CPM", "seurat_avg", "gene_ordered")

p_concordance_by_gene <- ggplot(concordance_df, aes(x = CPM, y = seurat_avg)) +
  geom_smooth(method = "lm", color = "black", fill = "lightgray", se = TRUE, linewidth = 0.7) +
  geom_point(aes(color = tissue, shape = sex), size = 2.5, alpha = 0.9) +
  geom_text(
    data = cor_gene_labels,
    aes(x = -Inf, y = Inf, label = label),
    hjust = -0.06, vjust = 1.15, size = 3.4, fontface = "bold", inherit.aes = FALSE
  ) +
  facet_wrap(~ gene_ordered, scales = "free", ncol = 4) +
  scale_x_continuous(breaks = scales::breaks_pretty(n = 3), labels = scales::label_number(scale_cut = scales::cut_short_scale())) +
  scale_color_viridis_d(option = "turbo", begin = 0.05, end = 0.95, name = "Tissue") +
  scale_shape_manual(values = c("Female" = 16, "Male" = 17), name = "Sex") +
  labs(
    title = "Per-Feature Concordance: CPM vs Seurat Average Expression",
    x = "CPM",
    y = "Seurat Average Expression (Linear)"
  ) +
  theme_pubr(base_size = 12) +
  theme(
    legend.position = "right",
    strip.text = element_text(face = "bold", size = 11)
  )
print(p_concordance_by_gene)

# Side-by-side comparison panels (CPM vs Seurat Avg Normalized heatmaps)
p_virus_side_by_side <- (p_virus + ggtitle("CPM: Log10(CPM + 1)")) /
  (p_virus_seurat + ggtitle("Shiny App: Seurat Avg Log-Normalized"))
p_te_side_by_side <- (p_te + ggtitle("CPM: Log10(CPM + 1)")) /
  (p_te_seurat + ggtitle("Shiny App: Seurat Avg Log-Normalized"))

ggsave(file.path(out_dir, "comparison_virus_CPM_vs_Seurat_heatmaps.png"), p_virus_side_by_side, width = 11.5, height = 8.5, dpi = 300, bg = "white")
ggsave(file.path(out_dir, "comparison_TE_CPM_vs_Seurat_heatmaps.png"), p_te_side_by_side, width = 11.5, height = 8.5, dpi = 300, bg = "white")
ggsave(file.path(out_dir, "concordance_CPM_vs_Seurat_heatmap_scale.png"), p_concordance_heatmap_scale, width = 12.5, height = 8.5, dpi = 300, bg = "white")
ggsave(file.path(out_dir, "concordance_CPM_vs_Seurat_heatmap_scale.pdf"), p_concordance_heatmap_scale, width = 12.5, height = 8.5, bg = "white")
ggsave(file.path(out_dir, "concordance_CPM_vs_Seurat_linear_scale.png"), p_concordance_linear_scale, width = 12.5, height = 8.5, dpi = 300, bg = "white")
ggsave(file.path(out_dir, "concordance_CPM_vs_Seurat_linear_scale.pdf"), p_concordance_linear_scale, width = 12.5, height = 8.5, bg = "white")
ggsave(file.path(out_dir, "concordance_CPM_vs_Seurat_by_gene.png"), p_concordance_by_gene, width = 15, height = 8, dpi = 300, bg = "white")
ggsave(file.path(out_dir, "concordance_CPM_vs_Seurat_by_gene.pdf"), p_concordance_by_gene, width = 15, height = 8, bg = "white")


##### summarry of male and female for the virus
library(readxl)
library(dplyr)
library(tidyr)

# 1. Load data
cpm_data <- read_excel("data/CPM_virus_TE_v2.xlsx", sheet = "Sheet2")

# Step 2: Filter to virus genes only
virus_genes <- c("Drosophila A Virus", "Newfield Virus", "Nora Virus", "Drosophila C Virus")

virus_df <- cpm_data %>%
  filter(gene %in% virus_genes) %>%
  mutate(logCPM = log10(CPM + 1))

# Step 3: Run Wilcoxon rank-sum test per virus, Female vs Male
# Grouping across all tissues within each sex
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

# Step 4: Also print a cleaner summary for the manuscript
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

# Step 2: Build a named color vector for all tissues present
tissues_present <- sort(unique(virus_plot_df$tissue))
tissue_colors <- setNames(
  colorRampPalette(RColorBrewer::brewer.pal(12, "Paired"))(length(tissues_present)),
  tissues_present
)

# Step 3: Faceted boxplot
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


##### summarry of male and female for the transposable elements
library(readxl)
library(dplyr)
library(tidyr)

# 1. Load data
cpm_data <- read_excel("data/CPM_virus_TE_v2.xlsx", sheet = "Sheet2")

# Step 2: Filter to virus genes only
virus_genes <- c("DNA Transposons", "LINE", "LTR", "RC")

virus_df <- cpm_data %>%
  filter(gene %in% virus_genes) %>%
  mutate(logCPM = log10(CPM + 1))

# Step 3: Run Wilcoxon rank-sum test per virus, Female vs Male
# Grouping across all tissues within each sex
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

# Step 4: Also print a cleaner summary for the manuscript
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

# Step 2: Build a named color vector for all tissues present
tissues_present <- sort(unique(virus_plot_df$tissue))
tissue_colors <- setNames(
  colorRampPalette(RColorBrewer::brewer.pal(12, "Paired"))(length(tissues_present)),
  tissues_present
)

# Step 3: Faceted boxplot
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


##############some verification of reads:
library(tidyverse)
library(readxl)
library(ggpubr)
cpm_solote <- read_excel("data/CPM_virus_TE_v2.xlsx", sheet = "Sheet2")
cpm_cellranger <- read_excel("data/CPM_virus_TE_v2.xlsx", sheet = "Sheet3_nv")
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


##############some verification of reads:
library(tidyverse)
library(readxl)
library(ggpubr)
cpm_solote <- read_excel("data/CPM_virus_TE_v2.xlsx", sheet = "Sheet2")
cpm_cellranger <- read_excel("data/CPM_virus_TE_v2.xlsx", sheet = "Sheet4_dav")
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

# ==============================================================================
# Export Supplementary Data S1: Viral detection at >= 100 CPM across 30 samples
# ==============================================================================
virus_order_s1 <- c("Nora Virus", "Drosophila A Virus", "Drosophila C Virus", "Newfield Virus")
s1_long <- read_excel("data/CPM_virus_TE_v2.xlsx", sheet = "Sheet2") %>%
  filter(gene %in% virus_order_s1) %>%
  transmute(
    Tissue       = tissue,
    Sex          = sex,
    Virus        = factor(gene, levels = virus_order_s1),
    CPM          = round(as.numeric(CPM), 4),
    Pass_100_CPM = CPM >= 100,
    Status       = ifelse(Pass_100_CPM, "Positive", "Negative")
  ) %>%
  arrange(Tissue, Sex, Virus) %>%
  mutate(Virus = as.character(Virus))

s1_by_virus <- s1_long %>%
  mutate(Virus = factor(Virus, levels = virus_order_s1)) %>%
  group_by(Virus) %>%
  summarise(
    `Female Positive (n=15)` = sprintf("%d/15", sum(Pass_100_CPM & Sex == "Female")),
    `Male Positive (n=15)`   = sprintf("%d/15", sum(Pass_100_CPM & Sex == "Male")),
    `Total Positive (n=30)`  = sprintf("%d/30", sum(Pass_100_CPM)),
    `% Positive`             = round(100 * mean(Pass_100_CPM), 1),
    `Tissues Positive (n=16)` = sprintf("%d/16", n_distinct(Tissue[Pass_100_CPM])),
    .groups = "drop"
  ) %>%
  mutate(Virus = as.character(Virus))

s1_by_tissue_rows <- s1_long %>%
  group_by(Tissue, Virus) %>%
  summarise(val = sprintf("%d/%d", sum(Pass_100_CPM), n()), .groups = "drop") %>%
  pivot_wider(names_from = Virus, values_from = val) %>%
  select(Tissue, all_of(virus_order_s1)) %>%
  arrange(Tissue)

s1_by_tissue_total <- tibble(
  Tissue = "Total",
  `Nora Virus`         = sprintf("%d/30", sum(s1_long$Pass_100_CPM & s1_long$Virus == "Nora Virus")),
  `Drosophila A Virus` = sprintf("%d/30", sum(s1_long$Pass_100_CPM & s1_long$Virus == "Drosophila A Virus")),
  `Drosophila C Virus` = sprintf("%d/30", sum(s1_long$Pass_100_CPM & s1_long$Virus == "Drosophila C Virus")),
  `Newfield Virus`     = sprintf("%d/30", sum(s1_long$Pass_100_CPM & s1_long$Virus == "Newfield Virus"))
)
s1_by_tissue <- bind_rows(s1_by_tissue_rows, s1_by_tissue_total)

s1_by_tissue_sex <- s1_long %>%
  mutate(label = sprintf("%.1f (%s)", CPM, ifelse(Pass_100_CPM, "+", "-"))) %>%
  select(Tissue, Sex, Virus, label) %>%
  pivot_wider(names_from = Virus, values_from = label) %>%
  left_join(
    s1_long %>% group_by(Tissue, Sex) %>%
      summarise(`Viruses >= 100 CPM` = sprintf("%d/4", sum(Pass_100_CPM)), .groups = "drop"),
    by = c("Tissue", "Sex")
  ) %>%
  select(Tissue, Sex, all_of(virus_order_s1), `Viruses >= 100 CPM`) %>%
  arrange(Tissue, Sex)

s1_dir <- "results/virus_100cpm_cutoff"
dir.create(s1_dir, recursive = TRUE, showWarnings = FALSE)
openxlsx::write.xlsx(
  list(
    Summary_by_Virus  = s1_by_virus,
    Summary_by_Tissue = s1_by_tissue,
    By_Tissue_Sex_CPM = s1_by_tissue_sex,
    Long_Format_Data  = s1_long
  ),
  file = file.path(s1_dir, "virus_100CPM_cutoff_tables.xlsx"),
  overwrite = TRUE
)












