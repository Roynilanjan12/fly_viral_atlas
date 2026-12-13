# ==============================================================================
# FCA snRNA-seq vs. Independent NCBI scRNA-seq Validation (Gut & Head)
# Reproduces: Figs. S8 & S15 (16 separate plots + arranged 3-page PDF):
#   - Plots 01-04 (Page 1): Gut & Head ranked bar plots and concordance scatter
#   - Plots 05-10 (Page 2): Gut UMAP, Nora virus & Drosophila A virus FeaturePlots
#                           (FCA Gut vs. NCBI SRA SRR36576750)
#   - Plots 11-16 (Page 3): Head UMAP, Nora virus & Drosophila A virus FeaturePlots
#                           (FCA Head vs. NCBI SRA SRR28053839)
#
# Required input files (all included directly in this repository):
#   1. Fly Cell Atlas Standard-QC UMAP .rds files:
#        data/tissue_umap_rds/head_standard.rds
#        data/tissue_umap_rds/gut_standard.rds
#   2. Processed independent NCBI scRNA-seq validation Seurat objects & scores:
#        data/scRNA_validation/gut_SRR36576750.rds
#        data/scRNA_validation/gut_SRR36576750_sctype_scores.csv
#          (from NCBI SRA run SRR36576750, BioProject PRJNA1392698)
#        data/scRNA_validation/head_SRR28053839.rds
#          (from NCBI SRA run SRR28053839, BioProject PRJNA1079309)
#      -> Raw FASTQs available on NCBI SRA (https://www.ncbi.nlm.nih.gov/sra);
#         upstream FCA SoloTE matrices archived on Zenodo:
#         https://zenodo.org/records/21018118
#
# Plot style notes:
#   - FeaturePlot discrete expression categories (>3 = #FF34B3, >0-3 = black, NE = #D8D8D8)
#   - UMAP palette: Seurat default discrete palette (scales::hue_pal())
#   - Expression cutoff: >0 across both Head and Gut
# ==============================================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(ggrepel)
  library(scattermore)
  library(patchwork)
})

# =========================================================================
# 1. Paths & Data Loading
# =========================================================================
shiny_head_rds <- "data/tissue_umap_rds/head_standard.rds"
shiny_gut_rds  <- "data/tissue_umap_rds/gut_standard.rds"

fva_base       <- "data/scRNA_validation"
fva_head_rds   <- file.path(fva_base, "head_SRR28053839.rds")
fva_gut_rds    <- file.path(fva_base, "gut_SRR36576750.rds")
fva_gut_sctype <- file.path(fva_base, "gut_SRR36576750_sctype_scores.csv")

out_dir        <- "results/gut_head_scRNA_validation"
indiv_dir      <- file.path(out_dir, "individual_16_plots")
dir.create(out_dir,   showWarnings = FALSE, recursive = TRUE)
dir.create(indiv_dir, showWarnings = FALSE, recursive = TRUE)

fca_gut_obj  <- readRDS(shiny_gut_rds)
fca_head_obj <- readRDS(shiny_head_rds)
fva_gut_obj  <- readRDS(fva_gut_rds)
fva_head_obj <- readRDS(fva_head_rds)
gut_sc_tbl   <- read.csv(fva_gut_sctype, stringsAsFactors = FALSE)

# =========================================================================
# 2. Extract Per-Cell Data & Summarize Per Cell Type (>0 threshold)
# =========================================================================
extract_fca_cells <- function(obj) {
  expr <- obj$expression
  calc_virus <- function(genes) {
    present <- intersect(genes, rownames(expr))
    if (length(present) == 0L) {
      return(list(max = rep(0, ncol(expr)), comb = rep(0, ncol(expr))))
    }
    m <- as.matrix(expr[present, , drop = FALSE])
    list(max = apply(m, 2, max), comb = log1p(colSums(expm1(m))))
  }
  nora <- calc_virus(c("Nora-gp1", "Nora-gp2", "Nora-gp3", "Nora-gp4"))
  dav  <- calc_virus(c("DAV-gp1", "DAV-gp2"))
  data.frame(
    umap_1    = obj$plot_data$umap_1,
    umap_2    = obj$plot_data$umap_2,
    cell_type = as.character(obj$plot_data$cell_type),
    Nora_max  = nora$max,
    Nora_comb = nora$comb,
    DAV_max   = dav$max,
    DAV_comb  = dav$comb,
    stringsAsFactors = FALSE
  )
}

extract_srr_cells <- function(obj, srr_id, use_raw_top = FALSE, sctype_df = NULL) {
  keep <- as.character(obj$orig.ident) == srr_id
  um   <- Embeddings(obj, "umap")[keep, , drop = FALSE]
  ct   <- as.character(obj$sctype_classification)[keep]
  if (use_raw_top && !is.null(sctype_df)) {
    mp <- setNames(as.character(sctype_df$raw_top_type), as.character(sctype_df$cluster))
    ct <- unname(mp[as.character(obj$seurat_clusters)[keep]])
  }
  nora_v <- if ("Nora" %in% rownames(obj)) FetchData(obj, vars = "Nora")[keep, 1] else rep(0, sum(keep))
  dav_v  <- if ("DAV"  %in% rownames(obj)) FetchData(obj, vars = "DAV")[keep, 1]  else rep(0, sum(keep))
  data.frame(
    umap_1    = um[, 1],
    umap_2    = um[, 2],
    cell_type = ct,
    Nora      = nora_v,
    DAV       = dav_v,
    stringsAsFactors = FALSE
  )
}

fca_gut_cells  <- extract_fca_cells(fca_gut_obj)
srr_gut_cells  <- extract_srr_cells(fva_gut_obj, "SRR36576750", use_raw_top = TRUE, sctype_df = gut_sc_tbl)
fca_head_cells <- extract_fca_cells(fca_head_obj)
srr_head_cells <- extract_srr_cells(fva_head_obj, "SRR28053839")

gut_df <- inner_join(
  fca_gut_cells %>%
    group_by(cell_type) %>%
    summarise(
      n_FCA    = n(),
      pct0_FCA = 100 * mean(Nora_max > 0),
      mean_FCA = mean(Nora_comb),
      .groups  = "drop"
    ),
  srr_gut_cells %>%
    group_by(cell_type) %>%
    summarise(
      n_SRR    = n(),
      pct0_SRR = 100 * mean(Nora > 0),
      mean_SRR = mean(Nora),
      .groups  = "drop"
    ),
  by = "cell_type"
) %>%
  filter(n_FCA >= 10, n_SRR >= 10) %>%
  arrange(desc(mean_SRR))

head_df <- inner_join(
  fca_head_cells %>%
    group_by(cell_type) %>%
    summarise(
      n_FCA    = n(),
      pct0_FCA = 100 * mean(DAV_max > 0),
      mean_FCA = mean(DAV_comb),
      .groups  = "drop"
    ),
  srr_head_cells %>%
    group_by(cell_type) %>%
    summarise(
      n_SRR    = n(),
      pct0_SRR = 100 * mean(DAV > 0),
      mean_SRR = mean(DAV),
      .groups  = "drop"
    ),
  by = "cell_type"
) %>%
  filter(n_FCA >= 10, n_SRR >= 10) %>%
  arrange(desc(pct0_SRR))

# =========================================================================
# 3. Shared Themes & Helper Functions (Large, Easy-to-Read Publication Fonts)
# =========================================================================
theme_pub <- theme_classic(base_size = 15) +
  theme(
    plot.title       = element_text(face = "bold", size = 17, color = "#1A202C", margin = margin(b = 6)),
    axis.title       = element_text(face = "bold", size = 15, color = "#1A202C"),
    axis.text        = element_text(size = 13, color = "#2D3748"),
    legend.title     = element_text(face = "bold", size = 14),
    legend.text      = element_text(size = 13.5, color = "#1A202C"),
    legend.key.size  = unit(0.65, "cm"),
    panel.grid.major = element_line(color = "#EDF2F7", linewidth = 0.45),
    plot.margin      = margin(12, 16, 12, 12)
  )

theme_umap <- theme_classic(base_size = 15) +
  theme(
    plot.title      = element_text(face = "bold", size = 16.5, color = "#1A202C", margin = margin(b = 5)),
    axis.title      = element_text(face = "bold", size = 14.5, color = "#2D3748"),
    axis.text       = element_text(size = 12.5, color = "#4A5568"),
    legend.title    = element_text(face = "bold", size = 14),
    legend.text     = element_text(size = 13.5, color = "#1A202C"),
    legend.key.size = unit(0.65, "cm"),
    plot.margin     = margin(10, 12, 10, 10)
  )

shorten_head_ct <- function(x) {
  case_when(
    x == "ensheathing glial cell"                ~ "ensheathing glia",
    x == "auditory sensory neuron"               ~ "auditory sensory",
    x == "gamma Kenyon cell"                     ~ "gamma Kenyon cell",
    x == "alpha/beta Kenyon cell"                ~ "alpha/beta Kenyon",
    x == "dopaminergic PAM neuron"               ~ "dopaminergic PAM",
    x == "skeletal muscle of head"               ~ "head muscle",
    x == "outer photoreceptor cell"              ~ "outer photoreceptor",
    x == "distal medullary amacrine neuron Dm8"  ~ "Dm8",
    x == "medullary intrinsic neuron Mi4"        ~ "Mi4",
    x == "transmedullary neuron Tm1"             ~ "Tm1",
    x == "transmedullary neuron Tm4"             ~ "Tm4",
    x == "transmedullary neuron Tm5c"            ~ "Tm5c",
    x == "centrifugal neuron C2"                 ~ "C2",
    x == "centrifugal neuron C3"                 ~ "C3",
    x == "T neuron T2"                           ~ "T2",
    x == "T neuron T2a"                          ~ "T2a",
    x == "T neuron T4/T5c-d"                     ~ "T4/T5c-d",
    x == "adult fat body"                        ~ "adult fat body",
    x == "pericerebral adult fat mass"           ~ "pericerebral fat",
    x == "subperineurial glial cell"             ~ "subperineurial glia",
    TRUE                                         ~ x
  )
}

# Cell-Type UMAP helper (Seurat default hue_pal coloring)
make_umap_panel <- function(df, title, pal, label_types = NULL, pt_size = 1.6) {
  centroids <- df %>%
    group_by(cell_type) %>%
    summarise(umap_1 = median(umap_1), umap_2 = median(umap_2), n = n(), .groups = "drop")
  if (!is.null(label_types)) {
    centroids <- centroids %>% filter(cell_type %in% label_types)
  }
  centroids$lbl <- shorten_head_ct(centroids$cell_type)

  ggplot(df, aes(umap_1, umap_2, color = cell_type)) +
    geom_scattermore(pointsize = pt_size, pixels = c(800, 700)) +
    geom_label_repel(
      data = centroids,
      aes(x = umap_1, y = umap_2, label = lbl),
      inherit.aes = FALSE,
      size = 3.55, fontface = "bold", color = "#1A202C",
      fill = alpha("white", 0.88), label.size = 0.25,
      box.padding = 0.42, point.padding = 0.22, force = 4, max.iter = 5000, max.overlaps = 40,
      segment.color = "#4A5568", segment.size = 0.3, seed = 42
    ) +
    scale_color_manual(values = pal, guide = "none") +
    labs(title = title, x = "umap_1", y = "umap_2") +
    theme_umap
}

# Discrete 3-bin Viral FeaturePlot helper (>3 = pink #FF34B3, >0-3 = black, NE = #D8D8D8)
make_discrete_feature_panel <- function(df, expr_col, title, virus_label, pt_size = 1.8) {
  val   <- df[[expr_col]]
  n_tot <- length(val)
  pct_p <- 100 * mean(val > 0)

  expr_cat <- rep("NE", n_tot)
  expr_cat[val > 0 & val <= 3] <- ">0-3"
  expr_cat[val > 3]            <- ">3"

  plot_df <- df %>%
    mutate(
      Expression = factor(expr_cat, levels = c(">3", ">0-3", "NE")),
      draw_rank  = match(expr_cat, c("NE", ">0-3", ">3"))
    ) %>%
    arrange(draw_rank)

  expr_cols <- c(">3" = "#FF34B3", ">0-3" = "black", "NE" = "#D8D8D8")

  p <- ggplot(plot_df, aes(umap_1, umap_2, color = Expression)) +
    geom_scattermore(pointsize = pt_size, pixels = c(800, 700))

  # Overlay positive cells cleanly on top when viral positivity is sparse (<5%)
  if (pct_p > 0 && pct_p < 5) {
    pos_df <- plot_df %>% filter(Expression != "NE")
    p <- p + geom_point(data = pos_df, aes(umap_1, umap_2, color = Expression), size = 1.35, alpha = 0.92)
  }

  p +
    scale_color_manual(
      values = expr_cols,
      breaks = c(">3", ">0-3", "NE"),
      drop   = FALSE,
      name   = "Expression"
    ) +
    guides(color = guide_legend(override.aes = list(size = 5.0, alpha = 1))) +
    labs(title = title, x = "umap_1", y = "umap_2") +
    theme_umap +
    theme(legend.position = "right")
}

# =========================================================================
# 4. BUILD ALL 16 PLOTS SEPARATELY (plot_01 through plot_16)
# =========================================================================

# --- Stats & Prep for Plots 01 & 02 (Gut Concordance — % Nora+ >0) ---
sp_gut <- suppressWarnings(cor.test(gut_df$pct0_FCA, gut_df$pct0_SRR, method = "spearman"))
pe_gut <- suppressWarnings(cor.test(gut_df$pct0_FCA, gut_df$pct0_SRR, method = "pearson"))
gut_fca_med <- median(gut_df$pct0_FCA)
gut_srr_med <- median(gut_df$pct0_SRR)

gut_ord <- gut_df %>%
  arrange(pct0_SRR, pct0_FCA) %>%
  mutate(
    ct_label = factor(cell_type, levels = cell_type),
    tier = case_when(
      pct0_FCA >= gut_fca_med & pct0_SRR >= gut_srr_med ~ "Enriched in both",
      pct0_FCA <  gut_fca_med & pct0_SRR <  gut_srr_med ~ "Depleted in both",
      TRUE                                              ~ "Intermediate"
    ),
    tier = factor(tier, levels = c("Enriched in both", "Intermediate", "Depleted in both"))
  )

gut_long <- bind_rows(
  gut_ord %>% transmute(ct_label, Dataset = "FCA Gut",     pct_pos = pct0_FCA, bar_label = sprintf("%.1f%%", pct0_FCA)),
  gut_ord %>% transmute(ct_label, Dataset = "SRR36576750", pct_pos = pct0_SRR, bar_label = sprintf("%.1f%%", pct0_SRR))
) %>%
  mutate(Dataset = factor(Dataset, levels = c("FCA Gut", "SRR36576750")))

gut_xlims <- data.frame(
  Dataset  = factor(c("FCA Gut", "SRR36576750"), levels = c("FCA Gut", "SRR36576750")),
  ct_label = gut_ord$ct_label[1],
  pct_pos  = c(128, 98)
)

# Shared bar colors across Gut & Head Figure 1 (FCA = steel blue, SRR = warm orange)
fca_bar_col <- "#2B6CB0"
srr_bar_col <- "#DD6B20"

# PLOT 01: Gut Figure 1 — Nora Ranked Tropism Bars
plot_01 <- ggplot(gut_long, aes(x = pct_pos, y = ct_label, fill = Dataset)) +
  geom_blank(data = gut_xlims) +
  geom_col(width = 0.70, color = "#2D3748", linewidth = 0.3) +
  geom_text(aes(label = bar_label), hjust = -0.10, size = 4.2, color = "#1A202C", fontface = "bold") +
  facet_wrap(~ Dataset, ncol = 2, scales = "free_x") +
  scale_fill_manual(values = c("FCA Gut" = fca_bar_col, "SRR36576750" = srr_bar_col), breaks = c("FCA Gut", "SRR36576750")) +
  scale_x_continuous(
    expand = c(0, 0),
    breaks = function(lims) {
      b <- scales::pretty_breaks(n = 4)(lims)
      b[b <= 100]
    }
  ) +
  labs(
    title = "Gut — Nora",
    x     = "% Nora+ Cells",
    y     = NULL, fill = NULL
  ) +
  theme_pub +
  theme(
    legend.position  = "bottom",
    strip.background = element_rect(fill = "#EDF2F7", color = "#CBD5E0", linewidth = 0.5),
    strip.text       = element_text(face = "bold", size = 14.5, color = "#1A202C"),
    axis.text.y      = element_text(face = "bold", size = 13),
    panel.spacing    = unit(1.2, "lines")
  )

# PLOT 02: Gut Figure 2 — Nora Concordance Scatter
plot_02 <- ggplot(gut_ord, aes(x = pct0_FCA, y = pct0_SRR)) +
  annotate("rect", xmin = gut_fca_med, xmax = Inf, ymin = gut_srr_med, ymax = Inf, fill = "#FFF5F5", alpha = 0.55) +
  geom_vline(xintercept = gut_fca_med, linetype = "dotted", color = "#C53030", linewidth = 0.8, alpha = 0.75) +
  geom_hline(yintercept = gut_srr_med, linetype = "dotted", color = "#C53030", linewidth = 0.8, alpha = 0.75) +
  annotate("text", x = gut_fca_med - 0.6, y = 79.0, hjust = 1, vjust = 1, size = 3.9, color = "#9B2C2C", fontface = "italic",
           label = sprintf("FCA Gut median = %.1f%%", gut_fca_med)) +
  annotate("text", x = 67.2, y = gut_srr_med - 0.9, hjust = 0, vjust = 1, size = 3.9, color = "#9B2C2C", fontface = "italic",
           label = sprintf("SRR36576750 median = %.1f%%", gut_srr_med)) +
  geom_smooth(method = "lm", se = TRUE, color = "#4A5568", fill = "#CBD5E0", linewidth = 0.9, linetype = "dashed", alpha = 0.3) +
  geom_point(aes(color = tier), size = 4.6, alpha = 0.94) +
  geom_text_repel(
    aes(label = cell_type, color = tier),
    size = 4.5, fontface = "bold",
    nudge_x = ifelse(gut_ord$cell_type == "AstA-EE", -2.8,
                     ifelse(gut_ord$cell_type == "others", -2.8,
                            ifelse(gut_ord$cell_type == "EC-like3", -2.5,
                                   ifelse(gut_ord$cell_type == "mEC", 0.5, 0)))),
    nudge_y = ifelse(gut_ord$cell_type == "unk1", -1.9,
                     ifelse(gut_ord$cell_type == "EC-like3", 1.2,
                            ifelse(gut_ord$cell_type == "pEC3", -1.6, 1.0))),
    max.overlaps = 20, box.padding = 0.5, point.padding = 0.38,
    segment.color = "#A0AEC0", segment.size = 0.35, min.segment.length = 0.1,
    seed = 42, show.legend = FALSE
  ) +
  scale_color_manual(
    values = c("Enriched in both" = "#C53030", "Intermediate" = "#718096", "Depleted in both" = "#2B6CB0"),
    name = NULL
  ) +
  guides(color = guide_legend(override.aes = list(size = 5.0))) +
  scale_x_continuous(limits = c(66.0, 102.5)) +
  scale_y_continuous(limits = c(51.5, 80.0)) +
  labs(
    title = "Gut — Nora",
    x     = "FCA Gut: % Nora+ Cells",
    y     = "SRR36576750: % Nora+ Cells"
  ) +
  theme_pub +
  theme(legend.position = "bottom")

# --- Stats & Prep for Plots 03 & 04 (Head Concordance) ---
sp_head <- suppressWarnings(cor.test(head_df$pct0_FCA, head_df$pct0_SRR, method = "spearman"))
pe_head <- suppressWarnings(cor.test(head_df$pct0_FCA, head_df$pct0_SRR, method = "pearson"))
head_fca_med <- median(head_df$pct0_FCA)
head_srr_med <- median(head_df$pct0_SRR)

head_ord <- head_df %>%
  arrange(pct0_SRR, pct0_FCA) %>%
  mutate(
    short_name = factor(shorten_head_ct(cell_type), levels = shorten_head_ct(cell_type)),
    tier = case_when(
      pct0_FCA >= head_fca_med & pct0_SRR >= head_srr_med ~ "Enriched in both",
      pct0_FCA <  head_fca_med & pct0_SRR <  head_srr_med ~ "Depleted in both",
      TRUE                                                ~ "Intermediate"
    ),
    tier = factor(tier, levels = c("Enriched in both", "Intermediate", "Depleted in both"))
  )

head_long <- bind_rows(
  head_ord %>% transmute(short_name, Dataset = "FCA Head",    pct_pos = pct0_FCA, bar_label = sprintf("%.1f%%", pct0_FCA)),
  head_ord %>% transmute(short_name, Dataset = "SRR28053839", pct_pos = pct0_SRR, bar_label = sprintf("%.1f%%", pct0_SRR))
) %>%
  mutate(Dataset = factor(Dataset, levels = c("FCA Head", "SRR28053839")))

head_xlims <- data.frame(
  Dataset    = factor(c("FCA Head", "SRR28053839"), levels = c("FCA Head", "SRR28053839")),
  short_name = head_ord$short_name[1],
  pct_pos    = c(60, 7.2)
)

# PLOT 03: Head Figure 1 — DAV Ranked Tropism Bars
plot_03 <- ggplot(head_long, aes(x = pct_pos, y = short_name, fill = Dataset)) +
  geom_blank(data = head_xlims) +
  geom_col(width = 0.70, color = "#2D3748", linewidth = 0.3) +
  geom_text(aes(label = bar_label), hjust = -0.10, size = 4.0, color = "#1A202C", fontface = "bold") +
  facet_wrap(~ Dataset, ncol = 2, scales = "free_x") +
  scale_fill_manual(values = c("FCA Head" = fca_bar_col, "SRR28053839" = srr_bar_col), breaks = c("FCA Head", "SRR28053839")) +
  scale_x_continuous(expand = c(0, 0)) +
  labs(
    title = "Head — DAV",
    x     = "% DAV+ Cells",
    y     = NULL, fill = NULL
  ) +
  theme_pub +
  theme(
    legend.position  = "bottom",
    strip.background = element_rect(fill = "#EDF2F7", color = "#CBD5E0", linewidth = 0.5),
    strip.text       = element_text(face = "bold", size = 14.5, color = "#1A202C"),
    axis.text.y      = element_text(face = "bold", size = 12.2),
    panel.spacing    = unit(1.2, "lines")
  )

# PLOT 04: Head Figure 2 — DAV Concordance Scatter
plot_04 <- ggplot(head_ord, aes(x = pct0_FCA, y = pct0_SRR)) +
  annotate("rect", xmin = head_fca_med, xmax = Inf, ymin = head_srr_med, ymax = Inf, fill = "#FFF5F5", alpha = 0.55) +
  geom_vline(xintercept = head_fca_med, linetype = "dotted", color = "#C53030", linewidth = 0.8, alpha = 0.75) +
  geom_hline(yintercept = head_srr_med, linetype = "dotted", color = "#C53030", linewidth = 0.8, alpha = 0.75) +
  annotate("text", x = head_fca_med + 0.45, y = 5.85, hjust = 0, vjust = 1, size = 3.9, color = "#9B2C2C", fontface = "italic",
           label = sprintf("FCA Head median = %.1f%%", head_fca_med)) +
  annotate("text", x = 47.0, y = head_srr_med - 0.14, hjust = 1, vjust = 1, size = 3.9, color = "#9B2C2C", fontface = "italic",
           label = sprintf("SRR28053839 median = %.2f%%", head_srr_med)) +
  geom_smooth(method = "lm", se = TRUE, color = "#4A5568", fill = "#CBD5E0", linewidth = 0.9, linetype = "dashed", alpha = 0.3) +
  geom_point(aes(color = tier), size = 4.6, alpha = 0.94) +
  geom_text_repel(
    aes(label = short_name, color = tier),
    size = 4.2, fontface = "bold",
    nudge_y = ifelse(head_ord$short_name == "Dm8", -0.45, ifelse(head_ord$short_name == "head muscle", 0.38, 0)),
    nudge_x = ifelse(head_ord$short_name == "C2", 1.6, ifelse(head_ord$short_name == "auditory sensory", -1.6, 0)),
    max.overlaps = 20, box.padding = 0.5, point.padding = 0.35,
    segment.color = "#A0AEC0", segment.size = 0.35, seed = 42, show.legend = FALSE
  ) +
  scale_color_manual(
    values = c("Enriched in both" = "#C53030", "Intermediate" = "#718096", "Depleted in both" = "#2B6CB0"),
    name = NULL
  ) +
  guides(color = guide_legend(override.aes = list(size = 5.0))) +
  scale_x_continuous(limits = c(19.0, 47.5)) +
  scale_y_continuous(limits = c(-0.55, 5.95)) +
  labs(
    title = "Head — DAV",
    x     = "FCA Head: % DAV+ Cells",
    y     = "SRR28053839: % DAV+ Cells"
  ) +
  theme_pub +
  theme(legend.position = "bottom")

# --- PLOTS 05-10: Gut UMAPs & Discrete FeaturePlots (FCA Gut vs SRR36576750) ---
gut_types_all <- sort(unique(c(fca_gut_cells$cell_type, srr_gut_cells$cell_type)))
gut_pal       <- setNames(scales::hue_pal()(length(gut_types_all)), gut_types_all)

plot_05 <- make_umap_panel(fca_gut_cells, title = "FCA Gut", pal = gut_pal, pt_size = 1.6)
plot_06 <- make_discrete_feature_panel(fca_gut_cells, "Nora_max", title = "FCA Gut — Nora", virus_label = "Nora", pt_size = 1.7)
plot_07 <- make_discrete_feature_panel(fca_gut_cells, "DAV_max",  title = "FCA Gut — DAV",  virus_label = "DAV",  pt_size = 2.0)

plot_08 <- make_umap_panel(srr_gut_cells, title = "SRR36576750", pal = gut_pal, pt_size = 2.0)
plot_09 <- make_discrete_feature_panel(srr_gut_cells, "Nora", title = "SRR36576750 — Nora", virus_label = "Nora", pt_size = 2.0)
plot_10 <- make_discrete_feature_panel(srr_gut_cells, "DAV",  title = "SRR36576750 — DAV",  virus_label = "DAV",  pt_size = 2.0)

# --- PLOTS 11-16: Head UMAPs & Discrete FeaturePlots (FCA Head vs SRR28053839) ---
head_types_all     <- sort(unique(c(fca_head_cells$cell_type, srr_head_cells$cell_type)))
head_pal           <- setNames(scales::hue_pal()(length(head_types_all)), head_types_all)
fca_head_label_set <- unique(c(head_df$cell_type, "adult fat body", "pericerebral adult fat mass", "subperineurial glial cell"))
srr_head_top_extra <- srr_head_cells %>% count(cell_type, sort = TRUE) %>% filter(cell_type != "unannotated") %>% head(4) %>% pull(cell_type)
srr_head_label_set <- unique(c(head_df$cell_type, srr_head_top_extra))

plot_11 <- make_umap_panel(fca_head_cells, title = "FCA Head", pal = head_pal, label_types = fca_head_label_set, pt_size = 1.2)
plot_12 <- make_discrete_feature_panel(fca_head_cells, "Nora_max", title = "FCA Head — Nora", virus_label = "Nora", pt_size = 1.3)
plot_13 <- make_discrete_feature_panel(fca_head_cells, "DAV_max",  title = "FCA Head — DAV",  virus_label = "DAV",  pt_size = 1.3)

plot_14 <- make_umap_panel(srr_head_cells, title = "SRR28053839", pal = head_pal, label_types = srr_head_label_set, pt_size = 2.0)
plot_15 <- make_discrete_feature_panel(srr_head_cells, "Nora", title = "SRR28053839 — Nora", virus_label = "Nora", pt_size = 2.0)
plot_16 <- make_discrete_feature_panel(srr_head_cells, "DAV",  title = "SRR28053839 — DAV",  virus_label = "DAV",  pt_size = 2.2)

# =========================================================================
# 5. SAVE ALL 16 PLOTS SEPARATELY (PNG + PDF in individual_16_plots/)
# =========================================================================
plots_16 <- list(
  "01_gut_fig1_bar"                = list(p = plot_01, w = 8.0, h = 5.6),
  "02_gut_fig2_scatter"            = list(p = plot_02, w = 7.8, h = 5.8),
  "03_head_fig1_bar"               = list(p = plot_03, w = 8.2, h = 6.2),
  "04_head_fig2_scatter"           = list(p = plot_04, w = 7.8, h = 6.2),
  "05_fca_gut_umap"                = list(p = plot_05, w = 6.4, h = 5.6),
  "06_fca_gut_nora_featureplot"    = list(p = plot_06, w = 6.8, h = 5.6),
  "07_fca_gut_dav_featureplot"     = list(p = plot_07, w = 6.8, h = 5.6),
  "08_srr36576750_gut_umap"        = list(p = plot_08, w = 6.4, h = 5.6),
  "09_srr36576750_gut_nora_fp"     = list(p = plot_09, w = 6.8, h = 5.6),
  "10_srr36576750_gut_dav_fp"      = list(p = plot_10, w = 6.8, h = 5.6),
  "11_fca_head_umap"               = list(p = plot_11, w = 6.4, h = 5.6),
  "12_fca_head_nora_featureplot"   = list(p = plot_12, w = 6.8, h = 5.6),
  "13_fca_head_dav_featureplot"    = list(p = plot_13, w = 6.8, h = 5.6),
  "14_srr28053839_head_umap"       = list(p = plot_14, w = 6.4, h = 5.6),
  "15_srr28053839_head_nora_fp"    = list(p = plot_15, w = 6.8, h = 5.6),
  "16_srr28053839_head_dav_fp"     = list(p = plot_16, w = 6.8, h = 5.6)
)

for (nm in names(plots_16)) {
  item <- plots_16[[nm]]
  ggsave(file.path(indiv_dir, paste0(nm, ".png")), item$p, width = item$w, height = item$h, dpi = 240, bg = "white")
  ggsave(file.path(indiv_dir, paste0(nm, ".pdf")), item$p, width = item$w, height = item$h, device = cairo_pdf)
}

# =========================================================================
# 6. ASSEMBLE & SAVE ARRANGED 2-PAGE PDF (Page 1: Gut, Page 2: Head)
#    All 16 plots remain built and saved individually above (plot_01..plot_16).
# =========================================================================
gut_row1 <- plot_05 | plot_06 | plot_07
gut_row2 <- plot_08 | plot_09 | plot_10
gut_row3 <- (plot_01 | plot_02) + plot_layout(widths = c(1.08, 1.0))

page1_gut <- wrap_elements(full = gut_row1) /
             wrap_elements(full = gut_row2) /
             wrap_elements(full = gut_row3) +
  plot_layout(heights = c(1.0, 1.0, 1.05))

head_row1 <- plot_11 | plot_12 | plot_13
head_row2 <- plot_14 | plot_15 | plot_16
head_row3 <- (plot_03 | plot_04) + plot_layout(widths = c(1.08, 1.0))

page2_head <- wrap_elements(full = head_row1) /
              wrap_elements(full = head_row2) /
              wrap_elements(full = head_row3) +
  plot_layout(heights = c(1.0, 1.0, 1.18))

pdf_out <- file.path(out_dir, "head_and_gut_fig1_fig2.pdf")
cairo_pdf(pdf_out, width = 16.5, height = 16.8, onefile = TRUE)
print(page1_gut)
print(page2_head)
dev.off()

ggsave(file.path(out_dir, "page1_gut_complete.png"),  page1_gut,  width = 16.5, height = 16.2, dpi = 220, bg = "white")
ggsave(file.path(out_dir, "page2_head_complete.png"), page2_head, width = 16.5, height = 16.8, dpi = 220, bg = "white")

message(
  "\nDone!",
  "\n  2-page arranged PDF: ", pdf_out,
  "\n    Page 1: Gut (UMAPs + Nora/DAV FeaturePlots on top, ranked bar + scatter below)",
  "\n    Page 2: Head (UMAPs + Nora/DAV FeaturePlots on top, ranked bar + scatter below)",
  "\n  16 separate plots (PNG + PDF): ", indiv_dir
)
