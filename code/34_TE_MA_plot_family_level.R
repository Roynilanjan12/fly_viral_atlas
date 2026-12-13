# ==============================================================================
# Family:Class-Level Cell-Type MA Plots (e.g., "Gypsy:LTR" per cell type)
# Interactive RStudio-friendly standalone script for 3 separate MA plots:
#   - Maps all SoloTE subfamilies -> 18 Family:Class groups via dm6_rmsk.bed
#   - Aggregates per (Family:Class, cell type):
#       * Y-axis (M): median avg_log2FC across subfamilies in that Family:Class
#       * X-axis (A): mean % of cells expressing (log10 scale)
#       * Significance: Cauchy Combination Test (ACAT) + BH FDR < 0.05 & |FC| > 0.3
#   - Visual encoding:
#       * Fill colour = Cell type (for significant TE families; black border)
#       * Shape       = TE class (LTR = circle, LINE = square, DNA = triangle, RC = diamond)
#       * Background  = Host genes x cell types (muted grey) + non-significant TE families
# ==============================================================================

suppressPackageStartupMessages({
  library(tidyverse)
  library(ggrepel)
  library(ggrastr)
  library(scales)
  library(grid)
  library(patchwork)
})

# ==============================================================================
# 1. Settings (edit these and re-run Section 4-5 without reloading CSVs)
# ==============================================================================
te_map_path <- "data/TE_subfamily_to_family_class_map.csv"
bed_path    <- "reference/dm6_rmsk.bed"
degs_dir    <- "data/DEGs"
out_dir     <- "results/TE_family_level"

fdr_cutoff      <- 0.05
fc_cutoff       <- 0.3
show_labels     <- FALSE   # Set TRUE if you want ggrepel Family:Class labels on points
n_labels        <- 12
te_point_size   <- 4.2
te_stroke       <- 0.85
label_text_size <- 4.5
base_font_size  <- 24
raster_dpi      <- 300

wb_ylim <- c(-2.0, 3.8)
mt_ylim <- c(-2.5, 2.8)

class_levels <- c("LTR", "LINE", "DNA", "RC")
class_shapes <- c("LTR" = 21, "LINE" = 22, "DNA" = 24, "RC" = 23)

top_wb_cts <- c(
  "adult ventral nervous system",
  "leg muscle motor neuron",
  "adult fat body",
  "enteroendocrine cell",
  "germline cell",
  "adult oenocyte",
  "follicle cell",
  "adult tracheal cell",
  "unannotated(Rb+)",
  "scolopidial neuron"
)

mt_cts <- c(
  "adult Malpighian tubule principal cell",
  "adult renal stem cell",
  "Other MT cell types"
)

wb_ct_levels <- c(top_wb_cts, "Other body cell types")
mt_ct_levels <- mt_cts

ct_palette <- c(
  "adult ventral nervous system"           = "#E41A1C",
  "leg muscle motor neuron"                = "#377EB8",
  "adult fat body"                         = "#4DAF4A",
  "enteroendocrine cell"                   = "#984EA3",
  "germline cell"                          = "#FF7F00",
  "adult oenocyte"                         = "#A65628",
  "follicle cell"                          = "#F781BF",
  "adult tracheal cell"                    = "#00BFC4",
  "unannotated(Rb+)"                       = "#FFD92F",
  "scolopidial neuron"                     = "#1B4F72",
  "Other body cell types"                  = "#B3DE69",
  "adult Malpighian tubule principal cell" = "#C51B7D",
  "adult renal stem cell"                  = "#1B9E77",
  "Other MT cell types"                    = "#E6AB02"
)

# ==============================================================================
# 2. Load data & map subfamilies -> Family:Class (cached in `all_sub_fam`)
#    Run `rm(all_sub_fam, fam_ct_df)` to force a reload.
# ==============================================================================
clean_te_name <- function(x) sub("^SoloTE-", "", x)

acat_p <- function(p) {
  p <- p[!is.na(p)]
  if (length(p) == 0) return(NA_real_)
  if (length(p) == 1) return(p[1])
  p <- pmin(pmax(p, 1e-300), 1 - 1e-15)
  t_vals <- ifelse(p < 1e-15, 1 / (pi * p), tan((0.5 - p) * pi))
  T_stat <- mean(t_vals)
  if (T_stat > 1e15) return(1 / (pi * T_stat))
  0.5 - atan(T_stat) / pi
}

if (!exists("all_sub_fam") || !exists("fam_ct_df")) {
  if (file.exists(te_map_path)) {
    te_map <- read_csv(te_map_path, show_col_types = FALSE) %>%
      distinct(subfamily, family, class, family_class)
  } else {
    bed <- read_tsv(bed_path, col_names = FALSE, show_col_types = FALSE)
    te_field <- str_split_fixed(bed$X4, fixed("|"), 6)[, 4]
    parts    <- str_split_fixed(te_field, fixed(":"), 3)
    te_map <- tibble(
      subfamily    = gsub("_", "-", parts[, 1]),
      family       = parts[, 2],
      class        = parts[, 3],
      family_class = paste0(parts[, 2], ":", parts[, 3])
    ) %>% distinct(subfamily, family, class, family_class)
  }

  wb_df <- read_csv(file.path(degs_dir, "DEGs_CT_wholebody.csv"), show_col_types = FALSE) %>%
    mutate(tissue = "wholebody")
  mt_df <- read_csv(file.path(degs_dir, "DEGs_CT_malpighiantubule.csv"), show_col_types = FALSE) %>%
    mutate(tissue = "malpighiantubule")

  all_sub_fam <- bind_rows(wb_df, mt_df) %>%
    filter(!grepl("-gp[0-9]+$", gene)) %>%
    mutate(
      celltype  = ifelse(celltype == "unannotated", "unannotated(Rb+)", celltype),
      is_TE     = grepl("^SoloTE-", gene),
      subfamily = ifelse(is_TE, clean_te_name(gene), NA_character_),
      mean_pct  = ((pct.1 + pct.2) / 2) * 100
    ) %>%
    left_join(te_map, by = "subfamily")

  fam_ct_df <- all_sub_fam %>%
    filter(is_TE) %>%
    group_by(tissue, virus, celltype, family_class, family, class) %>%
    summarise(
      n_subfamilies = n(),
      avg_log2FC    = median(avg_log2FC, na.rm = TRUE),
      mean_pct      = mean(mean_pct, na.rm = TRUE),
      p_val         = acat_p(p_val),
      .groups       = "drop"
    ) %>%
    group_by(tissue, virus) %>%
    mutate(p_val_adj = p.adjust(p_val, method = "BH")) %>%
    ungroup()
}

# ==============================================================================
# 3. Custom legend glyph: all 4 TE class shapes separated by "/"
#    (Circle / Square / Triangle / Diamond) for Significant & Non-significant TE class
# ==============================================================================
sig_4_cols <- unname(ct_palette[c(
  "adult ventral nervous system",
  "leg muscle motor neuron",
  "germline cell",
  "adult fat body"
)])

make_four_shapes_grob <- function(fills, border_col = "black", lwd = 1.35) {
  xs      <- c(0.11, 0.37, 0.63, 0.89)
  slashes <- c(0.24, 0.50, 0.76)
  r_mm    <- 2.35

  # 1. Circle (LTR)
  g_circle <- grid::circleGrob(
    x = unit(xs[1], "npc"), y = unit(0.5, "npc"), r = unit(r_mm, "mm"),
    gp = grid::gpar(fill = fills[1], col = border_col, lwd = lwd)
  )
  # 2. Square (LINE)
  g_square <- grid::rectGrob(
    x = unit(xs[2], "npc"), y = unit(0.5, "npc"),
    width = unit(2 * r_mm * 0.92, "mm"), height = unit(2 * r_mm * 0.92, "mm"),
    gp = grid::gpar(fill = fills[2], col = border_col, lwd = lwd)
  )
  # 3. Triangle (DNA)
  g_tri <- grid::polygonGrob(
    x = unit(xs[3], "npc") + unit(c(0, -r_mm * 1.1, r_mm * 1.1), "mm"),
    y = unit(0.5,   "npc") + unit(c(r_mm * 1.05, -r_mm * 0.9, -r_mm * 0.9), "mm"),
    gp = grid::gpar(fill = fills[3], col = border_col, lwd = lwd)
  )
  # 4. Diamond (RC)
  g_diam <- grid::polygonGrob(
    x = unit(xs[4], "npc") + unit(c(0, r_mm * 1.15, 0, -r_mm * 1.15), "mm"),
    y = unit(0.5,   "npc") + unit(c(r_mm * 1.15, 0, -r_mm * 1.15, 0), "mm"),
    gp = grid::gpar(fill = fills[4], col = border_col, lwd = lwd)
  )
  # "/" separators
  g_slashes <- lapply(slashes, function(sx) {
    grid::textGrob(
      "/", x = unit(sx, "npc"), y = unit(0.5, "npc"),
      gp = grid::gpar(col = "grey30", fontsize = 15, fontface = "bold")
    )
  })

  do.call(grid::grobTree, c(list(g_circle, g_square, g_tri, g_diam), g_slashes))
}

draw_key_overlay <- function(data, params, size) {
  sz_val <- if (!is.null(data$size) && !is.na(data$size[1])) data$size[1] else 0

  if (sz_val >= 2.2) {
    # Significant TE class: 4 cell-type-colored shapes with black border separated by "/"
    g <- make_four_shapes_grob(fills = sig_4_cols, border_col = "black", lwd = 1.4)
    attr(g, "width")  <- 3.35
    attr(g, "height") <- 0.85
  } else if (sz_val >= 1.2) {
    # Non-significant TE class: 4 grey shapes with black border separated by "/"
    g <- make_four_shapes_grob(fills = rep("grey80", 4), border_col = "black", lwd = 1.15)
    attr(g, "width")  <- 3.35
    attr(g, "height") <- 0.85
  } else {
    # Host gene: borderless light grey circle with compact natural key width
    g <- grid::circleGrob(
      x = unit(0.5, "npc"), y = unit(0.5, "npc"), r = unit(2.35, "mm"),
      gp = grid::gpar(fill = "grey78", col = NA)
    )
    attr(g, "width")  <- 0.75
    attr(g, "height") <- 0.85
  }
  g
}

overlay_levels <- c("Significant TE class", "Non-significant TE class", "Host gene")

# ==============================================================================
# 4. Family:Class MA plotting function (shape = TE class, fill = cell type)
# ==============================================================================
plot_te_family_ma <- function(host_all, fam_all, tissue_name, virus_code, title_label,
                              y_limits        = wb_ylim,
                              panel_ct_levels = NULL,
                              fdr_cut         = fdr_cutoff,
                              fc_cut          = fc_cutoff,
                              add_labels      = show_labels,
                              max_labels      = n_labels,
                              pt_size         = te_point_size,
                              pt_stroke       = te_stroke,
                              lbl_size        = label_text_size,
                              dpi_bg          = raster_dpi,
                              overlay_nrow    = 2,
                              fill_nrow       = NULL,
                              legend_pos      = "bottom") {
  if (is.null(panel_ct_levels)) {
    panel_ct_levels <- if (tissue_name == "malpighiantubule") mt_ct_levels else wb_ct_levels
  }

  host_df <- host_all %>%
    filter(!is_TE, tissue == tissue_name, virus == virus_code)

  fam_df <- fam_all %>%
    filter(tissue == tissue_name, virus == virus_code) %>%
    mutate(
      padj_plot = pmax(p_val_adj, 1e-300),
      neglogFDR = -log10(padj_plot),
      is_sig    = p_val_adj < fdr_cut & abs(avg_log2FC) > fc_cut,
      class     = factor(class, levels = class_levels),
      ct_group  = case_when(
        celltype %in% panel_ct_levels                ~ celltype,
        "Other body cell types" %in% panel_ct_levels ~ "Other body cell types",
        "Other MT cell types" %in% panel_ct_levels   ~ "Other MT cell types",
        TRUE                                         ~ NA_character_
      ),
      ct_group  = factor(ct_group, levels = panel_ct_levels)
    )

  fam_ns  <- fam_df %>% filter(!is_sig)
  fam_sig <- fam_df %>% filter(is_sig)

  overlay_legend_df <- tibble(
    x           = rep(NA_real_, length(overlay_levels)),
    y           = rep(NA_real_, length(overlay_levels)),
    feature_key = factor(overlay_levels, levels = overlay_levels)
  )

  ct_freq <- fam_sig %>% count(ct_group)
  fam_sig_ordered <- fam_sig %>%
    left_join(ct_freq, by = "ct_group") %>%
    arrange(desc(n))

  if (is.null(fill_nrow)) {
    fill_nrow <- ifelse(length(panel_ct_levels) > 4, 4, 2)
  }

  p <- ggplot() +
    # Background: host genes (muted grey, borderless)
    ggrastr::rasterise(
      geom_point(
        data = host_df,
        aes(x = mean_pct, y = avg_log2FC),
        colour = "grey83", size = 0.9, alpha = 0.25, show.legend = FALSE
      ),
      dpi = dpi_bg
    ) +
    # Non-significant TE families (grey fill, black border, shape = TE class)
    geom_point(
      data = fam_ns,
      aes(x = mean_pct, y = avg_log2FC, shape = class),
      colour = "black", fill = "grey80",
      stroke = 0.48, size = 2.4, alpha = 0.65, show.legend = FALSE
    ) +
    # Dummy layer purely for the custom Point overlay legend (rainbow wheel / grey / host)
    geom_point(
      data = overlay_legend_df,
      aes(x = x, y = y, size = feature_key),
      key_glyph = draw_key_overlay,
      show.legend = c(size = TRUE, fill = FALSE, shape = FALSE),
      na.rm = TRUE
    ) +
    geom_hline(yintercept = 0, linetype = "dotted", colour = "grey45", linewidth = 0.45) +
    geom_hline(yintercept = c(-fc_cut, fc_cut), linetype = "dashed", colour = "grey25", linewidth = 0.45) +
    # Foreground: significant TE families (fill = cell type, shape = TE class, black border)
    geom_point(
      data = fam_sig_ordered,
      aes(x = mean_pct, y = avg_log2FC, fill = ct_group, shape = class),
      colour = "black", stroke = pt_stroke, size = pt_size, alpha = 0.94,
      show.legend = c(fill = TRUE, shape = TRUE)
    ) +
    scale_x_log10(
      breaks = c(0.5, 1, 2, 5, 10, 25, 50, 100),
      labels = c("0.5%", "1%", "2%", "5%", "10%", "25%", "50%", "100%")
    ) +
    scale_fill_manual(
      values = ct_palette[panel_ct_levels],
      limits = panel_ct_levels,
      name   = sprintf("Cell type (significant TE classes: FDR < %g & | median log2FC | > %g)", fdr_cut, fc_cut),
      drop   = FALSE
    ) +
    scale_shape_manual(
      values = class_shapes,
      limits = class_levels,
      name   = "TE class",
      drop   = FALSE
    ) +
    scale_size_manual(
      values = c(
        "Significant TE class"     = 2.7,
        "Non-significant TE class" = 1.7,
        "Host gene"                = 0.75
      ),
      limits = overlay_levels,
      name   = "Point overlay",
      drop   = FALSE
    ) +
    coord_cartesian(ylim = y_limits) +
    guides(
      size = guide_legend(
        order = 1, nrow = overlay_nrow, title.position = "top", title.hjust = 0.5
      ),
      shape = guide_legend(
        order = 2, nrow = 1, title.position = "left",
        override.aes = list(fill = "grey85", colour = "black", stroke = 1.0, size = 6.2, alpha = 1)
      ),
      fill = guide_legend(
        order = 3, nrow = fill_nrow, title.position = "top", title.hjust = 0.5,
        override.aes = list(shape = 21, colour = "black", stroke = 0.95, size = 6.3, alpha = 1)
      )
    ) +
    labs(
      title    = title_label,
      x        = "% of cells expressing (log10 scale)",
      y        = expression("Median"~Log[2]~"fold change (V+/V-)"),
      caption  = "Each TE point aggregates subfamilies into Family:Class (dm6_rmsk.bed) per cell type\nusing median log2FC, mean % expressing, and ACAT combined FDR."
    ) +
    theme_bw(base_size = base_font_size) +
    theme(
      panel.grid       = element_blank(),
      plot.title       = element_text(face = "bold", size = base_font_size + 4),
      plot.subtitle    = element_text(size = base_font_size - 5, colour = "grey20", lineheight = 1.15),
      plot.caption     = element_text(size = base_font_size - 7, colour = "grey25", hjust = 0),
      axis.title       = element_text(size = base_font_size + 1, face = "bold"),
      axis.text        = element_text(size = base_font_size - 3, colour = "black"),
      plot.margin      = margin(12, 16, 12, 12),
      legend.position  = legend_pos,
      legend.box       = "vertical",
      legend.spacing.y = unit(0.32, "cm"),
      legend.title     = element_text(face = "bold", size = base_font_size - 2),
      legend.text      = element_text(size = base_font_size - 4)
    )

  if (isTRUE(add_labels)) {
    sig_up <- fam_sig %>% filter(avg_log2FC > 0)
    n_pick <- ceiling(max_labels * 0.6)
    top_fc <- sig_up %>%
      group_by(family_class) %>%
      slice_max(avg_log2FC, n = 1, with_ties = FALSE) %>%
      ungroup() %>%
      slice_max(avg_log2FC, n = n_pick, with_ties = FALSE)
    top_p <- sig_up %>%
      group_by(family_class) %>%
      slice_max(neglogFDR, n = 1, with_ties = FALSE) %>%
      ungroup() %>%
      slice_max(neglogFDR, n = n_pick, with_ties = FALSE)
    label_fam <- bind_rows(top_fc, top_p) %>%
      distinct(family_class, celltype, .keep_all = TRUE) %>%
      slice_head(n = max_labels) %>%
      mutate(
        ct_short  = ifelse(celltype == "adult Malpighian tubule principal cell",
                           "MT principal cell", celltype),
        label_txt = paste0(family_class, "\n(", ct_short, ")")
      )

    p <- p + geom_label_repel(
      data = label_fam,
      aes(x = mean_pct, y = avg_log2FC, label = label_txt),
      size = lbl_size, fontface = "bold", lineheight = 0.9,
      box.padding = 0.45, point.padding = 0.28, force = 2.8,
      max.overlaps = Inf, min.segment.length = 0, seed = 42,
      fill = alpha("white", 0.88), label.size = 0.2,
      segment.colour = "grey25", segment.size = 0.3
    )
  }

  p
}

# ==============================================================================
# 5. Build and preview the standalone + combined Whole-Body MA plots in RStudio
# ==============================================================================
p_fam_ma_wb_nv  <- plot_te_family_ma(all_sub_fam, fam_ct_df, "wholebody",        "NV",  "Whole body — Nora virus",            y_limits = wb_ylim, overlay_nrow = 2, fill_nrow = 4)
p_fam_ma_wb_dav <- plot_te_family_ma(all_sub_fam, fam_ct_df, "wholebody",        "DAV", "Whole body — Drosophila A virus",    y_limits = wb_ylim, overlay_nrow = 2, fill_nrow = 4)
p_fam_ma_mt_dav <- plot_te_family_ma(all_sub_fam, fam_ct_df, "malpighiantubule", "DAV", "Malpighian tubule — Drosophila A virus", y_limits = mt_ylim, overlay_nrow = 2, fill_nrow = 2)

# Side-by-side Whole body Nora virus + DAV with shared bottom legend & caption
p_wb_nv_pair  <- plot_te_family_ma(all_sub_fam, fam_ct_df, "wholebody", "NV",  "Whole body — Nora virus",         y_limits = wb_ylim, overlay_nrow = 1, fill_nrow = 4)
p_wb_dav_pair <- plot_te_family_ma(all_sub_fam, fam_ct_df, "wholebody", "DAV", "Whole body — Drosophila A virus", y_limits = wb_ylim, overlay_nrow = 1, fill_nrow = 4)

P_fam_ma_wb_nv_dav <- (
  (p_wb_nv_pair  + labs(caption = NULL)) |
  (p_wb_dav_pair + labs(y = NULL, caption = NULL))
) +
  plot_layout(guides = "collect") +
  plot_annotation(
    caption = "Each TE point aggregates subfamilies into Family:Class (dm6_rmsk.bed) per cell type\nusing median log2FC, mean % expressing, and ACAT combined FDR.",
    theme = theme(
      plot.caption = element_text(size = base_font_size - 7, colour = "grey25", hjust = 0, margin = margin(t = 8))
    )
  ) &
  theme(
    legend.position = "bottom",
    legend.box      = "vertical"
  )

if (interactive()) {
  print(p_fam_ma_wb_nv)
  print(p_fam_ma_wb_dav)
  print(p_fam_ma_mt_dav)
  print(P_fam_ma_wb_nv_dav)
}

# ==============================================================================
# 6. Export PNG / PDF files
# ==============================================================================
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

ggsave(file.path(out_dir, "Fig_TE_family_MA_wholebody_NV_DAV.png"), P_fam_ma_wb_nv_dav,
       width = 17.5, height = 11.0, dpi = 300, bg = "white")
ggsave(file.path(out_dir, "Fig_TE_family_MA_wholebody_NV_DAV.pdf"), P_fam_ma_wb_nv_dav,
       width = 17.5, height = 11.0, bg = "white")

ggsave(file.path(out_dir, "Fig_TE_family_MA_wholebody_NV.png"), p_fam_ma_wb_nv,
       width = 12.8, height = 11.0, dpi = 300, bg = "white")
ggsave(file.path(out_dir, "Fig_TE_family_MA_wholebody_NV.pdf"), p_fam_ma_wb_nv,
       width = 12.8, height = 11.0, bg = "white")

ggsave(file.path(out_dir, "Fig_TE_family_MA_wholebody_DAV.png"), p_fam_ma_wb_dav,
       width = 12.8, height = 11.0, dpi = 300, bg = "white")
ggsave(file.path(out_dir, "Fig_TE_family_MA_wholebody_DAV.pdf"), p_fam_ma_wb_dav,
       width = 12.8, height = 11.0, bg = "white")

ggsave(file.path(out_dir, "Fig_TE_family_MA_malpighian_DAV.png"), p_fam_ma_mt_dav,
       width = 12.8, height = 10.2, dpi = 300, bg = "white")
ggsave(file.path(out_dir, "Fig_TE_family_MA_malpighian_DAV.pdf"), p_fam_ma_mt_dav,
       width = 12.8, height = 10.2, bg = "white")
