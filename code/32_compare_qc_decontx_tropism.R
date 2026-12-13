# ==============================================================================
# Tropism Stability Across QC Thresholds (Standard, Moderate, Stringent) & DecontX
# Focus Tissues: Body, Haltere, Fat body, Oenocyte
# Reproduces: Fig. S7 (robustness of viral cell-type enrichment across QC
#             filters and DecontX ambient-RNA correction).
#
# Required input files (all included directly in this repository):
#   1. QC-threshold UMAP .rds files for all 4 focus tissues in data/tissue_umap_rds/:
#        <tissue>_standard.rds, <tissue>_moderate.rds, <tissue>_stringent.rds
#        for body, haltere, fatbody, oenocyte (12 files).
#   2. DecontX-corrected Seurat .rds files in data/decontx_umap_rds/:
#        body_decontx.rds, haltere_decontx.rds, fatbody_decontx.rds,
#        oenocyte_decontx.rds (4 files).
#   - Upstream SoloTE count matrices used to generate these objects are archived
#     on Zenodo: https://zenodo.org/records/21018118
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

base_out <- "results/qc_decontx_tropism"
dir.create(base_out, showWarnings = FALSE, recursive = TRUE)

shiny_root   <- "data/tissue_umap_rds"
decontx_root <- "data/decontx_umap_rds"

canon_ct <- function(x) {
  x <- as.character(x)
  ifelse(
    x %in% c("unannotated", "unannotated (Ribosome enriched)", "unannotated (Ribosomal enriched)"),
    "unannotated",
    x
  )
}

# -------------------------------------------------------------------------
# 1. Tissue & Virus Specifications (matching reference UMAP plots)
# -------------------------------------------------------------------------
tissue_specs <- list(
  Body = list(
    title    = "Body",
    dc_dir   = "body",
    sh_dir   = "Body",
    sh_base  = "body",
    viruses  = c("Nora-gp2" = "Nora virus", "DAV-gp1" = "Drosophila A virus")
  ),
  Haltere = list(
    title    = "Haltere",
    dc_dir   = "haltere",
    sh_dir   = "Haltere",
    sh_base  = "haltere",
    viruses  = c("Nora-gp2" = "Nora virus", "DAV-gp1" = "Drosophila A virus")
  ),
  Fatbody = list(
    title    = "Fat body",
    dc_dir   = "fatbody",
    sh_dir   = "Fatbody",
    sh_base  = "fatbody",
    viruses  = c("DAV-gp1" = "Drosophila A virus", "Newfield-gp1" = "Newfield virus")
  ),
  Oenocyte = list(
    title    = "Oenocyte",
    dc_dir   = "oenocyte",
    sh_dir   = "Oenocyte",
    sh_base  = "oenocyte",
    viruses  = c("DAV-gp1" = "Drosophila A virus", "DCV-gp1" = "Drosophila C virus", "Newfield-gp1" = "Newfield virus")
  )
)

conditions <- c("Standard", "Moderate", "Stringent", "DecontX")

load_condition_cells <- function(tname, cond, virus_genes) {
  sp <- tissue_specs[[tname]]
  if (cond == "DecontX") {
    p <- file.path(decontx_root, paste0(sp$dc_dir, "_decontx.rds"))
    obj <- readRDS(p)
    um <- Embeddings(obj, "umap")
    mat <- GetAssayData(obj, layer = "data")
    df <- data.frame(
      umap_1    = as.numeric(um[, 1]),
      umap_2    = as.numeric(um[, 2]),
      cell_type = canon_ct(obj$sctype_classification),
      sex       = as.character(obj$type),
      stringsAsFactors = FALSE
    )
  } else {
    suf <- switch(cond, Standard = "_standard", Moderate = "_moderate", Stringent = "_stringent")
    p <- file.path(shiny_root, paste0(sp$sh_base, suf, ".rds"))
    obj <- readRDS(p)
    mat <- obj$expression
    df <- data.frame(
      umap_1    = as.numeric(obj$plot_data$umap_1),
      umap_2    = as.numeric(obj$plot_data$umap_2),
      cell_type = canon_ct(obj$plot_data$cell_type),
      sex       = as.character(obj$plot_data$sample_type),
      stringsAsFactors = FALSE
    )
  }
  for (vg in virus_genes) {
    df[[vg]] <- if (vg %in% rownames(mat)) as.numeric(mat[vg, ]) else rep(0, nrow(df))
  }
  df$condition <- cond
  df
}

# -------------------------------------------------------------------------
# 2. Extract All Data & Compute Summaries
# -------------------------------------------------------------------------
all_tropism_rows <- list()
all_sex_rows     <- list()

for (tname in names(tissue_specs)) {
  sp <- tissue_specs[[tname]]
  vgenes <- names(sp$viruses)
  message("Loading ", tname, "...")

  cond_data <- lapply(conditions, function(c) load_condition_cells(tname, c, vgenes))
  names(cond_data) <- conditions

  # Sex composition summary
  for (c in conditions) {
    d <- cond_data[[c]]
    n_tot <- nrow(d)
    n_f   <- sum(d$sex == "Female")
    n_m   <- sum(d$sex == "Male")
    all_sex_rows[[length(all_sex_rows) + 1]] <- data.frame(
      tissue     = sp$title,
      condition  = c,
      n_cells    = n_tot,
      n_female   = n_f,
      n_male     = n_m,
      pct_female = round(100 * n_f / n_tot, 1),
      pct_male   = round(100 * n_m / n_tot, 1),
      stringsAsFactors = FALSE
    )
  }

  # Cell-type tropism summary (ALL, Female, Male)
  for (c in conditions) {
    d <- cond_data[[c]]
    for (vg in vgenes) {
      vlabel <- unname(sp$viruses[vg])
      for (sx_grp in c("All", "Female", "Male")) {
        sub <- if (sx_grp == "All") d else d[d$sex == sx_grp, , drop = FALSE]
        if (nrow(sub) == 0) next
        tbl <- sub %>%
          mutate(val = .data[[vg]]) %>%
          group_by(cell_type) %>%
          summarise(
            n_cells   = n(),
            pct_gt0   = 100 * mean(val > 0),
            pct_gt05  = 100 * mean(val > 0.5),
            pct_gt3   = 100 * mean(val > 3),
            mean_expr = mean(val),
            .groups   = "drop"
          ) %>%
          mutate(
            tissue    = sp$title,
            virus_gene = vg,
            virus     = vlabel,
            condition = c,
            sex_group = sx_grp
          )
        all_tropism_rows[[length(all_tropism_rows) + 1]] <- tbl
      }
    }
  }

  # -----------------------------------------------------------------------
  # 3. Build Per-Tissue 4-Condition UMAP Comparison Figure
  # -----------------------------------------------------------------------
  all_cts <- sort(unique(unlist(lapply(cond_data, function(d) d$cell_type))))
  # Consistent discrete palette across all 4 conditions
  ct_pal <- setNames(scales::hue_pal()(length(all_cts)), all_cts)
  if ("unannotated" %in% names(ct_pal)) {
    ct_pal["unannotated"] <- "#999999"
  }

  # Row 1: Cell-type UMAPs
  row1_plots <- lapply(conditions, function(c) {
    d <- cond_data[[c]]
    pt_sz <- if (c == "Standard") 1.4 else if (c == "DecontX") 1.6 else 2.0
    if (tname %in% c("Haltere", "Oenocyte") && c != "Standard") pt_sz <- pt_sz + 0.5

    # Centroids for cell types with >= 25 cells (or >= 10 if small)
    min_lbl_n <- if (tname == "Haltere") 15 else 30
    cents <- d %>%
      group_by(cell_type) %>%
      summarise(n = n(), cx = median(umap_1), cy = median(umap_2), .groups = "drop") %>%
      filter(n >= min_lbl_n)

    d$col <- unname(ct_pal[d$cell_type])
    ggplot(d, aes(umap_1, umap_2)) +
      geom_scattermore(aes(color = col), pointsize = pt_sz, pixels = c(750, 650)) +
      scale_color_identity() +
      geom_text_repel(
        data = cents, aes(x = cx, y = cy, label = cell_type),
        size = 2.5, fontface = "bold", color = "black",
        bg.color = "white", bg.r = 0.12,
        max.overlaps = 30, box.padding = 0.25, point.padding = 0.1,
        segment.color = "gray40", segment.size = 0.25, min.segment.length = 0.2
      ) +
      labs(
        title    = sprintf("%s (n = %s)", c, format(nrow(d), big.mark = ",")),
        subtitle = if (c == "Standard") "Cell types" else " ",
        x        = "umap_1",
        y        = if (c == "Standard") "umap_2" else NULL
      ) +
      theme_classic(base_size = 10) +
      theme(
        plot.title    = element_text(face = "bold", size = 11.5, hjust = 0.5),
        plot.subtitle = element_text(face = "bold", size = 10, color = "#2D3748"),
        axis.title    = element_text(size = 9),
        axis.text     = element_text(size = 8)
      )
  })

  # Virus expression rows (matching reference legend: >3 pink, 0.5-3 black, Uninfected grey)
  virus_rows <- lapply(seq_along(vgenes), function(vi) {
    vg <- vgenes[vi]
    vl <- unname(sp$viruses[vg])
    lapply(seq_along(conditions), function(ci) {
      c <- conditions[ci]
      d <- cond_data[[c]]
      pt_sz <- if (c == "Standard") 1.4 else if (c == "DecontX") 1.6 else 2.0
      if (tname %in% c("Haltere", "Oenocyte") && c != "Standard") pt_sz <- pt_sz + 0.5

      val <- d[[vg]]
      cat_vec <- ifelse(val > 3, ">3", ifelse(val > 0.5, "0.5-3", "Uninfected"))
      d$vcat <- factor(cat_vec, levels = c("Uninfected", "0.5-3", ">3"))
      ord <- order(d$vcat)
      d_ord <- d[ord, , drop = FALSE]

      pct_pos  <- 100 * mean(val > 0.5)
      pct_high <- 100 * mean(val > 3)

      p <- ggplot(d_ord, aes(umap_1, umap_2, color = vcat)) +
        geom_scattermore(pointsize = pt_sz, pixels = c(750, 650)) +
        scale_color_manual(
          values = c("Uninfected" = "#D8D8D8", "0.5-3" = "black", ">3" = "#FF34B3"),
          breaks = c(">3", "0.5-3", "Uninfected"),
          name   = "Normalized\nviral counts",
          drop   = FALSE
        ) +
        guides(color = guide_legend(override.aes = list(size = 3.5))) +
        labs(
          title = if (ci == 1) vl else NULL,
          subtitle = sprintf(">0.5: %.1f%% | >3: %.1f%%", pct_pos, pct_high),
          x     = "umap_1",
          y     = if (ci == 1) "umap_2" else NULL
        ) +
        theme_classic(base_size = 10) +
        theme(
          plot.title    = element_text(face = "bold", size = 11, color = "#1A202C"),
          plot.subtitle = element_text(size = 8.8, color = "#4A5568"),
          axis.title    = element_text(size = 9),
          axis.text     = element_text(size = 8),
          legend.title  = element_text(face = "bold", size = 9),
          legend.text   = element_text(size = 8.5)
        )
      if (ci != length(conditions)) {
        p <- p + theme(legend.position = "none")
      }
      p
    })
  })

  all_panels <- c(row1_plots, unlist(virus_rows, recursive = FALSE))
  n_rows <- 1 + length(vgenes)
  umap_grid <- wrap_plots(all_panels, ncol = 4, nrow = n_rows) +
    plot_annotation(
      title = sprintf("%s — Cell Types & Viral Tropism Across Standard, Moderate, Stringent, and DecontX", sp$title),
      subtitle = if (tname == "Oenocyte") {
        "Note: Oenocyte Moderate (7.5% Male) and Stringent (1.3% Male) QC drop the DAV-enriched Male sample (Standard: 84.8% Male; DecontX: 66.2% Male)"
      } else {
        "Discrete normalized viral count bins matching reference plots (>3 = pink, 0.5-3 = black, <=0.5 = Uninfected)"
      },
      theme = theme(
        plot.title    = element_text(face = "bold", size = 14),
        plot.subtitle = element_text(size = 10, color = "#4A5568")
      )
    )

  fig_h <- if (n_rows == 3) 11.5 else 15.0
  idx_str <- sprintf("%02d", match(tname, names(tissue_specs)))
  ggsave(file.path(base_out, sprintf("%s_UMAP_%s_4conditions.png", idx_str, tname)),
         umap_grid, width = 16, height = fig_h, dpi = 220, bg = "white")
  ggsave(file.path(base_out, sprintf("%s_UMAP_%s_4conditions.pdf", idx_str, tname)),
         umap_grid, width = 16, height = fig_h, device = cairo_pdf)
}

tropism_df <- bind_rows(all_tropism_rows)
sex_df     <- bind_rows(all_sex_rows)

# Compute relative enrichment within each (tissue, virus, condition, sex_group) over cell types with n >= 10
tropism_df <- tropism_df %>%
  group_by(tissue, virus_gene, condition, sex_group) %>%
  mutate(
    shared_mean_expr = mean(mean_expr[n_cells >= 10]),
    shared_mean_pct3 = mean(pct_gt3[n_cells >= 10]),
    fold_mean        = ifelse(shared_mean_expr > 0, mean_expr / shared_mean_expr, NA_real_),
    fold_pct3        = ifelse(shared_mean_pct3 > 0, pct_gt3 / shared_mean_pct3, NA_real_),
    z_mean           = {
      m0 <- mean(mean_expr[n_cells >= 10])
      s0 <- sd(mean_expr[n_cells >= 10])
      if (!is.na(s0) && s0 > 0) (mean_expr - m0) / s0 else rep(0, n())
    }
  ) %>%
  ungroup()

write.csv(tropism_df, file.path(base_out, "celltype_tropism_all_conditions.csv"), row.names = FALSE)
write.csv(sex_df,     file.path(base_out, "sex_composition_summary.csv"), row.names = FALSE)

# -------------------------------------------------------------------------
# 4. Pairwise Correlation Summary Across Conditions
# -------------------------------------------------------------------------
cond_pairs <- list(
  c("Standard",  "Moderate"),
  c("Standard",  "Stringent"),
  c("Standard",  "DecontX"),
  c("Moderate",  "DecontX"),
  c("Stringent", "DecontX"),
  c("Moderate",  "Stringent")
)

corr_rows <- list()
tv_combos <- tropism_df %>% distinct(tissue, virus_gene, virus)

for (i in seq_len(nrow(tv_combos))) {
  ti <- tv_combos$tissue[i]
  vg <- tv_combos$virus_gene[i]
  vl <- tv_combos$virus[i]
  for (sx in c("All", "Female", "Male")) {
    sub_tv <- tropism_df %>%
      filter(tissue == ti, virus_gene == vg, sex_group == sx, n_cells >= 10)
    if (nrow(sub_tv) == 0) next
    for (mcol in c("mean_expr", "pct_gt3", "pct_gt05")) {
      wide <- sub_tv %>%
        select(cell_type, condition, val = !!sym(mcol)) %>%
        pivot_wider(names_from = condition, values_from = val)
      for (pr in cond_pairs) {
        c1 <- pr[1]; c2 <- pr[2]
        if (!(c1 %in% colnames(wide)) || !(c2 %in% colnames(wide))) next
        wsub <- wide %>% filter(!is.na(.data[[c1]]), !is.na(.data[[c2]]))
        if (nrow(wsub) < 4 || sd(wsub[[c1]]) == 0 || sd(wsub[[c2]]) == 0) next
        sp <- suppressWarnings(cor.test(wsub[[c1]], wsub[[c2]], method = "spearman"))
        pe <- suppressWarnings(cor.test(wsub[[c1]], wsub[[c2]], method = "pearson"))
        corr_rows[[length(corr_rows) + 1]] <- data.frame(
          tissue       = ti,
          virus_gene   = vg,
          virus        = vl,
          sex_group    = sx,
          metric       = mcol,
          cond_1       = c1,
          cond_2       = c2,
          pair_label   = paste(c1, "vs", c2),
          n_shared     = nrow(wsub),
          spearman_rho = round(unname(sp$estimate), 4),
          spearman_p   = signif(sp$p.value, 4),
          pearson_r    = round(unname(pe$estimate), 4),
          pearson_p    = signif(pe$p.value, 4),
          stringsAsFactors = FALSE
        )
      }
    }
  }
}

corr_df <- bind_rows(corr_rows)
write.csv(corr_df, file.path(base_out, "pairwise_correlations_summary.csv"), row.names = FALSE)

# -------------------------------------------------------------------------
# 5. Tropism Heatmaps Across All 9 Tissue x Virus Pairs (All Cells)
# -------------------------------------------------------------------------
make_heatmap <- function(ti, vg, vl, sex_grp = "All", subtitle_extra = NULL, full_title = NULL,
                         show_pct = TRUE, show_values = TRUE, show_subtitle = TRUE,
                         legend_title = "Within-condition\nZ-score (mean)",
                         y_size = 8.5, x_size = 9, x_angle = 0, title_size = 11.5,
                         wrap_width = NULL, short_labels = FALSE) {
  sub <- tropism_df %>%
    filter(tissue == ti, virus_gene == vg, sex_group == sex_grp, n_cells >= 10) %>%
    mutate(condition = factor(condition, levels = conditions))

  # Keep cell types present in at least 2 conditions (all annotated + unannotated)
  ct_order <- sub %>%
    group_by(cell_type) %>%
    summarise(
      n_cond = n_distinct(condition),
      avg_z  = mean(z_mean, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    filter(n_cond >= 2) %>%
    arrange(avg_z) %>%
    pull(cell_type)

  fmt_lbl <- function(x) {
    if (short_labels) {
      x <- dplyr::recode(
        x,
        "CNS surface associated glial cell"  = "CNS surf. assoc. glial",
        "male germline differentiating cell" = "male germline diff. cell",
        "mechanosensory neuron of haltere"   = "mechanosensory neuron",
        "adult peripheral nervous system"    = "adult peripheral NS",
        "adult ventral nervous system"       = "adult ventral NS",
        "female reproductive system"         = "female reproductive sys.",
        "subperineurial glial cell"          = "subperineurial glial",
        "unannotated"                        = "unannotated (Rb+)"
      )
    }
    if (!is.null(wrap_width)) {
      x <- vapply(x, function(s) paste(strwrap(s, width = wrap_width), collapse = "\n"), character(1))
    }
    x
  }
  ct_labels <- fmt_lbl(ct_order)

  sub <- sub %>%
    filter(cell_type %in% ct_order) %>%
    mutate(
      cell_type = factor(cell_type, levels = ct_order, labels = ct_labels),
      tile_lbl  = if (show_pct) sprintf("%.2f\n(%.0f%%)", mean_expr, pct_gt3) else sprintf("%.2f", mean_expr),
      z_clip    = pmax(-2.2, pmin(2.2, z_mean))
    )

  sub_txt <- NULL
  if (show_subtitle) {
    c_sd <- corr_df %>% filter(tissue == ti, virus_gene == vg, sex_group == sex_grp,
                               metric == "mean_expr", cond_1 == "Standard", cond_2 == "DecontX")
    c_ss <- corr_df %>% filter(tissue == ti, virus_gene == vg, sex_group == sex_grp,
                               metric == "mean_expr", cond_1 == "Standard", cond_2 == "Stringent")
    c_sm <- corr_df %>% filter(tissue == ti, virus_gene == vg, sex_group == sex_grp,
                               metric == "mean_expr", cond_1 == "Standard", cond_2 == "Moderate")

    sub_txt <- sprintf("Mean rho vs Std: Mod=%.2f | Str=%.2f | DecX=%.2f",
                       ifelse(nrow(c_sm)>0, c_sm$spearman_rho[1], NA),
                       ifelse(nrow(c_ss)>0, c_ss$spearman_rho[1], NA),
                       ifelse(nrow(c_sd)>0, c_sd$spearman_rho[1], NA))
    if (!is.null(subtitle_extra)) sub_txt <- paste0(sub_txt, "\n", subtitle_extra)
  }

  p <- ggplot(sub, aes(x = condition, y = cell_type, fill = z_clip)) +
    geom_tile(color = "white", linewidth = 0.5) +
    scale_fill_gradient2(
      low = "#2B6CB0", mid = "#F7FAFC", high = "#C53030",
      midpoint = 0, limits = c(-2.2, 2.2),
      name = legend_title
    ) +
    scale_x_discrete(position = "top", expand = c(0, 0)) +
    labs(
      title    = if (!is.null(full_title)) full_title else sprintf("%s — %s", ti, vl),
      subtitle = sub_txt,
      x        = NULL,
      y        = NULL
    ) +
    theme_minimal(base_size = 9.5) +
    theme(
      panel.grid      = element_blank(),
      plot.title      = element_text(face = "bold", size = title_size, hjust = 0.5, margin = margin(b = 2)),
      plot.subtitle   = element_text(size = 8.2, color = "#4A5568"),
      axis.text.x.top = element_text(face = "bold", size = x_size,
                                     angle = x_angle, hjust = if (x_angle > 0) 0 else 0.5,
                                     vjust = if (x_angle > 0) 0.1 else 0.5),
      axis.text.y     = element_text(size = y_size, color = "#1A202C", lineheight = 0.78),
      plot.margin     = margin(2, 16, 2, 2)
    )

  if (show_values) {
    p <- p +
      geom_text(aes(label = tile_lbl,
                    color = ifelse(abs(z_clip) > 1.35, "white", "gray15")),
                size = if (show_pct) 2.5 else 2.8, lineheight = 0.88, fontface = "bold") +
      scale_color_identity()
  }
  p
}

hm_list <- list(
  make_heatmap("Body",     "Nora-gp2",     "Nora virus",         show_values = FALSE, show_subtitle = FALSE, legend_title = "Enrichment Z-score", y_size = 8.2, x_size = 8.5, x_angle = 40, title_size = 10.2, short_labels = TRUE),
  make_heatmap("Body",     "DAV-gp1",      "Drosophila A virus", show_values = FALSE, show_subtitle = FALSE, legend_title = "Enrichment Z-score", y_size = 8.2, x_size = 8.5, x_angle = 40, title_size = 10.2, short_labels = TRUE),
  make_heatmap("Haltere",  "Nora-gp2",     "Nora virus",         show_values = FALSE, show_subtitle = FALSE, legend_title = "Enrichment Z-score", y_size = 8.8, x_size = 8.5, x_angle = 40, title_size = 10.2, short_labels = TRUE),
  make_heatmap("Haltere",  "DAV-gp1",      "Drosophila A virus", show_values = FALSE, show_subtitle = FALSE, legend_title = "Enrichment Z-score", y_size = 8.8, x_size = 8.5, x_angle = 40, title_size = 10.2, short_labels = TRUE),
  make_heatmap("Fat body", "DAV-gp1",      "Drosophila A virus", show_values = FALSE, show_subtitle = FALSE, legend_title = "Enrichment Z-score", y_size = 8.8, x_size = 8.5, x_angle = 40, title_size = 10.2, short_labels = TRUE),
  make_heatmap("Fat body", "Newfield-gp1", "Newfield virus",     show_values = FALSE, show_subtitle = FALSE, legend_title = "Enrichment Z-score", y_size = 8.8, x_size = 8.5, x_angle = 40, title_size = 10.2, short_labels = TRUE),
  make_heatmap("Oenocyte", "DAV-gp1",      "Drosophila A virus", show_values = FALSE, show_subtitle = FALSE, legend_title = "Enrichment Z-score", y_size = 8.8, x_size = 8.5, x_angle = 40, title_size = 10.2, short_labels = TRUE),
  make_heatmap("Oenocyte", "DCV-gp1",      "Drosophila C virus", show_values = FALSE, show_subtitle = FALSE, legend_title = "Enrichment Z-score", y_size = 8.8, x_size = 8.5, x_angle = 40, title_size = 10.2, short_labels = TRUE),
  make_heatmap("Oenocyte", "Newfield-gp1", "Newfield virus",     show_values = FALSE, show_subtitle = FALSE, legend_title = "Enrichment Z-score", y_size = 8.8, x_size = 8.5, x_angle = 40, title_size = 10.2, short_labels = TRUE)
)

hm_fig <- wrap_plots(hm_list, ncol = 3, guides = "collect", heights = c(1.90, 0.85, 0.95)) +
  plot_annotation(
    title = "Cell-Type Viral Tropism Across Filtering Thresholds and DecontX",
    theme = theme(
      plot.title  = element_text(face = "bold", size = 13.5, hjust = 0.5),
      plot.margin = margin(6, 18, 4, 4)
    )
  ) & theme(
    legend.position = "bottom",
    legend.title    = element_text(face = "bold", size = 10),
    legend.text     = element_text(size = 9)
  )

ggsave(file.path(base_out, "05_Tropism_Heatmaps_All4Tissues.png"),
       hm_fig, width = 8.5, height = 11, dpi = 300, bg = "white")
ggsave(file.path(base_out, "05_Tropism_Heatmaps_All4Tissues.pdf"),
       hm_fig, width = 8.5, height = 11, device = cairo_pdf)

# -------------------------------------------------------------------------
# 6. Oenocyte Sex-Stratified Tropism Figure (resolving Male QC dropout)
# -------------------------------------------------------------------------
oen_f_list <- list(
  make_heatmap("Oenocyte", "DCV-gp1",      "DCV",      sex_grp = "Female", full_title = "Oenocyte Female — DCV"),
  make_heatmap("Oenocyte", "Newfield-gp1", "Newfield", sex_grp = "Female", full_title = "Oenocyte Female — Newfield"),
  make_heatmap("Oenocyte", "DAV-gp1",      "DAV",      sex_grp = "Female", full_title = "Oenocyte Female — DAV")
)

# Also Male Standard vs DecontX bar/slope for DAV, DCV, Newfield
oen_male_df <- tropism_df %>%
  filter(tissue == "Oenocyte", sex_group == "Male",
         condition %in% c("Standard", "DecontX"), n_cells >= 10) %>%
  select(virus, cell_type, condition, mean_expr, pct_gt3) %>%
  pivot_wider(names_from = condition, values_from = c(mean_expr, pct_gt3)) %>%
  filter(!is.na(mean_expr_Standard), !is.na(mean_expr_DecontX))

p_oen_male <- ggplot(oen_male_df, aes(x = mean_expr_Standard, y = mean_expr_DecontX)) +
  geom_smooth(method = "lm", se = FALSE, color = "#2B6CB0", linewidth = 0.7, linetype = "dashed") +
  geom_point(color = "#C53030", size = 2.8, alpha = 0.88) +
  geom_text_repel(aes(label = cell_type), size = 2.7, max.overlaps = 30,
                  box.padding = 0.45, point.padding = 0.25, force = 4,
                  segment.color = "gray55", segment.size = 0.25) +
  scale_x_continuous(expand = expansion(mult = c(0.08, 0.14))) +
  scale_y_continuous(expand = expansion(mult = c(0.10, 0.14))) +
  facet_wrap(~virus, scales = "free", ncol = 3) +
  labs(
    title    = "Oenocyte Male Nuclei: Standard vs DecontX Concordance",
    subtitle = "Moderate (n=436) and Stringent (n=45) filter out Male nuclei; between Standard & DecontX, Male tropism is preserved (rho = 0.89-0.96)",
    x        = "Standard: Mean log-norm expression",
    y        = "DecontX: Mean log-norm expression"
  ) +
  theme_classic(base_size = 10) +
  theme(
    plot.title    = element_text(face = "bold", size = 11),
    plot.subtitle = element_text(size = 8.8, color = "#4A5568"),
    strip.text    = element_text(face = "bold", size = 10)
  )

oen_sex_fig <- (wrap_plots(oen_f_list, ncol = 3, guides = "collect") & theme(legend.position = "bottom")) /
  p_oen_male +
  plot_layout(heights = c(1.4, 1)) +
  plot_annotation(
    title = "Oenocyte Sex-Stratified Viral Tropism Across QC Thresholds and DecontX",
    subtitle = "Controlling for QC-induced Male dropout confirms identical cell-type tropism in Female (all 4 conditions) and Male (Standard vs DecontX)",
    theme = theme(
      plot.title    = element_text(face = "bold", size = 13.5),
      plot.subtitle = element_text(size = 9.8, color = "#4A5568")
    )
  )

ggsave(file.path(base_out, "06_Oenocyte_SexStratified_Tropism.png"),
       oen_sex_fig, width = 16, height = 10.5, dpi = 220, bg = "white")
ggsave(file.path(base_out, "06_Oenocyte_SexStratified_Tropism.pdf"),
       oen_sex_fig, width = 16, height = 10.5, device = cairo_pdf)

# -------------------------------------------------------------------------
# 7. Concordance Summary Figure (Correlations + Relative Enrichment Profiles)
# -------------------------------------------------------------------------
# Choose cleanest matched stratum per Tissue x Virus:
# All cells for Body, Haltere, Fatbody; Female for Oenocyte DCV/Newfield/DAV + All for Standard-vs-DecontX
corr_plot_df <- bind_rows(
  corr_df %>% filter(tissue %in% c("Body", "Haltere", "Fat body"), sex_group == "All"),
  corr_df %>% filter(tissue == "Oenocyte", sex_group == "Female") %>%
    mutate(tissue = "Oenocyte (Female)"),
  corr_df %>% filter(tissue == "Oenocyte", sex_group == "Male", pair_label == "Standard vs DecontX") %>%
    mutate(tissue = "Oenocyte (Male)")
) %>%
  filter(
    metric %in% c("mean_expr", "pct_gt3"),
    pair_label %in% c("Standard vs DecontX", "Standard vs Moderate", "Standard vs Stringent",
                      "Moderate vs DecontX", "Stringent vs DecontX")
  ) %>%
  mutate(
    tv_label   = paste0(tissue, " — ", virus),
    metric_lbl = ifelse(metric == "mean_expr", "Mean log-norm", "% High (>3)"),
    pair_label = factor(pair_label, levels = c(
      "Standard vs DecontX", "Moderate vs DecontX", "Stringent vs DecontX",
      "Standard vs Moderate", "Standard vs Stringent"
    ))
  )

p_corr <- ggplot(corr_plot_df, aes(x = pair_label, y = tv_label, fill = spearman_rho)) +
  geom_tile(color = "white", linewidth = 0.5) +
  geom_text(aes(label = sprintf("rho=%.2f\nr=%.2f", spearman_rho, pearson_r),
                color = ifelse(spearman_rho >= 0.72, "white", "gray15")),
            size = 2.7, fontface = "bold", lineheight = 0.9) +
  scale_color_identity() +
  scale_fill_gradient2(low = "#E53E3E", mid = "#FEFCBF", high = "#276749",
                       midpoint = 0.5, limits = c(0, 1), name = "Spearman rho") +
  facet_wrap(~metric_lbl, ncol = 2) +
  scale_x_discrete(position = "top") +
  labs(
    title    = "A. Cross-Condition Cell-Type Tropism Concordance (Spearman rho & Pearson r)",
    subtitle = "Shared cell types (n >= 10 cells per condition); Oenocyte shown sex-stratified due to Male dropout in Mod/Str",
    x        = NULL,
    y        = NULL
  ) +
  theme_minimal(base_size = 10) +
  theme(
    panel.grid      = element_blank(),
    plot.title      = element_text(face = "bold", size = 12),
    plot.subtitle   = element_text(size = 9, color = "#4A5568"),
    strip.text      = element_text(face = "bold", size = 10.5),
    axis.text.x.top = element_text(face = "bold", size = 8.5, angle = 22, hjust = 0),
    axis.text.y     = element_text(face = "bold", size = 8.8)
  )

# Panel B: Signature Top vs Bottom Cell-Type Fold Enrichment Across All 4 Conditions
sig_targets <- tribble(
  ~tissue,    ~virus_gene,    ~sex_group, ~panel_lbl,                     ~cell_type,                          ~tier,
  "Body",     "Nora-gp2",     "All",      "Body — Nora virus",            "indirect flight muscle",            "Top-infected",
  "Body",     "Nora-gp2",     "All",      "Body — Nora virus",            "germline cell",                     "High",
  "Body",     "Nora-gp2",     "All",      "Body — Nora virus",            "adult fat body",                    "Low",
  "Body",     "Nora-gp2",     "All",      "Body — Nora virus",            "leg muscle motor neuron",           "Bottom",
  "Body",     "DAV-gp1",      "All",      "Body — DAV",                   "indirect flight muscle",            "Top-infected",
  "Body",     "DAV-gp1",      "All",      "Body — DAV",                   "adult hindgut",                     "High",
  "Body",     "DAV-gp1",      "All",      "Body — DAV",                   "scolopidial neuron",                "Low",
  "Body",     "DAV-gp1",      "All",      "Body — DAV",                   "leg muscle motor neuron",           "Bottom",
  "Haltere",  "Nora-gp2",     "All",      "Haltere — Nora virus",         "adult fat body",                    "Top-infected",
  "Haltere",  "Nora-gp2",     "All",      "Haltere — Nora virus",         "adult glial cell",                  "High",
  "Haltere",  "Nora-gp2",     "All",      "Haltere — Nora virus",         "neuron of haltere",                 "Low",
  "Haltere",  "Nora-gp2",     "All",      "Haltere — Nora virus",         "mechanosensory neuron of haltere",  "Bottom",
  "Haltere",  "DAV-gp1",      "All",      "Haltere — DAV",                "adult fat body",                    "Top-infected",
  "Haltere",  "DAV-gp1",      "All",      "Haltere — DAV",                "muscle cell",                       "High",
  "Haltere",  "DAV-gp1",      "All",      "Haltere — DAV",                "hemocyte",                          "Low",
  "Haltere",  "DAV-gp1",      "All",      "Haltere — DAV",                "neuron of haltere",                 "Bottom",
  "Fat body", "DAV-gp1",      "All",      "Fat body — DAV",               "male accessory gland",              "Top-infected",
  "Fat body", "DAV-gp1",      "All",      "Fat body — DAV",               "male germline differentiating cell","High",
  "Fat body", "DAV-gp1",      "All",      "Fat body — DAV",               "adult fat body",                    "Bottom",
  "Fat body", "Newfield-gp1", "All",      "Fat body — Newfield virus",    "male accessory gland",              "Top-infected",
  "Fat body", "Newfield-gp1", "All",      "Fat body — Newfield virus",    "male germline differentiating cell","High",
  "Fat body", "Newfield-gp1", "All",      "Fat body — Newfield virus",    "adult fat body",                    "Bottom",
  "Oenocyte", "DCV-gp1",      "Female",   "Oenocyte (F) — DCV",           "hemocyte",                          "Top-infected",
  "Oenocyte", "DCV-gp1",      "Female",   "Oenocyte (F) — DCV",           "ovary cell",                        "High",
  "Oenocyte", "DCV-gp1",      "Female",   "Oenocyte (F) — DCV",           "adult fat body",                    "Low",
  "Oenocyte", "DCV-gp1",      "Female",   "Oenocyte (F) — DCV",           "adult oenocyte",                    "Bottom",
  "Oenocyte", "Newfield-gp1", "Female",   "Oenocyte (F) — Newfield virus","hemocyte",                          "Top-infected",
  "Oenocyte", "Newfield-gp1", "Female",   "Oenocyte (F) — Newfield virus","epithelial cell",                   "High",
  "Oenocyte", "Newfield-gp1", "Female",   "Oenocyte (F) — Newfield virus","adult fat body",                    "Low",
  "Oenocyte", "Newfield-gp1", "Female",   "Oenocyte (F) — Newfield virus","adult oenocyte",                    "Bottom"
)

sig_plot_df <- sig_targets %>%
  inner_join(tropism_df, by = c("tissue", "virus_gene", "sex_group", "cell_type")) %>%
  mutate(
    condition = factor(condition, levels = conditions),
    tier      = factor(tier, levels = c("Top-infected", "High", "Low", "Bottom")),
    short_ct  = case_when(
      cell_type == "male germline differentiating cell" ~ "male germline diff.",
      cell_type == "mechanosensory neuron of haltere"   ~ "mechanosensory neuron",
      cell_type == "indirect flight muscle"             ~ "indirect flight muscle",
      cell_type == "leg muscle motor neuron"            ~ "leg motor neuron",
      TRUE ~ cell_type
    )
  )

p_sig <- ggplot(sig_plot_df, aes(x = condition, y = fold_mean, group = cell_type, color = tier)) +
  geom_hline(yintercept = 1, linetype = "dashed", color = "gray60", linewidth = 0.4) +
  geom_line(linewidth = 0.9, alpha = 0.85) +
  geom_point(size = 2.4) +
  geom_text_repel(
    data = sig_plot_df %>% filter(condition == "DecontX"),
    aes(label = short_ct),
    xlim = c(4.15, NA), direction = "y", hjust = 0, size = 2.6,
    force = 2.5, box.padding = 0.2,
    segment.size = 0.2, segment.color = "gray60", max.overlaps = 20
  ) +
  scale_color_manual(values = c(
    "Top-infected" = "#C53030",
    "High"         = "#DD6B20",
    "Low"          = "#3182CE",
    "Bottom"       = "#1A365D"
  ), name = "Tropism Tier") +
  scale_x_discrete(expand = expansion(mult = c(0.08, 0.95))) +
  coord_cartesian(clip = "off") +
  facet_wrap(~panel_lbl, scales = "free_y", ncol = 4) +
  labs(
    title    = "B. Signature Tropism Separation (Fold Enrichment Over Tissue Mean) Remains Invariant",
    subtitle = "Top-infected vs low/bottom cell types maintain parallel separation across Standard, Moderate, Stringent, and DecontX",
    x        = NULL,
    y        = "Fold Enrichment (Mean / Shared Mean)"
  ) +
  theme_classic(base_size = 9.5) +
  theme(
    plot.title    = element_text(face = "bold", size = 12),
    plot.subtitle = element_text(size = 9, color = "#4A5568"),
    strip.text    = element_text(face = "bold", size = 9.2),
    axis.text.x   = element_text(face = "bold", size = 8, angle = 20, hjust = 1),
    legend.position = "bottom"
  )

summary_fig <- p_corr / p_sig +
  plot_layout(heights = c(1.1, 1.0)) +
  plot_annotation(
    title = "Viral Tropism Stability Across Filtering Thresholds & DecontX (Body, Haltere, Fat body, Oenocyte)",
    theme = theme(plot.title = element_text(face = "bold", size = 14.5))
  )

ggsave(file.path(base_out, "07_Concordance_Summary_AllTissues.png"),
       summary_fig, width = 16.5, height = 13.5, dpi = 220, bg = "white")
ggsave(file.path(base_out, "07_Concordance_Summary_AllTissues.pdf"),
       summary_fig, width = 16.5, height = 13.5, device = cairo_pdf)

message("Done! All outputs saved to: ", base_out)
