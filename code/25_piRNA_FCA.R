# ==============================================================================
# piRNA and RNAi Pathway Gene Expression Across Viral Infection Groups
# Reproduces: Fig. 5c (whole-body downsampled piRNA/RNAi expression across
#             Uninfected, Nora virus, Drosophila A virus, and co-infected cells),
#             and the summary CSVs exported to Supplementary Data S6 by
#             code/37_export_piRNA_RNAi_table.R.
#
# Required input files:
#   - Whole body (Fig. 5c & Supp. Data S6 — runs out of the box from this repo):
#       data/piRNA_RNAi/body_piRNA_RNAi_viral_expression.rds
#       (compact 18-gene x 127,793-cell normalized expression matrix extracted
#        from the Harmony-integrated whole-body Seurat object)
#   - Dissected tissues (Fig. S27: antenna, Malpighian tubule, proboscis):
#       Run code/1_antenna.R, code/10_malpighiantubule.R, and code/13_proboscis.R
#       on the SoloTE count matrices archived on Zenodo
#       (https://zenodo.org/records/21018118) to build full per-tissue Seurat
#       objects containing host piRNA/RNAi genes, and pass that object below.
# ==============================================================================

suppressPackageStartupMessages({
  library(tidyverse)
  library(Matrix)
})

data_file <- "data/piRNA_RNAi/body_piRNA_RNAi_viral_expression.rds"
pi_obj    <- readRDS(data_file)
expr_mat  <- pi_obj$expression
barcodes  <- colnames(expr_mat)

##### Build infection metadata (using exact barcodes)
nv_vec  <- as.numeric(expr_mat["Nora-gp2", ])
dav_vec <- as.numeric(expr_mat["DAV-gp1",  ])

nv_flag  <- factor(as.numeric(nv_vec > 0))
dav_flag <- factor(as.numeric(dav_vec > 0))

# --- 1) Build infection groups ---
cells_uninfected <- barcodes[!is.na(nv_flag) & !is.na(dav_flag) & nv_flag == "0" & dav_flag == "0"]
cells_NV_only    <- barcodes[!is.na(nv_flag) & !is.na(dav_flag) & nv_flag == "1" & dav_flag == "0"]
cells_DAV_only   <- barcodes[!is.na(nv_flag) & !is.na(dav_flag) & nv_flag == "0" & dav_flag == "1"]
cells_both       <- barcodes[!is.na(nv_flag) & !is.na(dav_flag) & nv_flag == "1" & dav_flag == "1"]

grp <- rep(NA_character_, length(barcodes))
names(grp) <- barcodes
grp[cells_uninfected] <- "Uninfected cells"
grp[cells_NV_only]    <- "Nora virus"
grp[cells_DAV_only]   <- "Drosophila A virus"
grp[cells_both]       <- "Both"

cond_levels <- c("Uninfected cells", "Nora virus", "Drosophila A virus", "Both")
cond_vec <- factor(grp, levels = cond_levels)

# --- 2) Downsample equally across all four groups (original approach) ---
n_each <- min(length(cells_uninfected), length(cells_NV_only),
              length(cells_DAV_only), length(cells_both))
if (n_each == 0) stop("At least one group has zero cells; cannot downsample equally.")

set.seed(123)
cells_keep <- c(
  sample(cells_uninfected, n_each),
  sample(cells_NV_only,    n_each),
  sample(cells_DAV_only,   n_each),
  sample(cells_both,       n_each)
)

genes <- c("piwi","armi","vret","tj","Hen1","AGO3","AGO1","aub","squ","vas","Dcr-2","AGO2")

# Fetch normalized expression for ALL cells (127,793) and tag downsampled subset
expr_all <- as.data.frame(t(as.matrix(expr_mat[genes, , drop = FALSE]))) %>%
  as_tibble(rownames = "barcode") %>%
  mutate(
    condition = cond_vec[barcode],
    in_ds     = barcode %in% cells_keep
  )

long_all <- expr_all %>%
  pivot_longer(cols = all_of(genes), names_to = "gene", values_to = "expr") %>%
  mutate(
    gene      = factor(gene, levels = genes),
    condition = factor(condition, levels = cond_levels)
  )

out_dir <- "results/piRNA_response"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

cond_colors <- c(
  "Uninfected cells"   = "#999999",
  "Nora virus"         = "blue",
  "Drosophila A virus" = "red",
  "Both"               = "black"
)

xints     <- setdiff(seq(1.5, length(genes) - 0.5, by = 1), 10.5)
dodge_pos <- position_dodge(width = 0.65)

# ==============================================================================
# PLOT 1: Original plot (expr > 0, downsampled n = 14,915/group) + cell numbers
# ==============================================================================
plot_gt0 <- long_all %>%
  filter(in_ds, !is.na(expr), expr > 0) %>%
  group_by(condition, gene) %>%
  summarise(
    n_group   = n_each,
    n_used    = n(),
    mean_expr = mean(expr),
    sd_expr   = sd(expr),
    sem       = sd_expr / sqrt(pmax(n_used, 1)),
    ci95      = qt(0.975, df = pmax(n_used - 1, 1)) * sem,
    .groups   = "drop"
  ) %>%
  mutate(
    label_y = mean_expr + sem + 0.048,
    n_label = scales::comma(n_used)
  )

write_csv(plot_gt0, file.path(out_dir, "Fig5b_expr_gt0_downsampled_counts.csv"))

p_gt0 <- ggplot(plot_gt0, aes(x = gene, y = mean_expr, color = condition)) +
  geom_vline(xintercept = xints, color = "black", linewidth = 0.5) +
  geom_vline(xintercept = 10.5,  color = "black", linewidth = 0.9, linetype = "dashed") +
  geom_point(position = dodge_pos, size = 1.8) +
  geom_errorbar(
    aes(ymin = mean_expr - sem, ymax = mean_expr + sem),
    width = 0.45, position = dodge_pos, linewidth = 0.6
  ) +
  geom_text(
    aes(y = label_y, label = n_label),
    position = dodge_pos, angle = 90, hjust = 0, vjust = 0.5,
    size = 2.8, show.legend = FALSE
  ) +
  annotate("label", x = 5.5,  y = 2.81, label = "piRNA pathway", fontface = "bold", size = 4.6, fill = "white", label.size = NA) +
  annotate("label", x = 11.5, y = 2.81, label = "RNAi",          fontface = "bold", size = 4.6, fill = "white", label.size = NA) +
  scale_color_manual(values = cond_colors) +
  scale_y_continuous(limits = c(1.36, 2.88), breaks = seq(1.5, 2.75, by = 0.25)) +
  labs(x = "", y = "Mean normalized counts", color = "condition") +
  theme_bw() +
  theme(
    text         = element_text(size = 18),
    axis.text.x  = element_text(angle = 90, hjust = 1, vjust = 0.5),
    panel.border = element_rect(color = "black", fill = NA, linewidth = 1)
  )

ggsave(file.path(out_dir, "Fig5b_expr_gt0_downsampled.png"), p_gt0,
       width = 12.5, height = 6.2, dpi = 300, bg = "white")
ggsave(file.path(out_dir, "Fig5b_expr_gt0_downsampled.pdf"), p_gt0,
       width = 12.5, height = 6.2, bg = "white")

# ==============================================================================
# PLOT 2: Same original style with all cells (zeros included, n = 127,793) + cell numbers
# ==============================================================================
plot_all <- long_all %>%
  filter(!is.na(expr)) %>%
  group_by(condition, gene) %>%
  summarise(
    n_total_cells  = n(),
    n_expressing   = sum(expr > 0),
    pct_expressing = round(100 * mean(expr > 0), 2),
    mean_expr      = mean(expr),
    sd_expr        = sd(expr),
    sem            = sd_expr / sqrt(n_total_cells),
    ci95           = qt(0.975, df = n_total_cells - 1) * sem,
    .groups        = "drop"
  ) %>%
  mutate(
    label_y = (mean_expr + ci95) * 1.24,
    n_label = scales::comma(n_expressing)
  )

write_csv(plot_all, file.path(out_dir, "Fig5b_all_cells_counts.csv"))

p_all <- ggplot(plot_all, aes(x = gene, y = mean_expr, color = condition)) +
  geom_vline(xintercept = xints, color = "black", linewidth = 0.5) +
  geom_vline(xintercept = 10.5,  color = "black", linewidth = 0.9, linetype = "dashed") +
  geom_point(position = dodge_pos, size = 1.8) +
  geom_errorbar(
    aes(ymin = pmax(mean_expr - ci95, 1e-4), ymax = mean_expr + ci95),
    width = 0.45, position = dodge_pos, linewidth = 0.6
  ) +
  geom_text(
    aes(y = label_y, label = n_label),
    position = dodge_pos, angle = 90, hjust = 0, vjust = 0.5,
    size = 2.8, show.legend = FALSE
  ) +
  annotate("label", x = 5.5,  y = 4.2, label = "piRNA pathway", fontface = "bold", size = 4.6, fill = "white", label.size = NA) +
  annotate("label", x = 11.5, y = 4.2, label = "RNAi",          fontface = "bold", size = 4.6, fill = "white", label.size = NA) +
  scale_y_log10(
    limits = c(0.0045, 5.2),
    breaks = c(0.005, 0.01, 0.025, 0.05, 0.1, 0.25, 0.5, 1.0, 2.0),
    labels = scales::label_number(accuracy = 0.001, drop0trailing = TRUE)
  ) +
  scale_color_manual(values = cond_colors) +
  labs(x = "", y = "Mean normalized counts", color = "condition") +
  theme_bw() +
  theme(
    text         = element_text(size = 18),
    axis.text.x  = element_text(angle = 90, hjust = 1, vjust = 0.5),
    panel.border = element_rect(color = "black", fill = NA, linewidth = 1)
  )

ggsave(file.path(out_dir, "Fig5b_all_cells.png"), p_all,
       width = 12.5, height = 6.2, dpi = 300, bg = "white")
ggsave(file.path(out_dir, "Fig5b_all_cells.pdf"), p_all,
       width = 12.5, height = 6.2, bg = "white")

source("code/37_export_piRNA_RNAi_table.R")

cat("Done! Clean single-panel plots and Excel workbook written to:\n", out_dir, "\n")
