# ==============================================================================
# Export piRNA and RNAi Pathway Cell Counts & Expression to Formatted Excel
# Reproduces: Supplementary Data S6
#             (Supplementary_Data_S6_piRNA_RNAi_cell_counts_and_expression.xlsx)
#
# Required input files (generated out of the box by code/25_piRNA_FCA.R):
#   - results/piRNA_response/Fig5b_all_cells_counts.csv
#   - results/piRNA_response/Fig5b_expr_gt0_downsampled_counts.csv
#     -> Run `Rscript code/25_piRNA_FCA.R` first (uses
#        data/piRNA_RNAi/body_piRNA_RNAi_viral_expression.rds included in this repo).
#   - Note: The final workbook is also included directly in this repository at
#     supplementary_data/Supplementary_Data_S6_piRNA_RNAi_cell_counts_and_expression.xlsx
# ==============================================================================

suppressPackageStartupMessages({
  library(readr)
  library(dplyr)
  library(openxlsx)
})

out_dir <- "results/piRNA_response"

csv_all <- file.path(out_dir, "Fig5b_all_cells_counts.csv")
csv_gt0 <- file.path(out_dir, "Fig5b_expr_gt0_downsampled_counts.csv")
xlsx_out <- file.path(out_dir, "Fig5b_piRNA_RNAi_cell_counts_and_expression.xlsx")

gene_levels <- c("piwi", "armi", "vret", "tj", "Hen1", "AGO3", "AGO1", "aub", "squ", "vas", "Dcr-2", "AGO2")
rnai_genes  <- c("Dcr-2", "AGO2")
cond_levels <- c("Uninfected cells", "Nora virus", "Drosophila A virus", "Both")

add_pathway_and_sort <- function(df) {
  df %>%
    mutate(
      pathway   = ifelse(gene %in% rnai_genes, "RNAi", "piRNA pathway"),
      gene      = factor(gene, levels = gene_levels),
      condition = factor(condition, levels = cond_levels)
    ) %>%
    arrange(gene, condition) %>%
    mutate(
      gene      = as.character(gene),
      condition = as.character(condition)
    )
}

df_all_raw <- read_csv(csv_all, show_col_types = FALSE) %>% add_pathway_and_sort()
df_gt0_raw <- read_csv(csv_gt0, show_col_types = FALSE) %>% add_pathway_and_sort()

df_all_tbl <- df_all_raw %>%
  transmute(
    Pathway                          = pathway,
    Gene                             = gene,
    Condition                        = condition,
    `Total cells (n_total_cells)`    = as.integer(n_total_cells),
    `Expressing cells (expr > 0)`    = as.integer(n_expressing),
    `% expressing`                   = round(100 * n_expressing / n_total_cells, 2),
    `Mean normalized expr (p_all)`   = mean_expr,
    `SD normalized expr`             = sd_expr,
    `SEM`                            = sem,
    `95% CI (+/-)`                   = ci95
  )

df_gt0_tbl <- df_gt0_raw %>%
  transmute(
    Pathway                          = pathway,
    Gene                             = gene,
    Condition                        = condition,
    `Downsampled pool (n_group)`     = as.integer(n_group),
    `Cells used (expr > 0, n_used)`  = as.integer(n_used),
    `% expressing (downsampled)`     = round(100 * n_used / n_group, 2),
    `Mean normalized expr (p_gt0)`   = mean_expr,
    `SD normalized expr`             = sd_expr,
    `SEM`                            = sem,
    `95% CI (+/-)`                   = ci95
  )

df_comp_tbl <- df_all_raw %>%
  select(
    Pathway = pathway, Gene = gene, Condition = condition,
    p_all_total_cells = n_total_cells,
    p_all_expressing  = n_expressing,
    p_all_pct_expr    = pct_expressing,
    p_all_mean_expr   = mean_expr,
    p_all_sem         = sem
  ) %>%
  left_join(
    df_gt0_raw %>%
      transmute(
        Gene = gene, Condition = condition,
        p_gt0_pool      = n_group,
        p_gt0_used      = n_used,
        p_gt0_pct_expr  = round(100 * n_used / n_group, 2),
        p_gt0_mean_expr = mean_expr,
        p_gt0_sem       = sem
      ),
    by = c("Gene", "Condition")
  ) %>%
  mutate(
    p_all_total_cells = as.integer(p_all_total_cells),
    p_all_expressing  = as.integer(p_all_expressing),
    p_all_pct_expr    = round(100 * p_all_expressing / p_all_total_cells, 2),
    p_gt0_pool        = as.integer(p_gt0_pool),
    p_gt0_used        = as.integer(p_gt0_used)
  )

names(df_comp_tbl) <- c(
  "Pathway", "Gene", "Condition",
  "Total cells (p_all)", "Expressing >0 (p_all)", "% expressing (p_all)", "Mean expr (p_all)", "SEM (p_all)",
  "Downsampled pool (p_gt0)", "Cells used >0 (p_gt0)", "% expressing (p_gt0)", "Mean expr (p_gt0)", "SEM (p_gt0)"
)

# ------------------------------------------------------------------------------
# Workbook styling helpers
# ------------------------------------------------------------------------------
wb <- createWorkbook()
modifyBaseFont(wb, fontSize = 10, fontName = "Calibri")

style_title <- createStyle(
  fontSize = 12, textDecoration = "bold", fontColour = "#FFFFFF",
  fgFill = "#1F4E78", halign = "left", valign = "center"
)
style_info <- createStyle(
  fontSize = 9.5, fontColour = "#1A1A1A", fgFill = "#EEF4FA",
  wrapText = TRUE, halign = "left", valign = "center",
  border = "TopBottomLeftRight", borderColour = "#B8CCE4"
)
style_super_left <- createStyle(
  fontSize = 10, textDecoration = "bold", fontColour = "#FFFFFF",
  fgFill = "#2F5597", halign = "center", valign = "center",
  border = "TopBottomLeftRight", borderColour = "#FFFFFF"
)
style_super_all <- createStyle(
  fontSize = 10, textDecoration = "bold", fontColour = "#FFFFFF",
  fgFill = "#3B6E8C", halign = "center", valign = "center",
  border = "TopBottomLeftRight", borderColour = "#FFFFFF"
)
style_super_gt0 <- createStyle(
  fontSize = 10, textDecoration = "bold", fontColour = "#FFFFFF",
  fgFill = "#2E6F40", halign = "center", valign = "center",
  border = "TopBottomLeftRight", borderColour = "#FFFFFF"
)
style_col_hdr <- createStyle(
  fontSize = 10, textDecoration = "bold", fontColour = "#FFFFFF",
  fgFill = "#2F5597", halign = "center", valign = "center",
  wrapText = TRUE, border = "TopBottomLeftRight", borderColour = "#FFFFFF"
)
style_txt_even  <- createStyle(fgFill = "#FFFFFF", halign = "left",  valign = "center", border = "TopBottomLeftRight", borderColour = "#E2E8F0")
style_txt_odd   <- createStyle(fgFill = "#F7FAFC", halign = "left",  valign = "center", border = "TopBottomLeftRight", borderColour = "#E2E8F0")
style_int_even  <- createStyle(fgFill = "#FFFFFF", halign = "right", valign = "center", numFmt = "#,##0", border = "TopBottomLeftRight", borderColour = "#E2E8F0")
style_int_odd   <- createStyle(fgFill = "#F7FAFC", halign = "right", valign = "center", numFmt = "#,##0", border = "TopBottomLeftRight", borderColour = "#E2E8F0")
style_pct_even  <- createStyle(fgFill = "#FFFFFF", halign = "right", valign = "center", numFmt = "0.00",  border = "TopBottomLeftRight", borderColour = "#E2E8F0")
style_pct_odd   <- createStyle(fgFill = "#F7FAFC", halign = "right", valign = "center", numFmt = "0.00",  border = "TopBottomLeftRight", borderColour = "#E2E8F0")
style_num_even  <- createStyle(fgFill = "#FFFFFF", halign = "right", valign = "center", numFmt = "0.0000", border = "TopBottomLeftRight", borderColour = "#E2E8F0")
style_num_odd   <- createStyle(fgFill = "#F7FAFC", halign = "right", valign = "center", numFmt = "0.0000", border = "TopBottomLeftRight", borderColour = "#E2E8F0")

write_long_sheet <- function(wb, sheet_name, title_txt, filter_txt, metric_txt, df, header_fill = "#2F5597") {
  addWorksheet(wb, sheet_name)
  ncols <- ncol(df)
  nrows <- nrow(df)

  # Explanatory header rows 1-3
  writeData(wb, sheet_name, title_txt,  startCol = 1, startRow = 1, colNames = FALSE)
  writeData(wb, sheet_name, filter_txt, startCol = 1, startRow = 2, colNames = FALSE)
  writeData(wb, sheet_name, metric_txt, startCol = 1, startRow = 3, colNames = FALSE)
  for (r in 1:3) mergeCells(wb, sheet_name, cols = 1:ncols, rows = r)

  hdr_style <- createStyle(
    fontSize = 12, textDecoration = "bold", fontColour = "#FFFFFF",
    fgFill = header_fill, halign = "left", valign = "center"
  )
  col_style <- createStyle(
    fontSize = 10, textDecoration = "bold", fontColour = "#FFFFFF",
    fgFill = header_fill, halign = "center", valign = "center",
    wrapText = TRUE, border = "TopBottomLeftRight", borderColour = "#FFFFFF"
  )

  addStyle(wb, sheet_name, hdr_style,  rows = 1, cols = 1:ncols, gridExpand = TRUE)
  addStyle(wb, sheet_name, style_info, rows = 2:3, cols = 1:ncols, gridExpand = TRUE)
  setRowHeights(wb, sheet_name, rows = 1:4, heights = c(26, 42, 42, 8))

  # Table header at row 5, data starting row 6
  writeData(wb, sheet_name, df, startCol = 1, startRow = 5, colNames = TRUE)
  addStyle(wb, sheet_name, col_style, rows = 5, cols = 1:ncols, gridExpand = TRUE)
  setRowHeights(wb, sheet_name, rows = 5, heights = 28)

  # Zebra shading grouped by Gene (4 rows per gene)
  gene_idx <- match(df$Gene, unique(df$Gene))
  for (i in seq_len(nrows)) {
    r <- 5 + i
    is_odd <- (gene_idx[i] %% 2) == 1
    addStyle(wb, sheet_name, if (is_odd) style_txt_odd else style_txt_even, rows = r, cols = 1:3, gridExpand = TRUE)
    addStyle(wb, sheet_name, if (is_odd) style_int_odd else style_int_even, rows = r, cols = 4:5, gridExpand = TRUE)
    addStyle(wb, sheet_name, if (is_odd) style_pct_odd else style_pct_even, rows = r, cols = 6,   gridExpand = TRUE)
    addStyle(wb, sheet_name, if (is_odd) style_num_odd else style_num_even, rows = r, cols = 7:10, gridExpand = TRUE)
  }

  freezePane(wb, sheet_name, firstActiveRow = 6, firstActiveCol = 4)
  addFilter(wb, sheet_name, row = 5, cols = 1:ncols)
  setColWidths(wb, sheet_name, cols = 1:ncols, widths = c(15, 10, 21, 18, 18, 15, 18, 14, 12, 13))
}

# Sheet 1: p_all
write_long_sheet(
  wb,
  sheet_name = "p_all (All cells)",
  title_txt  = "piRNA and RNAi Pathway Gene Cell Counts & Expression — p_all (All Cells, Zeros Included)",
  filter_txt = paste0(
    "FILTER (p_all): All 127,793 QC-filtered cells in all_samples_subfamily.RData (Uninfected = 62,368; ",
    "Nora virus = 31,324; Drosophila A virus = 14,915; Both = 19,186). No downsampling and NO expression ",
    "cutoff (expr >= 0; non-expressing zero cells are INCLUDED)."
  ),
  metric_txt = paste0(
    "DEFINITIONS: Infection groups from Seurat LogNormalized counts (layer = 'data'): Nora-gp2 & DAV-gp1 (> 0 vs == 0). ",
    "Pathways: piRNA (10 genes: piwi..vas), RNAi (2 genes: Dcr-2, AGO2). Mean/SD/SEM/95% CI are calculated across ",
    "ALL Total cells in each group; Expressing cells (expr > 0) are the counts printed above error bars in p_all."
  ),
  df = df_all_tbl,
  header_fill = "#1F4E78"
)

# Sheet 2: p_gt0
write_long_sheet(
  wb,
  sheet_name = "p_gt0 (Downsampled expr>0)",
  title_txt  = "piRNA and RNAi Pathway Gene Cell Counts & Expression — p_gt0 (Downsampled & expr > 0 Only)",
  filter_txt = paste0(
    "FILTER (p_gt0): Each infection group was first randomly downsampled without replacement to the smallest ",
    "group size (n_group = 14,915 cells/condition; total 59,660 cells; set.seed(123)), and then filtered ",
    "strictly to expressing cells only (LogNormalized expr > 0; zero-count cells EXCLUDED)."
  ),
  metric_txt = paste0(
    "DEFINITIONS: Downsampled pool (n_group) = 14,915 cells per condition. Cells used (expr > 0, n_used) = ",
    "positive cells remaining after the expr > 0 filter (numbers printed above error bars in p_gt0). ",
    "Mean/SD/SEM/95% CI are conditional means computed ONLY across those n_used expressing cells."
  ),
  df = df_gt0_tbl,
  header_fill = "#2E6F40"
)

# Sheet 3: Side-by-side comparison
comp_sheet <- "Side_by_Side_Comparison"
addWorksheet(wb, comp_sheet)
ncols_c <- ncol(df_comp_tbl)
nrows_c <- nrow(df_comp_tbl)

writeData(wb, comp_sheet, "piRNA and RNAi Pathway Comparison — p_all (All Cells, Zeros Included) vs p_gt0 (Downsampled n = 14,915/group, expr > 0 Only)", startCol = 1, startRow = 1, colNames = FALSE)
writeData(wb, comp_sheet, paste0(
  "FILTER COMPARISON: Left block (p_all) uses all 127,793 cells with zeros included (mean reflects overall population abundance & detection fraction). ",
  "Right block (p_gt0) equalizes each condition to n = 14,915 cells (seed = 123) and excludes zeros (expr > 0 only; mean reflects conditional expression per positive cell)."
), startCol = 1, startRow = 2, colNames = FALSE)
mergeCells(wb, comp_sheet, cols = 1:ncols_c, rows = 1)
mergeCells(wb, comp_sheet, cols = 1:ncols_c, rows = 2)
addStyle(wb, comp_sheet, style_title, rows = 1, cols = 1:ncols_c, gridExpand = TRUE)
addStyle(wb, comp_sheet, style_info,  rows = 2, cols = 1:ncols_c, gridExpand = TRUE)
setRowHeights(wb, comp_sheet, rows = 1:3, heights = c(26, 42, 8))

# Row 4 super-headers
writeData(wb, comp_sheet, "Gene & Infection Group",                   startCol = 1, startRow = 4, colNames = FALSE)
writeData(wb, comp_sheet, "p_all: All cells (zeros included)",        startCol = 4, startRow = 4, colNames = FALSE)
writeData(wb, comp_sheet, "p_gt0: Downsampled (14,915) & expr > 0",   startCol = 9, startRow = 4, colNames = FALSE)
mergeCells(wb, comp_sheet, cols = 1:3,  rows = 4)
mergeCells(wb, comp_sheet, cols = 4:8,  rows = 4)
mergeCells(wb, comp_sheet, cols = 9:13, rows = 4)
addStyle(wb, comp_sheet, style_super_left, rows = 4, cols = 1:3,  gridExpand = TRUE)
addStyle(wb, comp_sheet, style_super_all,  rows = 4, cols = 4:8,  gridExpand = TRUE)
addStyle(wb, comp_sheet, style_super_gt0,  rows = 4, cols = 9:13, gridExpand = TRUE)
setRowHeights(wb, comp_sheet, rows = 4, heights = 22)

# Row 5 column headers + data at Row 6
writeData(wb, comp_sheet, df_comp_tbl, startCol = 1, startRow = 5, colNames = TRUE)
addStyle(wb, comp_sheet, style_super_left, rows = 5, cols = 1:3,  gridExpand = TRUE)
addStyle(wb, comp_sheet, style_super_all,  rows = 5, cols = 4:8,  gridExpand = TRUE)
addStyle(wb, comp_sheet, style_super_gt0,  rows = 5, cols = 9:13, gridExpand = TRUE)
setRowHeights(wb, comp_sheet, rows = 5, heights = 26)

gene_idx_c <- match(df_comp_tbl$Gene, unique(df_comp_tbl$Gene))
for (i in seq_len(nrows_c)) {
  r <- 5 + i
  is_odd <- (gene_idx_c[i] %% 2) == 1
  addStyle(wb, comp_sheet, if (is_odd) style_txt_odd else style_txt_even, rows = r, cols = 1:3,       gridExpand = TRUE)
  addStyle(wb, comp_sheet, if (is_odd) style_int_odd else style_int_even, rows = r, cols = c(4,5,9,10), gridExpand = TRUE)
  addStyle(wb, comp_sheet, if (is_odd) style_pct_odd else style_pct_even, rows = r, cols = c(6,11),   gridExpand = TRUE)
  addStyle(wb, comp_sheet, if (is_odd) style_num_odd else style_num_even, rows = r, cols = c(7,8,12,13), gridExpand = TRUE)
}

freezePane(wb, comp_sheet, firstActiveRow = 6, firstActiveCol = 4)
addFilter(wb, comp_sheet, row = 5, cols = 1:ncols_c)
setColWidths(wb, comp_sheet, cols = 1:ncols_c, widths = c(14, 9, 20, 12, 16, 12, 12, 10, 14, 16, 14, 12, 10))

saveWorkbook(wb, xlsx_out, overwrite = TRUE)
cat("Saved Excel workbook:", xlsx_out, "\n")
