# ==============================================================================
# Extract Raw Viral UMI Counts per (Tissue, Sex, Cell Type, Virus / ORF)
# Reproduces: Supplementary Data S4
#             (Supplementary_Data_S4_celltype_viral_UMI_counts.xlsx)
#
# Matches exact cell barcodes from Standard-QC UMAP .rds objects to the raw
# per-sample SoloTE filtered UMI count matrices across all 16 tissues.
#
# Required input files & download sources:
#   1. Standard-QC tissue UMAP .rds objects & mean CPM file (included in this repo):
#        data/tissue_umap_rds/<tissue>_standard.rds
#        data/tissue_umap_rds/tissue_mean_cpm.rds
#   2. Per-sample SoloTE filtered UMI count matrices placed under:
#        solote_data/<tissue>/SoloTE_*/..._subfamilytes_MATRIX/filtered/
#        (matrix.mtx, features.tsv, barcodes.tsv)
#      -> Download directly from Zenodo: https://zenodo.org/records/21018118
#         and extract the 16 tissue SoloTE folders into solote_data/.
#   - Note: The final workbook is also included directly in this repository at
#     supplementary_data/Supplementary_Data_S4_celltype_viral_UMI_counts.xlsx
#
# Outputs in results/celltype_viral_UMIs/:
#   1. CellType_Viral_UMI_Counts_4Viruses.csv     (per Tissue x Sex x Cell Type x 4 Viruses)
#   2. CellType_Viral_UMI_Counts_AllORFs.csv     (per Tissue x Sex x Cell Type x individual viral ORF)
#   3. CellType_Viral_UMI_Counts_Tables.xlsx     (multi-sheet Excel workbook)
#   4. Fig_CellType_Viral_UMI_Support.png/.pdf   (raw viral UMIs vs Seurat/CPM across top infected cell types)
# ==============================================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(scales)
})

source_root <- "data/tissue_umap_rds"
shiny_rds   <- file.path(source_root, "tissue_mean_cpm.rds")
out_dir     <- "results/celltype_viral_UMIs"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

tissues <- c("antenna","body","bodywall","fatbody","gut","haltere","head","heart",
             "leg","malpighiantubule","oenocytes","ovary","proboscis","testis","trachea","wing")
folders <- setNames(c("Antenna","Body","Bodywall","Fatbody","Gut","Haltere","Head","Heart",
                      "Leg","Malpighiantubule","Oenocyte","Ovary","Proboscis","Testis","Trachea","Wing"), tissues)
tissue_names <- setNames(c("Antenna","Body","Bodywall","Fatbody","Gut","Haltere","Head","Heart",
                           "Leg","Malpighian tubule","Oenocyte","Ovary","Proboscis","Testis","Trachea","Wing"), tissues)
stems <- setNames(tolower(unname(folders)), tissues)

# Exact SoloTE replicate directories with barcode prefixes matching test_shinyapp RDS
rep_specs <- list(
  antenna = list(
    list(prefix = "F_1_", dir = "solote_data/antenna/SoloTE_antenna_female_sample1/antenna_SoloTE_output/antenna_subfamilytes_MATRIX/filtered"),
    list(prefix = "F_2_", dir = "solote_data/antenna/SoloTE_antenna_female_sample2/antenna_SoloTE_output/antenna_subfamilytes_MATRIX/filtered"),
    list(prefix = "M_1_", dir = "solote_data/antenna/SoloTE_antenna_male_sample1/antenna_SoloTE_output/antenna_subfamilytes_MATRIX/filtered"),
    list(prefix = "M_2_", dir = "solote_data/antenna/SoloTE_antenna_male_sample2/antenna_SoloTE_output/antenna_subfamilytes_MATRIX/filtered")
  ),
  body = c(
    lapply(1:6, function(i) list(prefix = sprintf("F_%d_", i), dir = sprintf("solote_data/body/SoloTE_body_female_sample%d/body_female_sample%d_SoloTE_output/body_female_sample%d_subfamilytes_MATRIX/filtered", i, i, i))),
    lapply(1:6, function(i) list(prefix = sprintf("M_%d_", i), dir = sprintf("solote_data/body/SoloTE_body_male_sample%d/body_male_sample%d_SoloTE_output/body_male_sample%d_subfamilytes_MATRIX/filtered", i, i, i)))
  ),
  bodywall = list(
    list(prefix = "F_1_", dir = "solote_data/bodywall/SoloTE_Bodywall_female_sample1/bodywall_SoloTE_output/bodywall_subfamilytes_MATRIX/filtered"),
    list(prefix = "M_1_", dir = "solote_data/bodywall/SoloTE_Bodywall_male_sample1/bodywall_SoloTE_output/bodywall_subfamilytes_MATRIX/filtered")
  ),
  fatbody = list(
    list(prefix = "F_1_", dir = "solote_data/fatbody/SoloTE_fatbody_female_sample1_HPC/fatbody_SoloTE_output/fatbody_subfamilytes_MATRIX/filtered"),
    list(prefix = "M_1_", dir = "solote_data/fatbody/SoloTE_fatbody_male_sample1_HPC/fatbody_SoloTE_output/fatbody_subfamilytes_MATRIX/filtered")
  ),
  gut = list(
    list(prefix = "F_1_", sex = "Female", dir = "solote_data/gut/SoloTE_gut_female_sample1/gut_SoloTE_output/gut_subfamilytes_MATRIX/filtered"),
    list(prefix = "M_1_", sex = "Male",   dir = "solote_data/gut/SoloTE_gut_male_sample1/gut_SoloTE_output/gut_subfamilytes_MATRIX/filtered")
  ),
  haltere = list(
    list(prefix = "F_1_", dir = "solote_data/haltere/SoloTE_haltere_female_HPC/haltere_SoloTE_output/haltere_subfamilytes_MATRIX/filtered"),
    list(prefix = "M_1_", dir = "solote_data/haltere/SoloTE_haltere_male_HPC/haltere_SoloTE_output/haltere_subfamilytes_MATRIX/filtered")
  ),
  head = list(
    list(prefix = "F_1_", dir = "solote_data/head/SoloTE_Head_female_sample1/head_SoloTE_output/head_subfamilytes_MATRIX"),
    list(prefix = "F_2_", dir = "solote_data/head/SoloTE_Head_female_sample3/head_SoloTE_output/head_subfamilytes_MATRIX"),
    list(prefix = "M_1_", dir = "solote_data/head/SoloTE_Head_male_sample1/head_SoloTE_output/head_subfamilytes_MATRIX"),
    list(prefix = "M_2_", dir = "solote_data/head/SoloTE_Head_male_sample3/head_SoloTE_output/head_subfamilytes_MATRIX")
  ),
  heart = list(
    list(prefix = "F_1_", dir = "solote_data/heart/SoloTE_heart_female_HPC/heart_SoloTE_output/heart_subfamilytes_MATRIX/filtered"),
    list(prefix = "M_1_", dir = "solote_data/heart/SoloTE_heart_male_HPC/heart_SoloTE_output/heart_subfamilytes_MATRIX/filtered")
  ),
  leg = list(
    list(prefix = "F_1_", dir = "solote_data/leg/SoloTE_leg_female_HPC/leg_SoloTE_output/leg_subfamilytes_MATRIX/filtered"),
    list(prefix = "M_1_", dir = "solote_data/leg/SoloTE_leg_male_HPC/leg_SoloTE_output/leg_subfamilytes_MATRIX/filtered")
  ),
  malpighiantubule = list(
    list(prefix = "F_1_", dir = "solote_data/malpighiantubule/SoloTE_malpighian_tubule_female_sample1_HPC/malphi_SoloTE_output/malphi_subfamilytes_MATRIX/filtered"),
    list(prefix = "M_1_", dir = "solote_data/malpighiantubule/SoloTE_malpighian_tubule_male_sample1_HPC/malphi_SoloTE_output/malphi_subfamilytes_MATRIX/filtered")
  ),
  oenocytes = list(
    list(prefix = "F_1_", dir = "solote_data/oenocyte/SoloTE_oenocyte_female_HPC/oenocyte_SoloTE_output/oenocyte_subfamilytes_MATRIX/filtered"),
    list(prefix = "M_1_", dir = "solote_data/oenocyte/SoloTE_oenocyte_male_HPC/oenocyte_SoloTE_output/oenocyte_subfamilytes_MATRIX/filtered")
  ),
  ovary = list(
    list(prefix = "", dir = "solote_data/ovary/SoloTE_ovary_all_nuclei_HPC/ovary_SoloTE_output/ovary_subfamilytes_MATRIX/filtered")
  ),
  proboscis = list(
    list(prefix = "F_1_", dir = "solote_data/proboscis/SoloTE_proboscis_female_sample1_HPC/proboscis_SoloTE_output/proboscis_subfamilytes_MATRIX/filtered"),
    list(prefix = "F_2_", dir = "solote_data/proboscis/SoloTE_proboscis_female_sample2_HPC/proboscis_SoloTE_output/proboscis_subfamilytes_MATRIX/filtered"),
    list(prefix = "M_1_", dir = "solote_data/proboscis/SoloTE_proboscis_male_sample1_HPC/proboscis_SoloTE_output/proboscis_subfamilytes_MATRIX/filtered"),
    list(prefix = "M_2_", dir = "solote_data/proboscis/SoloTE_proboscis_male_sample2_HPC/proboscis_SoloTE_output/proboscis_subfamilytes_MATRIX/filtered")
  ),
  testis = list(
    list(prefix = "M_1_", dir = "solote_data/testis/SoloTE_testis_adult_1dWT_sample1_HPC/testes_SoloTE_output/testes_subfamilytes_MATRIX"),
    list(prefix = "M_2_", dir = "solote_data/testis/SoloTE_testis_adult_1dWT_sample3_HPC/testes_SoloTE_output/testes_subfamilytes_MATRIX")
  ),
  trachea = list(
    list(prefix = "F_1_", dir = "solote_data/trachea/SoloTE_trachea_female_HPC/oenocyte_SoloTE_output/oenocyte_subfamilytes_MATRIX/filtered"),
    list(prefix = "M_1_", dir = "solote_data/trachea/SoloTE_trachea_male_HPC/trachea_SoloTE_output/trachea_subfamilytes_MATRIX/filtered")
  ),
  wing = list(
    list(prefix = "F_1_", dir = "solote_data/wing/SoloTE_wing_female_HPC/oenocyte_SoloTE_output/oenocyte_subfamilytes_MATRIX/filtered"),
    list(prefix = "M_1_", dir = "solote_data/wing/SoloTE_wing_male_HPC/trachea_SoloTE_output/trachea_subfamilytes_MATRIX/filtered")
  )
)

all_viral_orfs <- c(
  "DAV-gp1", "DAV-gp2",
  "Nora-gp1", "Nora-gp2", "Nora-gp3", "Nora-gp4",
  "DCV-gp1", "DCV-gp2",
  "Newfield-gp1", "Newfield-gp2"
)

orf_to_virus <- c(
  "DAV-gp1"      = "Drosophila A Virus",
  "DAV-gp2"      = "Drosophila A Virus",
  "Nora-gp1"     = "Nora Virus",
  "Nora-gp2"     = "Nora Virus",
  "Nora-gp3"     = "Nora Virus",
  "Nora-gp4"     = "Nora Virus",
  "DCV-gp1"      = "Drosophila C Virus",
  "DCV-gp2"      = "Drosophila C Virus",
  "Newfield-gp1" = "Newfield Virus",
  "Newfield-gp2" = "Newfield Virus"
)

rep_orfs <- c(
  "Drosophila A Virus" = "DAV-gp1",
  "Nora Virus"         = "Nora-gp2",
  "Drosophila C Virus" = "DCV-gp1",
  "Newfield Virus"     = "Newfield-gp1"
)

read_app_rds <- function(path) {
  obj <- readRDS(path)
  if (inherits(obj, "Seurat")) {
    expr <- GetAssayData(obj, assay = "RNA", layer = "data")
    md   <- obj[[]][colnames(expr), , drop = FALSE]
    lbl  <- if ("cluster_sctype" %in% names(md)) "cluster_sctype" else "sctype_classification"
    meta <- data.frame(
      barcode   = colnames(expr),
      cell_type = as.character(md[[lbl]]),
      sex       = as.character(md$type),
      stringsAsFactors = FALSE
    )
  } else {
    expr <- obj$expression
    md   <- obj$plot_data
    ids  <- colnames(expr)
    if (!is.null(ids) && all(ids %in% rownames(md))) md <- md[ids, , drop = FALSE]
    meta <- data.frame(
      barcode   = if (is.null(ids)) NA_character_ else ids,
      cell_type = as.character(md$cell_type),
      sex       = as.character(md$sample_type),
      stringsAsFactors = FALSE
    )
  }
  list(expr = expr, meta = meta)
}

read_solote_viral_and_lib <- function(dir_path, prefix, target_cells = NULL) {
  mtx      <- as(readMM(file.path(dir_path, "matrix.mtx")), "CsparseMatrix")
  genes    <- gsub("[|_]", "-", read.csv(file.path(dir_path, "features.tsv"), sep = "\t", header = FALSE)[, 1])
  barcodes <- paste0(prefix, read.csv(file.path(dir_path, "barcodes.tsv"), sep = "\t", header = FALSE)[, 1])
  rownames(mtx) <- genes
  colnames(mtx) <- barcodes

  if (!is.null(target_cells)) {
    keep <- intersect(target_cells, colnames(mtx))
    if (!length(keep)) return(NULL)
    mtx_sub <- mtx[, keep, drop = FALSE]
    lib     <- Matrix::colSums(mtx_sub)
    v_pres  <- intersect(all_viral_orfs, rownames(mtx_sub))
    v_mat   <- matrix(0, nrow = length(all_viral_orfs), ncol = length(keep),
                      dimnames = list(all_viral_orfs, keep))
    if (length(v_pres)) v_mat[v_pres, ] <- as.matrix(mtx_sub[v_pres, , drop = FALSE])
    return(list(v_mat = v_mat, lib = lib))
  }
  list(mtx = mtx)
}

orf_rows <- list()
virus_rows <- list()

for (t in tissues) {
  t_pretty <- tissue_names[[t]]
  app_path <- file.path(source_root, paste0(stems[[t]], "_standard.rds"))
  app      <- read_app_rds(app_path)
  meta     <- app$meta
  expr     <- app$expr

  if (t == "gut") {
    # Recover exact raw viral UMIs & library sizes for gut.rds via exact gut_play.R normalization match
    feats_app <- rownames(expr)
    v_full    <- matrix(0, nrow = length(all_viral_orfs), ncol = nrow(meta),
                        dimnames = list(all_viral_orfs, as.character(seq_len(nrow(meta)))))
    lib_full  <- numeric(nrow(meta))

    for (spec in rep_specs[[t]]) {
      mtx      <- as(readMM(file.path(spec$dir, "matrix.mtx")), "CsparseMatrix")
      genes    <- read.csv(file.path(spec$dir, "features.tsv"), sep = "\t", header = FALSE)[, 1]
      keep_c   <- Matrix::colSums(mtx > 0) >= 200
      keep_g   <- Matrix::rowSums(mtx[, keep_c, drop = FALSE] > 0) >= 3
      mtx      <- mtx[keep_g, keep_c, drop = FALSE]
      genes    <- genes[keep_g]
      keep_ns  <- !grepl(";", genes, fixed = TRUE)
      mtx      <- mtx[keep_ns, , drop = FALSE]
      genes    <- gsub("[|_]", "-", genes[keep_ns])
      rownames(mtx) <- genes
      lib_rep  <- Matrix::colSums(mtx)

      sh <- intersect(feats_app, rownames(mtx))
      norm_rep <- mtx[sh, , drop = FALSE]
      norm_rep@x <- log1p(norm_rep@x / lib_rep[rep(seq_along(lib_rep), diff(norm_rep@p))] * 10000)

      s_idx    <- which(meta$sex == spec$sex)
      w        <- sqrt(seq_along(sh))
      sig_app  <- round(as.numeric(crossprod(expm1(expr[sh, s_idx, drop = FALSE]), w)), 5)
      sig_rep  <- round(as.numeric(crossprod(expm1(norm_rep[sh, , drop = FALSE]), w)), 5)
      m        <- match(sig_app, sig_rep)
      stopifnot(!anyNA(m))

      v_pres <- intersect(all_viral_orfs, rownames(mtx))
      if (length(v_pres)) {
        v_full[v_pres, s_idx] <- as.matrix(mtx[v_pres, m, drop = FALSE])
      }
      lib_full[s_idx] <- lib_rep[m]
      rm(mtx, norm_rep)
    }
    meta$barcode <- paste0("gut_", seq_len(nrow(meta)))
    colnames(v_full) <- meta$barcode
    names(lib_full)  <- meta$barcode
  } else {
    target_cells <- meta$barcode
    v_full   <- matrix(0, nrow = length(all_viral_orfs), ncol = length(target_cells),
                       dimnames = list(all_viral_orfs, target_cells))
    lib_full <- setNames(numeric(length(target_cells)), target_cells)
    matched  <- setNames(logical(length(target_cells)), target_cells)

    for (spec in rep_specs[[t]]) {
      res <- read_solote_viral_and_lib(spec$dir, spec$prefix, target_cells)
      if (!is.null(res)) {
        cols <- colnames(res$v_mat)
        v_full[, cols]   <- res$v_mat
        lib_full[cols]   <- res$lib
        matched[cols]    <- TRUE
      }
    }
    stopifnot(all(matched))
  }

  # Diagnostic check between raw viral UMI counts and Shiny app normalized data
  n_raw_gt0_expr_0 <- 0L
  n_raw_0_expr_gt0 <- 0L
  for (vf in intersect(all_viral_orfs, rownames(expr))) {
    a <- unname(as.numeric(v_full[vf, ] > 0))
    b <- unname(as.numeric(expr[vf, ] > 0))
    n_raw_gt0_expr_0 <- n_raw_gt0_expr_0 + sum(a == 1 & b == 0)
    n_raw_0_expr_gt0 <- n_raw_0_expr_gt0 + sum(a == 0 & b == 1)
  }

  # Aggregate per (sex, cell_type)
  groups <- meta %>%
    mutate(cell_idx = row_number()) %>%
    group_by(sex, cell_type) %>%
    summarise(
      n_cells     = n(),
      total_UMIs  = sum(lib_full[cell_idx]),
      cell_pos    = list(cell_idx),
      .groups     = "drop"
    )

  for (g_i in seq_len(nrow(groups))) {
    sx   <- groups$sex[g_i]
    ct   <- groups$cell_type[g_i]
    nc   <- groups$n_cells[g_i]
    totu <- groups$total_UMIs[g_i]
    cidx <- groups$cell_pos[[g_i]]

    # Per ORF
    for (orf in all_viral_orfs) {
      u <- as.numeric(v_full[orf, cidx])
      pos <- u[u > 0]
      n_inf <- length(pos)
      sum_u <- sum(u)
      orf_rows[[length(orf_rows) + 1L]] <- data.frame(
        tissue                       = t_pretty,
        sex                          = sx,
        cell_type                    = ct,
        virus                        = orf_to_virus[[orf]],
        viral_orf                    = orf,
        is_representative_orf        = (orf == rep_orfs[[orf_to_virus[[orf]]]]),
        n_cells                      = nc,
        n_cells_infected             = n_inf,
        pct_cells_infected           = round(100 * n_inf / nc, 2),
        raw_viral_UMIs               = sum_u,
        total_cell_UMIs_in_cell_type = totu,
        pseudobulk_CPM               = if (totu > 0) 1e6 * sum_u / totu else 0,
        mean_UMI_per_cell            = sum_u / nc,
        mean_UMI_per_infected_cell   = if (n_inf > 0) mean(pos) else 0,
        median_UMI_per_infected_cell = if (n_inf > 0) median(pos) else 0,
        max_UMI_in_single_cell       = if (n_inf > 0) max(pos) else 0,
        stringsAsFactors             = FALSE
      )
    }

    # Per Virus (representative ORF + sum across all ORFs of that virus)
    for (v_name in names(rep_orfs)) {
      r_orf    <- rep_orfs[[v_name]]
      all_orfs <- names(orf_to_virus)[orf_to_virus == v_name]

      u_rep <- as.numeric(v_full[r_orf, cidx])
      u_all <- colSums(v_full[all_orfs, cidx, drop = FALSE])

      pos_rep <- u_rep[u_rep > 0]
      pos_all <- u_all[u_all > 0]

      virus_rows[[length(virus_rows) + 1L]] <- data.frame(
        tissue                            = t_pretty,
        sex                               = sx,
        cell_type                         = ct,
        virus                             = v_name,
        representative_orf                = r_orf,
        n_cells                           = nc,
        n_cells_infected_repORF           = length(pos_rep),
        pct_cells_infected_repORF         = round(100 * length(pos_rep) / nc, 2),
        raw_viral_UMIs_repORF             = sum(u_rep),
        n_cells_infected_anyORF           = length(pos_all),
        pct_cells_infected_anyORF         = round(100 * length(pos_all) / nc, 2),
        raw_viral_UMIs_allORFs            = sum(u_all),
        total_cell_UMIs_in_cell_type      = totu,
        pseudobulk_CPM_repORF             = if (totu > 0) 1e6 * sum(u_rep) / totu else 0,
        pseudobulk_CPM_allORFs            = if (totu > 0) 1e6 * sum(u_all) / totu else 0,
        mean_UMI_per_cell_repORF          = sum(u_rep) / nc,
        mean_UMI_per_infected_cell_repORF = if (length(pos_rep) > 0) mean(pos_rep) else 0,
        median_UMI_per_infected_repORF    = if (length(pos_rep) > 0) median(pos_rep) else 0,
        max_UMI_in_single_cell_repORF     = if (length(pos_rep) > 0) max(pos_rep) else 0,
        max_UMI_in_single_cell_allORFs    = if (length(pos_all) > 0) max(pos_all) else 0,
        stringsAsFactors                  = FALSE
      )
    }
  }
  message(sprintf("Processed %-18s | %6d cells | %2d groups | raw>0&expr==0: %d | raw==0&expr>0: %d",
    t_pretty, nrow(meta), nrow(groups), n_raw_gt0_expr_0, n_raw_0_expr_gt0))
  rm(app, expr, meta, v_full, lib_full)
  invisible(gc(verbose = FALSE))
}

orf_df   <- bind_rows(orf_rows)
virus_df <- bind_rows(virus_rows)

# Join Seurat Avg Normalized values from Shiny app mean_data.rds (filter = standard, level = celltype)
md <- readRDS(shiny_rds)
idx_ct <- md$index[md$index$filter == "standard" & md$index$feature_type == "virus" & md$index$level == "celltype", ]
ct_seurat_long <- bind_rows(lapply(idx_ct$key, function(k) {
  b <- md$blocks[[k]]
  df <- b$meta
  df$tissue <- unname(md$tissue_names[df$tissue])
  vals <- as.data.frame(b$values, check.names = FALSE)
  cbind(df, vals) %>%
    pivot_longer(cols = -c(tissue, cell_type, sex, n_cells), names_to = "viral_orf", values_to = "seurat_avg_normalized_linear")
})) %>%
  mutate(seurat_avg_log_normalized = log1p(seurat_avg_normalized_linear))

orf_df <- orf_df %>%
  left_join(
    ct_seurat_long %>% select(tissue, sex, cell_type, viral_orf, seurat_avg_normalized_linear, seurat_avg_log_normalized),
    by = c("tissue", "sex", "cell_type", "viral_orf")
  ) %>%
  mutate(
    seurat_avg_normalized_linear = replace_na(seurat_avg_normalized_linear, 0),
    seurat_avg_log_normalized    = replace_na(seurat_avg_log_normalized, 0)
  )

rep_seurat <- ct_seurat_long %>%
  filter(viral_orf %in% unname(rep_orfs)) %>%
  mutate(virus = recode(viral_orf,
    "DAV-gp1"      = "Drosophila A Virus",
    "Nora-gp2"     = "Nora Virus",
    "DCV-gp1"      = "Drosophila C Virus",
    "Newfield-gp1" = "Newfield Virus"
  )) %>%
  select(tissue, sex, cell_type, virus,
         seurat_avg_normalized_linear_repORF = seurat_avg_normalized_linear,
         seurat_avg_log_normalized_repORF    = seurat_avg_log_normalized)

virus_df <- virus_df %>%
  left_join(rep_seurat, by = c("tissue", "sex", "cell_type", "virus")) %>%
  mutate(
    seurat_avg_normalized_linear_repORF = replace_na(seurat_avg_normalized_linear_repORF, 0),
    seurat_avg_log_normalized_repORF    = replace_na(seurat_avg_log_normalized_repORF, 0)
  ) %>%
  arrange(desc(raw_viral_UMIs_allORFs), tissue, sex, cell_type)

orf_df <- orf_df %>%
  arrange(desc(raw_viral_UMIs), tissue, sex, cell_type)

write.csv(virus_df, file.path(out_dir, "CellType_Viral_UMI_Counts_4Viruses.csv"), row.names = FALSE)
write.csv(orf_df,   file.path(out_dir, "CellType_Viral_UMI_Counts_AllORFs.csv"), row.names = FALSE)

if (requireNamespace("openxlsx", quietly = TRUE)) {
  openxlsx::write.xlsx(
    list(
      By_Virus_4Viruses     = virus_df,
      Positive_Only_4Viruses = virus_df %>% filter(raw_viral_UMIs_allORFs > 0),
      By_Individual_ORF     = orf_df
    ),
    file = file.path(out_dir, "CellType_Viral_UMI_Counts_Tables.xlsx"),
    asTable = TRUE,
    overwrite = TRUE
  )
}

# Plot: Raw Viral UMIs vs Seurat Avg Log-Normalized & Top Cell Types
pos_v <- virus_df %>%
  filter(raw_viral_UMIs_repORF > 0) %>%
  mutate(virus = factor(virus, levels = c("Nora Virus", "Drosophila A Virus", "Drosophila C Virus", "Newfield Virus")))

top_lbl <- pos_v %>%
  group_by(virus) %>%
  slice_max(raw_viral_UMIs_repORF, n = 4, with_ties = FALSE) %>%
  ungroup() %>%
  mutate(lbl = sprintf("%s | %s (%s)\n%s UMIs (%s/%s cells)",
    tissue, cell_type, substr(sex, 1, 1),
    scales::comma(raw_viral_UMIs_repORF),
    scales::comma(n_cells_infected_repORF),
    scales::comma(n_cells)
  ))

p_ct <- ggplot(pos_v, aes(x = seurat_avg_log_normalized_repORF, y = raw_viral_UMIs_repORF)) +
  geom_hline(yintercept = c(10, 100, 1000, 10000), linetype = "dashed", color = "grey80", linewidth = 0.4) +
  geom_point(aes(size = pct_cells_infected_repORF, color = virus), alpha = 0.78) +
  ggrepel::geom_label_repel(
    data = top_lbl,
    aes(label = lbl),
    size = 2.2, fill = alpha("white", 0.9), label.size = 0,
    label.padding = unit(0.12, "lines"),
    box.padding = 0.5, point.padding = 0.25, force = 6, seed = 42,
    max.overlaps = 20, show.legend = FALSE
  ) +
  facet_wrap(~ virus, scales = "free_x", ncol = 2) +
  scale_y_log10(labels = scales::comma) +
  scale_size_continuous(range = c(1.5, 7), name = "% Cells Infected") +
  scale_color_manual(values = c(
    "Nora Virus"         = "#1F5AFF",
    "Drosophila A Virus" = "#E31A1C",
    "Drosophila C Virus" = "#FF7F00",
    "Newfield Virus"     = "#6A3D9A"
  ), guide = "none") +
  labs(
    title    = "Raw Viral UMI Support vs. Normalized Expression Across All Cell Types",
    subtitle = "Each point = one Tissue x Sex x Cell Type group (representative ORF, positive groups shown)",
    x        = "Avg Expression (Seurat Log-Normalized)",
    y        = "Raw Viral UMI Reads (log10 scale)"
  ) +
  theme_bw(base_size = 12) +
  theme(
    strip.text       = element_text(face = "bold", size = 11),
    strip.background = element_rect(fill = "#F3F4F6"),
    panel.grid.minor = element_blank()
  )

ggsave(file.path(out_dir, "Fig_CellType_Viral_UMI_Support.png"), p_ct, width = 13.5, height = 9.5, dpi = 300, bg = "white")
ggsave(file.path(out_dir, "Fig_CellType_Viral_UMI_Support.pdf"), p_ct, width = 13.5, height = 9.5, bg = "white")

cat("\nSaved cell-type viral UMI tables and figure to:", out_dir, "\n")
