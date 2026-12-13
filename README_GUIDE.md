# Fly Viral Atlas — Guide

Run all scripts from the repository root (`fly_viral_atlas/`). All **Main Figures (1–5)**, **Supplementary Figs. S1–S26**, and **Supplementary Data S1–S3 & S6** reproduce directly from `data/`. Per-sample **SoloTE output count matrices** for all 16 tissues are archived on [Zenodo (21018118)](https://zenodo.org/records/21018118) for rerunning upstream Seurat builds (`code/1_antenna.R`–`16_wing.R`), Fig. S27, and Supplementary Data S4–S5.

## Folders

- `code/` — R & Python analysis scripts (`1`–`16`: per-tissue SoloTE QC, `DropletUtils`/`scDblFinder`, `Harmony`, `ScType`, CPMs & DEGs; `17`–`38`: figures & tables).
- `data/` — Processed inputs included in this repo: `CPM/`, `DEGs/`, `tissue_umap_rds/` (16 tissues × Standard/Moderate/Stringent + mean CPM), `decontx_umap_rds/` (Body, Fat body, Haltere, Oenocyte), `scRNA_validation/` (`SRR36576750` gut, `SRR28053839` head), `piRNA_RNAi/` (whole-body expression, n = 127,793), `bulk_scRNA_screening/`, and `ribosomal_markers/`.
- `supplementary_data/` — Final manuscript workbooks (`Supplementary_Data_S1`–`S6` and `FCA_cell_type_coverage.xlsx`).

## Figures & Supplementary Data

| Output | Script(s) | Data Source |
| :--- | :--- | :--- |
| **Figs. 1a–b, S3; Supp. Data S1, S3** | `code/17_heatmap_cpm.R` | `data/CPM/` |
| **Figs. 2a–d, 3a–c, S4–S5, S9–S10, S16–S20** | `code/18_umap.R` | `data/tissue_umap_rds/` |
| **Figs. 4a–b, S21–S22** | `code/20.1_volcano_plot_body_for_NV_DAV.R` (model: `20_DEGs_on_body_sample.R`) | `data/` (`NV_results.rds`, `DAV_results.rds`) |
| **Figs. 4c, S23** | `code/21_interaction_effect_genes_TEs.R`, `22_DEGs_CellType_load.R`, `23_top_immune_genes_visualization.R` | `data/DEGs/` |
| **Figs. 5a–b, S24, S26** | `code/34_TE_MA_plot_family_level.R`, `24_dotplot_TE.R`, `26_TE_heatmap_other_tissue.R` | `data/DEGs/` |
| **Figs. 5c, S25; Supp. Data S6** | `code/25_piRNA_FCA.R`, `36_piRNA_RNAi_somatic_vs_germline.R`, `37_export_piRNA_RNAi_table.R` | `data/piRNA_RNAi/` |
| **Fig. 6 (Shiny App)** | Live at [flyviralatlas.shinyapps.io/home](https://flyviralatlas.shinyapps.io/home/) | `data/tissue_umap_rds/` |
| **Fig. S1** | `code/27_ribosomal_marker_enrichment.R --from-ranks` | `data/ribosomal_markers/` |
| **Fig. S2; Supp. Data S2** | `code/28_bulk_scRNA_virus_screening.py`, `29_build_bulk_scRNA_excel.py`, `30_plot_bulk_scRNA_heatmap.R` | `data/bulk_scRNA_screening/` |
| **Fig. S6** | `code/31_celltype_concordance_heatmap.R` | `data/tissue_umap_rds/` |
| **Fig. S7** | `code/32_compare_qc_decontx_tropism.R` | `data/tissue_umap_rds/` + `data/decontx_umap_rds/` |
| **Figs. S8, S15** | `code/33_gut_head_scRNA_validation.R` | `data/tissue_umap_rds/` + `data/scRNA_validation/` |
| **Figs. S11–S14** | `code/19_umap_decontX.R` | `data/decontx_umap_rds/` |
| **Fig. S27; QC coverage** | `code/1_antenna.R`–`16_wing.R` (+ `25_piRNA_FCA.R` for Fig. S27) | [Zenodo 21018118](https://zenodo.org/records/21018118) SoloTE matrices |
| **Supp. Data S4** | `code/38_extract_celltype_viral_UMIs.R` | `data/tissue_umap_rds/` + [Zenodo 21018118](https://zenodo.org/records/21018118) |
| **Supp. Data S5** | `code/35_estimate_excluded_genic_TE_reads.py` | [Zenodo 21018118](https://zenodo.org/records/21018118) + UCSC dm6 RepeatMasker, Ensembl BDGP6.28 GTF, calibration BAMs (`SRS8175457`, `SRS8175461`) |

*(See each script's header comments for exact input paths and raw FASTQ accessions from [Fly Cell Atlas](https://flycellatlas.org) and [NCBI SRA](https://www.ncbi.nlm.nih.gov/sra).)*

## Software & Contact

- **Upstream:** BWA-MEM `0.7.18`, Samtools `1.17`, Cell Ranger `7.2.0`, SoloTE `1.09`
- **Analysis:** R `4.5.3` (`Seurat 5.5.0`, `Harmony 2.0.3`, `DropletUtils 1.30.0`, `scDblFinder 1.24.10`, `decontX 1.8.0`, `tidyverse 2.0.0`, `data.table`, `Matrix`, `readxl`, `openxlsx`, `ggplot2`, `ggrepel`, `ggrastr`, `patchwork`, `viridis`, `ggpubr`, `shiny 1.13.0`); Python `3.x` (`openpyxl`)
- **Contact:** Nilanjan Roy (`nilanjan.kumb@gmail.com`) | Robert L. Unckless (`unckless@ku.edu`)
