# Fly Viral Atlas — Guide

Run all scripts from the repository root (`fly_viral_atlas/`). All **Main Figures (1–5)**, **Supplementary Figs. S1–S26**, and **Supplementary Data S1–S3 & S6** reproduce directly from files in `data/`. Per-sample **SoloTE output count matrices** for all 16 Fly Cell Atlas tissues are archived on [Zenodo (21018118)](https://zenodo.org/records/21018118) for regenerating per-tissue Seurat objects (`code/1_antenna.R`–`16_wing.R`), Fig. S27, and Supplementary Data S4–S5.

## Repository Contents

- `code/` — Numbered R and Python scripts (`1`–`16`: per-tissue snRNA-seq processing from SoloTE matrices; `17`–`38`: manuscript figures and Supplementary Data tables).
- `data/` — Processed datasets required to reproduce figures and tables:
  - `CPM/` — Per-tissue viral and TE CPM tables (30 CSV files).
  - `DEGs/` — Per-tissue and per-cell-type differential expression tables (28 CSV files).
  - `tissue_umap_rds/` — Compact UMAP and normalized expression `.rds` objects for all 16 tissues across Standard, Moderate, and Stringent QC tiers, plus `tissue_mean_cpm.rds` (49 files).
  - `decontx_umap_rds/` — DecontX ambient-RNA-corrected Seurat `.rds` objects for Body, Fat body, Haltere, and Oenocyte (4 files).
  - `scRNA_validation/` — Processed NCBI scRNA-seq validation objects (`gut_SRR36576750.rds`, `gut_SRR36576750_sctype_scores.csv`, `head_SRR28053839.rds`).
  - `piRNA_RNAi/` — Whole-body piRNA/RNAi and viral expression matrix (`body_piRNA_RNAi_viral_expression.rds`, 127,793 nuclei) with barcode-matched cell-type annotations.
  - `bulk_scRNA_screening/` — Public bulk RNA-seq (5,668 runs, 124 BioProjects) and NCBI scRNA-seq (211 runs, 19 BioProjects) viral screening inputs and summaries.
  - `ribosomal_markers/` — Ranked host/ribosomal gene enrichment tables across all 16 tissues.
- `supplementary_data/` — Final manuscript workbooks (`Supplementary_Data_S1`–`S6` and `FCA_cell_type_coverage.xlsx`).

## Figures & Supplementary Data

| Output | Description | Script(s) | Data Source |
| :--- | :--- | :--- | :--- |
| **Figs. 1a–b, S3; Supp. Data S1, S3** | Tissue- and sex-level viral & TE expression heatmaps and summary tables | `code/17_heatmap_cpm.R` | `data/CPM/` |
| **Figs. 2a–d, 3a–c, S4–S5, S9–S10, S16–S20** | Tissue UMAP cell-type landscapes and viral/TE cellular tropism | `code/18_umap.R` | `data/tissue_umap_rds/` |
| **Figs. 4a–b, S21–S22** | Whole-body DEGs (Nora virus & Drosophila A virus) and GO gene lists | `code/20.1_volcano_plot_body_for_NV_DAV.R` (model: `20_DEGs_on_body_sample.R`) | `data/` (`NV_results.rds`, `DAV_results.rds`) |
| **Figs. 4c, S23** | Cell-type-specific immune DEGs and cross-tissue DEG concordance | `code/21_interaction_effect_genes_TEs.R`, `22_DEGs_CellType_load.R`, `23_top_immune_genes_visualization.R` | `data/DEGs/` |
| **Figs. 5a–b, S24, S26** | Family-level TE MA plots and representative TE differential expression | `code/34_TE_MA_plot_family_level.R`, `24_dotplot_TE.R`, `26_TE_heatmap_other_tissue.R` | `data/DEGs/` |
| **Figs. 5c, S25; Supp. Data S6** | Whole-body piRNA/RNAi expression by infection group & germline vs. soma | `code/25_piRNA_FCA.R`, `36_piRNA_RNAi_somatic_vs_germline.R`, `37_export_piRNA_RNAi_table.R` | `data/piRNA_RNAi/` |
| **Fig. 6** | Interactive Fly Viral Atlas Shiny web application | Live at [flyviralatlas.shinyapps.io/home](https://flyviralatlas.shinyapps.io/home/) | `data/tissue_umap_rds/` |
| **Fig. S1** | Ribosomal marker enrichment in unannotated (Rb+) vs. annotated clusters | `code/27_ribosomal_marker_enrichment.R --from-ranks` | `data/ribosomal_markers/` |
| **Fig. S2; Supp. Data S2** | Viral prevalence across public bulk RNA-seq and NCBI scRNA-seq runs | `code/28_bulk_scRNA_virus_screening.py`, `29_build_bulk_scRNA_excel.py`, `30_plot_bulk_scRNA_heatmap.R` | `data/bulk_scRNA_screening/` |
| **Fig. S6** | Viral enrichment concordance across shared cell types in 16 tissues | `code/31_celltype_concordance_heatmap.R` | `data/tissue_umap_rds/` |
| **Fig. S7** | Tropism stability across Standard, Moderate, Stringent QC & DecontX | `code/32_compare_qc_decontx_tropism.R` | `data/tissue_umap_rds/` + `data/decontx_umap_rds/` |
| **Figs. S8, S15** | FCA snRNA-seq vs. NCBI scRNA-seq validation in gut and head | `code/33_gut_head_scRNA_validation.R` | `data/tissue_umap_rds/` + `data/scRNA_validation/` |
| **Figs. S11–S14** | DecontX ambient-RNA-corrected viral tropism UMAPs (4 focus tissues) | `code/19_umap_decontX.R` | `data/decontx_umap_rds/` |
| **Fig. S27; QC coverage** | Dissected-tissue piRNA/RNAi expression & QC cell-type coverage | `code/1_antenna.R`–`16_wing.R` (+ `25_piRNA_FCA.R` for Fig. S27) | [Zenodo 21018118](https://zenodo.org/records/21018118) |
| **Supp. Data S4** | Raw cell-type-level viral UMI counts, prevalence, and pseudobulk CPM | `code/38_extract_celltype_viral_UMIs.R` | `data/tissue_umap_rds/` + [Zenodo 21018118](https://zenodo.org/records/21018118) |
| **Supp. Data S5** | SoloTE excluded genic TE UMI estimates across 47 samples (27.13%) | `code/35_estimate_excluded_genic_TE_reads.py` | [Zenodo 21018118](https://zenodo.org/records/21018118) + reference GTF/BED & calibration BAMs |

## Upstream Processing & External Sources

- **Per-tissue snRNA-seq workflow (`code/1_antenna.R`–`16_wing.R`):** Starts from the SoloTE filtered count matrices archived on [Zenodo (21018118)](https://zenodo.org/records/21018118) and runs `DropletUtils`/`scDblFinder` filtering, Seurat QC (`200 < nFeature < 2500`, `mito < 25%`), `Harmony` integration, `ScType` cell-type annotation (`data/drosophila_celltypes_markers.txt`), CPM/Seurat normalization, and MAST differential expression.
- **Excluded genic TE estimation (`code/35_estimate_excluded_genic_TE_reads.py`):** Uses Zenodo `*_legacytes_MATRIX/` counts together with [UCSC dm6 RepeatMasker](https://hgdownload.soe.ucsc.edu/goldenPath/dm6/database/rmsk.txt.gz), [Ensembl/FlyBase BDGP6.28 GTF](https://ftp.ensembl.org/pub/release-102/gtf/drosophila_melanogaster/), and two calibration SoloTE BAMs (`SRS8175457`, `SRS8175461`).
- **Raw sequencing FASTQs:** Fly Cell Atlas 10x snRNA-seq datasets ([flycellatlas.org](https://flycellatlas.org)) and independent NCBI SRA scRNA-seq validation runs (`SRR36576750` / `PRJNA1392698` gut; `SRR28053839` / `PRJNA1079309` head). Exact input paths are noted in each script's header comments.

## Software & Contact

- **Upstream alignment & quantification:** BWA-MEM `0.7.18`, Samtools `1.17`, Cell Ranger `7.2.0`, SoloTE `1.09`
- **Analysis:** R `4.5.3` (`Seurat 5.5.0`, `Harmony 2.0.3`, `DropletUtils 1.30.0`, `scDblFinder 1.24.10`, `decontX 1.8.0`, `tidyverse 2.0.0`, `data.table`, `Matrix`, `readxl`, `openxlsx`, `ggplot2`, `ggrepel`, `ggrastr`, `patchwork`, `viridis`, `ggpubr`, `shiny 1.13.0`); Python `3.x` (`openpyxl`)
- **Contact:** Nilanjan Roy (`nilanjan.kumb@gmail.com`) | Robert L. Unckless (`unckless@ku.edu`)
