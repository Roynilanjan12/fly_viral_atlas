suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(readr)
  library(viridis)
  library(scales)
})

# Portable directory detection: uses script directory if run via Rscript, otherwise getwd()
get_script_dir <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  file_arg <- grep("^--file=", args, value = TRUE)
  if (length(file_arg) > 0) {
    return(dirname(normalizePath(sub("^--file=", "", file_arg[1]))))
  }
  return(getwd())
}

repo_root <- normalizePath(file.path(get_script_dir(), ".."), mustWork = FALSE)
data_dir <- file.path(repo_root, "data", "bulk_scRNA_screening")
out_dir  <- file.path(repo_root, "results", "bulk_scRNA_screening")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
input_tsv <- file.path(data_dir, "drosophila_tissue_virus_bioprojects_integrated_100RPM.tsv")
tissue_totals_tsv <- file.path(data_dir, "drosophila_tissue_totals_integrated_100RPM.tsv")
out_png <- file.path(out_dir, "drosophila_tissue_virus_bioproject_plot_100RPM.png")
out_pdf <- file.path(out_dir, "drosophila_tissue_virus_bioproject_plot_100RPM.pdf")

# Read integrated 100 RPM data
data <- read_tsv(input_tsv, show_col_types = FALSE)
tissue_totals <- read_tsv(tissue_totals_tsv, show_col_types = FALSE)

# Anatomical ordering of examined dissected tissues
anatomical_order <- c(
  "Head",
  "Brain / CNS",
  "Eye",
  "Ovary / Oocyte",
  "Testis",
  "Accessory gland",
  "Digestive tract / Gut",
  "Malpighian tubule",
  "Fat body",
  "Wing imaginal disc",
  "Imaginal discs (other)",
  "Carcass (body wall)"
)

# Keep only tissues with detections at >=100 RPM
tissue_summary <- tissue_totals %>%
  filter(Tissue %in% anatomical_order, Has_Detection_100RPM == "Yes") %>%
  mutate(Tissue = factor(Tissue, levels = anatomical_order)) %>%
  arrange(Tissue)

tissue_order <- as.character(tissue_summary$Tissue)
tissue_labels <- ifelse(
  tissue_summary$scRNA_Total_BioProjects_Examined > 0,
  paste0(
    tissue_summary$Tissue, "\n(",
    tissue_summary$Bulk_Total_BioProjects_Examined, " bulk, ",
    tissue_summary$scRNA_Total_BioProjects_Examined, " scRNA)"
  ),
  paste0(
    tissue_summary$Tissue, "\n(",
    tissue_summary$Bulk_Total_BioProjects_Examined, " bulk)"
  )
)
names(tissue_labels) <- tissue_order

# Order viruses by assay group and total supporting BioProjects (ascending so highest is on top)
virus_totals <- data %>%
  group_by(Virus, Assayed_in_scRNA) %>%
  summarize(total_bp = sum(Supported_BioProjects), .groups = "drop") %>%
  arrange(Assayed_in_scRNA == "Yes", total_bp, Virus) %>%
  mutate(
    Assay_Group = ifelse(
      Assayed_in_scRNA == "Yes",
      "Bulk RNA-seq\n+ scRNA-seq",
      "Bulk RNA-seq\nonly"
    )
  )

virus_order <- virus_totals$Virus
virus_group_map <- setNames(virus_totals$Assay_Group, virus_totals$Virus)

# Complete grid across all detected viruses and positive tissues
full_grid <- expand.grid(
  Virus = as.character(virus_order),
  Tissue = as.character(tissue_order),
  stringsAsFactors = FALSE
) %>%
  left_join(data, by = c("Virus", "Tissue")) %>%
  mutate(
    Assay_Group = factor(
      virus_group_map[Virus],
      levels = c("Bulk RNA-seq\n+ scRNA-seq", "Bulk RNA-seq\nonly")
    ),
    Bulk_BP = ifelse(is.na(Bulk_Supported_BioProjects), 0L, Bulk_Supported_BioProjects),
    scRNA_BP = ifelse(is.na(scRNA_Supported_BioProjects), 0L, scRNA_Supported_BioProjects),
    Data_Source = case_when(
      is.na(Supported_BioProjects) ~ NA_character_,
      Bulk_BP > 0 & scRNA_BP > 0 ~ "Bulk + scRNA-seq",
      Bulk_BP == 0 & scRNA_BP > 0 ~ "scRNA-seq only",
      TRUE ~ "Bulk RNA-seq only"
    ),
    Data_Source = factor(
      Data_Source,
      levels = c("Bulk RNA-seq only", "Bulk + scRNA-seq", "scRNA-seq only")
    ),
    has_sc = !is.na(Supported_BioProjects) & scRNA_BP > 0,
    main_label = ifelse(!is.na(Supported_BioProjects), as.character(Supported_BioProjects), ""),
    sub_label = case_when(
      Bulk_BP > 0 & scRNA_BP > 0 ~ paste0("(", Bulk_BP, "b + ", scRNA_BP, "sc)"),
      Bulk_BP == 0 & scRNA_BP > 0 ~ "(scRNA)",
      TRUE ~ ""
    ),
    text_color = ifelse(!is.na(Supported_BioProjects) & Supported_BioProjects >= 6, "white", "black")
  )

full_grid$Virus <- factor(full_grid$Virus, levels = virus_order)
full_grid$Tissue <- factor(full_grid$Tissue, levels = tissue_order)

max_val <- max(full_grid$Supported_BioProjects, na.rm = TRUE)

pos_tiles <- full_grid %>% filter(!is.na(Supported_BioProjects))
sc_tiles <- full_grid %>% filter(has_sc)
bulk_only_pos_tiles <- full_grid %>% filter(!has_sc & !is.na(Supported_BioProjects))

# Plot
p <- ggplot(full_grid, aes(x = Tissue, y = Virus)) +
  geom_tile(aes(fill = Supported_BioProjects), color = "white", linewidth = 0.6) +
  geom_tile(
    data = pos_tiles,
    aes(color = Data_Source),
    fill = NA,
    linewidth = 0.9,
    width = 0.92,
    height = 0.86
  ) +
  geom_text(
    data = bulk_only_pos_tiles,
    aes(label = main_label),
    color = bulk_only_pos_tiles$text_color,
    size = 4.0,
    fontface = "bold"
  ) +
  geom_text(
    data = sc_tiles,
    aes(label = main_label),
    color = sc_tiles$text_color,
    size = 3.7,
    fontface = "bold",
    nudge_y = 0.14
  ) +
  geom_text(
    data = sc_tiles,
    aes(label = sub_label),
    color = sc_tiles$text_color,
    size = 2.4,
    fontface = "bold",
    nudge_y = -0.22
  ) +
  facet_grid(Assay_Group ~ ., scales = "free_y", space = "free_y") +
  scale_fill_viridis(
    name = "Supporting\nBioProjects",
    option = "plasma",
    direction = -1,
    na.value = "#f8f9fa",
    trans = "sqrt",
    breaks = c(1, 2, 4, 7, 10, max_val),
    limits = c(1, max_val),
    oob = scales::squish,
    guide = guide_colorbar(order = 1, barheight = unit(4.4, "cm"), barwidth = unit(0.55, "cm"))
  ) +
  scale_color_manual(
    name = "Detection Source\n(Tile Border)",
    values = c(
      "Bulk RNA-seq only" = "transparent",
      "Bulk + scRNA-seq" = "#111827",
      "scRNA-seq only" = "#0072B2"
    ),
    drop = FALSE,
    guide = guide_legend(
      order = 2,
      override.aes = list(
        fill = c("#f0c850", "#f09040", "#f5e840"),
        color = c("#d1d5db", "#111827", "#0072B2"),
        linewidth = c(0.6, 1.1, 1.1)
      )
    )
  ) +
  scale_x_discrete(labels = tissue_labels) +
  labs(
    title = "Virus Detection Across Drosophila melanogaster Anatomical Tissues (\u2265100 RPM)",
    subtitle = paste0(
      "Integrated Bulk RNA-seq & scRNA-seq | Threshold: \u2265100 RPM (and \u226510 mapped reads) | Numbers indicate independent supporting BioProjects\n",
      "Top panel: viruses assayed in both bulk RNA-seq and scRNA-seq (b = bulk, sc = scRNA-seq) | Bottom panel: bulk RNA-seq only"
    ),
    x = "Dissected Drosophila Anatomical Tissue (BioProjects Examined: Bulk RNA-seq, scRNA-seq)",
    y = "Virus",
    caption = paste0(
      "Data: Bulk RNA-seq (S5_Data.tsv; RPM = viral reads / total reads \u00d7 10^6) + public scRNA-seq (scRNA.csv, all_samples_coverage.tsv; RPM = viral reads / total spots \u00d7 10^6)\n",
      "Strictly D. melanogaster RNA-seq & Dissected Tissues | Examined tissues with 0 detections at \u2265100 RPM (omitted): Eye (3 bulk, 5 scRNA), Accessory gland (3 bulk)"
    )
  ) +
  theme_minimal(base_size = 11) +
  theme(
    plot.title = element_text(face = "bold", size = 15.5, hjust = 0, color = "#111111", margin = margin(b = 6)),
    plot.subtitle = element_text(size = 9.2, color = "#333333", lineheight = 1.25, margin = margin(b = 14)),
    plot.caption = element_text(size = 8.0, color = "#666666", hjust = 1, lineheight = 1.2, margin = margin(t = 12)),
    axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1, size = 9.5, face = "bold", color = "#1a1a1a", lineheight = 1.05),
    axis.text.y = element_text(size = 10, face = "bold", color = "#1a1a1a"),
    axis.title.x = element_text(face = "bold", size = 11.5, margin = margin(t = 10), color = "#111111"),
    axis.title.y = element_text(face = "bold", size = 12, margin = margin(r = 12), color = "#111111"),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    panel.border = element_rect(color = "#cccccc", fill = NA, linewidth = 0.8),
    panel.spacing.y = unit(0.35, "cm"),
    strip.background = element_rect(fill = "#f1f5f9", color = "#cbd5e1", linewidth = 0.6),
    strip.text.y = element_text(angle = 0, face = "bold", size = 9.5, color = "#1e293b", margin = margin(l = 8, r = 8)),
    legend.position = "right",
    legend.title = element_text(face = "bold", size = 10),
    legend.text = element_text(size = 9),
    legend.key.height = unit(0.65, "cm"),
    legend.key.width = unit(0.55, "cm"),
    legend.spacing.y = unit(0.5, "cm"),
    plot.background = element_rect(fill = "white", color = NA),
    plot.margin = margin(20, 20, 15, 20)
  )

ggsave(out_png, plot = p, width = 13.2, height = 8.5, dpi = 320)
ggsave(out_pdf, plot = p, width = 13.2, height = 8.5, device = cairo_pdf)

cat("Successfully generated 100 RPM integrated plot:\n")
cat(" - PNG:", out_png, "\n")
cat(" - PDF:", out_pdf, "\n")
