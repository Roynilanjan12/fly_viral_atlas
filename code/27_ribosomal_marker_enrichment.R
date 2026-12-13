#!/usr/bin/env Rscript
# ==============================================================================
# Ribosomal Gene Enrichment in Unannotated (Rb+) vs. Annotated Clusters
# Reproduces: Fig. S1 (heatmap and summary tables of ribosomal marker enrichment
#             across all 16 Fly Cell Atlas tissues).
#
# Required input files & sources:
#   - Quick reproduction (recommended — runs out of the box from this repo):
#       Rscript code/27_ribosomal_marker_enrichment.R --from-ranks
#       Uses precomputed rankings already included in this repository under
#       data/ribosomal_markers/ (ranked_host_genes.tsv, standard_app_coverage.tsv,
#       library_counts.tsv).
#   - Full recomputation from scratch (without --from-ranks):
#       Requires the 16 Standard-QC tissue UMAP .rds objects (included in
#       data/tissue_umap_rds/) and the per-sample SoloTE count matrices
#       archived on Zenodo (https://zenodo.org/records/21018118).
# Note: The Gut reference types unk1 and unk2 are treated as assigned cell types.
# ==============================================================================
suppressPackageStartupMessages({
  library(data.table)
  library(Matrix)
  library(SeuratObject)
  library(ggplot2)
  library(patchwork)
})

fca <- "solote_data"
data_dir <- file.path(fca, "body/Data")
analysis_dir <- file.path(data_dir, "test_reviewers_comment")
ranks_dir <- "data/ribosomal_markers"
out <- "results/ribosomal_markers"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
top_n <- 50L
unannotated_label <- "Unannotated (Rb+)"
from_ranks <- "--from-ranks" %in% commandArgs(trailingOnly = TRUE)
tissues <- c("Antenna", "Body", "Bodywall", "Fatbody", "Gut", "Haltere", "Head",
             "Heart", "Leg", "Malpighiantubule", "Oenocyte", "Ovary", "Proboscis",
             "Testis", "Trachea", "Wing")
tissue_names <- c(Bodywall = "Body wall", Fatbody = "Fat body", Malpighiantubule = "Malpighian tubule")
display_name <- function(x) ifelse(x %in% names(tissue_names), unname(tissue_names[x]), x)

is_unknown <- function(label) {
  z <- tolower(trimws(as.character(label)))
  is.na(z) | z %in% c("", "unknown", "unassigned", "unlabeled") |
    grepl("^unannotated($| *\\()", z) |
    z %in% c("non-neuronal/non-glial supporting cells (ribo⁺/shaven⁺)",
             "likely main body follicle cells (ribosome enriched)")
}

sample_specs <- function(tissue) {
  stem <- if (tissue == "Oenocyte") "oenocytes" else tolower(tissue)
  script <- file.path(fca, "decontx/code_without_decontx/default", paste0(stem, ".R"))
  assigns <- Filter(function(x) is.call(x) && identical(x[[1]], as.name("<-")) &&
                      identical(x[[2]], as.name("samples_info")), as.list(parse(script)))
  stopifnot(length(assigns) == 1L)
  eval(assigns[[1]][[3]], envir = baseenv())
}

# Compute sums of per-nucleus normalized expression and detection counts.
# Full raw library sizes were saved by the earlier raw-count analysis. The
# scanned counts must independently reproduce each of those library sizes.
if (!from_ranks) Rcpp::cppFunction('Rcpp::List marker_sums(std::string path, Rcpp::IntegerVector group,
    Rcpp::NumericVector totals, int n_genes) {
  std::ifstream f(path);
  if (!f) Rcpp::stop("Cannot open raw matrix");
  std::string line;
  do { if (!std::getline(f,line)) Rcpp::stop("Missing matrix dimensions"); }
  while (line.empty() || line[0]==\'%\');
  std::istringstream dims(line);
  int nr=0, nc=0;
  long long expected=0;
  dims >> nr >> nc >> expected;
  if (nr!=n_genes || nc!=group.size() || nc!=totals.size()) Rcpp::stop("Matrix header mismatch");
  Rcpp::NumericMatrix norm(nr,2), detect(nr,2);
  Rcpp::NumericVector observed(nc);
  long long seen=0;
  while (std::getline(f,line)) {
    if (line.empty()) continue;
    const char* start=line.c_str();
    char* next;
    int r=std::strtol(start,&next,10)-1;
    int c=std::strtol(next,&next,10)-1;
    double v=std::strtod(next,&next);
    if (r<0 || r>=nr || c<0 || c>=nc || !std::isfinite(v) || v<0)
      Rcpp::stop("Invalid matrix entry");
    ++seen;
    if ((seen & 4194303)==0) Rcpp::checkUserInterrupt();
    int g=group[c];
    if (g==0 || v==0) continue;
    observed[c]+=v;
    norm(r,g-1)+=v*10000.0/totals[c];
    detect(r,g-1)+=1.0;
  }
  if (seen!=expected) Rcpp::stop("Incomplete matrix");
  for (int c=0;c<nc;++c)
    if (group[c] && observed[c]!=totals[c]) Rcpp::stop("Raw and saved library sizes disagree");
  return Rcpp::List::create(Rcpp::Named("norm")=norm,Rcpp::Named("detect")=detect);
}', includes = "#include <fstream>\n#include <sstream>\n#include <cstdlib>\n#include <cmath>")

read_library <- function(tissue, spec, md, excluded_features, n_specs) {
  sample_cells <- md[sample == spec$project]
  nt <- sum(sample_cells$unknown)
  na <- sum(!sample_cells$unknown)
  qc <- data.table(tissue, sample = spec$project, annotated = na, unannotated = nt,
                   used = nt > 0L && na > 0L, matrix_file = spec$matrix)
  if (!qc$used) return(list(audit = qc, genes = NULL))
  raw_ids <- fread(spec$barcodes, header = FALSE, sep = "\t", select = 1)[[1]]
  raw_names <- fread(spec$features, header = FALSE, sep = "\t", select = 1)[[1]]
  prefix <- if (n_specs > 1L) paste0(spec$cell_id, "_") else ""
  stopifnot(all(startsWith(sample_cells$cell, prefix)), !anyDuplicated(raw_ids))
  pos <- match(substring(sample_cells$cell, nchar(prefix) + 1L), raw_ids)
  cache_file <- file.path(analysis_dir, "ribosomal_enrichment_results/cache",
                          paste0(tolower(tissue), "_", spec$project, ".rds"))
  cache <- readRDS(cache_file)
  cp <- match(sample_cells$cell, cache$raw$cells)
  stopifnot(!anyNA(pos), !anyNA(cp), !anyDuplicated(pos),
            identical(cache$signature$matrix, spec$matrix))
  totals <- numeric(length(raw_ids))
  totals[pos] <- cache$raw$totals[cp]
  stopifnot(all(totals[pos] > 0))
  rm(cache)
  groups <- integer(length(raw_ids))
  groups[pos] <- ifelse(sample_cells$unknown, 2L, 1L)
  sums <- marker_sums(spec$matrix, groups, totals, length(raw_names))
  symbols <- gsub("[_|]", "-", raw_names)
  host <- !grepl(";", raw_names, fixed = TRUE) & !startsWith(symbols, "SoloTE-") &
    !grepl("-gp[0-9]+$", symbols, ignore.case = TRUE) & !symbols %in% excluded_features
  stopifnot(!anyDuplicated(symbols[host]))
  genes <- data.table(gene = symbols[host], mean_a = sums$norm[host,1] / na,
    mean_u = sums$norm[host,2] / nt, detect_a = sums$detect[host,1] / na,
    detect_u = sums$detect[host,2] / nt)
  stopifnot(all(genes$detect_a <= 1), all(genes$detect_u <= 1))
  list(audit = qc, genes = genes)
}

analyze_tissue <- function(tissue) {
  filename <- paste0(tolower(tissue), ".rds")
  app <- readRDS(file.path(data_dir, "test_shinyapp", tissue, filename))
  if (inherits(app, "Seurat")) {
    labels <- as.character(app$sctype_classification)
    sex <- as.character(app$type)
    ids <- colnames(app)
    excluded_features <- rownames(app)
  } else {
    labels <- as.character(app$plot_data$cell_type)
    sex <- as.character(app$plot_data$sample_type)
    ids <- colnames(app$expression)
    excluded_features <- rownames(app$expression)
  }
  unknown <- is_unknown(labels)
  others <- !unknown & tolower(trimws(labels)) %in% c("other", "others")
  coverage <- data.table(tissue, n_total = length(labels), n_unknown = sum(unknown),
    n_named = sum(!unknown & !others), n_other = sum(others),
    unknown_labels = paste(sort(unique(labels[unknown])), collapse = " | "))
  if (!any(unknown)) return(list(coverage = coverage))
  source <- readRDS(file.path(data_dir, tissue, filename))
  stopifnot(length(ids) == length(labels), !anyDuplicated(ids))
  ix <- match(ids, colnames(source))
  stopifnot(!anyNA(ix), identical(sex, as.character(source$type)[ix]))
  stopifnot(identical(unknown, is_unknown(source$sctype_classification[ix])))
  md <- data.table(cell = ids, sample = as.character(source$orig.ident)[ix], unknown)[!others]
  specs <- sample_specs(tissue)
  stopifnot(all(md$sample %in% vapply(specs, "[[", "", "project")))
  # Only subtract the app's viral/TE features from the host universe.
  excluded_features <- excluded_features[grepl("(^SoloTE-|-gp[0-9]+$)", excluded_features, ignore.case = TRUE)]
  rm(app, source)
  parts <- lapply(specs, function(s) read_library(tissue, s, md, excluded_features, length(specs)))
  audit <- rbindlist(lapply(parts, "[[", "audit"))
  libs <- sum(audit$used)
  stopifnot(libs > 0, sum(audit$unannotated) == coverage$n_unknown,
            sum(audit$annotated) == coverage$n_named)
  genes <- rbindlist(lapply(parts, "[[", "genes"))[, .(libraries = .N, mean_a = mean(mean_a),
    mean_u = mean(mean_u), detect_a = mean(detect_a), detect_u = mean(detect_u)), by = gene]
  genes <- genes[libraries == libs & pmax(detect_a, detect_u) >= 0.25]
  genes[, `:=`(tissue = tissue, log2_change = log2((mean_u + 1) / (mean_a + 1)),
    protein = grepl("^Rp[LS]", gene),
    rrna = grepl("^(pre-rRNA|[0-9]+([.][0-9]+)?SrRNA):", gene))]
  genes[, ribosomal := protein | rrna]
  setorder(genes, log2_change, gene)
  genes[log2_change < 0, rank_annotated := seq_len(.N)]
  setorder(genes, -log2_change, gene)
  genes[log2_change > 0, rank_unannotated := seq_len(.N)]
  # Label-symmetric abundance/detection matching measures effects across the
  # full eligible ribosomal set without selecting the strongest marker genes.
  abundance <- frank((genes$mean_a + genes$mean_u) / 2, ties.method = "average") / nrow(genes)
  prevalence <- frank((genes$detect_a + genes$detect_u) / 2, ties.method = "average") / nrow(genes)
  controls <- which(!genes$ribosomal & !grepl("^mRp[LS]", genes$gene))
  rp <- which(genes$ribosomal)
  stopifnot(length(controls) >= 20L, length(rp) > 0L)
  genes[, matched_win_rate := NA_real_]
  for (i in rp) {
    distance <- (abundance[controls] - abundance[i])^2 + (prevalence[controls] - prevalence[i])^2
    near <- controls[order(distance, genes$gene[controls])[seq_len(20L)]]
    diff <- genes$log2_change[i] - genes$log2_change[near]
    set(genes, i, "matched_win_rate", mean((diff > 0) + 0.5 * (diff == 0)))
  }
  list(coverage = coverage, libraries = audit, genes = genes)
}

if (from_ranks) {
  coverage <- fread(file.path(ranks_dir, "standard_app_coverage.tsv"))
  libraries <- fread(file.path(ranks_dir, "library_counts.tsv"))
  genes <- fread(file.path(ranks_dir, "ranked_host_genes.tsv"), na.strings = "NA")
} else {
  all_tissues <- lapply(tissues, function(t) {
    message("Standard ", t)
    analyze_tissue(t)
  })
  coverage <- rbindlist(lapply(all_tissues, "[[", "coverage"))
  libraries <- rbindlist(lapply(all_tissues, "[[", "libraries"))
  genes <- rbindlist(lapply(all_tissues, "[[", "genes"))
  fwrite(coverage, file.path(out, "standard_app_coverage.tsv"), sep = "\t")
  fwrite(libraries, file.path(out, "library_counts.tsv"), sep = "\t")
  fwrite(genes, file.path(out, "ranked_host_genes.tsv"), sep = "\t", na = "NA")
}
stopifnot(setequal(coverage[n_unknown > 0, tissue], unique(genes$tissue)))

# Summarize the two directions of the same within-tissue contrast.
top <- rbind(
  genes[rank_unannotated <= top_n, .(tissue, group = unannotated_label, rank = rank_unannotated,
    gene, protein, rrna, ribosomal, log2_change, mean_u, mean_a)],
  genes[rank_annotated <= top_n, .(tissue, group = "Annotated", rank = rank_annotated,
    gene, protein, rrna, ribosomal, log2_change, mean_u, mean_a)]
)
setorder(top, tissue, group, rank)
totals <- top[, .(ribosomal_n = sum(ribosomal), n = .N), by = .(tissue, group)]
stopifnot(all(totals$n == top_n), nrow(totals) == 2L * uniqueN(genes$tissue),
          !anyDuplicated(top[, .(tissue, group, rank)]))
summary <- dcast(totals, tissue ~ group, value.var = "ribosomal_n")
summary <- merge(summary, genes[ribosomal == TRUE, .(eligible_ribosomal_genes = .N,
  median_ribosomal_log2_change = median(log2_change),
  matched_rank_percent = 100 * mean(matched_win_rate)), by = tissue], by = "tissue")
summary <- merge(summary, libraries[used == TRUE, .(libraries = .N, n_unannotated = sum(unannotated),
  n_annotated = sum(annotated)), by = tissue], by = "tissue")
summary[, markers_per_group := top_n]
setcolorder(summary, c("tissue", unannotated_label, "Annotated", "markers_per_group"))
fwrite(summary, file.path(out, "tissue_summary.tsv"), sep = "\t")
fwrite(top, file.path(out, sprintf("top%d_markers.tsv", top_n)), sep = "\t")
difference <- summary[[unannotated_label]] - summary$Annotated
positive <- sum(difference > 0)
negative <- sum(difference < 0)
p <- if (positive + negative > 0)
  binom.test(positive, positive + negative, p = 0.5, alternative = "greater")$p.value else 1
writeLines(c(sprintf("%s has more ribosomal markers in %d tissues, fewer in %d and the same number in %d.",
  unannotated_label, positive, negative, sum(difference == 0)),
  sprintf("One-sided exact paired sign test across tissues with unequal counts gave P = %.7g.", p),
  "Each tissue contributes one comparison across the two annotation groups.",
  "Gene expression is 10,000 times raw UMI divided by the nucleus's full raw library size, including zeros.",
  "Within each library take separate nucleus means, then average the paired library means with equal weights.",
  "Rank unambiguous host genes detected in >=25% of either group by log2[(unannotated mean + 1)/(annotated mean + 1)].",
  sprintf("The top %d are the genes with the largest expression increases in each direction.", top_n),
  "The ribosomal panel comprises unambiguous RpL/RpS genes and cytoplasmic rRNA/pre-rRNA features.",
  "For the secondary rank score, compare each eligible ribosomal gene with its 20 nearest nonribosomal host genes",
  "in the joint percentile ranks of group-balanced mean expression and detection. The control pool excludes mitochondrial Rp genes.",
  "Each win counts as 1, ties count as 1/2, and each eligible ribosomal gene has equal weight.",
  sprintf("The sign test uses the ribosomal marker counts among the top %d genes in each group.", top_n),
  "Gut reference labels unk1 and unk2 are assigned cell types. Gut has no Standard unannotated group.",
  sprintf("%s is the display label for nuclei identified as unannotated by the tissue annotation. Expression determines the ranks.", unannotated_label)
), file.path(out, "methods.txt"))

levels_t <- rev(display_name(summary$tissue))
totals[, tissue_name := factor(display_name(tissue), levels = levels_t)]
totals[, group := factor(group, levels = c(unannotated_label, "Annotated"))]
summary[, tissue_name := factor(display_name(tissue), levels = levels_t)]
base <- theme_minimal(base_size = 12) +
  theme(panel.grid = element_blank(), plot.title = element_text(face = "bold", size = 13),
        plot.subtitle = element_text(size = 10, colour = "#455969"), axis.title.y = element_blank(),
        axis.text = element_text(colour = "#263949"), plot.margin = margin(7, 10, 5, 7))
cells_plot <- ggplot(totals, aes(group, tissue_name)) +
  geom_tile(aes(fill = ribosomal_n), width = .94, height = .89) +
  geom_text(aes(label = paste0(ribosomal_n, "/", n), colour = ribosomal_n >= .60 * n), size = 4.1) +
  scale_colour_manual(values = c("FALSE" = "#152B36","TRUE" = "white"), guide = "none") +
  scale_fill_gradient(low = "#EEF3F4", high = "#005357", limits = c(0,top_n), guide = "none") +
  scale_x_discrete(position = "top", expand = expansion(add = .51)) +
  scale_y_discrete(expand = expansion(add = .5)) +
  labs(title = sprintf("Ribosomal genes among the top %d", top_n), subtitle = "Top genes by expression increase in each group",
       x = NULL) + base
rank_plot <- ggplot(summary, aes(matched_rank_percent, tissue_name)) +
  geom_vline(xintercept = 50, colour = "#647884", linetype = "dashed") +
  geom_segment(aes(xend = 50, yend = tissue_name), colour = "#B0C3C5", linewidth = 1.1) +
  geom_point(colour = "#006D70", size = 3.25) +
  geom_text(aes(label = sprintf("%.0f%%", matched_rank_percent),
    hjust = ifelse(matched_rank_percent > 87, 1.22, -0.25)), vjust = -.7, size = 3.2) +
  scale_x_continuous(limits = c(0, 100), breaks = c(0, 25, 50, 75, 100)) +
  scale_y_discrete(expand = expansion(add = .5)) +
  labs(title = "Ribosomal genes across the full ranking", subtitle = "How often a ribosomal gene outranks a matched host gene",
       x = "Matched comparisons (%)") + base +
  theme(axis.text.y = element_blank(), panel.grid.major.x = element_line(colour = "#E9EEF0"))
figure <- (cells_plot | rank_plot) + plot_layout(widths = c(1,1.18)) +
  plot_annotation(title = "Ribosomal expression in unannotated nuclei",
    subtitle = "Standard filter  |  Paired comparisons within each of nine tissues",
    caption = "Gene ranks use expression differences between unannotated and annotated nuclei from the same libraries.\nThe dashed line marks equal ranks. The panel includes RpL/RpS proteins and cytoplasmic rRNA or pre-rRNA.",
    theme = theme(plot.title = element_text(face = "bold", size = 19, colour = "#172F40"),
      plot.subtitle = element_text(size = 12, colour = "#455969"),
      plot.caption = element_text(size = 9, hjust = 0, colour = "#455969"),
      plot.margin = margin(14, 18, 10, 18)))
ggsave(file.path(out, "standard_marker_enrichment.png"), figure, width = 11.2, height = 6.2, dpi = 175)
ggsave(file.path(out, "standard_marker_enrichment.pdf"), figure, width = 11.2, height = 6.2,
       device = grDevices::cairo_pdf)
