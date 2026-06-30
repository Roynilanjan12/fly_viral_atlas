# Run one of the tissue-processing scripts first, then use this to compare piRNA-pathway genes by infection group.

library(tidyverse)

# Pull Nora virus and DAV expression into metadata and convert them to infected/uninfected labels.
coldata <- scRNAseq_data_v.harmony@meta.data
coldata$barcodes <- rownames(coldata)
NV<- FetchData(scRNAseq_data_v.harmony, vars = c('Nora-gp2'), layer = "data")
DAV<- FetchData(scRNAseq_data_v.harmony, vars = c('DAV-gp1'), layer = "data")
colnames(NV) <- c('NV_Expression')
colnames(DAV) <- c('DAV_Expression')
NV$barcodes <- rownames(NV)
DAV$barcodes <- rownames(DAV)
v <- cbind(NV,DAV)
v$barcodes<-NULL
v$barcodes<-NULL
v$barcodes <- rownames(v)
df_metadata <- merge(x=coldata,y=v,by="barcodes",all=TRUE)
df_metadata$nCount_RNA <- NULL
df_metadata$nFeature_RNA <- NULL
df_metadata$mito.percent <- NULL
df_metadata$RNA_snn_res.0.5 <- NULL
df_metadata$seurat_clusters <- NULL
colnames(df_metadata) <- c("barcodes","replicates","sex", "clusters", "NV", "DAV")
df_metadata$NV <- as.numeric(df_metadata$NV > 0)
df_metadata$NV <- as.factor(df_metadata$NV)
df_metadata$DAV <- as.numeric(df_metadata$DAV > 0)
df_metadata$DAV <- as.factor(df_metadata$DAV)
rownames(df_metadata) <- df_metadata$barcodes

count_norm <- scRNAseq_data_v.harmony@assays$RNA$data
#count_norm <- as.data.frame(count_norm)
#count_norm <- count_norm+0.01
ordering <- colnames(count_norm)
df_metadata <- df_metadata[match(ordering, df_metadata$barcodes),]

all(colnames(count_norm) %in% rownames(df_metadata))
all(colnames(count_norm) == rownames(df_metadata))

# Check that both virus-status columns were created before adding them to the Seurat object.
stopifnot(all(c("NV","DAV") %in% colnames(df_metadata)))

# Align virus status to Seurat barcodes before adding it to metadata.
to_add <- df_metadata[rownames(scRNAseq_data_v.harmony@meta.data), c("NV","DAV")]

# Optional conversion if the virus-status columns need numeric coding.
#to_add$NV  <- as.integer(to_add$NV)
#to_add$DAV <- as.integer(to_add$DAV)

# Attach the virus-status metadata to the Seurat object.
scRNAseq_data_v.harmony <- Seurat::AddMetaData(scRNAseq_data_v.harmony, metadata = to_add)

# Check that virus-status metadata was added correctly.
head(scRNAseq_data_v.harmony@meta.data[, c("NV","DAV")])
sum(is.na(scRNAseq_data_v.harmony@meta.data$NV))  # how many barcodes didn't match
sum(is.na(scRNAseq_data_v.harmony@meta.data$DAV))

library(Seurat)
library(dplyr)
library(tidyr)
library(ggplot2)

# Convert virus-status columns into factors before defining infection groups.
md <- scRNAseq_data_v.harmony@meta.data
md$NV  <- droplevels(factor(md$NV))
md$DAV <- droplevels(factor(md$DAV))

# Define uninfected, Nora-only, DAV-only, and co-infected cell groups.
cells_uninfected <- rownames(md)[!is.na(md$NV) & !is.na(md$DAV) & md$NV == "0" & md$DAV == "0"]
cells_NV_only    <- rownames(md)[!is.na(md$NV) & !is.na(md$DAV) & md$NV == "1" & md$DAV == "0"]
cells_DAV_only   <- rownames(md)[!is.na(md$NV) & !is.na(md$DAV) & md$NV == "0" & md$DAV == "1"]
cells_both       <- rownames(md)[!is.na(md$NV) & !is.na(md$DAV) & md$NV == "1" & md$DAV == "1"]

# Downsample groups evenly so piRNA expression summaries are not driven by group size.
n_each <- min(length(cells_uninfected), length(cells_NV_only),
              length(cells_DAV_only), length(cells_both))
if (n_each == 0) stop("At least one group has zero cells; cannot downsample equally.")

set.seed(123)
keep_uninfected <- sample(cells_uninfected, n_each)
keep_NV_only    <- sample(cells_NV_only,    n_each)
keep_DAV_only   <- sample(cells_DAV_only,   n_each)
keep_both       <- sample(cells_both,       n_each)

cells_keep <- c(keep_uninfected, keep_NV_only, keep_DAV_only, keep_both)

# Store infection group labels before subsetting the object.
grp <- rep(NA_character_, nrow(md))
names(grp) <- rownames(md)
grp[cells_uninfected] <- "Uninfected"
grp[cells_NV_only]    <- "NV_only"
grp[cells_DAV_only]   <- "DAV_only"
grp[cells_both]       <- "Both"
scRNAseq_data_v.harmony$infection_group <- factor(grp, levels = c("Uninfected","DAV_only","NV_only","Both"))

# Keep the balanced cell set for piRNA gene summaries.
scRNAseq_data_v.harmony_ds <- subset(scRNAseq_data_v.harmony, cells = cells_keep)

# Confirm the downsampled groups have the expected sizes.
table(scRNAseq_data_v.harmony_ds$infection_group)

# Choose the piRNA-pathway genes to compare across the balanced infection groups.
#genes <- c("piwi","armi","vret","tj","Hen1","AGO3","AGO1","aub","squ","vas", "Dcr-2", "AGO2")
#genes <- c("piwi","armi","vret","tj","Hen1","AGO3","AGO1","aub","squ","vas", "Dcr-2", "AGO2")
genes <- c("Hen1","AGO3","AGO1", "Dcr-2", "AGO2")
#genes <- c("Dcr-2", "AGO2")
obj <- scRNAseq_data_v.harmony_ds

# Split the balanced object by infection group.
uninfected <- subset(x = obj, subset = infection_group == "Uninfected")
DAV        <- subset(x = obj, subset = infection_group == "DAV_only")
NV         <- subset(x = obj, subset = infection_group == "NV_only")
Both       <- subset(x = obj, subset = infection_group == "Both")

# Fetch expression values and label each infection condition.
df_uninfected <- FetchData(uninfected, vars = genes, layer = "data"); df_uninfected$condition <- "Uninfected cells"
df_DAV        <- FetchData(DAV,        vars = genes, layer = "data"); df_DAV$condition        <- "Drosophila A virus"
df_NV         <- FetchData(NV,         vars = genes, layer = "data"); df_NV$condition         <- "Nora virus"
df_Both       <- FetchData(Both,       vars = genes, layer = "data"); df_Both$condition       <- "Both"

df <- rbind(df_uninfected, df_DAV, df_NV, df_Both)

# Reshape expression data and keep cells with detectable expression for these genes.
df_long <- df %>%
  pivot_longer(cols = all_of(genes), names_to = "gene", values_to = "expr") %>%
  filter(!is.na(expr) & expr > 0)

# Summarize positive expression with the mean and standard error.
mean_data   <- aggregate(expr ~ condition + gene, data = df_long, FUN = mean)
stderr_data <- aggregate(expr ~ condition + gene, data = df_long, FUN = function(x) sd(x)/sqrt(length(x)))

plot_data <- merge(mean_data, stderr_data, by = c("condition","gene")) %>%
  arrange(gene)

# Set factor order so the plot appears in the intended order.
plot_data$condition <- factor(plot_data$condition,
                              levels = c("Uninfected cells","Nora virus","Drosophila A virus","Both"))
plot_data$gene <- factor(plot_data$gene, levels = genes)

# Plot mean expression by infection group, with the co-infected group in black.
xints <- if (length(levels(plot_data$gene)) > 1)
  seq(1.5, length(levels(plot_data$gene)) - 0.5, by = 1) else numeric(0)

ggplot(plot_data, aes(x = gene, y = expr.x, color = condition)) +
  { if (length(xints)) geom_vline(xintercept = xints, color = "black", linewidth = 0.5) } +
  geom_point(position = position_dodge(width = 0.6), size = 1.5) +
  geom_errorbar(aes(ymin = expr.x - expr.y, ymax = expr.x + expr.y),
                width = 0.5, position = position_dodge(width = 0.6)) +
  labs(x = "", y = "Mean counts") +
  theme_bw() +
  theme(text = element_text(size = 25),
        axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5),
        panel.border = element_rect(color = "black", fill = NA, linewidth = 1),
        plot.background = element_rect(color = "black", fill = NA, linewidth = 1)) +
  scale_color_manual(values = c(
    "Uninfected cells" = "#999999",
    "Drosophila A virus" = "red",
    "Nora virus"  = "blue",
    "Both"= "black"   # <-- Both in black
  ))


library(dplyr)
library(tidyr)
library(ggplot2)

# Use only cells with detectable expression for the summary.
df_long <- df %>%
  pivot_longer(cols = all_of(genes), names_to = "gene", values_to = "expr") %>%
  filter(!is.na(expr) & expr > 0)

# Calculate mean expression plus SD, SEM, and confidence intervals for expressed cells.
mean_data <- aggregate(expr ~ condition + gene, data = df_long, FUN = mean)
sd_data   <- aggregate(expr ~ condition + gene, data = df_long, FUN = sd)
n_data    <- aggregate(expr ~ condition + gene, data = df_long, FUN = length)

names(mean_data)[3] <- "mean_expr"
names(sd_data)[3]   <- "sd_expr"
names(n_data)[3]    <- "n"

plot_data <- merge(mean_data, sd_data, by = c("condition","gene"))
plot_data <- merge(plot_data,  n_data,  by = c("condition","gene"))
plot_data$sem  <- plot_data$sd_expr / sqrt(pmax(plot_data$n, 1))
plot_data$ci95 <- qt(0.975, df = pmax(plot_data$n - 1, 1)) * plot_data$sem

# Choose which error range to draw in the final plot.
err_metric <- "ci95"
plot_data$err <- switch(err_metric,
                        sd   = plot_data$sd_expr,
                        sem  = plot_data$sem,
                        ci95 = plot_data$ci95)

# Set factor order before plotting.
plot_data$condition <- factor(plot_data$condition,
                              levels = c("Uninfected cells","Nora virus","Drosophila A virus","Both"))
plot_data$gene <- factor(plot_data$gene, levels = genes)

# Add separators between genes in the final plot.
xints <- if (length(levels(plot_data$gene)) > 1)
  seq(1.5, length(levels(plot_data$gene)) - 0.5, by = 1) else numeric(0)

# Plot mean expression with the selected error range.
ggplot(plot_data, aes(x = gene, y = mean_expr, color = condition)) +
  { if (length(xints)) geom_vline(xintercept = xints, color = "black", linewidth = 0.5) } +
  geom_point(position = position_dodge(width = 0.6), size = 1.8) +
  geom_errorbar(aes(ymin = mean_expr - err, ymax = mean_expr + err),
                width = 0.5, position = position_dodge(width = 0.6), linewidth = 0.6) +
  labs(x = "", y = "Mean counts") +
  theme_bw() +
  theme(text = element_text(size = 30),
        axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5),
        panel.border = element_rect(color = "black", fill = NA, linewidth = 1),
        plot.background = element_rect(color = "black", fill = NA, linewidth = 1)) +
  scale_color_manual(values = c(
    "Uninfected cells"   = "#999999",
    "Drosophila A virus" = "red",
    "Nora virus"  = "blue",
    "Both"= "black"
  ))
