# ==============================================================================
# Whole-Body Differential Expression Model (Nora virus & Drosophila A virus)
# Reproduces: Upstream DEG tables (data/NV_results.rds, data/DAV_results.rds)
#             used to generate Figs. 4a-b (via code/20.1_volcano_plot_body_for_NV_DAV.R)
#             and gene lists for Figs. S21-S22 (FlyEnrichr GO enrichment).
#
# Required input files & sources:
#   1. all_samples_subfamily.RData (full 17,545-gene Harmony-integrated
#      whole-body Seurat object, n = 127,793 nuclei)
#      -> Regenerate upstream by running code/2_body.R on the whole-body SoloTE
#         count matrices archived on Zenodo: https://zenodo.org/records/21018118
#   2. data/drosophila_celltypes_markers.txt (included in this repository)
#
# Note: Precomputed outputs (data/NV_results.rds and data/DAV_results.rds) are
#       already included in this repository so Figs. 4a-b can be reproduced
#       directly via code/20.1_volcano_plot_body_for_NV_DAV.R without rerunning
#       this script.
# ==============================================================================

library(Seurat)

# Load the precomputed body Seurat object with Harmony embeddings.
load(file = "all_samples_subfamily.RData")
scRNAseq_data_v.harmony <- ScaleData(scRNAseq_data_v.harmony)

# Recompute UMAP, neighbors, and clusters from the existing Harmony reduction.
set.seed(123) 
scRNAseq_data_v.harmony <- scRNAseq_data_v.harmony %>%
  RunUMAP(reduction = 'harmony', dims = 1:40) %>%
  FindNeighbors(reduction = "harmony", dims = 1:40) %>%
  FindClusters(resolution = 0.5)


DimPlot(scRNAseq_data_v.harmony, reduction = 'umap', group.by = 'type')

scRNAseq_data.markers <- FindAllMarkers(scRNAseq_data_v.harmony, only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.25)
scRNAseq_data.markers %>%
  group_by(cluster) %>%
  slice_max(n = 2, order_by = avg_log2FC)

scRNAseq_data.markers %>%
  group_by(cluster) %>%
  top_n(n = 300, wt = avg_log2FC) -> top10_59

DimPlot(scRNAseq_data_v.harmony, reduction = 'umap', split.by = 'type', label=T)


markers <- read.csv("filtered_drosophila_celltypes_markers.txt", header = T, sep = "\t")

markers <- filter(markers, tissue=="body")
markers$tissue <- NULL

if (!exists("gs_list")) gs_list <- list()
# Build the positive marker-gene list for ScType.
gs_list$gs_positive <- split(markers$markers, markers$celltype)

# Clean up marker lists so each cell type has unique markers.
gs_list$gs_positive <- lapply(gs_list$gs_positive, \(v) sort(unique(v)))

# Optional check of the marker list before scoring.
#gs_list$gs_positive

source("https://raw.githubusercontent.com/IanevskiAleksandr/sc-type/master/R/sctype_score_.R")
#library(sctype)


# Use the scaled expression matrix as input for ScType.
scRNAseqCount <- as.matrix(scRNAseq_data_v.harmony@assays$RNA$scale.data)

# Score clusters against the marker lists with ScType.
es.max <- sctype_score(scRNAseqData = scRNAseqCount, scaled = TRUE, gs = gs_list$gs_positive, gs2 = NULL)


# Pick the top ScType label for each Seurat cluster.
cL_resutls <- do.call("rbind", lapply(unique(scRNAseq_data_v.harmony@meta.data$seurat_clusters), function(cl){
  es.max.cl = sort(rowSums(es.max[ ,rownames(scRNAseq_data_v.harmony@meta.data[scRNAseq_data_v.harmony@meta.data$seurat_clusters==cl, ])]), decreasing = !0)
  head(data.frame(cluster = cl, type = names(es.max.cl), scores = es.max.cl, ncells = sum(scRNAseq_data_v.harmony@meta.data$seurat_clusters==cl)), 10)
}))
sctype_scores <- cL_resutls %>% group_by(cluster) %>% top_n(n = 1, wt = scores)  

# Mark weak ScType assignments as unannotated.
sctype_scores$type[as.numeric(as.character(sctype_scores$scores)) < sctype_scores$ncells/4] <- "unannotated"


scRNAseq_data_v.harmony@meta.data$sctype_classification = ""
for(j in unique(sctype_scores$cluster)){
  cl_type = sctype_scores[sctype_scores$cluster==j,]; 
  scRNAseq_data_v.harmony@meta.data$sctype_classification[scRNAseq_data_v.harmony@meta.data$seurat_clusters == j] = as.character(cl_type$type[1])
}

DimPlot(scRNAseq_data_v.harmony, reduction = "umap", label = T, repel = TRUE, group.by = 'sctype_classification')+NoLegend()   
scRNAseq_data_v.harmony[["RNA"]]$scale.data <- NULL 



# Pull Nora virus and DAV expression into metadata and convert them to infection labels.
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


n_genes <- nrow(count_norm)
gene_names <- rownames(count_norm)
if (is.null(gene_names)) gene_names <- paste0("gene", seq_len(n_genes))

# Preallocate one row per gene for the ANCOVA terms and interaction p-values.
assoc_results <- data.frame(
  gene           = gene_names,
  NV             = rep(NA_real_, n_genes),
  DAV            = rep(NA_real_, n_genes),
  sex            = rep(NA_real_, n_genes),
  clusters       = rep(NA_real_, n_genes),
  NV_clusters    = rep(NA_real_, n_genes),
  DAV_clusters   = rep(NA_real_, n_genes),
  stringsAsFactors = FALSE
)

for (i in seq_len(n_genes)) {
  # Build a small per-gene table for the model.
  data <- cbind.data.frame(
    gene       = as.numeric(t(count_norm[i, ])),
    replicates = df_metadata$replicates,
    sex        = df_metadata$sex,
    clusters   = df_metadata$clusters,
    NV         = df_metadata$NV,
    DAV        = df_metadata$DAV
  )
  colnames(data) <- c("gene","replicates","sex","clusters","NV","DAV")
  data$replicates <- as.factor(data$replicates)
  data$sex        <- as.factor(data$sex)
  data$clusters   <- as.factor(data$clusters)
  
  # Fit the model and leave NA values for genes where the model fails.
  ancova_model <- try(aov(gene ~ NV + DAV + sex + clusters +
                            NV:clusters + DAV:clusters,
                          data = data),
                      silent = TRUE)
  if (inherits(ancova_model, "try-error")) {
    if (i %% 100 == 0) message("processed ", i, " / ", n_genes, " (model failed)")
    next
  }
  
  d <- try(Anova(ancova_model, type = "III"), silent = TRUE)
  if (inherits(d, "try-error")) {
    if (i %% 100 == 0) message("processed ", i, " / ", n_genes, " (Anova failed)")
    next
  }
  
  # Store the p-values for main effects and virus-by-cluster interactions.
  p <- setNames(d$`Pr(>F)`, rownames(d))
  assoc_results[i, c("NV","DAV","sex","clusters","NV_clusters","DAV_clusters")] <- c(
    NV           = as.numeric(p["NV"]),
    DAV          = as.numeric(p["DAV"]),
    sex          = as.numeric(p["sex"]),
    clusters     = as.numeric(p["clusters"]),
    NV_clusters  = as.numeric(p["NV:clusters"]),
    DAV_clusters = as.numeric(p["DAV:clusters"])
  )
  
  if (i %% 100 == 0) message("processed ", i, " / ", n_genes)
}

# Adjust each model term across genes while keeping failed tests as NA.
assoc_results$NV_padj           <- p.adjust(assoc_results$NV,           method = "BH")
assoc_results$DAV_padj          <- p.adjust(assoc_results$DAV,          method = "BH")
assoc_results$sex_padj          <- p.adjust(assoc_results$sex,          method = "BH")
assoc_results$clusters_padj     <- p.adjust(assoc_results$clusters,     method = "BH")
assoc_results$NV_clusters_padj  <- p.adjust(assoc_results$NV_clusters,  method = "BH")
assoc_results$DAV_clusters_padj <- p.adjust(assoc_results$DAV_clusters, method = "BH")




# Calculate Nora virus log2 fold change from normalized counts.
conditions <- as.data.frame(df_metadata$NV)
conditions <- t(conditions)
conditions <- as.factor(conditions)

conditionsLevel<-levels(conditions)
dataCon1=count_norm[,c(which(conditions==conditionsLevel[1]))]
dataCon2=count_norm[,c(which(conditions==conditionsLevel[2]))]
foldChanges=log2(rowMeans(dataCon2)/rowMeans(dataCon1))

NV_results <- cbind(foldChanges,assoc_results)
rownames(NV_results)=rownames(count_norm)
NV_results$gene <- row.names(NV_results)
NV_results$foldChanges<- round(NV_results$foldChanges,2)

#NV_results$gene[NV_results$gene == 'JX220408.1-Nora-virus-isolate-FR1'] <- 'NV'
#NV_results <- NV_results[!(row.names(NV_results) %in% c("JX220408.1-Nora-virus-isolate-FR1")),]
#NV_results <- NV_results[!(row.names(NV_results) %in% c("Mf")),]


# Keep significant Nora virus genes using the adjusted p-value and fold-change cutoffs.
sig_res_anova <- dplyr::filter(NV_results, padj < 0.05, abs(foldChanges)>0.5) %>%
  dplyr::arrange(padj)

#write.csv(sig_res_anova, "DEGsUV_controlling_cluster.csv", quote=F, row.names = T,col.names = T)
NV_results[NV_results == -Inf] <- NA
NV_results <- na.omit(NV_results)


# Calculate DAV log2 fold change from normalized counts.
conditions <- as.data.frame(df_metadata$DAV)
conditions <- t(conditions)
conditions <- as.factor(conditions)

conditionsLevel<-levels(conditions)
dataCon1=count_norm[,c(which(conditions==conditionsLevel[1]))]
dataCon2=count_norm[,c(which(conditions==conditionsLevel[2]))]
foldChanges=log2(rowMeans(dataCon2)/rowMeans(dataCon1))

DAV_results <- cbind(foldChanges,assoc_results)
rownames(DAV_results)=rownames(count_norm)
DAV_results$gene <- row.names(DAV_results)
DAV_results$foldChanges<- round(DAV_results$foldChanges,2)

#DAV_results$gene[DAV_results$gene == 'JX220408.1-Nora-virus-isolate-FR1'] <- 'DAV'
#DAV_results <- DAV_results[!(row.names(DAV_results) %in% c("JX220408.1-Nora-virus-isolate-FR1")),]
#DAV_results <- DAV_results[!(row.names(DAV_results) %in% c("Mf")),]


# Keep significant DAV genes using the adjusted p-value and fold-change cutoffs.
sig_res_anova <- dplyr::filter(DAV_results, padj < 0.05, abs(foldChanges)>0.5) %>%
  dplyr::arrange(padj)

#write.csv(sig_res_anova, "DEGsUV_controlling_cluster.csv", quote=F, row.names = T,col.names = T)
DAV_results[DAV_results == -Inf] <- NA
DAV_results <- na.omit(DAV_results)





