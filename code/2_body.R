# Process twelve whole-body samples (six female, six male) through QC, annotation, CPM summaries, and DEG exports.

# Before running, set your working directory to the folder where your data is stored,
# e.g. setwd("/Volumes/Crucial_X6/FCA"). All file paths below are written relative to it.
library(Seurat)
library(tidyverse)
library(ggplot2)
library(BiocParallel)
library(readxl)
library(SeuratWrappers)
library(car)
library(monocle)
library(SCpubr)
library(harmony)
library(Matrix)
library(decontX)
library(scDblFinder)
library(SingleCellExperiment)

# Each SoloTE matrix is doublet-filtered with scDblFinder and converted into a Seurat sample object; decontX ambient-RNA correction is available just below but left commented out.

raw_mtx <- readMM('body/SoloTE_body_female_sample1/body_female_sample1_SoloTE_output/body_female_sample1_subfamilytes_MATRIX/filtered/matrix.mtx')
genes <- read.csv('body/SoloTE_body_female_sample1/body_female_sample1_SoloTE_output/body_female_sample1_subfamilytes_MATRIX/filtered/features.tsv', sep = '\t', header = F) 
barcodes<- read.csv('body/SoloTE_body_female_sample1/body_female_sample1_SoloTE_output/body_female_sample1_subfamilytes_MATRIX/filtered/barcodes.tsv', sep = '\t', header = F) 

#raw_mtx<- t(raw_mtx)
rownames(raw_mtx) <- genes[,1] # attach gene_ids
colnames(raw_mtx) <- barcodes[,1]

sce <- SingleCellExperiment(
  assays = list(counts = raw_mtx)
)
set.seed(100)
#sce <- decontX(sce)   # uncomment to run decontX, the ambient RNA correction tool
sce <- scDblFinder(sce)
sce <- sce[, sce$scDblFinder.class == "singlet"]

sdata.1 <- CreateSeuratObject(round(decontXcounts(sce)), project = "F-1",min.cells = 3, min.features = 200)

raw_mtx <- readMM('body/SoloTE_body_female_sample2/body_female_sample2_SoloTE_output/body_female_sample2_subfamilytes_MATRIX/filtered/matrix.mtx')
genes <- read.csv('body/SoloTE_body_female_sample2/body_female_sample2_SoloTE_output/body_female_sample2_subfamilytes_MATRIX/filtered/features.tsv', sep = '\t', header = F) 
barcodes<- read.csv('body/SoloTE_body_female_sample2/body_female_sample2_SoloTE_output/body_female_sample2_subfamilytes_MATRIX/filtered/barcodes.tsv', sep = '\t', header = F) 

#raw_mtx<- t(raw_mtx)
rownames(raw_mtx) <- genes[,1] # attach gene_ids
colnames(raw_mtx) <- barcodes[,1]

sce <- SingleCellExperiment(
  assays = list(counts = raw_mtx)
)
set.seed(100)
#sce <- decontX(sce)   # uncomment to run decontX, the ambient RNA correction tool
sce <- scDblFinder(sce)
sce <- sce[, sce$scDblFinder.class == "singlet"]

sdata.2 <- CreateSeuratObject(round(decontXcounts(sce)), project = "F-2",min.cells = 3, min.features = 200)

raw_mtx <- readMM('body/SoloTE_body_female_sample3/body_female_sample3_SoloTE_output/body_female_sample3_subfamilytes_MATRIX/filtered/matrix.mtx')
genes <- read.csv('body/SoloTE_body_female_sample3/body_female_sample3_SoloTE_output/body_female_sample3_subfamilytes_MATRIX/filtered/features.tsv', sep = '\t', header = F) 
barcodes<- read.csv('body/SoloTE_body_female_sample3/body_female_sample3_SoloTE_output/body_female_sample3_subfamilytes_MATRIX/filtered/barcodes.tsv', sep = '\t', header = F) 

#raw_mtx<- t(raw_mtx)
rownames(raw_mtx) <- genes[,1] # attach gene_ids
colnames(raw_mtx) <- barcodes[,1]

sce <- SingleCellExperiment(
  assays = list(counts = raw_mtx)
)
set.seed(100)
#sce <- decontX(sce)   # uncomment to run decontX, the ambient RNA correction tool
sce <- scDblFinder(sce)
sce <- sce[, sce$scDblFinder.class == "singlet"]

sdata.3 <- CreateSeuratObject(round(decontXcounts(sce)), project = "F-3",min.cells = 3, min.features = 200)

raw_mtx <- readMM('body/SoloTE_body_female_sample4/body_female_sample4_SoloTE_output/body_female_sample4_subfamilytes_MATRIX/filtered/matrix.mtx')
genes <- read.csv('body/SoloTE_body_female_sample4/body_female_sample4_SoloTE_output/body_female_sample4_subfamilytes_MATRIX/filtered/features.tsv', sep = '\t', header = F) 
barcodes<- read.csv('body/SoloTE_body_female_sample4/body_female_sample4_SoloTE_output/body_female_sample4_subfamilytes_MATRIX/filtered/barcodes.tsv', sep = '\t', header = F) 

#raw_mtx<- t(raw_mtx)
rownames(raw_mtx) <- genes[,1] # attach gene_ids
colnames(raw_mtx) <- barcodes[,1]

sce <- SingleCellExperiment(
  assays = list(counts = raw_mtx)
)
set.seed(100)
#sce <- decontX(sce)   # uncomment to run decontX, the ambient RNA correction tool
sce <- scDblFinder(sce)
sce <- sce[, sce$scDblFinder.class == "singlet"]

sdata.4 <- CreateSeuratObject(round(decontXcounts(sce)), project = "F-4",min.cells = 3, min.features = 200)

raw_mtx <- readMM('body/SoloTE_body_female_sample5/body_female_sample5_SoloTE_output/body_female_sample5_subfamilytes_MATRIX/filtered/matrix.mtx')
genes <- read.csv('body/SoloTE_body_female_sample5/body_female_sample5_SoloTE_output/body_female_sample5_subfamilytes_MATRIX/filtered/features.tsv', sep = '\t', header = F) 
barcodes<- read.csv('body/SoloTE_body_female_sample5/body_female_sample5_SoloTE_output/body_female_sample5_subfamilytes_MATRIX/filtered/barcodes.tsv', sep = '\t', header = F) 

#raw_mtx<- t(raw_mtx)
rownames(raw_mtx) <- genes[,1] # attach gene_ids
colnames(raw_mtx) <- barcodes[,1]

sce <- SingleCellExperiment(
  assays = list(counts = raw_mtx)
)
set.seed(100)
#sce <- decontX(sce)   # uncomment to run decontX, the ambient RNA correction tool
sce <- scDblFinder(sce)
sce <- sce[, sce$scDblFinder.class == "singlet"]

sdata.5 <- CreateSeuratObject(round(decontXcounts(sce)), project = "F-5",min.cells = 3, min.features = 200)

raw_mtx <- readMM('body/SoloTE_body_female_sample6/body_female_sample6_SoloTE_output/body_female_sample6_subfamilytes_MATRIX/filtered/matrix.mtx')
genes <- read.csv('body/SoloTE_body_female_sample6/body_female_sample6_SoloTE_output/body_female_sample6_subfamilytes_MATRIX/filtered/features.tsv', sep = '\t', header = F) 
barcodes<- read.csv('body/SoloTE_body_female_sample6/body_female_sample6_SoloTE_output/body_female_sample6_subfamilytes_MATRIX/filtered/barcodes.tsv', sep = '\t', header = F) 

#raw_mtx<- t(raw_mtx)
rownames(raw_mtx) <- genes[,1] # attach gene_ids
colnames(raw_mtx) <- barcodes[,1]

sce <- SingleCellExperiment(
  assays = list(counts = raw_mtx)
)
set.seed(100)
#sce <- decontX(sce)   # uncomment to run decontX, the ambient RNA correction tool
sce <- scDblFinder(sce)
sce <- sce[, sce$scDblFinder.class == "singlet"]

sdata.6 <- CreateSeuratObject(round(decontXcounts(sce)), project = "F-6",min.cells = 3, min.features = 200)

raw_mtx <- readMM('body/SoloTE_body_male_sample1/body_male_sample1_SoloTE_output/body_male_sample1_subfamilytes_MATRIX/filtered/matrix.mtx')
genes <- read.csv('body/SoloTE_body_male_sample1/body_male_sample1_SoloTE_output/body_male_sample1_subfamilytes_MATRIX/filtered/features.tsv', sep = '\t', header = F) 
barcodes<- read.csv('body/SoloTE_body_male_sample1/body_male_sample1_SoloTE_output/body_male_sample1_subfamilytes_MATRIX/filtered/barcodes.tsv', sep = '\t', header = F) 

#raw_mtx<- t(raw_mtx)
rownames(raw_mtx) <- genes[,1] # attach gene_ids
colnames(raw_mtx) <- barcodes[,1]

sce <- SingleCellExperiment(
  assays = list(counts = raw_mtx)
)
set.seed(100)
#sce <- decontX(sce)   # uncomment to run decontX, the ambient RNA correction tool
sce <- scDblFinder(sce)
sce <- sce[, sce$scDblFinder.class == "singlet"]

sdata.7 <- CreateSeuratObject(round(decontXcounts(sce)), project = "M-1",min.cells = 3, min.features = 200)

raw_mtx <- readMM('body/SoloTE_body_male_sample2/body_male_sample2_SoloTE_output/body_male_sample2_subfamilytes_MATRIX/filtered/matrix.mtx')
genes <- read.csv('body/SoloTE_body_male_sample2/body_male_sample2_SoloTE_output/body_male_sample2_subfamilytes_MATRIX/filtered/features.tsv', sep = '\t', header = F) 
barcodes<- read.csv('body/SoloTE_body_male_sample2/body_male_sample2_SoloTE_output/body_male_sample2_subfamilytes_MATRIX/filtered/barcodes.tsv', sep = '\t', header = F) 

#raw_mtx<- t(raw_mtx)
rownames(raw_mtx) <- genes[,1] # attach gene_ids
colnames(raw_mtx) <- barcodes[,1]

sce <- SingleCellExperiment(
  assays = list(counts = raw_mtx)
)
set.seed(100)
#sce <- decontX(sce)   # uncomment to run decontX, the ambient RNA correction tool
sce <- scDblFinder(sce)
sce <- sce[, sce$scDblFinder.class == "singlet"]

sdata.8 <- CreateSeuratObject(round(decontXcounts(sce)), project = "M-2",min.cells = 3, min.features = 200)

raw_mtx <- readMM('body/SoloTE_body_male_sample3/body_male_sample3_SoloTE_output/body_male_sample3_subfamilytes_MATRIX/filtered/matrix.mtx')
genes <- read.csv('body/SoloTE_body_male_sample3/body_male_sample3_SoloTE_output/body_male_sample3_subfamilytes_MATRIX/filtered/features.tsv', sep = '\t', header = F) 
barcodes<- read.csv('body/SoloTE_body_male_sample3/body_male_sample3_SoloTE_output/body_male_sample3_subfamilytes_MATRIX/filtered/barcodes.tsv', sep = '\t', header = F) 

#raw_mtx<- t(raw_mtx)
rownames(raw_mtx) <- genes[,1] # attach gene_ids
colnames(raw_mtx) <- barcodes[,1]

sce <- SingleCellExperiment(
  assays = list(counts = raw_mtx)
)
set.seed(100)
#sce <- decontX(sce)   # uncomment to run decontX, the ambient RNA correction tool
sce <- scDblFinder(sce)
sce <- sce[, sce$scDblFinder.class == "singlet"]

sdata.9 <- CreateSeuratObject(round(decontXcounts(sce)), project = "M-3",min.cells = 3, min.features = 200)

raw_mtx <- readMM('body/SoloTE_body_male_sample4/body_male_sample4_SoloTE_output/body_male_sample4_subfamilytes_MATRIX/filtered/matrix.mtx')
genes <- read.csv('body/SoloTE_body_male_sample4/body_male_sample4_SoloTE_output/body_male_sample4_subfamilytes_MATRIX/filtered/features.tsv', sep = '\t', header = F) 
barcodes<- read.csv('body/SoloTE_body_male_sample4/body_male_sample4_SoloTE_output/body_male_sample4_subfamilytes_MATRIX/filtered/barcodes.tsv', sep = '\t', header = F) 

#raw_mtx<- t(raw_mtx)
rownames(raw_mtx) <- genes[,1] # attach gene_ids
colnames(raw_mtx) <- barcodes[,1]

sce <- SingleCellExperiment(
  assays = list(counts = raw_mtx)
)
set.seed(100)
#sce <- decontX(sce)   # uncomment to run decontX, the ambient RNA correction tool
sce <- scDblFinder(sce)
sce <- sce[, sce$scDblFinder.class == "singlet"]

sdata.10 <- CreateSeuratObject(round(decontXcounts(sce)), project = "M-4",min.cells = 3, min.features = 200)

raw_mtx <- readMM('body/SoloTE_body_male_sample5/body_male_sample5_SoloTE_output/body_male_sample5_subfamilytes_MATRIX/filtered/matrix.mtx')
genes <- read.csv('body/SoloTE_body_male_sample5/body_male_sample5_SoloTE_output/body_male_sample5_subfamilytes_MATRIX/filtered/features.tsv', sep = '\t', header = F) 
barcodes<- read.csv('body/SoloTE_body_male_sample5/body_male_sample5_SoloTE_output/body_male_sample5_subfamilytes_MATRIX/filtered/barcodes.tsv', sep = '\t', header = F) 

#raw_mtx<- t(raw_mtx)
rownames(raw_mtx) <- genes[,1] # attach gene_ids
colnames(raw_mtx) <- barcodes[,1]

sce <- SingleCellExperiment(
  assays = list(counts = raw_mtx)
)
set.seed(100)
#sce <- decontX(sce)   # uncomment to run decontX, the ambient RNA correction tool
sce <- scDblFinder(sce)
sce <- sce[, sce$scDblFinder.class == "singlet"]

sdata.11 <- CreateSeuratObject(round(decontXcounts(sce)), project = "M-5",min.cells = 3, min.features = 200)

raw_mtx <- readMM('body/SoloTE_body_male_sample6/body_male_sample6_SoloTE_output/body_male_sample6_subfamilytes_MATRIX/filtered/matrix.mtx')
genes <- read.csv('body/SoloTE_body_male_sample6/body_male_sample6_SoloTE_output/body_male_sample6_subfamilytes_MATRIX/filtered/features.tsv', sep = '\t', header = F) 
barcodes<- read.csv('body/SoloTE_body_male_sample6/body_male_sample6_SoloTE_output/body_male_sample6_subfamilytes_MATRIX/filtered/barcodes.tsv', sep = '\t', header = F) 

#raw_mtx<- t(raw_mtx)
rownames(raw_mtx) <- genes[,1] # attach gene_ids
colnames(raw_mtx) <- barcodes[,1]

sce <- SingleCellExperiment(
  assays = list(counts = raw_mtx)
)
set.seed(100)
#sce <- decontX(sce)   # uncomment to run decontX, the ambient RNA correction tool
sce <- scDblFinder(sce)
sce <- sce[, sce$scDblFinder.class == "singlet"]

sdata.12 <- CreateSeuratObject(round(decontXcounts(sce)), project = "M-6",min.cells = 3, min.features = 200)

# Add sample metadata before merging the Seurat objects.
sdata.1$type = "Female"
sdata.2$type = "Female"
sdata.3$type = "Female"
sdata.4$type = "Female"
sdata.5$type = "Female"
sdata.6$type = "Female"
sdata.7$type = "Male"
sdata.8$type = "Male"
sdata.9$type = "Male"
sdata.10$type = "Male"
sdata.11$type = "Male"
sdata.12$type = "Male"


# Merge the sample-level Seurat objects into one tissue object.
scRNAseq_data_v <- merge(sdata.1, c(sdata.2,sdata.3,sdata.4,sdata.5,sdata.6,sdata.7,sdata.8,sdata.9,sdata.10,sdata.11,sdata.12), add.cell.ids = c("F_1","F_2","F_3","F_4","F_5","F_6","M_1","M_2","M_3","M_4","M_5","M_6"))
scRNAseq_data_v <- JoinLayers(scRNAseq_data_v)
rm(sdata.1,sdata.2,sdata.3,sdata.4,sdata.5,sdata.6,sdata.7,sdata.8,sdata.9,sdata.10,sdata.11,sdata.12)
rm(raw_mtx,barcodes,genes)
gc()
head(scRNAseq_data_v@meta.data, 10)

# Calculate QC metrics before removing low-quality cells.
scRNAseq_data_v$mito.percent <- PercentageFeatureSet(scRNAseq_data_v, pattern = '^mt:')
#View(scRNAseq_data_v@meta.data)
# Inspect QC metrics here before choosing filtering cutoffs.


# Keep cells within the feature-count and mitochondrial thresholds.
scRNAseq_data_v
scRNAseq_data_v.filtered <- subset(scRNAseq_data_v, subset = nFeature_RNA > 200 & nFeature_RNA < 2500 & mito.percent < 25)
scRNAseq_data_v.filtered <- NormalizeData(scRNAseq_data_v.filtered)
scRNAseq_data_v.filtered <- FindVariableFeatures(scRNAseq_data_v.filtered, selection.method = "vst", nfeatures = 2000)
top10_v <- head(VariableFeatures(scRNAseq_data_v.filtered), 10)
all.genes.v <- rownames(scRNAseq_data_v.filtered)
rm(scRNAseq_data_v)

scRNAseq_data_v.filtered <- ScaleData(scRNAseq_data_v.filtered)


scRNAseq_data_v.filtered <- RunPCA(scRNAseq_data_v.filtered)
#scRNAseq_data_v.filtered[["RNA"]]$scale.data <- NULL 

ElbowPlot(object = scRNAseq_data_v.filtered, ndims = 50)

scRNAseq_data_v.filtered <- RunUMAP(scRNAseq_data_v.filtered, reduction = "pca", dims = 1:10)

before <- DimPlot(scRNAseq_data_v.filtered, reduction = 'umap', group.by = 'type')
before

# Use Harmony to reduce sample or batch effects before clustering.
scRNAseq_data_v.harmony <- scRNAseq_data_v.filtered %>%
  RunHarmony(group.by.vars = 'orig.ident', plot_convergence = FALSE)

rm(scRNAseq_data_v.filtered,before)

scRNAseq_data_v.harmony@reductions

scRNAseq_data_v.harmony.embed <- Embeddings(scRNAseq_data_v.harmony, "harmony")
scRNAseq_data_v.harmony.embed[1:10,1:10]



# Run UMAP and clustering on the Harmony embeddings.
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
#scRNAseq_data_v.harmony[["RNA"]]$scale.data <- NULL 
###scRNAseq_data_v.harmony <- ScaleData(scRNAseq_data_v.harmony)


markers <- read.csv("/Volumes/Crucial_X6/Automatic_cell_type_annotation/FCA/Drosophila_Markers/drosophila_celltypes_markers.txt", header = T, sep = "\t")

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

# Save the processed object and workspace for reuse.
save.image("decontx/data/body_exlusively/FCA_body_subfamilytes.RData") 

gene_names <- as.data.frame(rownames(scRNAseq_data_v.harmony@assays$RNA$data))
colnames(gene_names) <- c("gene_name")

filtered_gene_names <- gene_names %>%
  filter(
    startsWith(gene_name, "SoloTE-") |
      gene_name %in% c(
        "DAV-gp1", "DAV-gp2",
        "Nora-gp1", "Nora-gp2", "Nora-gp3", "Nora-gp4",
        "DCV-gp1", "DCV-gp2",
        "Newfield-gp1","Newfield-gp2"
      )
  )

small_obj <- DietSeurat(
  object      = scRNAseq_data_v.harmony,          # your full object
  assays      = "RNA",            # keep only the main assay
  features    = filtered_gene_names$gene_name,    # drop every other gene
  dimreducs   = "umap",           # keep only the UMAP coordinates
  counts      = FALSE,            # drop raw counts to save space
  scale.data  = FALSE,            # drop scaled data
  graphs      = FALSE,            # drop SNN / KNN graphs
  neighbors   = FALSE,            # drop neighbor info
  misc        = FALSE,            # drop the misc list
  verbose     = FALSE
)
#small_obj@assays$RNA$counts <- NULL 

saveRDS(small_obj, file = "decontx/data/umap/body/body.rds")
#small_obj <- readRDS("bodywall.rds") 
write.csv(top10_59,
          file = "decontx/data/umap/body/markers.csv",
          row.names = FALSE) 

# Set up shared matrices and metadata for the summary tables.
TISSUE <- "body"  # set once here, flows into all data frames

counts_mat <- GetAssayData(scRNAseq_data_v.harmony, assay = "RNA", layer = "counts")
norm_mat   <- GetAssayData(scRNAseq_data_v.harmony, assay = "RNA", layer = "data")
meta       <- scRNAseq_data_v.harmony@meta.data

stopifnot(ncol(counts_mat) == nrow(meta))
stopifnot(ncol(norm_mat)   == nrow(meta))

# Define virus and SoloTE features to summarize.
virus_genes <- c("Nora-gp2", "DAV-gp1", "DCV-gp1", "Newfield-gp1")
virus_labels <- c(
  "Nora-gp2"     = "Nora virus",
  "DAV-gp1"      = "Drosophila A virus",
  "DCV-gp1"      = "Drosophila C virus",
  "Newfield-gp1" = "Newfield virus"
)
virus_present <- intersect(virus_genes, rownames(counts_mat))
if (length(virus_present) < length(virus_genes)) {
  warning("Missing virus genes: ",
          paste(setdiff(virus_genes, virus_present), collapse = ", "))
}

te_present <- grep("^SoloTE-", rownames(counts_mat), value = TRUE)
if (length(te_present) == 0) warning("No SoloTE- features found.")

# Create sex and cell-type-by-sex group labels.
group_sex    <- meta$type
group_ct_sex <- paste(meta$sctype_classification, meta$type, sep = "__")

# Helper to sum counts by group and convert them to CPM.
# This keeps group-level abundance comparable across samples.
pseudobulk_cpm <- function(counts, group_vec) {
  stopifnot(length(group_vec) == ncol(counts))
  group_vec <- as.character(group_vec)
  groups    <- unique(group_vec)
  
  pb <- sapply(groups, function(g) {
    cells <- which(group_vec == g)
    Matrix::rowSums(counts[, cells, drop = FALSE])
  })
  colnames(pb) <- groups
  
  lib_sizes <- colSums(pb)
  lib_sizes[lib_sizes == 0] <- 1
  sweep(pb, 2, lib_sizes, "/") * 1e6
}

# Helper to calculate the fraction of cells expressing each feature.
# This tracks how broadly each feature is detected within a group.
detection_fraction <- function(norm, group_vec, genes, threshold = 0) {
  stopifnot(length(group_vec) == ncol(norm))
  group_vec <- as.character(group_vec)
  groups    <- unique(group_vec)
  
  sub      <- norm[genes, , drop = FALSE]
  detected <- sub > threshold
  
  frac <- sapply(groups, function(g) {
    cells <- which(group_vec == g)
    if (length(cells) == 0) return(rep(NA_real_, length(genes)))
    Matrix::rowMeans(detected[, cells, drop = FALSE])
  })
  
  if (is.null(dim(frac))) {
    frac <- matrix(frac, nrow = length(genes),
                   dimnames = list(genes, groups))
  } else {
    rownames(frac) <- genes
    colnames(frac) <- groups
  }
  frac
}

# Helper to reshape summary matrices into long tables for export.
tidy_matrix <- function(mat, genes, gene_rename = NULL,
                        group_parse_fun, tissue) {
  sub <- mat[genes, , drop = FALSE]
  df  <- as.data.frame(t(sub), check.names = FALSE) %>%
    tibble::rownames_to_column("group")
  
  meta_cols <- do.call(rbind, lapply(df$group, group_parse_fun)) %>%
    as.data.frame(stringsAsFactors = FALSE)
  df <- cbind(meta_cols, df[, -1, drop = FALSE])
  
  if (!is.null(gene_rename)) {
    to_rename <- intersect(names(df), names(gene_rename))
    names(df)[match(to_rename, names(df))] <- unname(gene_rename[to_rename])
  }
  
  cbind(Tissue = tissue, df)
}

# Split combined group names back into readable metadata columns.
parse_sex    <- function(g) c(Sex = g)
parse_ct_sex <- function(g) {
  parts <- strsplit(g, "__", fixed = TRUE)[[1]]
  c(`Cell types` = parts[1], Sex = parts[2])
}

# Compute CPM summaries once and reuse them for all exported tables.
cpm_sex    <- pseudobulk_cpm(counts_mat, group_sex)
cpm_ct_sex <- pseudobulk_cpm(counts_mat, group_ct_sex)

# Compute detection summaries once and reuse them for all exported tables.
frac_sex_mat    <- detection_fraction(norm_mat, group_sex,
                                      c(virus_present, te_present),
                                      threshold = 0)
frac_ct_sex_mat <- detection_fraction(norm_mat, group_ct_sex,
                                      c(virus_present, te_present),
                                      threshold = 0)

# Format CPM summaries for virus and TE features.
virus_by_sex <- tidy_matrix(
  mat             = cpm_sex,
  genes           = virus_present,
  gene_rename     = virus_labels,
  group_parse_fun = parse_sex,
  tissue          = TISSUE
)

virus_by_celltype <- tidy_matrix(
  mat             = cpm_ct_sex,
  genes           = virus_present,
  gene_rename     = virus_labels,
  group_parse_fun = parse_ct_sex,
  tissue          = TISSUE
)

te_by_sex <- tidy_matrix(
  mat             = cpm_sex,
  genes           = te_present,
  gene_rename     = NULL,
  group_parse_fun = parse_sex,
  tissue          = TISSUE
)
colnames(te_by_sex) <- gsub("^SoloTE-", "", colnames(te_by_sex))

te_by_celltype <- tidy_matrix(
  mat             = cpm_ct_sex,
  genes           = te_present,
  gene_rename     = NULL,
  group_parse_fun = parse_ct_sex,
  tissue          = TISSUE
)
colnames(te_by_celltype) <- gsub("^SoloTE-", "", colnames(te_by_celltype))

# Format detection-fraction summaries for virus and TE features.
virus_frac_by_sex <- tidy_matrix(
  mat             = frac_sex_mat,
  genes           = virus_present,
  gene_rename     = virus_labels,
  group_parse_fun = parse_sex,
  tissue          = TISSUE
)

virus_frac_by_celltype <- tidy_matrix(
  mat             = frac_ct_sex_mat,
  genes           = virus_present,
  gene_rename     = virus_labels,
  group_parse_fun = parse_ct_sex,
  tissue          = TISSUE
)

te_frac_by_sex <- tidy_matrix(
  mat             = frac_sex_mat,
  genes           = te_present,
  gene_rename     = NULL,
  group_parse_fun = parse_sex,
  tissue          = TISSUE
)
colnames(te_frac_by_sex) <- gsub("^SoloTE-", "", colnames(te_frac_by_sex))

te_frac_by_celltype <- tidy_matrix(
  mat             = frac_ct_sex_mat,
  genes           = te_present,
  gene_rename     = NULL,
  group_parse_fun = parse_ct_sex,
  tissue          = TISSUE
)
colnames(te_frac_by_celltype) <- gsub("^SoloTE-", "", colnames(te_frac_by_celltype))

# Give each output a tissue-specific name before checking it.
df_list <- list(
  virus_by_sex           = virus_by_sex,
  virus_by_celltype      = virus_by_celltype,
  te_by_sex              = te_by_sex,
  te_by_celltype         = te_by_celltype,
  virus_frac_by_sex      = virus_frac_by_sex,
  virus_frac_by_celltype = virus_frac_by_celltype,
  te_frac_by_sex         = te_frac_by_sex,
  te_frac_by_celltype    = te_frac_by_celltype
)

for (nm in names(df_list)) {
  assign(paste0(TISSUE, "_", nm), df_list[[nm]], envir = .GlobalEnv)
}

base_path <- "decontx/data/cpm/"

# Store the generated tables with consistent tissue-based object names.
suffixes <- c(
  "virus_by_sex", "virus_by_celltype",
  "te_by_sex", "te_by_celltype",
  "virus_frac_by_sex", "virus_frac_by_celltype",
  "te_frac_by_sex", "te_frac_by_celltype"
)

full_names <- paste0(TISSUE, "_", suffixes)

dfs <- setNames(
  lapply(full_names, get),
  full_names
)

for (name in names(dfs)) {
  write.csv(dfs[[name]], paste0(base_path, name, ".csv"), row.names = FALSE)
}

# Build NV/DAV infection labels for whole-body cells and run MAST DEG tests.

TISSUE <- "wholebody"

coldata <- scRNAseq_data_v.harmony@meta.data
coldata$barcodes <- rownames(coldata)

NV  <- FetchData(scRNAseq_data_v.harmony, vars = c('Nora-gp2'), layer = "data")
DAV <- FetchData(scRNAseq_data_v.harmony, vars = c('DAV-gp1'),  layer = "data")
colnames(NV)  <- c('NV_Expression')
colnames(DAV) <- c('DAV_Expression')
NV$barcodes  <- rownames(NV)
DAV$barcodes <- rownames(DAV)
v <- cbind(NV, DAV)
v$barcodes <- NULL
v$barcodes <- NULL
v$barcodes <- rownames(v)

v$NV_Expression  <- as.numeric(v$NV_Expression > 0)
v$NV_Expression  <- as.factor(v$NV_Expression)
v$DAV_Expression <- as.numeric(v$DAV_Expression > 0)
v$DAV_Expression <- as.factor(v$DAV_Expression)
rownames(v) <- v$barcodes

scRNAseq_data_v.harmony$NV_Expression  <- v$NV_Expression
scRNAseq_data_v.harmony$DAV_Expression <- v$DAV_Expression

scRNAseq_data_v.harmony$sctype_classification <- as.factor(scRNAseq_data_v.harmony$sctype_classification)
scRNAseq_data_v.harmony$type                  <- as.factor(scRNAseq_data_v.harmony$type)

scRNAseq_data_v.harmony$NV_interaction_term <- as.factor(paste(
  scRNAseq_data_v.harmony$NV_Expression,
  scRNAseq_data_v.harmony$sctype_classification,
  sep = "_"
))

scRNAseq_data_v.harmony$DAV_interaction_term <- as.factor(paste(
  scRNAseq_data_v.harmony$DAV_Expression,
  scRNAseq_data_v.harmony$sctype_classification,
  sep = "_"
))

scRNAseq_data_v.harmony$NV_DAV_interaction <- as.factor(paste(
  scRNAseq_data_v.harmony$NV_Expression,
  scRNAseq_data_v.harmony$DAV_Expression,
  sep = "_"
))

# Test NV and DAV-associated differential expression at the tissue level.
Idents(scRNAseq_data_v.harmony) <- "NV_Expression"
table_counts <- table(scRNAseq_data_v.harmony$NV_Expression)
min_cells    <- min(table_counts)

NV.degs <- FindMarkers(
  scRNAseq_data_v.harmony,
  ident.1     = "1",
  ident.2     = "0",
  verbose     = TRUE,
  latent.vars = c("sctype_classification", "DAV_Expression",
                  "NV_DAV_interaction", "NV_interaction_term", "type", "DAV_interaction_term"),
  test.use    = "MAST"
)
NV.degs$gene  <- rownames(NV.degs)
NV.degs$virus <- "NV"

Idents(scRNAseq_data_v.harmony) <- "DAV_Expression"
table_counts <- table(scRNAseq_data_v.harmony$DAV_Expression)
min_cells    <- min(table_counts)

DAV.degs <- FindMarkers(
  scRNAseq_data_v.harmony,
  ident.1     = "1",
  ident.2     = "0",
  verbose     = TRUE,
  latent.vars = c("sctype_classification", "NV_Expression",
                  "NV_DAV_interaction", "DAV_interaction_term", "type", "NV_interaction_term"),
  test.use    = "MAST"
)
DAV.degs$gene  <- rownames(DAV.degs)
DAV.degs$virus <- "DAV"

DEGs_tissue        <- bind_rows(NV.degs, DAV.degs)
DEGs_tissue$tissue <- TISSUE

# Test Nora virus-associated differential expression within each cell type.
Idents(scRNAseq_data_v.harmony) <- "NV_Expression"
celltypes <- unique(scRNAseq_data_v.harmony$sctype_classification)
all_degs  <- list()

for (ct in celltypes) {
  scRNAseq_data_subset <- subset(scRNAseq_data_v.harmony,
                        cells = colnames(scRNAseq_data_v.harmony)[scRNAseq_data_v.harmony$sctype_classification == ct])
  nv_classes <- table(scRNAseq_data_subset$NV_Expression)
  if (length(nv_classes) < 2 || any(nv_classes < 30)) {
    message(paste("Skipping", ct, "- not enough cells in one or both NV expression classes"))
    next
  }
  min_cells <- min(nv_classes)
  degs <- FindMarkers(scRNAseq_data_subset,
                      ident.1     = "1",
                      ident.2     = "0",
                      test.use    = "MAST",
                      latent.vars = c("DAV_Expression", "NV_DAV_interaction", "type"),
                      verbose     = TRUE)
  degs$gene      <- rownames(degs)
  degs$celltype  <- ct
  all_degs[[ct]] <- degs
}

NV.degs.all        <- bind_rows(all_degs)
NV.degs.all$tissue <- TISSUE
NV.degs.all$virus  <- "NV"

# Test Drosophila A virus-associated differential expression within each cell type.
Idents(scRNAseq_data_v.harmony) <- "DAV_Expression"
celltypes <- unique(scRNAseq_data_v.harmony$sctype_classification)
all_degs  <- list()

for (ct in celltypes) {
  scRNAseq_data_subset <- subset(scRNAseq_data_v.harmony,
                        cells = colnames(scRNAseq_data_v.harmony)[scRNAseq_data_v.harmony$sctype_classification == ct])
  dav_classes <- table(scRNAseq_data_subset$DAV_Expression)
  if (length(dav_classes) < 2 || any(dav_classes < 30)) {
    message(paste("Skipping", ct, "- not enough cells in one or both DAV expression classes"))
    next
  }
  min_cells <- min(dav_classes)
  degs <- FindMarkers(scRNAseq_data_subset,
                      ident.1     = "1",
                      ident.2     = "0",
                      test.use    = "MAST",
                      latent.vars = c("NV_Expression", "NV_DAV_interaction", "type"),
                      verbose     = TRUE)
  degs$gene      <- rownames(degs)
  degs$celltype  <- ct
  all_degs[[ct]] <- degs
}

DAV.degs.all        <- bind_rows(all_degs)
DAV.degs.all$tissue <- TISSUE
DAV.degs.all$virus  <- "DAV"

DEGs_CT <- bind_rows(NV.degs.all, DAV.degs.all)

assign(paste0(TISSUE, "_DEGs_tissue"), DEGs_tissue, envir = .GlobalEnv)
assign(paste0(TISSUE, "_DEGs_CT"),     DEGs_CT,     envir = .GlobalEnv)

write.csv(wholebody_DEGs_tissue, "decontx/data/degs/wholebody_DEGs_tissue.csv", row.names = FALSE)
write.csv(wholebody_DEGs_CT,     "decontx/data/degs/wholebody_DEGs_CT.csv",     row.names = FALSE)

