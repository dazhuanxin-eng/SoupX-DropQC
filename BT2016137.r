library(dplyr)
library(Seurat)
library(patchwork)
library(SoupX)
setwd("/data/RichardLuLab/ZAILI/CellRanger_output/BT2016137/")
#remove the ambient RNA form the cells using SoupX for each sample
sc= load10X('/data/RichardLuLab/ZAILI/CellRanger_output/BT2016137/outs')
seu <- CreateSeuratObject(counts = sc$toc, project = "BT2016137",
                          min.cells = 3, min.features = 200)
seu <- NormalizeData(seu, verbose = FALSE)
seu <- FindVariableFeatures(seu, verbose = FALSE)
seu <- ScaleData(seu, verbose = FALSE)
seu <- RunPCA(seu, npcs = 30, verbose = FALSE)
seu <- FindNeighbors(seu, dims = 1:30, verbose = FALSE)
seu <- FindClusters(seu, resolution = 0.6, verbose = FALSE)

# =====setClusters =====
clusters <- as.character(seu$seurat_clusters[match(colnames(sc$toc), colnames(seu))])
names(clusters) <- colnames(sc$toc)

keep <- !is.na(clusters)
sc$toc <- sc$toc[, keep, drop = FALSE]
clusters2 <- clusters[keep]
names(clusters2) <- colnames(sc$toc)

sc$metaData <- sc$metaData[colnames(sc$toc), , drop = FALSE]

sc <- setClusters(sc, clusters2)

# =====autoEstCont =====
sc <- autoEstCont(sc)

# ===== adjustCounts =====
out <- adjustCounts(sc)


pbmc <- CreateSeuratObject(counts = out, project = "pbmc3k", min.cells = 3, min.features = 200)
pbmc
pbmc[["percent.mt"]] <- PercentageFeatureSet(pbmc, pattern = "^MT-")
VlnPlot(pbmc, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), ncol = 3)
plot1 <- FeatureScatter(pbmc, feature1 = "nCount_RNA", feature2 = "percent.mt")
plot2 <- FeatureScatter(pbmc, feature1 = "nCount_RNA", feature2 = "nFeature_RNA")
plot1 + plot2
pbmc <- subset(pbmc, subset = nFeature_RNA > 500 & nFeature_RNA < 5000 & percent.mt < 20)
pbmc <- NormalizeData(pbmc, normalization.method = "LogNormalize", scale.factor = 10000)

pbmc <- FindVariableFeatures(pbmc, selection.method = "vst", nfeatures = 3000)
top10 <- head(VariableFeatures(pbmc), 20)
plot1 <- VariableFeaturePlot(pbmc)
plot2 <- LabelPoints(plot = plot1, points = top10, repel = TRUE)
plot1 
plot2
all.genes <- rownames(pbmc)
pbmc <- ScaleData(pbmc, features = all.genes)
pbmc <- RunPCA(pbmc, features = VariableFeatures(object = pbmc))
ElbowPlot(pbmc)
pbmc <- FindNeighbors(pbmc, dims = 1:20)
pbmc <- FindClusters(pbmc, resolution = 0.5)
pbmc <- RunUMAP(pbmc, dims = 1:20)
DimPlot(pbmc, reduction = "umap", label = T)

## generate or use the nf2 file for each sample
library(DropletQC)

# make sure txdbmaker is usable
if (!requireNamespace("txdbmaker", quietly = TRUE)) BiocManager::install("txdbmaker")
library(txdbmaker)
library(DropletQC)

# get DropletQC （ get_transcript_ranges）
f <- getFromNamespace("get_transcript_ranges", "DropletQC")

# replace the 'GenomicFeatures::makeTxDbFromGFF' to 'txdbmaker::makeTxDbFromGFF'
txt <- paste(deparse(body(f)), collapse = "\n")
txt2 <- gsub("GenomicFeatures::makeTxDbFromGFF", "txdbmaker::makeTxDbFromGFF", txt, fixed = TRUE)

# 
body(f) <- parse(text = txt2)
assignInNamespace("get_transcript_ranges", f, ns = "DropletQC")



nf2 <- nuclear_fraction_annotation(
  annotation_path = "/data/RichardLuLab/ZAILI/gencode.v43.annotation.gtf",
  bam ="/data/RichardLuLab/ZAILI/CellRanger_output/BT2016137/outs/possorted_genome_bam.bam",
  barcodes = "/data/RichardLuLab/ZAILI/CellRanger_output/BT2016137/outs/filtered_feature_bc_matrix/barcodes.tsv.gz",
  tiles = 1, cores = 1, verbose = FALSE)
saveRDS(nf2, file = "/data/RichardLuLab/ZAILI/CellRanger_output/BT2016137/BT2016137_nf2.rds")

pbmc<-AddMetaData(pbmc, nf2)

input=pbmc@meta.data[,c("nuclear_fraction","nCount_RNA")]
input2 = identify_empty_drops(nf_umi = input)
input2$seurat_clusters <- pbmc$seurat_clusters
input2.dc <- identify_damaged_cells(input2, verbose=FALSE)
pbmc<-AddMetaData(pbmc, input2.dc[[1]])
head(pbmc)
DimPlot(pbmc, group.by = "cell_status")

FeaturePlot(pbmc, features = c("CTNNB1", "SOX11", "HNRNPH1", "MYCN", "GAP43", "MGP"), ncol = 3)

saveRDS(pbmc,"/data/RichardLuLab/ZAILI/CellRanger_output/BT2016137/BT2016137_final.rds")

#####################################
new.cluster.ids <- c("MGP-SHH", "MGP-SHH", "MGP-SHH", "TCP", "MGP-SHH", "Immune")
names(new.cluster.ids) <- levels(pbmc)
pbmc <- RenameIdents(pbmc, new.cluster.ids)
DimPlot(pbmc, reduction = "umap", label = TRUE, pt.size = 0.5)