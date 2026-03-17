rm(list=ls())
getwd()
setwd("/restricted/projectnb/chengcancer/Chathura/projects/ALS_figures_new_240310/supplementry/supp_2")  
getwd()

library(scater)
library(dplyr)
library(Seurat)
library(Matrix)
library(useful)
library(EnsDb.Hsapiens.v86)
library(ggplot2)
library(ggpubr)
library(harmony)
library(future)
library(clusterProfiler)
library(enrichplot)

AYnuclei <- readRDS("/restricted/projectnb/chengcancer/Juan/MLT_ChP_Postmortem/AY_ChP/COVID-19_brain_snRNA-seq_choroid_plexus_final_seurat_v3.2.3.rds")
nuclei <- readRDS("/restricted/projectnb/chengcancer/Chathura/projects/Chp_231011/analysis/chp_mic_removed/chp_only.RDS")

Nuclei <- nuclei
genes=rownames(Nuclei)
genes=genes[-c(length(genes),grep("-AS",genes))]
genes=genes[-c(length(genes),grep("-DT",genes))]
genes=genes[-c(length(genes),grep("-OT",genes))]
genes=genes[-c(length(genes),grep("-IT1",genes))]
genes=genes[-c(length(genes),grep("^LINC",genes))]
genes=genes[-c(length(genes),grep("^MIR",genes))]
genes=genes[-c(length(genes),grep(".",genes,fixed=TRUE))]

Nuclei=subset(Nuclei,features=genes)

library(Seurat)
#library(SeuratData)
library(patchwork)


Idents(AYnuclei) <- "Yang, 2022"
AYnuclei$source <- "Yang,2022"
Idents(Nuclei) <- "ALS ChP"
Nuclei$source <- "ALS ChP"
DefaultAssay(AYnuclei) <- "RNA"

AYnuclei[['SCT']] <- NULL

ifnb.list.1 <- list(AYnuclei,Nuclei)

names(ifnb.list.1) <- c("Yang, 2022", "ALS ChP")



ifnb.list <- lapply(X = ifnb.list.1, FUN = function(x) {
  x <- NormalizeData(x)
  x <- FindVariableFeatures(x, selection.method = "vst", nfeatures = 2000)
})

features <- SelectIntegrationFeatures(object.list = ifnb.list)
ifnb.list <- lapply(X = ifnb.list, FUN = function(x) {
  x <- ScaleData(x, features = features, verbose = FALSE)
  x <- RunPCA(x, features = features, verbose = FALSE)
})

immune.anchors <- FindIntegrationAnchors(object.list = ifnb.list, anchor.features = features, reduction = "rpca")
# this command creates an 'integrated' data assay
immune.combined <- IntegrateData(anchorset = immune.anchors)
# specify that we will perform downstream analysis on the corrected data note that the
# original unmodified data still resides in the 'RNA' assay
DefaultAssay(immune.combined) <- "integrated"

# Run the standard workflow for visualization and clustering
immune.combined <- ScaleData(immune.combined, verbose = FALSE)
immune.combined <- RunPCA(immune.combined, npcs = 30, verbose = FALSE)
immune.combined <- RunUMAP(immune.combined, reduction = "pca", dims = 1:30)
immune.combined <- FindNeighbors(immune.combined, reduction = "pca", dims = 1:30)
immune.combined <- FindClusters(immune.combined, resolution = 0.5)

# Visualization
p1 <- DimPlot(immune.combined, reduction = "umap", group.by = "source",shuffle=T)
p2 <- DimPlot(immune.combined, reduction = "umap", label = TRUE, repel = TRUE)
p1 + p2

saveRDS(immune.combined,"als_immune_combined.RDS")
###
FeaturePlot(immune.combined,features=c("HTR2C","CD163","THEMIS","FLT1"),order=T)

markers

markers <- c("HTR2C","TTR","SLC4A4","KCNMA1","FOXJ1","DYNLRB2",
             "ARHGAP24","LYVE1","CD163","CX3CR1","THEMIS","FLT1","VWF",
             "AQP4","GFAP","RBFOX3","NRGN","ST18","MOBP")



DefaultAssay(immune.combined) <- "RNA"

FeaturePlot(immune.combined,features=c("SLC4A4","KCNMA1","ACTA2","COLEC11"),order=T)

StackedVlnPlot(immune.combined,features=markers)

VlnPlot(immune.combined,features=c("CD163"),pt.size=0)

c_sp <- subset(immune.combined,idents=c(4,12,16))

DimPlot(c_sp,label=T)+NoLegend()

FeaturePlot(c_sp,features=c("SLC4A4","KCNMA1","LAMA2","CEMIP"),order=T)


table(c_sp@active.ident,c_sp$Biogroup)

Idents(immune.combined) <- "seurat_clusters"
new.cluster.ids <- c("EPI",	"EPI",	"EPI",	"EPI",	"FIB_1",	"EPI",	"ODC",	"EPI",	"IMMUNE",	"EPI",	"AST",	"EPEN",	"FIB_2",	"NEU",	"EPI",	"ODC",	"DOUB",	"OPC",	"ENDO",	"NEU",	"NEU",	"DOUB",	"EPI",	"NEU",	"DOUB")
names(new.cluster.ids) <- levels(immune.combined)
immune.combined <- RenameIdents(immune.combined,new.cluster.ids)


a<-DimPlot(immune.combined,shuffle=T,label=T)+NoLegend()
b<-DimPlot(immune.combined,group.by="source",shuffle=T)+NoLegend()
b+a


saveRDS(immune.combined,file="AY_ChP/integrated.nuclei.AYvsALS.rds")

immune.combined <- readRDS("AY_ChP/integrated.nuclei.AYvsALS.rds")


table(immune.combined@active.ident,immune.combined$source)

VlnPlot(immune.combined,features=c("PIFO","RSPH1","DYNLRB2","GFAP","AQP4"),pt.size=0,group.by="seurat_clusters")

DimPlot(immune.combined,label=T,split.by="source")

immAY <- subset(immune.combined,idents="IMMUNE")


FeaturePlot(immAY,features=c("CD74","HLA-DRA","HLA-DRB1","HLA-DRB5","HLA-DPA1","HLA-DPB1","HLA-DQA1","HLA-DQB1"))


gs1 <- c("CD74","HLA-DRA","HLA-DRB1","HLA-DRB5","HLA-DPA1","HLA-DPB1","HLA-DQA1","HLA-DQB1")
gs2 <- list(gs1)

VlnPlot(immune,features=gs1,pt.size=0,group.by="seurat_clusters")

FeaturePlot(immune,features=gs1,order=T)

# module score for MHCII genes
immAY <- AddModuleScore(
  object = immAY,
  features = gs2,
  ctrl = 5,
  name = 'MHCII')

FeaturePlot(immAY,features=c("MHCII1","MRC1","CD163"),order=T,split.by="source")

VlnPlot(immAY,features=c("CD163","MRC1","MHCII1"),pt.size=0,split.by="source")

DimPlot(immune,group.by="seurat_clusters",label=T)


AYmac.markers <- FindAllMarkers(immune.combined, only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.25)
AYmac.markers %>%
  group_by(cluster) %>%a
slice_max(n = 10, order_by = avg_log2FC) -> top10


### subset immune cells
DimPlot(nuclei,label=T)+NoLegend()
KJmac <- subset(nuclei,idents="IMMUNE")
DimPlot(AYmac)

DimPlot(AYnuclei,label=T)+NoLegend()

AYmac <- subset(AYnuclei,idents="Macrophage")

AYmac <- NormalizeData(AYmac, normalization.method = "LogNormalize", scale.factor = 10000)
AYmac <- FindVariableFeatures(AYmac, selection.method = "vst", nfeatures = 2000)
AYmac <- head(VariableFeatures(AYmac), 10)
all.genes <- rownames(AYmac)
AYmac <- ScaleData(AYmac, features = all.genes)
AYmac <- RunPCA(AYmac, features = VariableFeatures(object = AYmac))
AYmac <- JackStraw(AYmac, num.replicate = 100)
AYmac <- ScoreJackStraw(AYmac, dims = 1:20)

AYmac <- FindNeighbors(AYmac, dims = 1:10)
AYmac <- FindClusters(AYmac, resolution = 0.5)
bmc <- RunUMAP(AYmac, dims = 1:10)

DimPlot(AYmac, reduction = "umap")

FeaturePlot(AYmac,features=c("PTPRC"))

VlnPlot(AYmac,features=c("MRC1","CD163"))

DefaultAssay(object = AYmac) <- "RNA"

DimPlot(AYmac_1,label=T)+NoLegend()

AYmac_1 <- subset(AYmac,idents=c(0,1,2))

mr1gs <- c("PTPRC","MRC1","CD163","MHCII1")

FeaturePlot(AYmac_1,features=mr1gs,order=T)
VlnPlot(AYmac,features=mr1gs,pt.size=0,ncol=4,split.by="Biogroup")

immune_1 <- subset(immune,idents=c("MIC","MAC","MICin","TCELL"))

VlnPlot(immune_1,features=mr1gs,pt.size=0,ncol=4,split.by="disease")

VlnPlot(AYmac,split.by="Biogroup",features=c("CD163"))

VlnPlot(immune_1,features=c("MRC1"),split.by="disease")

gs1 <- c("CD74","HLA-DRA","HLA-DRB1","HLA-DRB5","HLA-DPA1","HLA-DPB1","HLA-DQA1","HLA-DQB1")
gs2 <- list(gs1)

VlnPlot(AYmac,features=gs1,pt.size=0,group.by="seurat_clusters",split.by="Biogroup")

FeaturePlot(immune,features=gs1,order=T)

# module score for MHCII genes
immune <- AddModuleScore(
  object = immune,
  features = gs2,
  ctrl = 5,
  name = 'MHCII')

### Figure 5
