library(ArchR)
library(Seurat)
library(BSgenome.Hsapiens.UCSC.hg38)
addArchRGenome("hg38")
addArchRThreads(threads = 28) 

fileList <- read.csv("arrowFiles.txt",header = F)

list <- fileList$V1
proj <- ArchRProject(ArrowFiles = list)

bc_renamed <- read.csv("../Archer_analysis/merged_renamed_barcodes_W2.txt",header = F)
merged_sc <- readRDS("../Archer_analysis/merged_sc.RDS")

colnames(merged_sc) <- bc_renamed$V1


#https://greenleaflab.github.io/ArchR_2020/Ex-Analyze-Multiome.html

proj <- addGeneExpressionMatrix(input = proj, seRNA = merged_sc, force = TRUE,threads=28)
proj_fil <- proj[proj$TSSEnrichment > 3 & proj$nFrags > 2500 & !is.na(proj$Gex_nUMI)]

#https://stackoverflow.com/questions/52216341/how-to-sort-rows-of-a-data-frame-based-on-a-vector-using-dplyr-pipe
mod_metaDf <- read.csv("../Archer_analysis/Chp_only_seurat_metadata.wi_modified_CB.csv")
proj_fil <- proj_fil[proj_fil$cellNames %in% mod_metaDf$modified_bar]

fil_meta_df <- mod_metaDf[mod_metaDf$modified_bar %in% proj_fil$cellNames,]
ord_df <- fil_meta_df %>% arrange(match(modified_bar,proj_fil$cellNames))
cellNames <- proj_fil$cellNames

proj_fil <- addCellColData(ArchRProj = proj_fil, data = ord_df$modified_bar,cells = cellNames, name = "modified_bar")
proj_fil <- addCellColData(ArchRProj = proj_fil, data = ord_df$disease,cells = cellNames, name = "disease")
proj_fil <- addCellColData(ArchRProj = proj_fil, data = ord_df$orig.ident,cells = cellNames, name = "orig.ident")
proj_fil <- addCellColData(ArchRProj = proj_fil, data = ord_df$sample_condition,cells = cellNames, name = "sample_condition")
proj_fil <- addCellColData(ArchRProj = proj_fil, data = ord_df$celltype,cells = cellNames, name = "celltype")
proj_fil <- addCellColData(ArchRProj = proj_fil, data = ord_df$batch,cells = cellNames, name = "batch")
proj_fil <- addCellColData(ArchRProj = proj_fil, data = ord_df$well,cells = cellNames, name = "well")
proj_fil <- addCellColData(ArchRProj = proj_fil, data = ord_df$celltype3,cells = cellNames, name = "celltype3")


#proj_predGro <- addGroupCoverages(ArchRProj = proj, groupBy = "Clusters_har")
proj_fil <- addTileMatrix(input=proj_fil, binarize=FALSE, tileSize = 500, force=TRUE) 



proj_fil <- addIterativeLSI(
  ArchRProj = proj_fil,
  useMatrix = "TileMatrix", 
  name = "IterativeLSI", 
  iterations = 4, 
  clusterParams = list( #See Seurat::FindClusters
    resolution = c(0.1, 0.2, 0.4,0.6), 
    sampleCells = 10000, 
    n.start = 10
  ), 
  varFeatures = 15000, 
  dimsToUse = 1:30
)

tm <- getMatrixFromProject(ArchRProj = proj_fil,useMatrix = 'TileMatrix',binarize = FALSE)

gex <- getMatrixFromProject(
  ArchRProj = proj_fil,
  useMatrix = "GeneExpressionMatrix",
  useSeqnames = NULL,
  verbose = TRUE,
  binarize = FALSE,
  threads = getArchRThreads(),
  logFile = createLogFile("getMatrixFromProject")
)

counts <-gex@assays@data$GeneExpressionMatrix
gene_names <- gex@elementMetadata$name
rownames(counts) <- gene_names

sce <- SingleCellExperiment(assays = list(counts = counts))
seu <- CreateSeuratObject(counts = counts)
seu <- FindVariableFeatures(seu,nfeatures = 7500)

saveArchRProject(proj_fil,"archer_proj")

saveRDS(seu,"sc_RNA.rds")

#scarlink_processing --scrna sc_RNA.rds  --scatac archer_proj/ -o multiome_out -nc 1
#scarlink -o multiome_out -g hg38 
#scarlink -o multiome_out/ -g hg38 -c celltype --sparsity 0.5
#scarlink -o multiome_out/ -g hg38 -c cls_with_condition --sparsity 0.9

#nuclei <- readRDS("/restricted/projectnb/chengcancer/Juan/MLT_ChP_Postmortem/ALS.ChP.nuclei.labelled.rds")


#p2 <- plotGroups(
#  ArchRProj = proj_scATAC, 
#  groupBy = "Sample", 
#  colorBy = "cellColData", 
#  name = "TSSEnrichment",
#  plotAs = "violin",
#  alpha = 0.4,
#  addBoxPlot = TRUE
#)
