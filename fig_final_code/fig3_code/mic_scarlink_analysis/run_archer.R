library(ArchR)
library(Seurat)
library(BSgenome.Hsapiens.UCSC.hg38)
addArchRGenome("hg38")
addArchRThreads(threads = 28) 
library(SingleCellExperiment)

#mic <- readRDS("../Microglia_meta_added_240418/Microglia_meta_added_240418.rds")
#mic_meta <- mic@meta.data
##mic_meta$ct_with_dis <- paste0(mic_meta$disease,"_",mic_meta$ct)
#write.csv(mic_meta,"sc_RNA_meta.csv")

#fileList <- read.csv("arrowFiles.txt",header = F)
#list <- fileList$V1
#proj <- ArchRProject(ArrowFiles = list)

proj <- loadArchRProject("../../scATAC_analysis/proj_scExp_added/")
pathToMacs2 <- findMacs2()

bc_renamed <- read.csv("modified_sc_barcodes.csv",header = T,check.names = F)


cellsSample <- proj$cellNames %in% bc_renamed$mod_cb
proj_fil <- proj[cellsSample, ]


#merged_sc <- readRDS("../../scATAC_analysis/merged_sc.RDS")
#colnames(merged_sc) <- bc_renamed$mod_cb

#proj <- addGeneExpressionMatrix(input = proj, seRNA = merged_sc, force = TRUE,threads=4)

#mod_metaDf <- read.csv("../../scATAC_analysis/modified_sc_barcodes.csv")
#proj_fil <- proj[proj$cellNames %in% mod_metaDf$mod_cb]

fil_met <- bc_renamed[bc_renamed$mod_cb %in% proj_fil$cellNames,]
#https://stackoverflow.com/questions/52216341/how-to-sort-rows-of-a-data-frame-based-on-a-vector-using-dplyr-pipe

ord_df <- fil_met %>% arrange(match(mod_cb,proj_fil$cellNames))


cellNames <- proj_fil$cellNames
proj_fil <- addCellColData(ArchRProj = proj_fil, data = ord_df$mod_cb,cells = cellNames, force = T,name = "modified_bar")
proj_fil <- addCellColData(ArchRProj = proj_fil, data = ord_df$disease,cells = cellNames,force = T, name = "disease")
proj_fil <- addCellColData(ArchRProj = proj_fil, data = ord_df$orig.ident,cells = cellNames,force = T, name = "orig.ident")
proj_fil <- addCellColData(ArchRProj = proj_fil, data = ord_df$sample_condition,cells = cellNames,force = T, name = "sample_condition")
proj_fil <- addCellColData(ArchRProj = proj_fil, data = ord_df$celltype,cells = cellNames,force = T, name = "celltype")
proj_fil <- addCellColData(ArchRProj = proj_fil, data = ord_df$ct_with_dis,cells = cellNames,force = T, name = "ct_with_dis")
proj_fil <- addCellColData(ArchRProj = proj_fil, data = ord_df$ct,cells = cellNames,force = T, name = "ct")
proj_fil <- addCellColData(ArchRProj = proj_fil, data = ord_df$batch,cells = cellNames,force = T,name = "batch")
proj_fil <- addCellColData(ArchRProj = proj_fil, data = ord_df$well,cells = cellNames,force = T, name = "well")


#proj_predGro <- addGroupCoverages(ArchRProj = proj, groupBy = "Clusters_har")
proj_biF <- addTileMatrix(input=proj_fil, binarize=FALSE, tileSize = 500, force=TRUE) 



proj_biF <- addIterativeLSI(
  ArchRProj = proj_biF,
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

tm <- getMatrixFromProject(ArchRProj = proj_biF,useMatrix = 'TileMatrix',binarize = FALSE)

gex <- getMatrixFromProject(
  ArchRProj = proj_biF,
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
#seu <- as.Seurat(sce,counts = "counts",data=NULL)
seu <- CreateSeuratObject(counts = counts)
seu <- FindVariableFeatures(seu,nfeatures = 15000)

saveArchRProject(proj_biF,"archer_proj")

saveRDS(seu,"sc_RNA.rds")

#conda activate /rprojectnb/chengcancer/cwijesin/.conda/envs/scarlink-env
#scarlink_processing --scrna sc_RNA.rds  --scatac archer_proj/ -o multiome_out -nc 1
#scarlink -o multiome_out -g hg38 
#scarlink -o multiome_out/ -g hg38 -c celltype --sparsity 0.5
#scarlink -o multiome_out/ -g hg38 -c cls_with_condition --sparsity 0.9



