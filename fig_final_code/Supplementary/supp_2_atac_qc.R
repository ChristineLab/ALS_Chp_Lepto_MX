library(ArchR)
library(Seurat)
library(dplyr)
library(reshape2)
library(scCustomize)
library(ggplot2)
library(cowplot)
library(ggpubr)
library(patchwork)
library(circlize)
library(ComplexHeatmap)

chp <- "/restricted/projectnb/chengcancer/Chathura/projects/Chp_231011/analysis/chp_mic_removed/SCRlink_240624_backup/SCRlink_240624/archer_proj/"
mic <- "/restricted/projectnb/chengcancer/Chathura/projects/MicroGlia_231106/analysis/240312_celltyping/SCARlink_250124/archer_proj/"

chp_arch <- loadArchRProject(chp)
mic_arch <- loadArchRProject(mic)

## TSS enirchment 
p1_chp <- plotGroups(
  ArchRProj = chp_arch, 
  groupBy = "celltype3", 
  colorBy = "cellColData", 
  name = "TSSEnrichment",
  plotAs = "violin",
  addBoxPlot = TRUE,
  baseSize = 10
)
## 1

p1_mic <- plotGroups(
  ArchRProj = mic_arch, 
  groupBy = "ct", 
  colorBy = "cellColData", 
  name = "TSSEnrichment",
  plotAs = "violin",
  addBoxPlot = TRUE,
  baseSize = 10
)

p_chp_frag <- plotGroups(
  ArchRProj = chp_arch, 
  groupBy = "celltype3", 
  colorBy = "cellColData", 
  name = "log10(nFrags)",
  plotAs = "violin",
  alpha = 0.4,
  baseSize = 10,
  addBoxPlot = TRUE
)


p_mic_frag <- plotGroups(
  ArchRProj = mic_arch, 
  groupBy = "ct", 
  colorBy = "cellColData", 
  name = "log10(nFrags)",
  plotAs = "violin",
  alpha = 0.4,
  baseSize = 10,
  addBoxPlot = TRUE
)


###
markersGS_mic <- getMarkerFeatures(
  ArchRProj = mic_arch, 
  useMatrix = "GeneScoreMatrix", 
  groupBy = "ct",
  k=5,
  bias = c("TSSEnrichment", "log10(nFrags)"),
  testMethod = "wilcoxon"
)

# mic subcluster 
stress <- c("HSP90AA1", "HSP90B1","NLRP3", "S110B", "HSP70")
#inflam TMEM163, CPEB4, CD83, APOE, IL1B, IL15, HIF1A, spp1, LRRK2. clec7a
inflam <- c("TMEM163", "CD83","IL1B", "IL15")
homeo <- c("P2RY12", "MRC1","MERTK", "CXCL12")
ribo <- c("FTL", "FTH1", "RPS27", "RPS11", "RPL19", "RPL23")
neu <- c("NRG3", "NTM", "NCAM1")

markergenes_mic <- c(stress,inflam,homeo,ribo,neu)
heatmapGS <- markerHeatmap(
  seMarker = markersGS_mic, 
  cutOff = "FDR <= 0.5 & Log2FC >= 0", 
  labelMarkers = markergenes_mic ,
  transpose = TRUE
)


