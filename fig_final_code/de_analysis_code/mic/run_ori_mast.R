rm(list=ls())

args <- commandArgs(trailingOnly = TRUE)
fill_thresh <- args[1]

#https://github.com/nasunmit/scMicroglia/blob/main/8DEGs.MAST.non_early.R
##########################
library(scales)
library(plyr)
library(Seurat)
library(dplyr)
library(harmony)
library(pheatmap)
library(RColorBrewer)
###########################

## Identify DEGs
#######
library(edgeR)
library(limma)
library(MAST)
library(tidyr)

seu_man <- readRDS("../seu_obj.RDS")
Micro <- subset(seu_man, subset = CellType == 'Micro')
DefaultAssay(Micro) <- "RNA"
Micro$nCount_RNA <- colSums(Micro@assays$RNA@counts)
Micro <- NormalizeData(Micro)
Micro <- FindVariableFeatures(Micro)
Micro <- ScaleData(Micro)

Micro[["percent.ribo"]] <- PercentageFeatureSet(Micro, pattern = "^RP[SL]")
Micro[["percent.mt"]] <- PercentageFeatureSet(Micro, pattern = "^MT-")

meta=Micro@meta.data
table(meta$Condition)

## make sure data slot is log2 normalized 
tpm_norm <- NormalizeData(Micro,scale.factor = 1e6)
#https://github.com/satijalab/seurat/issues/2496
data <- as.matrix(Micro@assays$RNA@data)
data <- log(expm1(data ) + 1, 2)


## cell type
tb=table(meta$CellType)
ctps=names(sort(tb,decreasing = T))

Idents(Micro) <-"CellType"
Idents(tpm_norm)<-"CellType"

for (c in ctps){
  print(c)
  
  # Run wilcox seurat 
  nu=subset(Micro,idents=c)
  nu=SetIdent(nu,value="Condition")
  pvnu=FindMarkers(nu,ident.1="ALS",ident.2="PN",test.use="wilcox",min.pct = 0.1,pseudocount.use = 0.01,logfc.threshold=0) 
  saveRDS(pvnu,paste0(c,"wilcox_ALS_vs_CON.rds"))
  write.table(pvnu,paste0(c,"wilcox_ALS_vs_CON.txt"),quote=F,col.names=T,row.names=T,sep="\t")
  
  expressed_genes <- rownames(pvnu)
  print("Seurat expressed genes")
  print(length(expressed_genes))
  
  ###
  print("------------------------------------------")
  print("Running MAST")
  

  #tmpmeta=meta[meta$cell_type==c,]
  #tmpmeta=droplevels(tmpmeta)
  #tmpdata=data[,rownames(tmpmeta)]
  #group=as.character(tmpmeta$Condition)
  #table(group)
  #age=tmpmeta$AGEYEARS
  #sex=tmpmeta$sex
  #batch = tmpmeta$batch
  #mt=tmpmeta$percent.mt
  #rp=tmpmeta$percent.ribo
  
  #### MAST   age+sex+pmi+tdp
  #log_counts <- tmpdata
  #fData <- data.frame(names = rownames(log_counts))
  #rownames(fData) <- rownames(log_counts)
  #cData <- data.frame(cond = group,age=age,sex=sex,mt=mt,rp=rp,batch=batch)
  #cData$cond=relevel(factor(cData$cond),"CTL")
  #rownames(cData) <- colnames(log_counts)
  
  #obj <- FromMatrix(log_counts, cData, fData)
  #obj <- obj[expressed_genes, ]
  #print("MAST expressed genes")
  #print(length(rownames(obj)))
  #obj <- obj[which(freq(obj)>0.1),]
  #colData(obj)$cngeneson <- scale(colSums(assay(obj) > 0))
  
  #cond <- factor(colData(obj)$cond)
  
  ##zlmCond <- zlm(~ cond+age+sex+mt+rp, obj)
  #summaryCond <- summary(zlmCond, doLRT = "condALS")
  
  #summaryDt <- summaryCond$datatable
  #res <- merge(summaryDt[contrast=='condALS' & component=='H',.(primerid, `Pr(>Chisq)`)], #hurdle P values
  #             summaryDt[contrast=='condALS' & component=='logFC', .(primerid, coef, ci.hi, ci.lo)], by='primerid') #logFC coefficients
  
  #res[,fdr:=p.adjust(`Pr(>Chisq)`, 'fdr')]
  #res=as.data.frame(res)
  
  #write.table(res,file=paste(paste(fid,c,sep = '.'),'0.1_fil_no_cnge_als.MASTres.txt',sep=''),sep = '\t',row.names = F,quote = F)
}
