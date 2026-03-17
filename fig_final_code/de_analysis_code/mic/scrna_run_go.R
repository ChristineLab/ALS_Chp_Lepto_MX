rm(list=ls())
library(cowplot)
library(clusterProfiler)
library(org.Hs.eg.db)
library(ggpubr)
library(cowplot)
library(Seurat)
library(enrichplot)
library(org.Hs.eg.db)
library(GO.db)
library(simplifyEnrichment)
library(plyr)
library(ggplot2)

run_go_enrichment <- function(genes,catgory,name)
{
  
  genes <- AnnotationDbi::select(org.Hs.eg.db, keys = genes,columns = c("ENTREZID", "SYMBOL"),keytype = "SYMBOL")
  without_entrez <- genes[is.na(genes$ENTREZID),]
  write.csv(without_entrez,paste0(name,catgory,"without_entrez_genes.csv"))
  bp_go <- enrichGO(genes$ENTREZID,OrgDb = org.Hs.eg.db, ont = "BP",readable = T)
  cc_go <- enrichGO(genes$ENTREZID,OrgDb = org.Hs.eg.db, ont = "CC",readable = T)
  mf_go <- enrichGO(genes$ENTREZID,OrgDb = org.Hs.eg.db, ont = "MF",readable = T)
  
  write.csv(bp_go@result,paste0(catgory,"_",name,"_BP.csv"))
  write.csv(cc_go@result,paste0(catgory,"_",name,"_MF.csv"))
  write.csv(mf_go@result,paste0(catgory,"_",name,"_CC.csv"))
  
  go_diff_bp <- bp_go@result[bp_go@result$p.adjust<=0.05,]
  go_diff_cc <- cc_go@result[cc_go@result$p.adjust<=0.05,]
  go_diff_mf <- mf_go@result[mf_go@result$p.adjust<=0.05,]
  
  #if (length(go_diff_bp$ID)>10) {
  #  mat_bp = GO_similarity(go_diff_bp$ID,ont="BP")
  #  df_bp = simplifyGO(mat_bp)
    
  #  go_fig = ht_clusters(mat_bp,df_bp$cluster,use_raster=T)
  #  svg(filename=paste0(catgory,"_",name,"_BP_",".svg"))
  #  plot(go_fig)
  #  dev.off()
    
  #  saveRDS(c(mat_bp,df_bp),paste0(catgory,"_",name,"_BP_","simplyfi.RDS")) 
  #}
  
  #if (length(go_diff_cc$ID)>10) {
  #  mat_cc = GO_similarity(go_diff_cc$ID,ont="CC")
  #  df_cc = simplifyGO(mat_cc)
    
  #  go_fig = ht_clusters(mat_cc,df_cc$cluster,use_raster=T)
  #  svg(filename=paste0(catgory,"_",name,"_CC_",".svg"))
  #  plot(go_fig)
  #  dev.off()
    
  #  saveRDS(c(mat_cc,df_cc),paste0(catgory,"_",name,"_CC_","simplyfi.RDS")) 
  #}
  
  #if (length(go_diff_mf$ID)>10) {
  #  mat_mf= GO_similarity(go_diff_mf$ID,ont="MF")
  #  df_mf = simplifyGO(mat_mf)
    
  #  go_fig = ht_clusters(mat_mf,df_mf$cluster,use_raster=T)
  #  svg(filename=paste0(catgory,"_",name,"_MF_",".svg"))
  #  plot(go_fig)
  #  dev.off()
    
  #  saveRDS(c(mat_mf,df_mf),paste0(catgory,"_",name,"_MF_","simplyfi.RDS")) 
  #}

}

list_files <- Sys.glob(file.path("../wilcox*0.1_fil_no_cnge_als.MASTres.txt"))

for (df_file in list_files) {
    df <- read.csv(df_file,sep=",")
    name <- unlist(strsplit(df_file, "../"))[2]
    name <- unlist(strsplit(name, "0.1_fil_no_cnge_als.MASTres.txt"))[1]
    name <- unlist(strsplit(name, "wilcox_Microglia_meta_added_240418."))[2]
    print(name)
    print("aaa")
    print(name)
    
    print(head(df))
    up_df <- df %>% filter(fdr<=0.05 & avg_log2FC	>0.25)
    write.csv(up_df,paste0("up_genes_",name,".csv"))
    
    if (length(rownames(up_df)))
    {
      print("Running GO enrichment for UP")
      print(name)
      run_go_enrichment(up_df$genes,"up",name)
    }
    
    down_df <- df %>% filter(fdr<=0.05 & avg_log2FC	< -0.25)
    write.csv(down_df,paste0("down_genes_",name,".csv"))
    if  (length(rownames(down_df)))
    {
      run_go_enrichment(down_df$genes,"down",name)
    }


    }
  



#df_res_fles <- c("limma_voom.csv","edgeR_res.csv","deseq_res.csv","wilcox_res.csv")

#for (df_file in df_res_fles) {
#  df <- read.csv(df_file)
#  name <- unlist(strsplit(df_file, ".csv"))[1]
#  print(name)
#  res <- run_go(df,name)
#  saveRDS(res,paste0(name,"go.RDS"))
#s  }













