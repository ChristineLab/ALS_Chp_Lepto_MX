library(fgsea)
library(data.table)
library(ggplot2)

setwd("/restricted/projectnb/chengcancer/Chathura/projects/Chp_231011/analysis/chp_mic_removed/diff_exp_241006/psudo_bulk/fgesa_analysis/")
order_df <- function(df,order_column)
    {
      print(head(df[[order_column]]))
      df_fc_oredred <- df[order(df[[order_column]]),]
      #df_fc_oredred <- cbind(rownames(df_fc_oredred), data.frame(df_fc_oredred, row.names=NULL))
      sel_rank <- df_fc_oredred[,c("gene",order_column)]
      colnames(sel_rank) <- c("ID","t")
      ranks <- setNames(sel_rank$t, sel_rank$ID)
      #str(ranks)
      
      return(ranks)
    }

all.gmt.file = "/restricted/projectnb/chengcancer/Chathura/projects/gmt_files/new_gmt/GOBP_HALLMARK.gmt"
#c5.all.gmt.file = '/restricted/projectnb/chengcancer/Chathura/projects/gmt_files/new_gmt/c5.all.v2023.2.Hs.symbols.gmt'
#c5.go.gmt.file = '/restricted/projectnb/chengcancer/Chathura/projects/gmt_files/new_gmt/c5.go.v2023.2.Hs.symbols.gmt'
#c2.all.gmt.file = '/restricted/projectnb/chengcancer/Chathura/projects/gmt_files/new_gmt/c2.all.v2023.2.Hs.symbols.gmt'
#hs.gmt.file = '/restricted/projectnb/chengcancer/Chathura/projects/gmt_files/new_gmt/h.all.v2023.2.Hs.symbols.gmt'
#gobp.hs.file = "/restricted/projectnb/chengcancer/Chathura/projects/gmt_files/new_gmt/GOBP_HALLMARK.gmt"

#pathway_files <- c(all.gmt.file,c5.all.gmt.file,c5.all.gmt.file,c2.all.gmt.file,hs.gmt.file,gobp.hs.file)

pathway_files <- c(all.gmt.file)

list_files <- Sys.glob(file.path("../*_deseq_res.csv"))


for (df_file in list_files) {
  df <- read.csv(df_file,sep=",")
  name <- unlist(strsplit(df_file, "../"))[2]
  name <- unlist(strsplit(name, ".csv"))[1]
  print(name)
  
  #df$p_val_adj <- as.numeric(df$p_val_adj)
  #df$avg_logFC <- as.numeric(df$avg_logFC)
  
  df$fdr_sign_log2 <- (-log10(df$p_val_adj)) * sign(df$avg_logFC)
  df$fdr_sign_power_log2 <- (-log10(df$p_val_adj)) * (df$avg_logFC)
  
  for (pathway in pathway_files)
  {
    ## FC ordering 
    pathways <- gmtPathways(pathway)
    print(pathway)
    pw_name <- unlist(strsplit(pathway, "new_gmt/"))[2]
    pw_name <- unlist(strsplit(pw_name, ".symbols.gmt"))[1]
    print(pw_name)
  
  ## FC ordering 
  fc_coef_rank <- order_df(df,"avg_logFC")
  fc_coef_rank <- fc_coef_rank[is.finite(fc_coef_rank)]
  fgseaRes_fc_rank_res <- fgsea(pathways, fc_coef_rank, minSize=15, maxSize=500, eps= 0.0)
  fwrite(fgseaRes_fc_rank_res[order(pval), ], file=paste0(name,"_",pw_name,"_","fdr_fgseaRes_fc_rank","_fgseaRes.csv"), sep=",", sep2=c("", " ", ""))
  write.csv(fc_coef_rank,paste0(name,"_",pw_name,"_","deseq_fdr_fgseaRes_fc_rank","_RANK.txt"))
  
  ## fdr_sign_log2 
  #fc_fdr_sign_log2_rank <- order_df(df,"fdr_sign_log2")
  #fc_fdr_sign_log2_rank_res <- fgsea(pathways, fc_fdr_sign_log2_rank, minSize=15, maxSize=500, eps= 0.0)
  #fwrite(fc_fdr_sign_log2_rank_res[order(pval), ], file=paste0(name,"_",pw_name,"_","fdr_sign_log2","_fgseaRes.csv"), sep=",", sep2=c("", " ", ""))
  #write.csv(fc_fdr_sign_log2_rank,paste0(name,"_",pw_name,"_","fdr_sign_log2","_RANK.txt"))
  
  ## fdr_sign_power_log2 
  #fdr_sign_power_log2_rank <- order_df(df,"fdr_sign_power_log2")
  #fdr_sign_power_log2_rank_res <- fgsea(pathways, fdr_sign_power_log2_rank, minSize=15, maxSize=500, eps= 0.0)
  #fwrite(fdr_sign_power_log2_rank_res[order(pval), ], file=paste0(name,"_",pw_name,"_","fdr_sign_power_log2","_fgseaRes.csv"), sep=",", sep2=c("", " ", ""))
  #write.csv(fdr_sign_power_log2_rank,paste0(name,"_",pw_name,"_","fdr_sign_power_log2","_RANK.txt"))
  
  }
  
}

