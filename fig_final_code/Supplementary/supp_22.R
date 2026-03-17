rm(list = ls())
library(Hmisc)
library(stringr)
library(ggplot2)
library(ComplexHeatmap)
library(RColorBrewer)
library(circlize)
library(msigdbr)
library(tidyverse)
library(ggtree)
library(dplyr)
library(GOSemSim)
library(ggrepel)
library(rrvgo)
library(parallel)
library(dbscan)
library(fpc)
library(metafolio)
setwd("/restricted/projectnb/chengcancer/Chathura/projects/ALS_figures_new2_250714/de_heatmaps")
get_leading_edge <- function(df)
{
  genes <- sapply(strsplit(df$leadingEdge, "\\s+"), `[`)
  names(genes) <- df$pathway
  return(genes)
}

read_df <- function(f_path, direction="up",top_n=20) {
  go_df <- read.csv(f_path)
  go_df <- go_df[go_df$pval<=0.05,]
  if (direction=="up") {
    go_df_top <- go_df[go_df$NES>0,]
    go_df_top  <- go_df_top [order(go_df_top$NES,decreasing = T),]
  }
  
  if (direction=="down") {
    go_df_top <- go_df[go_df$NES<0,]
    go_df_top  <- go_df_top [order(go_df_top$NES,decreasing = F),]
  }
  
  
  go_df_top <- head(go_df_top,n=top_n)
  go_df_top$pathway <- factor(go_df_top$pathway,levels=unique(go_df_top$pathway)) 
  
  return(go_df_top)
}
get_leading_for_fgsea_pathway <- function(path,pathway,dir="up")
{
  fg_df <- read_df(path,direction = dir)
  fg_df$pathway <- gsub(pattern="_",replacement=" ",fg_df$pathway)
  fg_df$pathway <- gsub(pattern="GOBP",replacement="",fg_df$pathway)
  fg_df$pathway <- gsub(pattern="HALLMARK",replacement="",fg_df$pathway)
  pw_set = fg_df[grepl(pathway,fg_df$pathway),]
  anti_leading <- get_leading_edge(pw_set)
  anti_leading <- Reduce(union, anti_leading)
  return(anti_leading)
}

get_de_genes <- function(path,gene_set,name,dir="up",logfc=0)
{
  DEG=read.csv(path)
  #DEG <- DEG[DEG$fdr<0.05,]
  #if (dir=="up") {
  #  DEG <- DEG[DEG$avg_log2FC >logfc,]
  #}
  #if (dir=="down") {
  #  DEG <- DEG[DEG$avg_log2FC < logfc,]
  #}
  
  rownames(DEG) <- DEG$genes
  heat <- DEG[rownames(DEG) %in% gene_set, ]
  heat_sel <- heat[, c("avg_log2FC","genes","fdr")]
  heat_sel <- heat_sel[with(heat_sel, order(avg_log2FC)), ]
  heat_sel$genes <- NULL
  heat_sel <- as.data.frame(heat_sel)
  heat_sel$ct <- name
  heat_sel$genes <- rownames(heat_sel)
  rownames(heat_sel) <- NULL
  return(heat_sel)
}

############# Heat Map for MAC-hi down 
## Figure 2 heatmaps
## FGSEA MAC hi paths
chp_mrc_lo_path <- "/restricted/projectnb/chengcancer/Chathura/projects/Chp_231011/analysis/chp_mic_removed/diff_exp_241006/sc_methods/fgesa_analysis/CPhi-BAM_GOBP_HALLMARK.gmt_fdr_fgseaRes_fc_rank_fgseaRes.csv"
lepto_mrc_lo_path <- "/restricted/projectnb/chengcancer/Chathura/projects/Lepto_231112/new_analysis_240301/harmony_correction/diff_exp_241006/sc_methods/fgesa_analysis/MAC-MRC-low_GOBP_HALLMARK.gmt_fdr_fgseaRes_fc_rank_fgseaRes.csv"

# DE MAC hi paths
chp_mrc_lo_de_path <- "/restricted/projectnb/chengcancer/Chathura/projects/Chp_231011/analysis/chp_mic_removed/diff_exp_241006/sc_methods/wilcox_chp_only.RDS.CPhi-BAM0.1_fil_no_cnge_als.MASTres.txt"
lepto_mrc_lo_de_path <- "/restricted/projectnb/chengcancer/Chathura/projects/Lepto_231112/new_analysis_240301/harmony_correction/diff_exp_241006/sc_methods/wilcox_merged.RDS.MAC-MRC-low0.1_fil_no_cnge_als.MASTres.txt"


# fgsea MAC low paths
chp_mrc_hi_path <- "/restricted/projectnb/chengcancer/Chathura/projects/Chp_231011/analysis/chp_mic_removed/diff_exp_241006/sc_methods/fgesa_analysis/CPlo-BAM_GOBP_HALLMARK.gmt_fdr_fgseaRes_fc_rank_fgseaRes.csv"
lepto_mrc_hi_path <- "/restricted/projectnb/chengcancer/Chathura/projects/Lepto_231112/new_analysis_240301/harmony_correction/diff_exp_241006/sc_methods/fgesa_analysis/MAC-MRC-hi_GOBP_HALLMARK.gmt_fdr_fgseaRes_fc_rank_fgseaRes.csv"

# DE MAC low paths
chp_mrc_hi_de_path <- "/restricted/projectnb/chengcancer/Chathura/projects/Chp_231011/analysis/chp_mic_removed/diff_exp_241006/sc_methods/wilcox_chp_only.RDS.CPlo-BAM0.1_fil_no_cnge_als.MASTres.txt"
lepto_mrc_hi_de_path <- "/restricted/projectnb/chengcancer/Chathura/projects/Lepto_231112/new_analysis_240301/harmony_correction/diff_exp_241006/sc_methods/wilcox_merged.RDS.MAC-MRC-hi0.1_fil_no_cnge_als.MASTres.txt"

#GOBP_ANTIGEN_PROCESSING_AND_PRESENTATION_OF_PEPTIDE_OR_POLYSACCHARIDE_ANTIGEN_VIA_MHC_CLASS_II
#GOBP_ANTIGEN_PROCESSING_AND_PRESENTATION_OF_EXOGENOUS_ANTIGEN

cluster_df <- read.csv("/restricted/projectnb/chengcancer/Chathura/projects/ALS_figures_new2_250714/fig2_mac/combined_heatmap/mac_top_clusters.csv")
anti <- cluster_df[cluster_df$clus==13,]$pathways

gsub(",", "|", anti)
#anti <- "GOBP_ANTIGEN_PROCESSING_AND_PRESENTATION_OF_PEPTIDE_OR_POLYSACCHARIDE_ANTIGEN_VIA_MHC_CLASS_II|GOBP_ANTIGEN_PROCESSING_AND_PRESENTATION_OF_EXOGENOUS_ANTIGEN"

chp_mrc_hi_df <- read.csv(chp_mrc_hi_path)
chp_mrc_hi_df[chp_mrc_hi_df$pathway %in% anti,]
mhc2_chp_mrc_hi <- chp_mrc_hi_df[chp_mrc_hi_df$pathway %in% anti,]
mhc2_chp_mrc_hi_genes <- unique(unlist(strsplit(mhc2_chp_mrc_hi$leadingEdge, " ")))

lepto_mrc_hi_df <- read.csv(lepto_mrc_hi_path)
mhc2_lepto_mrc_hi   <- lepto_mrc_hi_df[lepto_mrc_hi_df$pathway %in% anti, ]
mhc2_lepto_mrc_hi_genes <- unique(unlist(strsplit(mhc2_lepto_mrc_hi$leadingEdge, " ")))


chp_mrc_low_df <- read.csv(chp_mrc_lo_path)
mhc2_chp_mrc_lo <- chp_mrc_low_df[chp_mrc_low_df$pathway %in% anti, ]
mhc2_chp_mrc_lo_genes <- unique(unlist(strsplit(mhc2_chp_mrc_lo $leadingEdge, " ")))

lepto_mrc_lo_df  <- read.csv(lepto_mrc_lo_path)
mhc2_lepto_mrc_lo  <- lepto_mrc_lo_df[lepto_mrc_lo_df$pathway %in% anti, ]
mhc2_lepto_mrc_lo_genes <- unique(unlist(strsplit(mhc2_lepto_mrc_lo$leadingEdge, " ")))


mhc_genes <- unique(c(mhc2_chp_mrc_hi_genes,mhc2_lepto_mrc_hi_genes,mhc2_chp_mrc_lo_genes,mhc2_lepto_mrc_lo_genes))

total_anti_leading <-mhc_genes

chp_mac_hi_de <- get_de_genes(chp_mrc_lo_de_path,total_anti_leading,"chp_mac_hi","down")
chp_mac_low_de <- get_de_genes(chp_mrc_hi_de_path,total_anti_leading,"chp_mac_low","down")

lepto_mac_hi_de <- get_de_genes(lepto_mrc_lo_de_path,total_anti_leading,"lepto_mac_hi","down")
lepto_mac_low_de <- get_de_genes(lepto_mrc_hi_de_path,total_anti_leading,"lepto_mac_low","down")

#concat_de <- bind_rows(chp_mac_hi_de,chp_mac_low_de,lepto_mac_hi_de,lepto_mac_low_de)
concat_de <- bind_rows(chp_mac_hi_de,lepto_mac_hi_de,chp_mac_low_de,lepto_mac_low_de)

library(tidyr)
library(readxl)

concat_de_sel <- concat_de %>% select(-fdr)

df_wide <- concat_de_sel %>%
  pivot_wider(names_from = ct, values_from = avg_log2FC) %>%
  column_to_rownames("genes")

#df_wide$source <- NULL
df_wide[is.na(df_wide)] <- 0
cell_size <- unit(5, "pt")

concat_de_fdr <- concat_de %>% select(-avg_log2FC)

df_wide_fdr <- concat_de_fdr %>%
  pivot_wider(names_from = ct, values_from = fdr) %>%
  column_to_rownames("genes")

wide_de_fdr <- df_wide_fdr[match(rownames(df_wide), rownames(df_wide_fdr)), ]

# Specify the columns you want to check
de_columns <- c("chp_mac_hi","lepto_mac_hi","chp_mac_low","lepto_mac_low")
wide_de_fdr <- wide_de_fdr %>%
  filter(rowSums(across(all_of(de_columns), ~ .x < 0.05),na.rm = TRUE) >= 2)

wide_de_fdr <- wide_de_fdr
wide_de_fdr[is.na(wide_de_fdr)] <- 1

df_wide <- df_wide[rownames(df_wide) %in%  rownames(wide_de_fdr) ,]

df_wide$Genes <- rownames(df_wide)

df_joined <- df_wide %>%
  #arrange(functions) %>%
  rowwise() %>%
  mutate(abs_mean = mean(abs(c_across(c(chp_mac_hi,lepto_mac_hi,chp_mac_low,lepto_mac_low))), na.rm = TRUE)) %>%
  ungroup() %>%  # ungroup after rowwise
  slice_max(abs_mean, n = 30)


df_joined_new <- as.data.frame(df_joined)
rownames(df_joined_new) <- df_joined$Genes
rownames(df_joined_new) <- df_joined_new$Genes
df_joined_new$Genes <- NULL
df_joined_new$abs_mean <- NULL

wide_de_fdr <- wide_de_fdr[rownames(wide_de_fdr) %in% rownames(df_joined_new),]
wide_de_fdr <- wide_de_fdr[rownames(df_joined_new), , drop = FALSE]



reshaped_concat <- reshape(concat_de, idvar = "genes", timevar = "ct", direction = "wide")
rownames(reshaped_concat) <- reshaped_concat$genes
reshaped_concat$genes <- NULL


col_colors_lepto <- c("#80B1D3", "#B3DE69","#80B1D3", "#B3DE69")
cols_source <- c("#b9cc81","#b9cc81","#6a79f7","#6a79f7")

names(col_colors_lepto) <- c("chp_mac_hi","chp_mac_low","lepto_mac_hi","lepto_mac_low")
names(cols_source) <- c("chp","chp","lepto","lepto")

ha_lepto <- HeatmapAnnotation(
  Source = c("chp","chp","lepto","lepto"),
  Group =c("chp_mac_hi","chp_mac_low","lepto_mac_hi","lepto_mac_low") ,
  col = list(Source=cols_source,Group = col_colors_lepto),
  show_annotation_name = T,
  show_legend = T,
  simple_anno_size = unit(4, "mm")
)


f1 = colorRamp2(
  c(-1.5, -1, 0, 1, 1.5),
  c("#729BE8", "#A0B8F0", "white", "#F0A3B0", "#E76B88")
)
cell_size <- unit(8, "pt")

wide_de_fdr <- wide_de_fdr[,c("chp_mac_hi","chp_mac_low","lepto_mac_hi","lepto_mac_low")]
df_joined_new <- df_joined_new[,c("chp_mac_hi","chp_mac_low","lepto_mac_hi","lepto_mac_low")]

new_heat_bbb <- Heatmap(as.matrix(df_joined_new),
                        name="Log2 FC of locomotion process ",
                        cluster_rows = F,
                        cluster_columns = F,
                        show_row_names = TRUE,
                        show_column_names = TRUE,
                        top_annotation = ha_lepto,
                        #right_annotation = row_anno_combined,
                        col = f1,
                        row_names_gp = grid::gpar(fontsize = 5),
                        rect_gp = gpar(col = "gray", lwd = 1),
                        width = ncol(df_joined_new) * cell_size,  # Total width = cell_size * num_columns
                        height = nrow(df_joined_new) * cell_size,
                        
                        
                        cell_fun = function(j, i, x, y, width, height, fill) {
                          val <- wide_de_fdr[i, j]
                          if (!is.na(val)) {
                            stars <- if (val < 0.001) {
                              "***"
                            } else if (val < 0.01) {
                              "**"
                            } else if (val < 0.05) {
                              "*"
                            } else {
                              ""
                            }
                            
                            if (stars != "") {
                              grid.text(label = stars, x = x, y = y,
                                        gp = gpar(fontsize = 5, col = "black", fontface = "bold"))
                            }
                          }
                        }
)


lgd = Legend(col_fun = f1, title = "log2fc")
draw(new_heat_bbb,heatmap_legend_side = "bottom", annotation_legend_side = "bottom")

svg("new_p_M4.svg",width = 10,height = 10)
draw(new_heat_bbb,heatmap_legend_side = "right", annotation_legend_side = "left")
dev.off()