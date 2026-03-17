rm(list=ls())
library(SiPSiC)
library(tidyverse)
library(SingleCellExperiment)
library(Seurat)
library(dplyr)
library(tidyverse)
library(circlize)
library(ComplexHeatmap)

setwd("/restricted/projectnb/chengcancer/Chathura/projects/ALS_figures_new2_250714/fig1_global/pando_cmb")
pos_reg <- readRDS("pos_reg.rds")
neg_reg <- readRDS("neg_reg.rds")

chp <- readRDS("../merged_peak_act_added.RDS")
geneCountsMatrix <- chp@assays$RNA@data

assayData <- SingleCellExperiment(assays = list(counts = geneCountsMatrix))

identical(colnames(chp), colnames(assayData))

for (i in 1:length(pos_reg ))
  #for (i in 1:5)
{
  pw_name <- names(pos_reg)[[i]]
  print(pw_name)
  pathwayGenesList <- pos_reg[[i]]
  scoresAndIndices <- getPathwayScores(counts(assayData), pathwayGenesList) # The third parameter, percentForNormalization, is optional; If not specified, its value is set to 5.
  pathwayScoresOfCells <- scoresAndIndices$pathwayScores
  pathwayGeneIndices <- scoresAndIndices$index
  df <- as.data.frame(pathwayScoresOfCells)
  rownames(df) <- colnames(chp)
  colnames(df) <- pw_name
  chp <- AddMetaData(object = chp, metadata = df)
}
#write.csv(chp@meta.data,"cmb_meta_wi_sp.csv")


chp_meta <- read.csv("cmb_meta_wi_sp.csv")
chp_meta_sel <- chp_meta[, 49:ncol(chp_meta)]
chp_meta_sel$ct_mod <- chp_meta$ct_mod

#chp_meta_sel$ct_wit_dis <- gsub(pattern="ALS_",replacement="",chp_meta_sel$ct_wit_dis)
#chp_meta_sel$ct_wit_dis <- gsub(pattern="CTL_",replacement="",chp_meta_sel$ct_wit_dis)

grouped_data <- chp_meta_sel %>%
  group_by(ct_mod) %>%
  summarise(across(everything(), mean))

get_top_by_group <- function(grouped_mean_data,top_n=15) {
  # Pivot the data to long format
  long_data <- grouped_mean_data %>%
    pivot_longer(
      cols = -ct_mod,  # Keep group column, melt all others
      names_to = "variable",
      values_to = "mean_value"
    ) %>%
    # Sort within each group
    group_by(ct_mod) %>%
    arrange(desc(mean_value), .by_group = TRUE) %>%
    slice_head(n = top_n) %>%
    ungroup()
  
  return(long_data)
}

top_10 <- get_top_by_group(grouped_data,top_n = 15)

f1 = colorRamp2(c(0,1,2), c("white","#E28699","#D33F6A"))

grouped_data <- as.data.frame(grouped_data)
rownames(grouped_data) <- grouped_data$ct_mod
grouped_data$ct_mod <- NULL

heatmap_matrix <- top_10 %>%
  # Pivot wider, with ct_wit_dis as row names
  pivot_wider(
    names_from = variable,
    values_from = mean_value
  ) %>%
  # Set ct_wit_dis as row names
  tibble::column_to_rownames(var = "ct_mod")

heatmap_matrix[is.na(heatmap_matrix)] <- 0
heatmap_matrix_t <- t(heatmap_matrix)

library(RColorBrewer)
colorzz=brewer.pal(12,"Set3")

cols_ct <- c("Mesen" ="#8DD3C7","Epi"="#df4ec8","Epen"="#BEBADA",
             "MAC"="#FB8072","Endo"="#80B1D3","T-cell"="#FDB462","Fibro"="#B3DE69",
             "Peri"="#FCCDE5","SMC"="#BC80BD","Mic"="#FF5252")

# Create the column annotation
column_ha <- HeatmapAnnotation(
  "Cell Type" = colnames(heatmap_matrix_t),  # Use the column names as annotation data
  col = list("Cell Type" = cols_ct), # Use the named color vector
  show_annotation_name = TRUE,
  annotation_name_side = "left", # Put annotation names to the left
  annotation_legend_param = list("Cell Type" = list(title = "Cell Type"))  # Add legend title
)




library(ComplexHeatmap)
col_fun <- colorRamp2(
  c(-3,0,3),  # value range
  c("blue","white", "red")                        # color mapping
)

scaled_matrix <- scale(heatmap_matrix_t)

min_scale <- min(scaled_matrix, na.rm = TRUE)
max_scale <- max(scaled_matrix, na.rm = TRUE)



my_palette <- colorRampPalette(c("lightblue", "white", "red"))(100)
col_fun <- colorRamp2(
  c(-0.5, 0, 3),   # Control points: white exactly at 0
  c("lightblue", "white", "red")
)


p <- Heatmap(scale(heatmap_matrix_t),name="Average TF program expression",
             bottom_annotation = column_ha,
             clustering_method_columns = "ward.D2",
             cluster_rows = T,cluster_columns = T,
             col = col_fun,
             row_names_gp = grid::gpar(fontsize = 6))


ht <- draw(p)

row_dend <- row_dend(ht)
row_order <- row_order(ht)

rownames_in_order <- rownames(heatmap_matrix_t)[row_order]

write.csv(rownames_in_order,"tf_rownames_in_order.csv")