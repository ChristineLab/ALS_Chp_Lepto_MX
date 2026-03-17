rm(list=ls())

# --- Libraries ---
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
library(RColorBrewer)
setwd("/restricted/projectnb/chengcancer/Chathura/projects/ALS_figures_new2_250714/fig_final_code/fig2_code")

# Load custom ggplot theme and helper functions (plot_violin, get_de_genes, etc.)
source("/restricted/projectnb/chengcancer/Chathura/projects/ALS_proposal_figures/ggpub_thems.R")
source("/restricted/projectnb/chengcancer/Chathura/projects/ALS_figures_new_240310/scripts/R/helper_functions.R")

###############################################################################################################
## Fig 2A/B: BAM subtype UMAPs and Fig 2D/F: Violin plots
###############################################################################################################

# --- Gene sets ---
# MHC class II antigen presentation gene set (used for module scoring)
mhc2_set2 <- list(
  c(
    "IFI30", "CTSD", "CTSE", "CTSL", "CTSV", "CTSS", "DNM2", "PIKFYVE",
    "FCER1G", "MARCHF8", "FCGR2B", "PYCARD", "HLA-DMA", "HLA-DMB",
    "HLA-DOA", "HLA-DOB", "HLA-DPA1", "HLA-DPB1", "HLA-DQA1", "HLA-DQA2",
    "HLA-DQB1", "HLA-DQB2", "HLA-DRA", "HLA-DRB1", "HLA-DRB3", "HLA-DRB4",
    "HLA-DRB5", "TREM2", "MARCHF1", "ARL8B", "LGMN", "B2M", "THBS1",
    "TRAF6", "CTSF", "CD74"
  )
)

# GO:BP "response to peptide" gene set (secondary module score)
response_to_peptide <- c(
  "BCAR3", "CD36", "FOS", "HDAC9", "IRS2", "LGMN", "NR4A1", "NR4A2",
  "PID1", "TBC1D4", "VIM"
)

# --- Color palettes ---
colorzz <- brewer.pal(11, "Set3")
cols_ct_als <- c("CTL" = "#CCEBC5", "ALS" = "#BC80BD")

# Full lepto cell type palette (all cell types)
cols_ct_orig <- c(
  "ENDO" = colorzz[1], "FIBRO" = colorzz[3], "IMMUNE" = colorzz[4],
  "PERI" = colorzz[5], "SMC" = colorzz[6], "EPEN" = colorzz[7],
  "MESEN" = colorzz[10], "EPI" = colorzz[11]
)
# Lepto-specific fine-grained palette
cols_ct_lepto <- c(
  "Art_endo" = colorzz[1], "Cap_endo" = colorzz[2], "Vein_endo" = colorzz[3],
  "Fibro_1" = colorzz[4], "Fibro_2" = colorzz[5], "Fibro_3" = colorzz[6],
  "Fibro_4" = colorzz[7], "MAC-low" = colorzz[8], "MAC-hi" = colorzz[9],
  "Peri" = colorzz[10], "T-cell" = colorzz[11], "SMC" = colorzz[12]
)

# Immune (BAM) subtype palette
cols_ct_immune <- c("TCELL" = colorzz[8], "MAC-hi" = colorzz[5], "MAC-low" = colorzz[7])
cols_ct_immune2 <- c("TCELL" = colorzz[8], "MAC-hi" = "#80B1D3", "MAC-low" ="#B3DE69")

###############################################################################################################
## Leptomeninges BAM processing (Fig 2A)
###############################################################################################################

# Load pre-processed leptomeninges Seurat object and subset to BAM subtypes only
lepto <- readRDS("/restricted/projectnb/chengcancer/Chathura/projects/ALS_figures_new_240310/preprocessing/lepto_processed.RDS")
Idents(lepto) <- "cell_type"
lepto_immune <- subset(lepto, idents = c("MAC-low","MAC-hi"))

# Re-cluster BAM cells independently within leptomeninges (dims 1:8 appropriate for small subset)
DefaultAssay(lepto_immune) <- "RNA"
lepto_immune <- NormalizeData(lepto_immune)
lepto_immune <- FindVariableFeatures(lepto_immune, nfeatures = 1500)
lepto_immune <- ScaleData(lepto_immune)
lepto_immune <- RunPCA(lepto_immune, features = VariableFeatures(lepto_immune))
# Consider setting a seed for reproducibility:  set.seed(123)
lepto_immune <- FindNeighbors(lepto_immune, dims = 1:8)
lepto_immune <- FindClusters(lepto_immune, resolution = c(0.2, 0.5, 0.8))
lepto_immune <- RunUMAP(lepto_immune, dims = 1:8)

# Reset identities to original cell type labels (not cluster numbers) for plotting
Idents(lepto_immune) <- "cell_type"

# Extract UMAP coordinates and attach cell type; shuffle rows to avoid overplotting bias
embDF_immune=as.data.frame(lepto_immune@reductions$umap@cell.embeddings)
embDF_immune$celltype2=lepto_immune@meta.data[rownames(lepto_immune@reductions$umap@cell.embeddings),"cell_type"]
embDF_immune=embDF_immune[sample(rownames(embDF_immune)),]

#write.csv(embDF_immune,"new_red/lepto_umap_coors.csv")
cols_ct_immune <- c("TCELL" =colorzz[8],"MAC-hi"=colorzz[5],"MAC-low"=colorzz[7])

# Fig 2A: Lepto BAM UMAP
p_umap_lepto <- ggplot(embDF_immune,aes(x=UMAP_1,y=UMAP_2))+
  geom_point(size=0.35,aes(colour = celltype2))+scale_colour_manual(values = cols_ct_immune)+
  theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank(),panel.background = element_blank(), axis.line = element_line(colour = "black"))+
  guides(colour = guide_legend(override.aes = list(size=4)))+theme(legend.key = element_rect(fill = "transparent", colour = "transparent"))

p_umap_lepto
#+ theme_Publication()

###############################################################################################################
## Lepto BAM module scoring and violin plots (Fig 2D/F)
###############################################################################################################

lepto_bam <- lepto_immune

# Score each cell for MHC-II antigen presentation and peptide response gene programs
lepto_bam <- AddModuleScore(lepto_bam, features = mhc2_set2, ctrl = 5, name = "MHCII_new")
lepto_bam <- AddModuleScore(lepto_bam, features = list(response_to_peptide), ctrl = 5, name = "res_peptide")

# Fetch MARCH1 (MHC-I ubiquitin ligase) and MRC1 (mannose receptor, marks MAC-low) expression
lepto_bam <- AddMetaData(lepto_bam, FetchData(lepto_bam, vars = "MARCH1"), col.name = "MARCH1_exp")
lepto_bam <- AddMetaData(lepto_bam, FetchData(lepto_bam, vars = "MRC1"), col.name = "MRC1_exp")
lepto_bam_meta <- lepto_bam@meta.data  # metadata now contains module scores and gene expression

#write.csv(lepto_bam_meta,"new_red/lepto_meta.csv")

# --- Lepto violin plots (using helper function from helper_functions.R) ---

# Fig 2D: MHCII module score by disease (ALS vs CTL), faceted by BAM subtype
p_mhc2 <- plot_violin(lepto_bam_meta, "disease", "MHCII_new1", "disease", cols_ct_als,
                      comparison_list = list(c("ALS", "CTL")), facet_var = "cell_type", xlims=c("CTL","ALS"))

# Fig 2F: MARCH1 expression by disease, faceted by BAM subtype
p_march1 <- plot_violin(lepto_bam_meta, "disease", "MARCH1_exp", "disease", cols_ct_als,
                        comparison_list = list(c("ALS", "CTL")), facet_var = "cell_type", xlims=c("CTL", "ALS"))

# MRC1 expression comparing MAC-low vs MAC-hi (validates subtype identity)
p_mrc1 <- plot_violin(lepto_bam_meta, "cell_type", "MRC1_exp", "cell_type", cols_ct_immune,
                      comparison_list = list(c("MAC-low", "MAC-hi")), xlims=c("MAC-low", "MAC-hi"))

# MHCII module score comparing MAC-low vs MAC-hi (shows subtype-specific antigen presentation)
p_mhc_no_dis <- plot_violin(lepto_bam_meta, "cell_type", "MHCII_new1", "cell_type", cols_ct_immune,
                            comparison_list = list(c("MAC-low", "MAC-hi")), xlims=c("MAC-low", "MAC-hi"))

###############################################################################################################
## Choroid Plexus BAM processing (Fig 2B)
###############################################################################################################

# Load pre-processed ChP Seurat object and subset to BAM subtypes
chp <- readRDS("/restricted/projectnb/chengcancer/Chathura/projects/ALS_figures_new_240310/preprocessing/chp_processed.RDS")
immune_chp <- subset(chp, idents = c("MAC-low","MAC-hi"))

# Re-cluster ChP BAM cells (dims 1:15; ChP has more cells than lepto so more PCs used)
DefaultAssay(immune_chp) <- "RNA"
immune_chp <- NormalizeData(immune_chp)
immune_chp <- FindVariableFeatures(immune_chp, nfeatures = 1500)
immune_chp <- ScaleData(immune_chp)
immune_chp <- RunPCA(immune_chp, features = VariableFeatures(immune_chp))
immune_chp <- FindNeighbors(immune_chp, dims = 1:15)
immune_chp <- FindClusters(immune_chp, resolution = c(0.2, 0.5, 0.8))
immune_chp <- RunUMAP(immune_chp, dims = 1:15)

# Extract UMAP coordinates for ChP BAMs; shuffle for unbiased overplotting
embDF_immune_chp=as.data.frame(immune_chp@reductions$umap@cell.embeddings)
embDF_immune_chp$cell_type=immune_chp@meta.data[rownames(immune_chp@reductions$umap@cell.embeddings),"cell_type"]
embDF_immune_chp=embDF_immune_chp[sample(rownames(embDF_immune_chp)),]

#write.csv(embDF_immune_chp,"new_red/chp_umap_coors.csv")
cols_ct_immune <- c("TCELL" =colorzz[8],"MAC-hi"=colorzz[5],"MAC-low"=colorzz[7])

# Fig 2B: ChP BAM UMAP
p_umap_chp <- ggplot(embDF_immune_chp,aes(x=UMAP_1,y=UMAP_2))+
  geom_point(size=0.35,aes(colour = cell_type))+scale_colour_manual(values = cols_ct_immune)+
  theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank(),panel.background = element_blank(), axis.line = element_line(colour = "black"))+
  guides(colour = guide_legend(override.aes = list(size=4)))+theme(legend.key = element_rect(fill = "transparent", colour = "transparent"))

p_umap_chp
#+ theme_Publication()

###############################################################################################################
## ChP BAM module scoring and violin plots
###############################################################################################################

# Score ChP BAM cells for MHC-II program and fetch marker genes
immune_chp <- AddModuleScore(immune_chp, features = mhc2_set2, ctrl = 5, name = "MHCII_new")

#Subset and add single gene exp
immune_chp <- AddMetaData(immune_chp, FetchData(immune_chp, vars = "MARCH1"), col.name = "MARCH1_exp")
immune_chp <- AddMetaData(immune_chp, FetchData(immune_chp, vars = "MRC1"), col.name = "MRC1_exp")
chp_bam_meta <- immune_chp@meta.data

# --- ChP violin plots ---

# MRC1 and MHCII comparing MAC subtypes (ChP)
p_mrc1_chp_no_dis <- plot_violin(chp_bam_meta, "cell_type", "MRC1_exp", "cell_type", cols_ct_immune,
                                 comparison_list = list(c("MAC-low", "MAC-hi")), xlims=c("MAC-low", "MAC-hi"))

p_mhc_chp_no_dis <- plot_violin(chp_bam_meta, "cell_type", "MHCII_new1", "cell_type", cols_ct_immune,
                                comparison_list = list(c("MAC-low", "MAC-hi")), xlims=c("MAC-low", "MAC-hi"))

# MHCII and MARCH1 by disease status (ALS vs CTL), faceted by subtype (ChP)
p_mhc2_chp <- plot_violin(chp_bam_meta, "disease", "MHCII_new1", "disease", cols_ct_als,
                          comparison_list = list(c("ALS", "CTL")), facet_var = "cell_type", xlims=c("CTL","ALS"))

p_march1_chp <- plot_violin(chp_bam_meta, "disease", "MARCH1_exp", "disease", cols_ct_als,
                            comparison_list = list(c("ALS", "CTL")), facet_var = "cell_type", xlims=c("CTL", "ALS"))

# --- Final UMAP panels with legend on top ---
p_umap_chp <- ggplot(embDF_immune_chp,aes(x=UMAP_1,y=UMAP_2))+
  geom_point(size=0.35,aes(colour = cell_type))+scale_colour_manual(values = cols_ct_immune)+
  theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank(),panel.background = element_blank(), axis.line = element_line(colour = "black"))+
  guides(colour = guide_legend(override.aes = list(size=4)))+theme(legend.key = element_rect(fill = "transparent", colour = "transparent"))

p_umap_chp <- p_umap_chp+theme(legend.position = "top")

# Redraw final violin plots without x-axis title (for cleaner panel layout)
p_mrc1_chp_no_dis <- plot_violin(chp_bam_meta, "cell_type", "MRC1_exp", "cell_type", cols_ct_immune,
                                 comparison_list = list(c("MAC-low", "MAC-hi")), xlims=c("MAC-low", "MAC-hi"))+theme(axis.title.x=element_blank())

p_mhc_chp_no_dis <- plot_violin(chp_bam_meta, "cell_type", "MHCII_new1", "cell_type", cols_ct_immune,
                                comparison_list = list(c("MAC-low", "MAC-hi")), xlims=c("MAC-low", "MAC-hi"))+theme(axis.title.x=element_blank())

p_mrc1 <- plot_violin(lepto_bam_meta, "cell_type", "MRC1_exp", "cell_type", cols_ct_immune,
                      comparison_list = list(c("MAC-low", "MAC-hi")), xlims=c("MAC-low", "MAC-hi"))+theme(axis.title.x=element_blank())

p_mhc_no_dis <- plot_violin(lepto_bam_meta, "cell_type", "MHCII_new1", "cell_type", cols_ct_immune,
                            comparison_list = list(c("MAC-low", "MAC-hi")), xlims=c("MAC-low", "MAC-hi"))+theme(axis.title.x=element_blank())

# Lepto UMAP final version with legend on top
p_umap_lepto <- ggplot(embDF_immune,aes(x=UMAP_1,y=UMAP_2))+
  geom_point(size=0.35,aes(colour = celltype2))+scale_colour_manual(values = cols_ct_immune)+
  theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank(),panel.background = element_blank(), axis.line = element_line(colour = "black"))+
  guides(colour = guide_legend(override.aes = list(size=4)))+theme(legend.key = element_rect(fill = "transparent", colour = "transparent"))
p_umap_lepto <- p_umap_lepto+theme(legend.position = "top")

p_mrc1 <- plot_violin(lepto_bam_meta, "cell_type", "MRC1_exp", "cell_type", cols_ct_immune,
                      comparison_list = list(c("MAC-low", "MAC-hi")), xlims=c("MAC-low", "MAC-hi"))+theme(axis.title.x=element_blank())

p_mhc_no_dis <- plot_violin(lepto_bam_meta, "cell_type", "MHCII_new1", "cell_type", cols_ct_immune,
                            comparison_list = list(c("MAC-low", "MAC-hi")), xlims=c("MAC-low", "MAC-hi"))+theme(axis.title.x=element_blank())

###############################################################################################################
## Fig 2E: MHC regulation gene FC heatmap (CIITA, STAT1, HLA genes, MARCH1, etc.)
###############################################################################################################

library(Seurat)
library(dplyr)
library(reshape2)
library(scCustomize)
library(ggplot2)
library(cowplot)
library(ggpubr)
library(patchwork)
library(ComplexHeatmap)
library(Hmisc)
library(stringr)
library(RColorBrewer)
library(circlize)
library(dplyr)
library(stringr)
library(cluster)
library(stats)
library(proxy)
library(tidyr)
source("/restricted/projectnb/chengcancer/Chathura/projects/ALS_proposal_figures/ggpub_thems.R")

# Load DE result file paths for ChP and Lepto (Wilcoxon + MAST)
cp_de <- Sys.glob(file.path("/restricted/projectnb/chengcancer/Chathura/projects/Chp_231011/analysis/chp_mic_removed/diff_exp_241006/sc_methods/wilcox*MASTres.txt"))
lepto_de <- Sys.glob(file.path("/restricted/projectnb/chengcancer/Chathura/projects/Lepto_231112/new_analysis_240301/harmony_correction/diff_exp_241006/sc_methods/wilcox*MASTres.txt"))
mic_de <-Sys.glob( file.path("/restricted/projectnb/chengcancer/Chathura/projects/MicroGlia_231106/analysis/240312_celltyping/diff_exp_240619/sc_methods/mic_combined/wilcox*MASTres.txt"))

# Read and combine all ChP DE files; extract cell type name from filename
chp_list <- list()
for(fileNum in 1:length(cp_de))
{
  name <- cp_de[[fileNum]]
  name <- unlist(strsplit(name, "wilcox_chp_only.RDS."))[2]
  name <- unlist(strsplit(name, "0.1_fil_no_cnge_als.MASTres.txt"))[1]
  df <-  read.csv(cp_de[[fileNum]])
  df$ct <- name
  chp_list[[fileNum]] <- df
}
chp_con_df <- bind_rows(chp_list)
chp_con_df <- chp_con_df %>% mutate(dir= if_else(avg_log2FC>0,"up","dn"))
#chp_con_df <-chp_con_df[chp_con_df$p_val_adj<=0.05,]

# Read and combine all Lepto DE files
lepto_list <- list()
for(fileNum in 1:length(lepto_de))
{
  name <- lepto_de[[fileNum]]
  name <- unlist(strsplit(name, "wilcox_merged.RDS."))[2]
  name <- unlist(strsplit(name, "0.1_fil_no_cnge_als.MASTres.txt"))[1]
  df <-  read.csv(lepto_de[[fileNum]])
  df$ct <- name
  lepto_list[[fileNum]] <- df
}

lepto_con_df <- bind_rows(lepto_list)
lepto_con_df <- lepto_con_df %>% mutate(dir= if_else(avg_log2FC>0,"up","dn"))
#lepto_con_df <-lepto_con_df[lepto_con_df$p_val_adj<=0.05,]

# Curated gene list: MHC-I/II regulators and antigen processing machinery
genes <- c("CIITA","RFX5","RFXAP","RFXANK","STAT1","IRF1","MARCH1","MARCHF1","UBIQUITIN","UBL3","B2M","CTSS","CTS2","CANX","IFNGR1","PSMB8","PSMB9","TAPBP","ERAP1","ERAP2","NLRC5")

# Filter DE results to curated genes and BAM subtypes only
chp_fil <- chp_con_df[chp_con_df$primerid %in% genes,]
chp_fil <- chp_fil[chp_fil$ct %in% c("CPhi-BAM","CPlo-BAM"),]

lepto_fil <- lepto_con_df[lepto_con_df$primerid %in% genes,]
lepto_fil <- lepto_fil[lepto_fil$ct %in% c("MAC-MRC-hi","MAC-MRC-low"),]
# Harmonize lepto cell type names to match ChP naming convention
lepto_fil$ct[lepto_fil$ct == "MAC-MRC-hi"] <- "CPlo-BAM"
lepto_fil$ct[lepto_fil$ct == "MAC-MRC-low"] <- "CPhi-BAM"

# Pivot FC values to wide matrix (genes × cell types) for heatmap; fill missing with 0
reshaped_df_fc <- lapply(list(mic_fil, chp_fil, lepto_fil), function(df) {
  result <- df %>%
    select(primerid, ct, avg_log2FC) %>%
    pivot_wider(names_from = ct, values_from = avg_log2FC)

  result <- as.data.frame(result)
  rownames(result) <- result$primerid
  result$primerid <- NULL
  result <- as.matrix(result)
  result[is.na(result)] <- 0
  return(result)
})

# Pivot adjusted p-values to wide matrix; fill missing with 1 (non-significant)
reshaped_df_padj <- lapply(list(mic_fil, chp_fil, lepto_fil), function(df) {
  result <- df %>%
    select(primerid, ct, p_val_adj) %>%
    pivot_wider(names_from = ct, values_from = p_val_adj)

  result <- as.data.frame(result)
  rownames(result) <- result$primerid
  result$primerid <- NULL
  result[is.na(result)] <- 1
  result <- as.matrix(result)

  return(result)
})

library(ComplexHeatmap)
library(circlize)

chp_pr_fc <- reshaped_df_fc[[2]]
chp_padj <- reshaped_df_padj[[2]]

lepto_pr_fc <- reshaped_df_fc[[3]]
lepto_padj <- reshaped_df_padj[[3]]

# Helper function: draws a log2FC heatmap with significance stars overlaid per cell
plot_fc_heatmap_with_significance <- function(fc_df, padj_df,
                                              top_ann,
                                              fc_range = c(-2, 0, 2),
                                              fc_colors = c("blue", "white", "red"),
                                              na_color = "grey90",
                                              fontsize = 10,
                                              cluster_rows = FALSE,
                                              cluster_columns = FALSE,
                                              column_title="",
                                              heatmap_name = "logFC") {
  # Ensure inputs are matrices
  fc_mat <- as.matrix(fc_df)
  padj_mat <- as.matrix(padj_df)
  cell_height <- unit(12, "pt")
  cell_width <- unit(12, "pt")

  # Build significance annotation matrix (* p<0.05, ** p<0.01, *** p<0.001)
  annot_mat <- matrix("", nrow = nrow(padj_mat), ncol = ncol(padj_mat))
  annot_mat[padj_mat < 0.05] <- "*"
  annot_mat[padj_mat < 0.01] <- "**"
  annot_mat[padj_mat < 0.001] <- "***"
  rownames(annot_mat) <- rownames(padj_mat)
  colnames(annot_mat) <- colnames(padj_mat)

  # Define color function for fold changes
  col_fun <- colorRamp2(fc_range, fc_colors)

  # Plot heatmap with stars drawn inside cells via cell_fun
  h <-Heatmap(
    fc_mat,
    name = heatmap_name,
    col = col_fun,
    top_annotation = top_ann,
    na_col = na_color,
    cluster_rows = cluster_rows,
    cluster_columns = cluster_columns,
    column_title = column_title,
    width = ncol(fc_mat) * cell_width,
    height = nrow(fc_mat) * cell_height,
    rect_gp = gpar(col = "gray", lwd = 1),
    cell_fun = function(j, i, x, y, width, height, fill) {
      if (!is.na(annot_mat[i, j]) && annot_mat[i, j] != "") {
        grid.text(annot_mat[i, j], x, y, gp = gpar(fontsize = fontsize))
      }
    }
  )

  return(h)
}

rownames(chp_pr_fc)
rownames(lepto_pr_fc)

# STAT1 is absent from lepto DE results — add a zero-FC / non-significant placeholder row
# so both ChP and lepto heatmaps have the same gene set
fc_na_rows <- as.data.frame(matrix(0, nrow = 1, ncol = 2))
rownames(fc_na_rows) <- "STAT1"
colnames(fc_na_rows) <- colnames(lepto_pr_fc)
lepto_mod_df <- rbind(lepto_pr_fc, fc_na_rows)
lepto_mod_df <- as.matrix(lepto_mod_df)

p_na_rows <- as.data.frame(matrix(1, nrow = 1, ncol = 2))
rownames(p_na_rows) <- "STAT1"
colnames(p_na_rows) <- colnames(lepto_pr_fc)
lepto_mod_padj <- rbind(lepto_padj, p_na_rows)
lepto_mod_padj <- as.matrix(lepto_mod_padj)

# Reorder rows to match the curated gene list order
custom_order <- genes
valid_rows_lepto <- custom_order[custom_order %in% rownames(lepto_mod_padj)]
lepto_mod_padj <- lepto_mod_padj[match(valid_rows_lepto, rownames(lepto_mod_padj)), ]
lepto_mod_df <- lepto_mod_df[match(valid_rows_lepto, rownames(lepto_mod_df)), ]

valid_rows_chp <- custom_order[custom_order %in% rownames(chp_padj)]
chp_pr_fc <- chp_pr_fc[match(valid_rows_chp, rownames(chp_pr_fc)), ]
chp_padj <- chp_padj[match(valid_rows_chp, rownames(chp_padj)), ]

# --- Column annotation for ChP heatmap ---
col_colors_chp <- c("#80B1D3", "#B3DE69")
cols_source <- c("#6a79f7","#6a79f7")
names(cols_source) <- c("chp","chp")
names(col_colors_chp) <- c("CPhi-BAM","CPlo-BAM")

ha_chp <- HeatmapAnnotation(
  Source = c("chp","chp"),
  Group =c("CPhi-BAM","CPlo-BAM") ,
  col = list(Source=cols_source,Group=col_colors_chp),
  show_annotation_name = T,
  show_legend = T,
  simple_anno_size = unit(4, "mm")
)

# Draw and save ChP heatmap
chp_h <- plot_fc_heatmap_with_significance(chp_pr_fc, chp_padj,top_ann = ha_chp,column_title = "ChP")
svg("chp_reg_new.svg",width = 5,height = 5)
chp_h
dev.off()

# Ensure lepto columns match ChP column order (CPhi-BAM, CPlo-BAM)
lepto_mod_df <- lepto_mod_df[,c("CPhi-BAM","CPlo-BAM")]
lepto_mod_padj <- lepto_mod_padj[,c("CPhi-BAM","CPlo-BAM")]

# --- Column annotation for Lepto heatmap ---
col_colors_lepto <- c("#80B1D3", "#B3DE69")
cols_source <- c("#b9cc81","#b9cc81")

names(cols_source) <- c("lepto","lepto")
names(col_colors_lepto) <- c("CPhi-BAM","CPlo-BAM")

ha_lepto <- HeatmapAnnotation(
  Source = c("lepto","lepto"),
  Group =c("CPhi-BAM","CPlo-BAM") ,
  col = list(Source=cols_source,Group=col_colors_lepto),
  show_annotation_name = T,
  show_legend = T,
  simple_anno_size = unit(4, "mm")
)

# Draw and save Lepto heatmap
lepto_h <- plot_fc_heatmap_with_significance(lepto_mod_df,lepto_mod_padj,top_ann = ha_lepto,column_title = "Lepto")
svg("lepto_reg_new.svg",width = 5,height = 5)
lepto_h
dev.off()

# Combine ChP and lepto heatmaps side-by-side (+) or stacked (%v%)
ht_list <- chp_h + lepto_h

ht_list <- chp_h %v% lepto_h
draw(lepto_h)

###############################################################################################################
## Fig 2G: MARCH1 vs HLA module score correlation (ChP + Lepto BAMs combined)
###############################################################################################################

# Extract full metadata for each region (all cell types, not just BAMs)
lepto_meta <- lepto@meta.data
chp_meta   <- chp@meta.data

# Add MARCH1 expression to metadata for correlation analysis
lepto_meta$MARCH1_exp <- FetchData(lepto, vars = "MARCH1")[, "MARCH1"]
chp_meta$MARCH1_exp   <- FetchData(chp,   vars = "MARCH1")[, "MARCH1"]

# Filter to BAM subtypes only and remove cells with zero expression in either variable
chp_meta_bam <- chp_meta[chp_meta$cell_type %in% c("MAC-hi", "MAC-low") ,]
lepto_meta_bam <- lepto_meta[lepto_meta$cell_type %in% c("MAC-hi", "MAC-low") ,]

chp_meta_bam <- chp_meta_bam[(chp_meta_bam$hla1!=0 & chp_meta_bam$MARCH1_exp!=0),]
lepto_meta_bam <- lepto_meta_bam[(lepto_meta_bam$hla1!=0 & lepto_meta_bam$MARCH1_exp!=0),]

# Split by subtype and region for combined scatter plot
mac_hi_chp <- chp_meta_bam[chp_meta_bam$cell_type %in% c("MAC-hi") ,]
mac_hi_chp <- mac_hi_chp[,c("cell_type","hla1","MARCH1_exp")]
mac_hi_chp$region <- "chp"

mac_low_chp <-  chp_meta_bam[chp_meta_bam$cell_type %in% c("MAC-low") ,]
mac_low_chp <- mac_low_chp[,c("cell_type","hla1","MARCH1_exp")]
mac_low_chp$region <- "chp"

mac_hi_lepto  <- lepto_meta_bam[lepto_meta_bam$cell_type %in% c("MAC-hi") ,]
mac_hi_lepto <- mac_hi_lepto[,c("cell_type","hla1","MARCH1_exp")]
mac_hi_lepto$region <- "lepto"

mac_low_lepto <- lepto_meta_bam[lepto_meta_bam$cell_type %in% c("MAC-low") ,]
mac_low_lepto <- mac_low_lepto[,c("cell_type","hla1","MARCH1_exp")]
mac_low_lepto$region <- "lepto"

# Combine all four groups into one data frame for faceted scatter
mac_hi_df <- rbind(mac_hi_chp,mac_hi_lepto,mac_low_lepto,mac_low_chp)

# Scatter: MARCH1 exp (x) vs HLA module score (y), colored by region, faceted by BAM subtype
# Single Spearman regression line per facet (not per region)
p_cmb_lepto_chp_mhc_corr <- ggplot(mac_hi_df, aes(x = MARCH1_exp, y = hla1)) +
  geom_point(aes(color = region), alpha = 0.6, size = 1, shape = 16) +
  scale_color_manual(values = c("lepto" = "#b9cc81", "chp" = "#6a79f7")) +
  geom_smooth(method = "lm", se = TRUE, color = "blue") +
  facet_wrap(~ cell_type) +
  theme_minimal() +
  labs(
    x = "MARCH1 exp",
    y = "HLA module score",
    color = "Region"
  ) +
  stat_cor(
    aes(label = paste(..r.label.., ..rr.label.., ..p.label.., sep = "~`,`~")),
    method = "spearman",
    label.x.npc = "left",
    label.y.npc = 1,
    hjust = 0,
    vjust = 3,
    size = 3,
    color = "black",
    p.accuracy = 0.001,
    r.accuracy = 0.01
  ) +
  theme(aspect.ratio = 1) +
  scale_y_continuous(limits = c(min(chp_meta_bam$hla1), 1.5))

svg("cmb_lepto_chp_mhc_corr.svg",height = 5,width = 12)
p_cmb_lepto_chp_mhc_corr
dev.off()

###############################################################################################################
## Antigen presentation DE heatmap (leading-edge genes from MHC-II fgsea cluster 19)
###############################################################################################################

## FGSEA file paths for MAC-hi (CPhi-BAM / MAC-MRC-low) and MAC-low (CPlo-BAM / MAC-MRC-hi)
chp_mrc_lo_path <- "/restricted/projectnb/chengcancer/Chathura/projects/Chp_231011/analysis/chp_mic_removed/diff_exp_241006/sc_methods/fgesa_analysis/CPhi-BAM_GOBP_HALLMARK.gmt_fdr_fgseaRes_fc_rank_fgseaRes.csv"
lepto_mrc_lo_path <- "/restricted/projectnb/chengcancer/Chathura/projects/Lepto_231112/new_analysis_240301/harmony_correction/diff_exp_241006/sc_methods/fgesa_analysis/MAC-MRC-low_GOBP_HALLMARK.gmt_fdr_fgseaRes_fc_rank_fgseaRes.csv"

# DE file paths (used to retrieve per-gene log2FC and FDR)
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

# Load pre-computed pathway cluster assignments; extract pathways from cluster 19 (antigen presentation)
cluster_df <- read.csv("/restricted/projectnb/chengcancer/Chathura/projects/ALS_figures_new2_250714/fig2_mac/combined_heatmap/mac_top_clusters.csv")
anti <- cluster_df[cluster_df$clus==19,]$pathways

gsub(",", "|", anti)
#anti <- "GOBP_ANTIGEN_PROCESSING_AND_PRESENTATION_OF_PEPTIDE_OR_POLYSACCHARIDE_ANTIGEN_VIA_MHC_CLASS_II|GOBP_ANTIGEN_PROCESSING_AND_PRESENTATION_OF_EXOGENOUS_ANTIGEN"

# Collect leading-edge genes from the antigen presentation pathways across all 4 BAM groups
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

# Union of all leading-edge genes across the four BAM groups
mhc_genes <- unique(c(mhc2_chp_mrc_hi_genes,mhc2_lepto_mrc_hi_genes,mhc2_chp_mrc_lo_genes,mhc2_lepto_mrc_lo_genes))
total_anti_leading <-mhc_genes

# Retrieve DE stats (log2FC, FDR) for leading-edge genes from each group's DE file
chp_mac_hi_de <- get_de_genes(chp_mrc_lo_de_path,total_anti_leading,"chp_mac_hi","down")
chp_mac_low_de <- get_de_genes(chp_mrc_hi_de_path,total_anti_leading,"chp_mac_low","down")

lepto_mac_hi_de <- get_de_genes(lepto_mrc_lo_de_path,total_anti_leading,"lepto_mac_hi","down")
lepto_mac_low_de <- get_de_genes(lepto_mrc_hi_de_path,total_anti_leading,"lepto_mac_low","down")

#concat_de <- bind_rows(chp_mac_hi_de,chp_mac_low_de,lepto_mac_hi_de,lepto_mac_low_de)
concat_de <- bind_rows(chp_mac_hi_de,chp_mac_low_de,lepto_mac_hi_de,lepto_mac_low_de)

# Reshape to wide format: rows = genes, columns = BAM groups
reshaped_concat <- reshape(concat_de, idvar = "genes", timevar = "ct", direction = "wide")
rownames(reshaped_concat) <- reshaped_concat$genes
reshaped_concat$genes <- NULL

# Diverging color scale for log2FC (blue = down in ALS, red = up in ALS)
f1 = colorRamp2(c(-1.5,-1,0,1,1.5), c("#4A6FE3", "#8F9DE1","white","#E28699","#D33F6A"))

reshaped_concat_fc <- reshaped_concat[,c("avg_log2FC.chp_mac_hi","avg_log2FC.chp_mac_low","avg_log2FC.lepto_mac_hi","avg_log2FC.lepto_mac_low")]
reshaped_concat_fc[is.na(reshaped_concat_fc)] <- 0

reshaped_concat_fdr <- reshaped_concat[,c("fdr.chp_mac_hi","fdr.chp_mac_low","fdr.lepto_mac_hi","fdr.lepto_mac_low")]
reshaped_concat_fdr[is.na(reshaped_concat_fdr)] <- 1

# Column annotation: BAM group and source region
col_colors_lepto <- c("#80B1D3", "#B3DE69","#80B1D3", "#B3DE69")
cols_source <- c("#6a79f7","#6a79f7","#b9cc81","#b9cc81")

names(col_colors_lepto) <- c("chp_mac_hi","chp_mac_low","lepto_mac_hi","lepto_mac_low")
names(cols_source) <- c("chp","chp","lepto","lepto")

ha_lepto <- HeatmapAnnotation(
  Source = c("lepto","lepto","chp","chp"),
  Group =c("chp_mac_hi","chp_mac_low","lepto_mac_hi","lepto_mac_low") ,
  col = list(Source=cols_source,Group = col_colors_lepto),
  show_annotation_name = T,
  show_legend = T,
  simple_anno_size = unit(4, "mm")
)

cell_size <- unit(8, "pt")

# Filter to genes significant (FDR<0.05) in at least one BAM group
fdr_sig_genes <- reshaped_concat_fdr[rowSums(reshaped_concat_fdr < 0.05, na.rm = TRUE) > 0, ]
reshaped_concat_fc <- reshaped_concat_fc[rownames(fdr_sig_genes), , drop = FALSE]

# Heatmap of log2FC with significance stars overlaid
p_antigen_chp <- Heatmap(reshaped_concat_fc,name="Log2 FC of Anitigen Genes",
                         col = f1,rect_gp = gpar(col = "gray", lwd = 1),
                         clustering_method_columns = "ward.D2",
                         top_annotation=ha_lepto,
                         cluster_rows = F,
                         cluster_columns = F,
                         row_names_gp = grid::gpar(fontsize = 8),
                         width = ncol(reshaped_concat) * cell_size,
                         height = nrow(reshaped_concat) * cell_size,

                         cell_fun = function(j, i, x, y, width, height, fill) {
                           val <- fdr_sig_genes[i, j]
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
                                         gp = gpar(fontsize = 8, col = "black", fontface = "bold"))
                             }
                           }
                         }
)

lgd = Legend(col_fun = f1, title = "log2fc")

svg("new_p_antigen_chp__all_mac_cts_sig_atleast_one_092525.svg",width = 10,height = 10)
draw(p_antigen_chp,heatmap_legend_side = "right", annotation_legend_side = "left")
dev.off()

###############################################################################################################
## Locomotion pathway DE heatmap (leading-edge genes from fgsea cluster 49)
###############################################################################################################

# Load pathway clusters and extract locomotion/cytoskeletal pathway cluster (cluster 49)
cluster_df <- read.csv("/restricted/projectnb/chengcancer/Chathura/projects/ALS_figures_new2_250714/fig2_mac/combined_heatmap/mac_top_clusters.csv")
loco <- cluster_df[cluster_df$clus==49,]$pathways

gsub(",", "|", loco)
#anti <- "GOBP_ANTIGEN_PROCESSING_AND_PRESENTATION_OF_PEPTIDE_OR_POLYSACCHARIDE_ANTIGEN_VIA_MHC_CLASS_II|GOBP_ANTIGEN_PROCESSING_AND_PRESENTATION_OF_EXOGENOUS_ANTIGEN"

# Collect leading-edge genes for locomotion pathways across all 4 BAM groups
chp_mrc_hi_df <- read.csv(chp_mrc_hi_path)
chp_mrc_hi_df[chp_mrc_hi_df$pathway %in% loco,]

mhc2_chp_mrc_hi <- chp_mrc_hi_df[chp_mrc_hi_df$pathway %in% loco,]
mhc2_chp_mrc_hi_genes <- unique(unlist(strsplit(mhc2_chp_mrc_hi$leadingEdge, " ")))

lepto_mrc_hi_df <- read.csv(lepto_mrc_hi_path)
mhc2_lepto_mrc_hi   <- lepto_mrc_hi_df[lepto_mrc_hi_df$pathway %in% loco, ]
mhc2_lepto_mrc_hi_genes <- unique(unlist(strsplit(mhc2_lepto_mrc_hi$leadingEdge, " ")))


chp_mrc_low_df <- read.csv(chp_mrc_lo_path)
mhc2_chp_mrc_lo <- chp_mrc_low_df[chp_mrc_low_df$pathway %in% loco, ]
mhc2_chp_mrc_lo_genes <- unique(unlist(strsplit(mhc2_chp_mrc_lo $leadingEdge, " ")))

lepto_mrc_lo_df  <- read.csv(lepto_mrc_lo_path)
mhc2_lepto_mrc_lo  <- lepto_mrc_lo_df[lepto_mrc_lo_df$pathway %in% loco, ]
mhc2_lepto_mrc_lo_genes <- unique(unlist(strsplit(mhc2_lepto_mrc_lo$leadingEdge, " ")))

mhc_genes <- unique(c(mhc2_chp_mrc_hi_genes,mhc2_lepto_mrc_hi_genes,mhc2_chp_mrc_lo_genes,mhc2_lepto_mrc_lo_genes))
total_loc_leading <-mhc_genes

# Retrieve DE stats for locomotion leading-edge genes
chp_mac_hi_de <- get_de_genes(chp_mrc_lo_de_path,total_loc_leading,"chp_mac_hi","down")
chp_mac_low_de <- get_de_genes(chp_mrc_hi_de_path,total_loc_leading,"chp_mac_low","down")

lepto_mac_hi_de <- get_de_genes(lepto_mrc_lo_de_path,total_loc_leading,"lepto_mac_hi","down")
lepto_mac_low_de <- get_de_genes(lepto_mrc_hi_de_path,total_loc_leading,"lepto_mac_low","down")

#concat_de <- bind_rows(chp_mac_hi_de,chp_mac_low_de,lepto_mac_hi_de,lepto_mac_low_de)
concat_de <- bind_rows(chp_mac_hi_de,lepto_mac_hi_de,chp_mac_low_de,lepto_mac_low_de)

library(tidyr)
library(readxl)

# Pivot log2FC to wide format; fill missing with 0
concat_de_sel <- concat_de %>% select(-fdr)

df_wide <- concat_de_sel %>%
  pivot_wider(names_from = ct, values_from = avg_log2FC) %>%
  column_to_rownames("genes")

#df_wide$source <- NULL
df_wide[is.na(df_wide)] <- 0
cell_size <- unit(5, "pt")

# Pivot FDR to wide format; fill missing with 1
concat_de_fdr <- concat_de %>% select(-avg_log2FC)

df_wide_fdr <- concat_de_fdr %>%
  pivot_wider(names_from = ct, values_from = fdr) %>%
  column_to_rownames("genes")

wide_de_fdr <- df_wide_fdr[match(rownames(df_wide), rownames(df_wide_fdr)), ]

# Keep only genes significant (FDR<0.05) in at least 2 of the 4 BAM groups
de_columns <- c("chp_mac_hi","lepto_mac_hi","chp_mac_low","lepto_mac_low")
wide_de_fdr <- wide_de_fdr %>%
  filter(rowSums(across(all_of(de_columns), ~ .x < 0.05),na.rm = TRUE) >= 2)

wide_de_fdr <- wide_de_fdr
wide_de_fdr[is.na(wide_de_fdr)] <- 1

df_wide <- df_wide[rownames(df_wide) %in%  rownames(wide_de_fdr) ,]

# Select top 30 genes by mean absolute log2FC across groups
df_wide$Genes <- rownames(df_wide)

df_joined <- df_wide %>%
  rowwise() %>%
  mutate(abs_mean = mean(abs(c_across(c(chp_mac_hi,lepto_mac_hi,chp_mac_low,lepto_mac_low))), na.rm = TRUE)) %>%
  ungroup() %>%
  slice_max(abs_mean, n = 30)


df_joined_new <- as.data.frame(df_joined)
rownames(df_joined_new) <- df_joined$Genes
rownames(df_joined_new) <- df_joined_new$Genes
df_joined_new$Genes <- NULL
df_joined_new$abs_mean <- NULL

# Align FDR matrix rows to the selected top genes
wide_de_fdr <- wide_de_fdr[rownames(wide_de_fdr) %in% rownames(df_joined_new),]
wide_de_fdr <- wide_de_fdr[rownames(df_joined_new), , drop = FALSE]


reshaped_concat <- reshape(concat_de, idvar = "genes", timevar = "ct", direction = "wide")
rownames(reshaped_concat) <- reshaped_concat$genes
reshaped_concat$genes <- NULL

# Column annotation for locomotion heatmap
col_colors_lepto <- c("#80B1D3", "#B3DE69","#80B1D3", "#B3DE69")
cols_source <- c("#6a79f7","#6a79f7","#b9cc81","#b9cc81")

names(col_colors_lepto) <- c("chp_mac_hi","chp_mac_low","lepto_mac_hi","lepto_mac_low")
names(cols_source) <- c("chp","chp","lepto","lepto")

ha_lepto <- HeatmapAnnotation(
  Source = c("lepto","lepto","chp","chp"),
  Group =c("chp_mac_hi","chp_mac_low","lepto_mac_hi","lepto_mac_low") ,
  col = list(Source=cols_source,Group = col_colors_lepto),
  show_annotation_name = T,
  show_legend = T,
  simple_anno_size = unit(4, "mm")
)

# Softer diverging palette for locomotion heatmap (distinct from antigen presentation palette)
f1 = colorRamp2(
  c(-1.5, -1, 0, 1, 1.5),
  c("#729BE8", "#A0B8F0", "white", "#F0A3B0", "#E76B88")
)
cell_size <- unit(8, "pt")

# Enforce consistent column order across FC and FDR matrices
wide_de_fdr <- wide_de_fdr[,c("chp_mac_hi","chp_mac_low","lepto_mac_hi","lepto_mac_low")]
df_joined_new <- df_joined_new[,c("chp_mac_hi","chp_mac_low","lepto_mac_hi","lepto_mac_low")]

# Heatmap with significance stars (FDR from wide_de_fdr)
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
                        width = ncol(df_joined_new) * cell_size,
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

svg("new_p_locomotion_092525.svg",width = 10,height = 10)
draw(new_heat_bbb,heatmap_legend_side = "right", annotation_legend_side = "left")
dev.off()

###############################################################################################################
## BAM fgsea pathway heatmap — global clustering across regions and subtypes
###############################################################################################################

# Load helper functions for pathway clustering (Jaccard-based hierarchical clustering)
source("/restricted/projectnb/chengcancer/Chathura/projects/opioid_240709/opoid_figures_new_250408/functions.R")

# Load GMT file (combined GOBP + HALLMARK gene sets) for Jaccard similarity calculation
hu_gmt_f <- "/restricted/projectnb/chengcancer/Chathura/projects/gmt_files/new_gmt/GOBP_HALLMARK.gmt"
hu_gmt <- parse_gmt_file (hu_gmt_f)
top_n = 25  # top N most significant pathways per cell type per direction

# fgsea result paths for all 4 BAM groups (2 regions × 2 subtypes)
lepto_mac_hi_path <- "/restricted/projectnb/chengcancer/Chathura/projects/Lepto_231112/new_analysis_240301/harmony_correction/diff_exp_241006/sc_methods/fgesa_analysis/MAC-MRC-low_GOBP_HALLMARK.gmt_fdr_fgseaRes_fc_rank_fgseaRes.csv"
lepto_mac_low_path <- "/restricted/projectnb/chengcancer/Chathura/projects/Lepto_231112/new_analysis_240301/harmony_correction/diff_exp_241006/sc_methods/fgesa_analysis/MAC-MRC-hi_GOBP_HALLMARK.gmt_fdr_fgseaRes_fc_rank_fgseaRes.csv"

chp_mac_hi_path <- "/restricted/projectnb/chengcancer/Chathura/projects/Chp_231011/analysis/chp_mic_removed/diff_exp_241006/sc_methods/fgesa_analysis/CPhi-BAM_GOBP_HALLMARK.gmt_fdr_fgseaRes_fc_rank_fgseaRes.csv"
chp_mac_low_path <- "/restricted/projectnb/chengcancer/Chathura/projects/Chp_231011/analysis/chp_mic_removed/diff_exp_241006/sc_methods/fgesa_analysis/CPlo-BAM_GOBP_HALLMARK.gmt_fdr_fgseaRes_fc_rank_fgseaRes.csv"

# Load and tag each fgsea result with cell type and region labels
lepto_mac_hi_df <- read.csv(lepto_mac_hi_path)
lepto_mac_hi_df["cell_type"] = "mac_hi_lepto"
lepto_mac_hi_df["region"] = "lepto"

lepto_mac_low_df <- read.csv(lepto_mac_low_path)
lepto_mac_low_df["cell_type"] = "mac_low_lepto"
lepto_mac_low_df["region"] = "lepto"

chp_mac_hi_df <- read.csv(chp_mac_hi_path)
chp_mac_hi_df["cell_type"] = "mac_hi_chp"
chp_mac_hi_df["region"] = "chp"

chp_mac_low_df <- read.csv(chp_mac_low_path)
chp_mac_low_df["cell_type"] = "mac_low_chp"
chp_mac_low_df["region"] = "chp"

# Combine all fgsea results into one data frame
human_df <- rbind(lepto_mac_hi_df,lepto_mac_low_df,chp_mac_hi_df,chp_mac_low_df)
cell_types <- unique(human_df$cell_type)

# Select top N most significant downregulated pathways per region/subtype
chp_top_n_down <- human_df %>%
  filter(pval <= 0.05,NES<0,region == "chp") %>%
  filter(str_detect(pathway, "GOBP|KEGG|HALLMARK"))%>%
  mutate(n_leadingEdge = str_count(leadingEdge, "\\S+")) %>%
  group_by(cell_type) %>%
  slice_min(order_by = padj, n = top_n, with_ties = FALSE) %>%
  ungroup()

lepto_top_n_down <- human_df %>%
  filter(pval <= 0.05,NES<0, region == "lepto") %>%
  filter(str_detect(pathway, "GOBP|KEGG|HALLMARK"))%>%
  mutate(n_leadingEdge = str_count(leadingEdge, "\\S+")) %>%
  group_by(cell_type) %>%
  slice_min(order_by = padj, n = top_n, with_ties = FALSE) %>%
  ungroup()

# Select top N most significant upregulated pathways per region/subtype
chp_top_n_up <- human_df %>%
  filter(pval <= 0.05,NES>0,region == "chp") %>%
  filter(str_detect(pathway, "GOBP|KEGG|HALLMARK"))%>%
  mutate(n_leadingEdge = str_count(leadingEdge, "\\S+")) %>%
  group_by(cell_type) %>%
  slice_min(order_by = padj, n = top_n, with_ties = FALSE) %>%
  ungroup()

lepto_top_n_up <- human_df %>%
  filter(pval <= 0.05,NES>0, region == "lepto") %>%
  filter(str_detect(pathway, "GOBP|KEGG|HALLMARK"))%>%
  mutate(n_leadingEdge = str_count(leadingEdge, "\\S+")) %>%
  group_by(cell_type) %>%
  slice_min(order_by = padj, n = top_n, with_ties = FALSE) %>%
  ungroup()

# Combine all selected pathways and run global Jaccard-based pathway clustering
# cut_height = 0.85 means pathways with >85% gene overlap are merged into one cluster
cmb_hu <- rbind(chp_top_n_up,lepto_top_n_up,chp_top_n_down,lepto_top_n_down)

hu_fin_Df2 <- perform_global_pathway_clustering_with_cut_padj_nes(cmb_hu,hu_gmt,cut_height = 0.85,use = "pval")

cell_types <- unique(cmb_hu$cell_type)

# Helper function: converts clustered NES matrix to consistent format across cell types
# Adds zero columns for missing cell types and extracts cluster membership vector
log_padj_transform <- function(mat,cell_types=NULL) {

  if ("cluster" %in% colnames(mat)) {
    print("cluster col is present ")
    cluster_vector <- setNames(mat$cluster, rownames(mat))
    print(cluster_vector)
    mat <- mat %>% select(-cluster)
  } else {
    cluster_vector <- setNames(rep(NA, nrow(mat)), rownames(mat))
  }
  mat <- as.matrix(mat)
  #mat <- -log10(mat + 1e-300)
  #mat[is.infinite(mat)] <- 300
  mat[is.na(mat)] <- 0

  if (!is.null(cell_types)) {
    missing_types <- setdiff(cell_types, colnames(mat))
    print(missing_types)
    if (length(missing_types) > 0) {
      zero_mat <- matrix(0, nrow = nrow(mat), ncol = length(missing_types),
                         dimnames = list(rownames(mat), missing_types))
      mat <- cbind(mat, zero_mat)

    }

    # Ensure consistent row order
    mat <- mat[,cell_types, drop = FALSE]

  }

  return(list(
    transformed_mat = mat,
    cluster_vector = cluster_vector
  ))
}

list_transformed <- lapply(hu_fin_Df2, function(x) log_padj_transform(x, cell_types = cell_types))

# Extract ChP and Lepto NES matrices; drop the other region's columns to keep each focused
hu_fi_chp <- as.data.frame(list_transformed$chp$transformed_mat)
hu_fi_chp <- hu_fi_chp %>%
  select(-mac_hi_lepto,  -mac_low_lepto)

hu_fi_lepto <- as.data.frame(list_transformed$lepto$transformed_mat)
hu_fi_lepto <- hu_fi_lepto %>%
  select(-mac_hi_chp,-mac_low_chp )

hu_fi_chp_cls <-list_transformed$chp$cluster_vector
hu_fi_lepto_cls <- list_transformed$lepto$cluster_vector

# Add region suffix to column names so they remain unique when combined
colnames(hu_fi_chp) <- paste0(colnames(hu_fi_chp), "_chp")
colnames(hu_fi_lepto) <- paste0(colnames(hu_fi_lepto), "_lepto")

# Merge ChP and lepto into a single combined matrix for cluster-level summary
cmb <- bind_cols(hu_fi_chp,hu_fi_lepto)

cmb[is.na(cmb)] <- 0

# Attach cluster assignments (from ChP clustering) to combined matrix
cmb$cluster <- hu_fi_chp_cls[rownames(cmb)]

# Filter clusters: keep only those with signal in at least 2 of 4 columns (not empty in ChP+Lepto)
common_clusters <- cmb %>%
  group_by(cluster) %>%
  summarise(across(everything(), sum)) %>%
  rowwise() %>%
  filter(sum(c_across(mac_hi_chp_chp:mac_low_lepto_lepto) == 0) <2 ) %>%
  ungroup()

cmb_fil <- cmb

hu_fi_chp <- hu_fi_chp[rownames(hu_fi_chp) %in% rownames(cmb_fil), , drop = FALSE]
hu_fi_lepto <- hu_fi_lepto[rownames(hu_fi_lepto) %in% rownames(cmb_fil), , drop = FALSE]

hu_fi_chp_cls <-  hu_fi_chp_cls[hu_fi_chp_cls %in% cmb_fil$cluster ]
hu_fi_lepto_cls <-  hu_fi_lepto_cls[hu_fi_lepto_cls %in% cmb_fil$cluster ]

# Color scale for NES × -log2(padj) values (signed enrichment score)
col_fun <- colorRamp2(
  c(-10, -5, -2, -1.3, 0, 1.3, 2, 5, 10),
  c("darkblue", "#0000FF", "#5555FF", "#AAAAFF", "#FFFFFF", "#FFAAAA", "#FF5555", "#FF0000", "darkred")
)

library(ComplexHeatmap)
library(circlize)

### Row ann
library(RColorBrewer)

# Generate distinct HCL colors for each pathway cluster (for row annotation)
library(colorspace)
cluster_ids <- sort(unique(na.omit(hu_fi_chp_cls)))
n_colors <- length(cluster_ids)
cluster_colors <- setNames(
  hcl(h = seq(15, 375, length = n_colors + 1)[1:n_colors], c = 90, l = 50),
  cluster_ids
)

library(scales)

show_col(cluster_colors, labels = TRUE, borders = "white")
pathway_labels <- rownames(hu_fi_chp)
cluster_ids <- sort(unique(na.omit(hu_fi_chp_cls)))
n_colors <- length(cluster_ids)
cluster_colors <- setNames(
  hcl(h = seq(15, 375, length = n_colors + 1)[1:n_colors], c = 90, l = 50),
  cluster_ids
)

# Merge lepto and ChP matrices side-by-side; attach cluster column for grouping
lepto_clus_df <- as.data.frame(hu_fi_lepto_cls)
merged_lepoto_chp <- cbind(hu_fi_lepto,hu_fi_chp)
merged_lepoto_chp$clus <- lepto_clus_df$hu_fi_lepto_cls

# Summarize each cluster: pathway count, column sums, fraction of non-zero entries
# Used to rank and filter clusters for display
df_summary <- merged_lepoto_chp %>%
  group_by(clus) %>%
  summarise(
    # number of rows
    n_rows = n(),

    # pathway count (same as n_rows, but kept if you want both)
    n_pathways = n(),

    # sums by column
    mac_hi_lepto_sum  = sum(mac_hi_lepto_lepto, na.rm = TRUE),
    mac_low_lepto_sum = sum(mac_low_lepto_lepto, na.rm = TRUE),
    mac_hi_chp_sum    = sum(mac_hi_chp_chp, na.rm = TRUE),
    mac_low_chp_sum   = sum(mac_low_chp_chp, na.rm = TRUE),

    # fraction non-empty across 4 columns
    frac_nonempty = sum(across(
      c(mac_hi_lepto_lepto, mac_low_lepto_lepto, mac_hi_chp_chp, mac_low_chp_chp),
      ~ . != 0
    )) / (n() * 4),

    # collect col sums for the group
    col_sums = list(colSums(across(
      c(mac_hi_lepto_lepto, mac_low_lepto_lepto, mac_hi_chp_chp, mac_low_chp_chp),
      ~ abs(.)
    ))),

    .groups = "drop"
  ) %>%
  mutate(
    # totals and sorting values
    total_sum = mac_hi_lepto_sum + mac_low_lepto_sum + mac_hi_chp_sum + mac_low_chp_sum,
    sort_val  = n_pathways * total_sum,

    # convert col_sums → 0/1 indicators
    result    = lapply(col_sums, function(x) ifelse(x > 0, 1, 0)),

    # add sum of result (number of nonzero columns per cluster)
    sum_result = sapply(result, sum),

    # row order
    new_order = row_number()
  )

# Join cluster summary back to pathways; filter to clusters with ≥4 pathways
# present in ≥3 of 4 BAM groups; sort by fraction non-empty (most broadly shared first)
order_merged_df <- merged_lepoto_chp %>%
  mutate(pathways = rownames(merged_lepoto_chp)) %>%
  left_join(df_summary, by = "clus") %>%
  filter(n_rows > 3, sum_result >= 3) %>%
  arrange(desc(frac_nonempty))

# Take top 5 clusters (most consistently enriched across all BAM groups)
top2_clus <- order_merged_df %>%
  distinct(clus, .keep_all = TRUE) %>%
  slice_head(n = 5) %>%
  pull(clus)

# keep only rows from those clusters
order_merged_df_top <- order_merged_df %>%
  filter(clus %in% top2_clus)

# Save cluster-pathway mapping for use in antigen/locomotion heatmaps above
df_to_write <- as.data.frame(order_merged_df_top[, c("pathways", "clus")])
write.csv(df_to_write, "mac_top_clusters.csv", row.names = TRUE, quote = TRUE)
cat("\n", file = "mac_top_clusters.csv", append = TRUE)
#### remove this

# Load manually curated short pathway names for right-side annotation labels
clus_anno_names <- read.csv("combined_mac_terms_names_added_2.csv")
clus_anno_names <- clus_anno_names[match(order_merged_df$pathways, clus_anno_names$pathways), ]
clus_anno_names <- clus_anno_names[,c("pathways","pawthway_names")]
order_merged_df <- order_merged_df %>%
  left_join(clus_anno_names, by = c("pathways"= "pathways"))

# Column annotation colors (BAM subtype × region)
col_colors_lepto <- c("#80B1D3", "#B3DE69","#80B1D3", "#B3DE69")
cols_source <- c("#b9cc81","#b9cc81","#6a79f7","#6a79f7")

names(col_colors_lepto) <- c("mac_hi_lepto_lepto","mac_low_lepto_lepto","mac_hi_chp_chp","mac_low_chp_chp")
names(cols_source) <- c("lepto","lepto","chp","chp")

ha_lepto <- HeatmapAnnotation(
  Source = c("lepto","lepto","chp","chp"),
  Group =c("mac_hi_lepto_lepto","mac_low_lepto_lepto","mac_hi_chp_chp","mac_low_chp_chp") ,
  col = list(Source=cols_source,Group = col_colors_lepto),
  show_annotation_name = T,
  show_legend = T,
  simple_anno_size = unit(4, "mm")
)

# Blue-white-red color scale for NES × -log2(padj) values
col_fun <- colorRamp2(
  c(-2,-1.5,-1,-0.5, 0, 0.5, 1, 1.5, 2),
  c("#4A6FA5", "#5F84BD", "#7A9AD1", "#A6BDE6", "#FFFFFF",
    "#E6A6A6", "#D17A7A", "#BD5F5F", "#A54A4A"))

# Preserve cluster display order (factor levels from top to bottom)
order_merged_df_top$clus <- factor(order_merged_df_top$clus, levels = unique(order_merged_df_top$clus))

# Join NES and padj values from full human_df onto the ordered pathway data frame
human_df
human_df_fil <- human_df %>% filter(pathway  %in% order_merged_df_top$pathway)
human_df_fil$ct_tissue <- paste0(human_df_fil$cell_type,"_",human_df_fil$region)
human_df_fil$log2pval <- -log2(human_df_fil$padj + 1e-300)
# Composite score: NES × -log2(padj) captures both direction and significance
human_df_fil$nes_padj <- human_df_fil$log2pval*human_df_fil$NES


human_df_fil_wide <- human_df_fil %>%
  select(pathway, ct_tissue, nes_padj) %>%
  pivot_wider(
    names_from = ct_tissue,
    values_from = nes_padj,
    values_fill = 0
  )

human_df_fil_wide_padj <- human_df_fil %>%
  select(pathway, ct_tissue, log2pval) %>%
  pivot_wider(
    names_from = ct_tissue,
    values_from = log2pval,
    values_fill = 0
  )

human_df_fil_wide_nes <- human_df_fil %>%
  select(pathway, ct_tissue, NES) %>%
  pivot_wider(
    names_from = ct_tissue,
    values_from = NES,
    values_fill = 0
  )

# Rename columns to avoid clashes when joining the three wide matrices
colnames(human_df_fil_wide) <- paste0(colnames(human_df_fil_wide), "_padj_nes")
colnames(human_df_fil_wide_padj) <- paste0(colnames(human_df_fil_wide_padj), "_padj2")
colnames(human_df_fil_wide_nes) <- paste0(colnames(human_df_fil_wide_nes), "_nes")

# Join NES×padj, padj, and NES into a single wide data frame
concat_df <-  human_df_fil_wide %>%
  inner_join(human_df_fil_wide_padj, by = c("pathway_padj_nes" = "pathway_padj2")) %>%
  inner_join(human_df_fil_wide_nes, by = c("pathway_padj_nes" = "pathway_nes"))

# Merge enrichment scores onto ordered pathway data frame (aligned by pathway name)
df_merged <- NULL
df_merged <- cbind(
  order_merged_df_top,
  concat_df[match(order_merged_df_top$pathways, concat_df$pathway_padj_nes), , drop = FALSE]
)
order_merged_df_top <- df_merged

# Split into per-cluster data frames for separate heatmap panels
dfs <- split(order_merged_df_top, order_merged_df_top$clus)

# Left annotation: pathway names (short, right-aligned; mostly hidden — width=1mm)
make_left_annotation <- function(sel_df) {
  rowAnnotation(
    Pathway = anno_text(
      sel_df$pathways,
      #rownames(sel_df),
      gp = gpar(fontsize = 8, col = "black",fontface = "plain"),
      just = "right",
      location = unit(0, "npc"),
      rot = 0,
      #width = max_text_width(rownames(sel_df)) + unit(2, "mm"),
      #width = max_text_width(rownames(sel_df))
      width = unit(1, "mm")
      #offset = unit(0, "mm")
    )
    #,
    #Cluster = anno_simple(
    #  sel_df$new_order,
    #  col = cluster_colors,
    #  width = unit(4, "mm")  # same width for all heatmaps
    #),
    #show_annotation_name = FALSE
  )
}

# Right annotation: pathway names (left-aligned, auto-width)
make_right_annotation <- function(sel_df) {
  rowAnnotation(
    Pathway = anno_text(
      sel_df$pathways,
      gp = gpar(fontsize = 8, col = "black", fontface = "plain"),
      just = "left",
      location = unit(0, "npc"),
      rot = 0
      # The 'offset' argument has been removed as it is not valid for anno_text
    ),
    width = max_text_width(sel_df$pathways)
  )
}

cell_height <- unit(12, "pt")
cell_width <- unit(12, "pt")

# Build one heatmap panel per cluster; skip clusters with ≤3 pathways or <3 non-empty columns
heatmaps <- lapply(seq_along(dfs), function(i) {
  group <- names(dfs)[i]
  sel_df <- dfs[[group]]

  if (nrow(sel_df) > 3) {
    # NES matrix (used for color fill)
    mat <- as.matrix(dfs[[group]][, c("mac_hi_chp_chp_nes","mac_low_chp_chp_nes","mac_hi_lepto_lepto_nes","mac_low_lepto_lepto_nes")])
    # NES significance (padj-based; non-zero = significant; used for star overlay)
    mat2 <- as.matrix(dfs[[group]][, c("mac_hi_chp_chp","mac_low_chp_chp","mac_hi_lepto_lepto","mac_low_lepto_lepto")])

    rownames(mat) <- dfs[[group]]$pathways

    col_sums <- colSums(abs(mat))           # sum by column
    result <- ifelse(col_sums > 0, 1, 0)
    #result
    print(head(mat))
    print(result)
    if (sum(result)>=3) {
      # Only label rows that have a curated short name (non-empty pawthway_names)
      non_empty_idx <- which(sel_df$pawthway_names != "")
      non_empty_names <- sel_df$pawthway_names[non_empty_idx]

      row_anno_right4 <- rowAnnotation(
        foo = anno_mark(
          at = non_empty_idx,
          labels = non_empty_names,
          labels_gp = gpar(fontsize = 8, col = "black",fontface = "plain"),
          side= "right"
        )
      )

      #row_anno_chp <- rowAnnotation(
      #  Rownames = anno_text(
      #    rownames(mat),
      #    gp = gpar(fontsize = 8),  # control text size
      #    just = "right",
      #    location = unit(1, "npc"),
      #    rot = 0,
      #    #offset = unit(0, "mm")            # alignment
      #  ),
      # width = max_text_width(rownames(mat)) + unit(2, "mm")
      #)

      #text_anno <- rowAnnotation(textbox = anno_textbox(seq_along(rownames(sel_df)), sel_df$Cluster.Name))
      Heatmap(
        mat,
        col = col_fun,
        name = group,
        #right_annotation = row_anno_right4,
        right_annotation =make_right_annotation(sel_df),
        #right_annotation = text_anno,
        left_annotation = make_left_annotation(sel_df),
        #left_annotation = row_anno_block,
        #left_annotation = row_anno_chp,
        cluster_rows = FALSE,
        cluster_columns = FALSE,
        column_title = group,
        show_row_names = F,
        show_column_names = TRUE,
        #border = TRUE ,

        width = ncol(mat) * cell_width,
        height = nrow(mat) * cell_height,
        show_heatmap_legend = (i == 1),         # only show legend for first panel
        top_annotation = if (i == 1) ha_lepto else NULL,  # only annotate columns on first panel
        border_gp  = gpar(col = "black", lwd = 1),
        rect_gp = gpar(col = "gray", lwd = 0.5),

        # Overlay "*" on cells where padj-based NES score is non-zero (i.e. significant)
        cell_fun = function(j, i, x, y, w, h, fill) {
          if (!is.na(mat2[i, j]) && mat2[i, j] != 0) {
            grid.text(
              "*",
              x = x, y = y - unit(0.5, "mm"),
              gp = gpar(fontsize = 6, col = "black")
            )
          }
        }
      )

    }
  }
  else {
    # If the dataframe has 2 or fewer rows, return NULL
    NULL
  }
})

# Stack all per-cluster heatmaps vertically using Reduce with %v%
ht_list <- Reduce(function(x, y) x %v% y, heatmaps)

svg("new_heatmap_mac_v25_0.85_parameter_NES_full_names.svg",
    width = 975/72,  # 13.54167
    height = 675/72) # 9.375
draw(ht_list,merge_legends = TRUE,ht_gap = unit(6, "mm"))

dev.off()


# Draw final stacked heatmap (wider format for publication)
svg("new_heatmap_mac_v22_0.85_parameter_NES_full_names.svg",width =16, height = 10)
draw(ht_list,merge_legends = TRUE,ht_gap = unit(2, "mm"))
dev.off()
#######################################################################################
