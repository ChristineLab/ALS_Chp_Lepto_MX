rm(list=ls())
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

setwd("/restricted/projectnb/chengcancer/Chathura/projects/ALS_figures_new_240310/supplementry")

chp <- readRDS("/restricted/projectnb/chengcancer/Chathura/projects/ALS_figures_new_240310/preprocessing/chp_processed.RDS")
lepto <- readRDS("/restricted/projectnb/chengcancer/Chathura/projects/ALS_figures_new_240310/preprocessing/lepto_processed.RDS")
mic <- readRDS("/restricted/projectnb/chengcancer/Chathura/projects/MicroGlia_231106/analysis/240312_celltyping/Microglia_meta_added_240418/Microglia_meta_added_240418.rds")
mic$celltype2 <- Idents(mic)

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

gobp_antigen <- list(c(
  "B2M", "CD74", "CTSD", "CTSE", "CTSF", "CTSL", "CTSS", "CTSV", 
  "DNM2", "FCER1G", "FCGR2B", "HLA-DMA", "HLA-DMB", "HLA-DOA", "HLA-DOB", 
  "HLA-DPA1", "HLA-DPB1", "HLA-DQA1", "HLA-DQA2", "HLA-DQB1", "HLA-DQB2", 
  "HLA-DRA", "HLA-DRB1", "HLA-DRB3", "HLA-DRB4", "HLA-DRB5", "IFI30", 
  "LGMN", "PIKFYVE", "TRAF6", "UNC93B1"
))


cols_ct_als <- c("CTL" ="#CCEBC5","ALS"="#BC80BD")

lepto <- AddModuleScore(lepto, features = gobp_antigen, ctrl = 5, name = "gobp_antigen")
chp <- AddModuleScore(chp, features = gobp_antigen, ctrl = 5, name = "gobp_antigen")

chp_meta <- chp@meta.data
lpto_meta <- lepto@meta.data
mic_meta <- mic@meta.data

#Add MRC1 exp
chp_meta <- chp@meta.data

MRC1_chp <- FetchData(chp, vars ="MRC1")
chp_meta$MAR1_exp <- MRC1_chp$MRC1

LYVE1_chp <- FetchData(chp, vars ="LYVE1")
chp_meta$LYVE1_exp <- LYVE1_chp$LYVE1

CD163_chp <- FetchData(chp, vars ="CD163")
chp_meta$CD163_exp <- CD163_chp$CD163

VWF_chp <- FetchData(chp, vars ="VWF")
chp_meta$VWF_exp <- VWF_chp$VWF

chp_meta_bam <- chp_meta[chp_meta$cell_type %in% c("MAC-low","MAC-hi"),]

#chp_meta_epi <- chp_meta[chp_meta$cell_type %in% c("Epi"),]

cols_ct_als <- c("CTL" = "#CCEBC5", "ALS" = "#BC80BD")
chp_endo_df <- chp_meta[chp_meta$cell_type=="Endo",] 
p_VWF_chp <- ggplot(chp_endo_df, aes(x = disease, y = VWF_exp, fill = disease)) +
  geom_violin() +
  #geom_jitter(width = 0.2, size = 1, alpha = 0.2, color = "black")+
  theme_minimal() +
  labs(title = "VWF")+
  facet_wrap(~ cell_type)+
  theme(strip.text = element_text(face = "bold"),
        panel.grid = element_blank()  # remove all grid lines
  )+theme(
    #legend.position="none",
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    panel.background = element_blank(),
    axis.title.x=element_blank(),
    axis.line.x = element_line(colour = "black",linewidth = 0.5,linetype = "solid"),
    axis.line.y = element_line(colour = "black",linewidth = 0.5,linetype = "solid"),
    axis.text.x = element_text(angle=90, hjust=1))+
  geom_signif(comparisons = list(c("ALS", "CTL")),map_signif_level=TRUE)+scale_fill_manual(values =cols_ct_als)+
  stat_summary(fun.data = "mean_cl_boot", geom = "crossbar",colour = "black", width = 0.2)


p_MRC1 <- ggplot(chp_meta_bam, aes(x = cell_type, y = MAR1_exp, fill = cell_type)) +
  geom_violin() +
  #geom_jitter(width = 0.2, size = 1, alpha = 0.2, color = "black")+
  theme_minimal() +
  labs(title = "MRC1")+
  theme(strip.text = element_text(face = "bold"),
        panel.grid = element_blank()  # remove all grid lines
  )+theme(
    #legend.position="none",
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    panel.background = element_blank(),
    axis.title.x=element_blank(),
    axis.line.x = element_line(colour = "black",linewidth = 0.5,linetype = "solid"),
    axis.line.y = element_line(colour = "black",linewidth = 0.5,linetype = "solid"),
    axis.text.x = element_text(angle=90, hjust=1))




p_MRC1 <- ggplot(chp_meta_bam, aes(x = cell_type, y = MAR1_exp, fill = cell_type)) +
  geom_violin() +
  #geom_jitter(width = 0.2, size = 1, alpha = 0.2, color = "black")+
  theme_minimal() +
  labs(title = "MRC1")+
  theme(strip.text = element_text(face = "bold"),
        panel.grid = element_blank()  # remove all grid lines
  )+theme(
    #legend.position="none",
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    panel.background = element_blank(),
    axis.title.x=element_blank(),
    axis.line.x = element_line(colour = "black",linewidth = 0.5,linetype = "solid"),
    axis.line.y = element_line(colour = "black",linewidth = 0.5,linetype = "solid"),
    axis.text.x = element_text(angle=90, hjust=1))

p_LYVE1 <- ggplot(chp_meta_bam, aes(x = cell_type, y = LYVE1_exp, fill = cell_type)) +
  geom_violin() +
  #geom_jitter(width = 0.2, size = 1, alpha = 0.2, color = "black")+
  theme_minimal() +
  labs(title = "LYVE1")+
  theme(strip.text = element_text(face = "bold"),
        panel.grid = element_blank()  # remove all grid lines
  )+theme(
    #legend.position="none",
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    panel.background = element_blank(),
    axis.title.x=element_blank(),
    axis.line.x = element_line(colour = "black",linewidth = 0.5,linetype = "solid"),
    axis.line.y = element_line(colour = "black",linewidth = 0.5,linetype = "solid"),
    axis.text.x = element_text(angle=90, hjust=1))

p_CD163 <- ggplot(chp_meta_bam, aes(x = cell_type, y = CD163_exp, fill = cell_type)) +
  geom_violin() +
  #geom_jitter(width = 0.2, size = 1, alpha = 0.2, color = "black")+
  theme_minimal() +
  labs(title = "CD163")+
  theme(strip.text = element_text(face = "bold"),
        panel.grid = element_blank()  # remove all grid lines
  )+theme(
    #legend.position="none",
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    panel.background = element_blank(),
    axis.title.x=element_blank(),
    axis.line.x = element_line(colour = "black",linewidth = 0.5,linetype = "solid"),
    axis.line.y = element_line(colour = "black",linewidth = 0.5,linetype = "solid"),
    axis.text.x = element_text(angle=90, hjust=1))

p_MHC2 <- ggplot(chp_meta_bam, aes(x = cell_type, y = gobp_antigen1, fill = cell_type)) +
  geom_violin() +
  #geom_jitter(width = 0.2, size = 1, alpha = 0.2, color = "black")+
  theme_minimal() +
  labs(title = "gobp_antigen_module")+
  theme(strip.text = element_text(face = "bold"),
        panel.grid = element_blank()  # remove all grid lines
  )+theme(
    #legend.position="none",
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    panel.background = element_blank(),
    axis.title.x=element_blank(),
    axis.line.x = element_line(colour = "black",linewidth = 0.5,linetype = "solid"),
    axis.line.y = element_line(colour = "black",linewidth = 0.5,linetype = "solid"),
    axis.text.x = element_text(angle=90, hjust=1))


p_chp <- p_MRC1|p_LYVE1|p_CD163|p_MHC2

### Change lepto 
celltype=lepto@meta.data$cell_type
celltype[celltype!="none"]="none"
names(celltype)=rownames(lepto@meta.data)
celltype=as.character(celltype)
celltype[lepto@meta.data$cell_type=="Art_endo"]="ENDO"
celltype[lepto@meta.data$cell_type=="Cap_endo"]="ENDO"
celltype[lepto@meta.data$cell_type=="Vein_endo"]="ENDO"
celltype[lepto@meta.data$cell_type=="Fibro_1"]="FIBRO"
celltype[lepto@meta.data$cell_type=="Fibro_2"]="FIBRO"
celltype[lepto@meta.data$cell_type=="Fibro_3"]="FIBRO"
celltype[lepto@meta.data$cell_type=="Fibro_4"]="FIBRO"
celltype[lepto@meta.data$cell_type=="MAC-low"]="IMMUNE"
celltype[lepto@meta.data$cell_type=="MAC-hi"]="IMMUNE"
celltype[lepto@meta.data$cell_type=="Peri"]="PERI"
celltype[lepto@meta.data$cell_type=="T-cell"]="IMMUNE"
celltype[lepto@meta.data$cell_type=="SMC"]="SMC"

lepto=AddMetaData(lepto,celltype,"celltype3")

#Add MRC1 exp
lepto_meta <- lepto@meta.data

VWF_lepto <- FetchData(lepto, vars ="VWF")
lepto_meta$VWF_exp <- VWF_lepto$VWF

MRC1_lepto <- FetchData(lepto, vars ="MRC1")
lepto_meta$MAR1_exp <- MRC1_lepto$MRC1

LYVE1_lepto <- FetchData(lepto, vars ="LYVE1")
lepto_meta$LYVE1_exp <- LYVE1_lepto$LYVE1

CD163_lepto <- FetchData(lepto, vars ="CD163")
lepto_meta$CD163_exp <- CD163_lepto$CD163

lepto_meta_bam <- lepto_meta[lepto_meta$celltype2 %in% c("MAC-hi","MAC-low"),]


cols_ct_als <- c("CTL" = "#CCEBC5", "ALS" = "#BC80BD")
lepto_endo_df <- lepto_meta[lepto_meta$celltype2 %in% c("Art_endo"  ,"Cap_endo"  ,"Vein_endo"),] 
p_VWF_lepto <- ggplot(lepto_endo_df, aes(x = disease, y = VWF_exp, fill = disease)) +
  geom_violin() +
  #geom_jitter(width = 0.2, size = 1, alpha = 0.2, color = "black")+
  theme_minimal() +
  labs(title = "VWF")+
  facet_wrap(~ celltype2)+
  theme(strip.text = element_text(face = "bold"),
        panel.grid = element_blank()  # remove all grid lines
  )+theme(
    #legend.position="none",
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    panel.background = element_blank(),
    axis.title.x=element_blank(),
    axis.line.x = element_line(colour = "black",linewidth = 0.5,linetype = "solid"),
    axis.line.y = element_line(colour = "black",linewidth = 0.5,linetype = "solid"),
    axis.text.x = element_text(angle=90, hjust=1))+
  geom_signif(comparisons = list(c("ALS", "CTL")),map_signif_level=TRUE)+scale_fill_manual(values =cols_ct_als)+
  stat_summary(fun.data = "mean_cl_boot", geom = "crossbar",colour = "black", width = 0.2)

p_MRC1 <- ggplot(lepto_meta_bam, aes(x = cell_type, y = MAR1_exp, fill = cell_type)) +
  geom_violin() +
  #geom_jitter(width = 0.2, size = 1, alpha = 0.2, color = "black")+
  theme_minimal() +
  labs(title = "MRC1")+
  theme(strip.text = element_text(face = "bold"),
        panel.grid = element_blank()  # remove all grid lines
  )+theme(
    #legend.position="none",
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    panel.background = element_blank(),
    axis.title.x=element_blank(),
    axis.line.x = element_line(colour = "black",linewidth = 0.5,linetype = "solid"),
    axis.line.y = element_line(colour = "black",linewidth = 0.5,linetype = "solid"),
    axis.text.x = element_text(angle=90, hjust=1))

p_LYVE1 <- ggplot(lepto_meta_bam, aes(x = cell_type, y = LYVE1_exp, fill = cell_type)) +
  geom_violin() +
  #geom_jitter(width = 0.2, size = 1, alpha = 0.2, color = "black")+
  theme_minimal() +
  labs(title = "LYVE1")+
  theme(strip.text = element_text(face = "bold"),
        panel.grid = element_blank()  # remove all grid lines
  )+theme(
    #legend.position="none",
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    panel.background = element_blank(),
    axis.title.x=element_blank(),
    axis.line.x = element_line(colour = "black",linewidth = 0.5,linetype = "solid"),
    axis.line.y = element_line(colour = "black",linewidth = 0.5,linetype = "solid"),
    axis.text.x = element_text(angle=90, hjust=1))

p_CD163 <- ggplot(lepto_meta_bam, aes(x = cell_type, y = CD163_exp, fill = cell_type)) +
  geom_violin() +
  #geom_jitter(width = 0.2, size = 1, alpha = 0.2, color = "black")+
  theme_minimal() +
  labs(title = "CD163")+
  theme(strip.text = element_text(face = "bold"),
        panel.grid = element_blank()  # remove all grid lines
  )+theme(
    #legend.position="none",
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    panel.background = element_blank(),
    axis.title.x=element_blank(),
    axis.line.x = element_line(colour = "black",linewidth = 0.5,linetype = "solid"),
    axis.line.y = element_line(colour = "black",linewidth = 0.5,linetype = "solid"),
    axis.text.x = element_text(angle=90, hjust=1))

p_MHC2 <- ggplot(lepto_meta_bam, aes(x = cell_type, y = gobp_antigen1, fill = cell_type)) +
  geom_violin() + 
  #geom_jitter(width = 0.2, size = 0.3, alpha = 0.2, color = "black")+
  theme_minimal() +
  labs(title = "gobp_antigen_module")+
  theme(strip.text = element_text(face = "bold"),
        panel.grid = element_blank()  # remove all grid lines
  )+theme(
    #legend.position="none",
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    panel.background = element_blank(),
    axis.title.x=element_blank(),
    axis.line.x = element_line(colour = "black",linewidth = 0.5,linetype = "solid"),
    axis.line.y = element_line(colour = "black",linewidth = 0.5,linetype = "solid"),
    axis.text.x = element_text(angle=90, hjust=1))

p_lepto <- p_MRC1|p_LYVE1|p_CD163|p_MHC2

st_mark <- Stacked_VlnPlot(lepto,group.by = "celltype3",features = markers_lepto,x_lab_rotate = T)
st_mark <- st_mark + theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1))

base_path <- "/restricted/projectnb/chengcancer/Chathura/projects/Lepto_231112/new_analysis_240301/harmony_correction/subcls_mic_removed_240416/"
#endo_sub_lepto <- readRDS(paste0(base_path,"endo_sub_240416/endo_sub_final_harmony.RDS"))
#immune_sub_lepto <- readRDS(paste0(base_path,"immune_sub_240416/immune.final_new_annotated.harmony.RDS"))
#fibro_sub_lepto <- readRDS(paste0(base_path,"fibro_sub_240416/fibro_sub_final_harmony.RDS"))
#mural_sub_lepto <- readRDS(paste0(base_path,"mural_sub_240416mural_sub_final_harmony.RDS"))

endo_sub_lepto <- subset(lepto, subset = celltype3 == 'ENDO')
immune_sub_lepto <- subset(lepto, subset = celltype3 == 'IMMUNE')
fibro_sub_lepto <- subset(lepto, subset = celltype3 == 'FIBRO')
mural_sub_lepto <- subset(lepto, subset = celltype3 %in% c('SMC',"PERI"))
# Endo markers 
ven_markers <- c("IL1R1","TSHZ2","AFF3")
cap_markes <- c("SLC7A5","SYNE1","NPIPB5")
art_markers <- c("VEGFC", "ARL15", "DKK2")

#options(repr.plot.width = 15, repr.plot.height = 5, repr.plot.res = 150)
#endo_vein <-FeaturePlot_scCustom(endo_sub_lepto,features = ven_markers ,label = T,num_columns = 3)
#endo_cap <- FeaturePlot_scCustom(endo_sub_lepto,features = cap_markes ,label = T,num_columns = 3)
#endo_art <- FeaturePlot_scCustom(endo_sub_lepto,features = art_markers ,label = T,num_columns = 3)

endo_lepto_mark <- Stacked_VlnPlot(endo_sub_lepto,group.by = "cell_type",
                                   features = c(ven_markers,cap_markes,art_markers),
                                   x_lab_rotate = T)


# Immune markers 
immune_markers <- c("PTPRC","CD163","MRC1","LYVE1","THEMIS")

immune_lepto_mark <- Stacked_VlnPlot(immune_sub_lepto,group.by = "cell_type",
                                     features = c(immune_markers),
                                     x_lab_rotate = T)

## peri markers 
peri <- c("ANPEP","COL4A3","COL4A4","SLC6A1","SLC12A7")
smc <- c("MYH11","ACTA2","MYL9","TPM2","SLIT3","MCAM")
mural_markers <- c(peri,smc)

mural_lepto_mark <- Stacked_VlnPlot(mural_sub_lepto,group.by = "cell_type",
                                    features = mural_markers,
                                    x_lab_rotate = T)

#4.	Stacked bar plot showing proportions of each cell subtype in Leptomeninges, ChP and motor cortex total ALS vs total Control samples with stats 
# Change it to boxplot 

library(dittoSeq)
library(speckle)
#mic
mic_prop <- propeller(clusters = mic$celltype2, sample = mic$sample_condition, group = mic$disease)
p_mic_prop <- plotCellTypeProps(clusters=mic$celltype2, sample= mic$disease)

x_positions_cat <- c("ALS","ALS") # X-coords for each star
y_positions_cat <- c(0.9,       0.6)    # Y-coords for each star
star_labels_cat <- c("*",      "*")    # Labels for each star
star_size <- 8           # Adjust size as needed
star_color <- "black"      # Adjust color as needed

p_mic_prop <- p_mic_prop +
  annotate(
    geom = "text",        # Specify the geometric object type ("text" for labels)
    x = x_positions_cat,       # Set the x coordinate
    y = y_positions_cat,       # Set the y coordinate
    label = star_label,   # Set the text label
    size = star_size,     # Control text size
    colour = star_color,  # Control text color
    fontface = "bold"     # Optional: make it bold
  )+theme(
    #legend.position="none",
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    panel.background = element_blank(),
    axis.title.x=element_blank(),
    axis.line.x = element_line(colour = "black",linewidth = 0.5,linetype = "solid"),
    axis.line.y = element_line(colour = "black",linewidth = 0.5,linetype = "solid"),
    axis.text.x = element_text(angle=90, hjust=1))

#lepto
lepto_prop <- propeller(clusters = lepto$celltype2, sample = lepto$orig.ident, group = lepto$disease)
p_lepto_prop <- plotCellTypeProps(clusters=lepto$celltype2, sample= lepto$disease)

x_positions_cat <- c("ALS","ALS") # X-coords for each star
y_positions_cat <- c(0.75,       0.08)    # Y-coords for each star
star_labels_cat <- c("*",      "*")    # Labels for each star
star_size <- 8           # Adjust size as needed
star_color <- "black"      # Adjust color as needed
p_lepto_prop <- p_lepto_prop +
  annotate(
    geom = "text",        # Specify the geometric object type ("text" for labels)
    x = x_positions_cat,       # Set the x coordinate
    y = y_positions_cat,       # Set the y coordinate
    label = star_label,   # Set the text label
    size = star_size,     # Control text size
    colour = star_color,  # Control text color
    fontface = "bold"     # Optional: make it bold
  )+theme(
    #legend.position="none",
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    panel.background = element_blank(),
    axis.title.x=element_blank(),
    axis.line.x = element_line(colour = "black",linewidth = 0.5,linetype = "solid"),
    axis.line.y = element_line(colour = "black",linewidth = 0.5,linetype = "solid"),
    axis.text.x = element_text(angle=90, hjust=1))

#chp
chp_prop <- propeller(clusters = chp$cell_type, sample = chp$sample_condition, group = chp$disease)
p_chp_prop <- plotCellTypeProps(clusters=chp$cell_type, sample= chp$disease)
p_chp_prop+theme(
  legend.position="none",
  panel.grid.major = element_blank(),
  panel.grid.minor = element_blank(),
  panel.background = element_blank(),
  axis.title.x=element_blank(),
  axis.line.x = element_line(colour = "black",linewidth = 0.5,linetype = "solid"),
  axis.line.y = element_line(colour = "black",linewidth = 0.5,linetype = "solid"),
  axis.text.x = element_text(angle=90, hjust=1))
## nothing sig

library(dplyr)

lepto_meta <- lepto@meta.data
cell_counts_lepto <- lepto_meta %>%
  count(disease, celltype2, orig.ident, name = "cell_count")

p_lepto_count <- ggplot(cell_counts_lepto, aes(x = disease, y =cell_count, fill = disease))+
  geom_boxplot()+scale_fill_manual(values =cols_ct_als)+
  facet_wrap(~celltype2)+
  geom_jitter(width = 0.2, size = 1, alpha = 0.6, color = "black")+
  geom_signif(comparisons = list(c("ALS","CTL")),map_signif_level=TRUE)+
  stat_summary(
    fun = mean, # Use fun=mean to calculate just the mean value for y
    geom = "crossbar",
    # This is the trick: set ymin and ymax equal to the calculated mean (y)
    # The crossbar geom draws a line at 'y' and optionally whiskers from ymin to ymax.
    # By setting ymin=y and ymax=y, only the central line is drawn.
    aes(ymin = after_stat(y), ymax = after_stat(y)),
    width = 0.15,  # Controls how far the line extends horizontally
    colour = "black",
    size = 0.2
  )+
  theme(
    legend.position="none",
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    panel.background = element_blank(),
    axis.title.x=element_blank(),
    axis.line.x = element_line(colour = "black",linewidth = 0.5,linetype = "solid"),
    axis.line.y = element_line(colour = "black",linewidth = 0.5,linetype = "solid"),
    axis.text.x = element_text(angle=90, hjust=1))+
  scale_y_continuous(expand=expansion(mult=c(0,0.15)))


### Chp propotions

chp_meta <- chp@meta.data
cell_counts_chp <- chp_meta %>%
  count(disease, cell_type, orig.ident, name = "cell_count")

p_lepto_count <- ggplot(cell_counts_chp, aes(x = disease, y =cell_count, fill = disease))+
  geom_boxplot()+scale_fill_manual(values =cols_ct_als)+
  facet_wrap(~cell_type)+
  geom_jitter(width = 0.2, size = 1, alpha = 0.6, color = "black")+
  geom_signif(comparisons = list(c("ALS","CTL")),map_signif_level=TRUE)+
  stat_summary(
    fun = mean, # Use fun=mean to calculate just the mean value for y
    geom = "crossbar",
    # This is the trick: set ymin and ymax equal to the calculated mean (y)
    # The crossbar geom draws a line at 'y' and optionally whiskers from ymin to ymax.
    # By setting ymin=y and ymax=y, only the central line is drawn.
    aes(ymin = after_stat(y), ymax = after_stat(y)),
    width = 0.15,  # Controls how far the line extends horizontally
    colour = "black",
    size = 0.2
  )+
  theme(
    legend.position="none",
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    panel.background = element_blank(),
    axis.title.x=element_blank(),
    axis.line.x = element_line(colour = "black",linewidth = 0.5,linetype = "solid"),
    axis.line.y = element_line(colour = "black",linewidth = 0.5,linetype = "solid"),
    axis.text.x = element_text(angle=90, hjust=1))+
  scale_y_continuous(expand=expansion(mult=c(0,0.15)))


#5.	Microglia enrichment comparison with and without enrichment from own data using 4 samples each (Pilot test, may can skip this?).  

#6.	Total number of DEGs each cell types ChP and Lepto and microglia 

#7.	ATAC marker gene activity of motor cortex  

#8.	Selected TF regulatory network based on Fig 1E 

#9.	Transcriptomic and ATAC related quality check 
library(scCustomize)
chp$percent_mito <- chp$percent.mt

chp <- subset(chp, subset = percent.mt < 5)
p1_chp <- QC_Plots_Genes(seurat_object = chp)
p2_chp <- QC_Plots_UMIs(seurat_object = chp)
p3_chp <- QC_Plots_Mito(seurat_object = chp)

wrap_plots(p1_chp, p2_chp, p3_chp, ncol = 3)

## lepto 
lepto$percent_mito <- lepto$percent.mt
lepto <- subset(lepto, subset = nFeature_RNA < 5000)

p1_lepto <- QC_Plots_Genes(seurat_object = lepto)
p2_lepto <- QC_Plots_UMIs(seurat_object = lepto)
p3_lepto <- QC_Plots_Mito(seurat_object = lepto)

wrap_plots(p1_lepto, p2_lepto, p3_lepto, ncol = 3)


## mic 
mic <- subset(mic, subset = percent.mt < 5)
mic$percent_mito <- mic$percent.mt
mic <- subset(mic, subset = nFeature_RNA < 5000)

p1_mic <- QC_Plots_Genes(seurat_object = mic)
p2_mic <- QC_Plots_UMIs(seurat_object = mic)
p3_mic <- QC_Plots_Mito(seurat_object = mic)

wrap_plots(p1_mic, p2_mic, p3_mic, ncol = 3)

#10.	Microglia nuclei enrichment gating strategy. 

#11.	Heatmap of expression for the top ALS GWAS genes most specifically expressed in MAChigh, MAClow, microglia and barrier cell types with representative genes annotated on the right. 
s