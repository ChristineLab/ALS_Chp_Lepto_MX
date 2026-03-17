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

chp_meta <- chp@meta.data
lpto_meta <- lepto@meta.data
mic_meta <- mic@meta.data



library(readxl)
supp_df <- read_excel("Supplementry tables.xlsx", sheet = "Table 1_multiome snseq")

## Venn diagram 

library(ggVennDiagram)

#Venn diagram 
Chp_samp <- supp_df[supp_df$`Brain Region`=="Choroid Plexus",]$`Subject ID from Brain bank`
Lepto_samp <- supp_df[supp_df$`Brain Region`=="Leptomeninges",]$`Subject ID from Brain bank`
Mic_samp <- supp_df[supp_df$`Brain Region`=="Motor Cortex",]$`Subject ID from Brain bank`

samp_list <- list("ChP"=Chp_samp ,"Lepto"=Lepto_samp ,"Motor Cortex"=Mic_samp)
# Chart

library(ggplot2)
ggVennDiagram(samp_list) + scale_fill_gradient(low="grey90",high = "red")


#Sup Fig 1: Overview of the study sample, DATA quality and cell types of annotations related to figure 1 
#1.	Correlation of sample similarly between Leptomeninges, ChP and motor cortex. 

#2.	Visual representation of gender, age and PM1 distribution across ALS vs Control (no statistics).  
cols_ct_als <- c("CTL" ="#CCEBC5","ALS"="#BC80BD")

p_pmi <- ggplot(supp_df, aes(x = Diagnosis, y = PMINTERVAL, fill = Diagnosis)) +
  geom_violin() +
  geom_jitter(width = 0.2, size = 1, alpha = 0.6, color = "black")+
  facet_wrap(~ `Brain Region`) +  # use facet_grid for more control
  theme_minimal() +scale_fill_manual(values =cols_ct_als)+
  labs(title = "PMI",x = "Condition", y = "PMI")+
  theme(strip.text = element_text(face = "bold"),
        panel.grid = element_blank()  # remove all grid lines
  )

p_age <- ggplot(supp_df, aes(x = Diagnosis, y = supp_df$`Age_death (Years)`, fill = Diagnosis)) +
  geom_violin() +
  geom_jitter(width = 0.2, size = 1, alpha = 0.6, color = "black")+
  facet_wrap(~ `Brain Region`) +  # use facet_grid for more control
  theme_minimal() +
  scale_fill_manual(values =cols_ct_als)+
  labs(title = "PMI",x = "Condition", y = "Age")+
  theme(strip.text = element_text(face = "bold"),
        panel.grid = element_blank(),
        panel.grid.minor = element_blank())


male_female_col <- c("Male" ="#f97306","Female"="#029386")

p_sex <- ggplot(supp_df, aes(x = Diagnosis, fill = Sex)) +
  geom_bar(position = "fill") +
  facet_wrap(~ `Brain Region`) +
  scale_fill_manual(values = male_female_col) +
  scale_y_continuous(labels = scales::percent_format()) +
  theme_minimal(base_size = 14) +
  labs(
    title = "Sex  ",
    x = "Diagnosis", y = "Proportion",
    fill = "Sex"
  ) +
  theme(panel.grid = element_blank())

#3.	visualization of marker genes representing each cell cluster in Leptomeninges, ChP and motor cortex. 
## Lepto markers
ENDO <- c("FLT1","VWF","MECOM")
IMMUNE <- c("PTPRC","CD163")
PERI <- c("COL4A4","SLC12A7")
SMC <- c("ACTA2","MCAM")
FIBRO <- c("KCNK2","SLC7A2")
markers_lepto <- c(ENDO,IMMUNE,PERI,SMC,FIBRO)

endo_common <- c("CLDN5", "MECOM","FLT1")
AV_endo <-c('VEGFC','IL1R1') 
cap_endo <-c('INSR') 

mural_comm <-c("PDGFRB")
SMC <- c("MYH11", "ACTA2", "AGLN", "MYL9", "TPM2", "SLIT3", "MCAM")
pan_pericyte <- c("ANPEP")
M_pericyte <- c("COL4A3", "COL4A4")
T_pericyte <- c("SLC6A1", "SLC12A7")

Microglia <- c('ADAM28', 'APBB1IP',"P2RY12","TMEM119")
immune <- c("PTPRC")
tcell <- c('THEMIS','CD3E')
BAM <- c('CD163', 'MRC1', 'F13A1',"LYVE1")

fibro <- "KCNK2"
pan_menengial <- "SLC7A2"
Pial_from_b <-c('LAMA2', 'ABCA9', 'FLRT2')
Pial_from_other <-c('KCNMA1','SLC4A4')
ABC <-c('SLC47A1', 'TRPM3')
vascular_leptomengial_cell <- c("SLC6A13") 
Peri_Vascular_Fibroblast <-c('LAMA2', 'ABCA8', 'ABCA9', 'ABCA10', 'FBLN1')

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


fibro <- "KCNK2"
pan_menengial <- "SLC7A2"
Pial_from_b <-c('LAMA2', 'ABCA9', 'FLRT2')
Pial_from_other <-c('KCNMA1','SLC4A4')
ABC <-c('SLC47A1', 'TRPM3')

fibro_lepto_mark <- Stacked_VlnPlot(fibro_sub_lepto,group.by = "cell_type",
                                    features = c(fibro,pan_menengial,Pial_from_b,Pial_from_other,ABC),
                                    x_lab_rotate = T)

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



####Chp immune marker
immune_sub_chp <- subset(chp, subset = celltype == 'IMMUNE')
immune_chp_mark <- Stacked_VlnPlot(immune_sub_chp,group.by = "celltype3",
                                   features = c(immune_markers),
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
