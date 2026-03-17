rm(list=ls())

# --- Libraries ---
library(Seurat)
library(reshape2)
library(scCustomize)
library(ggplot2)
library(cowplot)
library(ggpubr)
library(patchwork)
library(circlize)
library(forcats)
library(dplyr)
library(tidyr)
library(stringr)
library(ggdist)
library(Augur)
library(readxl)
library(ComplexHeatmap)

setwd("/restricted/projectnb/chengcancer/Chathura/projects/ALS_figures_new2_250714/fig_final_code/fig1_code")

###############################################################################################################
## Fig 1B: Sample metadata heatmap
# Shows per-subject clinical covariates (age, sex, race, PMI, diagnosis) and tissue availability
###############################################################################################################

# Load sample metadata from supplementary table
df <- read_excel("/restricted/projectnb/chengcancer/Chathura/projects/ALS_figures_new_240310/supplementry/Supplementary Table 1 Sample metadata, initial cell type proportion, microglia enrichment, microglia state markers and functions, reagents, and resources.xlsx",sheet = "Page 1_Sample Info")

# Create binary Yes/No columns indicating which brain regions are available per sample
value_map <- c("Choroid Plexus"=1, "Leptomeninges"=1,  "Motor Cortex"=1 )

df <- df %>%
  mutate(ChP = ifelse(`Brain Region` == "Choroid Plexus", "Yes", "No"))

df <- df %>%
  mutate(Lepto = ifelse(`Brain Region` == "Leptomeninges", "Yes", "No"))

df <- df %>%
  mutate(Mic = ifelse(`Brain Region` == "Motor Cortex", "Yes", "No"))

# Pivot to wide format so each subject has one row with columns for each region's availability
df_wide <- df %>%
  pivot_wider(
    id_cols = `Subject ID from Brain bank`,
    names_from = `Brain Region`,
    values_from = c(ChP, Lepto, Mic),
  )

# Collapse to one row per subject (keep first occurrence of all metadata)
df_unique <- df %>%
  distinct(`Subject ID from Brain bank`, .keep_all = TRUE)

# Merge subject metadata with tissue availability columns; order CTL before ALS
df_merged <- left_join(df_unique, df_wide, by = "Subject ID from Brain bank")
df_merged <- df_merged %>%
  arrange(factor(Diagnosis, levels = c("CTL", "ALS")))

library(circlize)

# --- Age heatmap row ---
age_h <- df_merged[,c("Subject ID from Brain bank","Age_death (Years)")]
rownames(age_h) <- age_h$`Subject ID from Brain bank`
age_h <- age_h %>% select (-c(`Subject ID from Brain bank`))
cell_size <- unit(8, "pt")

f1 = colorRamp2(c(0,max(age_h$`Age_death (Years)`)), c("white","#D33F6A"))
p_age <- Heatmap(t(age_h),name="Age",
                 col = f1,rect_gp = gpar(col = "gray", lwd = 1),
                 cluster_rows = F,
                 cluster_columns = F,row_names_side = "left",
                 row_names_gp = grid::gpar(fontsize = 8))

# --- Race heatmap row ---
race_h <- df_merged[,c("Subject ID from Brain bank","RACE")]
rownames(race_h) <- race_h$`Subject ID from Brain bank`
race_h <- race_h %>% select (-c(`Subject ID from Brain bank`))
cell_size <- unit(8, "pt")

col_fun <- c("White"="salmon","Not available"="gray","Black or African-American"="blue")
p_race <- Heatmap(t(race_h),name="Race",
                  col = col_fun,rect_gp = gpar(col = "gray", lwd = 1),
                  cluster_rows = F,
                  cluster_columns = F,row_names_side = "left",
                  row_names_gp = grid::gpar(fontsize = 8))

# --- Post-mortem interval (PMI) heatmap row ---
pmi_h <- df_merged[,c("Subject ID from Brain bank","PMINTERVAL")]
rownames(pmi_h) <- pmi_h$`Subject ID from Brain bank`
pmi_h <- pmi_h %>% select (-c(`Subject ID from Brain bank`))
cell_size <- unit(8, "pt")
f1 = colorRamp2(c(0,max(pmi_h$PMINTERVAL)), c("white","#D33F6A"))
p_pmi <- Heatmap(t(pmi_h),name="PMI",
                 col = f1,rect_gp = gpar(col = "gray", lwd = 1),
                 cluster_rows = F,
                 cluster_columns = F,row_names_side = "left",
                 row_names_gp = grid::gpar(fontsize = 8))

# --- Diagnosis heatmap row (CTL vs ALS) ---
dis_h <- df_merged[,c("Subject ID from Brain bank","Diagnosis")]
rownames(dis_h) <- dis_h$`Subject ID from Brain bank`
dis_h <- dis_h %>% select (-c(`Subject ID from Brain bank`))

col_fun <- c("CTL" = "#CCEBC5", ALS ="#BC80BD")
p_diag <- Heatmap(t(dis_h),name="Diagnosis",
                  col = col_fun,
                  rect_gp = gpar(col = "gray", lwd = 1),
                  cluster_rows = F,
                  cluster_columns = F,row_names_side = "left",
                  row_names_gp = grid::gpar(fontsize = 8))

# --- Sex heatmap row ---
sex_h <- df_merged[,c("Subject ID from Brain bank","Sex")]
rownames(sex_h) <- sex_h$`Subject ID from Brain bank`
sex_h <- sex_h %>% select (-c(`Subject ID from Brain bank`))
col_fun <- c("Male"="#008080", "Female"="salmon")
p_sex <- Heatmap(t(sex_h),name="Sex",
                 col = col_fun,rect_gp = gpar(col = "gray", lwd = 1),
                 cluster_rows = F,
                 cluster_columns = F,row_names_side = "left",
                 row_names_gp = grid::gpar(fontsize = 8))

# --- Tissue availability heatmap rows (one per brain region) ---
tisse_h <- df_merged[,c("Subject ID from Brain bank","ChP_Choroid Plexus","Lepto_Leptomeninges","Mic_Motor Cortex")]
rownames(tisse_h) <- tisse_h$`Subject ID from Brain bank`
tisse_h <- tisse_h %>% select (-c(`Subject ID from Brain bank`))
tisse_h[is.na(tisse_h)] <- "No"  # subjects missing a region are marked "No"

col_fun <- c("Yes"="salmon","No"="gray")
#status_colors <- col_fun(status_numeric)

colnames(tisse_h) <- c("Choroid Plexus","Leptomeninges","Motor Cortex")
p_tissue_chp <- Heatmap(t(tisse_h["Choroid Plexus"]), name = "ChP",
                        col = col_fun, rect_gp = gpar(col = "gray", lwd = 1),
                        cluster_rows = FALSE, cluster_columns = FALSE,row_names_side = "left",
                        row_names_gp = gpar(fontsize = 8))

p_tissue_lepto <- Heatmap(t(tisse_h["Leptomeninges"]), name = "Lepto",
                          col = col_fun, rect_gp = gpar(col = "gray", lwd = 1),
                          cluster_rows = FALSE, cluster_columns = FALSE,row_names_side = "left",
                          row_names_gp = gpar(fontsize = 8))

p_tissue_mic <- Heatmap(t(tisse_h["Motor Cortex"]), name = "Motor",
                        col = col_fun, rect_gp = gpar(col = "gray", lwd = 1),
                        cluster_rows = FALSE, cluster_columns = FALSE,row_names_side = "left",
                        row_names_gp = gpar(fontsize = 8))

# Stack all heatmap rows vertically (%v% operator from ComplexHeatmap)
ht_combined <- p_age %v% p_pmi %v% p_diag %v% p_sex %v% p_tissue_chp %v% p_tissue_lepto %v% p_tissue_mic %v% p_race

# Configure global legend appearance
ht_opt$legend_title_gp <- gpar(fontsize = 6)
ht_opt$legend_labels_gp <- gpar(fontsize = 6)
ht_opt$legend_grid_height <- unit(2.5, "mm")
ht_opt$legend_grid_width  <- unit(2.5, "mm")

# Final row order: Diagnosis first, then clinical covariates, then tissue availability
#svg("heatmap_info_fig.svg",height = 3,width = 6)
ht_combined <- p_diag %v% p_age %v% p_pmi %v%  p_sex %v% p_tissue_chp %v% p_tissue_lepto %v% p_tissue_mic %v% p_race
draw(ht_combined, heatmap_legend_side = "right", annotation_legend_side = "right", merge_legend = TRUE)

###############################################################################################################
## Data loading and cross-region integration (Fig 1C/D)
# Integrates snRNA-seq from Choroid Plexus, Leptomeninges, and Microglia (Motor Cortex)
###############################################################################################################

# Load pre-processed Seurat objects for each brain region/cell type dataset
chp <- readRDS("/restricted/projectnb/chengcancer/Chathura/projects/ALS_figures_new_240310/preprocessing/chp_processed.RDS")
lepto <- readRDS("/restricted/projectnb/chengcancer/Chathura/projects/ALS_figures_new_240310/preprocessing/lepto_processed.RDS")
Micro <- readRDS("/restricted/projectnb/chengcancer/Chathura/projects/MicroGlia_231106/analysis/240312_celltyping/Microglia_meta_added_240418/Microglia_meta_added_240418.rds")
Micro$celltype2 <- Idents(Micro)

Micro$celltype2 <- Idents(Micro)
Micro$cell_type <- Idents(Micro)

# Tag each object with its source region and create combined cell-type+source label
Idents(chp) <- "chp"
chp$source <- "chp"

Idents(lepto) <- "lepto"
lepto$source <- "lepto"

Idents(Micro) <- "Micro"
Micro$source <- "Micro"

chp$ct_source <- paste0(chp$cell_type,"_",chp$source)
Micro$ct_source <- paste0(Micro$cell_type,"_",Micro$source)
lepto$ct_source <- paste0(lepto$cell_type,"_",lepto$source)

# Ensure all objects use RNA assay for integration
DefaultAssay(chp) <- "RNA"
DefaultAssay(lepto) <- "RNA"
DefaultAssay(Micro) <- "RNA"

## RPCA-based integration to correct for batch/dataset effects
ifnb.list.1 <- list(chp,lepto,Micro)

names(ifnb.list.1) <- c("chp, lepto", "Micro")

# Normalize and find highly variable features per dataset
ifnb.list <- lapply(X = ifnb.list.1, FUN = function(x) {
  x <- NormalizeData(x)
  x <- FindVariableFeatures(x, selection.method = "vst", nfeatures = 3000)
})

# Select shared integration features, then scale and run PCA per dataset
features <- SelectIntegrationFeatures(object.list = ifnb.list)
ifnb.list <- lapply(X = ifnb.list, FUN = function(x) {
  x <- ScaleData(x, features = features, verbose = FALSE)
  x <- RunPCA(x, features = features, verbose = FALSE)
})

# Find RPCA anchors and integrate into a single object
immune.anchors <- FindIntegrationAnchors(object.list = ifnb.list, anchor.features = features, reduction = "rpca")
# this command creates an 'integrated' data assay
immune.combined <- IntegrateData(anchorset = immune.anchors)
# specify that we will perform downstream analysis on the corrected data note that the
# original unmodified data still resides in the 'RNA' assay
DefaultAssay(immune.combined) <- "integrated"

# Run the standard workflow for visualization and clustering
immune.combined <- ScaleData(immune.combined, verbose = FALSE)
immune.combined <- RunPCA(immune.combined, npcs = 30, verbose = FALSE)
immune.combined <- RunUMAP(immune.combined, reduction = "pca", dims = 1:30)
immune.combined <- FindNeighbors(immune.combined, reduction = "pca", dims = 1:30)
immune.combined <- FindClusters(immune.combined, resolution = 0.5)

# Simplify fine-grained cell type labels into broader categories for downstream analysis
# (e.g., MAC-hi/MAC-low → MAC; Fibro_1–4 → Fibro; microglia subtypes → Mic)
meta_df <- immune.combined@meta.data
status_dict <-  c(
  "Mesen"="Mesen", "Epi"="Epi", "Epen"="Epen", "MAC-hi"="MAC", "MAC-low"="MAC",
  "Endo"="Endo", "T-cell"="T-cell", "Art_endo"="Endo", "Cap_endo"="Endo", "Vein_endo"="Endo",
  "Fibro_1"="Fibro", "Fibro_4"="Fibro", "Fibro_2"="Fibro", "Fibro_3"="Fibro", "Peri"="Peri",
  "SMC"="SMC", "Inflam"="Mic", "Stress"="Mic", "Homeo_M2_immunosupp"="Mic", "Ribosome"="Mic",
  "Neu_Sur"="Mic"
)

# Add simplified cell type column (ct_mod) to metadata
meta_df <- meta_df %>%
  mutate(ct_mod = recode(cell_type, !!!status_dict))

immune.combined@meta.data <-  meta_df

#saveRDS(immune.combined,file="integrated.nuclei.ALS.rds")
print(df)

# Quick diagnostic DimPlots (source, fine cell type, combined ct_source label)
p1 <- DimPlot(immune.combined, reduction = "umap", group.by = "source",shuffle=T)
p2 <- DimPlot(immune.combined, reduction = "umap", label = TRUE, repel = TRUE,group.by = "cell_type")
p3 <- DimPlot(immune.combined, reduction = "umap", label = TRUE, repel = TRUE,group.by = "ct_source")
p3 <- DimPlot(immune.combined, reduction = "umap", label = F, repel = TRUE,group.by = "ct_source")

res =3000
png("umap_ct_region_no_lable.png", width = width_in * res, height = height_in * res, res = res)
p3
dev.off()

p4 <- DimPlot(immune.combined, reduction = "umap", label = TRUE, repel = TRUE,group.by = "ct_mod")

# Calculate AUGUR AUC on the integrated assay (measures ALS vs CTL separability per cell type)
augur_all_assy_int = calculate_auc(immune.combined, immune.combined@meta.data, cell_type_col = "ct_mod", label_col ="disease",n_threads=16)

# Recalculate AUGUR on raw RNA assay for comparison; save for use in downstream panels
DefaultAssay(immune.combined) <- "RNA"
augur_all_rna_assy = calculate_auc(immune.combined, immune.combined@meta.data, cell_type_col = "ct_mod", label_col ="disease",n_threads=16)
saveRDS(augur_all_rna_assy,"augure_ran.RDS")

# Compute cell type proportions across the integrated atlas (used for legend labels)
g <- immune.combined@meta.data %>%
  group_by(ct_mod)%>%
  dplyr::summarise(totals = n())%>%
  mutate(props = totals/sum(totals))

g$prec <- g$props*100
g$label_text <- paste0(g$ct_mod," ","(",round(g$prec,1),")")

# Compute source (brain region) proportions
g2 <- immune.combined@meta.data %>%
  group_by(source)%>%
  dplyr::summarise(totals = n())%>%
  mutate(source_props = totals/sum(totals))

g2$source_text <- paste0(g2$source," ","(",round(g2$source_props,1),")")

# Extract UMAP coordinates and attach cell type / source metadata; shuffle row order for unbiased overplotting
embDF=as.data.frame(immune.combined@reductions$umap@cell.embeddings)
embDF$ct_cmb=immune.combined@meta.data[rownames(immune.combined@reductions$umap@cell.embeddings),"ct_mod"]
embDF$source=immune.combined@meta.data[rownames(immune.combined@reductions$umap@cell.embeddings),"source"]
embDF=embDF[sample(rownames(embDF)),]

# Label cells by ATAC data availability (Micro and ChP have paired ATAC; Lepto does not)
value_map <- c("Micro" = "ATAC", "chp" = "ATAC", "lepto" = "No ATAC")

embDF <- embDF %>%
  mutate(ATAC = value_map[source])

library(RColorBrewer)
colorzz=brewer.pal(12,"Set3")

# Color palette for simplified cell types
cols_ct <- c("Mesen" ="#8DD3C7","Epi"="#df4ec8","Epen"="#BEBADA",
             "MAC"="#FB8072","Endo"="#80B1D3","T-cell"="#FDB462","Fibro"="#B3DE69",
             "Peri"="#FCCDE5","SMC"="#BC80BD","Mic"="#FF5252")

## Fig 1C: UMAP colored by simplified cell type
p_umap_ct <- ggplot(embDF,aes(x=UMAP_1,y=UMAP_2))+
  geom_point(size=0.1,aes(colour = ct_cmb))+scale_colour_manual(values = cols_ct)+
  coord_fixed()+
  theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank(),panel.background = element_blank(), axis.line = element_line(colour = "black"))+
  guides(colour = guide_legend(override.aes = list(size=4)))+
  theme(legend.key = element_rect(fill = "transparent", colour = "transparent"))

# Color palette for brain region source
cols_source <- c("chp" ="#b9cc81","Micro"="#FF5252","lepto"="#6a79f7")

## Fig 1D: UMAP colored by brain region of origin
p_umap_region <- ggplot(embDF,aes(x=UMAP_1,y=UMAP_2))+
  geom_point(size=0.1,aes(colour = source ))+coord_fixed()+
  scale_colour_manual(values = cols_source )+
  theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank(),panel.background = element_blank(), axis.line = element_line(colour = "black"))+
  guides(colour = guide_legend(override.aes = list(size=4)))+theme(legend.key = element_rect(fill = "transparent", colour = "transparent"))

## UMAP colored by multiome modality (ATAC availability)
atac_pre <- c("ATAC" ="#5fa052","No ATAC"="#ada587")
p_umap_atac <- ggplot(embDF,aes(x=UMAP_1,y=UMAP_2))+
  geom_point(size=0.1,aes(colour = ATAC ))+coord_fixed()+
  scale_colour_manual(values = atac_pre )+
  theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank(),panel.background = element_blank(), axis.line = element_line(colour = "black"))+
  guides(colour = guide_legend(override.aes = list(size=4)))+theme(legend.key = element_rect(fill = "transparent", colour = "transparent"))

# Save combined UMAP panel (region | cell type | modality) in multiple formats
width_in <- 10
height_in <- 5
res <- 3000

png("umap_region_ct_atac.png", width = width_in * res, height = height_in * res, res = res)
p_umap_region + p_umap_ct+p_umap_atac
dev.off()

svg("umap_region_ct_atac.svg", width = 6, height = 2)
p_umap_region + p_umap_ct+p_umap_atac
dev.off()

pdf("umap_region_ct_atac.pdf", width = 15, height = 5)
p_umap_region + p_umap_ct+p_umap_atac
dev.off()

###############################################################################################################
## Fig 1H: Cell type proportion analysis (ALS vs CTL)
###############################################################################################################
library(dittoSeq)
library(speckle)

# Load the final integrated Seurat object
nu <- readRDS("/restricted/projectnb/chengcancer/Chathura/projects/ALS_figures_new2_250714/fig1_global/integrated.nuclei.ALS.rds")
meta_data <- nu@meta.data

# Fill missing sample_condition values from orig.ident (needed for lepto samples)
meta_data <- meta_data %>%
  mutate(sample_condition = coalesce(sample_condition, orig.ident))

nu@meta.data <- meta_data

## need to fix sample condition in lepto
# Run propeller to test for significant proportion differences between ALS and CTL
int_prop <- propeller(clusters =nu$ct_mod, sample = nu$sample_condition, group = nu$disease)

cols_ct_als <- c("CTL" = "#CCEBC5", "ALS" = "#BC80BD")

# Reshape propeller output from wide to long for ggplot (one row per cell type per condition)
df_long <- int_prop %>%
  select(BaselineProp.clusters, PropMean.ALS, PropMean.CTL) %>%
  pivot_longer(cols = c(PropMean.ALS, PropMean.CTL),
               names_to = "Condition",  values_to = "Proportion")

#Clean up the condition names
df_long$Condition <- gsub("PropMean.", "", df_long$Condition)

#Set the order
df_long$Condition <- factor(df_long$Condition, levels = c("CTL", "ALS"))

library(dplyr)
library(tidyr)
library(ggplot2)

#Reshape the data from wide to long format
df_long <- int_prop %>%
  select(BaselineProp.clusters, PropMean.ALS, PropMean.CTL) %>%
  pivot_longer(cols = c(PropMean.ALS, PropMean.CTL),
               names_to = "Condition",  values_to = "Proportion")

# Clean up names
df_long$Condition <- gsub("PropMean.", "", df_long$Condition)
df_long$Condition <- factor(df_long$Condition, levels = c("CTL", "ALS"))

# Order cell types by CTL proportion (descending) for consistent axis ordering
ctl_order <- df_long %>%
  filter(Condition == "CTL") %>%
  arrange(desc(Proportion)) %>%
  pull(BaselineProp.clusters)

df_long$BaselineProp.clusters <- factor(df_long$BaselineProp.clusters, levels = rev(ctl_order))

# Horizontal grouped bar chart: mean proportion per cell type, split by ALS vs CTL
p_prop <- ggplot(df_long, aes(y = BaselineProp.clusters, x = Proportion, fill = Condition)) +
  geom_bar(stat = "identity", position = "dodge") +
  scale_fill_manual(values = cols_ct_als) +
  # Correctly labeling the axes for a horizontal chart
  labs(y = "Cell Type", x = "Mean Proportion", title = "Cell Type Proportions: ALS vs CTL") +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        axis.line = element_line(colour = "black"),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.border = element_blank(),
        panel.background = element_blank())

###############################################################################################################
## Fig 1I: Mean number of DE genes per cell type (from 100 subsampling iterations)
###############################################################################################################

# Load all Wilcoxon DE result files from the subsampling analysis
de_files <- Sys.glob(file.path("/restricted/projectnb/chengcancer/Chathura/projects/ALS_figures_new2_250714/fig1_global/de_analyis/de_anlayis_subsample_100/wilcox*_combined.txt"))

# Read each file, extract iteration and cell type from filename, and compile into one data frame
de_list <- list()
for(fileNum in 1:length(de_files))
{
  name <- de_files[[fileNum]]
  print(name)
  name <- unlist(strsplit(name, "wilcox_"))[2]
  name <- unlist(strsplit(name, "_combined.txt"))[1]
  print(name)
  df <-  read.csv(de_files[[fileNum]])
  df$ct <- name
  de_list[[fileNum]] <- df
}
de_con_df <- bind_rows(de_list)

# Label direction of regulation and filter to significant genes (FDR <= 0.05)
de_con_df <- de_con_df %>% mutate(dir= if_else(avg_log2FC>0,"up","dn"))
de_con_df <- de_con_df[de_con_df$fdr<=0.05,]

# Split combined "iteration_celltype" column into separate fields
de_con_df <- de_con_df %>%
  separate(col = "ct", into = c("iteration", "celltype"), sep = "_")

# Count significant DE genes per cell type per iteration
count_df <- de_con_df %>%
  group_by(celltype, iteration) %>%
  summarise(num_de = n(), .groups = "drop")

# Summarise across iterations: mean and SD of DE gene counts per cell type
summary_stats <- count_df %>%
  group_by(celltype) %>%
  summarise(
    mean_de = mean(num_de),
    sd_de = sd(num_de),
    .groups = "drop"
  )

# Load pre-computed AUGUR results (RNA assay) and extract AUC scores
aug <- readRDS("augure_ran.RDS")
aug_auc <- as.data.frame(aug$AUC)

# Updated color palette using publication-friendly names (MAC → BAM, Mic → Microglia)
cols_ct <- c("Mesen" ="#8DD3C7","Epi"="#df4ec8","Epen"="#BEBADA",
             "BAM"="#FB8072","Endo"="#80B1D3","T-cell"="#FDB462","Fibro"="#B3DE69",
             "Peri"="#FCCDE5","SMC"="#BC80BD","Microglia"="#FF5252")

# Merge AUC scores with DE summary statistics for combined plotting
auc_de_merged <- merge(aug_auc,summary_stats,by.x = "cell_type",by.y = "celltype")
auc_de_merged$auc100 <- auc_de_merged$auc*100

# Rename cell types to publication-friendly labels
auc_de_merged$cell_type[auc_de_merged$cell_type == "MAC"] <- "BAM"
auc_de_merged$cell_type[auc_de_merged$cell_type == "Mic"] <- "Microglia"

## Fig 1I: Dot plot of mean DE gene count ± SD per cell type (log scale x-axis)
p_de <- ggplot(auc_de_merged, aes(x = mean_de,  y = reorder(cell_type, mean_de), color = cell_type)) +
  geom_point(size = 1) +
  geom_errorbarh(aes(xmin = mean_de - sd_de, xmax = mean_de + sd_de), height = 0.25) +
  scale_color_manual(values = cols_ct) +
  labs(
    title = "Mean DE",
    x = "Mean # DE genes ± SD",
    y = "Cell Type"
  ) +
  theme_minimal() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    panel.grid.major.y = element_blank(),
    legend.position = "none"
  ) +
  expand_limits(x = 0) +
  scale_x_log10() +
  coord_flip() +
  scale_y_discrete(limits = rev)  # Changed: after coord_flip, reverse y not x

###############################################################################################################
## Fig 1J: Pathway enrichment summary (fgsea, 100 subsampling iterations)
###############################################################################################################

# Load all fgsea result files from the subsampling analysis
cmb_fgsea <- "/restricted/projectnb/chengcancer/Chathura/projects/ALS_figures_new2_250714/fig1_global/de_analyis/de_anlayis_subsample_100/fgsea/"
cmb_fgsea_list <- list.files(path = cmb_fgsea,full.names=T ,pattern = "fdr_fgseaRes_fc_rank_fgseaRes.csv$")

# Read each fgsea file and extract iteration/cell type from filename
fg_data <- lapply(cmb_fgsea_list, function(f) {
  df <- read.csv(f,sep=",")  # or read.table/fread depending on file format
  head(df)
  extracted <-sub("_GOBP_HALLMARK.gmt_fdr_fgseaRes_fc_rank_fgseaRes.csv","" ,basename(f))
  #extracted <-sub("0.1_fil_no_cnge.MASTres.txt","" ,extracted)
  print(f)
  print(extracted)
  df["ct"] <- extracted
  print("----")
  return(df)
})

# Combine all fgsea results and filter to significant pathways (padj <= 0.05)
cmb_fg_df <- do.call(rbind, fg_data)
cmb_fg_df <- cmb_fg_df[cmb_fg_df$padj<=0.05,]

# Split "iteration_celltype" into separate columns
cmb_fg_df <- cmb_fg_df %>%
  separate(col = ct, into = c("iteration", "celltype"), sep = "_", remove = FALSE)

# Diagnostic checks: pathway counts per cell type
table(cmb_fg_df$ct)
sort(table(cmb_fg_df$celltype))
cmb_fg_df %>% filter(is.na(ct))

# Count significant pathways per cell type per iteration
count_fg <- cmb_fg_df %>%
  group_by(celltype, iteration) %>%
  summarise(num_de = n(), .groups = "drop")

# Rename to publication labels
count_fg$celltype[count_fg$celltype == "MAC"] <- "BAM"
count_fg$celltype[count_fg$celltype == "Mic"] <- "Microglia"

# Boxplot + jitter of significant pathway counts per cell type across iterations
p_sig_pw_des <- ggplot(count_fg, aes(x = fct_reorder(celltype, num_de, .fun = median, .desc = TRUE),
                                     y = num_de, fill = celltype)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.6) +  # Use fill from aes()
  geom_jitter(width = 0.2,size = 1.5,shape=1, alpha = 0.7, color = "black") +
  scale_fill_manual(values = cols_ct) +
  theme_minimal() +
  labs(
    title = "Distribution of Sig Pathways per Cell Type",
    x = "Cell Type",
    y = "# Sig pw(each iteration)"
  ) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        legend.position = "none")

# Half-violin + boxplot of absolute NES values per cell type (measures effect size of enrichment)
p_abs_nes_des <-
  cmb_fg_df %>% filter(!is.na(celltype)) %>% mutate(ct = fct_reorder(factor(celltype), abs(NES), .fun = mean,.desc = TRUE)) %>%
  #ggplot(aes(x = factor(ct), y = abs(NES), fill = factor(ct))) +
  ggplot(aes(x = factor(ct), y = abs(NES), fill = factor(ct))) +
  # add half-violin from {ggdist} package
  stat_halfeye(
    # adjust bandwidth
    adjust = 0.5,
    # move to the right
    justification = -0.2,
    # remove the slub interval
    .width = 0,
    point_colour = NA
  ) +
  geom_boxplot(
    width = 0.12,
    # removing outliers
    outlier.color = NA,
    alpha = 0.5
  ) +
  labs(
    title = "Abs NES destribution",
    x = "Cell type",
    y = "NES",
    fill = "Cell type"
  ) + theme_minimal()

###############################################################################################################
## Fig 1K: AUGUR AUC scores per cell type
# AUC > 0.5 indicates cell types more transcriptionally perturbed in ALS vs CTL
###############################################################################################################

p_auc <- ggplot(auc_de_merged, aes(x = reorder(cell_type, auc100), y = auc100, fill = cell_type)) +
  geom_col() +
  labs(
    x = "Cell Type",
    y = "AUC Score",
    title = "AUC Scores by Cell Type"
  ) +
  scale_fill_manual(values = cols_ct) +
  scale_x_discrete(limits = rev) +
  theme_minimal() +
  theme(legend.position = "none",
        axis.text.x = element_text(angle = 45, hjust = 1)
  )+RotatedAxis()
