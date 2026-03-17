# Clear workspace and load libraries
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
source("/restricted/projectnb/chengcancer/Chathura/projects/ALS_proposal_figures/ggpub_thems.R")
setwd("/restricted/projectnb/chengcancer/Chathura/projects/ALS_figures_new2_250714/fig_final_code/fig4_code")

########################################################## Fig 4A and 4B: UMAP re-clustering of endothelial and epithelial cells

# MHC-II antigen presentation gene set (used for module scoring in other figures)
mhc2_set2 <- list(c("IFI30","CTSD","CTSE","CTSL","CTSV","CTSS","DNM2","PIKFYVE","FCER1G","MARCHF8","FCGR2B","PYCARD","HLA-DMA","HLA-DMB","HLA-DOA","HLA-DOB","HLA-DPA1","HLA-DPB1","HLA-DQA1","HLA-DQA2","HLA-DQB1","HLA-DQB2","HLA-DRA","HLA-DRB1","HLA-DRB3","HLA-DRB4","HLA-DRB5","TREM2","MARCHF1","ARL8B","LGMN","B2M","THBS1","TRAF6","CTSF","CD74"))
library(RColorBrewer)
colorzz <- brewer.pal(11, "Set3")

# Color palettes for broad cell types, ALS/CTL disease status, and lepto endothelial subtypes
cols_ct        <- c("ENDO" = colorzz[1], "FIBRO" = colorzz[3], "IMMUNE" = colorzz[4],
                    "PERI" = colorzz[5], "SMC"   = colorzz[6], "EPEN"   = colorzz[7],
                    "MESEN" = colorzz[10], "EPI"  = colorzz[11])
cols_ct_als    <- c("CTL" = "#CCEBC5", "ALS" = "#BC80BD")
cols_ct_immune <- c("art_endo" = colorzz[8], "cap_endo" = colorzz[5], "vein_endo" = colorzz[7])

# --- Leptomeninges endothelial sub-clustering ---
lepto <- readRDS("/restricted/projectnb/chengcancer/Chathura/projects/Lepto_231112/new_analysis_240301/harmony_correction/merged.RDS")
lepto_meta <- lepto@meta.data

# Standardize disease label: "CON" → "CTL"
lepto_meta$disease <- gsub("CON", "CTL", lepto_meta$disease)
lepto@meta.data <- lepto_meta

# Create a harmonized broad celltype2 column for cross-dataset consistency
celltype <- lepto@meta.data$cell_type
celltype[celltype != "none"] <- "none"
names(celltype) <- rownames(lepto@meta.data)
celltype <- as.character(celltype)
celltype[lepto@meta.data$cell_type == "art_endo"]    <- "ENDO"
celltype[lepto@meta.data$cell_type == "cap_endo"]    <- "ENDO"
celltype[lepto@meta.data$cell_type == "vein_endo"]   <- "ENDO"
celltype[lepto@meta.data$cell_type == "Fibro_1"]     <- "FIBRO"
celltype[lepto@meta.data$cell_type == "Fibro_2"]     <- "FIBRO"
celltype[lepto@meta.data$cell_type == "Fibro_3"]     <- "FIBRO"
celltype[lepto@meta.data$cell_type == "Fibro_4"]     <- "FIBRO"
celltype[lepto@meta.data$cell_type == "MAC-MRC-hi"]  <- "IMMUNE"
celltype[lepto@meta.data$cell_type == "MAC-MRC-low"] <- "IMMUNE"
celltype[lepto@meta.data$cell_type == "peri"]        <- "PERI"
celltype[lepto@meta.data$cell_type == "TCLL"]        <- "IMMUNE"
celltype[lepto@meta.data$cell_type == "SMC"]         <- "SMC"

lepto <- AddMetaData(lepto, celltype, "celltype2")

# Subset to endothelial subtypes only and re-run the Seurat pipeline
Idents(lepto) <- "cell_type"
lepto_endo <- subset(lepto, idents = c("art_endo", "cap_endo", "vein_endo"))

DefaultAssay(lepto_endo) <- "RNA"
lepto_endo <- NormalizeData(lepto_endo, normalization.method = "LogNormalize", scale.factor = 10000)
lepto_endo <- FindVariableFeatures(lepto_endo, selection.method = "vst", nfeatures = 1500)
lepto_endo <- ScaleData(lepto_endo)
lepto_endo <- RunPCA(lepto_endo, features = VariableFeatures(object = lepto_endo))
ElbowPlot(lepto_endo)                                    # inspect elbow to confirm dims = 1:8
lepto_endo <- FindNeighbors(lepto_endo, dims = 1:8)
lepto_endo <- FindClusters(lepto_endo, resolution = c(0.2, 0.5, 0.8))
lepto_endo <- RunUMAP(lepto_endo, dims = 1:8)

Idents(lepto_endo) <- "cell_type"

dim_lepto_endo <- DimPlot(lepto_endo) +
  scale_colour_manual(values = cols_ct_immune) +
  theme(axis.text = element_text(size = 12)) +
  labs(title = "Lepto ENDO") +
  theme(plot.title = element_text(size = 12))

# --- Choroid Plexus EPI + ENDO sub-clustering ---
chp <- readRDS("/restricted/projectnb/chengcancer/Chathura/projects/Chp_231011/analysis/chp_mic_removed/chp_only.RDS")
Idents(chp) <- "celltype3"
chp_epi_en <- subset(chp, idents = c("EPI", "ENDO"))

DefaultAssay(chp_epi_en) <- "RNA"
chp_epi_en <- NormalizeData(chp_epi_en, normalization.method = "LogNormalize", scale.factor = 10000)
chp_epi_en <- FindVariableFeatures(chp_epi_en, selection.method = "vst", nfeatures = 2000)
chp_epi_en <- ScaleData(chp_epi_en)
chp_epi_en <- RunPCA(chp_epi_en, features = VariableFeatures(object = chp_epi_en))
ElbowPlot(chp_epi_en)                                    # inspect elbow to confirm dims = 1:15
chp_epi_en <- FindNeighbors(chp_epi_en, dims = 1:15)
chp_epi_en <- FindClusters(chp_epi_en, resolution = c(0.2, 0.5, 0.8))
chp_epi_en <- RunUMAP(chp_epi_en, dims = 1:15)

Idents(chp_epi_en) <- "celltype3"
dim_chp_epi_en <- DimPlot(chp_epi_en) +
  scale_colour_manual(values = cols_ct) +
  theme(axis.text = element_text(size = 12)) +
  labs(title = "Chp ENDO/EPI") +
  theme(plot.title = element_text(size = 12))

# Side-by-side UMAP: Fig 4A (Lepto ENDO) and Fig 4B (ChP EPI/ENDO)
dim_lepto_endo + dim_chp_epi_en

########################################################## Fig 4B: Global fgsea pathway clustering heatmap

# Reset environment for the heatmap section
rm(list=ls())
library(dplyr)
library(stringr)
library(cluster)
library(stats)
library(proxy)
library(ComplexHeatmap)
library(circlize)
# functions.R provides: perform_global_pathway_clustering_with_cut_padj_nes, parse_gmt_file
source("/restricted/projectnb/chengcancer/Chathura/projects/opioid_240709/opoid_figures_new_250408/functions.R")
setwd("/restricted/projectnb/chengcancer/Chathura/projects/ALS_figures_new2_250714/fig4_fgsea/")

# Parse GOBP + HALLMARK gene set library (needed for Jaccard similarity in clustering)
hu_gmt_f <- "/restricted/projectnb/chengcancer/Chathura/projects/gmt_files/new_gmt/GOBP_HALLMARK.gmt"
hu_gmt   <- parse_gmt_file(hu_gmt_f)

# Top-N significant pathways to retain per cell type per direction
top_n <- 25

# fgsea result file paths — Leptomeninges endothelial subtypes
art_endo_path  <- "/restricted/projectnb/chengcancer/Chathura/projects/Lepto_231112/new_analysis_240301/harmony_correction/diff_exp_241006/sc_methods/fgesa_analysis/art_endo_GOBP_HALLMARK.gmt_fdr_fgseaRes_fc_rank_fgseaRes.csv"
cap_endo_path  <- "/restricted/projectnb/chengcancer/Chathura/projects/Lepto_231112/new_analysis_240301/harmony_correction/diff_exp_241006/sc_methods/fgesa_analysis/cap_endo_GOBP_HALLMARK.gmt_fdr_fgseaRes_fc_rank_fgseaRes.csv"
vein_endo_path <- "/restricted/projectnb/chengcancer/Chathura/projects/Lepto_231112/new_analysis_240301/harmony_correction/diff_exp_241006/sc_methods/fgesa_analysis/vein_endo_GOBP_HALLMARK.gmt_fdr_fgseaRes_fc_rank_fgseaRes.csv"

# fgsea result file paths — Choroid Plexus EPI and ENDO
chp_epi_path  <- "/restricted/projectnb/chengcancer/Chathura/projects/Chp_231011/analysis/chp_mic_removed/diff_exp_241006/sc_methods/fgesa_analysis/EPI_GOBP_HALLMARK.gmt_fdr_fgseaRes_fc_rank_fgseaRes.csv"
chp_endo_path <- "/restricted/projectnb/chengcancer/Chathura/projects/Chp_231011/analysis/chp_mic_removed/diff_exp_241006/sc_methods/fgesa_analysis/ENDO_GOBP_HALLMARK.gmt_fdr_fgseaRes_fc_rank_fgseaRes.csv"

# Load fgsea results and tag each with cell_type and region labels
art_df <- read.csv(art_endo_path)
art_df["cell_type"] <- "art"
art_df["region"]    <- "lepto"

cap_df <- read.csv(cap_endo_path)
cap_df["cell_type"] <- "cap"
cap_df["region"]    <- "lepto"

vein_df <- read.csv(vein_endo_path)
vein_df["cell_type"] <- "vein"
vein_df["region"]    <- "lepto"

chp_endo_df <- read.csv(chp_endo_path)
chp_endo_df["cell_type"] <- "endo"
chp_endo_df["region"]    <- "chp"

chp_epi_df <- read.csv(chp_epi_path)
chp_epi_df["cell_type"] <- "epi"
chp_epi_df["region"]    <- "chp"

# Combine all five cell types into one data frame
human_df <- rbind(cap_df, art_df, vein_df, chp_endo_df, chp_epi_df)

# NOTE: human_df$ct does not exist — correct column is human_df$cell_type
cell_types <- unique(human_df$cell_type)

# Select top-N downregulated pathways per region
chp_top_n_down <- human_df %>%
  filter(padj <= 0.05, NES < 0, region == "chp") %>%
  filter(str_detect(pathway, "GOBP|KEGG|HALLMARK")) %>%
  mutate(n_leadingEdge = str_count(leadingEdge, "\\S+")) %>%
  group_by(cell_type) %>%
  slice_min(order_by = padj, n = top_n, with_ties = FALSE) %>%
  ungroup()

lepto_top_n_down <- human_df %>%
  filter(padj <= 0.05, NES < 0, region == "lepto") %>%
  filter(str_detect(pathway, "GOBP|KEGG|HALLMARK")) %>%
  mutate(n_leadingEdge = str_count(leadingEdge, "\\S+")) %>%
  group_by(cell_type) %>%
  slice_min(order_by = padj, n = top_n, with_ties = FALSE) %>%
  ungroup()

# Select top-N upregulated pathways per region
chp_top_n_up <- human_df %>%
  filter(padj <= 0.05, NES > 0, region == "chp") %>%
  filter(str_detect(pathway, "GOBP|KEGG|HALLMARK")) %>%
  mutate(n_leadingEdge = str_count(leadingEdge, "\\S+")) %>%
  group_by(cell_type) %>%
  slice_min(order_by = padj, n = top_n, with_ties = FALSE) %>%
  ungroup()

lepto_top_n_up <- human_df %>%
  filter(padj <= 0.05, NES > 0, region == "lepto") %>%
  filter(str_detect(pathway, "GOBP|KEGG|HALLMARK")) %>%
  mutate(n_leadingEdge = str_count(leadingEdge, "\\S+")) %>%
  group_by(cell_type) %>%
  slice_min(order_by = padj, n = top_n, with_ties = FALSE) %>%
  ungroup()

# Merge all directions and regions; run Jaccard-based hierarchical pathway clustering
cmb_hu    <- rbind(chp_top_n_up, lepto_top_n_up, chp_top_n_down, lepto_top_n_down)
hu_fin_Df2 <- perform_global_pathway_clustering_with_cut_padj_nes(cmb_hu, hu_gmt, cut_height = 0.95, use = "padj")

# Re-derive cell_types from the combined frame to align matrix columns
cell_types <- unique(cmb_hu$cell_type)

# Helper: standardise a per-region cluster matrix to a fixed set of cell-type columns.
# Extracts the cluster membership vector, fills missing cell types with zeros,
# and ensures all matrices share the same column order.
log_padj_transform <- function(mat, cell_types = NULL) {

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
    # Ensure consistent column order across all regions
    mat <- mat[, cell_types, drop = FALSE]
  }

  return(list(
    transformed_mat  = mat,
    cluster_vector   = cluster_vector
  ))
}

# Apply transform to each region's cluster matrix
list_transformed <- lapply(hu_fin_Df2, function(x) log_padj_transform(x, cell_types = cell_types))

# Extract ChP matrix, keeping only ChP-specific columns (endo, epi)
hu_fi_chp <- as.data.frame(list_transformed$chp$transformed_mat)
hu_fi_chp <- hu_fi_chp %>% select(-art, -cap, -vein)

# Extract Lepto matrix, keeping only Lepto-specific columns (art, cap, vein)
hu_fi_lepto <- as.data.frame(list_transformed$lepto$transformed_mat)
hu_fi_lepto <- hu_fi_lepto %>% select(-endo, -epi)

hu_fi_chp_cls   <- list_transformed$chp$cluster_vector
hu_fi_lepto_cls <- list_transformed$lepto$cluster_vector

# Suffix column names so ChP and Lepto columns don't collide when combined
colnames(hu_fi_chp)   <- paste0(colnames(hu_fi_chp),   "_chp")
colnames(hu_fi_lepto) <- paste0(colnames(hu_fi_lepto), "_lepto")

# Merge ChP and Lepto matrices side-by-side for cross-region comparison
cmb <- bind_cols(hu_fi_chp, hu_fi_lepto)

# Attach cluster assignment (from ChP clustering) to the combined matrix
cmb$cluster <- hu_fi_chp_cls[rownames(cmb)]

# Identify clusters with signal in at least 3 of 5 columns (commented filter kept for reference)
common_clusters <- cmb %>%
  group_by(cluster) %>%
  summarise(across(everything(), sum)) %>%
  rowwise() %>%
  filter(sum(c_across(endo_chp:vein_lepto) == 0) < 2) %>%
  ungroup()

# Keep all pathways (cluster filter currently disabled)
#cmb_fil <- cmb[cmb$cluster %in% common_clusters$cluster ,]
cmb_fil <- cmb

# Sync individual region matrices and cluster vectors to the (possibly filtered) combined set
hu_fi_chp   <- hu_fi_chp[rownames(hu_fi_chp)     %in% rownames(cmb_fil), , drop = FALSE]
hu_fi_lepto <- hu_fi_lepto[rownames(hu_fi_lepto) %in% rownames(cmb_fil), , drop = FALSE]

hu_fi_chp_cls   <- hu_fi_chp_cls[hu_fi_chp_cls   %in% cmb_fil$cluster]
hu_fi_lepto_cls <- hu_fi_lepto_cls[hu_fi_lepto_cls %in% cmb_fil$cluster]




##########
col_fun <- colorRamp2(
  c(-10, -5, -2, -1.3, 0, 1.3, 2, 5, 10),
  c("darkblue", "#0000FF", "#5555FF", "#AAAAFF", "#FFFFFF", "#FFAAAA", "#FF5555", "#FF0000", "darkred")
)




library(ComplexHeatmap)
library(circlize)

# Generate evenly-spaced HCL colors for each Jaccard cluster in the row annotation
library(RColorBrewer)
library(colorspace)
cluster_ids <- sort(unique(na.omit(hu_fi_chp_cls)))
n_colors    <- length(cluster_ids)
cluster_colors <- setNames(
  hcl(h = seq(15, 375, length = n_colors + 1)[1:n_colors], c = 90, l = 50),
  cluster_ids
)

library(scales)
# Preview cluster colors (sanity check)
show_col(cluster_colors, labels = TRUE, borders = "white")

# Merge Lepto and ChP matrices side-by-side, keyed on the Lepto cluster membership
lepto_clus_df     <- as.data.frame(hu_fi_lepto_cls)
merged_lepoto_chp <- cbind(hu_fi_lepto, hu_fi_chp)
merged_lepoto_chp$clus <- lepto_clus_df$hu_fi_lepto_cls

# Summarise each cluster to decide which ones are worth displaying:
#   n_rows       — pathway count
#   frac_nonempty — proportion of cells (pathway × cell-type) that are non-zero
#   sum_result   — number of cell-type columns with any signal (used for >= 2 filter)
df_summary <- merged_lepoto_chp %>%
  group_by(clus) %>%
  summarise(
    n_rows     = n(),
    n_pathways = n(),
    art_sum    = sum(art_lepto,  na.rm = TRUE),
    cap_sum    = sum(cap_lepto,  na.rm = TRUE),
    vein_sum   = sum(vein_lepto, na.rm = TRUE),
    epi_sum    = sum(epi_chp,    na.rm = TRUE),
    endo_sum   = sum(endo_chp,   na.rm = TRUE),
    total_sum  = art_sum + cap_sum + vein_sum + epi_sum + endo_sum,
    frac_nonempty = sum(across(
      c(art_lepto, cap_lepto, vein_lepto, epi_chp, endo_chp),
      ~ . != 0
    )) / (n() * 5),
    col_sums = list(colSums(across(
      c(art_lepto, cap_lepto, vein_lepto, epi_chp, endo_chp),
      ~ abs(.)
    ))),
    .groups = "drop"
  ) %>%
  mutate(
    sort_val   = n_pathways * total_sum,
    result     = lapply(col_sums, function(x) ifelse(x > 0, 1, 0)),
    sum_result = sapply(result, sum),
    new_order  = row_number()
  )


#df_summary <- merged_lepoto_chp %>%
#  group_by(clus) %>%
#  summarise(
#    n_pathways = n(),
#    art_sum  = sum(art_lepto, na.rm = TRUE),
#    cap_sum  = sum(cap_lepto, na.rm = TRUE),
#    vein_sum = sum(vein_lepto, na.rm = TRUE),
#    epi_sum  = sum(epi_chp , na.rm = TRUE),
#    endo_sum  = sum(endo_chp , na.rm = TRUE),
#    total_sum = art_sum + cap_sum + vein_sum+epi_sum+endo_sum
#  )
#df_summary$sort_val <- df_summary$n_pathways*df_summary$total_sum
#df_summary <- df_summary %>%
#  arrange(desc(n_pathways),total_sum)

#df_summary <- df_summary %>%
#  arrange(desc(sort_val))
#df_summary$new_order <- rownames(df_summary)
#order_merged_df <- left_join(merged_lepoto_chp, df_summary, by ="clus")
#order_merged_df$pathways <- rownames(merged_lepoto_chp)
#order_merged_df <- order_merged_df %>%
#  arrange(desc(sort_val))

# Join summary back to pathway rows; keep only clusters with >2 pathways
# and signal in at least 2 cell-type columns
order_merged_df <- merged_lepoto_chp %>%
  mutate(pathways = rownames(merged_lepoto_chp)) %>%
  left_join(df_summary, by = "clus") %>%
  filter(n_rows > 2, sum_result >= 2) %>%
  arrange(desc(frac_nonempty))   # most broadly enriched clusters first

# Select the top 5 clusters by frac_nonempty for the figure
top2_clus <- order_merged_df %>%
  distinct(clus, .keep_all = TRUE) %>%
  slice_head(n = 5) %>%
  pull(clus)

order_merged_df_top <- order_merged_df %>%
  filter(clus %in% top2_clus)

# Load manually curated pathway labels and short display names
clus_anno_names <- read.csv("endo_orderd_named.csv")
colnames(clus_anno_names) <- c("X", "clus_new", "pathways_new", "pathways_to_show")
# Align annotation rows to the selected pathway order
clus_anno_names <- clus_anno_names[match(order_merged_df_top$pathways, clus_anno_names$pathways_new), ]

# Attach curated names to the filtered pathway data frame
order_merged_df_top <- order_merged_df_top %>%
  left_join(clus_anno_names, by = c("pathways" = "pathways_new"))

row_anno_block <- rowAnnotation(
  Pathway = anno_text(
    clus_anno_names$Cluster.Name,
    gp = gpar(fontsize = 5, col = "grey40"),
    just = "right",                # anchor text to the right
    location = unit(1, "npc"),     # place text at the rightmost edge
    rot = 0,                     # keep horizontal
    offset = unit(0, "mm")         # eliminate the padding
  ),
  Cluster = anno_simple(order_merged_df$new_order, col = cluster_colors, width = unit(4, "mm")),
  show_annotation_name = FALSE
)


non_empty_idx <- which(clus_anno_names$pathway.to.show != "")
non_empty_names <- clus_anno_names$pathway.to.show[non_empty_idx]

row_anno_right4 <- rowAnnotation(
  foo = anno_mark(
    at = non_empty_idx,
    labels = non_empty_names,
    labels_gp = gpar(fontsize = 6, col = "grey40"),
    side= "right"
  )
)
# Top annotation: color bar labeling each column by cell type and region
colorzz  <- brewer.pal(11, "Set3")
cols_ct  <- c("ENDO" = colorzz[1], "FIBRO" = colorzz[3], "IMMUNE" = colorzz[4],
              "PERI" = colorzz[5], "SMC"   = colorzz[6], "EPEN"   = colorzz[7],
              "MESEN" = colorzz[10], "EPI"  = colorzz[11])
epi_c  <- "#CCEBC5"
endo_c <- "#8DD3C7"

# Column color mapping: ChP (epi, endo) and Lepto (art, cap, vein) subtypes
col_colors_lepto <- c("#CCEBC5", "#8DD3C7", "#FCCDE5", "#80B1D3", "#B3DE69")
names(col_colors_lepto) <- c("epi_chp", "endo_chp", "art_lepto", "cap_lepto", "vein_lepto")

ha_lepto <- HeatmapAnnotation(
  Group = c("epi_chp", "endo_chp", "art_lepto", "cap_lepto", "vein_lepto"),
  col   = list(Group = col_colors_lepto),
  show_annotation_name = FALSE,
  show_legend          = FALSE,
  simple_anno_size     = unit(4, "mm")
)

# Diverging blue-white-red color scale for composite NES × -log2(padj) scores
#col_fun <- colorRamp2(
#  c(-10,-8,-6,-4, 0, 4, 6, 8, 10),
#  c("#8FAADC", "#A7BCE8", "#C3D2F0", "#E0E8F9", "#FFFFFF",
#    "#F9E0E0", "#F0C3C3", "#E8A7A7", "#DC8F8F"))

# Final color scale used in the figure
col_fun <- colorRamp2(
  c(-2, -1.5, -1, -0.5, 0, 0.5, 1, 1.5, 2),
  c("#4A6FA5", "#5F84BD", "#7A9AD1", "#A6BDE6", "#FFFFFF",
    "#E6A6A6", "#D17A7A", "#BD5F5F", "#A54A4A"))

# Fix cluster factor level order to match frac_nonempty sort
order_merged_df_top$clus <- factor(order_merged_df_top$clus, levels = unique(order_merged_df_top$clus))

# Filter fgsea results to pathways in the top clusters; build composite score columns
human_df_fil <- human_df %>% filter(pathway %in% order_merged_df_top$pathways)
human_df_fil$ct_tissue <- paste0(human_df_fil$cell_type, "_", human_df_fil$region)
human_df_fil$log2pval  <- -log2(human_df_fil$padj + 1e-300)
# Composite enrichment score: NES × –log2(padj)
human_df_fil$nes_padj  <- human_df_fil$log2pval * human_df_fil$NES

# Pivot to wide matrices: composite score, raw -log2(padj), and raw NES
human_df_fil_wide <- human_df_fil %>%
  select(pathway, ct_tissue, nes_padj) %>%
  pivot_wider(names_from = ct_tissue, values_from = nes_padj, values_fill = 0)

human_df_fil_wide_padj <- human_df_fil %>%
  select(pathway, ct_tissue, log2pval) %>%
  pivot_wider(names_from = ct_tissue, values_from = log2pval, values_fill = 0)

human_df_fil_wide_nes <- human_df_fil %>%
  select(pathway, ct_tissue, NES) %>%
  pivot_wider(names_from = ct_tissue, values_from = NES, values_fill = 0)

# Suffix columns so all three matrices can be joined without collision
colnames(human_df_fil_wide)      <- paste0(colnames(human_df_fil_wide),      "_padj_nes")
colnames(human_df_fil_wide_padj) <- paste0(colnames(human_df_fil_wide_padj), "_padj2")
colnames(human_df_fil_wide_nes)  <- paste0(colnames(human_df_fil_wide_nes),  "_nes")

# Merge all three score types into one wide data frame keyed on pathway
concat_df <- human_df_fil_wide %>%
  inner_join(human_df_fil_wide_padj, by = c("pathway_padj_nes" = "pathway_padj2")) %>%
  inner_join(human_df_fil_wide_nes,  by = c("pathway_padj_nes" = "pathway_nes"))

# Align merged scores to the cluster-ordered pathway rows
df_merged <- cbind(
  order_merged_df_top,
  concat_df[match(order_merged_df_top$pathways, concat_df$pathway_padj_nes), , drop = FALSE]
)
order_merged_df_top <- df_merged

# Split into per-cluster data frames for the stacked heatmap loop
dfs <- split(order_merged_df_top, order_merged_df_top$clus)

# make_right_annotation: right-side pathway label annotation
make_right_annotation <- function(sel_df) {
  rowAnnotation(
    Pathway = anno_text(
      sel_df$pathways,
      gp       = gpar(fontsize = 8, col = "black", fontface = "plain"),
      just     = "left",
      location = unit(0, "npc"),
      rot      = 0
    ),
    width = max_text_width(sel_df$pathways)
  )
}

# make_left_annotation: compact left-side label (1 mm wide placeholder)
make_left_annotation <- function(sel_df) {
  rowAnnotation(
    Pathway = anno_text(
      sel_df$pathways,
      gp       = gpar(fontsize = 8, col = "black", fontface = "plain"),
      just     = "right",
      location = unit(0, "npc"),
      rot      = 0,
      width    = unit(1, "mm")
    )
  )
}

# make_left_annotation_full: full pathway names, right-aligned against the heatmap edge
make_left_annotation_full <- function(merged_df, wrap_width = 20) {
  wrapped_labels <- merged_df$pathways
  rowAnnotation(
    Pathway = anno_text(
      wrapped_labels,
      gp       = gpar(fontsize = 8, col = "black", fontface = "plain"),
      just     = "right",
      location = unit(1, "npc"),
      rot      = 0,
      offset   = unit(0, "mm")
    )
  )
}

cell_height <- unit(12, "pt")
cell_width  <- unit(12, "pt")

# Build per-cluster heatmaps (NES columns + star overlay from composite score matrix).
# Only clusters with signal in >= 2 cell-type columns are drawn.
heatmaps <- lapply(seq_along(dfs), function(i) {
  group  <- names(dfs)[i]
  sel_df <- dfs[[group]]

  if (nrow(sel_df) > 3) {
    # mat  = NES values (heatmap color)
    # mat2 = composite score (used to decide where to draw the "*" significance star)
    mat  <- as.matrix(dfs[[group]][, c("epi_chp_nes", "endo_chp_nes", "art_lepto_nes", "cap_lepto_nes", "vein_lepto_nes")])
    mat2 <- as.matrix(dfs[[group]][, c("epi_chp",     "endo_chp",     "art_lepto",     "cap_lepto",     "vein_lepto")])
    rownames(mat) <- dfs[[group]]$pathways

    col_sums <- colSums(abs(mat))
    result   <- ifelse(col_sums > 0, 1, 0)
    print(head(mat))
    print(result)

    if (sum(result) >= 2) {
      # Only label pathways that have a curated short name
      non_empty_idx   <- which(sel_df$pathways_to_show != "")
      non_empty_names <- sel_df$pathways_to_show[non_empty_idx]

      row_anno_right4 <- rowAnnotation(
        foo = anno_mark(
          at        = non_empty_idx,
          labels    = non_empty_names,
          labels_gp = gpar(fontsize = 8, col = "black", fontface = "plain"),
          side      = "right"
        )
      )

      Heatmap(
        mat,
        col              = col_fun,
        name             = group,
        right_annotation = row_anno_right4,
        left_annotation  = make_left_annotation_full(sel_df),
        cluster_rows     = FALSE,
        cluster_columns  = FALSE,
        column_title     = group,
        show_row_names   = FALSE,
        show_column_names = TRUE,
        show_heatmap_legend = (i == 1),          # legend only on first panel
        top_annotation   = if (i == 1) ha_lepto else NULL,
        border_gp        = gpar(col = "black", lwd = 1),
        rect_gp          = gpar(col = "gray",  lwd = 0.5),
        cell_fun = function(j, i, x, y, w, h, fill) {
          # Draw "*" where the composite score is non-zero (pathway is significant)
          if (!is.na(mat2[i, j]) && mat2[i, j] != 0) {
            grid.text("*", x = x, y = y - unit(0.5, "mm"),
                      gp = gpar(fontsize = 6, col = "black"))
          }
        }
      )
    }
  } else {
    NULL  # skip clusters with <= 3 pathways
  }
})

# Stack all per-cluster heatmaps vertically
ht_list <- Reduce(function(x, y) x %v% y, heatmaps)

# Save Fig 4B NES heatmap to SVG
svg("new_heatmap_endo_v23_0.95_parameter_sel_named_NES_only_full_na.svg", width = 12, height = 12)
draw(ht_list, merge_legends = TRUE, ht_gap = unit(6, "mm"))
dev.off()

# Export cluster-pathway mapping for manual annotation review
sel_order_merged_df_top <- order_merged_df_top[, c("clus", "pathways")]
write.csv(sel_order_merged_df_top, "endo_orderd.csv")

# Alternative version using composite NES×padj scores (instead of raw NES) for heatmap body
heatmaps_full <- lapply(seq_along(dfs), function(i) {
  group  <- names(dfs)[i]
  sel_df <- dfs[[group]]

  if (nrow(sel_df) > 3) {
    mat <- as.matrix(dfs[[group]][, c("epi_chp", "endo_chp", "art_lepto", "cap_lepto", "vein_lepto")])
    rownames(mat) <- dfs[[group]]$pathways

    col_sums <- colSums(abs(mat))
    result   <- ifelse(col_sums > 0, 1, 0)
    print(head(mat))
    print(result)

    if (sum(result) >= 2) {
      non_empty_idx   <- which(sel_df$pathways_to_show != "")
      non_empty_names <- sel_df$pathways_to_show[non_empty_idx]

      row_anno_right4 <- rowAnnotation(
        foo = anno_mark(
          at        = non_empty_idx,
          labels    = non_empty_names,
          labels_gp = gpar(fontsize = 8, col = "black", fontface = "plain"),
          side      = "right"
        )
      )

      Heatmap(
        mat,
        col              = col_fun,
        name             = group,
        right_annotation = row_anno_right4,
        left_annotation  = make_left_annotation_full(sel_df),
        cluster_rows     = FALSE,
        cluster_columns  = FALSE,
        column_title     = group,
        show_row_names   = FALSE,
        show_column_names = TRUE,
        show_heatmap_legend = (i == 1),
        top_annotation   = if (i == 1) ha_lepto else NULL,
        border_gp        = gpar(col = "black", lwd = 1),
        rect_gp          = gpar(col = "gray",  lwd = 0.5),
      )
    }
  }
  else {
    # If the dataframe has 2 or fewer rows, return NULL
    NULL
  }
})

# Combine vertically
ht_list_full <- Reduce(function(x, y) x %v% y, heatmaps_full)

draw(ht_list_full,merge_legends = TRUE,ht_gap = unit(6, "mm"))

# Draw final stacked heatmap

#svg("new_heatmap_endo_v22_0.95_parameter_sel_named.svg",width =8, height = 5)
#draw(ht_list,merge_legends = TRUE,ht_gap = unit(2, "mm"))
#dev.off()



########################################################## Fig 4C, 4D, 4E: Module score violin plots

source("/restricted/projectnb/chengcancer/Chathura/projects/ALS_proposal_figures/ggpub_thems.R")

# Load pre-processed Seurat objects for the violin plot section
lepto <- readRDS("../../ALS_figures_new_240310/preprocessing/lepto_processed.RDS")
chp   <- readRDS("../../ALS_figures_new_240310/preprocessing/chp_processed.RDS")

# --- Gene set definitions ---

# HALLMARK_INTERFERON_GAMMA_RESPONSE (Hallmark IFN-γ gene set from MSigDB)
hallmakr_ifn <- c(
  "ADAR","APOL6","ARID5B","ARL4A","AUTS2","B2M","BANK1","BATF2","BPGM","BST2","BTG1",
  "C1R","C1S","CASP1","CASP3","CASP4","CASP7","CASP8","CCL2","CCL5","CCL7","CD274",
  "CD38","CD40","CD69","CD74","CD86","CDKN1A","CFB","CFH","CIITA","CMKLR1","CMPK2",
  "CMTR1","CSF2RB","CXCL10","CXCL11","CXCL9","DDX60","DHX58","EIF2AK2","EIF4E3",
  "EPSTI1","FAS","FCGR1A","FGL2","FPR1","GBP4","GBP6","GCH1","GPR18","GZMA","HELZ2",
  "HERC6","HIF1A","HLA-A","HLA-B","HLA-DMA","HLA-DQA1","HLA-DRB1","HLA-G","ICAM1","IDO1",
  "IFI27","IFI30","IFI35","IFI44","IFI44L","IFIH1","IFIT1","IFIT2","IFIT3","IFITM2","IFITM3",
  "IFNAR2","IL10RA","IL15","IL15RA","IL18BP","IL2RB","IL4R","IL6","IL7","IRF1","IRF2","IRF4",
  "IRF5","IRF7","IRF8","IRF9","ISG15","ISG20","ISOC1","ITGB7","JAK2","KLRK1","LAP3","LATS2",
  "LCP2","LGALS3BP","LY6E","LYSMD2","MARCHF1","MT2A","MTHFD2","MVP","MX1","MX2","MYD88",
  "NAMPT","NCOA3","NFKB1","NFKBIA","NLRC5","NMI","NOD1","NUP93","OAS2","OAS3","OASL","OGFR",
  "P2RY14","PARP12","PARP14","PDE4B","PELI1","PFKP","PIM1","PLA2G4A","PLSCR1","PML","PNP",
  "PNPT1","PSMA2","PSMA3","PSMB10","PSMB2","PSMB8","PSMB9","PSME1","PSME2","PTGS2","PTPN1",
  "PTPN2","PTPN6","RAPGEF6","RBCK1","RIGI","RIPK1","RIPK2","RNF213","RNF31","RSAD2","RTP4",
  "SAMD9L","SAMHD1","SECTM1","SELP","SERPING1","SLAMF7","SLC25A28","SOCS1","SOCS3","SOD2",
  "SP110","SPPL2A","SRI","SSPN","ST3GAL5","ST8SIA4","STAT1","STAT2","STAT3","STAT4","TAP1",
  "TAPBP","TDRD7","TMT1B","TNFAIP2","TNFAIP3","TNFAIP6","TNFSF10","TOR1B","TRAFD1","TRIM14",
  "TRIM21","TRIM25","TRIM26","TXNIP","UBE2L6","UPP1","USP18","VAMP5","VAMP8","VCAM1","WARS1",
  "XAF1","XCL1","ZBP1","ZNFX1"
)

# HALLMARK_TNFA_SIGNALING_VIA_NFKB (Hallmark TNF-α/NF-κB gene set from MSigDB)
HALLMARK_TNFA_SIGNALING_VIA_NFKB <- c(
  "ABCA1", "ACKR3", "AREG", "ATF3", "ATP2B1", "B4GALT1", "B4GALT5", "BCL2A1", "BCL3", "BCL6",
  "BHLHE40", "BIRC2", "BIRC3", "BMP2", "BTG1", "BTG2", "BTG3", "CCL2", "CCL20", "CCL4",
  "CCL5", "CCN1", "CCND1", "CCNL1", "CCRL2", "CD44", "CD69", "CD80", "CD83", "CDKN1A",
  "CEBPB", "CEBPD", "CFLAR", "CLCF1", "CSF1", "CSF2", "CXCL1", "CXCL10", "CXCL11", "CXCL2",
  "CXCL3", "CXCL6", "DENND5A", "DNAJB4", "DRAM1", "DUSP1", "DUSP2", "DUSP4", "DUSP5", "EDN1",
  "EFNA1", "EGR1", "EGR2", "EGR3", "EHD1", "EIF1", "ETS2", "F2RL1", "F3", "FJX1", "FOS", "FOSB",
  "FOSL1", "FOSL2", "FUT4", "G0S2", "GADD45A", "GADD45B", "GCH1", "GEM", "GFPT2", "GPR183",
  "HBEGF", "HES1", "ICAM1", "ICOSLG", "ID2", "IER2", "IER3", "IER5", "IFIH1", "IFIT2", "IFNGR2",
  "IL12B", "IL15RA", "IL18", "IL1A", "IL1B", "IL23A", "IL6", "IL6ST", "IL7R", "INHBA", "IRF1",
  "IRS2", "JAG1", "JUN", "JUNB", "KDM6B", "KLF10", "KLF2", "KLF4", "KLF6", "KLF9", "KYNU",
  "LAMB3", "LDLR", "LIF", "LITAF", "MAFF", "MAP2K3", "MAP3K8", "MARCKS", "MCL1", "MSC", "MXD1",
  "MYC", "NAMPT", "NFAT5", "NFE2L2", "NFIL3", "NFKB1", "NFKB2", "NFKBIA", "NFKBIE", "NINJ1",
  "NR4A1", "NR4A2", "NR4A3", "OLR1", "PANX1", "PDE4B", "PDLIM5", "PER1", "PFKFB3", "PHLDA1",
  "PHLDA2", "PLAU", "PLAUR", "PLEK", "PLK2", "PLPP3", "PMEPA1", "PNRC1", "PPP1R15A", "PTGER4",
  "PTGS2", "PTPRE", "PTX3", "RCAN1", "REL", "RELA", "RELB", "RHOB", "RIGI", "RIPK2", "RNF19B",
  "SAT1", "SDC4", "SERPINB2", "SERPINB8", "SERPINE1", "SGK1", "SIK1", "SLC16A6", "SLC2A3",
  "SLC2A6", "SMAD3", "SNN", "SOCS3", "SOD2", "SPHK1", "SPSB1", "SQSTM1", "STAT5A", "TANK",
  "TAP1", "TGIF1", "TIPARP", "TLR2", "TNC", "TNF", "TNFAIP2", "TNFAIP3", "TNFAIP6", "TNFAIP8",
  "TNFRSF9", "TNFSF9", "TNIP1", "TNIP2", "TRAF1", "TRIB1", "TRIP10", "TSC22D1", "TUBB2A",
  "VEGFA", "YRDC", "ZBTB10", "ZC3H12A", "ZFP36"
)


# GO:BP — cell-substrate junction organization (focal adhesion / ECM attachment)
GOBP_CELL_SUBSTRATE_JUNCTION_ORGANIZATION <- c(
  "ABL1","ACTG1","ACTN1","ACTN2","ACTN3","ACVRL1","AJUBA","APOD","ARF6","ARHGAP6",
  "ARHGEF7","BCL2","BCR","CAMSAP3","CDH11","CFL1","CLASP1","CLASP2","COL16A1",
  "COL17A1","CORO1C","CORO2B","CTTN","DAPK3","DLC1","DMTN","DST","DUSP22","DUSP3",
  "EFNA5","EPB41L5","EPHA3","FAM107A","FERMT2","FN1","GPM6B","GREM1","HRG","IQSEC1",
  "ITGA2","ITGA5","ITGA6","ITGB1BP1","ITGB3","ITGB4","KDR","LAMA3","LAMC1","LAMTOR2",
  "LDB1","LIMCH1","LIMS1","MACF1","MAP4K4","MAPRE2","MMP14","MYOC","NRP1","PEAK1",
  "PHLDB2","PIK3R1","PIP5K1A","PLEC","POLDIP2","PPM1F","PRICKLE1","PTEN","PTK2",
  "PTPRA","PTPRJ","PTPRK","RAB8B","RAC1","RCC2","RHOA","RHOD","ROCK1","ROCK2",
  "S100A10","SDC4","SFRP1","SLC9A1","SLK","SMAD3","SORBS1","SRC","STON1","TAOK2",
  "TEK","TESK2","THBS1","THSD1","THY1","TLN1","TNS1","TRIP6","TSC1","VCL","VEGFA",
  "WDPCP","WHAMM","WNT4"
)


# GO:BP — cell junction assembly (tight junction, adherens junction, synapse formation)
GOBP_CELL_JUNCTION_ASSEMBLY <- c(
  "ABI2","ABI3","ABL1","ACE","ACE2","ACHE","ACTB","ACTG1","ACTN1","ACTN2","ACTN3",
  "ACVRL1","ADD2","ADGRB1","ADGRB2","ADGRB3","ADGRF1","ADGRL2","ADGRL3","ADNP","AFDN",
  "AGRN","AGT","AJUBA","AMIGO1","AMIGO2","AMIGO3","AMOT","ANK2","APC","APLNR","APOD",
  "APP","ARF6","ARHGAP12","ARHGAP33","ARHGAP6","ARHGEF15","ARHGEF7","ARHGEF9","ARL2",
  "ARMCX5-GPRASP2","ASIC1","ASIC2","BCL2","BCR","BDNF","BSN","C1QL2","C1QL3","CAMSAP3",
  "CAPRIN1","CAPZA1","CARMIL3","CASKIN1","CAV1","CBLN1","CBLN2","CBLN4","CC2D1A","CD9",
  "CDC42","CDH1","CDH10","CDH11","CDH12","CDH13","CDH15","CDH17","CDH18","CDH19","CDH2",
  "CDH20","CDH22","CDH24","CDH26","CDH3","CDH4","CDH5","CDH6","CDH7","CDH8","CDH9","CDHR3",
  "CDK5","CFL1","CHD4","CHRNB2","CLASP1","CLASP2","CLDN1","CLDN10","CLDN11","CLDN12","CLDN14",
  "CLDN15","CLDN16","CLDN17","CLDN18","CLDN19","CLDN2","CLDN20","CLDN22","CLDN23","CLDN24",
  "CLDN25","CLDN3","CLDN34","CLDN4","CLDN5","CLDN6","CLDN7","CLDN8","CLDN9","CLSTN1","CLSTN2",
  "CLSTN3","CNTN5","CNTNAP1","CNTNAP2","COL16A1","COL17A1","COLQ","CORO1C","CORO2B","CRB3",
  "CRIPT","CRK","CRKL","CRMP1","CRTAC1","CSMD2","CTNNA1","CTNNB1","CTTN","CUX2","CYFIP2","DAPK3",
  "DBNL","DKK1","DLC1","DLG1","DLG5","DMTN","DNER","DNM3","DOCK1","DOCK10","DOCK4","DRD1","DRD2",
  "DSCAM","DSG1","DSG3","DST","DUSP22","DUSP3","DVL1","ECT2","EEF2K","EFNA5","EFNB2","EIF4G1",
  "ELFN1","ELMO1","EPB41L3","EPB41L5","EPHA2","EPHA3","EPHA7","EPHB1","EPHB2","EPHB3","ERBB4",
  "ESAM","F11R","FAM107A","FARP1","FBF1","FBXO45","FER","FERMT2","FGF13","FGFR1","FKRP","FLCN",
  "FLOT1","FLRT1","FLRT2","FLRT3","FN1","FRMPD2","FSCN1","FZD1","FZD5","GABRA1","GABRA2","GABRA3",
  "GABRA4","GABRA5","GABRA6","GABRB2","GABRB3","GABRE","GABRG1","GABRG2","GABRG3","GAP43","GDF2",
  "GHRL","GHSR","GJA1","GJA10","GJA4","GJA5","GJB1","GJB2","GJB6","GJC1","GJD3","GNA13","GNPAT",
  "GPBAR1","GPC4","GPHN","GPM6A","GPM6B","GPRASP3","GREM1","GRHL2","GRIA1","GRID2","GRM6","HAPLN4",
  "HDAC7","HIPK1","HOPX","HRG","HTR4","ICAM5","IGSF11","IKBKB","IL17A","IL1B","IL1RAP","IL1RAPL1",
  "IL1RAPL2","ILDR1","IQSEC2","IRX3","ITGA2","ITGA5","ITGA6","ITGB1BP1","ITGB3","ITGB4","JAM3","JUP",
  "KCNJ8","KDR","KIRREL3","LAMA3","LAMC1","LARGE1","LATS1","LDB1","LGI2","LHFPL4","LIM2","LIMCH1",
  "LIMS1","LIN7A","LIN7B","LIN7C","LINGO2","LINGO4","LRFN1","LRFN3","LRFN4","LRFN5","LRIT3","LRP4",
  "LRRC24","LRRC4","LRRC4B","LRRN1","LRRN3","LRRTM1","LRRTM2","LRRTM3","LRTM2","LSR","LZTS1","MACF1",
  "MAP1B","MAP4K4","MAPT","MARK1","MARVELD2","MARVELD3","MDGA1","MECP2","MEF2C","MICALL2","MIR105-1",
  "MIR142","MIR431","MMP14","MPDZ","MPP7","MUSK","MYCBP2","MYO1C","MYO9A","MYOC","NAE1","NCKIPSD",
  "NECTIN1","NECTIN3","NEDD8","NEGR1","NEURL1","NLGN1","NLGN2","NLGN3","NLGN4X","NLGN4Y","NPAS4",
  "NPHP1","NPHP4","NPHS1","NPTN","NPTX1","NR1H4","NRCAM","NRG3","NRP1","NRXN1","NRXN2","NTN1",
  "NTNG2","NTRK1","NTRK2","NTRK3","NUMBL","OCEL1","OCLN","OGT","OPHN1","OXT","PAK2","PARD3","PARD6B",
  "PATJ","PCDH17","PCDHB10","PCDHB11","PCDHB13","PCDHB14","PCDHB16","PCDHB2","PCDHB3","PCDHB4","PCDHB5",
  "PCDHB6","PCDHB9","PCLO","PDCD6IP","PDLIM5","PDZD11","PEAK1","PECAM1","PHLDB2","PIP5K1A","PIP5K1C",
  "PKN2","PKP1","PKP2","PKP3","PKP4","PLEC","PLXNA1","PLXNA2","PLXNA3","PLXNA4","PLXNB1","PLXNB2","PLXNB3",
  "PLXNC1","PLXND1","POF1B","POLDIP2","POU4F1","PPM1F","PPP1R9B","PRICKLE1","PRKACA","PRKCA","PRKCH",
  "PTEN","PTK2","PTK2B","PTPN1","PTPN13","PTPRA","PTPRD","PTPRJ","PTPRK","PTPRO","PTPRS","PUM2","RAB13",
  "RAB17","RAB29","RAC1","RAC3","RAMP2","RAP1A","RAP1B","RAP2A","RAPGEF1","RAPGEF2","RCC2","RELN","RHOA",
  "RHOC","RHOD","RHOG","ROBO2","ROCK1","ROCK2","RPS6","RTN4","RTN4R","RYK","S100A10","S1PR2","SDC4",
  "SDK1","SDK2","SEMA4A","SEMA4C","SEMA4D","SENP1","SETD5","SFRP1","SH3BP1","SHANK2","SHANK3","SIGMAR1",
  "SIX1","SIX4","SLC12A5","SLC25A46","SLC39A9","SLC9A1","SLIT1","SLITRK1","SLITRK2","SLITRK3","SLITRK4",
  "SLITRK5","SLITRK6","SLK","SMAD3","SMAD7","SNAI1","SNAI2","SNCA","SORBS1","SPOCK2","SPTBN2","SRC",
  "SRF","SRGAP2","SRGAP2B","SRGAP2C","SRPX2","ST8SIA2","STAU2","STON1","STRN","SYNDIG1","TAOK2","TBCD",
  "TBX5","TEK","TESK2","THBS1","THBS2","THSD1","THY1","TJP1","TLN1","TLN2","TLR2","TNF","TNS1","TPBG",
  "TRIM47","TRIP6","TRPV4","TSC1","UBE2M","UBE3B","UGT8","VCL","VEGFA","VLDLR","VMP1","VPS35","VSIG10",
  "VSTM5","WDPCP","WDR1","WHAMM","WNT11","WNT3A","WNT4","WNT5A","WNT7A","ZDHHC12","ZDHHC2","ZDHHC8",
  "ZNF703"
)


# Score all four gene sets in Lepto cells
lepto <- AddModuleScore(lepto, features = list(hallmakr_ifn),                        ctrl = 5, name = 'hallmark_ifn')
lepto <- AddModuleScore(lepto, features = list(HALLMARK_TNFA_SIGNALING_VIA_NFKB),    ctrl = 5, name = 'hallmark_tnf')
lepto <- AddModuleScore(lepto, features = list(GOBP_CELL_SUBSTRATE_JUNCTION_ORGANIZATION), ctrl = 5, name = 'GOBP_CELL_SUBSTRATE_JUNCTION_ORGANIZATION')
lepto <- AddModuleScore(lepto, features = list(GOBP_CELL_JUNCTION_ASSEMBLY),         ctrl = 5, name = 'GOBP_CELL_JUNCTION_ASSEMBLY')

# Score all four gene sets in ChP cells
chp <- AddModuleScore(chp, features = list(hallmakr_ifn),                        ctrl = 5, name = 'hallmark_ifn')
chp <- AddModuleScore(chp, features = list(HALLMARK_TNFA_SIGNALING_VIA_NFKB),    ctrl = 5, name = 'hallmark_tnf')
chp <- AddModuleScore(chp, features = list(GOBP_CELL_SUBSTRATE_JUNCTION_ORGANIZATION), ctrl = 5, name = 'GOBP_CELL_SUBSTRATE_JUNCTION_ORGANIZATION')
chp <- AddModuleScore(chp, features = list(GOBP_CELL_JUNCTION_ASSEMBLY),         ctrl = 5, name = 'GOBP_CELL_JUNCTION_ASSEMBLY')

# Color mapping for the color legend in the bar annotation (not used in final violin plots)
cols_ct_als <- c("CTL" = "#CCEBC5", "ALS" = "#BC80BD")

# Extract relevant metadata columns; append region suffix to cell_type labels
lepto_meta <- lepto@meta.data
chp_meta   <- chp@meta.data

lepto_meta_sel <- lepto_meta[, c("cell_type", "GOBP_CELL_JUNCTION_ASSEMBLY1",
                                  "hallmark_ifn1", "hallmark_tnf1", "disease")]
lepto_meta_sel$cell_type <- paste0(lepto_meta_sel$cell_type, "_", "Lepto")
# Keep only the three endothelial subtypes
lepto_meta_sel_endo <- lepto_meta_sel[lepto_meta_sel$cell_type %in%
                                        c("Art_endo_Lepto", "Cap_endo_Lepto", "Vein_endo_Lepto"), ]

chp_meta_sel <- chp_meta[, c("cell_type", "GOBP_CELL_JUNCTION_ASSEMBLY1",
                               "hallmark_ifn1", "hallmark_tnf1", "disease")]
chp_meta_sel$cell_type <- paste0(chp_meta_sel$cell_type, "_", "Chp")

chp_meta_sel_endo <- chp_meta_sel[chp_meta_sel$cell_type %in% c("Endo_Chp"), ]
chp_meta_sel_epi  <- chp_meta_sel[chp_meta_sel$cell_type %in% c("Epi_Chp"),  ]

# Combined endo + epi across both regions (used for junction violin)
cmb_endo_epi <- rbind(chp_meta_sel_epi, lepto_meta_sel_endo)
cmb_endo_epi$cell_type <- factor(cmb_endo_epi$cell_type,
                                  levels = c("Epi_Chp", "Art_endo_Lepto", "Cap_endo_Lepto", "Vein_endo_Lepto"))

# Endo-only comparison for IFN and TNF violin plots
cmb_endo <- rbind(chp_meta_sel_endo, lepto_meta_sel_endo)
cmb_endo$cell_type <- factor(cmb_endo$cell_type,
                              levels = c("Endo_Chp", "Art_endo_Lepto", "Cap_endo_Lepto", "Vein_endo_Lepto"))

# Fig 4C: IFN-γ module score ALS vs CTL, faceted by endothelial subtype
p_ifn_cmb <- ggplot(cmb_endo, aes(factor(disease), hallmark_ifn1, fill = disease)) +
  geom_violin() +
  geom_signif(
    comparisons      = list(c("ALS", "CTL")),
    map_signif_level = TRUE,
    textsize         = 8,
    y_position       = 0.5,
    tip_length       = 0.01
  ) +
  stat_summary(fun.data = "mean_cl_boot", geom = "crossbar", colour = "black", width = 0.2) +
  scale_fill_manual(values = cols_ct_als) +
  scale_x_discrete(limits = c("CTL", "ALS")) +
  facet_wrap(~cell_type, strip.position = "bottom", ncol = 4) +
  theme(axis.text.x = element_blank(), axis.title.x = element_blank(), legend.position = "none") +
  theme_Publication() +
  coord_cartesian(clip = "off")   # prevent significance bracket from being clipped

print(p_ifn_cmb)


p_tnf_cmb <- ggplot(cmb_endo, aes(factor(disease),hallmark_tnf1,fill=disease)) +
  geom_violin() +
  geom_signif(
    comparisons = list(c("ALS", "CTL")),
    map_signif_level = TRUE,
    textsize = 8,                           # Increased size of the significance stars
    y_position = 0.9,                      # Manually set the height of the annotation
    tip_length = 0.01                       # Adjust the length of the bracket ticks
  ) +
  stat_summary(fun.data = "mean_cl_boot", geom = "crossbar", colour = "black", width = 0.2) +
  scale_fill_manual(values = cols_ct_als) +
  scale_x_discrete(limits = c("CTL", "ALS")) +
  facet_wrap(~cell_type, strip.position = "bottom", ncol = 4) +
  theme(axis.text.x = element_blank(), axis.title.x = element_blank(), legend.position = "none") +
  theme_Publication() +
  coord_cartesian(clip = "off") # This is the key addition to prevent the stars from being cut off

# Display the plot
print(p_tnf_cmb)

# Quick stacked preview before final formatting
p_ifn_cmb / p_tnf_cmb

# Final formatting: remove x-axis label and resize facet strip text
p_ifn_cmb <- p_ifn_cmb +
  xlab(NULL) +
  theme(strip.text = element_text(size = 10))

p_tnf_cmb <- p_tnf_cmb +
  xlab(NULL) +
  theme(strip.text = element_text(size = 10))

# Fig 4C + 4D combined: IFN-γ stacked over TNF-α, shared legend at bottom
combined_plot <- p_ifn_cmb / p_tnf_cmb +
  plot_layout(guides = "collect") &
  theme(legend.position = "bottom")

print(combined_plot)

# Fig 4E: Cell junction assembly score — Lepto endo subtypes only (Epi_Chp excluded)
cmb_endo_epi <- cmb_endo_epi[cmb_endo_epi$cell_type != "Epi_Chp", ]
p_jun_cmb_epi_endo <- ggplot(cmb_endo_epi, aes(factor(disease), GOBP_CELL_JUNCTION_ASSEMBLY1, fill = disease)) +
  geom_violin() +
  geom_signif(
    comparisons      = list(c("ALS", "CTL")),
    map_signif_level = TRUE,
    textsize         = 8,
    y_position       = 0.15,
    tip_length       = 0.01
  ) +
  stat_summary(fun.data = "mean_cl_boot", geom = "crossbar", colour = "black", width = 0.2) +
  scale_fill_manual(values = cols_ct_als) +
  scale_x_discrete(limits = c("CTL", "ALS")) +
  facet_wrap(~cell_type, strip.position = "bottom", ncol = 4) +
  theme(axis.text.x = element_blank(), axis.title.x = element_blank(), legend.position = "none") +
  theme_Publication() +
  coord_cartesian(clip = "off")

p_jun_cmb_epi_endo <- p_jun_cmb_epi_endo +
  xlab(NULL) +
  theme(strip.text = element_text(size = 10))
print(p_jun_cmb_epi_endo)


########################################################## Fig 4F: Leading-edge DE heatmap — antigen presentation cluster (cluster 1)

# Helper: split the space-separated leadingEdge string into a named list of gene vectors
get_leading_edge <- function(df) {
  genes <- sapply(strsplit(df$leadingEdge, "\\s+"), `[`)
  names(genes) <- df$pathway
  return(genes)
}

# Helper: load fgsea CSV, filter by pval and NES direction, return top-N rows
read_df <- function(f_path, direction = "up", top_n = 20) {
  go_df <- read.csv(f_path)
  go_df <- go_df[go_df$pval <= 0.05, ]
  if (direction == "up") {
    go_df_top <- go_df[go_df$NES > 0, ]
    go_df_top <- go_df_top[order(go_df_top$NES, decreasing = TRUE), ]
  }
  if (direction == "down") {
    go_df_top <- go_df[go_df$NES < 0, ]
    go_df_top <- go_df_top[order(go_df_top$NES, decreasing = FALSE), ]
  }
  go_df_top <- head(go_df_top, n = top_n)
  go_df_top$pathway <- factor(go_df_top$pathway, levels = unique(go_df_top$pathway))
  return(go_df_top)
}

# Helper: return the union of leading-edge genes for all pathways matching a keyword
get_leading_for_fgsea_pathway <- function(path, pathway, dir = "up") {
  fg_df <- read_df(path, direction = dir)
  fg_df$pathway <- gsub(pattern = "_",       replacement = " ", fg_df$pathway)
  fg_df$pathway <- gsub(pattern = "GOBP",    replacement = "",  fg_df$pathway)
  fg_df$pathway <- gsub(pattern = "HALLMARK", replacement = "", fg_df$pathway)
  pw_set       <- fg_df[grepl(pathway, fg_df$pathway), ]
  anti_leading <- get_leading_edge(pw_set)
  anti_leading <- Reduce(union, anti_leading)
  return(anti_leading)
}

# Helper: load DE results CSV, subset to gene_set, return avg_log2FC + fdr long-format frame
get_de_genes <- function(path, gene_set, name, dir = "up", logfc = 0) {
  DEG <- read.csv(path)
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

# fgsea file paths for Fig 4F and 4G (same files, re-declared for clarity in this section)
endo_fgsea_path     <- "/restricted/projectnb/chengcancer/Chathura/projects/Chp_231011/analysis/chp_mic_removed/diff_exp_241006/sc_methods/fgesa_analysis/ENDO_GOBP_HALLMARK.gmt_fdr_fgseaRes_fc_rank_fgseaRes.csv"
art_endo_fgsea_path <- "/restricted/projectnb/chengcancer/Chathura/projects/Lepto_231112/new_analysis_240301/harmony_correction/diff_exp_241006/sc_methods/fgesa_analysis/art_endo_GOBP_HALLMARK.gmt_fdr_fgseaRes_fc_rank_fgseaRes.csv"
cap_endo_fgsea_path <- "/restricted/projectnb/chengcancer/Chathura/projects/Lepto_231112/new_analysis_240301/harmony_correction/diff_exp_241006/sc_methods/fgesa_analysis/cap_endo_GOBP_HALLMARK.gmt_fdr_fgseaRes_fc_rank_fgseaRes.csv"
vein_endo_fsea_path <- "/restricted/projectnb/chengcancer/Chathura/projects/Lepto_231112/new_analysis_240301/harmony_correction/diff_exp_241006/sc_methods/fgesa_analysis/vein_endo_GOBP_HALLMARK.gmt_fdr_fgseaRes_fc_rank_fgseaRes.csv"

# MAST Wilcoxon DE result paths
endo_de_path      <- "/restricted/projectnb/chengcancer/Chathura/projects/Chp_231011/analysis/chp_mic_removed/diff_exp_241006/sc_methods/wilcox_chp_only.RDS.ENDO0.1_fil_no_cnge_als.MASTres.txt"
art_endo_de_path  <- "/restricted/projectnb/chengcancer/Chathura/projects/Lepto_231112/new_analysis_240301/harmony_correction/diff_exp_241006/sc_methods/wilcox_merged.RDS.art_endo0.1_fil_no_cnge_als.MASTres.txt"
cap_endo_de_path  <- "/restricted/projectnb/chengcancer/Chathura/projects/Lepto_231112/new_analysis_240301/harmony_correction/diff_exp_241006/sc_methods/wilcox_merged.RDS.cap_endo0.1_fil_no_cnge_als.MASTres.txt"
vein_endo_de_path <- "/restricted/projectnb/chengcancer/Chathura/projects/Lepto_231112/new_analysis_240301/harmony_correction/diff_exp_241006/sc_methods/wilcox_merged.RDS.vein_endo0.1_fil_no_cnge_als.MASTres.txt"

# Load fgsea results for all four endothelial subtypes
endo_df <- read.csv(endo_fgsea_path); endo_df["ct"] <- "endo"
art_df  <- read.csv(art_endo_fgsea_path); art_df["ct"] <- "art"
cap_df  <- read.csv(cap_endo_fgsea_path); cap_df["ct"] <- "cap"
vein_df <- read.csv(vein_endo_fsea_path); vein_df["ct"] <- "vein"

cmb_endo <- rbind(endo_df, art_df, cap_df, vein_df)

# Retrieve pathways from cluster 1 (antigen presentation cluster) from the saved ordering file
#GOBP_ANTIGEN_PROCESSING_AND_PRESENTATION_OF_PEPTIDE_OR_POLYSACCHARIDE_ANTIGEN_VIA_MHC_CLASS_II
#GOBP_ANTIGEN_PROCESSING_AND_PRESENTATION_OF_EXOGENOUS_ANTIGEN
cluster_df <- read.csv("/restricted/projectnb/chengcancer/Chathura/projects/ALS_figures_new2_250714/fig4_fgsea/endo_orderd_named.csv")
anti <- cluster_df[cluster_df$clus == 1, ]$pathways

# Diagnostic: print pathways as pipe-separated string (not assigned — for inspection only)
gsub(",", "|", anti)

# Extract leading-edge genes from each cell type for cluster 1 pathways
endo_df       <- read.csv(endo_fgsea_path)
endo_pw       <- endo_df[endo_df$pathway %in% anti, ]
endo_pw_genes <- unique(unlist(strsplit(endo_pw$leadingEdge, " ")))

art_endo_df       <- read.csv(art_endo_fgsea_path)
art_endo_pw       <- art_endo_df[art_endo_df$pathway %in% anti, ]
art_endo_pw_genes <- unique(unlist(strsplit(art_endo_pw$leadingEdge, " ")))

cap_endo_df       <- read.csv(cap_endo_fgsea_path)
cap_endo_pw       <- cap_endo_df[cap_endo_df$pathway %in% anti, ]
cap_endo_pw_genes <- unique(unlist(strsplit(cap_endo_pw$leadingEdge, " ")))

vein_endo_df       <- read.csv(vein_endo_fsea_path)
vein_endo_pw       <- vein_endo_df[vein_endo_df$pathway %in% anti, ]
vein_endo_pw_genes <- unique(unlist(strsplit(vein_endo_pw$leadingEdge, " ")))

# Union of leading-edge genes across all four cell types for this cluster
mhc_genes         <- unique(c(endo_pw_genes, art_endo_pw_genes, cap_endo_pw_genes, vein_endo_pw_genes))
total_anti_leading <- mhc_genes

# Retrieve DE log2FC and FDR for the leading-edge gene set in each cell type
endo_de  <- get_de_genes(endo_de_path,     total_anti_leading, "endo", "down")
art_de   <- get_de_genes(art_endo_de_path,  total_anti_leading, "art",  "down")
cap_de   <- get_de_genes(cap_endo_de_path,  total_anti_leading, "cap",  "down")
vein_de  <- get_de_genes(vein_endo_de_path, total_anti_leading, "vein", "down")

concat_de <- bind_rows(endo_de, art_de, cap_de, vein_de)

library(tidyr)
library(readxl)

# Pivot avg_log2FC to wide matrix: rows = genes, columns = cell types
concat_de_sel <- concat_de %>% select(-fdr)
df_wide <- concat_de_sel %>%
  pivot_wider(names_from = ct, values_from = avg_log2FC) %>%
  column_to_rownames("genes")

df_wide[is.na(df_wide)] <- 0
cell_size <- unit(5, "pt")

# Pivot FDR to matching wide matrix for significance star overlay
concat_de_fdr <- concat_de %>% select(-avg_log2FC)
df_wide_fdr <- concat_de_fdr %>%
  pivot_wider(names_from = ct, values_from = fdr) %>%
  column_to_rownames("genes")

# Align FDR rows to log2FC row order
wide_de_fdr <- df_wide_fdr[match(rownames(df_wide), rownames(df_wide_fdr)), ]

# Keep only genes that are significant (FDR < 0.05) in at least 2 cell types
de_columns  <- c("endo", "art", "cap", "vein")
wide_de_fdr <- wide_de_fdr %>%
  filter(rowSums(across(all_of(de_columns), ~ .x < 0.05), na.rm = TRUE) >= 2)

wide_de_fdr[is.na(wide_de_fdr)] <- 1

# Filter log2FC matrix to the same set of significant genes
df_wide <- df_wide[rownames(df_wide) %in% rownames(wide_de_fdr), ]

df_wide$Genes <- rownames(df_wide)

# Select top 30 genes by mean |log2FC| across all four cell types
df_joined <- df_wide %>%
  rowwise() %>%
  mutate(abs_mean = mean(abs(c_across(c(endo,art,cap,vein))), na.rm = TRUE)) %>%
  ungroup() %>%  # ungroup after rowwise
  slice_max(abs_mean, n = 30)


# Convert to plain data.frame and use gene names as rownames
df_joined_new <- as.data.frame(df_joined)
rownames(df_joined_new) <- df_joined$Genes
rownames(df_joined_new) <- df_joined_new$Genes  # redundant but explicit
df_joined_new$Genes    <- NULL   # remove character column (now in rownames)
df_joined_new$abs_mean <- NULL   # remove ranking auxiliary column

# Align FDR matrix rows to match the final top-30 gene order
wide_de_fdr <- wide_de_fdr[rownames(wide_de_fdr) %in% rownames(df_joined_new),]
wide_de_fdr <- wide_de_fdr[rownames(df_joined_new), , drop = FALSE]

# Diverging blue–white–red color scale centered at 0 for log2FC
f1 = colorRamp2(
  c(-1.5, -1, 0, 1, 1.5),
  c("#729BE8", "#A0B8F0", "white", "#F0A3B0", "#E76B88")
)
cell_size <- unit(8, "pt")

# Top annotation: color-code columns by Lepto ENDO subtype (all four: endo, art, cap, vein)
col_colors_lepto <- c("#8DD3C7","#FCCDE5","#80B1D3","#B3DE69")
names(col_colors_lepto) <- c("endo", "art", "cap","vein")
ha_lepto <- HeatmapAnnotation(
  Group = c("endo", "art", "cap","vein"),
  col = list(Group = col_colors_lepto),
  show_annotation_name = FALSE,
  show_legend = FALSE,
  simple_anno_size = unit(4, "mm")
)

# Enforce consistent column order across heatmap body and FDR overlay matrix
wide_de_fdr  <- wide_de_fdr[c("endo", "art", "cap","vein")]
df_joined_new <- df_joined_new[, c("endo", "art", "cap","vein")]

# Build Fig 4F heatmap: IFN-γ leading-edge DE genes across Lepto ENDO subtypes
# cell_fun overlays FDR significance stars (* p<0.05, ** p<0.01, *** p<0.001)
new_heat_bbb <- Heatmap(as.matrix(df_joined_new),
                        name = "Log2 FC",          # legend title
                        cluster_rows    = FALSE,
                        cluster_columns = FALSE,
                        show_row_names    = TRUE,
                        show_column_names = TRUE,
                        top_annotation  = ha_lepto,
                        col             = f1,
                        row_names_gp    = grid::gpar(fontsize = 5),
                        rect_gp         = gpar(col = "gray", lwd = 1),
                        width  = ncol(df_joined_new) * cell_size,
                        height = nrow(df_joined_new) * cell_size,

                        # Overlay FDR significance stars on each cell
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

# Preview in interactive session
lgd = Legend(col_fun = f1, title = "log2fc")
draw(new_heat_bbb, heatmap_legend_side = "bottom", annotation_legend_side = "bottom")

# Save Fig 4F to SVG
svg("new_p_ifng_092525.svg", width = 10, height = 10)
draw(new_heat_bbb, heatmap_legend_side = "right", annotation_legend_side = "left")
dev.off()

#################################### Fig 4G — Cell junction DE heatmap (cluster 13) ####
# Same pipeline as Fig 4F but for fgsea cluster 13 (GOBP cell junction / adhesion pathways).
# Only Lepto art/cap/vein subtypes are used; ChP endo is intentionally excluded because
# cell-junction pathway enrichment was not significant in the ChP ENDO subtype.
# Output: new_p_cell_jun_adh_092525.svg

# Re-declare fgsea result paths (same files as Fig 4F; re-assigned here for clarity)
endo_fgsea_path    <- "/restricted/projectnb/chengcancer/Chathura/projects/Chp_231011/analysis/chp_mic_removed/diff_exp_241006/sc_methods/fgesa_analysis/ENDO_GOBP_HALLMARK.gmt_fdr_fgseaRes_fc_rank_fgseaRes.csv"
art_endo_fgsea_path <- "/restricted/projectnb/chengcancer/Chathura/projects/Lepto_231112/new_analysis_240301/harmony_correction/diff_exp_241006/sc_methods/fgesa_analysis/art_endo_GOBP_HALLMARK.gmt_fdr_fgseaRes_fc_rank_fgseaRes.csv"
cap_endo_fgsea_path <- "/restricted/projectnb/chengcancer/Chathura/projects/Lepto_231112/new_analysis_240301/harmony_correction/diff_exp_241006/sc_methods/fgesa_analysis/cap_endo_GOBP_HALLMARK.gmt_fdr_fgseaRes_fc_rank_fgseaRes.csv"
vein_endo_fsea_path <- "/restricted/projectnb/chengcancer/Chathura/projects/Lepto_231112/new_analysis_240301/harmony_correction/diff_exp_241006/sc_methods/fgesa_analysis/vein_endo_GOBP_HALLMARK.gmt_fdr_fgseaRes_fc_rank_fgseaRes.csv"

# Re-declare MAST DE result paths for Lepto subtypes
endo_de_path    <- "/restricted/projectnb/chengcancer/Chathura/projects/Chp_231011/analysis/chp_mic_removed/diff_exp_241006/sc_methods/wilcox_chp_only.RDS.ENDO0.1_fil_no_cnge_als.MASTres.txt"
art_endo_de_path  <- "/restricted/projectnb/chengcancer/Chathura/projects/Lepto_231112/new_analysis_240301/harmony_correction/diff_exp_241006/sc_methods/wilcox_merged.RDS.art_endo0.1_fil_no_cnge_als.MASTres.txt"
cap_endo_de_path  <- "/restricted/projectnb/chengcancer/Chathura/projects/Lepto_231112/new_analysis_240301/harmony_correction/diff_exp_241006/sc_methods/wilcox_merged.RDS.cap_endo0.1_fil_no_cnge_als.MASTres.txt"
vein_endo_de_path <- "/restricted/projectnb/chengcancer/Chathura/projects/Lepto_231112/new_analysis_240301/harmony_correction/diff_exp_241006/sc_methods/wilcox_merged.RDS.vein_endo0.1_fil_no_cnge_als.MASTres.txt"

# Load all four fgsea results and tag with cell-type label
endo_df <- read.csv(endo_fgsea_path);  endo_df["ct"] <- "endo"
art_df  <- read.csv(art_endo_fgsea_path); art_df["ct"]  <- "art"
cap_df  <- read.csv(cap_endo_fgsea_path); cap_df["ct"]  <- "cap"
vein_df <- read.csv(vein_endo_fsea_path); vein_df["ct"] <- "vein"
cmb_endo <- rbind(endo_df, art_df, cap_df, vein_df)   # combined (used for reference)

# Retrieve pathway names belonging to fgsea cluster 13 (cell junction / adhesion)
# Commented-out lines show an alternative filter for JUNCTION|ADHESION substrings
cluster_df <- read.csv("/restricted/projectnb/chengcancer/Chathura/projects/ALS_figures_new2_250714/fig4_fgsea/endo_orderd_named.csv")
#anti <- cluster_df[cluster_df$clus==13,]
#anti <- anti[grepl("JUNCTION|ADHESION", anti$pathways),]
anti <- cluster_df[cluster_df$clus == 13, ]$pathways   # all cluster-13 pathway names
gsub(",", "|", anti)   # diagnostic: print as pipe-separated string (not saved)

# Extract leading-edge genes for each Lepto subtype from cluster-13 pathways
endo_df       <- read.csv(endo_fgsea_path)
endo_pw       <- endo_df[endo_df$pathway %in% anti, ]
endo_pw_genes <- unique(unlist(strsplit(endo_pw$leadingEdge, " ")))

art_endo_df       <- read.csv(art_endo_fgsea_path)
art_endo_pw       <- art_endo_df[art_endo_df$pathway %in% anti, ]
art_endo_pw_genes <- unique(unlist(strsplit(art_endo_pw$leadingEdge, " ")))

cap_endo_df       <- read.csv(cap_endo_fgsea_path)
cap_endo_pw       <- cap_endo_df[cap_endo_df$pathway %in% anti, ]
cap_endo_pw_genes <- unique(unlist(strsplit(cap_endo_pw$leadingEdge, " ")))

vein_endo_df       <- read.csv(vein_endo_fsea_path)
vein_endo_pw       <- vein_endo_df[vein_endo_df$pathway %in% anti, ]
vein_endo_pw_genes <- unique(unlist(strsplit(vein_endo_pw$leadingEdge, " ")))

# Union of leading-edge genes across art/cap/vein (endo excluded for this panel)
mhc_genes          <- unique(c(art_endo_pw_genes, cap_endo_pw_genes, vein_endo_pw_genes))
total_anti_leading <- mhc_genes

# Retrieve DE results filtered to leading-edge gene union (downregulated direction)
# endo_de excluded: ChP endo not used in this panel
#endo_de <- get_de_genes(endo_de_path, total_anti_leading, "endo", "down")
art_de  <- get_de_genes(art_endo_de_path,  total_anti_leading, "art",  "down")
cap_de  <- get_de_genes(cap_endo_de_path,  total_anti_leading, "cap",  "down")
vein_de <- get_de_genes(vein_endo_de_path, total_anti_leading, "vein", "down")

# Combine art/cap/vein DE results into one long-format table
concat_de <- bind_rows(art_de, cap_de, vein_de)

library(tidyr)
library(readxl)

# Pivot log2FC to wide format (genes × cell types)
concat_de_sel <- concat_de %>% select(-fdr)
df_wide <- concat_de_sel %>%
  pivot_wider(names_from = ct, values_from = avg_log2FC) %>%
  column_to_rownames("genes")
df_wide[is.na(df_wide)] <- 0   # fill NA (gene absent in that cell type) with 0
cell_size <- unit(5, "pt")

# Pivot FDR to wide format — same gene × cell-type structure
concat_de_fdr <- concat_de %>% select(-avg_log2FC)
df_wide_fdr <- concat_de_fdr %>%
  pivot_wider(names_from = ct, values_from = fdr) %>%
  column_to_rownames("genes")

# Align FDR matrix row order to log2FC matrix
wide_de_fdr <- df_wide_fdr[match(rownames(df_wide), rownames(df_wide_fdr)), ]

# Keep only genes significant (FDR < 0.05) in at least one of art/cap/vein
de_columns  <- c("art", "cap", "vein")
wide_de_fdr <- wide_de_fdr %>%
  filter(rowSums(across(all_of(de_columns), ~ .x < 0.05), na.rm = TRUE) >= 1)
wide_de_fdr[is.na(wide_de_fdr)] <- 1   # treat missing FDR as non-significant

# Filter log2FC matrix to significant genes
df_wide <- df_wide[rownames(df_wide) %in% rownames(wide_de_fdr), ]
df_wide$Genes <- rownames(df_wide)

# Select top 30 genes by mean |log2FC| across art/cap/vein
df_joined <- df_wide %>%
  rowwise() %>%
  mutate(abs_mean = mean(abs(c_across(c(art, cap, vein))), na.rm = TRUE)) %>%
  ungroup() %>%
  slice_max(abs_mean, n = 30)

# Finalize matrix: convert to data.frame with gene rownames, drop auxiliary columns
df_joined_new <- as.data.frame(df_joined)
rownames(df_joined_new) <- df_joined$Genes
rownames(df_joined_new) <- df_joined_new$Genes
df_joined_new$Genes    <- NULL
df_joined_new$abs_mean <- NULL

# Align FDR matrix rows to final top-30 gene order
wide_de_fdr <- wide_de_fdr[rownames(wide_de_fdr) %in% rownames(df_joined_new), ]
wide_de_fdr <- wide_de_fdr[rownames(df_joined_new), , drop = FALSE]

# Diverging blue–white–red color scale for log2FC (same as Fig 4F)
f1 = colorRamp2(
  c(-1.5, -1, 0, 1, 1.5),
  c("#729BE8", "#A0B8F0", "white", "#F0A3B0", "#E76B88")
)
cell_size <- unit(8, "pt")

# Top annotation: color-code columns by Lepto subtype (art/cap/vein only)
col_colors_lepto <- c("#FCCDE5", "#80B1D3", "#B3DE69")
names(col_colors_lepto) <- c("art", "cap", "vein")
ha_lepto <- HeatmapAnnotation(
  Group = c("art", "cap", "vein"),
  col   = list(Group = col_colors_lepto),
  show_annotation_name = FALSE,
  show_legend          = FALSE,
  simple_anno_size     = unit(4, "mm")
)

# Enforce consistent column order
wide_de_fdr   <- wide_de_fdr[c("art", "cap", "vein")]
df_joined_new <- df_joined_new[, c("art", "cap", "vein")]

# Build Fig 4G heatmap: cell junction leading-edge DE genes across Lepto art/cap/vein
# cell_fun overlays FDR significance stars (* p<0.05, ** p<0.01, *** p<0.001)
new_heat_bbb <- Heatmap(as.matrix(df_joined_new),
                        name = "Log2 FC",          # legend title
                        cluster_rows    = FALSE,
                        cluster_columns = FALSE,
                        show_row_names    = TRUE,
                        show_column_names = TRUE,
                        top_annotation  = ha_lepto,
                        col             = f1,
                        row_names_gp    = grid::gpar(fontsize = 5),
                        rect_gp         = gpar(col = "gray", lwd = 1),
                        width  = ncol(df_joined_new) * cell_size,
                        height = nrow(df_joined_new) * cell_size,

                        # Overlay FDR significance stars on each cell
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

# Preview in interactive session
lgd = Legend(col_fun = f1, title = "log2fc")
draw(new_heat_bbb, heatmap_legend_side = "bottom", annotation_legend_side = "bottom")

# Save Fig 4G to SVG
svg("new_p_cell_jun_adh_092525.svg", width = 10, height = 10)
draw(new_heat_bbb, heatmap_legend_side = "right", annotation_legend_side = "left")
dev.off()

