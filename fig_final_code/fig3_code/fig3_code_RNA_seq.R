rm(list=ls())

# --- Libraries ---
library(dittoSeq)
library(speckle)

setwd("/restricted/projectnb/chengcancer/Chathura/projects/ALS_figures_new2_250714/fig_final_code/fig3_code/")

# Load pre-processed microglia Seurat object (Motor Cortex, snRNA-seq)
mic <- readRDS("/restricted/projectnb/chengcancer/Chathura/projects/MicroGlia_231106/analysis/240312_celltyping/Microglia_meta_added_240418/Microglia_meta_added_240418.rds")
mic$celltype2 <- Idents(mic)

###############################################################################################################
## Fig 3A: Microglia subtype marker gene heatmap
###############################################################################################################

# Curated marker genes per microglia subtype
# NOTE: "S110B" is likely a typo for "S100B" (calcium-binding stress marker)
stress <- c("HSP90AA1", "HSP90B1","NLRP3", "S110B", "HSP70")
#inflam TMEM163, CPEB4, CD83, APOE, IL1B, IL15, HIF1A, spp1, LRRK2. clec7a
inflam <- c("TMEM163", "CD83","IL1B", "IL15")
homeo <- c("P2RY12", "MRC1","MERTK", "CXCL12")
ribo <- c("FTL", "FTH1", "RPS27", "RPS11", "RPL19", "RPL23")
neu <- c("NRG3", "NTM", "NCAM1")

# Set subtype factor order for consistent display across all panels
Idents(mic) <- factor(mic$celltype2, levels= c("Homeo_M2_immunosupp","Inflam","Stress","Ribosome","Neu_Sur"))
mic$celltype2 <- factor(mic$celltype2, levels= c("Homeo_M2_immunosupp","Inflam","Stress","Ribosome","Neu_Sur"))

# Combine markers in display order: homeostatic → inflammatory → stress → ribosome → neuronal
markers_micro <- c(homeo,inflam,stress,ribo,neu)
#micro_markers <- Stacked_VlnPlot(Micro,group.by = "celltype2",features = markers_micro,x_lab_rotate = T)

# Compute average expression per subtype, then z-score scale across subtypes (row-wise)
Micro_M_avg <- AverageExpression(mic,features=markers_micro,verbose=F,slot="data")$RNA
Micro_M_scaled <- apply(Micro_M_avg, 1, scale)

write.csv(Micro_M_scaled,"Micro_markers_scaled_heat.csv")

# Diverging color scale: blue = low expression, red = high expression
f1 = colorRamp2(c(-2,-1,0,1,2), c("#4A6FE3", "#8F9DE1","white","#E28699","#D33F6A"))
# Rename rows (subtypes) to publication-friendly labels
#homeostatic microglia, neuronal surveillance microglia, ribosome biogenesis, a stress-related state, and an inflammatory state
rownames(Micro_M_scaled) <- c("Homeostatic","Inflammatory","Stress-related","Ribosome","Neuronal surveillance")
p <- Heatmap(t(Micro_M_scaled),name="Average Marker Exp Lepto",col = f1,
             clustering_method_columns = "ward.D2",cluster_rows = F,cluster_columns = F,row_names_gp = grid::gpar(fontsize = 9))

###############################################################################################################
## Fig 3B: Microglia subtype UMAP
###############################################################################################################

# Color palette for microglia subtypes (consistent across all fig3 panels)
umap_mic_c  <- c("Stress" = "#F38674", "Homeo_M2_immunosupp" = "#FFB563","Ribosome"="#F7C6D3","Inflam"="#FFF1AF","Neu_Sur"= '#A680B8')

# Extract UMAP coordinates; attach subtype labels; shuffle rows to avoid overplotting bias
embDF=as.data.frame(mic@reductions$umap@cell.embeddings)
embDF$celltype=mic@meta.data[rownames(mic@reductions$umap@cell.embeddings),"celltype2"]
embDF=embDF[sample(rownames(embDF)),]

#write.csv(embDF,"Micro_umap_emb.csv")
p_umap_micro <- ggplot(embDF,aes(x=UMAP_1,y=UMAP_2))+
  geom_point(size=0.35,aes(colour = celltype))+scale_colour_manual(values = umap_mic_c)+
  theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank(),panel.background = element_blank(), axis.line = element_line(colour = "black"))+
  guides(colour = guide_legend(override.aes = list(size=4)))+theme(legend.key = element_rect(fill = "transparent", colour = "transparent"))

###############################################################################################################
## Fig 3C: Microglia subtype proportion (ALS vs CTL)
###############################################################################################################

# Run propeller to statistically test for proportion changes between ALS and CTL
mic_prop <- propeller(clusters = mic$celltype2, sample = mic$sample_condition, group = mic$disease)
p_mic_prop <- plotCellTypeProps(clusters=mic$celltype2, sample= mic$disease)

# Custom version of plotCellTypeProps that returns the underlying data frame
# (the built-in version only plots; this allows manual ggplot customization below)
plotCellTypeProps2 <- function(x=NULL, clusters=NULL, sample=NULL)
{
  if(is.null(x) & is.null(sample) & is.null(clusters))
    stop("Please provide either a SingleCellExperiment object or Seurat
          object with required annotation metadata, or explicitly provide
          clusters and sample information")
  
  if((is.null(clusters) | is.null(sample)) & !is.null(x)){
    # Extract cluster, sample and group info from SCE object
    if(is(x,"SingleCellExperiment"))
      y <- .extractSCE(x)
    
    # Extract cluster, sample and group info from Seurat object
    if(is(x,"Seurat"))
      y <- .extractSeurat(x)
    
    clusters <- y$clusters
    sample <- y$sample
  }
  
  prop.list <- getTransformedProps(clusters, sample)
  
  Proportions <- as.vector(t(prop.list$Proportions))
  Samples <- rep(colnames(prop.list$Proportions), nrow(prop.list$Proportions))
  Clusters <- rep(rownames(prop.list$Proportions),
                  each=ncol(prop.list$Proportions))
  
  plotdf <- data.frame(Samples=Samples, Clusters=Clusters,
                       Proportions=Proportions)
  
  ggplot(plotdf,aes(x=Samples,y=Proportions,fill=Clusters)) +
    geom_bar(stat="identity") +
    theme(axis.text.x = element_text(size=12),
          axis.text.y = element_text(size=12),
          axis.title = element_text(size=14),
          legend.text = element_text(size=12),
          legend.title = element_text(size=14))
  
  return(plotdf)
  
}
# Get proportion data frame using custom function for manual plotting
p_mic_prop_df <- plotCellTypeProps2(clusters=mic$celltype2, sample= mic$disease)

# Ensure CTL appears before ALS on the x-axis
p_mic_prop_df$Samples <- factor(
  p_mic_prop_df$Samples,
  levels = c("CTL", "ALS")
)
clus_col  <- c("Stress" = "#F38674", "Homeo_M2_immunosupp" = "#FFB563","Ribosome"="#F7C6D3","Inflam"="#FFF1AF","Neu_Sur"= '#A680B8')

# Stacked bar chart of subtype proportions per condition
p_mic_prop <- ggplot(p_mic_prop_df, aes(x = Samples, y = Proportions, fill = Clusters)) +
  geom_bar(stat = "identity") +
  scale_fill_manual(values = clus_col) +
  theme(
    axis.text.x = element_text(size = 12),
    axis.text.y = element_text(size = 12),
    axis.title = element_text(size = 14),
    legend.text = element_text(size = 12),
    legend.title = element_text(size = 14)
  )

# Manually annotate propeller-significant subtypes with stars
# y positions correspond to approximate cumulative proportion for each subtype
x_positions_cat <- c("ALS","ALS") # X-coords for each star
y_positions_cat <- c(0.9,       0.6)    # Y-coords for each star
star_labels_cat <- c("*",      "*")    # Labels for each star
star_size <- 8
star_color <- "black"

p_mic_prop <- p_mic_prop +
  annotate(
    geom = "text",
    x = x_positions_cat,
    y = y_positions_cat,
    label = star_labels_cat,
    size = star_size,
    colour = star_color,
    fontface = "bold"
  )+theme(
    #legend.position="none",
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    panel.background = element_blank(),
    axis.title.x=element_blank(),
    axis.line.x = element_line(colour = "black",linewidth = 0.5,linetype = "solid"),
    axis.line.y = element_line(colour = "black",linewidth = 0.5,linetype = "solid"),
    axis.text.x = element_text(angle=90, hjust=1)
)


###############################################################################################################
## Fig 3D: Microglia fgsea pathway heatmap (NES × -log2(padj) across subtypes)
###############################################################################################################

# Load combined GOBP + HALLMARK GMT file for Jaccard-based pathway clustering
hu_gmt_f <- "/restricted/projectnb/chengcancer/Chathura/projects/gmt_files/new_gmt/GOBP_HALLMARK.gmt"
hu_gmt <- parse_gmt_file (hu_gmt_f)
top_n = 25  # top N most significant pathways per subtype per direction

# fgsea result file paths for each microglia subtype
# Neu_Sur excluded from this heatmap (too few DE genes for reliable enrichment)
homeo <- "/restricted/projectnb/chengcancer/Chathura/projects/MicroGlia_231106/analysis/240312_celltyping/diff_exp_240619/sc_methods/fgesa_analysis/Homeo_M2_immunosupp_GOBP_HALLMARK.gmt_fdr_fgseaRes_fc_rank_fgseaRes.csv"
inflam <- "/restricted/projectnb/chengcancer/Chathura/projects/MicroGlia_231106/analysis/240312_celltyping/diff_exp_240619/sc_methods/fgesa_analysis/Inflam_GOBP_HALLMARK.gmt_fdr_fgseaRes_fc_rank_fgseaRes.csv"
ribo <- "/restricted/projectnb/chengcancer/Chathura/projects/MicroGlia_231106/analysis/240312_celltyping/diff_exp_240619/sc_methods/fgesa_analysis/Ribosome_GOBP_HALLMARK.gmt_fdr_fgseaRes_fc_rank_fgseaRes.csv"
stress <- "/restricted/projectnb/chengcancer/Chathura/projects/MicroGlia_231106/analysis/240312_celltyping/diff_exp_240619/sc_methods/fgesa_analysis/Stress_GOBP_HALLMARK.gmt_fdr_fgseaRes_fc_rank_fgseaRes.csv"
#neuron <- "/restricted/projectnb/chengcancer/Chathura/projects/MicroGlia_231106/analysis/240312_celltyping/diff_exp_240619/sc_methods/fgesa_analysis/Neu_Sur_GOBP_HALLMARK.gmt_fdr_fgseaRes_fc_rank_fgseaRes.csv"

# Load each fgsea result and tag with cell type and region labels
homeo_df <- read.csv(homeo)
homeo_df["cell_type"] = "Homeo"
homeo_df["region"] = "Mic"

inflam_df <- read.csv(inflam)
inflam_df["cell_type"] = "Inflam"
inflam_df["region"] = "Mic"

ribo_df <- read.csv(ribo)
ribo_df["cell_type"] <- "Ribo"
ribo_df["region"] = "Mic"

stress_df <- read.csv(stress)
stress_df["cell_type"] = "Stress"
stress_df["region"] = "Mic"

#neuron_df <- read.csv(neuron)
#neuron_df["cell_type"] = "Nur"
#neuron_df["region"] = "Mic"

# Combine all 4 subtypes into one data frame for clustering
human_df <- rbind(homeo_df,inflam_df,ribo_df,stress_df)

cell_types <- unique(human_df$cell_type)

# Select top N downregulated and upregulated pathways per microglia subtype
chp_top_n_down <- human_df %>%
  filter(padj <= 0.05,NES<0,region == "Mic") %>%
  filter(str_detect(pathway, "GOBP|KEGG|HALLMARK"))%>%
  mutate(n_leadingEdge = str_count(leadingEdge, "\\S+")) %>%
  group_by(cell_type) %>%
  slice_min(order_by = padj, n = top_n, with_ties = FALSE) %>%
  ungroup()

chp_top_n_up <- human_df %>%
  filter(padj <= 0.05,NES>0,region == "Mic") %>%
  filter(str_detect(pathway, "GOBP|KEGG|HALLMARK"))%>%
  mutate(n_leadingEdge = str_count(leadingEdge, "\\S+")) %>%
  group_by(cell_type) %>%
  slice_min(order_by = padj, n = top_n, with_ties = FALSE) %>%
  ungroup()

cmb_hu <- rbind(chp_top_n_up,chp_top_n_down)

# Cluster pathways by Jaccard gene-set similarity; cut_height=0.95 merges very similar pathways
hu_fin_Df2 <- perform_global_pathway_clustering_with_cut_padj_nes(cmb_hu,hu_gmt,cut_height = 0.95,use = "pval")

cell_types <- unique(cmb_hu$cell_type)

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

# Extract Mic-region NES matrix and cluster membership vector
hu_fi_chp <- as.data.frame(list_transformed$Mic$transformed_mat)
hu_fi_chp_cls <-list_transformed$Mic$cluster_vector

# Append region suffix to column names
colnames(hu_fi_chp) <- paste0(colnames(hu_fi_chp), "_Mic")

cmb <- bind_cols(hu_fi_chp)
cmb$cluster <- hu_fi_chp_cls[rownames(cmb)]
cmb_fil <- cmb

clus_df <- as.data.frame(hu_fi_chp_cls)

# Filter to clusters with more than 2 pathways (removes singletons/pairs that are too small to display)
clus_df <- clus_df %>%
  mutate(cell_id = rownames(clus_df)) %>%
  group_by(hu_fi_chp_cls) %>%
  filter(n() > 2) %>%
  ungroup()
rownames(clus_df) <- clus_df$cell_id

# Align NES matrix and cluster vector to filtered pathway set
hu_fi_chp <- hu_fi_chp[match(clus_df$cell_id, rownames(hu_fi_chp)), , drop = FALSE]
hu_fi_chp_cls <-  hu_fi_chp_cls[hu_fi_chp_cls %in% clus_df$hu_fi_chp_cls ]

# Attach cluster column; load manually curated pathway label annotations
order_merged <- cbind(hu_fi_chp,hu_fi_chp_cls)
names_added_df <- read.csv("mic_clus_annotation_wi_names.csv")


# Filter the full fgsea results to only the pathways retained after cluster size filtering
human_df_fil <- human_df %>% filter(pathway  %in% rownames(order_merged))
# Create a combined cell-type + region identifier for column naming
human_df_fil$ct_tissue <- paste0(human_df_fil$cell_type,"_",human_df_fil$region)
human_df_fil$log2pval <- -log2(human_df_fil$padj + 1e-300)
# Composite enrichment score: NES × –log2(padj); captures direction and significance
human_df_fil$nes_padj <- human_df_fil$log2pval*human_df_fil$NES

# Pivot to wide format: rows = pathways, columns = ct_tissue combinations, values = composite score
human_df_fil_wide <- human_df_fil %>%
  select(pathway, ct_tissue, nes_padj) %>%
  pivot_wider(
    names_from = ct_tissue,
    values_from = nes_padj,
    values_fill = 0
  )

# Separate wide matrix for –log2(padj) only (used for significance overlays)
human_df_fil_wide_padj <- human_df_fil %>%
  select(pathway, ct_tissue, log2pval) %>%
  pivot_wider(
    names_from = ct_tissue,
    values_from = log2pval,
    values_fill = 0
  )

# Separate wide matrix for raw NES (used for direction-only display)
human_df_fil_wide_nes <- human_df_fil %>%
  select(pathway, ct_tissue, NES) %>%
  pivot_wider(
    names_from = ct_tissue,
    values_from = NES,
    values_fill = 0
  )

# Suffix column names so all three matrices can be joined without name collision
colnames(human_df_fil_wide) <- paste0(colnames(human_df_fil_wide), "_padj_nes")
colnames(human_df_fil_wide_padj) <- paste0(colnames(human_df_fil_wide_padj), "_padj2")
colnames(human_df_fil_wide_nes) <- paste0(colnames(human_df_fil_wide_nes), "_nes")

# Merge all three score types into a single wide data frame keyed on pathway
concat_df <-  human_df_fil_wide %>%
  inner_join(human_df_fil_wide_padj, by = c("pathway_padj_nes" = "pathway_padj2")) %>%
  inner_join(human_df_fil_wide_nes, by = c("pathway_padj_nes" = "pathway_nes"))

# Align the merged score columns to the cluster-ordered pathway rows in order_merged
df_merged <- NULL
df_merged <- cbind(
  order_merged,
  concat_df[match(rownames(order_merged), concat_df$pathway_padj_nes), , drop = FALSE]
)
order_merged <- df_merged

# Diverging blue-white-red color scale for NES heatmap body
col_fun <- colorRamp2(
  c(-2,-1.5,-1,-0.5, 0, 0.5, 1, 1.5, 2),
  c("#4A6FA5", "#5F84BD", "#7A9AD1", "#A6BDE6", "#FFFFFF",
    "#E6A6A6", "#D17A7A", "#BD5F5F", "#A54A4A")
)

library(ComplexHeatmap)
library(circlize)

library(RColorBrewer)

# Generate evenly-spaced HCL colors for each Jaccard cluster ID in the row annotation
library(colorspace)
cluster_ids <- sort(unique(na.omit(hu_fi_chp_cls)))
n_colors <- length(cluster_ids)
cluster_colors <- setNames(
  hcl(h = seq(15, 375, length = n_colors + 1)[1:n_colors], c = 90, l = 50),
  cluster_ids
)

library(scales)

# Preview cluster colors in a color swatch (sanity check before heatmap drawing)
show_col(cluster_colors, labels = TRUE, borders = "white")

pathway_labels <- rownames(hu_fi_chp)
# row_anno: dense annotation showing all pathway labels as small text (for QC/exploration)
row_anno <- rowAnnotation(

  Cluster = anno_simple(hu_fi_chp_cls, col = cluster_colors),

  Pathways = anno_text(
    names_added_df$X.1,
    just = "left",
    gp = gpar(fontsize = 5)
  ),

  gap = unit(3, "mm"),

  #width = unit(5, "mm")
  annotation_name_side = "top", # Put titles "Cluster", "Pathway" on top
  annotation_name_gp = gpar(fontsize = 10, fontface = "bold")
)

# row_anno2: sparser annotation using anno_mark to draw leader lines only for
# non-empty curated labels — avoids overplotting in the final figure
valid_idx <- which(names_added_df$X.1 != "" & !is.na(names_added_df$X.1))
valid_labels <- names_added_df$X.1[valid_idx]

row_anno2 <- rowAnnotation(
  Cluster = anno_simple(hu_fi_chp_cls, col = cluster_colors),

  Pathways = anno_mark(
    at = valid_idx,             # positions of non-empty labels
    labels = valid_labels,      # only non-empty labels
    labels_gp = gpar(fontsize = 8),
    link_width = unit(2, "mm"),
    link_gp = gpar(lty = 1, col = "black")
  ),

  gap = unit(3, "mm"),
  annotation_name_side = "top",
  annotation_name_gp = gpar(fontsize = 10, fontface = "bold")
)

# Color palette for microglia subtypes (used elsewhere for consistency)
umap_mic_c  <- c("Stress" = "#F38674", "Homeo_M2_immunosupp" = "#FFB563","Ribosome"="#F7C6D3","Inflam"="#FFF1AF","Neu_Sur"= '#A680B8')

# Top annotation color bar labeling each column by microglia subtype
col_colors_lepto <- c("#FFB563", "#FFF1AF","#FCCDE5","#F38674")
names(col_colors_lepto) <- c("Homeo_Mic","Inflam_Mic", "Ribo_Mic","Stress_Mic")

ha_chp <- HeatmapAnnotation(
  Group =c("Homeo_Mic","Inflam_Mic", "Ribo_Mic","Stress_Mic"),
  col = list(Group = col_colors_lepto),
  show_annotation_name = FALSE,
  show_legend = FALSE,
  simple_anno_size = unit(4, "mm")
)

# Extract the four Mic-subtype NES columns for the heatmap body
#Homeo_Mic Inflam_Mic Ribo_Mic Stress_Mic
hu_fi_chp_nes <- order_merged[,c("Homeo_Mic_nes", "Inflam_Mic_nes", "Ribo_Mic_nes", "Stress_Mic_nes")]

cell_size <- unit(5, "mm")
width  = cell_size * ncol(hu_fi_chp)
height = cell_size * nrow(hu_fi_chp)

n_rows <- nrow(hu_fi_chp)
n_cols <- ncol(hu_fi_chp)

# ht1: compact version without row labels (for quick preview)
ht1 <- Heatmap(
  hu_fi_chp_nes,
  name = "Mic",
  col = col_fun,
  #width = unit(3, "cm"),
  cluster_rows = FALSE,
  cluster_columns = FALSE,
  show_row_names = FALSE,
  show_column_names = TRUE,
  split = clus_df$hu_fi_chp_cls,   # split rows by Jaccard cluster
  right_annotation = row_anno2,
  top_annotation = ha_chp,
  column_names_gp = gpar(fontsize = 10, rot = 90),
  column_title = "Mic",
  border = TRUE,
  #width  = cell_size * n_cols,
  #height = cell_size * n_rows,
  rect_gp = gpar(col = "gray", lwd = 1),
  column_title_gp = gpar(fontsize = 12, fontface = "bold"),
  show_heatmap_legend = T,
  na_col = "white",
  #right_annotation = row_label_annotation
)


ht_list <- ht1

#svg("mic_sub_rm_short3.svg",height = 4,width = 5)
draw(ht_list)
#draw(ht_list, heatmap_legend_side = "left",annotation_legend_side = "right")
dev.off()

# Helper: builds a left rowAnnotation that shows raw pathway names as text
make_left_annotation <- function(merged_df, wrap_width = 20) {
  # Use str_wrap to automatically add newlines to long strings
  wrapped_labels <- rownames(merged_df)

  rowAnnotation(
    Pathway = anno_text(
      wrapped_labels, # Use the new, wrapped labels
      gp = gpar(fontsize = 8, col = "black", fontface = "plain"),
      just = "right",
      location = unit(1, "npc"),
      rot = 0,
      offset = unit(0, "mm")
    )
  )
}

# ht1_full: publication version with left pathway labels and significance star overlay.
# A "*" is drawn in any cell where hu_fi_chp (the composite score) is non-zero,
# indicating that the pathway was significantly enriched in that subtype.
ht1_full <- Heatmap(
  hu_fi_chp_nes,
  name = "Mic",
  col = col_fun,
  #width = unit(3, "cm"),
  cluster_rows = FALSE,
  cluster_columns = FALSE,
  show_row_names = F,
  left_annotation = make_left_annotation(hu_fi_chp),
  show_column_names = TRUE,
  split = clus_df$hu_fi_chp_cls,
  right_annotation = row_anno2,
  top_annotation = ha_chp,
  column_names_gp = gpar(fontsize = 10, rot = 90),
  column_title = "Mic",
  border = TRUE,
  #width  = cell_size * n_cols,
  #height = cell_size * n_rows,
  rect_gp = gpar(col = "gray", lwd = 1),
  column_title_gp = gpar(fontsize = 12, fontface = "bold"),
  show_heatmap_legend = T,
  na_col = "white",
  cell_fun = function(j, i, x, y, w, h, fill) {
    if (!is.na(hu_fi_chp_nes[i, j]) && hu_fi_chp[i, j] != 0) {
      grid.text(
        "*",
        x = x, y = y - unit(0.5, "mm"),
        gp = gpar(fontsize = 6, col = "black")
      )
    }
  }
  #right_annotation = row_label_annotation
)

ht1_full_list <- ht1_full

# Save Fig 3D final heatmap to SVG
svg("mic_sub_full_nes.svg",height = 8,width = 10)
draw(ht1_full_list)
#draw(ht_list, heatmap_legend_side = "left",annotation_legend_side = "right")
dev.off()
###################################### Fig3 E GO enrichment of hdWGCNA Modules

# Load microglia hdWGCNA Seurat object (contains enrichr results stored in @misc)
seu <- readRDS("/restricted/projectnb/chengcancer/Chathura/projects/ALS_figures_new2_250714/fig3_atac_go/hcwcgna/homo_hdWGCNA_object.rds")
wgcna_name <- seu@misc$active_wgcna
# enrichr_table stores GO/pathway enrichment results for every WGCNA module
enrichr_table <- seu@misc[[wgcna_name]]$enrichr_table

modules <- seu@misc[[wgcna_name]]$wgcna_modules

# Get all non-grey module names (grey = unclustered genes in WGCNA)
mods <- levels(modules$module)
mods <- mods[mods != 'grey']

# Keep only significant enrichments (padj <= 0.05)
enrichr_df <- subset(enrichr_table, Adjusted.P.value <= 0.05)

# Append the module color to each enrichment row for downstream coloring
mod_colors <- dplyr::select(modules, c(module, color)) %>% dplyr::distinct()
enrichr_df$color <- mod_colors[match(enrichr_df$module, mod_colors$module), 'color']

wrapText <- function(x, len) {
  sapply(x, function(y) paste(strwrap(y, len), collapse = "\n"), USE.NAMES = FALSE)
}

# Top 10 GO:BP terms per module by Combined.Score (used in dot plot and heatmap)
top_terms <- enrichr_df %>%
  subset(db == "GO_Biological_Process_2023" & module %in% mods) %>%
  group_by(module) %>%
  slice_max(order_by=Combined.Score, n=10) %>%
  .$Term

# Top 30 terms per module for export to supplementary table
top_terms_to_exel_sheet <- enrichr_df %>%
  subset(db == "GO_Biological_Process_2023" & module %in% mods) %>%
  group_by(module) %>%
  slice_max(order_by=Combined.Score, n=30) %>%
  .$Term

top30_df <- subset(enrichr_df, Term %in% top_terms_to_exel_sheet)
write.csv(top30_df,"hdwgcna_mic_top30_fgsea_ord.csv")


wrapText <- function(x, len) {
  sapply(x, function(y) paste(strwrap(y, len), collapse = "\n"), USE.NAMES = FALSE)
}



plot_df <- subset(enrichr_df, Term %in% top_terms)
#plot_df <- plot_df %>%

#  filter(Term != "Antigen Processing And Presentation Of Endogenous Peptide Antigen Via MHC Class I Via ER Pathway, TAP-independent (GO:0002486)")

# Strip GO accession numbers from term names (e.g., " (GO:0002486)") for cleaner labels
plot_df <- plot_df %>% mutate(Term = stringr::str_replace(Term, " \\s*\\([^\\)]+\\)", ""))
plot_df$Term <- wrapText(plot_df$Term, 30)

plot_df <- arrange(plot_df, module)
# Fix factor order so y-axis groups terms by module
plot_df$Term <- factor(
  as.character(plot_df$Term),
  levels = unique(as.character(plot_df$Term))
)

# Cap -log(p) at the 75th percentile to prevent a few extreme values from compressing the scale
plot_df$p <- plot_df$Adjusted.P.value
max_p <- quantile(-log(plot_df$p), 0.75)
plot_df$logp <- -log(plot_df$p)
plot_df$logp <- ifelse(plot_df$logp > max_p, max_p, plot_df$logp)

col_fun <- colorRamp2(
  c(0, 50, 100, 150, 200),
  c("#FFFFFF",
    "#F9E0E0", "#F0C3C3", "#E8A7A7", "#DC8F8F"))

# Dot plot: point size = log10(Combined.Score), color = -log(padj) — Fig 3E exploratory view
p <- plot_df  %>%
  ggplot(aes(x=module, y=Term, size=log10(Combined.Score), color=logp)) +
  geom_point() +
  #geom_point(aes(size=p), color=plot_df$color) +
  Seurat::RotatedAxis() +
  ylab('') + xlab('') +
  labs(
    color = bquote("-log"[10]~"(P)"),
    size= bquote("log"[10]~"(Enrich)")
  ) +
  scale_y_discrete(limits=rev) +
  ggtitle("GO_Biological_Process_2023") +
  theme(
    plot.title = element_text(hjust = 0.5),
    axis.line.x = element_blank(),
    axis.line.y = element_blank(),
    axis.text.y = element_text(size = 5),
    panel.border = element_rect(colour = "black", fill = NA, size = 1),
    # Remove grid lines and set background to white
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    panel.background = element_rect(fill = "white")
  )+
  scale_colour_gradient(low="#F0C3C3", high="red")


print(p)

# Convert to wide matrix: rows = GO terms, columns = modules, values = -log(padj)
heatmap_df <- plot_df %>%
  select(Term, module, logp) %>%
  pivot_wider(
    names_from = module,
    values_from = logp,
    values_fill = 0
  )

# set row names
rownames(heatmap_df) <- heatmap_df$Term

# drop Term column and convert to numeric matrix
heatmap_mat <- as.matrix(heatmap_df[,-1])
heatmap_mat <- apply(heatmap_mat, 2, as.numeric)
rownames(heatmap_mat) <-heatmap_df$Term

# --- Color Function for Heatmap Body ---
#col_fun <- colorRamp2(
#  c(-8,-6,-4,-2, 0, 2, 4, 6, 8),
#  c("#8FAADC", "#A7BCE8", "#C3D2F0", "#E0E8F9", "#FFFFFF",
#    "#F9E0E0", "#F0C3C3", "#E8A7A7", "#DC8F8F"))

# Sequential red scale from white (not enriched) to dark red (highly enriched)
col_fun <- colorRamp2(
  c(0, 2, 4, 6, 8),
  c(
    "#FFFFFF",
    "#F9E0E0",
    "#E8A7A7",
    "#C85A5A",
    "#7F1F1F"
  ))

# Reorder to the four biologically relevant modules for the figure
heatmap_mat <- heatmap_mat[, c("brown","turquoise", "blue", "yellow")]

# Quick preview heatmap (no annotations)
Heatmap(
  heatmap_mat,
  col = col_fun,cluster_columns = F)

# Load manually curated short names for selected GO terms (from homoe_top10.csv)
annot_df <- read.csv("homoe_top10.csv")
heatmap_df$Term <- rownames(heatmap_df)
merged_df <- dplyr::left_join(heatmap_df, annot_df, by = c("Term"="X"))

library(stringr)

# make_left_annotation (Fig 3E version): wraps curated term names for left-side text annotation
make_left_annotation <- function(merged_df, wrap_width = 20) {
  # Use str_wrap to automatically add newlines to long strings
  wrapped_labels <- stringr::str_wrap(merged_df$name, width = wrap_width)

  rowAnnotation(
    Pathway = anno_text(
      wrapped_labels, # Use the new, wrapped labels
      gp = gpar(fontsize = 8, col = "black", fontface = "plain"),
      just = "right",
      location = unit(1, "npc"),
      rot = 0,
      offset = unit(0, "mm")
    )
  )
}

# First heatmap version with curated short names from homoe_top10.csv
fgsea_hetamap <- Heatmap(
  heatmap_mat,
  col = col_fun,cluster_columns = F,
  left_annotation = make_left_annotation(merged_df),
  show_row_dend = F,
  show_row_names = F,
  show_column_names = TRUE,
  #border = TRUE ,
  show_heatmap_legend = T,
  #top_annotation = if (i == 1) ha_lepto else NULL,
  border_gp  = gpar(col = "black", lwd = 1),
  rect_gp = gpar(col = "gray", lwd = 0.5),
)

# Save intermediate version
svg("homoeo_terms.svg",width = 3, height = 4)
draw(fgsea_hetamap,merge_legends = TRUE,ht_gap = unit(2, "mm"))
dev.off()


# --- Final annotated version using homoe_top10_ann.csv (more complete curations) ---
################
#named_df <- read_excel("homoe_top10.xlsx")
named_df <- read.csv("homoe_top10_ann.csv")
# Sanitize string columns to avoid UTF-8 encoding issues on export
named_df$name <- iconv(named_df$name, to = "UTF-8")
named_df$pathways_to_name <- iconv(named_df$pathways_to_name, to = "UTF-8")
named_df$`...1` <- iconv(named_df$X, to = "UTF-8")

# Numeric matrix of -log(padj) scores for the four key modules
heatmap_mat <- named_df[, c("brown","turquoise", "blue", "yellow")]

# make_left_annotation (final version): uses pathways_to_name column with wider wrap
make_left_annotation <- function(named_df, wrap_width = 40) {
  # Use str_wrap to automatically add newlines to long strings
  wrapped_labels <- stringr::str_wrap(named_df$pathways_to_name, width = wrap_width)

  rowAnnotation(
    Pathway = anno_text(
      wrapped_labels, # Use the new, wrapped labels
      gp = gpar(fontsize = 6, col = "black", fontface = "plain"),
      just = "right",
      location = unit(1, "npc"),
      rot = 0,
      offset = unit(0, "mm")
    )
  )
}

# Right-side annotation: full pathway names at small font, left-aligned flush to heatmap
text_anno <- rowAnnotation(
  Pathway = anno_text(
    named_df$pathways_to_name,
    gp = gpar(fontsize = 6, col = "black", fontface = "plain"),
    just = "left",

    # This change places the text at the left edge of the annotation,
    # bringing it close to the heatmap.
    location = unit(0, "npc"),

    rot = 0
    # The offset argument is not needed here
  )
)

# Map each row-block label to the module color it represents
cluster_colors <- c(
  "Antigen Processing And Presentation Of Endogenous Peptide Antigen" = "yellow", # A light teal/green
  "Cellular Response To Peptide Hormone Stimulus" ="turquoise", # A light yellow
  "Growth Hormone Receptor Signaling Pathway Via JAK-STAT" = "blue", # A light purple
  "Peptide Biosynthetic Process" = "brown"  # A light red/coral
)

# make_left_annotation_with_block: adds both text labels and colored block annotations
# split by named_df$break. column, which groups rows into thematic pathway clusters
make_left_annotation_with_block <- function(sel_df, wrap_width = 20) {
  wrapped_labels <- stringr::str_wrap(sel_df$name, width = wrap_width)

  # Get the number of unique clusters to generate the correct number of colors
  num_clusters <- length(unique(sel_df$break.))

  rowAnnotation(

    Pathway = anno_text(
      wrapped_labels,
      gp = gpar(fontsize = 8),
      just = "right",
      location = unit(1, "npc")
    ),

    # This width calculation is a good dynamic way to set the size
    width = max_text_width(wrapped_labels, gp = gpar(fontsize = 5)) + unit(5, "mm"),
    show_annotation_name = FALSE
    ,
    # By removing the 'labels' argument, anno_block will now automatically
    # label the blocks created by the 'split' argument in Heatmap().
    Cluster = anno_block(
      gp = gpar(fill = cluster_colors, col = "white"),
      labels_gp = gpar(col = "black", fontsize = 8)
    )
  )
}

# Reorder to brown/blue/turquoise/yellow for final Fig 3E layout
heatmap_mat <- named_df[, c("brown","blue","turquoise", "yellow")]

# Final Fig 3E heatmap: rows split by thematic group (break. column),
# left annotation shows curated names + colored blocks, right shows full GO term names
fgsea_hetamap <- Heatmap(
  heatmap_mat,
  col = col_fun,
  cluster_columns = F,
  width = unit(3, "cm"),
  # --- THIS IS THE CRUCIAL ADDITION ---
  # Split the rows into groups based on the values in the 'break.' column
  split = named_df$break.,

  left_annotation = make_left_annotation_with_block(named_df),
  right_annotation = text_anno,

  # Aesthetics and other options
  show_row_dend = FALSE,
  show_row_names = FALSE,
  show_column_names = TRUE,
  show_heatmap_legend = TRUE,
  border_gp  = gpar(col = "black", lwd = 1),
  rect_gp = gpar(col = "gray", lwd = 0.5),

  # Optional: Adjust the title for each row group (slice)
  row_title = NULL,

  # Optional: Add a gap between the blocks for better visual separation
  row_gap = unit(2, "mm")
)

# Save final Fig 3E GO enrichment heatmap to SVG
svg("homoe_fgseaV15.final.svg", width = 4, height = 5)
draw(fgsea_hetamap)
dev.off()

###################################### Fig 3G: Yellow module expression violin plots

# Load publication ggplot theme
source("/restricted/projectnb/chengcancer/Chathura/projects/ALS_proposal_figures/ggpub_thems.R")

# Reload hdWGCNA object to access module scores already computed and stored in metadata
seu <- readRDS("/restricted/projectnb/chengcancer/Chathura/projects/ALS_figures_new2_250714/fig3_atac_go/hcwcgna/final_rds_obj/homo_hdWGCNA_object.rds")
cols_ct_als <- c("CTL" ="#CCEBC5","ALS"="#BC80BD")

# Extract metadata; exclude Neu_Sur subtype (not plotted in Fig 3G)
mic_meta <- seu@meta.data
mic_meta <- mic_meta[mic_meta$celltype2!="Neu_Sur",]
mic_meta_sel <- mic_meta[,c("disease","celltype2","yellow","blue")]

################
# Recompute module expression scores using top 200 hub genes for robustness
library(UCell)
seurat_obj <- ModuleExprScore(
  seu,
  n_genes = 200,
  method='Seurat'
)

modules <- GetModules(seu) %>% subset(module != 'grey')

# Select top 200 yellow module hub genes by kME (module eigengene membership)
# for projection onto the external Manolis validation cohort
yello_top200 <- modules %>%
  arrange(desc(kME_yellow)) %>%
  slice_head(n = 200)

# Load Manolis external microglia dataset and score with yellow module gene set
seu_manolis <- readRDS('/restricted/projectnb/chengcancer/Chathura/projects/ALS_figures_new2_250714/manolis_hdwgcna/manolis_hdWGCNA_object.rds')
seu_manolis <- Seurat::AddModuleScore(seu_manolis, features=list(yello_top200$gene_name),name = "yellow" )
manolis_meta <- seu_manolis@meta.data

#manolis_meta <- read.csv("/restricted/projectnb/chengcancer/Chathura/projects/ALS_figures_new2_250714/fig3_atac_go/hcwcgna/manolis_meta.csv")
# Keep only microglia cells from the Manolis cohort
manolis_meta <- manolis_meta[manolis_meta$CellType=="Micro",]
manolis_meta_sel <- manolis_meta[,c("Condition","CellType","yellow1","blue1")]
# Recode condition labels to match internal cohort convention (PN → CTL)
manolis_meta_sel$Condition <- recode(manolis_meta_sel$Condition,
                                     "PN" = "CTL",
                                     "ALS" = "ALS")

# Standardize column names so both datasets can be row-bound
colnames(manolis_meta_sel) <- c("disease","celltype2","yellow","blue")

# Combined metadata (not used for plotting below but useful for sensitivity analyses)
mic_meta2 <- rbind(mic_meta_sel,manolis_meta_sel)

# Internal cohort: yellow module score per microglia subtype, ALS vs CTL
p_yellow_mic <- ggplot(mic_meta_sel, aes(factor(disease), yellow, fill = disease)) +
  geom_violin() +
  geom_signif(comparisons = list(c("ALS", "CTL")), map_signif_level = TRUE) +
  stat_summary(fun.data = "mean_cl_boot", geom = "crossbar", colour = "black", width = 0.2) +
  scale_fill_manual(values = cols_ct_als) +
  scale_x_discrete(limits = c("CTL", "ALS")) +
  facet_wrap(~celltype2, strip.position = "bottom",ncol = 4) +
  theme_Publication() +
  theme(
    axis.text.x  = element_blank(),
    axis.title.x = element_blank(),
    legend.position = "none",
    strip.text   = element_text(size = 20),  # facet labels
    axis.text.y  = element_text(size = 20),  # y-axis numbers
    axis.title.y = element_text(size = 20),  # y-axis title
    plot.title   = element_text(size = 18, face = "plain") # if you add a title
  )

# Manolis validation cohort: same yellow module score (projected), microglia only
p_yellow_mano <- ggplot(manolis_meta_sel, aes(factor(disease), yellow, fill = disease)) +
  geom_violin() +
  geom_signif(comparisons = list(c("ALS", "CTL")), map_signif_level = TRUE) +
  stat_summary(fun.data = "mean_cl_boot", geom = "crossbar", colour = "black", width = 0.2) +
  scale_fill_manual(values = cols_ct_als) +
  scale_x_discrete(limits = c("CTL", "ALS")) +
  facet_wrap(~celltype2, strip.position = "bottom",ncol = 4) +
  theme_Publication() +
  theme(
    axis.text.x  = element_blank(),
    axis.title.x = element_blank(),
    legend.position = "none",
    strip.text   = element_text(size = 20),  # facet labels
    axis.text.y  = element_text(size = 20),  # y-axis numbers
    axis.title.y = element_text(size = 20),  # y-axis title
    plot.title   = element_text(size = 18, face = "plain") # if you add a title
  )


library(patchwork)

# Combine internal (wider, 4 subtypes) and Manolis (1 subtype) side-by-side — Fig 3G
combined_yellow <- p_yellow_mic + p_yellow_mano +
  plot_layout(
    widths = c(4, 1),
    guides = "collect"  # unify legends
  ) &
  theme(
    plot.margin = margin(5,5,5,5),
    axis.text.x = element_text(size = 12)
  )

combined_yellow
#################################### HLA expression heatmap (I)
#heatmap_order = c("HLA-DRA","HLA-DRB5","HLA-DRB1","HLA-DQA1","HLA-DQB1","HLA-DQA2","HLA-DQB2",
#                 "HLA-DOB", "HLA-DMB","HLA-DMA","HLA-DOA",
#                 "HLA-DPA1","HLA-DPB1")




library(stringr)
library(readr)

# ---- 1. List files ----
mic_de <- list.files(
  path = "/restricted/projectnb/chengcancer/Chathura/projects/MicroGlia_231106/analysis/240312_celltyping/diff_exp_240619/sc_methods/",
  pattern = "^wilcox.*MASTres.txt$",
  full.names = TRUE
)


mic_de_cmb <- list.files(
  path = "/restricted/projectnb/chengcancer/Chathura/projects/MicroGlia_231106/analysis/240312_celltyping/diff_exp_240619/sc_methods/mic_combined/",
  pattern = "^wilcox.*MASTres.txt$",
  full.names = TRUE
)

cp_de <- list.files(
  path = "/restricted/projectnb/chengcancer/Chathura/projects/Chp_231011/analysis/chp_mic_removed/diff_exp_241006/sc_methods/",
  pattern = "^wilcox.*MASTres.txt$",
  full.names = TRUE
)

lepto_de <- list.files(
  path = "/restricted/projectnb/chengcancer/Chathura/projects/Lepto_231112/new_analysis_240301/harmony_correction/diff_exp_241006/sc_methods/",
  pattern = "^wilcox.*MASTres.txt$",
  full.names = TRUE
)

# ---- 2. Initialize combined list ----
df_list <- list()

# ---- 3. Process Microglia ----
for (f in mic_de) {
  name <- str_split(f, "wilcox_Microglia_meta_added_240418\\.", simplify = TRUE)[,2]
  name <- str_split(name, "0.1", simplify = TRUE)[,1]
  name <- paste0(name, "_Micro")
  
  df <- read_csv(f)
  df$ct_t <- name
  df_list[[length(df_list) + 1]] <- df
}

for (f in mic_de_cmb) {
  name <- str_split(f, "wilcox_", simplify = TRUE)[,2]
  name <- str_split(name, "0.1", simplify = TRUE)[,1]
  name <- paste0(name, "_Micro")
  
  df <- read_csv(f)
  df$ct_t <- name
  df_list[[length(df_list) + 1]] <- df
}

# ---- 4. Process Choroid Plexus ----
for (f in cp_de) {
  name <- str_split(f, "wilcox_chp_only.RDS\\.", simplify = TRUE)[,2]
  name <- str_split(name, "0.1", simplify = TRUE)[,1]
  name <- paste0(name, "_Chp")
  
  df <- read_csv(f)
  df$ct_t <- name
  df_list[[length(df_list) + 1]] <- df
}

# ---- 5. Process Leptomeninges ----
for (f in lepto_de) {
  name <- str_split(f, "wilcox_merged.RDS\\.", simplify = TRUE)[,2]
  name <- str_split(name, "0.1", simplify = TRUE)[,1]
  name <- paste0(name, "_Lepto")
  
  df <- read_csv(f)
  df$ct_t <- name
  df_list[[length(df_list) + 1]] <- df
}

manolis_de <- c('/restricted/projectnb/chengcancer/Chathura/projects/ALS_figures_new_240310/supplementry/syn51105515_analysis/wilcox_Manolis_.Micro0.1_fil_no.MASTres.txt')


for (f in manolis_de) {
  name <- str_split(f, "wilcox_Manolis_\\.", simplify = TRUE)[,2]
  name <- str_split(name, "0.1", simplify = TRUE)[,1]
  name <- paste0(name, "_Manoils_micro")
  
  df <- read_csv(f)
  df$ct_t <- name
  df_list[[length(df_list) + 1]] <- df
}

# ---- 6. Combine all into one data frame ----
df_combined <- do.call(rbind, df_list)


# Vector of genes of interest
hla_GOCC_MHC_CLASS_II_PROTEIN_COMPLEX <- c(
  "CD74", "HLA-DMA", "HLA-DMB", "HLA-DOA", "HLA-DOB",
  "HLA-DPA1", "HLA-DPB1", "HLA-DQA1", "HLA-DQA2",
  "HLA-DQB1", "HLA-DQB2", "HLA-DRA", "HLA-DRB1",
  "HLA-DRB3", "HLA-DRB4", "HLA-DRB5"
)

# Filter for genes in the set (assuming the gene column is named "genes")
concat_de_hla <- df_combined[df_combined$primerid %in% hla_GOCC_MHC_CLASS_II_PROTEIN_COMPLEX, ]


target_ct_t <- c(
  "MIC_Micro", "Micro_Manoils_micro",  "Homeo_M2_immunosupp_Micro", "Inflam_Micro",
  "Ribosome_Micro", "Stress_Micro",
  "CPhi-BAM_Chp", "CPlo-BAM_Chp",
  "MAC-MRC-hi_Lepto", "MAC-MRC-low_Lepto"
  
)

# Filter for those ct_t values
concat_de_hla_ct <- concat_de_hla[concat_de_hla$ct_t %in% target_ct_t, ]

library(tidyr)
library(dplyr)

# 1. Pivot: ct_t as rows, genes as columns, avg_log2FC as values
wide_df <- concat_de_hla_ct %>%
  select(ct_t, primerid, avg_log2FC) %>%  # keep only relevant columns
  pivot_wider(names_from = primerid, values_from = avg_log2FC)

wide_df <- as.data.frame(wide_df)
# 2. Replace NAs with 0
wide_df[is.na(wide_df)] <- 0
rownames(wide_df) <- wide_df$ct_t
wide_df$ct_t <- NULL
# Desired gene order
heatmap_order <- c(
  "HLA-DRA", "HLA-DRB5", "HLA-DRB1", "HLA-DQA1", "HLA-DQB1",
  "HLA-DQA2", "HLA-DQB2", "HLA-DOB", "HLA-DMB", "HLA-DMA",
  "HLA-DOA", "HLA-DPA1", "HLA-DPB1"
)

# Keep only those genes that are present as column names in melted_df
ord_cln <- heatmap_order[heatmap_order %in% colnames(wide_df)]
wide_df <- wide_df[, c( ord_cln)]

##get padj 
wide_df_p_adj <- concat_de_hla_ct %>%
  select(ct_t, primerid, fdr) %>%   # use fdr instead of avg_log2FC
  pivot_wider(names_from = primerid, values_from = fdr)

wide_df_p_adj <- as.data.frame(wide_df_p_adj)

# 2. Replace NAs with 1
wide_df_p_adj[is.na(wide_df_p_adj)] <- 1

# 3. Set rownames and remove ct_t column
rownames(wide_df_p_adj) <- wide_df_p_adj$ct_t
wide_df_p_adj$ct_t <- NULL

# 4. Reorder columns by your heatmap_order, keeping only those present
heatmap_order <- c(
  "HLA-DRA", "HLA-DRB5", "HLA-DRB1", "HLA-DQA1", "HLA-DQB1",
  "HLA-DQA2", "HLA-DQB2", "HLA-DOB", "HLA-DMB", "HLA-DMA",
  "HLA-DOA", "HLA-DPA1", "HLA-DPB1"
)

ord_cln <- heatmap_order[heatmap_order %in% colnames(wide_df_p_adj)]
wide_df_p_adj <- wide_df_p_adj[, ord_cln]

row_order <- c(
  "MIC_Micro", "Micro_Manoils_micro",  "Homeo_M2_immunosupp_Micro", "Inflam_Micro",
  "Ribosome_Micro", "Stress_Micro",
  "CPhi-BAM_Chp", "CPlo-BAM_Chp",
  "MAC-MRC-hi_Lepto", "MAC-MRC-low_Lepto"
  
)

wide_df_p_adj <- wide_df_p_adj[row_order, , drop = FALSE]
wide_df <- wide_df[row_order, , drop = FALSE]

f1 = colorRamp2(c(-1.5,-1,0,1,1.5), c("#4A6FE3", "#8F9DE1","white","#E28699","#D33F6A"))

cell_size <- unit(5, "mm") 
width  = cell_size * ncol(wide_df)
height = cell_size * nrow(wide_df)

n_rows <- nrow(wide_df)
n_cols <- ncol(wide_df)

p_hla_cmb <- Heatmap(
  as.matrix(wide_df),
  name = "Log2 FC of abnormal protein clearance",
  cluster_rows = FALSE,
  cluster_columns = FALSE,
  show_row_names = TRUE,
  show_column_names = TRUE,
  col = f1,
  width  = cell_size * n_cols,
  height = cell_size * n_rows,
  row_names_gp = grid::gpar(fontsize = 8),
  rect_gp = gpar(col = "gray", lwd = 2),
  cell_fun = function(j, i, x, y, width, height, fill) {
    val <- wide_df_p_adj[i, j]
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

mic_rows <- c(
  "Homeo_M2_immunosupp_Micro", "Inflam_Micro",
  "Stress_Micro", "Ribosome_Micro", "Micro_Manoils_micro"
)

# Subset by rownames
wide_df_mic <- wide_df[rownames(wide_df) %in% mic_rows, , drop = FALSE]

# Same for padj matrix
wide_df_p_adj_mic <- wide_df_p_adj[rownames(wide_df_p_adj) %in% mic_rows, , drop = FALSE]

cell_size <- unit(5, "mm") 
width  = cell_size * ncol(wide_df_mic)
height = cell_size * nrow(wide_df_mic)

n_rows <- nrow(wide_df_mic)
n_cols <- ncol(wide_df_mic)

p_hla_mic <- Heatmap(
  as.matrix(wide_df_mic),
  name = "Log2 FC of abnormal protein clearance",
  cluster_rows = FALSE,
  cluster_columns = FALSE,
  show_row_names = TRUE,
  show_column_names = TRUE,
  col = f1,  
  width  = cell_size * n_cols,
  height = cell_size * n_rows,
  row_names_gp = grid::gpar(fontsize = 8),
  rect_gp = gpar(col = "gray", lwd = 2),
  cell_fun = function(j, i, x, y, width, height, fill) {
    val <- wide_df_p_adj_mic[i, j]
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

