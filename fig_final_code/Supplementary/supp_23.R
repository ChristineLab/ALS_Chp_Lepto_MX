setwd("/restricted/projectnb/chengcancer/Chathura/projects/ALS_figures_new2_250714/fig3_atac_go/hcwcgna/final_rds_obj/")
source("/restricted/projectnb/chengcancer/Chathura/projects/ALS_proposal_figures/ggpub_thems.R")

seu <- readRDS("/restricted/projectnb/chengcancer/Chathura/projects/ALS_figures_new2_250714/fig3_atac_go/hcwcgna/final_rds_obj/homo_hdWGCNA_object.rds")
cols_ct_als <- c("CTL" ="#CCEBC5","ALS"="#BC80BD")

mic_meta <- seu@meta.data
mic_meta <- mic_meta[mic_meta$celltype2!="Neu_Sur",]
mic_meta_sel <- mic_meta[,c("disease","celltype2","yellow","blue")]

################
library(UCell)
seurat_obj <- ModuleExprScore(
  seu,
  n_genes = 200,
  method='Seurat'
)

modules <- GetModules(mic) %>% subset(module != 'grey')


yello_top200 <- modules %>%
  arrange(desc(kME_yellow)) %>%
  slice_head(n = 200)

seu_manolis <- readRDS('/restricted/projectnb/chengcancer/Chathura/projects/ALS_figures_new2_250714/manolis_hdwgcna/manolis_hdWGCNA_object.rds')
seu_manolis <- Seurat::AddModuleScore(seu_manolis, features=list(yello_top200$gene_name),name = "yellow" )
manolis_meta <- seu_manolis@meta.data

#manolis_meta <- read.csv("/restricted/projectnb/chengcancer/Chathura/projects/ALS_figures_new2_250714/fig3_atac_go/hcwcgna/manolis_meta.csv")
manolis_meta <- manolis_meta[manolis_meta$CellType=="Micro",]
manolis_meta_sel <- manolis_meta[,c("Condition","CellType","yellow1","blue1")]
manolis_meta_sel$Condition <- recode(manolis_meta_sel$Condition,
                                     "PN" = "CTL",
                                     "ALS" = "ALS")

colnames(manolis_meta_sel) <- c("disease","celltype2","yellow","blue") 

mic_meta2 <- rbind(mic_meta_sel,manolis_meta_sel)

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


##################
p_blue_mic <- ggplot(mic_meta_sel, aes(factor(disease), blue, fill = disease)) +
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


p_blue_mano <- ggplot(manolis_meta_sel, aes(factor(disease), blue, fill = disease)) +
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


combined_blue <- p_blue_mic + p_blue_mano +
  plot_layout(
    widths = c(4, 1),
    guides = "collect"  # unify legends
  ) &
  theme(
    plot.margin = margin(5,5,5,5),
    axis.text.x = element_text(size = 12)
  )

combined_blue


seu <- readRDS("../homo_hdWGCNA_object.rds")
wgcna_name <- seu@misc$active_wgcna
enrichr_table <- seu@misc[[wgcna_name]]$enrichr_table

modules <- seu@misc[[wgcna_name]]$wgcna_modules

mods <- levels(modules$module)
mods <- mods[mods != 'grey']


enrichr_df <- subset(enrichr_table, Adjusted.P.value <= 0.05)

mod_colors <- dplyr::select(modules, c(module, color)) %>% dplyr::distinct()
enrichr_df$color <- mod_colors[match(enrichr_df$module, mod_colors$module), 'color']

wrapText <- function(x, len) {
  sapply(x, function(y) paste(strwrap(y, len), collapse = "\n"), USE.NAMES = FALSE)
}

# get data to plot
top_terms <- enrichr_df %>%
  subset(db == "GO_Biological_Process_2023" & module %in% mods) %>%
  group_by(module) %>%
  slice_max(order_by=Combined.Score, n=10) %>% 
  .$Term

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

plot_df <- plot_df %>% mutate(Term = stringr::str_replace(Term, " \\s*\\([^\\)]+\\)", "")) 
plot_df$Term <- wrapText(plot_df$Term, 30)

plot_df <- arrange(plot_df, module)
# set Terms factor
plot_df$Term <- factor(
  as.character(plot_df$Term),
  levels = unique(as.character(plot_df$Term))
)



plot_df$p <- plot_df$Adjusted.P.value

max_p <- quantile(-log(plot_df$p), 0.75)

plot_df$logp <- -log(plot_df$p)

plot_df$logp <- ifelse(plot_df$logp > max_p, max_p, plot_df$logp)

col_fun <- colorRamp2(
  c(0, 50, 100, 150, 200),
  c("#FFFFFF",
    "#F9E0E0", "#F0C3C3", "#E8A7A7", "#DC8F8F"))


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

col_fun <- colorRamp2(
  c(0, 2, 4, 6, 8),
  c(
    "#FFFFFF",
    "#F9E0E0",
    "#E8A7A7",
    "#C85A5A",
    "#7F1F1F"
  ))

heatmap_mat <- heatmap_mat[, c("brown","turquoise", "blue", "yellow")]

Heatmap(
  heatmap_mat,
  col = col_fun,cluster_columns = F)

annot_df <- read.csv("homoe_top10.csv")
heatmap_df$Term <- rownames(heatmap_df)
merged_df <- dplyr::left_join(heatmap_df, annot_df, by = c("Term"="X"))

library(stringr)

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


svg("homoeo_terms.svg",width = 3, height = 4)
draw(fgsea_hetamap,merge_legends = TRUE,ht_gap = unit(2, "mm"))
dev.off()



################
#named_df <- read_excel("homoe_top10.xlsx")
named_df <- read.csv("homoe_top10_ann.csv")
named_df$name <- iconv(named_df$name, to = "UTF-8")
named_df$pathways_to_name <- iconv(named_df$pathways_to_name, to = "UTF-8")
named_df$`...1` <- iconv(named_df$X, to = "UTF-8")


heatmap_mat <- named_df[, c("brown","turquoise", "blue", "yellow")]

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

cluster_colors <- c(
  "Antigen Processing And Presentation Of Endogenous Peptide Antigen" = "yellow", # A light teal/green
  "Cellular Response To Peptide Hormone Stimulus" ="turquoise", # A light yellow
  "Growth Hormone Receptor Signaling Pathway Via JAK-STAT" = "blue", # A light purple
  "Peptide Biosynthetic Process" = "brown"  # A light red/coral
)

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


heatmap_mat <- named_df[, c("brown","blue","turquoise", "yellow")]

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

# Draw the final plot
svg("homoe_fgseaV15.final.svg", width = 4, height = 5)
draw(fgsea_hetamap)
dev.off()




heatmap_mat <- named_df[, c("brown","blue","turquoise", "yellow")]
named_df$new_pw_names <- gsub("\n"," ",named_df$X)

text_anno_full <- rowAnnotation(
  Pathway = anno_text(
    named_df$new_pw_names, 
    gp = gpar(fontsize = 8, col = "black", fontface = "plain"),
    just = "left",
    
    # This change places the text at the left edge of the annotation,
    # bringing it close to the heatmap.
    location = unit(0, "npc"), 
    
    rot = 0
    # The offset argument is not needed here
  )
)

fgsea_hetamap_full <- Heatmap(
  heatmap_mat,
  col = col_fun,
  cluster_columns = F,
  width = unit(3, "cm"),
  # --- THIS IS THE CRUCIAL ADDITION ---
  # Split the rows into groups based on the values in the 'break.' column
  split = named_df$break.,
  
  left_annotation = make_left_annotation_with_block(named_df),
  right_annotation = text_anno_full,
  
  # Aesthetics and other options
  show_row_dend = FALSE,
  show_row_names = T,
  show_column_names = TRUE,
  show_heatmap_legend = TRUE,
  border_gp  = gpar(col = "black", lwd = 1),
  rect_gp = gpar(col = "gray", lwd = 0.5),
  
  # Optional: Adjust the title for each row group (slice)
  row_title = NULL, 
  
  # Optional: Add a gap between the blocks for better visual separation
  row_gap = unit(2, "mm")
)

