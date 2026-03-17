rm(list=ls())
library(dplyr)
library(stringr)
library(cluster)
library(stats)
library(proxy)
library(ComplexHeatmap)
library(circlize)
library(Seurat)
library(ggplot2)
library(tidyr)
setwd("/restricted/projectnb/chengcancer/Chathura/projects/ALS_figures_new2_250714/hdwgcna_fig2/cmb_chp_lepto/cmb_mac_hi")

seu <- readRDS("mac_hi_hdwgcna.RDS")
wgcna_name <- seu@misc$active_wgcna
enrichr_table <- seu@misc[[wgcna_name]]$enrichr_table

modules <- seu@misc[[wgcna_name]]$wgcna_modules

mods <- levels(modules$module)
mods <- mods[mods != 'grey']


enrichr_df <- subset(enrichr_table, Adjusted.P.value <= 0.05)

## get modules with at lest 50 terms enriched 
keep_modues <-names(table(enrichr_df$module))[sort(table(enrichr_df$module))>=50]

enrichr_df <- enrichr_df[enrichr_df$module %in% keep_modues,]

mod_colors <- dplyr::select(modules, c(module, color)) %>% dplyr::distinct()
enrichr_df$color <- mod_colors[match(enrichr_df$module, mod_colors$module), 'color']

wrapText <- function(x, len) {
  sapply(x, function(y) paste(strwrap(y, len), collapse = "\n"), USE.NAMES = FALSE)
}

# get data to plot
top_terms <- enrichr_df %>%
  subset(db == "GO_Biological_Process_2023" & module %in% mods) %>%
  group_by(module) %>%
  slice_max(order_by=Combined.Score, n=8) %>% 
  .$Term


top_terms_to_csv <- enrichr_df %>%
  subset(db == "GO_Biological_Process_2023" & module %in% mods) %>%
  group_by(module) %>%
  slice_max(order_by=Combined.Score, n=30) %>% 
  .$Term

top30_df <- subset(enrichr_df, Term %in% top_terms_to_csv)
write.csv(top30_df,"hdwgcna_mac_top30_fgsea_ord.csv")


wrapText <- function(x, len) {
  sapply(x, function(y) paste(strwrap(y, len), collapse = "\n"), USE.NAMES = FALSE)
}



plot_df <- subset(enrichr_df, Term %in% top_terms)
#plot_df <- plot_df %>%
#  filter(Term != "Antigen Processing And Presentation Of Endogenous Peptide Antigen Via MHC Class I Via ER Pathway, TAP-independent (GO:0002486)")

plot_df <- plot_df %>% mutate(Term = stringr::str_replace(Term, " \\s*\\([^\\)]+\\)", "")) 
#plot_df$Term <- wrapText(plot_df$Term, 30)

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
col_fun <- colorRamp2(
  c(-8,-6,-4,-2, 0, 2, 4, 6, 8),
  c("#8FAADC", "#A7BCE8", "#C3D2F0", "#E0E8F9", "#FFFFFF",
    "#F9E0E0", "#F0C3C3", "#E8A7A7", "#DC8F8F"))



heatmap_mat <- heatmap_mat[, c("magenta",  "red"   ,"turquoise", "purple","yellow","pink"  )]

Heatmap(
  heatmap_mat,
  col = col_fun,cluster_columns = F)

#annot_df <- read.csv("homoe_top10.csv")
#heatmap_df$Term <- rownames(heatmap_df)
#merged_df <- dplyr::left_join(heatmap_df, annot_df, by = c("Term"="X"))

library(stringr)

make_left_annotation <- function(merged_df, wrap_width = 0) {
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


fgsea_hetamap <- Heatmap(
  heatmap_mat,
  col = col_fun,
  cluster_columns = F,
  left_annotation = make_left_annotation(heatmap_mat),
  show_row_dend = F,
  show_row_names = F,
  show_column_names = TRUE,
  #border = TRUE ,
  name = "log10padj",
  show_heatmap_legend = T,
  #top_annotation = if (i == 1) ha_lepto else NULL,
  row_names_gp = grid::gpar(fontsize = 10),
  border_gp  = gpar(col = "black", lwd = 1),
  rect_gp = gpar(col = "gray", lwd = 0.5),
)

draw(fgsea_hetamap, heatmap_legend_side = "bottom")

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
svg("homoe_fgseaV13.final.svg", width = 4, height = 5)
draw(fgsea_hetamap)
dev.off()
