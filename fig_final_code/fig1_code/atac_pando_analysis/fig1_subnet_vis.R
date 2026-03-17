library(Pando)
library(Seurat)
library(tidyverse)
library(tidygraph)
setwd("/restricted/projectnb/chengcancer/Chathura/projects/ALS_figures_new2_250714/fig1_global/pando_cmb/vis_sub/")
muo_data <- readRDS("../grn_signac_glm_8000_var.RDS")

mod_grn_signac_glm <- find_modules(
  muo_data, 
  p_thresh = 0.1,
  nvar_thresh = 2, 
  min_genes_per_module = 5, 
  rsq_thresh = 0.05
)

mod_grn_signac_glm <- get_network_graph(mod_grn_signac_glm)
#svg("mic_network.svg",height = 8,width = 8)
#plot_network_graph(mod_grn_signac_glm)
#dev.off()

regulons <- NetworkModules(mod_grn_signac_glm)
positive_regulons <- regulons@features[['genes_pos']]
positive_regulons <- positive_regulons[lengths(positive_regulons) > 5]
negative_regulons <- regulons@features[['genes_neg']]
negative_regulons <- negative_regulons[lengths(negative_regulons) > 5]

#saveRDS(positive_regulons,"cmb_pos_reg.rds")
#saveRDS(negative_regulons,"cmb_neg_reg.rds")

pos_net <- readRDS("cmb_pos_reg.rds") 

pos_net$RORA

top_15_genes <- read.csv("../top15_genes.csv")

top_5_by_group <- top_15_genes %>%
  group_by(ct_mod) %>%
  arrange(desc(mean_value)) %>% # Arrange in descending order to get top values
  slice(1:5)

# supp gene set
genes <- unique(top_5_by_group$variable)


for (gene_name in genes) {
  
  print(paste("Processing gene:", gene_name))
  net_genes <- pos_net[[gene_name]]
  net_genes <- c(net_genes,gene_name)
  print(gene_name)
  
  mod_grn_signac_glm <- get_network_graph(
    mod_grn_signac_glm, 
    graph_name = gene_name, 
    umap_method = 'none',
    features = net_genes
  )
  
  print(mod_grn_signac_glm)
  svg(paste0(gene_name,"_sub.svg"),height=5,width=5)
  plot_network_graph(mod_grn_signac_glm, graph=gene_name, layout='fr', color_nodes=F, node_size=5)
  dev.off()
}


svg("ALX3_sub.svg", height=3, width=3)
plot_network_graph(mod_grn_signac_glm, graph="ALX3", layout='fr', color_nodes=F, node_size=5)
dev.off()

svg("FOSL2_sub.svg", height=3, width=3)
plot_network_graph(mod_grn_signac_glm, graph="FOSL2", layout='fr', color_nodes=F, node_size=5)
dev.off()

svg("VENTX_sub.svg", height=3, width=3)
plot_network_graph(mod_grn_signac_glm, graph="VENTX", layout='fr', color_nodes=F, node_size=5)
dev.off()

svg("HIF3A_sub.svg", height=3, width=3)
plot_network_graph(mod_grn_signac_glm, graph="HIF3A", layout='fr', color_nodes=F, node_size=5)
dev.off()

svg("ZFHX3_sub.svg", height=3, width=3)
plot_network_graph(mod_grn_signac_glm, graph="ZFHX3", layout='fr', color_nodes=F, node_size=5)
dev.off()

svg("RFX4_sub.svg", height=3, width=3)
plot_network_graph(mod_grn_signac_glm, graph="RFX4", layout='fr', color_nodes=F, node_size=5)
dev.off()

svg("SALL3_sub.svg", height=3, width=3)
plot_network_graph(mod_grn_signac_glm, graph="SALL3", layout='fr', color_nodes=F, node_size=5)
dev.off()

svg("FOS_sub.svg", height=3, width=3)
plot_network_graph(mod_grn_signac_glm, graph="FOS", layout='fr', color_nodes=F, node_size=5)
dev.off()

svg("FOXC2_sub.svg", height=3, width=3)
plot_network_graph(mod_grn_signac_glm, graph="FOXC2", layout='fr', color_nodes=F, node_size=5)
dev.off()

svg("RUNX3_sub.svg", height=3, width=3)
plot_network_graph(mod_grn_signac_glm, graph="RUNX3", layout='fr', color_nodes=F, node_size=5)
dev.off()

svg("ZNF257_sub.svg", height=3, width=3)
plot_network_graph(mod_grn_signac_glm, graph="ZNF257", layout='fr', color_nodes=F, node_size=5)
dev.off()

svg("ETS2_sub.svg", height=3, width=3)
plot_network_graph(mod_grn_signac_glm, graph="ETS2", layout='fr', color_nodes=F, node_size=5)
dev.off()

svg("ELK4_sub.svg", height=3, width=3)
plot_network_graph(mod_grn_signac_glm, graph="ELK4", layout='fr', color_nodes=F, node_size=5)
dev.off()

svg("RLF_sub.svg", height=3, width=3)
plot_network_graph(mod_grn_signac_glm, graph="RLF", layout='fr', color_nodes=F, node_size=5)
dev.off()

svg("KLF6_sub.svg", height=3, width=3)
plot_network_graph(mod_grn_signac_glm, graph="KLF6", layout='fr', color_nodes=F, node_size=5)
dev.off()

svg("ZNF100_sub.svg", height=3, width=3)
plot_network_graph(mod_grn_signac_glm, graph="ZNF100", layout='fr', color_nodes=F, node_size=5)
dev.off()

svg("EBF2_sub.svg", height=3, width=3)
plot_network_graph(mod_grn_signac_glm, graph="EBF2", layout='fr', color_nodes=F, node_size=5)
dev.off()

svg("ID4_sub.svg", height=3, width=3)
plot_network_graph(mod_grn_signac_glm, graph="ID4", layout='fr', color_nodes=F, node_size=5)
dev.off()

svg("ZNF718_sub.svg", height=3, width=3)
plot_network_graph(mod_grn_signac_glm, graph="ZNF718", layout='fr', color_nodes=F, node_size=5)
dev.off()

svg("MXD4_sub.svg", height=3, width=3)
plot_network_graph(mod_grn_signac_glm, graph="MXD4", layout='fr', color_nodes=F, node_size=5)
dev.off()

svg("MLLT10_sub.svg", height=3, width=3)
plot_network_graph(mod_grn_signac_glm, graph="MLLT10", layout='fr', color_nodes=F, node_size=5)
dev.off()

svg("ZNF490_sub.svg", height=3, width=3)
plot_network_graph(mod_grn_signac_glm, graph="ZNF490", layout='fr', color_nodes=F, node_size=5)
dev.off()

svg("ZNF85_sub.svg", height=3, width=3)
plot_network_graph(mod_grn_signac_glm, graph="ZNF85", layout='fr', color_nodes=F, node_size=5)
dev.off()

svg("KLF3_sub.svg", height=3, width=3)
plot_network_graph(mod_grn_signac_glm, graph="KLF3", layout='fr', color_nodes=F, node_size=5)
dev.off()

svg("ELF4_sub.svg", height=3, width=3)
plot_network_graph(mod_grn_signac_glm, graph="ELF4", layout='fr', color_nodes=F, node_size=5)
dev.off()

