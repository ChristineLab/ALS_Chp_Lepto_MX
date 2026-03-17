muo_data <- readRDS("grn_signac_glm_8000_var.RDS")

muo_data <- find_modules(
  muo_data, 
  p_thresh = 0.05,
  nvar_thresh = 2, 
  min_genes_per_module = 5, 
  rsq_thresh = 0.05
)

pos_net <- readRDS("pos_reg.rds") 

pos_net$RORA

RORA_genes <- c("RORA","ALDH1A2","ARHGAP15", "ARHGAP26","BMPER","CACNA2D3","ELMO1" ,"ITPR2" ,"NTRK3","PLXNA2","RUNX2","TBXAS1","ZFPM2","ZNF804A")

muo_data <- get_network_graph(
  muo_data, 
  graph_name = 'RORA', 
  umap_method = 'none',
  features = RORA_genes
)

### mac network
mac_genes <- c(pos_net$ETV6,pos_net$ZNF618,pos_net$PRDM16,pos_net$BACH1,pos_net$JAZF1,pos_net$RFX3,pos_net$ESRRG,pos_net$ZNF883,pos_net$MEF2A,
               pos_net$ZNF267,pos_net$ELF1,pos_net$FOXO1,pos_net$RUNX2,pos_net$RORA,"ETV6", "ZNF618", "PRDM16", "BACH1", "JAZF1", "RFX3", "ESRRG", "ZNF883", "MEF2A",
               "ZNF267", "ELF1", "FOXO1", "RUNX2", "RORA")

muo_data <- get_network_graph(
  muo_data, 
  graph_name = 'MAC_network', 
  umap_method = 'none',
  features = mac_genes
)

muo_data <- get_network_graph(
  muo_data, 
  graph_name = 'MAC_network_umap', 
  umap_method = "coef",
  features = mac_genes
)

svg("mac_sub_umap.svg",height=8,width=8)
plot_network_graph(muo_data, graph='MAC_network', layout='fr', color_nodes=F, node_size=5)
dev.off()

###


svg("RORA_sub.svg",height=3,width=3)
plot_network_graph(muo_data, graph='RORA', layout='fr', color_nodes=F, node_size=5)
dev.off()

# supp gene set
genes <- c("LYL1","IRF8","FOXD2","CEBPA","POU2F2","CREB5",
           "TSHZ2","RFX4","NFIB","RFX8","ZNF883","ESRRG",
           "HDX","ETV6","ZNF618","PRDM16","RORA","BACH1","FOXO1","ELF1")


for (gene_name in genes) {
  
  print(paste("Processing gene:", gene_name))
  net_genes <- pos_net[[gene_name]]
  net_genes <- c(net_genes,gene_name)
  print(net_genes)
  
  muo_data <- get_network_graph(
    muo_data, 
    graph_name = gene_name, 
    umap_method = 'none',
    features = net_genes
  )
  
  #svg(paste0(gene_name,"_sub.svg"),height=5,width=5)
  #plot_network_graph(muo_data, graph=gene_name, layout='fr', color_nodes=F, node_size=5)
  #dev.off()
}


svg(paste0("IRF8_sub.svg"), height=3, width=3)
plot_network_graph(muo_data, graph="IRF8", layout='fr', color_nodes=F, node_size=5)
dev.off()

svg(paste0("FOXD2_sub.svg"), height=3, width=3)
plot_network_graph(muo_data, graph="FOXD2", layout='fr', color_nodes=F, node_size=5)
dev.off()

svg(paste0("CEBPA_sub.svg"), height=3, width=3)
plot_network_graph(muo_data, graph="CEBPA", layout='fr', color_nodes=F, node_size=5)
dev.off()

svg(paste0("ELF1_sub.svg"), height=3, width=3)
plot_network_graph(muo_data, graph="ELF1", layout='fr', color_nodes=F, node_size=5)
dev.off()

svg(paste0("FOXO1_sub.svg"), height=3, width=3)
plot_network_graph(muo_data, graph="FOXO1", layout='fr', color_nodes=F, node_size=5)
dev.off()

svg(paste0("POU2F2_sub.svg"), height=3, width=3)
plot_network_graph(muo_data, graph="POU2F2", layout='fr', color_nodes=F, node_size=5)
dev.off()

svg(paste0("CREB5_sub.svg"), height=3, width=3)
plot_network_graph(muo_data, graph="CREB5", layout='fr', color_nodes=F, node_size=5)
dev.off()

svg(paste0("TSHZ2_sub.svg"), height=3, width=3)
plot_network_graph(muo_data, graph="TSHZ2", layout='fr', color_nodes=F, node_size=5)
dev.off()

svg(paste0("RFX4_sub.svg"), height=3, width=3)
plot_network_graph(muo_data, graph="RFX4", layout='fr', color_nodes=F, node_size=5)
dev.off()

svg(paste0("NFIB_sub.svg"), height=3, width=3)
plot_network_graph(muo_data, graph="NFIB", layout='fr', color_nodes=F, node_size=5)
dev.off()

svg(paste0("RFX8_sub.svg"), height=3, width=3)
plot_network_graph(muo_data, graph="RFX8", layout='fr', color_nodes=F, node_size=5)
dev.off()

svg(paste0("ZNF883_sub.svg"), height=3, width=3)
plot_network_graph(muo_data, graph="ZNF883", layout='fr', color_nodes=F, node_size=5)
dev.off()

svg(paste0("ESRRG_sub.svg"), height=3, width=3)
plot_network_graph(muo_data, graph="ESRRG", layout='fr', color_nodes=F, node_size=5)
dev.off()

svg(paste0("HDX_sub.svg"), height=3, width=3)
plot_network_graph(muo_data, graph="HDX", layout='fr', color_nodes=F, node_size=5)
dev.off()

svg(paste0("ETV6_sub.svg"), height=3, width=3)
plot_network_graph(muo_data, graph="ETV6", layout='fr', color_nodes=F, node_size=5)
dev.off()

svg(paste0("ZNF618_sub.svg"), height=3, width=3)
plot_network_graph(muo_data, graph="ZNF618", layout='fr', color_nodes=F, node_size=5)
dev.off()

svg(paste0("PRDM16_sub.svg"), height=3, width=3)
plot_network_graph(muo_data, graph="PRDM16", layout='fr', color_nodes=F, node_size=5)
dev.off()

svg(paste0("RORA_sub.svg"), height=3, width=3)
plot_network_graph(muo_data, graph="RORA", layout='fr', color_nodes=F, node_size=5)
dev.off()

svg(paste0("BACH1_sub.svg"), height=3, width=3)
plot_network_graph(muo_data, graph="BACH1", layout='fr', color_nodes=F, node_size=5)
dev.off()
