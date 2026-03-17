library(Pando)
library(tidyverse)
library(GenomicRanges)
library(Seurat)

data('phastConsElements20Mammals.UCSC.hg38')
## preprocessing commented after filtring 
muo_data <- read_rds('../merged_peak_act_added.RDS')
muo_data <- UpdateSeuratObject(muo_data)
muo_data[['RNA']]
muo_data[['peaks']]

DefaultAssay(muo_data) <- "peaks"
peak_muo <- muo_data
features.keep <- as.character(seqnames(granges(peak_muo))) %in% standardChromosomes(granges(peak_muo))
peak_muo <- peak_muo[features.keep, ] 

muo_data[["peaks"]] <- peak_muo[["peaks"]]
DefaultAssay(muo_data) <- "RNA"
muo_data <- FindVariableFeatures(nfeatures=8000,muo_data)
#saveRDS(muo_data,"cmb_fil_pando.RDS")
###########

muo_data <- read_rds('cmb_fil_pando.RDS')
muo_data <- FindVariableFeatures(nfeatures=8000,muo_data)

muo_data <- initiate_grn(
  muo_data,
  rna_assay = 'RNA',
  peak_assay = 'peaks',
  regions = phastConsElements20Mammals.UCSC.hg38 
)


#saveRDS(muo_data,"initiate_grn_muo_data.RDS")
muo_data <- readRDS("initiate_grn_muo_data.RDS")
regions <- NetworkRegions(muo_data)
regions@ranges

data('motifs')
data('motif2tf')

motif2tf_use <- motif2tf
motifs_use <- motifs[unique(motif2tf_use$motif)]

library(BSgenome.Hsapiens.UCSC.hg38)

muo_data <- find_motifs(
  muo_data, 
  pfm = motifs_use, 
  motif_tfs = motif2tf_use,
  genome = BSgenome.Hsapiens.UCSC.hg38
)

library(doParallel)
registerDoParallel(20)

grn_signac_glm <- infer_grn(muo_data,
                            peak_to_gene_method='Signac',
                            parallel = T,
                            tf_cor = 0.05,
                            method="glm",
                            family="gaussian",
                            scale=T,
                            verbose=T)
#saveRDS(grn_signac_glm,"grn_signac_glm_8000_var.RDS")

#grn_signac_glm <- readRDS("grn_signac_glm_8000_var.RDS")
mod_grn_signac_glm <- find_modules(
  grn_signac_glm, 
  p_thresh = 0.05,
  nvar_thresh = 2, 
  min_genes_per_module = 5, 
  rsq_thresh = 0.05
)

regulons <- NetworkModules(mod_grn_signac_glm)
positive_regulons <- regulons@features[['genes_pos']]
positive_regulons <- positive_regulons[lengths(positive_regulons) > 10]
negative_regulons <- regulons@features[['genes_neg']]
negative_regulons <- negative_regulons[lengths(negative_regulons) > 10]



features_to_plot <- 
  muo_data <- get_network_graph(mod_grn_signac_glm, graph_name='umap_graph')
#ggsave('netwrok.png', width=15, height=15, units='cm')
network_p <- plot_network_graph(muo_data, graph='umap_graph')

svg("network_p.svg",width = 5,height = 5)
network_p
dev.off()


muo_data <- get_network_graph(
  muo_data, 
  graph_name = 'full_graph', 
  umap_method = 'none'
)

muo_full <- get_network_graph(mod_grn_signac_glm, graph_name='full_graph')
ful_grn <- muo_full@grn
ful_grn@networks$glm_network@graphs$full_graph
saveRDS(ful_grn@networks$glm_network@graphs$full_graph,"full_network.rds")

muo_nw <- get_network_graph(mod_grn_signac_glm, graph_name='umap_graph')
grn <- muo_data@grn
saveRDS("network.rds",grn@networks$glm_network@graphs)

muo_data <- get_network_graph(
  mod_grn_signac_glm, 
  graph_name = 'full_graph', 
  umap_method = 'none'
)

muo_data_RUNX1 <- get_tf_network(muo_data, tf='RUNX1', graph='full_graph')
p_RUNX1 <- plot_tf_network(muo_data_RUNX1, tf='RUNX1',text_size = 5,node_size=2)
ggsave('netwrok_RUNX1.png', width=25, height=25, units='cm')

gene_vector <- c("RUNX1", "ARHGAP24", "CDH11", "CIITA", "CMIP", "CREB5", "ELMO1",
                 "ENG", "EPHA4", "FBXL7", "FGFR2", "FLI1", "FMNL3",
                 "FRMD4A", "GLIS3", "GRM8", "HBEGF", "IKZF1", "KAZN",
                 "LMX1A", "MAML3", "MAST4", "OTX2-AS1", "PDGFB", "PIK3R5",
                 "PLXNA2", "PPARGC1A", "RBMS3", "RGS1", "RUNX2", "RUNX3",
                 "SKAP2", "SLC1A3", "SORL1", "SOX6", "TBXAS1", "TENM2",
                 "ZEB2", "ZNF521", "ZNF804A")

muo_data <- get_network_graph(
  mod_grn_signac_glm, 
  graph_name = 'RUNX1_graph', 
  umap_method = 'none',
  features = gene_vector
)

p_RUNX1 <- plot_network_graph(muo_data, graph='RUNX1_graph', layout='fr', color_nodes=F, node_size=5)
ggsave('netwrok_RUNX1.png', width=25, height=25, units='cm')

meu_seu <- muo_data@data 
DefaultAssay(meu_seu) <- "RNA"
mod_act_pos <- AddModuleScore(meu_seu,
                              features = positive_regulons,
                              name = "regulon_")@meta.data
td1 <- mod_act_pos[,grep("^regulon_", colnames(mod_act_pos))] %>% setNames(paste0(names(positive_regulons),"(+)"))
td2 <- mod_act_pos[,!grepl("^regulon_", colnames(mod_act_pos))]
td3 <- cbind(td2,td1)
write.csv(td3,"mod_act_pos.csv")

mod_act_neg <- AddModuleScore(meu_seu,
                              features = negative_regulons,
                              name = "regulon_")@meta.data

td1 <- mod_act_neg[,grep("^regulon_", colnames(mod_act_neg))] %>% setNames(paste0(names(negative_regulons),"(-)"))
td2 <- mod_act_neg[,!grepl("^regulon_", colnames(mod_act_neg))]
td3 <- cbind(td2,td1)
write.csv(td3,"mod_act_neg.csv")

seurat[['regulon']] <- CreateAssayObject(data = t(cbind(mod_act_pos, mod_act_neg)))
