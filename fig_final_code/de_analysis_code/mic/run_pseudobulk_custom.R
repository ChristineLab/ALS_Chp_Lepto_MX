library(dplyr)
library(magrittr)
library(purrr)
library(Seurat)
library(Libra)
library(edgeR)
library(DESeq2)
library(limma)
library(readr)

mic <- readRDS("../../merged.RDS")

rep_mapping <- c("Lepto_RNA_S10"="R1",
"Lepto_RNA_S11"="R2",
"Lepto_RNA_S12"="R3",
"Lepto_RNA_S16"="R4",
"Lepto_RNA_S17"="R5",
"Lepto_RNA_S18"="R6",
"Lepto_RNA_S19"="R7",
"Lepto_RNA_S20"="R8",
"Lepto_RNA_S25"="R9",
"Lepto_RNA_S26"="R10",
"Lepto_RNA_S27"="R11",
"Lepto_RNA_S28"="R12",
"Lepto_RNA_S33"="R13",
"Lepto_RNA_S35"="R14",
"Lepto_RNA_S36"="R15",
"Lepto_RNA_S37"="R16",
"Lepto_RNA_S38"="R17",
"Lepto_RNA_S39"="R18",
"Lepto_RNA_S4"="R19",
"Lepto_RNA_S40"="R20",
"Lepto_RNA_S9"="R21",
"Lepto_RNA_S13"="R1",
"Lepto_RNA_S14"="R2",
"Lepto_RNA_S15"="R3",
"Lepto_RNA_S21"="R4",
"Lepto_RNA_S22"="R5",
"Lepto_RNA_S24"="R6",
"Lepto_RNA_S29"="R7",
"Lepto_RNA_S30"="R8",
"Lepto_RNA_S31"="R9",
"Lepto_RNA_S32"="R10",
"Lepto_RNA_S5"="R11",
"Lepto_RNA_S6"="R12",
"Lepto_RNA_S7"="R13",
"Lepto_RNA_S8"="R14")

mic$replicate <- ifelse(mic$orig.ident %in% names(rep_mapping), rep_mapping[mic$orig.ident], NA)

label <- 'disease'
replicate <- 'replicate'
cell_type <- 'cell_type'

edgeR_res <- run_de(input = mic,replicate_col = "replicate",label_col = "disease",cell_type_col = cell_type,de_method = "edgeR",min_features = 15)
deseq_res <- run_de(input = mic,replicate_col = "replicate",label_col = "disease",cell_type_col = cell_type,de_method = "DESeq2",min_features = 15)

write.csv(edgeR_res,"edgeR_res.csv")
write.csv(deseq_res,"deseq_res.csv")

edgeR_res %>% group_by(cell_type ) %>% group_walk(~ write_csv(.x, paste0(.y$cell_type, "_edgeR_res.csv")))
deseq_res %>% group_by(cell_type ) %>% group_walk(~ write_csv(.x, paste0(.y$cell_type, "_deseq_res.csv")))


library(cowplot)
library(clusterProfiler)
library(org.Hs.eg.db)
library(ggpubr)
library(cowplot)
library(Seurat)
library(enrichplot)

library(org.Hs.eg.db)



genes <- edgeR_res[edgeR_res$p_val_adj<=0.05 & edgeR_res$avg_logFC>=0.5 & edgeR_res$cell_type=="Art_endo",]
genes <- AnnotationDbi::select(org.Hs.eg.db, keys = genes$gene,columns = c("ENTREZID", "SYMBOL"),keytype = "SYMBOL")

og_df <- enrichGO(genes$ENTREZID,OrgDb = org.Hs.eg.db, ont = "BP",readable = T)
og_df@result

EPI_UP <- AnnotationDbi::select(org.Hs.eg.db, keys = gens,columns = c("ENTREZID", "SYMBOL"),keytype = "SYMBOL")


ENDO_UP <- AnnotationDbi::select(hs, keys = (read.csv("DE_clean/wilcox/ENDO_ALS_vs_CTL_SIG_UP_DEG.csv"))$name,
                                 columns = c("ENTREZID", "SYMBOL"),
                                 keytype = "SYMBOL")

ENDO_DN <- AnnotationDbi::select(hs, keys = (read.csv("DE_clean/wilcox/ENDO_ALS_vs_CTL_SIG_DN_DEG.csv"))$name,
                                 columns = c("ENTREZID", "SYMBOL"),
                                 keytype = "SYMBOL")