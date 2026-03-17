library(dplyr)
library(magrittr)
library(purrr)
library(Seurat)
library(Libra)
library(edgeR)
library(DESeq2)
library(limma)
library(readr)

mic <- readRDS("../../chp_only.RDS")

rep_mapping <- c("ALS.1.MD.W1"="R1",
                 "ALS.10.LA.w3"="R2",
                 "ALS.11.LA.w3"="R3",
                 "ALS.13.MD.W4"="R4",
                 "ALS.14.MD.W4"="R5",
                 "ALS.17.MD.W5"="R6",
                 "ALS.18.MD.W5"="R7",
                 "ALS.2.MD.W1"="R8",
                 "ALS.21.MD.W6"="R9",
                 "ALS.22.MD.W6"="R10",
                 "ALS.23.LA.W6"="R11",
                 "ALS.25.MD.W7"="R12",
                 "ALS.26.MD.W7"="R13",
                 "ALS.27.LA.W7"="R14",
                 "ALS.29.LA.W8"="R15",
                 "ALS.30.LA.W8"="R16",
                 "ALS.31.LA.W8"="R17",
                 "ALS.33.MD.W9"="R18",
                 "ALS.34.MD.W9"="R19",
                 "ALS.37.MD.W10"="R20",
                 "ALS.38.MD.W10"="R21",
                 "ALS.5.MD.W2"="R22",
                 "ALS.6.MD.W2"="R23",
                 "ALS.9.LA.W3"="R24",
                 "CTL.12.LA.w3"="R1",
                 "CTL.15.MD.W4"="R2",
                 "CTL.16.MD.W4"="R3",
                 "CTL.19.LA.W5"="R4",
                 "CTL.20.LA.W5"="R5",
                 "CTL.24.MD.W6"="R6",
                 "CTL.28.LA.W7"="R7",
                 "CTL.3.MD.W1"="R8",
                 "CTL.32.MD.W8"="R9",
                 "CTL.35.MD.W9"="R10",
                 "CTL.36.MD.W9"="R11",
                 "CTL.39.LA.W10"="R12",
                 "CTL.4.MD.W1"="R13",
                 "CTL.7.MD.W2"="R14",
                 "CTL.8.MD.W2"="R15")

mic$replicate <- ifelse(mic$sample_condition %in% names(rep_mapping), rep_mapping[mic$sample_condition], NA)

label <- 'disease'
replicate <- 'replicate'
cell_type <- 'celltype3'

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