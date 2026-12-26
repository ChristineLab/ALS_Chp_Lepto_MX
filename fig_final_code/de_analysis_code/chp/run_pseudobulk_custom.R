rm(list=ls())
renv::load("/restricted/projectnb/chengcancer/Chathura/projects/renv_libra")
library(dplyr)
library(magrittr)
library(purrr)
library(Seurat)
library(Libra)
library(edgeR)
library(DESeq2)
library(limma)
library(readr)
library(SingleCellExperiment)

# Change to a different directory 
setwd("/restricted/projectnb/chengcancer/Chathura/projects/ALS_figures_new2_250714/new_sub_final_code/de_and_fgsea")

# Download objects from 10.5281/zenodo.25514041 and point to that object 
preprocessed <- readRDS("chp_processed.RDS")

# merge MAC-hi and MAC-low as one celltype (to do DE on combined celltype)
preprocessed$celltype_merged <- dplyr::recode(
  as.character(preprocessed$cell_type),
  "MAC-hi" = "BAM",
  "MAC-low" = "BAM"
)

rep_mapping <- c("ALS.1.MD.W1"="R1","ALS.10.LA.w3"="R2","ALS.11.LA.w3"="R3",
                 "ALS.13.MD.W4"="R4","ALS.14.MD.W4"="R5","ALS.17.MD.W5"="R6",
                 "ALS.18.MD.W5"="R7","ALS.2.MD.W1"="R8","ALS.21.MD.W6"="R9",
                 "ALS.22.MD.W6"="R10","ALS.23.LA.W6"="R11","ALS.25.MD.W7"="R12",
                 "ALS.26.MD.W7"="R13","ALS.27.LA.W7"="R14","ALS.29.LA.W8"="R15",
                 "ALS.30.LA.W8"="R16","ALS.31.LA.W8"="R17","ALS.33.MD.W9"="R18",
                 "ALS.34.MD.W9"="R19","ALS.37.MD.W10"="R20","ALS.38.MD.W10"="R21",
                 "ALS.5.MD.W2"="R22","ALS.6.MD.W2"="R23","ALS.9.LA.W3"="R24",
                 "CTL.12.LA.w3"="R1","CTL.15.MD.W4"="R2","CTL.16.MD.W4"="R3",
                 "CTL.19.LA.W5"="R4","CTL.20.LA.W5"="R5","CTL.24.MD.W6"="R6",
                 "CTL.28.LA.W7"="R7","CTL.3.MD.W1"="R8","CTL.32.MD.W8"="R9",
                 "CTL.35.MD.W9"="R10","CTL.36.MD.W9"="R11","CTL.39.LA.W10"="R12",
                 "CTL.4.MD.W1"="R13","CTL.7.MD.W2"="R14","CTL.8.MD.W2"="R15")

preprocessed$replicate <- recode(preprocessed$sample_condition, !!!rep_mapping)
preprocessed$disease <- relevel(factor(preprocessed$disease), ref = "CTL")

#saveRDS(preprocessed,"chp_final_preprocessed.RDS")

## Build SCE
assay_use <- "RNA"
counts_mat <- if (packageVersion("SeuratObject") >= "5.0.0") {
  GetAssayData(preprocessed, assay = assay_use, layer = "counts")
} else {
  GetAssayData(preprocessed, assay = assay_use, slot = "counts")
}


cell_md <- preprocessed@meta.data

gene_md <- data.frame(gene_id = rownames(counts_mat), row.names = rownames(counts_mat))
#Build a SingleCellExperiment

sce <- SingleCellExperiment(
  assays  = list(counts = counts_mat),
  colData = cell_md,
  rowData = gene_md
)

# DE configurations
de_configs <- list(
 list(name = "edgeR-QLF",    method = "edgeR",  type = "QLF")
)

# Cell type col to test 
ct_cols <- c("cell_type")

dir.create("results", showWarnings = FALSE)

res = run_de(
  input         = sce,
  replicate_col = "replicate",
  label_col     = "disease",
  cell_type_col = ct_cols[1],
  de_family     = "pseudobulk",
  de_method     = "edgeR",
  de_type       = "QLF",
  min_features  = 15
  )


write.csv(res, "results/chp_edger_de_full.csv", row.names = FALSE)

