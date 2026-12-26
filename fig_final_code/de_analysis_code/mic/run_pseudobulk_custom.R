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
preprocessed <- readRDS("mic_final_preprocessed.RDS")


preprocessed$cell_type  <- as.character(Idents(preprocessed))
preprocessed$celltype_merged <- "MIC"

## Replicate mapping (paired ALS/CTL)
rep_mapping <- c('ALS.1.MD.W1'="R1",'ALS.2.MD.W1'="R2",'ALS_S05_w2'="R3",
                 'ALS_S06_w2'="R4",'ALS_S09_w3'="R5",'ALS_S10_w3'="R6",
                 'CTL.3.MD.W1'="R1",'CTL.4.MD.W1'="R2",'CTL_S07_w2'="R3",
                 'CTL_S08_w2'="R4",'CTL_S11_w3'="R5",'CTL_S12_w3'="R6")


preprocessed$replicate <- recode(preprocessed$sample_condition, !!!rep_mapping)
preprocessed$disease <- relevel(factor(preprocessed$disease), ref = "CTL")

# Comment after saving 
#saveRDS(preprocessed,"mic_final_preprocessed.RDS")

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
  min_features  = 0
)


write.csv(res, "results/mic_edger_de_full.csv", row.names = FALSE)
