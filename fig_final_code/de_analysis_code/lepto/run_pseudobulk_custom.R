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
preprocessed <- readRDS("lepto_processed.RDS")


# merge MAC-hi and MAC-low as one celltype (to do DE on combined celltype)
preprocessed$celltype_merged <- dplyr::recode(
  as.character(preprocessed$cell_type),
  "MAC-hi" = "BAM",
  "MAC-low" = "BAM"
)

preprocessed$disease <- dplyr::recode(
  as.character(preprocessed$disease),
  "ALS" = "ALS",
  "CON" = "CTL"
)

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

preprocessed$sample_condition <- preprocessed$orig.ident
preprocessed$replicate <- recode(preprocessed$sample_condition, !!!rep_mapping)
preprocessed$disease <- relevel(factor(preprocessed$disease), ref = "CTL")

# Comment after saving 
#saveRDS(preprocessed,"lepto_final_preprocessed.RDS")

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


write.csv(res, "results/lepto_edger_de_full.csv", row.names = FALSE)
