rm(list=ls())
library(dplyr)
library(stringr)
library(cluster)
library(stats)
library(proxy)
library(ComplexHeatmap)
library(circlize)
library(tidyverse)
source("/restricted/projectnb/chengcancer/Chathura/projects/opioid_240709/opoid_figures_new_250408/functions.R")
setwd("/restricted/projectnb/chengcancer/Chathura/projects/ALS_figures_new2_250714/psudo_sc_fgsea_coor/fgsea_comp/")

N =50
read_fgsea_results <- function(path,
                               pattern,
                               method_label = NULL) {
  
  files <- list.files(
    path = path,
    pattern = pattern,
    full.names = TRUE
  )
  
  fgsea_list <- lapply(files, read.csv, stringsAsFactors = FALSE)
  
  names(fgsea_list) <- sub(pattern, "", basename(files))
  
  fgsea_df <- dplyr::bind_rows(
    fgsea_list,
    .id = "comparison"
  )
  
  if (!is.null(method_label)) {
    fgsea_df$method <- method_label
  }
  
  fgsea_df$celltype_pw <- paste0(
    fgsea_df$comparison, "_", fgsea_df$pathway
  )
  
  fgsea_df
}

compare_go_overlap <- function(df1, df2, ct_col, go_col, cts) {
  
  lapply(cts, function(c) {
    
    go1 <- df1 %>%
      filter(.data[[ct_col]] == c) %>%
      pull(.data[[go_col]]) %>%
      unique()
    
    go2 <- df2 %>%
      filter(.data[[ct_col]] == c) %>%
      pull(.data[[go_col]]) %>%
      unique()
    
    common_go <- intersect(go1, go2)
    
    tibble(
      ct = c,
      n_go_df1 = length(go1),
      n_go_df2 = length(go2),
      common_go = list(common_go),
      common_go_num = length(intersect(go1, go2)),
      df1_only = list(setdiff(go1, go2)),
      df2_only = list(setdiff(go2, go1))
    )
  }) %>%
    bind_rows()
}


#chp
path_chp_sc <- "/restricted/projectnb/chengcancer/Chathura/projects/Chp_231011/analysis/chp_mic_removed/diff_exp_241006/sc_methods/fgesa_analysis/"
pattern_chp_sc <- "_GOBP_HALLMARK.gmt_fdr_fgseaRes_fc_rank_fgseaRes.csv$"

fgsea_df_chp_sc <- read_fgsea_results(
  path = path_chp_sc,
  pattern = pattern_chp_sc,
  method_label = "scRNA"
)

path_chp_psu <- "/restricted/projectnb/chengcancer/Chathura/projects/Chp_231011/analysis/chp_mic_removed/diff_exp_241006/psudo_bulk/fgesa_analysis/"
pattern_chp_psu <- "_deseq_res_GOBP_HALLMARK.gmt_fdr_fgseaRes_fc_rank_fgseaRes.csv"

fgsea_df_chp_psu <- read_fgsea_results(
  path = path_chp_psu,
  pattern = pattern_chp_psu,
  method_label = "psudo"
)


set.seed(123)
n_iter <- 1000

chp_overlap_1000 <- map_dfr(seq_len(n_iter), function(i) {
  psudo_100 <- fgsea_df_chp_psu %>%
    group_by(comparison) %>%
    filter(NES>0) %>%
    slice_sample(n = N) %>%
    ungroup()
  
  sc_100 <- fgsea_df_chp_sc %>%
    group_by(comparison) %>%
    filter(NES>0) %>%
    slice_sample(n = N) %>%
    ungroup()
  
  cts_chp <- intersect(
    unique(psudo_100$comparison),
    unique(sc_100$comparison)
  )
  
  res <- compare_go_overlap(
    df1 = sc_100,
    df2 = psudo_100,
    ct_col = "comparison",
    go_col = "pathway",
    cts = cts_chp
  )
  
  res$iter <- i   # keep iteration index
  res
})
###########


##lepto
path_lepto_sc <- "/restricted/projectnb/chengcancer/Chathura/projects/Lepto_231112/new_analysis_240301/harmony_correction/diff_exp_241006/sc_methods/fgesa_analysis/"
pattern_lepto_sc <- "_GOBP_HALLMARK.gmt_fdr_fgseaRes_fc_rank_fgseaRes.csv$"
fgsea_df_lepto_sc <- read_fgsea_results(
  path = path_lepto_sc,
  pattern = pattern_lepto_sc,
  method_label = "scRNA"
)

path_lepto_psu <- "/restricted/projectnb/chengcancer/Chathura/projects/Lepto_231112/new_analysis_240301/harmony_correction/diff_exp_241006/pusdo_bulk/fgesa_analysis/"
pattern_lepto_psu <- "_deseq_res_GOBP_HALLMARK.gmt_fdr_fgseaRes_fc_rank_fgseaRes.csv"
fgsea_df_lepto_psu <- read_fgsea_results(
  path = path_lepto_psu,
  pattern = pattern_lepto_psu,
  method_label = "psu"
)

lepto_overlap_1000 <- map_dfr(seq_len(n_iter), function(i) {
  psudo_100 <- fgsea_df_lepto_psu %>%
    group_by(comparison) %>%
    filter(NES>0) %>%
    slice_sample(n = N) %>%
    ungroup()
  
  sc_100 <- fgsea_df_lepto_sc %>%
    group_by(comparison) %>%
    filter(NES>0) %>%
    slice_sample(n = N) %>%
    ungroup()
  
  cts_chp <- intersect(
    unique(psudo_100$comparison),
    unique(sc_100$comparison)
  )
  
  res <- compare_go_overlap(
    df1 = sc_100,
    df2 = psudo_100,
    ct_col = "comparison",
    go_col = "pathway",
    cts = cts_chp
  )
  
  res$iter <- i   # keep iteration index
  res
})


## 
# mic

path_mic_sc <- "/restricted/projectnb/chengcancer/Chathura/projects/MicroGlia_231106/analysis/240312_celltyping/diff_exp_240619/sc_methods/fgesa_analysis/"
pattern_mic_sc <-  "_GOBP_HALLMARK.gmt_fdr_fgseaRes_fc_rank_fgseaRes.csv$"
fgsea_df_mic_sc <- read_fgsea_results(
  path = path_mic_sc,
  pattern = pattern_mic_sc,
  method_label = "scRNA"
)

path_mic_psu <- "/restricted/projectnb/chengcancer/Chathura/projects/MicroGlia_231106/analysis/240312_celltyping/psudo_bulk_new_250605/fgesa_analysis/"
pattern_mic_psu <- "_deseq_res_GOBP_HALLMARK.gmt_fdr_fgseaRes_fc_rank_fgseaRes.csv"
fgsea_df_mic_psu <- read_fgsea_results(
  path = path_mic_psu,
  pattern = pattern_mic_psu,
  method_label = "psu"
)

mic_overlap_1000 <- map_dfr(seq_len(n_iter), function(i) {
  psudo_100 <- fgsea_df_mic_psu %>%
    group_by(comparison) %>%
    filter(NES>0) %>%
    slice_sample(n = N) %>%
    ungroup()
  
  sc_100 <- fgsea_df_mic_sc %>%
    group_by(comparison) %>%
    filter(NES>0) %>%
    slice_sample(n = N) %>%
    ungroup()
  
  cts_chp <- intersect(
    unique(psudo_100$comparison),
    unique(sc_100$comparison)
  )
  
  res <- compare_go_overlap(
    df1 = sc_100,
    df2 = psudo_100,
    ct_col = "comparison",
    go_col = "pathway",
    cts = cts_chp
  )
  
  res$iter <- i   # keep iteration index
  res
})

mic_overlap_1000["region"] = "mic"
lepto_overlap_1000["region"] = "lepto"
chp_overlap_1000["region"] = "chp"

all_merged <- bind_rows(mic_overlap_1000,lepto_overlap_1000,chp_overlap_1000)

all_merged_out <- all_merged %>%
  mutate(
    common_go = sapply(common_go, paste, collapse = "; "),
    df1_only  = sapply(df1_only, paste, collapse = "; "),
    df2_only  = sapply(df2_only, paste, collapse = "; ")
  )


write.csv(all_merged_out, "overlap_1000_random_go_top50_up.csv", row.names = FALSE)

