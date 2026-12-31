rm(list=ls())
renv::load("/restricted/projectnb/chengcancer/Chathura/projects/renv_libra")
library(fgsea)
library(data.table)
library(ggplot2)

# Set to your own directory 
setwd("/restricted/projectnb/chengcancer/Chathura/projects/ALS_figures_new2_250714/new_sub_final_code/de_and_fgsea")
# Set to your own directory.   
# fgsea was run using following GMT files
#  "h.all.v2026.1.Hs.symbols.gmt",          
#  "c5.go.bp.v2026.1.Hs.symbols.gmt", 
#  "c2.cp.kegg_medicus.v2026.1.Hs.symbols.gmt",
#  "c2.cp.kegg_legacy.v2026.1.Hs.symbols.gmt"
GMT_DIR <- "/restricted/projectnb/chengcancer/Chathura/projects/protein_embed/msigdb_v2026.1.Hs_GMTs/"

RANK_COLUMN <- "avg_logFC"  

# pathway gene-set size windows
SIZE_WINDOWS <- list( "15_250"  = c(min = 15,  max = 250))

# Pick which collections to run
SELECTED <- c(
  "h.all.v2026.1.Hs.symbols.gmt",          
  "c5.go.bp.v2026.1.Hs.symbols.gmt", 
  "c2.cp.kegg_medicus.v2026.1.Hs.symbols.gmt",
  "c2.cp.kegg_legacy.v2026.1.Hs.symbols.gmt"
)

#resolve selected keys to GMT paths
gmt_paths <- file.path(GMT_DIR,
                       paste0(SELECTED))

missing <- !file.exists(gmt_paths)

if (any(missing)) {
  stop("GMT not found:\n", paste(gmt_paths[missing], collapse = "\n"))
}

names(gmt_paths) <- SELECTED

# Apply gmtPathways function from fgsea to all paths 
pw_cache <- lapply(gmt_paths, gmtPathways)

# For each GMT loaded filter by min and max number of genes 
filter_pw_by_size <- function(pw, min_genes, max_genes) {
  sizes <- lengths(pw)
  pw[sizes >= min_genes & sizes <= max_genes]
}


# Order DE results and format for fsea
order_df <- function(df, order_column) {
  df_ordered <- df[order(df[[order_column]]), ]
  sel_rank   <- df_ordered[, c("gene", order_column)]
  colnames(sel_rank) <- c("ID", "t")
  sel_rank <- aggregate(t ~ ID, data = sel_rank, FUN = mean)  # collapse dup symbols
  setNames(sel_rank$t, sel_rank$ID)
}


# List of files for fgsea
# Use edgeR results 
list_files <- c(
  Sys.glob("/restricted/projectnb/chengcancer/Chathura/projects/ALS_figures_new2_250714/new_sub_final_code/de_and_fgsea/results/*edger_de_full.csv")
)

outdir <- "results/fgsea_out"
dir.create(outdir, showWarnings = FALSE)

# Remove MT genes and RP genes 
MT_RP_REGEX <- "^(MT-|MT_|MTRNR|MTATP|MTCO|MTND|MTCYB|RP-|RP|RPS|RPLP|RPSA|MRPL|MRPS)"

for (df_file in list_files) {
  file_tag <- sub("\\.csv$", "", basename(df_file))
  message("==== FILE: ", file_tag, " ====")
  
  df_all <- read.csv(df_file, sep = ",", stringsAsFactors = FALSE)
  
  for (ct in sort(unique(df_all$cell_type))) {
      df <- df_all[df_all$cell_type == ct, ]
      if (nrow(df) == 0) next
     
      ranks <- order_df(df, RANK_COLUMN)
      # Remove MT and RP genes
      keep  <- !grepl(MT_RP_REGEX, names(ranks))
      ranks <- ranks[keep]
      
      ranks <- ranks[is.finite(ranks)]
      
      for (key in SELECTED) {
        for (win_tag in names(SIZE_WINDOWS)) {
          win      <- SIZE_WINDOWS[[win_tag]]
          pw_filt  <- filter_pw_by_size(pw_cache[[key]], win["min"], win["max"])
          
          if (length(pw_filt) == 0) {
            message("     [", key, " | ", win_tag,
                    "] no pathways in size window, skipped")
            next
          }
          message("     [", key, " | ", win_tag, "] ",
                  length(pw_filt), " pathways")
          
          res <- fgsea(pw_filt, ranks,
                       minSize = 15, maxSize = 500, eps = 0.0)
          prefix <- file.path(outdir,
                              paste0(ct,"__",file_tag, "__", key,
                                     "__", RANK_COLUMN, "__size_", win_tag))
          fwrite(res[order(pval), ],
                 file = paste0(prefix, "_fgseaRes.csv"),
                 sep = ",", sep2 = c("", " ", ""))
          write.csv(ranks, paste0(prefix, "_RANK.txt"))
        }
      }
    }
  }

message("Done. Results in: ", normalizePath(outdir))
