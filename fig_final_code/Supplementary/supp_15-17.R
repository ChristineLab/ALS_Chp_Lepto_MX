setwd("/restricted/projectnb/chengcancer/Chathura/projects/ALS_figures_new2_250714/psudo_sc_effect_coor")
library(Seurat)
library(dplyr)
library(reshape2)
library(scCustomize)
library(ggplot2)
library(cowplot)
library(ggpubr)
library(patchwork)
library(ComplexHeatmap)
library(Hmisc)
library(stringr)
library(RColorBrewer)
library(circlize)
library(ggpmisc)
source("/restricted/projectnb/chengcancer/Chathura/projects/ALS_proposal_figures/ggpub_thems.R")
setwd("/restricted/projectnb/chengcancer/Chathura/projects/ALS_figures_new_240310/supplementry/supp_psudobulk/")

cp_de <- Sys.glob(file.path("/restricted/projectnb/chengcancer/Chathura/projects/Chp_231011/analysis/chp_mic_removed/diff_exp_241006/sc_methods/wilcox*MASTres.txt"))
lepto_de <- Sys.glob(file.path("/restricted/projectnb/chengcancer/Chathura/projects/Lepto_231112/new_analysis_240301/harmony_correction/diff_exp_241006/sc_methods/wilcox*MASTres.txt"))
mic_de <-Sys.glob( file.path("/restricted/projectnb/chengcancer/Chathura/projects/MicroGlia_231106/analysis/240312_celltyping/diff_exp_240619/sc_methods/wilcox*MASTres.txt"))


cp_mic_de <- read.csv("/restricted/projectnb/chengcancer/Chathura/projects/Chp_231011/analysis/chp_mic_removed/diff_exp_241006/psudo_bulk/deseq_res.csv")
# add a new column for psudobulk 
cp_mic_de$ct_gene <- paste0(cp_mic_de$gene,"_",cp_mic_de$cell_type)


chp_list <- list()
for(fileNum in 1:length(cp_de))
{
  name <- cp_de[[fileNum]]
  name <- unlist(strsplit(name, "wilcox_chp_only.RDS."))[2]
  name <- unlist(strsplit(name, "0.1_fil_no_cnge_als.MASTres.txt"))[1]
  df <-  read.csv(cp_de[[fileNum]])
  df$ct <- name
  chp_list[[fileNum]] <- df
}
chp_con_df <- bind_rows(chp_list)
chp_con_df <- chp_con_df %>% mutate(dir= if_else(avg_log2FC>0,"up","dn"))

# add a new column 
chp_con_df$ct_gene <- paste0(chp_con_df$primerid,"_",chp_con_df$ct)

# merge psudobulk and sc
merged_df_chp <- merge(chp_con_df, cp_mic_de, by = c("ct_gene"))

# Faceted scatter plot
merged_df_chp$ct <- gsub("CPlo-BAM", "MAC-low", merged_df_chp$ct )
merged_df_chp$ct <- gsub("CPhi-BAM", "MAC-hi", merged_df_chp$ct )

# Value map
map <- c("CPhi-BAM" = "MAC", "CPlo-BAM" = "MAC",
         "ENDO" = "Endo","EPEN" ="EPEN","MESEN"="MESEN",
         "EPI" ="EPI", "TCELL"="TCELL"  )

merged_df_chp <- merged_df_chp %>%
  mutate(ct_new = recode(cell_type, !!!map))

merged_df_chp$ct_new_gene <- paste0(merged_df_chp$primerid,"_",merged_df_chp$ct_new )


p_chp_psudo_bulk <- ggplot(merged_df_chp, aes(x = avg_log2FC, y = avg_logFC)) +
  geom_point(color = "salmon", alpha = 0.6, size = 1, shape = 16) +
  geom_smooth(method = "lm", se = TRUE, color = "blue") +
  facet_wrap(~ ct) +
  theme_minimal()+
  labs(
    x = "Average Deseq2 log2 Fold Change",
    y = "Average wilcox log2 Fold Change"
  )+  # --- Add R, R-squared, and p-value ---
  stat_cor(
    aes(label = paste(..r.label.., ..rr.label.., ..p.label.., sep = "~`,`~")), # Shows R, R^2, and p-value
    method = "pearson",         # Correlation method
    label.x.npc = "left",       # Position horizontally (0 = left, 0.5 = center, 1 = right)
    label.y.npc = "top",        # Position vertically (0 = bottom, 0.5 = center, 1 = top)
    # You can also use absolute coordinates if npc doesn't give enough control:
    # label.x = -4,               # Adjust based on your data range
    # label.y = 4,                # Adjust based on your data range
    hjust = 0,                  # Horizontal justification of the text block (0=left, 0.5=center, 1=right)
    vjust = 1.2,                # Vertical justification (0=bottom, 0.5=middle, 1=top); >1 moves it further up
    size = 3,                   # Text size
    p.accuracy = 0.001,         # How to display p-values (e.g., <0.001)
    r.accuracy = 0.01           # Number of decimal places for R and R-squared
  )

## from Ct NEW
p_chp_psudo_bulk_ct_new <- ggplot(merged_df_chp, aes(x = avg_log2FC, y = avg_logFC)) +
  geom_point(color = "salmon", alpha = 0.6, size = 1, shape = 16) +
  geom_smooth(method = "lm", se = TRUE, color = "blue") +
  facet_wrap(~ ct_new) +
  theme_minimal()+
  labs(
    x = "Average Deseq2 log2 Fold Change",
    y = "Average wilcox log2 Fold Change"
  )+  # --- Add R, R-squared, and p-value ---
  stat_cor(
    aes(label = paste(..r.label.., ..rr.label.., ..p.label.., sep = "~`,`~")), # Shows R, R^2, and p-value
    method = "pearson",         # Correlation method
    label.x.npc = "left",       # Position horizontally (0 = left, 0.5 = center, 1 = right)
    label.y.npc = "top",        # Position vertically (0 = bottom, 0.5 = center, 1 = top)
    # You can also use absolute coordinates if npc doesn't give enough control:
    # label.x = -4,               # Adjust based on your data range
    label.y = 4,                # Adjust based on your data range
    hjust = 0,                  # Horizontal justification of the text block (0=left, 0.5=center, 1=right)
    vjust = 3,                # Vertical justification (0=bottom, 0.5=middle, 1=top); >1 moves it further up
    size = 3,                   # Text size
    p.accuracy = 0.001,         # How to display p-values (e.g., <0.001)
    r.accuracy = 0.01           # Number of decimal places for R and R-squared
  )

### lepto 
lepto_psu_de <- read.csv("/restricted/projectnb/chengcancer/Chathura/projects/Lepto_231112/new_analysis_240301/harmony_correction_mic_removed_240430/psudo_bulk/deseq_res.csv")
lepto_psu_de$ct_gene <- paste0(lepto_psu_de$gene,"_",lepto_psu_de$cell_type)

lepto_list <- list()
for(fileNum in 1:length(lepto_de))
{
  name <- lepto_de[[fileNum]]
  name <- unlist(strsplit(name, "wilcox_merged.RDS."))[2]
  name <- unlist(strsplit(name, "0.1_fil_no_cnge_als.MASTres.txt"))[1]
  df <-  read.csv(lepto_de[[fileNum]])
  df$ct <- name
  lepto_list[[fileNum]] <- df
}

lepto_con_df <- bind_rows(lepto_list)

lepto_con_df$ct <- gsub("art_endo", "Art_endo", lepto_con_df$ct )
lepto_con_df$ct <- gsub("cap_endo", "Cap_endo", lepto_con_df$ct )
lepto_con_df$ct <- gsub("vein_endo", "Vein_endo", lepto_con_df$ct )
lepto_con_df$ct <- gsub("peri", "Peri", lepto_con_df$ct )
lepto_con_df$ct <- gsub("MAC-MRC-low", "MAC-MRC-lo", lepto_con_df$ct )
lepto_con_df$ct <- gsub("TCLL", "TCELL", lepto_con_df$ct )

# add a new column 
lepto_con_df$ct_gene <- paste0(lepto_con_df$primerid,"_",lepto_con_df$ct)
# merge psudobulk and sc
merged_df_lepto <- merge(lepto_con_df, lepto_psu_de, by = c("ct_gene"))

# Faceted scatter plot
merged_df_lepto$ct <- gsub("MAC-MRC-hi", "MAC-hi", merged_df_lepto$ct )
merged_df_lepto$ct <- gsub("MAC-MRC-lo", "MAC-low", merged_df_lepto$ct )

# Value map
map <- c("Art_endo"="Endo","Cap_endo"="Endo","Fibro_1"="Fibro","Fibro_2"="Fibro", "Fibro_3"= "Fibro" ,
         "Fibro_4"="Fibro","MAC-MRC-hi" ="MAC","MAC-MRC-lo" ="MAC","Peri"="Peri","SMC"="SMC","TCELL"="TCELL","Vein_endo"="Endo") 

merged_df_lepto <- merged_df_lepto %>%
  mutate(ct_new = recode(cell_type, !!!map))

merged_df_lepto$ct_new_gene <- paste0(merged_df_lepto$primerid,"_",merged_df_lepto$ct_new )

p_lepto_psudo_bulk <- ggplot(merged_df_lepto, aes(x = avg_log2FC, y = avg_logFC)) +
  geom_point(color = "salmon", alpha = 0.6, size = 1, shape = 16) +
  geom_smooth(method = "lm", se = TRUE, color = "blue") +
  facet_wrap(~ ct) +
  theme_minimal()+
  labs(
    x = "Average Deseq2 log2 Fold Change",
    y = "Average wilcox log2 Fold Change"
  )


p_lepto_psudo_bulk_ggpmisc <- ggplot(merged_df_lepto, aes(x = avg_log2FC, y = avg_logFC)) +
  geom_point(color = "salmon", alpha = 0.6, size = 1, shape = 16) +
  geom_smooth(method = "lm", se = TRUE, color = "blue") + # Linear model line
  facet_wrap(~ ct) +
  theme_minimal() +
  labs(
    title = "Comparison of log2 Fold Changes (Wilcox vs DESeq2)", # Optional title
    x = "Average DESeq2 log2 Fold Change",
    y = "Average Wilcox log2 Fold Change"
  ) +
  # --- Add R, R-squared, and p-value ---
  stat_cor(
    aes(label = paste(..r.label.., ..rr.label.., ..p.label.., sep = "~`,`~")), # Shows R, R^2, and p-value
    method = "pearson",         # Correlation method
    label.x.npc = "left",       # Position horizontally (0 = left, 0.5 = center, 1 = right)
    label.y.npc = "top",        # Position vertically (0 = bottom, 0.5 = center, 1 = top)
    # You can also use absolute coordinates if npc doesn't give enough control:
    # label.x = -4,               # Adjust based on your data range
    # label.y = 4,                # Adjust based on your data range
    hjust = 0,                  # Horizontal justification of the text block (0=left, 0.5=center, 1=right)
    vjust = 1.2,                # Vertical justification (0=bottom, 0.5=middle, 1=top); >1 moves it further up
    size = 3,                   # Text size
    p.accuracy = 0.001,         # How to display p-values (e.g., <0.001)
    r.accuracy = 0.01           # Number of decimal places for R and R-squared
  )

# Print the plot
print(p_lepto_psudo_bulk)


p_lepto_psudo_bulk_ct_new <- ggplot(merged_df_lepto, aes(x = avg_log2FC, y = avg_logFC)) +
  geom_point(color = "salmon", alpha = 0.6, size = 1, shape = 16) +
  geom_smooth(method = "lm", se = TRUE, color = "blue") +
  facet_wrap(~ ct_new) +
  theme_minimal()+
  labs(
    x = "Average Deseq2 log2 Fold Change",
    y = "Average wilcox log2 Fold Change"
  )+  # --- Add R, R-squared, and p-value ---
  stat_cor(
    aes(label = paste(..r.label.., ..rr.label.., ..p.label.., sep = "~`,`~")), # Shows R, R^2, and p-value
    method = "pearson",         # Correlation method
    label.x.npc = "left",       # Position horizontally (0 = left, 0.5 = center, 1 = right)
    label.y.npc = "top",        # Position vertically (0 = bottom, 0.5 = center, 1 = top)
    # You can also use absolute coordinates if npc doesn't give enough control:
    # label.x = -4,               # Adjust based on your data range
    label.y = 4,                # Adjust based on your data range
    hjust = 0,                  # Horizontal justification of the text block (0=left, 0.5=center, 1=right)
    vjust = 3,                # Vertical justification (0=bottom, 0.5=middle, 1=top); >1 moves it further up
    size = 3,                   # Text size
    p.accuracy = 0.001,         # How to display p-values (e.g., <0.001)
    r.accuracy = 0.01           # Number of decimal places for R and R-squared
  )

### mic pusdo bulk 
mic_de_pus <- read.csv("/restricted/projectnb/chengcancer/Chathura/projects/MicroGlia_231106/analysis/240312_celltyping/psudo_bulk_new_250605/deseq_res_mic.csv")
# add a new column for psudobulk 
mic_de_pus$ct_gene <- paste0(mic_de_pus$gene,"_",mic_de_pus$cell_type)

mic_list <- list()
for(fileNum in 1:length(mic_de))
{
  name <- mic_de[[fileNum]]
  name <- unlist(strsplit(name, "wilcox_Microglia_meta_added_240418."))[2]
  name <- unlist(strsplit(name, "0.1_fil_no_cnge_als.MASTres.txt"))[1]
  df <-  read.csv(mic_de[[fileNum]])
  df$ct <- name
  mic_list[[fileNum]] <- df 
}

mic_con_df <- bind_rows(mic_list)


# add a new column 
mic_con_df$ct_gene <- paste0(mic_con_df$primerid,"_",mic_con_df$ct)

# merge psudobulk and sc
merged_df_chp <- merge(mic_con_df, mic_de_pus, by = c("ct_gene"))

p_mic_psudo_bulk <- ggplot(merged_df_chp, aes(x = avg_log2FC, y = avg_logFC)) +
  geom_point(color = "salmon", alpha = 0.6, size = 1, shape = 16) +
  geom_smooth(method = "lm", se = TRUE, color = "blue") +
  #facet_wrap(~ ct) +
  theme_minimal()+
  labs(
    x = "Average Deseq2 log2 Fold Change",
    y = "Average wilcox log2 Fold Change"
  )+  # --- Add R, R-squared, and p-value ---
  stat_cor(
    aes(label = paste(..r.label.., ..rr.label.., ..p.label.., sep = "~`,`~")), # Shows R, R^2, and p-value
    method = "pearson",         # Correlation method
    label.x.npc = "left",       # Position horizontally (0 = left, 0.5 = center, 1 = right)
    label.y.npc = "top",        # Position vertically (0 = bottom, 0.5 = center, 1 = top)
    # You can also use absolute coordinates if npc doesn't give enough control:
    # label.x = -4,               # Adjust based on your data range
    # label.y = 4,                # Adjust based on your data range
    hjust = 0,                  # Horizontal justification of the text block (0=left, 0.5=center, 1=right)
    vjust = 1.2,                # Vertical justification (0=bottom, 0.5=middle, 1=top); >1 moves it further up
    size = 3,                   # Text size
    p.accuracy = 0.001,         # How to display p-values (e.g., <0.001)
    r.accuracy = 0.01           # Number of decimal places for R and R-squared
  )




