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
source("/restricted/projectnb/chengcancer/Chathura/projects/ALS_proposal_figures/ggpub_thems.R")
setwd("/restricted/projectnb/chengcancer/Chathura/projects/ALS_figures_new2_250714/fig1_global/de_analyis/")

cp_de <- Sys.glob(file.path("wilcox*_combined.txt"))

chp_list <- list()
for(fileNum in 1:length(cp_de))
{
  name <- cp_de[[fileNum]]
  name <- unlist(strsplit(name, "wilcox_"))[2]
  name <- unlist(strsplit(name, "_combined.txt"))[1]
  df <-  read.csv(cp_de[[fileNum]])
  df$ct <- name
  chp_list[[fileNum]] <- df
}
chp_con_df <- bind_rows(chp_list)
chp_con_df <- chp_con_df %>% mutate(dir= if_else(avg_log2FC>0,"up","dn"))
chp_con_df <-chp_con_df[chp_con_df$p_val_adj<=0.05,]



## Chp
chp_tbl <- as.data.frame(table(chp_con_df$ct,chp_con_df$dir))
chp_tbl[chp_tbl$Var2=="dn",]$Freq*-1
chp_tbl$Var2 <- factor(chp_tbl$Var2, levels = c("up", "dn"))

p_de_chp <- ggplot(chp_tbl, aes(x = Var1, y = Freq, fill = Var2)) +
  geom_bar(stat = "identity", position = "dodge") +
  scale_fill_manual(values = c("dn" = "blue", "up" = "red")) +
  theme_minimal() +
  labs(x = "Cell Type", y = "Frequency", fill = "Direction") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

#lepto
library(tidyverse)
chp_wide <- as.data.frame(chp_tbl) %>%
  pivot_wider(
    names_from = Var2,
    values_from = Freq,
    values_fill = 0
  )

write.csv(chp_wide,"combined_sc_deg.csv")