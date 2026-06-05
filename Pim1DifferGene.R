rm(list = ls()) # clear the environment 
library(readr)
setwd("~/Work2020/Projects/20221007Pim1BunkRNASeq")

wt_de <- read_csv("de_results/individual_samples/ONLY_WT_oxldl_vs_ctrl_all_samples.csv")
pim1_de <- read_csv("de_results/individual_samples/ONLY_PIM1KO_oxldl_vs_control_all_samples.csv")

#Pim1 Differ Gene Calculation
# wt_log2fc <- apoe_hfd_markers$avg_log2FC
# dko_hfd_log2fc <- dko_hfd_markers$avg_log2FC
wt_log2fc <- wt_de$log2FoldChange
pim1_log2fc <- pim1_de$log2FoldChange
names(wt_log2fc) <- wt_de$...1
names(pim1_log2fc) <- pim1_de$...1
fea_com_df <- data.frame()
for (row_name in names(wt_log2fc)) {
  if(!is.na(pim1_log2fc[row_name]))
  {
    new_data <- data.frame(
      rowname = row_name,
      wt_de_data = wt_log2fc[row_name],
      pim1_de_data = pim1_log2fc[row_name]
    )
    fea_com_df <- rbind(fea_com_df,new_data)
  }
  
}

fea_com_df$differ <- fea_com_df$dko_hfd_data-fea_com_df$apoe_hfd_data
fea_com_df$differ_abs <- abs(fea_com_df$differ)
fea_com_df <- fea_com_df[order(fea_com_df$differ_abs,decreasing = TRUE),]
write.xlsx(fea_com_df,paste(projectName,"/CD36DifferGene.xlsx", sep = ""))