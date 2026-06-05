rm(list = ls()) # clear the environment 
library(readxl)
library(reshape2)
library(ggplot2)
library(readr)
library(org.Mm.eg.db)
library(clusterProfiler)
library(ggplot2)
library(enrichplot)
library(dplyr)
library(openxlsx)
library(stringr)
library(readr)
setwd("~/Work2020/Projects/20221007Pim1BunkRNASeq")

# ONLY_OXLDL_pim1ko_vs_wt_all_samples <- read_csv("de_results/individual_samples/ONLY_OXLDL_pim1ko_vs_wt_all_samples.csv")
# ONLY_PIM1KO_oxldl_vs_control_all_samples <- read_csv("de_results/individual_samples/ONLY_PIM1KO_oxldl_vs_control_all_samples.csv")
# ONLY_UNTREATED_pim1ko_vs_wt_all_samples <- read_csv("de_results/individual_samples/ONLY_UNTREATED_pim1ko_vs_wt_all_samples.csv")
# ONLY_WT_oxldl_vs_ctrl_all_samples <- read_csv("de_results/individual_samples/ONLY_WT_oxldl_vs_ctrl_all_samples.csv")

files<-dir("de_results/individual_samples")
fileName<-""
for(fileName in files)
{
  print(fileName)
  degFile <- read_csv(paste("de_results/individual_samples/",fileName,sep =""))
  
  #Extract the log fold changes for GSEA
  cluster_lfcs <- degFile$log2FoldChange
  names(cluster_lfcs) <- mapIds(org.Mm.eg.db, keys = degFile$...1, keytype = "SYMBOL", column = "ENTREZID")
  
  #Remove genes without ENTREZ IDs
  cluster_lfcs <- cluster_lfcs[!is.na(names(cluster_lfcs))]
  cluster_lfcs <- cluster_lfcs[!is.infinite(cluster_lfcs)]
  cluster_lfcs <- cluster_lfcs[!is.na(cluster_lfcs)]
  #Reorder the genes into descending order
  cluster_lfcs <- cluster_lfcs[order(cluster_lfcs, decreasing = TRUE)]
  
  #I've set the pvalue cutoff to 1 so we see all results (including non-significant)
  cluster2_vs_0_kegg <- gseKEGG(geneList = cluster_lfcs, organism = "mmu",pvalueCutoff = 1)
  
  cluster2_vs_0_kegg <- setReadable(cluster2_vs_0_kegg, OrgDb = org.Mm.eg.db, keyType = "ENTREZID")
  
  View(cluster2_vs_0_kegg@result)
  write.xlsx(cluster2_vs_0_kegg@result,paste(fileName,".xlsx",sep = ""))
}

pathways <- unlist(str_split("mmu04071,mmu04152,mmu03050,mmu04140,mmu04072,mmu04150,mmu04151,mmu04144,mmu05417,mmu00600,mmu04668,mmu04210,mmu02010,mmu04923",","))
for(pathway_id in pathways)
{
  p<-gseaplot2(cluster2_vs_0_kegg, geneSetID = pathway_id,pvalue_table = TRUE)
  ggsave(p, filename=paste("gsea",paste(pathway_id,".pdf",sep = "-"),sep = "/"), colormodel="srgb",width = 7,height = 5)
  
}
gseaplot2(cluster2_vs_0_kegg, geneSetID = mmu00010, pvalue_table = TRUE)


#Read Data
GENE_TPM <- read_excel("GENE_TPM.xlsx")
#definition of selection columns
wt_control_columnName <- c("WTcontrol-1","WTcontrol-2","WTcontrol-3")
wt_oxLDL_columnName <- c("WToxldl-1","WToxldl-2","WToxldl-3")
Pim1KO_control_columnName <- c("Pim1KOcontrol-1","Pim1KOcontrol-2","Pim1KOcontrol-3")
Pim1KO_oxLDL_columnName <- c("Pim1KOoxldl-1","Pim1KOoxldl-2","Pim1KOoxldl-3")
selectionColumns <-c("gene_name",wt_control_columnName,Pim1KO_control_columnName)
selectionColumns <-c("gene_name",wt_oxLDL_columnName,Pim1KO_oxLDL_columnName)

selectionColumns <-c("gene_name",wt_control_columnName,Pim1KO_control_columnName,Pim1KO_oxLDL_columnName)
pathway_name <- "Ppar signalling"
sel_gene <- unlist(str_split("acadl, acadm, acads, acadsb, acadvl, pparg, ppargc1a, rxra",", "))

pathway_name <- "Lipid efflux"
sel_gene <- unlist(str_split("Abca1, abca2, abca3, abcg1, abcg2",", "))

pathway_name <- "Lipid degradation"
sel_gene <- unlist(str_split("Aldh3a2, acadm, acsl3, acsl4, acsl5, aldh1b1, aldh9a1",", "))

pathway_name <- "Lipid and atherosclerosis"
sel_gene <- unlist(str_split("Pik3r1, plcg1, akt1, nfatc2, mapk9, mapk3, map3k7, jak2, bcl2l1, tbk1, ikbkg, vav2, vav3, rac1, rap1b, nfkb1, gsk3b, cd36, pparg",", "))

pathway_name <- "Protein processing in ER"
sel_gene <- unlist(str_split("Hsp90aa1, Hsp90ab1, Hsp90b1, NEF, Rad23b",", "))

pathway_name <- "Transportation to Golgi body"
sel_gene <- unlist(str_split("Sar1a, Sec31a, sec22c, sec24a, sec24b, sec24c, sec24d",", "))

pathway_name <- "Misfolded protein targeting"
sel_gene <- unlist(str_split("Edem, man1a, sec61a1",", "))

pathway_name <- "Snares interaction in vesicular transport"
sel_gene <- unlist(str_split("Stx2, stx3, snap23, vamp2, vamp3, stx16, stx6, ykt6",", "))

pathway_name <- "Proteasome"
sel_gene <- c("Psme2","Psmb7","Psmb2","Psmb5","Psmb10","Psme1","Psmb3","Adrm1","Psmb9","Psma2","Psma6")

pathway_name <- "Transcription factors of CD36"
sel_gene <- c("Pparg","Cebpa","Rxra","Rxrb","Cbfb")

pathway_name <-"Pim1"
sel_gene <- c("Pim1")

library(R.utils)
sel_gene<- capitalize(sel_gene)

ext_data <- data.frame()
s_gene <- data.frame()

for(i in 1:length(sel_gene))
{
  toCombine <- GENE_TPM[GENE_TPM$gene_name == sel_gene[i],selectionColumns]
  if( nrow(toCombine) > 0)
    {
    n_mean <- rowMeans(toCombine[,2:length(selectionColumns)])
    ext_data <- rbind(ext_data,toCombine)
    # if(n_mean > 0.5){
    #   
    # }else{
    #   toBindV <-data.frame( as.character(toCombine[1]),n_mean)
    #   s_gene <- rbind(s_gene,toBindV)
    # }
  }
}
ext_mat <- data.matrix(ext_data[,2:length(ext_data)])
zscore_data <- matrix(0, nrow(ext_mat),ncol(ext_mat))
rownames(zscore_data) <- ext_data$gene_name
colnames(zscore_data) <- selectionColumns[2:length(selectionColumns)]
library(fBasics)
for (i in 1:nrow(zscore_data)) {
  for (j in 1:ncol(zscore_data)) {
    zscore_data[i,j] <- (ext_mat[i,j]-rowMeans(ext_data[i,2:length(ext_data)]))/rowSds(ext_data[i,2:length(ext_data)])
  }
}
data_m <- melt(zscore_data, na.rm = TRUE)
#print(data_m)
#colnames(data_m) <- c("GeneName","Data","value")
p <- ggplot(data_m, aes(x=Var2,y=Var1)) + 
  #labs(x = "Group Compare Result",y = "GeneName",title = pathway_name)+
  labs(x = "",y = "",title = pathway_name)+
  scale_y_discrete(expand=c(0,0))+
  theme(legend.position="left",legend.direction = "vertical",legend.key=element_blank(),
        axis.text.x=element_text(angle=30,hjust=1, vjust=1),
        panel.grid.major = element_blank(),
        #remove plot background
        plot.background=element_blank(),
        #remove plot border
        panel.border=element_blank()
  ) + 
  geom_tile(aes(fill=value),colour = "white",size = 0.1) +
  scale_fill_gradient2("Z-score",low="blue", mid="grey", high="red", midpoint= 0 )#,breaks=seq(-2,2,1))#limits=c(-3, 3) 

p
ggsave(p, filename=paste("gsea/zscore",paste(pathway_name,"Zscore_Data_OXLDL.pdf",sep = "-"),sep = "/"))

ggsave(p, filename=paste("gsea/zscore",paste(pathway_name,"Zscore_Data.pdf",sep = "-"),sep = "/"),width = 4, height = 6, units = "in", dpi=1200)

tiff(filename=paste("gsea/zscore",paste(pathway_name,"Zscore_Data.tiff",sep = "-"),sep = "/"),width = 6, height = 4,unit= "in",res=1200)
dev.off()

#Pim1KO_oxLDL vs WT_oxLDL Heatmap Making
library(readxl)
pathway_infos <- read_excel("MirzaPathways_OXLDL_pim1ko_vs_wt_all_samples.csv-2.xlsx",sheet = "toRead")
View(pathway_infos)

selectionColumns <-c("gene_name",wt_control_columnName,wt_oxLDL_columnName,Pim1KO_control_columnName,Pim1KO_oxLDL_columnName)
s_gene <- data.frame()
for(i in 1:nrow(pathway_infos))
{
  pathway_name <- toString(pathway_infos[i,1])
  sel_gene <- unlist(str_split(pathway_infos[i,2],"/"))
  
  ext_data <- data.frame()
  
  
  for(i in 1:length(sel_gene))
  {
    toCombine <- GENE_TPM[GENE_TPM$gene_name == sel_gene[i],selectionColumns]
    if( nrow(toCombine) > 0)
    {
      n_mean <- rowMeans(toCombine[,2:length(selectionColumns)])
      if(n_mean > 0.5){
        ext_data <- rbind(ext_data,toCombine)
      }else{
        toBindV <-data.frame(pathway_name, as.character(toCombine[1]),n_mean)
        s_gene <- rbind(s_gene,toBindV)
      }
    }
  }
  ext_mat <- data.matrix(ext_data[,2:length(ext_data)])
  zscore_data <- matrix(0, nrow(ext_mat),ncol(ext_mat))
  rownames(zscore_data) <- ext_data$gene_name
  colnames(zscore_data) <- selectionColumns[2:length(selectionColumns)]
  library(fBasics)
  for (i in 1:nrow(zscore_data)) {
    for (j in 1:ncol(zscore_data)) {
      zscore_data[i,j] <- (ext_mat[i,j]-rowMeans(ext_data[i,2:length(ext_data)]))/rowSds(ext_data[i,2:length(ext_data)])
    }
  }
  data_m <- melt(zscore_data, na.rm = TRUE)
  #print(data_m)
  #colnames(data_m) <- c("GeneName","Data","value")
  p <- ggplot(data_m, aes(x=Var2,y=Var1)) + 
    #labs(x = "Group Compare Result",y = "GeneName",title = pathway_name)+
    labs(x = "",y = "",title = pathway_name)+
    scale_y_discrete(expand=c(0,0))+
    theme(legend.position="left",legend.direction = "vertical",legend.key=element_blank(),
          axis.text.x=element_text(angle=30,hjust=1, vjust=1),
          panel.grid.major = element_blank(),
          #remove plot background
          plot.background=element_blank(),
          #remove plot border
          panel.border=element_blank()
    ) + 
    geom_tile(aes(fill=value),colour = "white",size = 0.1) +
    scale_fill_gradient2("Z-score",low="blue", mid="grey", high="red", midpoint= 0 )#,breaks=seq(-2,2,1))#limits=c(-3, 3) 
  
  p
  ggsave(p, filename=paste("gsea/zscore",paste(pathway_name,"Zscore_Data.pdf",sep = "-"),sep = "/"),width = 10, height =4)
}


library(EnhancedVolcano)

EnhancedVolcano(toptable = df,
                lab = df$...1,
                x = 'log2FoldChange',
                y = 'padj',
                selectLab = c("Cd36","Pparg","Pim1"), # Specify genes to label
                pCutoff = 0.05,
                FCcutoff = 1.5,
                title = 'Volcano Plot of Differential Expression',
                subtitle = 'Gene expression analysis',
                caption = paste0('Total genes = ', nrow(df)),
                xlim = c(-5,5),
                ylim = c(0,12),
                drawConnectors = TRUE, # Draw lines to connect labels to points
                widthConnectors = 1.5,
                colConnectors = 'green')

#transcriptLabSize = 4, # Size of labels
#transcriptLabCol = 'black',
#boxedlabels = TRUE, # Box labels for clarity
