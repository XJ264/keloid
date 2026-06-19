getwd()

setwd("")

library(GEOquery)
library(magrittr)
library(dplyr)
library(stringr)
library(tidyverse)
library(data.table)
library(limma)
library(plyr)
library(DESeq2)

GSE_data_expr <- as.data.frame(fread("data/GSE185309_norm_counts_TPM_GRCh38.p13_NCBI.tsv.gz"))

anno<-as.data.frame(fread('data/Human.GRCh38.p13.annot.tsv.gz'))
anno <- anno[,1:2]
anno<-subset(anno,GeneID %in% c(GSE_data_expr$GeneID))


expr_tpm <- join_all(list(anno,GSE_data_expr), by='GeneID', type='left') %>% as.data.frame %>% dplyr::select(-GeneID)


expr_tpm$Symbol <- data.frame(sapply(expr_tpm$Symbol,
                                     function(x)unlist(strsplit(x,"///"))[1]),
                              stringsAsFactors=F)[,1]

suppressPackageStartupMessages(library(tidyverse))

expr_tpm <- expr_tpm%>%
  as_tibble() %>% 
  mutate(meanrow = rowMeans(.[,-1]), .before=2) %>% 
  arrange(desc(meanrow)) %>% 
  distinct(Symbol,.keep_all=T) %>% 
  select(-meanrow,-.before) %>% 
  na.omit() %>% 
  column_to_rownames(var='Symbol')

save(expr_tpm,file="01_DEG_keratinocyte/expr_tpm.RData")


GSE_data_expr <- as.data.frame(fread("data/GSE185309_raw_counts_GRCh38.p13_NCBI.tsv.gz"))

anno<-as.data.frame(fread('data/Human.GRCh38.p13.annot.tsv.gz'))
anno <- anno[,1:2]
anno<-subset(anno,GeneID %in% c(GSE_data_expr$GeneID))


expr_count <- join_all(list(anno,GSE_data_expr), by='GeneID', type='left') %>% as.data.frame %>% dplyr::select(-GeneID)


expr_count$Symbol <- data.frame(sapply(expr_count$Symbol,
                                       function(x)unlist(strsplit(x,"///"))[1]),
                                stringsAsFactors=F)[,1]

suppressPackageStartupMessages(library(tidyverse))

expr_count <- expr_count%>%
  as_tibble() %>% 
  mutate(meanrow = rowMeans(.[,-1]), .before=2) %>% 
  arrange(desc(meanrow)) %>% 
  distinct(Symbol,.keep_all=T) %>% 
  select(-meanrow,-.before) %>% 
  na.omit() %>% 
  column_to_rownames(var='Symbol')
  
save(expr_count,file="01_DEG_keratinocyte/expr_count.RData")


group_list <- c(rep('keratinocyte',9),rep('normal',8))
group_list <- factor(group_list)


colData <- data.frame(sample = colnames(expr_count),
                      group = group_list)

colData$group <- factor(colData$group, levels = c("normal","keratinocyte"))

keep <- rowSums( expr_count >= 10 ) >= min(table(group_list))

expr_count <- expr_count[keep, ]

dds <- DESeqDataSetFromMatrix(countData = expr_count,
                              colData = colData, 
                              design = ~ group)


dds <- estimateSizeFactors(dds) 

dds <- DESeq(dds)

resultsNames(dds)

res <- results(dds, contrast = c("group","keratinocyte","normal"))
DEG <- as.data.frame(res)

DEG <- DEG %>% na.omit() 

DEG$threshold = factor(ifelse(DEG$pvalue < 0.05 & abs(DEG$log2FoldChange) >0.5,
                              ifelse(DEG$log2FoldChange > 0.5 ,'High expression','Low expression'),
                              'NoSignificance'),
                                    levels=c('High expression','Low expression','NoSignificance'))

DEG$gene<-rownames(DEG)

write.csv(DEG,"01_DEG_keratinocyte/01_keratinocyte_vs_normal_deg.csv") 

label_data=filter(DEG,((DEG$pvalue < 0.05) & (abs(DEG$log2FoldChange) >=0.5)))
label_data1 <- label_data[order(label_data$log2FoldChange,decreasing=T)[1:10],]
label_data2 <- label_data[order(label_data$log2FoldChange,decreasing=F)[1:10],]
label_data<-rbind(label_data1,label_data2)

library(ggplot2)
library(ggrepel)

ggplot(DEG, aes(x = log2FoldChange, y = -log10(pvalue), colour=threshold)) + 
  geom_point(size=1,alpha = 1) + 
  scale_color_manual(values=c("#DD2624","#206FB0", "grey"))+
  geom_vline(xintercept=c(-0.5,0,0.5),lty=3,col="grey",lwd=0.5) + 
  geom_hline(yintercept = -log10(0.05),lty=3,col="grey",lwd=0.5) + 
  labs( x = "log2FoldChange", y = "-log10 (pvalue)", title = NULL) +xlim(-6,6)+
  theme_bw()+ 
  geom_label_repel(data=label_data, 
                   box.padding=0.2, 
                   point.padding=0.2, 
                   min.segment.length=0.05, 
                   segment.size=0.2, 
                   force=1.2, 
                   max.overlaps = 10, 
                   size=3, aes(label=label_data$gene), 
                   show.legend = FALSE) +
  theme(legend.position="top", 
        panel.grid=element_blank(), 
        legend.title = element_blank(), 
        legend.text= element_text( color="black", size=10), 
        plot.title = element_text(hjust = 0.5),
        axis.text.x = element_text( color="black", size=10), 
        axis.text.y = element_text( color="black", size=10),
        axis.title.x = element_text( color="black", size=10),
        axis.title.y = element_text( color="black", size=10))

ggsave("01_DEG_keratinocyte/01_keratinocyte_vs_normal_deg_火山图.pdf",width=5,height=6)

library(pheatmap)
library(ggplot2)
library(ComplexHeatmap)

label_data=filter(DEG,((DEG$pvalue < 0.05) & (abs(DEG$log2FoldChange) >=0.5)))
label_data1 <- label_data[order(label_data$log2FoldChange,decreasing=T)[1:25],]
label_data2 <- label_data[order(label_data$log2FoldChange,decreasing=F)[1:25],]
label_data<-rbind(label_data1,label_data2)


mat<-subset(label_data,threshold %in% c('High expression','Low expression'))
mat <- mat[order(mat$log2FoldChange,decreasing=T),]
gene <- mat$gene

Q<-mat[,c("gene","threshold")]
Q$gene<-NULL

load("01_DEG_keratinocyte/expr_tpm.RData")
annotation_col=data.frame(sample=colnames(expr_tpm),group=group_list)
rownames(annotation_col)<-annotation_col$sample
annotation_col$sample<-NULL

annotation_row=Q

ann_colors = list(group=c("normal"="#206FB0","keratinocyte"="#DD2624"),
                 threshold=c("High expression"="#C455A7","Low expression"="#5582C4"))

exp2 <- log(expr_tpm[gene,]+1)

color=colorRampPalette(c("#206FB0","white","#DD2624"))(100)

pdf("01_DEG_keratinocyte/01_keratinocyte_vs_normal_deg_heatmap.pdf",width = 6,height=5)
pheatmap(exp2,
         scale="row",
         annotation_row = annotation_row, 
         annotation_col = annotation_col,
         annotation_colors = ann_colors,
         color = color,
         cluster_cols =F,
         show_rownames = T,
         show_colnames = F,
         cluster_row =F,
         fontsize = 10,
         fontsize_row=6,
         fontsize_col=3)
dev.off()
