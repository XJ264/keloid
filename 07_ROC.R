getwd()
setwd("")

load("01_DEG_keratinocyte/expr_tpm.RData")
head(expr_tpm)

data <- log(expr_tpm+1)

gene<-read.csv("05_cytoscape_keygene/05_Cytoscape_commongene.csv")
input<-data.frame(t(data[gene$common_gene,]))

input$group<-ifelse(rownames(input) %in% c("GSM5610440","GSM5610441","GSM5610442","GSM5610443",
                                           "GSM5610444","GSM5610445","GSM5610446","GSM5610447",
                                           "GSM5610448"),"Keloid","normal")
input$group <-factor(input$group,levels = c("Keloid","normal"))

head(input)

library(pROC)
roc1<-roc(input$group,input$CCL20,levels=c("Keloid","normal")) 
roc2<-roc(input$group,input$NLRC4,levels=c("Keloid","normal")) 

pdf("07_ROC/07_Keygene_ROC_GSE185309.pdf",width=6,height=6)
plot(roc1)
plot(roc1,col='#FD8CC1FF',print.auc=F,legacy.axes=TRUE,
     identity.col = "black",identity.lty = 1,
     grid=c(0.2,0.2),grid.col=c("darkgrey","darkgrey"),
     add=TRUE)


plot(roc2,col='#69C8ECFF',legacy.axes=TRUE,add=TRUE)

legend("bottomright",
       legend=c("CCL20 (AUC=0.986)","NLRC4 (AUC=0.917)"),
       col=c("#FD8CC1FF",'#69C8ECFF','#E4AF69FF','#FD7446FF','#5F559BFF',"black"),lty=1)

dev.off()

library(ggpubr)
library(cowplot)
res1 <- data.frame(input[,c("CCL20","NLRC4","CRABP2","GDF15","LRP1")])%>%
  rownames_to_column("sample")%>%
  pivot_longer(cols = colnames(.)[2:6],
               names_to = "gene",
               values_to = 'value')

res1$group <- ifelse(res1$sample %in% c("GSM5610440","GSM5610441","GSM5610442","GSM5610443",
                                        "GSM5610444","GSM5610445","GSM5610446","GSM5610447",
                                        "GSM5610448"),
                     "Keloid","normal")

res1$group <- factor(res1$group,levels=c("Keloid","normal"))
mycomparisons<-list(c("Keloid","normal"))

ggplot(res1,aes(group,value,fill = group)) + 
  geom_boxplot(alpha = 1,outlier.colour = NA) + 
  facet_wrap(. ~gene ,nrow=1,scales = 'free_x',strip.position = "bottom")+
  scale_fill_manual(values=c("#DD2624","#206FB0"))+
  stat_compare_means(comparisons=mycomparisons,method = "wilcox.test",
                     bracket.size = 0.1,vjust=0.5)+
  theme_cowplot() + 
  labs(x = "Genes", y = "Expression level in GSE185309") +
  theme(plot.title = element_text(hjust=0.5),
        axis.text.x = element_blank(),axis.ticks.x = element_blank(),
        axis.text.y = element_text(size = 14,color = 'black'),
        legend.position = "top",
        strip.background =element_rect(color="white",fill='white',size=0.5),
        strip.placement = "outside",
        strip.switch.pad.wrap = unit(0.1, "mm"),
        panel.spacing.x = unit(0.1, "mm"))

ggsave("07_ROC/07_Keygene_boxplot_GSE185309_p.pdf",width=7,height=5.5)
ggsave("07_ROC/07_Keygene_boxplot_GSE185309_p.png",width=7,height=5.5)

GSE_data_expr <- as.data.frame(fread("data/GSE158395_norm_counts_TPM_GRCh38.p13_NCBI.tsv.gz"))

anno<-as.data.frame(fread('data/Human.GRCh38.p13.annot.tsv.gz'))
anno <- anno[,1:2]
anno<-subset(anno,GeneID %in% c(GSE_data_expr$GeneID))

expr_tpm <- join_all(list(anno,GSE_data_expr), by='GeneID', type='left') %>% 
  as.data.frame %>% dplyr::select(-GeneID)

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

save(expr_tpm,file="01_DEG_keratinocyte/GSE158395_expr_tpm.RData")

load("01_DEG_keratinocyte/GSE158395_expr_tpm.RData")

gene<-read.csv("05_cytoscape_keygene/05_Cytoscape_commongene.csv")

input <- data.frame(t(log(expr_tpm[gene$common_gene,]+1)))

input$group<- ifelse(rownames(input) %in% c("GSM4798868","GSM4798869","GSM4798870",
                                            'GSM4798871','GSM4798873','GSM4798878',
                                            'GSM4798879'),"Keloid","normal") 

input$group<-factor(input$group,levels = c("normal","Keloid"))

roc1<-roc(input$group,input$CCL20,levels=c("Keloid","normal")) 
roc2<-roc(input$group,input$NLRC4,levels=c("Keloid","normal")) 

pdf("07_ROC/07_Keygene_ROC_GSE158395.pdf",width=6,height = 6)
plot(roc1)

plot(roc1,col='#FD8CC1FF',print.auc=F,legacy.axes=TRUE,
     identity.col = "black",identity.lty = 1,
     grid=c(0.2,0.2),grid.col=c("darkgrey","darkgrey"),
     add=TRUE)


plot(roc2,col='#69C8ECFF',legacy.axes=TRUE,add=TRUE)


legend("bottomright",
       legend=c("CCL20 (AUC=0.905)","NLRC4 (AUC=0.905)"),
       col=c("#FD8CC1FF",'#69C8ECFF','#E4AF69FF','#FD7446FF','#5F559BFF',"black"),lty=1)

dev.off()

library(ggpubr)
res1 <- data.frame(input[,c("CCL20","NLRC4","CRABP2","GDF15","LRP1")])%>%
  rownames_to_column("sample")%>%
  pivot_longer(cols = colnames(.)[2:6],
               names_to = "gene",
               values_to = 'value')


res1$group <- ifelse(res1$sample %in% c("GSM4798868","GSM4798869","GSM4798870",
                                        'GSM4798871','GSM4798873','GSM4798878',
                                        'GSM4798879'),
                     "Keloid","normal")

res1$group <- factor (res1$group,levels=c("Keloid","normal"))

mycomparisons<-list(c("Keloid","normal"))

ggplot(res1,aes(group,value,fill = group)) + 
  geom_boxplot(alpha = 1,outlier.colour = NA) + 
  facet_wrap(. ~gene ,nrow=1,scales = 'free_x',strip.position = "bottom")+
  scale_fill_manual(values=c("#DD2624","#206FB0"))+
  stat_compare_means(comparisons=mycomparisons,method = "wilcox.test",
                     bracket.size = 0.1,vjust=0.5)+
  theme_cowplot() + 
  labs(x = "Genes", y = "Expression level in GSE158395") +
  theme(plot.title = element_text(hjust=0.5),
        axis.text.x = element_blank(),axis.ticks.x = element_blank(),
        axis.text.y = element_text(size = 14,colour = 'black'),
        legend.position = "top",
        strip.background =element_rect(color="white",fill='white',size=0.5),
        strip.placement = "outside",
        strip.switch.pad.wrap = unit(0.1, "mm"),
        panel.spacing.x = unit(0.1, "mm"))

ggsave("07_ROC/07_Keygene_boxplot_GSE158395_p.pdf",width=7,height=5.5)
ggsave("07_ROC/07_Keygene_boxplot_GSE158395_p.png",width=7,height=5.5)
