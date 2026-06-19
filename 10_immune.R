getwd()
setwd("")

library(GSVA)

load("01_DEG_keratinocyte/expr_tpm.RData")
head(expr_tpm)
exp<-log(expr_tpm+1)

geneset<- read.csv("mmc3.csv",header = T,skip = 2) #
geneset2<- split(geneset$Metagene,geneset$Cell.type)

gsvaPar <- ssgseaParam(exprData = as.matrix(exp), 
                       geneSets = geneset2,
                       normalize = TRUE)

res <- gsva(gsvaPar, verbose = FALSE)

resm <- res
for(i in colnames(res)) {
  resm[,i] <- (res[,i] -min(res[,i]))/(max(res[,i] )-min(res[,i] ))
}

write.csv(res,"10_immune/10_ssGSEA_results.csv")
write.csv(resm,"10_immune/10_ssGSEA_results_pre.csv")

library(ggplot2)
library(tidyr)
library(tidyverse)
library(dplyr)
library(ggpubr)
library(corrplot)

dt <- resm %>% t() %>% as.data.frame() %>%  rownames_to_column("sample") %>%  
  gather(key = cell_type,value = value, -sample)

dtt <- dt %>%  group_by(sample) %>%  
  mutate(proportion = round(value/sum(value),3))
head(dtt)

dtt$group<-ifelse(dtt$sample %in% c("GSM5610440","GSM5610441","GSM5610442","GSM5610443",
                                      "GSM5610444","GSM5610445","GSM5610446","GSM5610447",
                                      "GSM5610448"),"Keratinocyte","normal")
dtt$group <-factor(dtt$group,levels = c("Keratinocyte","normal"))

p<-ggplot(dtt,aes(cell_type,proportion*100,fill = group)) + 
  geom_boxplot(outlier.shape = 21,outlier.size = 0,color = "black") + 
  theme_bw() + 
  labs(x="Celltype",y="Predicted proportion of immune cells(%)")+theme_bw()+
  theme(axis.text.x=element_text(angle=90,vjust=1,hjust=1,size=10,color="black"),
        axis.text.y=element_text(size=12,color="black"),
        axis.title.x=element_text(size=14),
        axis.title.y=element_text(size=14),
        legend.position = "top",
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank())+
  scale_fill_manual(values=c("#DD2624","#206FB0"))+ 
  stat_compare_means(aes(group = group,label = ..p.signif..),method = "wilcox.test")

ggsave("10_immune/10_ssGSEA_proportation_boxplot.pdf",p,width=10,height=7)

library(pheatmap)
an = data.frame(Group = c("Keratinocyte","Keratinocyte","Keratinocyte","Keratinocyte","Keratinocyte",
                          "Keratinocyte","Keratinocyte","Keratinocyte","Keratinocyte","normal",
                          "normal","normal","normal","normal","normal","normal","normal"),
                row.names = colnames(exp))

ann_colors= list(Group=c("normal"="#206FB0","Keratinocyte"="#DD2624"))

pdf("10_immune/10_ssGSEA_pheatmap_proportation.pdf",width = 5.5,height=3.7)

pheatmap(res,
         scale="row",
         annotation_col = an,
         annotation_colors = ann_colors,
         color = colorRampPalette(c("#206FB0", "white", "#DD2624"))(100),
         cluster_cols =F,
         show_rownames = T,
         show_colnames = F,
         cluster_row =F,
         fontsize = 10,
         fontsize_row=8,
         fontsize_col=3)
dev.off()

res2<-res[c("Activated dendritic cell","Effector memeory CD8 T cell","Eosinophil",
            "Memory B cell","Natural killer T cell","Type 2 T helper cell"),]
rescor <- cor(t(res2),method="spearman")

write.csv(rescor,"10_immune/10_cor_select_immunecell.csv")
View(rescor)

rescorp<-cor.mtest(rescor,conf.level=0.95)

pdf("10_immune/10_ssGSEA_cor_pheatmap_select_immunecell.pdf",width = 5.5,height=5.5)
corrplot(rescor,
         method = "circle",
         order = "hclust",
         type="upper",
         tl.cex = 0.8,
         tl.col = "black",
         col = rev(COL2('PiYG', 10)),
         p.mat = rescorp$p,
         insig="label_sig",
         sig.level = c(.001, .01, .05),
         pch.cex = 0.8, pch.col = "white")
dev.off()


genes<- c("CCL20","NLRC4")

exp_genes<- exp[genes,]


rb<- rbind(res2,exp_genes)
rbcor<- cor(t(rb),method = "spearman")

write.csv(rbcor,"10_immune/10_cor_gene_select_immunecell.csv")

rbcorp<-cor.mtest(rbcor,conf.level=0.95)

p.mat2 <- rbcorp$p

split<- rbcor[1:nrow(res2), 
              (nrow(rb)-length(genes)+1):nrow(rb)] 

splitp<- data.frame(p.mat2[1:nrow(res2), 
                           (nrow(rb)-length(genes)+1):nrow(rb)])

View(splitp)

splitp$CCL20P<-ifelse(splitp$CCL20<0.001,"***",
                      ifelse(splitp$CCL20< 0.01,"**",
                             ifelse(splitp$CCL20<0.05,"*","")))

splitp$NLRC4P<-ifelse(splitp$NLRC4<0.001,"***",
                      ifelse(splitp$NLRC4< 0.01,"**",
                             ifelse(splitp$NLRC4<0.05,"*","")))

mark<-splitp[,3:4]
colnames(mark)<-c("CCL20","NLRC4")

col2<-colorRampPalette(c("blue","white", "red"))(95)
color = colorRampPalette(c("#92b7d1", "white", "#d71e22"))(100)
library(pheatmap)

pdf("10_immune/10_ssGSEA_gene_select_immunecell_heatmap.pdf",width=4,height=2.5)
pheatmap(t(split),
         display_numbers = t(mark),
         scale="row",
         number_color = "black",
         fontsize_number = 13,
         color = color,
         border_color = "white",
         treeheight_col = 0,
         treeheight_row = 0, 
         fontsize_col = 8,
         fontsize_row = 8)
dev.off()
