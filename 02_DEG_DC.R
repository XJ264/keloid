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
library(edgeR)

gset <- getGEO("GSE23371", GSEMatrix =TRUE, AnnotGPL=TRUE)

exprset<-exprs(gset[[1]])%>%as.data.frame()
pData <- pData(gset[[1]])
fdata<-fData(gset[[1]]) 

colnames(fdata) 

GPL<- fdata[,c("ID","Gene symbol")]

exprset<-exprset[,7:12]

exprset$ID=rownames(exprset)

count<-left_join(GPL,exprset,by='ID')
count<-count[,-1]

names(count)[1]<-"Symbol"
count$Symbol<-data.frame(sapply(count$Symbol,
                                       function(x)unlist(strsplit(x,"///"))[1]),
                                stringsAsFactors=F)[,1]

suppressPackageStartupMessages(library(tidyverse))

GSE23371_DC <- count%>%
  as_tibble() %>% 
  mutate(meanrow = rowMeans(.[,-1]), .before=2) %>% 
  arrange(desc(meanrow)) %>% 
  distinct(Symbol,.keep_all=T) %>% 
  select(-meanrow,-.before) %>% 
  na.omit() %>% 
  column_to_rownames(var='Symbol')

head(GSE23371_DC)

save(GSE23371_DC,file="02_DEG_DC/GSE23371_DC.RData")

group_list <- c(rep('tolDC',3),rep('others',3))

group_list <- factor(group_list,levels=c('tolDC','others'))
design <- model.matrix(~0+group_list)
rownames(design) = colnames(GSE23371_DC)
colnames(design) <- levels(group_list)

DGElist <- DGEList(counts = GSE23371_DC, group = group_list)


keep_gene <- rowSums( cpm(DGElist) > 1 ) >= 2
DGElist <- DGElist[ keep_gene, , keep.lib.sizes = FALSE ]
DGElist <- calcNormFactors( DGElist )
v <- voom(DGElist, design, plot = TRUE, normalize = "quantile")

fit<-lmFit(v,design)
cont.matrix <- makeContrasts(contrasts = c('tolDC-others'), levels = design)
fit2 <- contrasts.fit(fit, cont.matrix)
fit2 <- eBayes(fit2)

nrDEG_limma_voom <- topTable(fit2, coef = 'tolDC-others', n = Inf)
nrDEG_limma_voom <- na.omit(nrDEG_limma_voom)

nrDEG_limma_voom$gene<-rownames(nrDEG_limma_voom)

nrDEG_limma_voom$threshold = factor(ifelse(nrDEG_limma_voom$P.Value < 0.05 & abs(nrDEG_limma_voom$logFC) >0.5, 
                                           ifelse(nrDEG_limma_voom$logFC > 0 ,
                                                  'High expression','Low expression'),'NoSignificance'),
                                    levels=c('High expression','Low expression','NoSignificance'))

write.csv(nrDEG_limma_voom,"02_DEG_DC/02_tolDC_vs_others_GSE23371.csv") 

label_data=filter(nrDEG_limma_voom,((nrDEG_limma_voom$P.Value < 0.05) & (abs(nrDEG_limma_voom$logFC) >=0.5)))
label_data1 <- label_data[order(label_data$logFC,decreasing=T)[1:10],]
label_data2 <- label_data[order(label_data$logFC,decreasing=F)[1:10],]
label_data<-rbind(label_data1,label_data2)

library(ggplot2)
library(ggrepel)

ggplot(nrDEG_limma_voom, aes(x = logFC, y = -log10(P.Value), colour=threshold)) + 
  geom_point(size=1,alpha = 1) + 
  scale_color_manual(values=c("#DD2624","#206FB0", "grey"))+
  geom_vline(xintercept=c(-0.5,0,0.5),lty=3,col="grey",lwd=0.5) + 
  geom_hline(yintercept = -log10(0.05),lty=3,col="grey",lwd=0.5) + 
  labs( x = "LogFC", y = "-log10 (P.Value)", title = NULL) +xlim(-3,3)+
  theme_bw()+ 
  geom_label_repel(data=label_data, 
                   box.padding=0.2, 
                   point.padding=0.2, 
                   min.segment.length=0.05,
                   segment.size=0.2,
                   force=1.2, 
                   max.overlaps = 15, 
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

ggsave("02_DEG_DC/02_tolDC_vs_others_deg_火山图_GSE23371.pdf",width=5,height=6)

library(pheatmap)
library(ggplot2)
library(ComplexHeatmap)

label_data=filter(nrDEG_limma_voom,((nrDEG_limma_voom$P.Value < 0.05) & (abs(nrDEG_limma_voom$logFC) >=0.5)))
label_data1 <- label_data[order(label_data$logFC,decreasing=T)[1:25],]
label_data2 <- label_data[order(label_data$logFC,decreasing=F)[1:25],]
label_data<-rbind(label_data1,label_data2)

mat<-subset(label_data,threshold %in% c('High expression','Low expression'))
mat <- mat[order(mat$logFC,decreasing=T),]
gene <- mat$gene

Q<-mat[,c("gene","threshold")]
Q$gene<-NULL

annotation_col=data.frame(sample=colnames(GSE23371_DC),group=c("tolDC","tolDC","tolDC","others","others","others"))
rownames(annotation_col)<-annotation_col$sample
annotation_col$sample<-NULL

annotation_row=Q

ann_colors = list(group=c("others"="#206FB0","tolDC"="#DD2624"),
                  threshold=c("High expression"="#C455A7","Low expression"="#5582C4"))

exp2<-log(GSE23371_DC[gene,]+1)
color=colorRampPalette(c("#206FB0","white","#DD2624"))(100)

pdf("02_DEG_DC/02_tolDC_vs_others_deg_heatmap_GSE23371.pdf",width=5,height=5)
pheatmap(exp2,
         scale="row",
         annotation_row = annotation_row, 
         annotation_col = annotation_col,
         annotation_colors = ann_colors,
         color = color,
         legend_breaks=seq(-4,4,2),
         cluster_cols =F,
         show_rownames = T,
         show_colnames = F,
         cluster_row =F,
         fontsize = 10,
         fontsize_row=6,
         fontsize_col=3)
dev.off()

gset <- getGEO("GSE52894", GSEMatrix =TRUE, AnnotGPL=TRUE)

exprset<-exprs(gset[[1]])%>%as.data.frame()
pData <- pData(gset[[1]])
fdata<-fData(gset[[1]]) 

colnames(fdata) 

GPL<- fdata[,c("ID","Gene symbol")]


data<-subset(pData,`modc type:ch1` %in% c('Tolerogenic','LPS-Tolerogenic'))
exprset1<-exprset[,c('GSM1277603','GSM1277608','GSM1277613','GSM1277617')]
exprset2<-exprset[,c('GSM1277602','GSM1277606','GSM1277607','GSM1277612','GSM1277616')]

exprset<-cbind(exprset1,exprset2)

exprset$ID=rownames(exprset)

count<-left_join(GPL,exprset,by='ID')
count<-count[,-1]

names(count)[1]<-"Symbol"
count$Symbol<-data.frame(sapply(count$Symbol,
                                function(x)unlist(strsplit(x,"///"))[1]),
                         stringsAsFactors=F)[,1]

suppressPackageStartupMessages(library(tidyverse))

GSE52894_DC <- count%>%
  as_tibble() %>% 
  mutate(meanrow = rowMeans(.[,-1]), .before=2) %>% 
  arrange(desc(meanrow)) %>% 
  distinct(Symbol,.keep_all=T) %>% 
  select(-meanrow,-.before) %>% 
  na.omit() %>% 
  column_to_rownames(var='Symbol')

head(GSE52894_DC)

save(GSE52894_DC,file="02_DEG_DC/GSE52894_DC.RData")


group_list <- c(rep('tolDC',4),rep('others',5))
group_list <- factor(group_list,levels=c('tolDC','others'))
design <- model.matrix(~0+group_list)
rownames(design) = colnames(GSE52894_DC)
colnames(design) <- levels(group_list)

DGElist <- DGEList(counts = GSE52894_DC, group = group_list)


keep_gene <- rowSums( cpm(DGElist) > 1 ) >= 2 
DGElist <- DGElist[ keep_gene, , keep.lib.sizes = FALSE ]

DGElist <- calcNormFactors( DGElist )
v <- voom(DGElist, design, plot = TRUE, normalize = "quantile")

fit<-lmFit(v,design)
cont.matrix <- makeContrasts(contrasts = c('tolDC-others'), levels = design)
fit2 <- contrasts.fit(fit, cont.matrix)
fit2 <- eBayes(fit2)

nrDEG_limma_voom <- topTable(fit2, coef = 'tolDC-others', n = Inf)
nrDEG_limma_voom <- na.omit(nrDEG_limma_voom)

nrDEG_limma_voom$gene<-rownames(nrDEG_limma_voom)

nrDEG_limma_voom$threshold = factor(ifelse(nrDEG_limma_voom$P.Value < 0.05 & abs(nrDEG_limma_voom$logFC) > 0.5, 
                                           ifelse(nrDEG_limma_voom$logFC > 0 ,
                                                  'High expression','Low expression'),'NoSignificance'),
                                    levels=c('High expression','Low expression','NoSignificance'))

write.csv(nrDEG_limma_voom,"02_DEG_DC/02_tolDC_vs_others_GSE52894.csv") 


label_data=filter(nrDEG_limma_voom,((nrDEG_limma_voom$P.Value < 0.05) & (abs(nrDEG_limma_voom$logFC) >=0.5)))
label_data1 <- label_data[order(label_data$logFC,decreasing=T)[1:10],]
label_data2 <- label_data[order(label_data$logFC,decreasing=F)[1:10],]
label_data<-rbind(label_data1,label_data2)

library(ggplot2)
library(ggrepel)

ggplot(nrDEG_limma_voom, aes(x = logFC, y = -log10(P.Value), colour=threshold)) + 
  geom_point(size=1,alpha = 1) + 
  scale_color_manual(values=c("#DD2624","#206FB0", "grey"))+
  geom_vline(xintercept=c(-0.5,0,0.5),lty=3,col="grey",lwd=0.5) + 
  geom_hline(yintercept = -log10(0.05),lty=3,col="grey",lwd=0.5) + 
  labs( x = "LogFC", y = "-log10 (P.Value)", title = NULL) +xlim(-8,8)+
  theme_bw()+ 
  geom_label_repel(data=label_data, 
                   box.padding=0.2, 
                   point.padding=0.2, 
                   min.segment.length=0.05, 
                   segment.size=0.2, 
                   force=1.2, 
                   max.overlaps = 30, 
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

ggsave("02_DEG_DC/02_tolDC_vs_others_deg_火山图_GSE52894.pdf",width=5,height=6)

library(pheatmap)
library(ggplot2)
library(ComplexHeatmap)

label_data=filter(nrDEG_limma_voom,((nrDEG_limma_voom$P.Value < 0.05) & (abs(nrDEG_limma_voom$logFC) >=0.5)))
label_data1 <- label_data[order(label_data$logFC,decreasing=T)[1:25],]
label_data2 <- label_data[order(label_data$logFC,decreasing=F)[1:25],]
label_data<-rbind(label_data1,label_data2)

mat<-subset(label_data,threshold %in% c('High expression','Low expression'))
mat <- mat[order(mat$logFC,decreasing=T),]
gene <- mat$gene

Q<-mat[,c("gene","threshold")]
Q$gene<-NULL

annotation_col=data.frame(sample=colnames(GSE52894_DC),group=c("tolDC","tolDC","tolDC","tolDC","others","others","others","others","others"))
rownames(annotation_col)<-annotation_col$sample
annotation_col$sample<-NULL

annotation_row=Q

ann_colors = list(group=c("others"="#206FB0","tolDC"="#DD2624"),
                  threshold=c("High expression"="#C455A7","Low expression"="#5582C4"))

exp2<-log(GSE52894_DC[gene,]+1)
color=colorRampPalette(c("#206FB0","white","#DD2624"))(100)

pdf("02_DEG_DC/02_tolDC_vs_others_deg_heatmap_GSE52894.pdf",width=5,height=5)
pheatmap(exp2,
         scale="row",
         annotation_row = annotation_row, 
         annotation_col = annotation_col,
         annotation_colors = ann_colors,
         color = color,
         legend_breaks=seq(-4,4,2),
         cluster_cols =F,
         show_rownames = T,
         show_colnames = F,
         cluster_row =F,
         fontsize = 10,
         fontsize_row=6,
         fontsize_col=3)
dev.off()

gset <- getGEO("GSE56017", GSEMatrix =TRUE, AnnotGPL=TRUE)

exprset<-exprs(gset[[1]])%>%as.data.frame()
pData <- pData(gset[[1]])
fdata<-fData(gset[[1]]) 

colnames(fdata)

GPL<- fdata[,c("ID","Gene symbol")]


data<-subset(pData,`monocyte derived dendritic cell:ch1` %in% c('mature','tolerogenic'))
exprset1<-exprset[,c('GSM1350446','GSM1350450','GSM1350454','GSM1350456','GSM1350463','GSM1350464','GSM1350465','GSM1350466')]
exprset2<-exprset[,c('GSM1350445','GSM1350449','GSM1350453','GSM1350455','GSM1350460','GSM1350461','GSM1350462')]

exprset<-cbind(exprset1,exprset2)


exprset$ID=rownames(exprset)

count<-left_join(GPL,exprset,by='ID')
count<-count[,-1]


names(count)[1]<-"Symbol"
count$Symbol<-data.frame(sapply(count$Symbol,
                                function(x)unlist(strsplit(x,"///"))[1]),
                         stringsAsFactors=F)[,1]

suppressPackageStartupMessages(library(tidyverse))

GSE56017_DC <- count%>%
  as_tibble() %>% 
  mutate(meanrow = rowMeans(.[,-1]), .before=2) %>% 
  arrange(desc(meanrow)) %>% 
  distinct(Symbol,.keep_all=T) %>% 
  select(-meanrow,-.before) %>% 
  na.omit() %>% 
  column_to_rownames(var='Symbol')

head(GSE56017_DC)

save(GSE56017_DC,file="02_DEG_DC/GSE56017_DC.RData")

group_list <- c(rep('tolDC',8),rep('others',7))
group_list <- factor(group_list,levels=c('tolDC','others'))
design <- model.matrix(~0+group_list)
rownames(design) = colnames(GSE56017_DC)
colnames(design) <- levels(group_list)

DGElist <- DGEList(counts = GSE56017_DC, group = group_list)

keep_gene <- rowSums( cpm(DGElist) > 1 ) >= 2
DGElist <- DGElist[ keep_gene, , keep.lib.sizes = FALSE ]
DGElist <- calcNormFactors( DGElist )
v <- voom(DGElist, design, plot = TRUE, normalize = "quantile")

fit<-lmFit(v,design)
cont.matrix <- makeContrasts(contrasts = c('tolDC-others'), levels = design)
fit2 <- contrasts.fit(fit, cont.matrix)
fit2 <- eBayes(fit2)

nrDEG_limma_voom <- topTable(fit2, coef = 'tolDC-others', n = Inf)
nrDEG_limma_voom <- na.omit(nrDEG_limma_voom)

nrDEG_limma_voom$gene<-rownames(nrDEG_limma_voom)

nrDEG_limma_voom$threshold = factor(ifelse(nrDEG_limma_voom$P.Value < 0.05 & abs(nrDEG_limma_voom$logFC) >0.5, 
                                           ifelse(nrDEG_limma_voom$logFC > 0 ,'High expression','Low expression'),'NoSignificance'),
                                    levels=c('High expression','Low expression','NoSignificance'))

write.csv(nrDEG_limma_voom,"02_DEG_DC/02_tolDC_vs_others_GSE56017.csv") 

label_data=filter(nrDEG_limma_voom,((nrDEG_limma_voom$P.Value < 0.05) & (abs(nrDEG_limma_voom$logFC) >=0.5)))
label_data1 <- label_data[order(label_data$logFC,decreasing=T)[1:10],]
label_data2 <- label_data[order(label_data$logFC,decreasing=F)[1:10],]
label_data<-rbind(label_data1,label_data2)

library(ggplot2)
library(ggrepel)

ggplot(nrDEG_limma_voom, aes(x = logFC, y = -log10(P.Value), colour=threshold)) + 
  geom_point(size=1,alpha = 1) + 
  scale_color_manual(values=c("#DD2624","#206FB0", "grey"))+
  geom_vline(xintercept=c(-0.5,0,0.5),lty=3,col="grey",lwd=0.5) + 
  geom_hline(yintercept = -log10(0.05),lty=3,col="grey",lwd=0.5) + 
  labs( x = "LogFC", y = "-log10 (P.Value)", title = NULL) +xlim(-1,1)+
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

ggsave("02_DEG_DC/02_tolDC_vs_others_deg_火山图_GSE56017.pdf",width=5,height=6)

library(pheatmap)
library(ggplot2)
library(ComplexHeatmap)

label_data=filter(nrDEG_limma_voom,((nrDEG_limma_voom$P.Value < 0.05) & (abs(nrDEG_limma_voom$logFC) >=0.5)))

mat<-subset(label_data,threshold %in% c('High expression','Low expression'))
mat <- mat[order(mat$logFC,decreasing=T),]
gene <- mat$gene

Q<-mat[,c("gene","threshold")]
Q$gene<-NULL

annotation_col=data.frame(sample=colnames(GSE56017_DC),group=c("tolDC","tolDC","tolDC","tolDC","tolDC","tolDC","tolDC","tolDC",
                                                               "others","others","others","others","others","others","others"))
rownames(annotation_col)<-annotation_col$sample
annotation_col$sample<-NULL

annotation_row=Q

ann_colors = list(group=c("others"="#206FB0","tolDC"="#DD2624"),
                  threshold=c("High expression"="#C455A7","Low expression"="#5582C4"))

exp2<-log(GSE56017_DC[gene,]+1)
color=colorRampPalette(c("#206FB0","white","#DD2624"))(100)

pdf("02_DEG_DC/02_tolDC_vs_others_deg_heatmap_GSE56017.pdf",width=5,height=5)
pheatmap(exp2,
         scale="row",
         annotation_row = annotation_row, 
         annotation_col = annotation_col,
         annotation_colors = ann_colors,
         color = color,
         legend_breaks=seq(-4,4,2),
         cluster_cols =F,
         show_rownames = T,
         show_colnames = F,
         cluster_row =F,
         fontsize = 10,
         fontsize_row=6,
         fontsize_col=3)
dev.off()

gset <- getGEO("GSE182528", GSEMatrix =TRUE, AnnotGPL=TRUE)

exprset<-exprs(gset[[1]])%>%as.data.frame()
pData <- pData(gset[[1]])
fdata<-fData(gset[[1]])

colnames(fdata)

GPL<- fdata[,c("ID","Gene symbol")]


data<-subset(pData,`cell type:ch1` %in% c('in vitro generated dexTolDC','in vitro generated MoDC'))
exprset1<-exprset[,c('GSM5530906','GSM5530909','GSM5530913','GSM5530916','GSM5530919')]
exprset2<-exprset[,c('GSM5530905','GSM5530908','GSM5530912','GSM5530915','GSM5530918')]

exprset<-cbind(exprset1,exprset2)
exprset$ID=rownames(exprset)

count<-left_join(GPL,exprset,by='ID')
count<-count[,-1]

names(count)[1]<-"Symbol"
count$Symbol<-data.frame(sapply(count$Symbol,
                                function(x)unlist(strsplit(x,"///"))[1]),
                         stringsAsFactors=F)[,1]

suppressPackageStartupMessages(library(tidyverse))

GSE182528_DC <- count%>%
  as_tibble() %>%
  mutate(meanrow = rowMeans(.[,-1]), .before=2) %>% 
  arrange(desc(meanrow)) %>% 
  distinct(Symbol,.keep_all=T) %>% 
  select(-meanrow,-.before) %>% 
  na.omit() %>% 
  column_to_rownames(var='Symbol')

head(GSE182528_DC)

save(GSE182528_DC,file="02_DEG_DC/GSE182528_DC.RData")

group_list <- c(rep('tolDC',5),rep('others',5))
group_list <- factor(group_list,levels=c('tolDC','others'))
design <- model.matrix(~0+group_list)
rownames(design) = colnames(GSE182528_DC)
colnames(design) <- levels(group_list)

DGElist <- DGEList(counts = GSE182528_DC, group = group_list)
keep_gene <- rowSums( cpm(DGElist) > 1 ) >= 2 #
DGElist <- DGElist[ keep_gene, , keep.lib.sizes = FALSE ]
DGElist <- calcNormFactors( DGElist )
v <- voom(DGElist, design, plot = TRUE, normalize = "quantile")


fit<-lmFit(v,design)
cont.matrix <- makeContrasts(contrasts = c('tolDC-others'), levels = design)
fit2 <- contrasts.fit(fit, cont.matrix)
fit2 <- eBayes(fit2)

nrDEG_limma_voom <- topTable(fit2, coef = 'tolDC-others', n = Inf)
nrDEG_limma_voom <- na.omit(nrDEG_limma_voom)

nrDEG_limma_voom$gene<-rownames(nrDEG_limma_voom)

nrDEG_limma_voom$threshold = factor(ifelse(nrDEG_limma_voom$P.Value < 0.05 & abs(nrDEG_limma_voom$logFC) >0.5, 
                                           ifelse(nrDEG_limma_voom$logFC > 0 ,'High expression','Low expression'),'NoSignificance'),
                                    levels=c('High expression','Low expression','NoSignificance'))

write.csv(nrDEG_limma_voom,"02_DEG_DC/02_tolDC_vs_others_GSE182528.csv") 

label_data=filter(nrDEG_limma_voom,((nrDEG_limma_voom$P.Value < 0.05) & (abs(nrDEG_limma_voom$logFC) >=0.5)))

library(ggplot2)
library(ggrepel)

ggplot(nrDEG_limma_voom, aes(x = logFC, y = -log10(P.Value), colour=threshold)) + 
  geom_point(size=1,alpha = 1) + 
  scale_color_manual(values=c("#DD2624", "grey"))+
  geom_vline(xintercept=c(-0.5,0,0.5),lty=3,col="grey",lwd=0.5) + 
  geom_hline(yintercept = -log10(0.05),lty=3,col="grey",lwd=0.5) + 
  labs( x = "LogFC", y = "-log10 (P.Value)", title = NULL) +xlim(-1,1)+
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

ggsave("02_DEG_DC/02_tolDC_vs_others_deg_火山图_GSE182528.pdf",width=5,height=6)

library(pheatmap)
library(ggplot2)
library(ComplexHeatmap)

label_data=filter(nrDEG_limma_voom,((nrDEG_limma_voom$P.Value < 0.05) & (abs(nrDEG_limma_voom$logFC) >=0.5)))

mat<-subset(label_data,threshold %in% c('High expression','Low expression'))
mat <- mat[order(mat$logFC,decreasing=T),]
gene <- mat$gene

Q<-mat[,c("gene","threshold")]
Q$gene<-NULL

annotation_col=data.frame(sample=colnames(GSE182528_DC),group=c("tolDC","tolDC","tolDC","tolDC","tolDC",
                                                               "others","others","others","others","others"))
rownames(annotation_col)<-annotation_col$sample
annotation_col$sample<-NULL

annotation_row=Q

ann_colors = list(group=c("others"="#206FB0","tolDC"="#DD2624"),
                  threshold=c("High expression"="#C455A7","Low expression"="#5582C4"))

exp2<-log(GSE182528_DC[gene,]+1)
color=colorRampPalette(c("#206FB0","white","#DD2624"))(100)

pdf("02_DEG_DC/02_tolDC_vs_others_deg_heatmap_GSE182528.pdf",width=4,height=4)
pheatmap(exp2,
         scale="row",
         annotation_row = annotation_row, 
         annotation_col = annotation_col,
         annotation_colors = ann_colors,
         color = color,
         legend_breaks=seq(-4,4,2),
         cluster_cols =F,
         show_rownames = T,
         show_colnames = F,
         cluster_row =F,
         fontsize = 10,
         fontsize_row=6,
         fontsize_col=3)
dev.off()
