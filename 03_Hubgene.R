getwd()
setwd("")

dataK<-read.csv("01_DEG_keratinocyte/01_keratinocyte_vs_normal_deg.csv")
dataK_Up<-subset(dataK,threshold=="High expression")
dataK_Up_gene <- dataK_Up$gene


dataDC1 <- read.csv("02_DEG_DC/02_tolDC_vs_others_GSE182528.csv")
dataDC1_Up<-subset(dataDC1,threshold=="High expression")
dataDC1_Up_gene <- dataDC1_Up$gene

dataDC2 <- read.csv("02_DEG_DC/02_tolDC_vs_others_GSE23371.csv")
dataDC2_Up<-subset(dataDC2,threshold=="High expression")
dataDC2_Up_gene <- dataDC2_Up$gene

dataDC3 <- read.csv("02_DEG_DC/02_tolDC_vs_others_GSE52894.csv")
dataDC3_Up<-subset(dataDC3,threshold=="High expression")
dataDC3_Up_gene <- dataDC3_Up$gene

dataDC4 <- read.csv("02_DEG_DC/02_tolDC_vs_others_GSE56017.csv")
dataDC4_Up<-subset(dataDC4,threshold=="High expression")
dataDC4_Up_gene <- dataDC4_Up$gene

dataDC_Up_gene <- c(dataDC1_Up_gene,dataDC2_Up_gene,dataDC3_Up_gene,dataDC4_Up_gene)

dataDC_Up_gene <- unique(dataDC_Up_gene)

library(ggvenn)

a <- list(`Keloid_Up` = dataK_Up_gene,
          `tolDC_Up` = dataDC_Up_gene)

ggvenn(a,c("Keloid_Up","tolDC_Up"),
       stroke_size=0.5,
       show_percentage = T,
       stroke_color = "white",
       fill_color = c("darkseagreen", "darkslateblue"),
       set_name_size=5)

ggsave("03_Hubgene/03_keratinocyte_tolDC_Up.pdf")


dataK_Down<-subset(dataK,threshold=="Low expression")
dataK_Down_gene <- dataK_Down$gene

dataDC1_Down<-subset(dataDC1,threshold=="Low expression")
dataDC1_Down_gene <- dataDC1_Down$gene

dataDC2_Down<-subset(dataDC2,threshold=="Low expression")
dataDC2_Down_gene <- dataDC2_Down$gene

dataDC3_Down<-subset(dataDC3,threshold=="Low expression")
dataDC3_Down_gene <- dataDC3_Down$gene

dataDC4_Down<-subset(dataDC4,threshold=="Low expression")
dataDC4_Down_gene <- dataDC4_Down$gene

dataDC_Down_gene <- c(dataDC1_Down_gene,dataDC2_Down_gene,dataDC3_Down_gene,dataDC4_Down_gene)

dataDC_Down_gene <- unique(dataDC_Down_gene)

library(ggvenn)

b <- list(`Keloid_Down` = dataK_Down_gene,
          `tolDC_Down` = dataDC_Down_gene)

ggvenn(b,c("Keloid_Down","tolDC_Down"),
       stroke_size=0.5,
       show_percentage = T,
       stroke_color = "white",
       fill_color = c("#0099B4FF", "#D49464FF"),
       set_name_size=5)

ggsave("03_Hubgene/03_keratinocyte_tolDC_Down.pdf")

gene1 <- intersect(dataK_Up_gene,dataDC_Up_gene)

gene2 <- intersect(dataK_Down_gene,dataDC_Down_gene)

Hubgene <-data.frame(Hubgene=union(gene1,gene2))
Hubgene$group <- ifelse(Hubgene$Hubgene %in% gene1,"Up","Down")

write.csv(Hubgene,"03_Hubgene/03_Hubgene.csv")
