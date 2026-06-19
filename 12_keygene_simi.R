getwd()
setwd("")

load("01_DEG_keratinocyte/expr_tpm.RData")
head(expr_tpm)
exp<-t(log(expr_tpm[c("CCL20","NLRC4"),]+1))

library(ggplot2)
library(tidyr)
library(tidyverse)
library(dplyr)
library(ggpubr)
library(corrplot)

df <- cor(exp,method="spearman")

library(corrplot)
pdf("12_Keygene_simi/12_Keygene_simi_pheatmap.pdf",width = 5,height=5)

mycol<- colorRampPalette(c("#06a7cd", "white", "#e74a32"), alpha = TRUE)

corrplot(df,
         method = "ellipse",
         order = "AOE",
         type="upper",
         tl.cex = 1.5,
         tl.col = "black",
         col = mycol(10),
         pch.cex = 0.8, pch.col = "white",
         addCoef.col = 'black',
         number.cex = 1)
dev.off()
