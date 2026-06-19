getwd()
setwd("")

library(glmnet)
library(tidyverse)

load("01_DEG_keratinocyte/expr_tpm.RData")
head(expr_tpm)

data <- log(expr_tpm+1)

gene<-read.csv("05_cytoscape_keygene/05_Cytoscape_commongene.csv")

data<-data.frame(t(data[gene$common_gene,]))

group<- c(rep("Keratinocyte",9),rep("normal",8)) %>% as.data.frame %>%
  set_names('group')
data$group<-group$group
data$group<-factor(data$group,levels = c("Keratinocyte","normal"))

set.seed(12345)

cv.fit <- cv.glmnet(x=as.matrix(data[-ncol(data)]),
                    y=data$group,
                    family='binomial',
                    nfolds = 10)

fit <- glmnet(x=as.matrix(data[-ncol(data)]),
                    y=data$group,
                    family='binomial')

save(data,cv.fit,file="06_Keygene_lasso/Keygene_lasso.RData")

coef.min=coef(cv.fit,s=cv.fit$lambda.min)

active.min=which(coef.min@i!=0)

lasso_geneids <- coef.min@Dimnames[[1]][coef.min@i + 1]
lasso_geneids <- lasso_geneids[-1] %>%as.data.frame()
colnames(lasso_geneids) <-'symbol'

lasso_geneids

write.csv(lasso_geneids, file ='06_Keygene_lasso/06_Keygene_lasso_gene.csv')

pdf("06_Keygene_lasso/06_Keygene_lasso_binomial.pdf",width=6,height=5)
plot(cv.fit)
text(x= -3.75 , y= 1 ,"log(lambda.min) = -3.75")
text(x= -2.08 , y= 0.45 ,"log(lambda.1se) = -2.08")
dev.off()

plot.data <- data.frame(as.matrix(fit$lambda),
                        as.matrix(t(fit$beta)))

names(plot.data)[1]<-"lambda"

data<-plot.data %>% pivot_longer(cols = 2:ncol(plot.data),
               names_to ="gene",
               values_to = "coef") 

p<-ggplot(data, aes(x = log(lambda), y = coef, color = gene))+
  geom_line(size=0.5,alpha=0.8)+
  labs(x = "Log lambda",
       y = "Coefficient") + 
  theme_bw()+
  theme(panel.grid.major=element_line(colour=NA),
       panel.background = element_rect(fill = "transparent",colour = NA),
       plot.background = element_rect(fill = "transparent",colour = NA),
       panel.grid.minor = element_blank())+
  geom_vline(xintercept = c(log(cv.fit$lambda.min),log(cv.fit$lambda.1se)),
             linetype="dashed",color="grey")+
  annotate("text",x= -3.75 , y= -20,label = "log(lambda.min) = -3.75")+
  annotate("text",x= -2.08 , y= -15,label = "log(lambda.1se) = -2.08")
  
ggsave("06_Keygene_lasso/06_Keygene_lasso_lambda.pdf",p,width=7,height=5)

library(tidyverse)
library(caret)
library(ggplot2)
library(cowplot)
library(ggplotify)
library(e1071)
source('msvmRFE.R')

load("01_DEG_keratinocyte/expr_tpm.RData")
head(expr_tpm)

data <- log(expr_tpm+1)

group<-data.frame(group=c(rep("Keratinocyte",9),rep("normal",8)))
rownames(group)<-colnames(data)

gene<-read.csv("05_cytoscape_keygene/05_Cytoscape_commongene.csv")
input<-cbind(group,data.frame(t(data[gene$common_gene,])))
input$group<-factor(input$group,levels = c("Keratinocyte","normal"))

set.seed(12345)
svmRFE(input, k=5, halve.above=100)

nfold = 10
nrows = nrow(input)
folds = rep(1:nfold, len=nrows)[sample(nrows)]
folds

folds = lapply(1:nfold,function(x) which(folds == x))
folds

results = lapply(folds, svmRFE.wrap, input, k=5, halve.above=100) 

top.features=WriteFeatures(results,input,save=F)

featsweep = lapply(1:39, FeatSweep.wrap, results, input) 

save(featsweep,file = "06_Keygene_lasso/Keygene_svm_featsweep.RData")

no.info = min(prop.table(table(input[,1])))
errors = sapply(featsweep, function(x) ifelse(is.null(x), NA, x$error))

pdf("06_Keygene_lasso/06_Keygene_svm_error.pdf",width=5,height=5)
PlotErrors(errors, no.info=no.info) 
dev.off()

pdf("06_Keygene_lasso/06_Keygene_svm_accuracy.pdf",width=5,height=5)
Plotaccuracy(1-errors,no.info=no.info) 
dev.off()

df<-top.features[1:20,]
write.csv(df,"06_Keygene_lasso/06_Keygene_svm_gene.csv")

library(ggvenn)
Maingene<-data.frame(main=intersect(lasso_geneids$symbol,df$FeatureName))
write.csv(Maingene,"06_Keygene_lasso/06_Maingene.csv")

b <- list(Lasso_gene=lasso_geneids$symbol,
          SVM_RFE_gene=df$FeatureName)


ggvenn(b,c('Lasso_gene','SVM_RFE_gene'),
       stroke_size=0.5,
       show_percentage = T,
       stroke_color = "white",
       fill_color = c("#17BECFFF","#F05C3BFF","#709AE1FF",
                      "#FED439FF","#5F559BFF","#008280FF",
                      "#D2AF81FF","#D5E4A2FF","#8A9197FF",
                      "#FD7446FF","#E4AF69FF","#69C8ECFF"),
       set_name_size=5)


ggsave("06_Keygene_lasso/06_Lasso_SVM_intersect.pdf")
