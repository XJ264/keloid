getwd()
setwd("")

library(neuralnet)
library(NeuralNetTools)
library(ggplot2)
library(ggpol)

load("01_DEG_keratinocyte/expr_tpm.RData")
head(expr_tpm)

data <- log(expr_tpm+1)

input<-data.frame(t(data[c("CCL20","NLRC4"),]))

input$group<-ifelse(rownames(input) %in% c("GSM5610440","GSM5610441","GSM5610442","GSM5610443",
                                           "GSM5610444","GSM5610445","GSM5610446","GSM5610447",
                                           "GSM5610448"),1,0)
set.seed(12345)
formula <- group ~ CCL20 + NLRC4

fit<- neuralnet(formula,        
                data=input,        
                hidden =c(2,2),          
                algorithm ="rprop+",          
                err.fct ="sse",         
                act.fct ="logistic",            
                threshold = 0.1,                 
                linear.output=TRUE)

pdf("08_ann/08_ANN_network.pdf",width=7.5,height=5)
plotnet(fit,pos_col = "red", neg_col = "grey")
dev.off()

library(pROC)

nn.pred.prob <- predict(fit, newdata=input)

par(las=1, cex.axis=.8)

pdf("08_ann/08_ANN_ROC.pdf",width=6,height = 6)
nn.roc <- roc(y ~ pred,
              data=data.frame(y=input$group, pred=nn.pred.prob),
              plot=T, ci=F, main="ROC Curve of Neural Network",
              print.auc=F, print.auc.cex=.8,
              print.thres=F, print.thres.cex=.8,
              col='#FD8CC1FF',
              auc.polygon=F, max.auc.polygon=F, grid=T)


legend("bottomright",
       legend=c("ANN (AUC=0.986)"),
       col=c("#FD8CC1FF"),lty=1)

dev.off()

load("01_DEG_keratinocyte/GSE158395_expr_tpm.RData")

input2 <- data.frame(t(log(expr_tpm[c("CCL20","NLRC4"),]+1)))

input2$group<- ifelse(rownames(input2) %in% c("GSM4798868","GSM4798869","GSM4798870",
                                            'GSM4798871','GSM4798873','GSM4798878',
                                            'GSM4798879'),1,0) 
nn.pred.prob <- predict(fit, newdata=input2)

par(las=1, cex.axis=.8)

pdf("08_ann/08_ANN_ROC_GSE158395.pdf",width=6,height = 6)
nn.roc <- roc(y ~ pred,
              data=data.frame(y=input2$group, pred=nn.pred.prob),
              plot=T, ci=F, main="ROC Curve of Neural Network of GSE158395",
              print.auc=F, print.auc.cex=.8,
              print.thres=F, print.thres.cex=.8,
              col='#69C8ECFF',
              auc.polygon=F, max.auc.polygon=F, grid=T)


legend("bottomright",
       legend=c("ANN (AUC=0.928)"),
       col=c("#69C8ECFF"),lty=1)

dev.off()

