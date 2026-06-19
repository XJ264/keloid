getwd()
setwd("")

data1<-read.csv("05_cytoscape_keygene/top50_Degree.csv",skip=1)
data2<-read.csv("05_cytoscape_keygene/top50_MCC.csv",skip=1)
data3<-read.csv("05_cytoscape_keygene/top50_MNC.csv",skip=1)

data<-rbind(data1,data2,data3)
head(data)
df<-data.frame(table(data$Name))
df2<-subset(df,Freq==3)
dim(df2)
names(df2)[1]<-"common_gene"
write.csv(df2,"05_cytoscape_keygene/05_Cytoscape_commongene.csv")


b <- list(Degree=data1$Name,
          MCC=data2$Name,
          MNC=data3$Name)


ggvenn(b,c('Degree','MCC','MNC'),
       stroke_size=0.5,
       show_percentage = T,
       stroke_color = "white",
       fill_color = c("#17BECFFF","#F05C3BFF","#709AE1FF",
                      "#FED439FF","#5F559BFF","#008280FF",
                      "#D2AF81FF","#D5E4A2FF","#8A9197FF",
                      "#FD7446FF","#E4AF69FF","#69C8ECFF"),
       set_name_size=5)

ggsave("05_cytoscape_keygene/05_Cytoscape_commongene.pdf",width=6,height=6)
