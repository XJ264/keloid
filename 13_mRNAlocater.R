getwd()
setwd("")

data<-read.csv("13_miRNAlocater/13_mRNAlocater.csv")

color <-c("#9EDAE5FF","#AEC7E8FF","#D5E4A2FF","#71D0F5FF","#79AF97FF")

ggplot(data,aes(x=gene,y=score,fill=locater))+
  geom_bar(stat="identity",position ="fill")+
  labs(x="",y="mRNALocater score")+
  scale_fill_manual(values=color)+
  theme_classic()+
  theme(plot.title = element_text(hjust=0.5),
        axis.text.x = element_text(colour = "black",size = 12,angle=0,hjust = 0.5, vjust =0.5 ),
        axis.text.y = element_text(colour = "black",size = 12),
        axis.title.y = element_text(colour = "black",size = 14),
        legend.key=element_rect(fill='transparent', color='transparent'),
        strip.text.x = element_text(size = 12, colour = "black"),
        strip.background =element_rect(color="black",fill='#91D1C2FF',size=0.5),
        strip.placement = "outside",
        strip.switch.pad.wrap = unit(0.5, "mm"),
        panel.spacing.x = unit(0.5, "mm"),
        legend.position = "right")+
  guides(fill = guide_legend(keywidth = 1, keyheight = 1,ncol=1,title = 'Score type'))

ggsave("13_mRNAlocater/13_mRNAlocater.pdf",width=4,height=4)
