getwd()
setwd("")

library(enrichplot)
library(clusterProfiler)
library(org.Hs.eg.db)
library(DOSE)

genelist<-read.csv("03_Hubgene/03_Hubgene.csv",stringsAsFactors = F)
gene_ENTREZID<-bitr(genelist$Hubgene,
                        fromType='SYMBOL',
                        toType='ENTREZID',
                        OrgDb='org.Hs.eg.db')

go_enrich<-clusterProfiler::enrichGO(gene=gene_ENTREZID$ENTREZID,
                                     ont='all',
                                     keyType="ENTREZID",
                                     OrgDb=org.Hs.eg.db,
                                     pAdjustMethod="BH",
                                     pvalueCutoff = 1,
                                     qvalueCutoff=1)


save(go_enrich,file="04_Hubgene_GO_KEGG_PPI/enrichGO.RData")

go_enrich<- DOSE::setReadable(go_enrich,
                             OrgDb=org.Hs.eg.db,
                             keyType='ENTREZID')


go_result<-go_enrich@result
go_result

write.csv(go_result,"04_Hubgene_GO_KEGG_PPI/04_Hubgene_go_result.csv")

p<-dotplot(go_enrich,
        x = "GeneRatio",
        color = "pvalue",
        showCategory=8,
        split='ONTOLOGY',
        label_format = Inf)+
  facet_grid(ONTOLOGY~.,
             space = 'free_y',
             scale='free_y'
  )
ggsave("04_Hubgene_GO_KEGG_PPI/04_Hubgene_go_result.pdf",p,width=8,height=8)

KEGG_enrich <- clusterProfiler::enrichKEGG(gene = gene_ENTREZID$ENTREZID,
                                           organism = "hsa",
                                           pvalueCutoff=1,
                                           qvalueCutoff=1,
                                           pAdjustMethod="BH",
                                           minGSSize=10,
                                           maxGSSize=500)

save(KEGG_enrich,file="04_Hubgene_GO_KEGG_PPI/enrichKEGG.RData")

KEGG_enrich<-setReadable(KEGG_enrich,
                         OrgDb=org.Hs.eg.db,
                         keyType='ENTREZID')
KEGG_result<-KEGG_enrich@result
KEGG_result

write.csv(KEGG_result,"04_Hubgene_GO_KEGG_PPI/04_Hubgene_KEGG_result.csv")

barplot(KEGG_enrich,
        x="Count",
        color="pvalue",
        showCategory=10)+
  scale_fill_gradient(high='#6699CC',low='#CC3333')+
  guides(size=guide_legend(order=1),fill = guide_colorbar(reverse = TRUE))

ggsave("04_Hubgene_GO_KEGG_PPI/04_Hubgene_KEGG_result.pdf")
