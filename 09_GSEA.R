getwd()
setwd("")
      
library(corrplot)
library(clusterProfiler)
library(dplyr)
library(enrichplot)

gmt <- read.gmt("09_GSEA/c2.cp.v2024.1.Hs.symbols.gmt")

gene <- unique(gmt$gene) 

load("01_DEG_keratinocyte/expr_tpm.RData")
head(expr_tpm)

data <- rbind(expr_tpm["CCL20",],expr_tpm[gene,])

expr <- data.frame(t(log(data+1)))

tdc <- cor(expr,method="spearman")

df <-data.frame(tdc)
df <- df %>% dplyr::filter (!is.na(df$CCL20)) 

genelist <- df$CCL20
names(genelist) <- rownames(df)

genelist <- genelist[order(genelist, decreasing = TRUE)]

gsea <- GSEA(genelist,  
             TERM2GENE = gmt,  
             pvalueCutoff = 1,  
             pAdjustMethod = 'BH') 

result <-data.frame(gsea)
write.csv(result, '09_GSEA/09_CCL20_GSEA_result.csv')

pdf("09_GSEA/09_CCL20_GSEA.pdf",width = 12,height = 12)
gseaplot2(gsea, 
          subplots = 1:3,
          geneSetID=c('KEGG_MEDICUS_REFERENCE_TRANSLATION_INITIATION',
                      'WP_INTERACTIONS_BETWEEN_IMMUNE_CELLS_AND_MICRORNAS_IN_TUMOR_MICROENVIRONMENT',
                      'KEGG_METABOLISM_OF_XENOBIOTICS_BY_CYTOCHROME_P450',
                      'WP_CYTOPLASMIC_RIBOSOMAL_PROTEINS',
                      'KEGG_MEDICUS_REFERENCE_REGULATION_OF_GF_RTK_RAS_ERK_SIGNALING_PATHWAY_ADAPTOR_PROTEINS',
                      'WP_MIRNA_ROLE_IN_IMMUNE_RESPONSE_IN_SEPSIS',
                      'WP_PHOTODYNAMIC_THERAPYINDUCED_UNFOLDED_PROTEIN_RESPONSE',
                      'REACTOME_ANTIMICROBIAL_PEPTIDES',
                      'KEGG_MEDICUS_REFERENCE_TBK1_MEDIATED_AUTOPHAGOSOME_FORMATION',
                      'WP_NCRNAS_INVOLVED_IN_STAT3_SIGNALING_IN_HEPATOCELLULAR_CARCINOMA'), 
          color= c("#FFCC33", "#333399", "#FF0033","#FF7F0EFF","#6A6599FF","#1A9993FF","#FD8CC1FF",
                   "#8C564BFF","#79AF97FF","#FB6467FF"),
          pvalue_table= TRUE,
          ES_geom= "line")
dev.off()

data <- rbind(expr_tpm["NLRC4",],expr_tpm[gene,])

expr <- data.frame(t(log(data+1)))

tdc <- cor(expr,method="spearman")

df <-data.frame(tdc)
df <- df %>% dplyr::filter (!is.na(df$NLRC4)) 

genelist <- df$NLRC4
names(genelist) <- rownames(df)

genelist <- genelist[order(genelist, decreasing = TRUE)]

gsea <- GSEA(genelist, 
             TERM2GENE = gmt,  
             pvalueCutoff = 1,  
             pAdjustMethod = 'BH') 

result <-data.frame(gsea)
write.csv(result, '09_GSEA/09_NLRC4_GSEA_result.csv')

pdf("09_GSEA/09_NLRC4_GSEA.pdf",width = 12,height = 12)
gseaplot2(gsea, 
          subplots = 1:3,
          geneSetID=c('KEGG_MEDICUS_REFERENCE_AUTOPHAGY_VESICLE_NUCLEATION_ELONGATION_MATURATION_SEQUESTOSOME_1_LIKE_RECEPTOR',
                      'REACTOME_REGULATION_OF_MITF_M_DEPENDENT_GENES_INVOLVED_IN_LYSOSOME_BIOGENESIS_AND_AUTOPHAGY',
                      'KEGG_MEDICUS_REFERENCE_TBK1_MEDIATED_AUTOPHAGOSOME_FORMATION',
                      'WP_HYPERTROPHY_MODEL',
                      'REACTOME_TBC_RABGAPS',
                      'WP_COVID19_ADVERSE_OUTCOME_PATHWAY',
                      'REACTOME_ANTIMICROBIAL_PEPTIDES',
                      'KEGG_STEROID_HORMONE_BIOSYNTHESIS',
                      'KEGG_MEDICUS_REFERENCE_AUTOPHAGOSOME_AND_LYSOSOME_FUSION_TETHERING_FACTOR',
                      'REACTOME_RAS_ACTIVATION_UPON_CA2_INFLUX_THROUGH_NMDA_RECEPTOR'
          ), 
          color= c("#FFCC33", "#333399", "#FF0033","#FF7F0EFF","#6A6599FF","#1A9993FF","#FD8CC1FF",
                   "#8C564BFF","#79AF97FF","#FB6467FF"),
          pvalue_table= TRUE,
          ES_geom= "line")
dev.off()
