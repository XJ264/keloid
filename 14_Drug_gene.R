getwd()
setwd("")

library(enrichR)

websiteLive <- getOption("enrichR.live")
if (websiteLive) {
  listEnrichrSites()
  setEnrichrSite("Enrichr")  
}

dbs <- c("DSigDB")
if (websiteLive) {
  enriched <- enrichr(c("CCL20","NLRC4"), dbs)
}

data <- data.frame(enriched)

write.csv(data,"14_Drug_gene/14_Drug_gene_DisgDB.csv")
writexl::write_xlsx(data,"14_Drug_gene/14_Drug_gene_DisgDB.xlsx")
