library(jsonlite)

OTUs_selected <- fromJSON("./consensus_OTUs_Remission_calpro.json")
OTUs_selected$Union <- unique(c(OTUs_selected$Majority_Vote, OTUs_selected$Weighted_Majority_Vote, OTUs_selected$Average_Selection_Frequency))



get_OTU_taxonomy <- function(OTU_ID){
  taxonomy_file <- "../data/TAXONOMY.csv"
  taxonomy_data <- read.csv(taxonomy_file, header=TRUE)
  if(OTU_ID %in% taxonomy_data$observation_name){
    taxonomy_info <- taxonomy_data[taxonomy_data$observation_name == OTU_ID, "NCBI_taxonomy"]
    return(taxonomy_info)
  } else {
    return(data.frame(observation_name = OTU_ID, Kingdom = NA, Phylum = NA, Class = NA, Order = NA, Family = NA, Genus = NA))
  }
}

df_taxo <- data.frame(OTU=OTUs_selected$Majority_Vote, Phylum=NA, Class=NA, Order=NA, Family=NA, Genus=NA)


for (otu in OTUs_selected$Majority_Vote) {
  taxonomy_info <- get_OTU_taxonomy(otu)
  print(paste("OTU:", otu, "Taxonomy:", taxonomy_info))
  if (!is.na(taxonomy_info)) {
    taxo_parts <- strsplit(taxonomy_info, ";")[[1]]
    taxo_parts <- trimws(taxo_parts)
    
    df_taxo[df_taxo$OTU == otu, "Phylum"] <- taxo_parts[2]
    df_taxo[df_taxo$OTU == otu, "Class"] <- taxo_parts[3]
    df_taxo[df_taxo$OTU == otu, "Order"] <- taxo_parts[4]
    df_taxo[df_taxo$OTU == otu, "Family"] <- taxo_parts[5]
    df_taxo[df_taxo$OTU == otu, "Genus"] <- taxo_parts[6] 
  }
}
df_taxo <- df_taxo[order(df_taxo$Phylum, df_taxo$Class, df_taxo$Order, df_taxo$Family, df_taxo$Genus), ]
print(df_taxo)

#transform to latex table simple
library(knitr)

kable(df_taxo, format = "latex", booktabs = TRUE, longtable = FALSE, caption = "Taxonomy of OTUs selected by Majority Vote")







X_test <- read.csv('./data_more/otu_data_preprocessed_test_CLR_Remission.csv', row.names = 1, header=TRUE)
y_test <- as.factor(read.csv('./data_more/metadata_preprocessed_test_Remission.csv', row.names = 1, header=TRUE)$Categorie_3GROUPES)




univariate_results <- lapply(colnames(X_test), function(otu) {
  x <- X_test[, otu]

  wt <- wilcox.test(x ~ y_test, exact = FALSE)

  data.frame(
    OTU = otu,
    p_value = wt$p.value,
    effect = median(x[y_test == levels(y_test)[2]]) -
             median(x[y_test == levels(y_test)[1]])
  )
})

univariate_results <- do.call(rbind, univariate_results)
univariate_results <- univariate_results[order(univariate_results$p_value), ]

head(univariate_results)

subset(univariate_results, OTU %in% OTUs_selected$Majority_Vote)
subset(univariate_results, OTU %in% OTUs_selected$Weighted_Majority_Vote)
subset(univariate_results, OTU %in% OTUs_selected$Average_Selection_Frequency)
subset(univariate_results, OTU %in% OTUs_selected$Union)

X_test_Majority_Vote <- X_test[, OTUs_selected$Majority_Vote]
X_test_Weighted_Majority_Vote <- X_test[, OTUs_selected$Weighted_Majority_Vote]
X_test_Average_Selection_Frequency <- data.frame(X_test[, OTUs_selected$Average_Selection_Frequency])
X_test_Union <- X_test[, OTUs_selected$Union]

Score_Majority_Vote <- rowMeans(X_test_Majority_Vote)
wilcox.test(Score_Majority_Vote ~ y_test, exact = FALSE)
Score_Weighted_Majority_Vote <- rowMeans(X_test_Weighted_Majority_Vote)
wilcox.test(Score_Weighted_Majority_Vote ~ y_test, exact = FALSE)
Score_Average_Selection_Frequency <- rowMeans(X_test_Average_Selection_Frequency)
wilcox.test(Score_Average_Selection_Frequency ~ y_test, exact = FALSE)
Score_Union <- rowMeans(X_test_Union)
wilcox.test(Score_Union ~ y_test, exact = FALSE)


set.seed(123)
n_perm <- 1000
library(pROC)

auc_perm <- replicate(n_perm, {
  y_perm <- sample(y_test)
  auc(roc(y_perm, Score_Union))
})

auc_real <- auc(roc(y_test, Score_Union))
p_value_perm <- mean(auc_perm >= auc_real)

p_value_perm
