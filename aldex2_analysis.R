library(ALDEx2)
library(tidyverse)
args = commandArgs(trailingOnly=TRUE)


# test if there is at least one argument: if not, return an error
if (length(args)==0) {
  stop("At least one argument must be supplied (input file).n", call.=FALSE)
} else {
    otu_file <- args[1]
    metadata_file <- args[2]
    condition_column <- args[3]
    out_folder <- args[4]
    if(!dir.exists(out_folder)){
        dir.create(out_folder)
    }
}



# Charger données
otu <- read.csv(otu_file, header = TRUE,  row.names = 1)
metadata <- read.csv(metadata_file, header = TRUE, row.names = 1)

common <- intersect(rownames(otu), rownames(metadata))

# Vérifier correspondance des IDs
metadata <- metadata[common, , drop = FALSE]
otu <- otu[common, , drop = FALSE]

# Condition
condition <- metadata[[condition_column]]
# ALDEx2 analyse

#check if values are integers else round
if(!all(otu == round(otu))){
  otu <- round(otu)
}

x.clr <- aldex.clr(as.data.frame(t(otu)),           # t() car ALDEx2 veut OTUs en lignes
                   cond = condition,
                   mc.samples = 128, # Monte Carlo Dirichlet
                   denom = "all")    # référence géométrique




x.ttest <- aldex.ttest(x.clr, paired = FALSE)



x.effect <- aldex.effect(x.clr)




results <- cbind(x.ttest, x.effect)
#ajouter les noms des OTUs
results$OTU <- rownames(results)

# Trier par q-value (Welch)
results <- results[order(results$we.eBH), ]

if(TRUE){
  print("ALDEX2 write all results")
  write.csv(results, paste0(out_folder, "/ALDEx2_all_results.csv"), row.names = FALSE)

}

signif_otus <- results %>%
  as.data.frame() %>%
  filter(we.eBH < 0.05)



write.table(signif_otus,
            paste0(out_folder, "/ALDEx2_significant_OTUs.tsv"),
            sep = "\t", quote = FALSE)
