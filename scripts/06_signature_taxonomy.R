# =============================================================================
# 06_signature_taxonomy.R - Taxonomy of the OTUs of the signature of interest
# (Table 4).
#
# Inputs : consensus_OTUs_Remission_calpro.json, ../data/TAXONOMY.csv
# Outputs: tables/table4_taxonomy_majority_vote.csv, table4_taxonomy_majority_vote.tex
# =============================================================================

source("config.R")
source("R/utils.R")
check_repository_root()
out_dir <- dir_create(PATHS$tables)

signature <- read_consensus()[[PARAMS$signature_of_interest]]
if (length(signature) == 0) stop(PARAMS$signature_of_interest, " is empty.", call. = FALSE)

taxonomy <- read_taxonomy()
table4 <- data.frame(OTU = signature,
                     taxonomy[signature, c("Phylum", "Class", "Order", "Family", "Genus")],
                     row.names = NULL)
table4 <- table4[order(table4$Phylum, table4$Class, table4$Order, table4$Family, table4$Genus), ]
write.csv(table4, file.path(out_dir, "table4_taxonomy_majority_vote.csv"), row.names = FALSE)
print(table4)

latex <- knitr::kable(table4, format = "latex", booktabs = TRUE, row.names = FALSE,
                      caption = sprintf("Taxonomy of OTUs selected by %s",
                                        gsub("_", " ", PARAMS$signature_of_interest)))
writeLines(latex, file.path(out_dir, "table4_taxonomy_majority_vote.tex"))

write_session_info("06_signature_taxonomy")
