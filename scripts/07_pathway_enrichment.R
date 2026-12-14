# =============================================================================
# 07_pathway_enrichment.R - Enrichment of the metabolic pathways that the OTUs
# of the signature can perform, according to EsMeCaTa (article, sections 2.6
# and 3.7, Table 5).
#
# A pathway is present in an OTU when its completion ratio is > 0.5. For each
# pathway, the proportion of OTUs where it is present among the OTUs of the
# signature is compared with the same proportion among all the OTUs of the
# dataset, signature included (one-sided Fisher's exact test), with BH
# correction.
#
# Inputs : data_more/pathway_occurrence.tsv, consensus_OTUs_Remission_calpro.json,
#          data_more/otu_data_preprocessed_train_Remission.csv (OTUs of the dataset),
#          data_more/pathways.tsv (number of reactions, optional),
#          data_more/biopax-level3.owl (pathway names and comments, optional)
# Outputs: tables/pathway_enrichment.csv, tables/pathway_comments.csv
# =============================================================================

source("config.R")
source("R/utils.R")
check_repository_root()
out_dir <- dir_create(PATHS$tables)

signature <- read_consensus()[[PARAMS$signature_of_interest]]
features <- training_features()
require_file(PATHS$pathway_occurrence, "EsMeCaTa pathway occurrence table")
occurrence <- read.table(PATHS$pathway_occurrence, header = TRUE, sep = "\t",
                         row.names = 1, check.names = FALSE)

in_signature <- intersect(signature, rownames(occurrence))
dataset_otus <- intersect(features, rownames(occurrence))
message(sprintf("Signature OTUs: %d, OTUs of the dataset: %d", length(in_signature), length(dataset_otus)))

# Pathways that at least one OTU of the signature can partly perform
tested <- colnames(occurrence)[colSums(occurrence[in_signature, , drop = FALSE]) > 0]

# TODO(author): the article says that a pathway is present when "at least 50%"
# of its reactions can be performed, while the code uses a strict inequality
# (> 50%). Align the text or the code.
present <- occurrence[, tested, drop = FALSE] > PARAMS$pathway_presence_threshold

# Total number of reactions of a pathway: denominator of the first non-empty
# column of data_more/pathways.tsv that is not a list of reactions ("rxn").
pathways_table <- if (file.exists(PATHS$pathways_table)) {
  read.table(PATHS$pathways_table, header = TRUE, sep = "\t", row.names = 1, check.names = FALSE)
}
reaction_count <- function(pathway) {
  if (is.null(pathways_table) || !pathway %in% rownames(pathways_table)) return(NA_character_)
  values <- unlist(pathways_table[pathway, !grepl("rxn", colnames(pathways_table)), drop = FALSE])
  values <- values[!is.na(values) & values != ""]
  if (length(values) == 0) return(NA_character_)
  sub(".*/", "", as.character(values[1]))
}

results <- do.call(rbind, lapply(tested, function(pw) {
  a <- sum(present[in_signature, pw])
  b <- sum(present[dataset_otus, pw])
  test <- fisher.test(matrix(c(a, length(in_signature) - a, b, length(dataset_otus) - b),
                             nrow = 2, byrow = TRUE),
                      alternative = "greater")
  data.frame(Pathway = pw,
             Signature_present = a, Signature_total = length(in_signature),
             Dataset_present = b, Dataset_total = length(dataset_otus),
             P_value = test$p.value, Odds_Ratio = unname(test$estimate),
             Direction = ifelse(a / length(in_signature) > b / length(dataset_otus), "greater", "less"),
             Tot_Nb_Reactions = reaction_count(pw))
}))
results$P_value_corrected <- p.adjust(results$P_value, method = "BH")
results <- results[order(results$P_value), ]
write.csv(results, file.path(out_dir, "pathway_enrichment.csv"), row.names = FALSE)

reported <- results[results$P_value < PARAMS$pathway_report_pvalue, ]
message(sprintf("%d pathways tested, %d with a raw p-value < %g, %d with an adjusted p-value < %g",
                nrow(results), nrow(reported), PARAMS$pathway_report_pvalue,
                sum(results$P_value_corrected < PARAMS$alpha), PARAMS$alpha))
print(head(results, 10), digits = 3)

# ---- Names and comments of the reported pathways (MetaCyc BioPAX export) --------------

if (file.exists(PATHS$metacyc_owl) && nrow(reported) > 0) {
  owl <- xml2::read_xml(PATHS$metacyc_owl)
  ns <- xml2::xml_ns(owl)
  pathway_info <- function(pw_id) {
    # Cross-reference inside the Pathway element (e.g. PWY-7675)
    node <- xml2::xml_find_all(owl, sprintf(
      "//bp:Pathway[.//bp:UnificationXref[bp:id='%s' and bp:db='MetaCyc']]", pw_id), ns)
    # Separate cross-reference, referenced by the Pathway element (e.g. TRPSYN-PWY)
    if (length(node) == 0) {
      xref <- xml2::xml_find_all(owl, sprintf(
        "//bp:UnificationXref[bp:id='%s' and bp:db='MetaCyc']", pw_id), ns)
      if (length(xref) > 0) {
        node <- xml2::xml_find_all(owl, sprintf(
          "//bp:Pathway[bp:xref/@rdf:resource='#%s']", xml2::xml_attr(xref[[1]], "ID")), ns)
      }
    }
    if (length(node) == 0) return(data.frame(Pathway = pw_id, Name = NA, Comment = NA))
    data.frame(Pathway = pw_id,
               Name = xml2::xml_text(xml2::xml_find_first(node[[1]], "bp:standardName", ns)),
               Comment = xml2::xml_text(xml2::xml_find_first(node[[1]], "bp:comment", ns)))
  }
  comments <- do.call(rbind, lapply(reported$Pathway, pathway_info))
  write.csv(comments, file.path(out_dir, "pathway_comments.csv"), row.names = FALSE)
}

write_session_info("07_pathway_enrichment")
