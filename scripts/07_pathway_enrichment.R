# =============================================================================
# 07_pathway_enrichment.R - Enrichment of the metabolic pathways that the OTUs
# of the signature can perform, according to EsMeCaTa (article, sections 2.6
# and 3.7, Table 5).
#
# For each pathway, the proportion of OTUs able to perform it among the OTUs of
# the signature is compared with the same proportion among all the OTUs of the
# dataset, signature included (one-sided Fisher's exact test), with BH correction.
#
# Inputs : PATHS$pathway_occurrence (EsMeCaTa), consensus signatures,
#          PATHS$metacyc_owl (optional, pathway names and comments)
# Outputs: results/tables/table5_pathway_enrichment.csv
#          results/tables/table5_pathway_descriptions.csv (if the OWL file exists)
# =============================================================================

source("config.R")
source("R/utils.R")
check_repository_root()
out_dir <- dir_create(PATHS$results, "tables")

signature <- read_consensus()[[PARAMS$signature_of_interest]]
features <- colnames(read.csv(file.path(PATHS$processed, "counts_train.csv"),
                              row.names = 1, nrows = 1, check.names = FALSE))
require_file(PATHS$pathway_occurrence, "EsMeCaTa pathway occurrence table")
occurrence <- read.table(PATHS$pathway_occurrence, header = TRUE, sep = "\t",
                         row.names = 1, check.names = FALSE)

not_annotated <- setdiff(features, rownames(occurrence))
if (length(not_annotated) > 0) {
  message(sprintf("%d OTUs of the dataset have no EsMeCaTa annotation and are not tested: %s",
                  length(not_annotated), paste(not_annotated, collapse = ", ")))
}
in_signature <- intersect(signature, rownames(occurrence))
dataset_otus <- intersect(features, rownames(occurrence))
message(sprintf("Signature OTUs: %d, OTUs of the dataset: %d", length(in_signature), length(dataset_otus)))

# Pathways that at least one OTU of the signature can partly perform
tested <- colnames(occurrence)[colSums(occurrence[in_signature, , drop = FALSE]) > 0]

# TODO(author): the article says that a pathway is present when "at least 50%"
# of its reactions can be performed, while the code uses a strict inequality
# (> 50%). Align the text or the code.
present <- occurrence[, tested, drop = FALSE] > PARAMS$pathway_presence_threshold

enrichment <- do.call(rbind, lapply(tested, function(pw) {
  a <- sum(present[in_signature, pw])
  b <- sum(present[dataset_otus, pw])
  test <- fisher.test(matrix(c(a, length(in_signature) - a, b, length(dataset_otus) - b),
                             nrow = 2, byrow = TRUE),
                      alternative = "greater")
  data.frame(pathway = pw,
             signature_present = a, signature_total = length(in_signature),
             dataset_present = b, dataset_total = length(dataset_otus),
             direction = ifelse(a / length(in_signature) > b / length(dataset_otus), "greater", "less"),
             odds_ratio = unname(test$estimate), p_value = test$p.value)
}))
enrichment$p_adjusted <- p.adjust(enrichment$p_value, method = "BH")
enrichment <- enrichment[order(enrichment$p_value), ]
write.csv(enrichment, file.path(out_dir, "table5_pathway_enrichment.csv"), row.names = FALSE)

reported <- enrichment[enrichment$p_value < PARAMS$pathway_report_pvalue, ]
message(sprintf("%d pathways tested, %d with a raw p-value < %g, %d with an adjusted p-value < %g",
                nrow(enrichment), nrow(reported), PARAMS$pathway_report_pvalue,
                sum(enrichment$p_adjusted < PARAMS$alpha), PARAMS$alpha))
print(reported, digits = 3)

# ---- Names and descriptions of the reported pathways (MetaCyc BioPAX export) ----------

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
    if (length(node) == 0) return(data.frame(pathway = pw_id, name = NA, comment = NA))
    data.frame(pathway = pw_id,
               name = xml2::xml_text(xml2::xml_find_first(node[[1]], "bp:standardName", ns)),
               comment = xml2::xml_text(xml2::xml_find_first(node[[1]], "bp:comment", ns)))
  }
  descriptions <- do.call(rbind, lapply(reported$pathway, pathway_info))
  write.csv(descriptions, file.path(out_dir, "table5_pathway_descriptions.csv"), row.names = FALSE)
}

write_session_info("07_pathway_enrichment")
