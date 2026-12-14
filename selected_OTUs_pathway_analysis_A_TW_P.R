library(tidyverse)
library(jsonlite)
library(progress)


# ============================================================================
# 1. CHARGEMENT DES DONNÉES
# ============================================================================

# Chargez vos 3 matrices
# otu_pathway <- matrice OTU × pathway (completion 0-1)
# otu_sample <- matrice OTU × sample (abundance)
# sample_pathway <- matrice sample × pathway (déjà calculée, pour vérification)
sample_pathway <- read.csv("./data_more/pathway_profile.csv", row.names = 1, header = TRUE)
otu_sample_train <-read.csv("./data_more/otu_data_preprocessed_train_Remission.csv", row.names = 1, header = TRUE)
otu_sample_test <- read.csv("./data_more/otu_data_preprocessed_test_Remission.csv", row.names = 1, header = TRUE)

otu_sample_test <- otu_sample_test[, colnames(otu_sample_test) %in% colnames(otu_sample_train)]
otu_sample <- rbind(otu_sample_train, otu_sample_test)

dim(otu_sample_train)
dim(otu_sample_test)
dim(otu_sample)

otu_pathway <- read.table("./data_more/pathway_occurrence.tsv", header = TRUE, sep="\t", row.names = 1)
otu_pathway <- otu_pathway[rownames(otu_pathway) %in% colnames(otu_sample), ]

rownames(sample_pathway) <- gsub('-', '.', rownames(sample_pathway))



head(sample_pathway)
head(otu_sample)
head(otu_pathway)

# Liste des 7 OTUs sélectionnés
consensus_otus <- fromJSON("./consensus_OTUs_Remission_calpro.json")
selected_otus <- consensus_otus$Majority_Vote
selected_otus


dim(otu_sample)
# ============================================================================
# 2. CALCUL DES CONTRIBUTIONS PAR GROUPE
# ============================================================================
otu_sample <- as.data.frame(t(otu_sample))

pathway_otu_selected <- otu_pathway[rownames(otu_pathway) %in% selected_otus, ]


selected_otus

###############
#7vs190
# pathway_others <- otu_pathway[!rownames(otu_pathway) %in% selected_otus, ]
# dim(pathway_others)
#7vs197
pathway_others <- otu_pathway[rownames(otu_pathway) %in% rownames(otu_sample), ]
##############

pathway_otu_selected <- pathway_otu_selected[, colSums(pathway_otu_selected) > 0]
pathway_others <- pathway_others[, colnames(pathway_others) %in% colnames(pathway_otu_selected)]

# pathway_otu_selected_binary <- (pathway_otu_selected > 0.5) * 1
# pathway_others_binary <- (pathway_others > 0.5) * 1

pathways_completion <- read.table("./data_more/pathways.tsv", header = TRUE, sep="\t", row.names = 1)
#keep columns containing "completion_rate"
pathways_completion <- pathways_completion[, grepl("completion_rate", colnames(pathways_completion))]
colnames(pathways_completion) <- gsub("_completion_rate", "", colnames(pathways_completion))

rownames(pathways_completion) <- gsub('-', '.', rownames(pathways_completion))

#keep rows pathways that are in pathway_otu_selected
pathways_completion <- pathways_completion[rownames(pathways_completion) %in% colnames(pathway_otu_selected), ]
pathways_completion <- pathways_completion[rownames(pathways_completion) %in% colnames(pathway_others), ]


### Test exact de Fisher pour chaque pathway
results <- data.frame(Pathway = colnames(pathway_otu_selected),
                      P_value = NA,
                      Odds_Ratio = NA,
                      Direction = NA, 
                      Tot_Nb_Reactions = NA)



pathways_significatifs <- c()
p_values <- c()

for (i in 1:ncol(pathway_otu_selected)) {
  
  pathway <- colnames(pathway_otu_selected)[i]
  
  LOW_THRESHOLD <- 0.5
  HIGH_THRESHOLD <- 0.9

  # Contingence pour OTUs sélectionnés (x<0.5 absent, x>0.9 présent, entre les deux TW)

  selected_present <- sum(pathway_otu_selected[, pathway] > HIGH_THRESHOLD)
  selected_TW <- sum(pathway_otu_selected[, pathway] >= LOW_THRESHOLD & pathway_otu_selected[, pathway] <= HIGH_THRESHOLD)
  selected_absent <- sum(pathway_otu_selected[, pathway] < LOW_THRESHOLD)

  others_present <- sum(pathway_others[, pathway] > HIGH_THRESHOLD)
  others_TW <- sum(pathway_others[, pathway] >= LOW_THRESHOLD & pathway_others[, pathway] <= HIGH_THRESHOLD)
  others_absent <- sum(pathway_others[, pathway] < LOW_THRESHOLD)
  
  # Matrice de contingence
  contingency_table <- matrix(c(selected_present, selected_absent, others_present, others_absent), 
                              nrow = 2, byrow = TRUE)
  
  # a partir de la table de contingence, dire si les selected_otus sont significativement plus présents ou non 
  direction <- ifelse(selected_present / (selected_present + selected_absent) > others_present / (others_present + others_absent), "greater", "less")

  #n_tot_Reactions = denominator for this pathway in pathways_completion
  n_tot_Reactions = 0
  pathway_denom <- gsub(".", "-", pathway, fixed = TRUE)
  #get a denominator in any column non empty
  #print(paste("Processing pathway:", pathway, "with denominator:", pathway_denom))
  try({
    n_tot_Reactions <- pathways_completion[pathway_denom, !grepl("rxn",colnames(pathways_completion)) & (pathways_completion[pathway_denom, ] != "")][1]
    denom <- sub(".*/", "", n_tot_Reactions)
  }, silent = TRUE)
   #print(paste0("Denominator for pathway ", pathway, " is: ", denom))
    

  # Test de Fisher
  test_result <- fisher.test(contingency_table, alternative = "greater")
  
  results$P_value[i] <- test_result$p.value
  results$Odds_Ratio[i] <- test_result$estimate
  results$Direction[i] <- direction
  results$Tot_Nb_Reactions[i] <- denom
  
  if (test_result$p.value < 0.05) {
    pathways_significatifs <- c(pathways_significatifs, pathway)

  }
    p_values <- c(p_values, test_result$p.value)
  # if (pathway == "NADPHOS.DEPHOS.PWY.1") {
  #   print(contingency_table)
  # }
}

results$P_value_corrected <- p.adjust(results$P_value, method = "BH")
results_significatifs <- results %>% filter(P_value_corrected < 0.05)
results %>% arrange(P_value) %>% head(10) 




library(xml2)

owl <- read_xml("./data_more/biopax-level3.owl")
ns <- xml_ns(owl)

get_pathway_info <- function(pw_id) {
  
  # Cas 1 : xref inline dans le Pathway (comme PWY-7675)
  pathway_node <- xml_find_all(owl,
    paste0("//bp:Pathway[.//bp:UnificationXref[bp:id='", pw_id, "' and bp:db='MetaCyc']]"),
    ns)
  
  # Cas 2 : xref séparé référencé (comme TRPSYN-PWY)
  if (length(pathway_node) == 0) {
    xref_node <- xml_find_all(owl,
      paste0("//bp:UnificationXref[bp:id='", pw_id, "' and bp:db='MetaCyc']"),
      ns)
    if (length(xref_node) > 0) {
      rdf_id <- xml_attr(xref_node[[1]], "ID")
      pathway_node <- xml_find_all(owl,
        paste0("//bp:Pathway[bp:xref/@rdf:resource='#", rdf_id, "']"),
        ns)
    }
  }
  
  if (length(pathway_node) == 0) return(NULL)
  
  list(
    id        = pw_id,
    name      = xml_text(xml_find_first(pathway_node[[1]], "bp:standardName", ns)),
    comment   = xml_text(xml_find_first(pathway_node[[1]], "bp:comment", ns)),
    reactions = xml_attr(xml_find_all(pathway_node[[1]], "bp:pathwayComponent", ns), "resource")
  )
}

pathways <-  c("TRPSYN-PWY", "NADPHOS-DEPHOS-PWY-1", "NADPHOS-DEPHOS-PWY", "PWY-7675", "PWY-6416", "PWYQT-4429")
comments <- list()
for (pw in pathways) {
  info <- get_pathway_info(pw)
  cat("Pathway:", pw, "\n")
  if (!is.null(info)) {
    cat("Name:", info$name, "\n")
    cat("Comment:", info$comment, "\n")
    comments[[pw]] <- info$comment
  } else {
    cat("Aucune information trouvée pour", pw, "\n")
  }
  cat("\n-----------------------\n\n")
}

write.csv(comments, "./pathway_comments.csv", row.names = TRUE)
