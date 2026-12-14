# =============================================================================
# simulate_data.R - Simulated dataset with the same files and formats as the
# real data, to test the pipeline without access to the patient data.
#
# Usage (from the repository root):
#   Rscript simulated_data/simulate_data.R
#
# Writes simulated_data/data/ (raw data) and simulated_data/data_more/ (inputs).
# The Excel metadata file is only written if the writexl package is installed.
#
# Content: 260 samples, 400 OTUs, ~28% "Active" samples; 20 OTUs have a
# 3-fold higher or lower abundance in active samples; three pairs of strongly
# correlated OTUs; two samples without label (and one metadata row without
# microbiome profile); one sample id starting with a digit; 45 pathways.
# Taxonomic names, clinical variables and pathway profiles are random.
# =============================================================================

set.seed(42)
raw_dir <- "simulated_data/data"
work_dir <- "simulated_data/data_more"
dir.create(raw_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(work_dir, recursive = TRUE, showWarnings = FALSE)

# ---- OTU table ---------------------------------------------------------------------

n <- 260
p <- 400
ids <- c("300732573_S51", sprintf("S%04d_S%d", 2:n, 2:n))
label <- sample(c("Remission", "Active"), n, replace = TRUE, prob = c(0.72, 0.28))

base <- exp(rnorm(p, mean = 0, sd = 2))
base <- base / sum(base)
prevalence <- plogis(rnorm(p, 1, 2))
differential <- sample(p, 20)
fold_change <- ifelse(seq_along(differential) %% 2 == 0, 3, 1 / 3)
counts <- matrix(0L, nrow = p, ncol = n)
for (j in seq_len(n)) {
  mu <- base
  if (label[j] == "Active") mu[differential] <- mu[differential] * fold_change
  mu <- mu / sum(mu) * sample(15000:40000, 1)
  present <- rbinom(p, 1, prevalence)
  counts[, j] <- rnbinom(p, size = 0.8, mu = mu) * present
}
# Three pairs of strongly correlated OTUs among the abundant ones
abundant <- order(base * prevalence, decreasing = TRUE)[1:60]
for (k in 1:3) {
  a <- abundant[2 * k]
  b <- abundant[2 * k + 1]
  counts[b, ] <- round(counts[a, ] * 0.7 + rpois(n, 2))
}
rownames(counts) <- paste0("OTU_", seq_len(p))
colnames(counts) <- ids
write.table(data.frame(observation_name = rownames(counts), counts, check.names = FALSE),
            file.path(raw_dir, "taxon_abundance_383patients_567ech_rms.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

# ---- Taxonomy ----------------------------------------------------------------------

phyla <- c("Firmicutes", "Bacteroidota", "Proteobacteria", "Actinobacteriota")
genera <- c("Roseburia", "Bacteroides", "Haemophilus", "Bifidobacterium", "Veillonella", "unknown")
taxonomy <- sprintf("Bacteria;%s;Class%d;Order%d;Family%d;%s",
                    sample(phyla, p, TRUE), sample(1:5, p, TRUE), sample(1:6, p, TRUE),
                    sample(1:8, p, TRUE), sample(genera, p, TRUE))
write.csv(data.frame(observation_name = rownames(counts), NCBI_taxonomy = taxonomy),
          file.path(raw_dir, "TAXONOMY.csv"), row.names = FALSE)

# ---- Metadata, train/test split ------------------------------------------------------

calprotectin <- ifelse(label == "Active", runif(n, 260, 1200), runif(n, 5, 240))
metadata <- data.frame(
  Categorie_3GROUPES = label,
  Age = round(rnorm(n, 40, 15), 1),
  BMI = round(rnorm(n, 24, 5)),
  Sex = sample(c("F", "M"), n, TRUE),
  ATCD_CHIR = sample(c("YES", "NO"), n, TRUE),
  Montreal_A = sample(c("A1", "A2", "A3"), n, TRUE),
  Montreal_B = sample(c("B1", "B2", "B3"), n, TRUE),
  Montreal_L = sample(c("L1", "L2", "L3"), n, TRUE),
  Montreal_L4 = ifelse(runif(n) < 0.12, "L4", NA),
  SMOKING = sample(c("YES", "NO", "ATCD"), n, TRUE),
  Fecal_calprotectin = round(calprotectin),
  Anti_TNFalpha = sample(c("YES", "NO"), n, TRUE),
  row.names = make.names(ids)
)
metadata$BMI[sample(n, 5)] <- NA
# Two samples without label, and one metadata row without microbiome profile
unlabelled <- sample(n, 2)
metadata$Categorie_3GROUPES[unlabelled] <- NA
metadata$Fecal_calprotectin[unlabelled] <- NA
extra <- metadata[1, ]
rownames(extra) <- "X999999_S999"
extra$Categorie_3GROUPES <- NA
metadata <- rbind(metadata, extra)

test_ids <- sample(rownames(metadata), 55)
write.csv(metadata[!rownames(metadata) %in% test_ids, ], file.path(work_dir, "metadata_train_with_new_labels.csv"))
write.csv(metadata[rownames(metadata) %in% test_ids, ], file.path(work_dir, "metadata_test_with_new_labels.csv"))

# Excel file: first column = sample id; columns 3, 4 and 15 are not used by the
# pipeline; three activity groups, merged into "Active" / "Remission"
if (requireNamespace("writexl", quietly = TRUE)) {
  group <- ifelse(is.na(metadata$Categorie_3GROUPES), "C_severe",
                  ifelse(metadata$Categorie_3GROUPES == "Active", "A_active", "B_remission"))
  excel <- data.frame(
    `Sample ID` = sub("^X", "", rownames(metadata)), `Categorie 3GROUPES` = group,
    Patient = paste0("P", seq_len(nrow(metadata))), Visit = 1,
    ATCD_CHIR = metadata$ATCD_CHIR, BMI = metadata$BMI, Age = metadata$Age, Sex = metadata$Sex,
    SMOKING = metadata$SMOKING, Montreal_A = metadata$Montreal_A, Montreal_B = metadata$Montreal_B,
    Montreal_L = metadata$Montreal_L, Montreal_L4 = metadata$Montreal_L4,
    Fecal_calprotectin = metadata$Fecal_calprotectin, Comment = "",
    `Anti-TFNalpha` = metadata$Anti_TNFalpha, check.names = FALSE
  )
  writexl::write_xlsx(excel, file.path(raw_dir, "Metadata_Crohn_567_TOUTES_VARIABLES.xlsx"))
} else {
  message("writexl not installed: Metadata_Crohn_567_TOUTES_VARIABLES.xlsx not written")
}

# ---- EsMeCaTa outputs ------------------------------------------------------------------

pathways <- c("TRPSYN-PWY", "NADPHOS-DEPHOS-PWY", "PWY-7675", "PWY-6416", "PWYQT-4429",
              sprintf("PWY-%d", 1:40))
occurrence <- matrix(round(runif(p * length(pathways))^2, 2), nrow = p,
                     dimnames = list(rownames(counts), pathways))
occurrence[sample(length(occurrence), length(occurrence) / 3)] <- 0
occurrence <- occurrence[-c(399, 400), ]   # two OTUs without annotation
write.table(data.frame(observation_name = rownames(occurrence), occurrence, check.names = FALSE),
            file.path(work_dir, "pathway_occurrence.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

pathway_table <- data.frame(Pathway = pathways,
                            OTU_1_completion_rate = sprintf("2/%d", 3 + seq_along(pathways) %% 5),
                            OTU_1_rxn = "RXN-1")
write.table(pathway_table, file.path(work_dir, "pathways.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

# Minimal BioPAX file describing two pathways
writeLines(c(
  '<?xml version="1.0"?>',
  '<rdf:RDF xmlns:rdf="http://www.w3.org/1999/02/22-rdf-syntax-ns#" xmlns:bp="http://www.biopax.org/release/biopax-level3.owl#">',
  '  <bp:Pathway rdf:ID="Pathway1"><bp:standardName>L-tryptophan biosynthesis</bp:standardName>',
  '    <bp:comment>Simulated description.</bp:comment><bp:xref rdf:resource="#UnificationXref1"/></bp:Pathway>',
  '  <bp:UnificationXref rdf:ID="UnificationXref1"><bp:db>MetaCyc</bp:db><bp:id>TRPSYN-PWY</bp:id></bp:UnificationXref>',
  '  <bp:Pathway rdf:ID="Pathway2"><bp:standardName>Kdo transfer to lipid IVA</bp:standardName>',
  '    <bp:comment>Simulated description.</bp:comment><bp:xref><bp:UnificationXref rdf:ID="UnificationXref2"><bp:db>MetaCyc</bp:db><bp:id>PWY-7675</bp:id></bp:UnificationXref></bp:xref></bp:Pathway>',
  '</rdf:RDF>'
), file.path(work_dir, "biopax-level3.owl"))

message("Simulated data written to ", raw_dir, " and ", work_dir)
