library(maaslin3)
library(dplyr)
args = commandArgs(trailingOnly=TRUE)


# test if there is at least one argument: if not, return an error
if (length(args)==0) {
  stop("At least one argument must be supplied (input file).n", call.=FALSE)
} else {
    otu_file_clr <- args[1]
    metadata_file <- args[2]
    condition_column <- args[3]
    out_folder <- args[4]

    if(!dir.exists(out_folder)){
        dir.create(out_folder)
    }
}

otu_clr <- read.csv(otu_file_clr, sep = ",", row.names = 1, header = TRUE)
metadata <- read.csv(metadata_file, sep = ",", row.names = 1, header = TRUE)

#match rows
common <- intersect(rownames(otu_clr), rownames(metadata))

metadata <- metadata[common, , drop = FALSE]
otu_clr <- otu_clr[common, , drop = FALSE]

fit_data <- maaslin3(
  input_data = otu_clr,
  input_metadata = metadata,
  output = out_folder,
  fixed_effects = c(condition_column),
  normalization = "NONE",
  transform = "NONE",
  warn_prevalence = FALSE)

# Résultats MaAsLin3
res_maaslin3 <- read.csv(paste0(out_folder, "/all_results.tsv"), sep = "\t", header = TRUE)
# Vérifie quelles colonnes de q-values existent
if ("qval_individual" %in% colnames(res_maaslin3)) {
  res_maaslin3$qval <- res_maaslin3$qval_individual
} else if ("qval" %in% colnames(res_maaslin3)) {
  res_maaslin3$qval <- res_maaslin3$qval
} else if ("qval_joint" %in% colnames(res_maaslin3)) {
  res_maaslin3$qval <- res_maaslin3$qval_joint
} else {
  stop("Aucune colonne de q-values trouvée dans la sortie de MaAsLin3")
}

# Sélection des OTUs significatifs
res_sig <- res_maaslin3 %>%
  filter(qval < 0.05) %>%
  arrange(qval)

#cat("OTUs significatifs MaAsLin3 :", nrow(res_sig), "\n")

write.csv(res_sig, file = paste0(out_folder, "/significant_results.csv"), row.names = FALSE)