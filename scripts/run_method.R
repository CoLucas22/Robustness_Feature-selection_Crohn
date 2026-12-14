# =============================================================================
# run_method.R - Runs one selection method, with the arguments of the original
# per-method scripts.
#
# Usage:
#   Rscript scripts/run_method.R <method> <abundance_file> <metadata_file> <condition_column> <out_folder> [seed]
#
# <method> is one of DESeq2, ANCOMBC2, ALDEx2, MaAsLin3, LDA, Random. Counts are
# expected for DESeq2, ANCOM-BC2 and ALDEx2, CLR values for MaAsLin3, LDA and
# Random. Example:
#   Rscript scripts/run_method.R LDA data_more/subsampled_data_run_1/otu_data_reduced_CLR.csv \
#     data_more/metadata_train_with_new_labels.csv Categorie_3GROUPES results_test
# =============================================================================

source("config.R")
source("R/utils.R")
source("R/selection_methods.R")
check_repository_root()

args <- commandArgs(trailingOnly = TRUE)
if (!length(args) %in% c(5, 6)) {
  stop("Usage: Rscript scripts/run_method.R <method> <abundance_file> <metadata_file> ",
       "<condition_column> <out_folder> [seed]", call. = FALSE)
}
method <- args[1]
if (!method %in% names(SELECTION_FUNCTIONS)) {
  stop("Unknown method: ", method, ". Choose among ", paste(names(SELECTION_FUNCTIONS), collapse = ", "),
       call. = FALSE)
}
seed <- if (length(args) == 6) as.integer(args[6]) else PARAMS$seed

selected <- run_selection(method, args[2], args[3], args[4], args[5], seed)
message(sprintf("%s: %d OTUs selected", method, length(unique(selected))))
