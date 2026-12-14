# =============================================================================
# 01_prepare_data.R - Training/test matrices, OTU filtering, CLR transform and
# repeated subsampling (article, section 2.3).
#
# Inputs : PATHS$otu_table, PATHS$metadata_train, PATHS$metadata_test,
#          PATHS$metadata_excel (optional), PATHS$taxonomy (optional)
# Outputs (data_more/):
#   otu_data_preprocessed_train_Remission.csv       training counts, retained OTUs
#   otu_data_preprocessed_train_CLR_Remission.csv   training CLR values
#   otu_data_preprocessed_test_Remission.csv        test counts
#   otu_data_preprocessed_test_CLR_Remission.csv    test CLR values
#   metadata_preprocessed_train_Remission.csv       clinical metadata from the Excel file
#   metadata_preprocessed_test_Remission.csv
#   subsampled_data_run_<i>/otu_data_reduced.csv, otu_data_reduced_CLR.csv
# and tables/correlated_otu_pairs.csv
# =============================================================================

source("config.R")
source("R/utils.R")
check_repository_root()
data_dir <- dir_create(PATHS$subsamples)
tables_dir <- dir_create(PATHS$tables)

# Pairs of OTUs whose Pearson correlation exceeds `threshold` (one row per pair).
correlated_pairs <- function(x, threshold) {
  r <- stats::cor(x)
  idx <- which(r > threshold & r < 1, arr.ind = TRUE)
  pairs <- data.frame(OTU1 = rownames(r)[idx[, 1]], OTU2 = colnames(r)[idx[, 2]],
                      correlation = r[idx], stringsAsFactors = FALSE)
  if (nrow(pairs) == 0) return(pairs)
  pairs[!duplicated(t(apply(pairs, 1, sort))), , drop = FALSE]
}

# Clinical metadata of the Excel file (columns renamed and typed, activity
# groups merged into "Active" / "Remission").
read_metadata_excel <- function(path) {
  metadata <- as.data.frame(readxl::read_excel(path))
  rownames(metadata) <- make.names(metadata[[1]])   # same ids as the OTU table
  metadata <- metadata[, -c(1, 3, 4, 15)]
  colnames(metadata) <- gsub(" ", "_", colnames(metadata))
  as_factor <- c("Categorie_3GROUPES", "ATCD_CHIR", "Sex", "SMOKING", "Montreal_A", "Montreal_L",
                 "Montreal_L4", "Montreal_B", "Infliximab", "Adalimumab", "Golimumab",
                 "Anti-TFNalpha", "Vedolizumab", "Ustekinumab", "Azathioprine", "Methotrexate")
  as_number <- c("BMI", "Age", "Fecal_calprotectin")
  for (v in intersect(as_factor, colnames(metadata))) metadata[[v]] <- as.factor(metadata[[v]])
  for (v in intersect(as_number, colnames(metadata))) metadata[[v]] <- suppressWarnings(as.numeric(metadata[[v]]))
  # The three groups of the Excel file (alphabetical order) become two groups
  levels(metadata$Categorie_3GROUPES) <- c("Active", "Remission", "Active")
  colnames(metadata)[colnames(metadata) == "Anti-TFNalpha"] <- "Anti_TNFalpha"
  metadata
}

# ---- 1. Data -----------------------------------------------------------------

counts <- read_otu_table(PATHS$otu_table)
metadata_train <- read_table_rownames(PATHS$metadata_train, "training metadata")
metadata_test <- read_table_rownames(PATHS$metadata_test, "test metadata")
message(sprintf("OTU table: %d samples x %d OTUs", nrow(counts), ncol(counts)))

# TODO(author): the code that split the samples into the training and test sets
# and derived the activity labels (fecal calprotectin > 250 ug/g = "Active") is
# not part of the repository: the two metadata files are used as provided.
# Add it here, and state whether all the samples of a patient are in the same set.

overlap <- intersect(rownames(metadata_train), rownames(metadata_test))
if (length(overlap) > 0) {
  stop("Samples present in both the training and the test metadata: ",
       paste(head(overlap), collapse = ", "), call. = FALSE)
}

# Samples without label are not analysed.
keep_labelled <- function(metadata, set_name) {
  labelled <- !is.na(metadata[[PARAMS$label_column]])
  if (any(!labelled)) {
    message(sprintf("%s metadata: %d samples without label not used", set_name, sum(!labelled)))
  }
  metadata[labelled, , drop = FALSE]
}
metadata_train <- keep_labelled(metadata_train, "Training")
metadata_test <- keep_labelled(metadata_test, "Test")

# Samples keep the order of the OTU table, which determines the subsamples.
train_ids <- rownames(counts)[rownames(counts) %in% rownames(metadata_train)]
test_ids <- rownames(counts)[rownames(counts) %in% rownames(metadata_test)]
y_train <- get_labels(metadata_train, train_ids)
y_test <- get_labels(metadata_test, test_ids)
describe <- function(y) paste(sprintf("%s = %d", levels(y), as.vector(table(y))), collapse = ", ")
message(sprintf("Training set: %d samples (%s)", length(y_train), describe(y_train)))
message(sprintf("Test set: %d samples (%s)", length(y_test), describe(y_test)))

counts_train_all <- counts[train_ids, , drop = FALSE]
counts_test_all <- counts[test_ids, , drop = FALSE]

# ---- 2. OTU filters, defined on the training set only --------------------------

# (a) Prevalence
prevalence <- colSums(counts_train_all > 0) / nrow(counts_train_all)
prevalent <- colnames(counts_train_all)[prevalence >= PARAMS$prevalence_threshold]
message(sprintf("Prevalence >= %.0f%%: %d OTUs", 100 * PARAMS$prevalence_threshold, length(prevalent)))

# (b) CLR transform, relative to the prevalent OTUs
clr_train_all <- clr_transform(counts_train_all[, prevalent, drop = FALSE])

# (c) Variance of the CLR values (the CLR matrix keeps the order of decreasing variance)
n_top <- min(round(ncol(counts) * PARAMS$variance_top_fraction), length(prevalent))
clr_variance <- apply(clr_train_all, 2, var)
top_variance <- names(clr_variance)[order(clr_variance, decreasing = TRUE)[seq_len(n_top)]]
message(sprintf("Most variable OTUs kept: %d", length(top_variance)))

# (d) Correlated OTUs (Pearson correlation of the counts)
features <- colnames(counts)[colnames(counts) %in% top_variance]
pairs <- correlated_pairs(counts_train_all[, features, drop = FALSE], PARAMS$correlation_threshold)
if (nrow(pairs) > 0 && file.exists(PATHS$taxonomy)) {
  taxonomy <- read.csv(PATHS$taxonomy, header = TRUE, stringsAsFactors = FALSE)
  pairs$taxonomy1 <- taxonomy$NCBI_taxonomy[match(pairs$OTU1, taxonomy$observation_name)]
  pairs$taxonomy2 <- taxonomy$NCBI_taxonomy[match(pairs$OTU2, taxonomy$observation_name)]
}
write.csv(pairs, file.path(tables_dir, "correlated_otu_pairs.csv"), row.names = FALSE)
message(sprintf("OTU pairs with r > %.2f: %d", PARAMS$correlation_threshold, nrow(pairs)))

# TODO(author): according to the article, one OTU of each group of correlated
# OTUs was kept at random, which gave 197 OTUs. The original code only listed
# the correlated pairs: the removal step was commented out
# (`otus_to_remove <- unique(strongly_correlated_otus$OTU2)`, which corresponds
# to `unique(pairs$OTU2)` here). Fill in `otus_to_remove` with the procedure
# actually used. As it is, no OTU is removed.
otus_to_remove <- character(0)
if (nrow(pairs) > 0 && length(otus_to_remove) == 0) {
  warning(sprintf("%d correlated OTU pairs found but no OTU removed (see the TODO in 01_prepare_data.R)",
                  nrow(pairs)), call. = FALSE)
}
features <- setdiff(features, otus_to_remove)
top_variance <- setdiff(top_variance, otus_to_remove)

# ---- 3. Training and test matrices ---------------------------------------------

counts_train <- counts_train_all[, features, drop = FALSE]
clr_train <- clr_train_all[, top_variance, drop = FALSE]
counts_test <- counts_test_all[, features, drop = FALSE]
# The test samples are CLR-transformed over all the OTUs of the table (no
# prevalence filter), then restricted to the retained OTUs (sorted by OTU number).
clr_test <- clr_transform(counts_test_all)[, top_variance, drop = FALSE]
clr_test <- clr_test[, order(as.numeric(gsub("OTU_", "", colnames(clr_test)))), drop = FALSE]

write_table_rownames(counts_train, PATHS$counts_train)
write_table_rownames(clr_train, PATHS$clr_train)
write_table_rownames(counts_test, PATHS$counts_test)
write_table_rownames(clr_test, PATHS$clr_test)

# Clinical metadata from the Excel file, in the row order of the matrices
if (file.exists(PATHS$metadata_excel)) {
  metadata_excel <- read_metadata_excel(PATHS$metadata_excel)
  write_table_rownames(metadata_excel[match(train_ids, rownames(metadata_excel)), , drop = FALSE],
                       PATHS$metadata_preprocessed_train)
  write_table_rownames(metadata_excel[match(test_ids, rownames(metadata_excel)), , drop = FALSE],
                       PATHS$metadata_preprocessed_test)
} else {
  message("Excel metadata not found (", PATHS$metadata_excel, "): metadata_preprocessed_* not written")
}

# ---- 4. Subsamples -------------------------------------------------------------

# Seeds 1 to n_subsamples, as in the original analysis.
for (i in seq_len(PARAMS$n_subsamples)) {
  idx <- subsample_indices(nrow(counts_train), PARAMS$subsample_fraction, seed = i)
  dir_create(dirname(subsample_file(i, "counts")))
  write_table_rownames(counts_train[idx, , drop = FALSE], subsample_file(i, "counts"))
  write_table_rownames(clr_train[idx, , drop = FALSE], subsample_file(i, "clr"))
}

message(sprintf("Final matrices: %d training and %d test samples x %d OTUs",
                nrow(counts_train), nrow(counts_test), length(features)))
write_session_info("01_prepare_data")
