# =============================================================================
# 01_prepare_data.R - Training/test matrices, OTU filtering, CLR transform and
# repeated subsampling (article, section 2.3).
#
# Inputs : PATHS$otu_table, PATHS$metadata_train, PATHS$metadata_test
#          (PATHS$taxonomy, optional, annotates the correlated OTU pairs)
# Outputs: data/processed/
#   counts_train.csv, clr_train.csv   training samples x retained OTUs
#   counts_test.csv,  clr_test.csv    test samples x retained OTUs
#   metadata_train.csv, metadata_test.csv
#   clr_reference_otus.txt            OTUs used as reference of the CLR transform (training set)
#   correlated_pairs.csv              OTU pairs with a Pearson correlation > threshold
#   subsamples.csv                    sample ids of each subsample
# =============================================================================

source("config.R")
source("R/utils.R")
check_repository_root()
out_dir <- dir_create(PATHS$processed)

# Pairs of OTUs whose Pearson correlation exceeds `threshold` (one row per pair).
correlated_pairs <- function(x, threshold) {
  r <- stats::cor(x)
  idx <- which(r > threshold & r < 1, arr.ind = TRUE)
  pairs <- data.frame(OTU1 = rownames(r)[idx[, 1]], OTU2 = colnames(r)[idx[, 2]],
                      correlation = r[idx], stringsAsFactors = FALSE)
  if (nrow(pairs) == 0) return(pairs)
  pairs[!duplicated(t(apply(pairs, 1, sort))), , drop = FALSE]
}

# ---- 1. Data -----------------------------------------------------------------

counts <- read_otu_table(PATHS$otu_table)
metadata_train <- read_table_rownames(PATHS$metadata_train)
metadata_test <- read_table_rownames(PATHS$metadata_test)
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

# Only labelled samples are analysed.
keep_labelled <- function(metadata, set_name) {
  labelled <- !is.na(metadata[[PARAMS$label_column]])
  if (any(!labelled)) {
    message(sprintf("%s metadata: %d samples without label removed", set_name, sum(!labelled)))
  }
  metadata[labelled, , drop = FALSE]
}
metadata_train <- keep_labelled(metadata_train, "Training")
metadata_test <- keep_labelled(metadata_test, "Test")

# Samples keep the order of the OTU table, which determines the subsamples.
train_ids <- rownames(counts)[rownames(counts) %in% rownames(metadata_train)]
test_ids <- rownames(counts)[rownames(counts) %in% rownames(metadata_test)]
no_profile <- setdiff(c(rownames(metadata_train), rownames(metadata_test)), rownames(counts))
if (length(no_profile) > 0) {
  message(sprintf("%d labelled samples have no microbiome profile and are ignored", length(no_profile)))
}

y_train <- get_labels(metadata_train, train_ids)
y_test <- get_labels(metadata_test, test_ids)
describe <- function(y) paste(sprintf("%s = %d", levels(y), as.vector(table(y))), collapse = ", ")
message(sprintf("Training set: %d samples (%s)", length(y_train), describe(y_train)))
message(sprintf("Test set: %d samples (%s)", length(y_test), describe(y_test)))

calpro <- PARAMS$calprotectin_column
if (calpro %in% colnames(metadata_train)) {
  n_missing <- sum(is.na(metadata_train[train_ids, calpro])) + sum(is.na(metadata_test[test_ids, calpro]))
  if (n_missing > 0) {
    warning(sprintf("%d labelled samples have no %s value: check how their label was defined",
                    n_missing, calpro), call. = FALSE)
  }
}

counts_train_all <- counts[train_ids, , drop = FALSE]
counts_test_all <- counts[test_ids, , drop = FALSE]

# ---- 2. OTU filters, defined on the training set only --------------------------

# (a) Prevalence
prevalence <- colSums(counts_train_all > 0) / nrow(counts_train_all)
clr_reference <- colnames(counts_train_all)[prevalence >= PARAMS$prevalence_threshold]
message(sprintf("Prevalence >= %.0f%%: %d OTUs", 100 * PARAMS$prevalence_threshold, length(clr_reference)))

# (b) CLR transform, relative to the prevalent OTUs
clr_train_all <- clr_transform(counts_train_all[, clr_reference, drop = FALSE])

# (c) Variance of the CLR values
n_top <- min(round(ncol(counts) * PARAMS$variance_top_fraction), length(clr_reference))
clr_variance <- apply(clr_train_all, 2, var)
top_variance <- names(clr_variance)[order(clr_variance, decreasing = TRUE)[seq_len(n_top)]]
features <- colnames(counts)[colnames(counts) %in% top_variance]
message(sprintf("Most variable OTUs kept: %d", length(features)))

# (d) Correlated OTUs (Pearson correlation of the counts)
pairs <- correlated_pairs(counts_train_all[, features, drop = FALSE], PARAMS$correlation_threshold)
if (nrow(pairs) > 0 && file.exists(PATHS$taxonomy)) {
  taxonomy <- read.csv(PATHS$taxonomy, header = TRUE, stringsAsFactors = FALSE)
  pairs$taxonomy1 <- taxonomy$NCBI_taxonomy[match(pairs$OTU1, taxonomy$observation_name)]
  pairs$taxonomy2 <- taxonomy$NCBI_taxonomy[match(pairs$OTU2, taxonomy$observation_name)]
}
message(sprintf("OTU pairs with r > %.2f: %d", PARAMS$correlation_threshold, nrow(pairs)))

# TODO(author): according to the article, one OTU of each group of correlated
# OTUs was kept at random, which gave 197 OTUs. The code used for the article
# only listed the correlated pairs: the removal step was commented out
# (`otus_to_remove <- unique(strongly_correlated_otus$OTU2)`, which corresponds
# to `unique(pairs$OTU2)` here). Fill in `otus_to_remove` with the procedure
# actually used. As it is, no OTU is removed.
otus_to_remove <- character(0)
if (nrow(pairs) > 0 && length(otus_to_remove) == 0) {
  warning(sprintf("%d correlated OTU pairs found but no OTU removed (see the TODO in 01_prepare_data.R)",
                  nrow(pairs)), call. = FALSE)
}
features <- setdiff(features, otus_to_remove)

# ---- 3. Training and test matrices ---------------------------------------------

counts_train <- counts_train_all[, features, drop = FALSE]
clr_train <- clr_train_all[, features, drop = FALSE]
counts_test <- counts_test_all[, features, drop = FALSE]
# The test samples are CLR-transformed over all the OTUs of the table (no
# prevalence filter), then restricted to the retained OTUs.
clr_test <- clr_transform(counts_test_all)[, features, drop = FALSE]

# ---- 4. Subsamples -------------------------------------------------------------

# Seeds 1 to n_subsamples, as in the original analysis.
subsamples <- do.call(rbind, lapply(seq_len(PARAMS$n_subsamples), function(i) {
  idx <- subsample_indices(nrow(counts_train), PARAMS$subsample_fraction, seed = i)
  data.frame(run = subsample_runs()[i], sample = rownames(counts_train)[idx])
}))

# ---- 5. Outputs ------------------------------------------------------------------

write_table_rownames(counts_train, file.path(out_dir, "counts_train.csv"))
write_table_rownames(clr_train, file.path(out_dir, "clr_train.csv"))
write_table_rownames(counts_test, file.path(out_dir, "counts_test.csv"))
write_table_rownames(clr_test, file.path(out_dir, "clr_test.csv"))
write_table_rownames(metadata_train[train_ids, , drop = FALSE], file.path(out_dir, "metadata_train.csv"))
write_table_rownames(metadata_test[test_ids, , drop = FALSE], file.path(out_dir, "metadata_test.csv"))
writeLines(clr_reference, file.path(out_dir, "clr_reference_otus.txt"))
write.csv(pairs, file.path(out_dir, "correlated_pairs.csv"), row.names = FALSE)
write.csv(subsamples, file.path(out_dir, "subsamples.csv"), row.names = FALSE)

message(sprintf("Final matrices: %d training and %d test samples x %d OTUs",
                nrow(counts_train), nrow(counts_test), length(features)))
write_session_info("01_prepare_data")
