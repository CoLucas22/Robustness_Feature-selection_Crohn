# =============================================================================
# 02_run_selection.R - Runs the feature selection methods on each subsample of
# the training set and on the full training set (article, sections 2.2-2.3).
#
# Usage:
#   Rscript scripts/02_run_selection.R [--methods DESeq2,LDA] [--runs run_01,full_train]
#                                      [--data-dir data/processed] [--out-dir results/selection]
# By default every method (and the random baseline) is run on the subsamples,
# and every method on the full training set.
#
# Outputs: <out-dir>/<run>/<method>/all_results.csv and selected_features.csv
# =============================================================================

source("config.R")
source("R/utils.R")
source("R/selection_methods.R")
check_repository_root()

parse_args <- function(args) {
  opts <- list(methods = c(PARAMS$methods, "Random"),
               runs = c(subsample_runs(), FULL_TRAIN_RUN),
               data_dir = PATHS$processed,
               out_dir = file.path(PATHS$results, "selection"))
  if (length(args) %% 2 != 0) stop("Arguments must be given as --name value pairs.", call. = FALSE)
  for (i in seq_len(length(args) / 2) * 2 - 1) {
    value <- args[i + 1]
    switch(args[i],
           "--methods"  = opts$methods <- strsplit(value, ",")[[1]],
           "--runs"     = opts$runs <- strsplit(value, ",")[[1]],
           "--data-dir" = opts$data_dir <- value,
           "--out-dir"  = opts$out_dir <- value,
           stop("Unknown argument: ", args[i], call. = FALSE))
  }
  opts
}

opts <- parse_args(commandArgs(trailingOnly = TRUE))
unknown <- setdiff(opts$methods, names(SELECTION_FUNCTIONS))
if (length(unknown) > 0) stop("Unknown methods: ", paste(unknown, collapse = ", "), call. = FALSE)

counts_train <- read_table_rownames(file.path(opts$data_dir, "counts_train.csv"))
clr_train <- read_table_rownames(file.path(opts$data_dir, "clr_train.csv"))
metadata_train <- read_table_rownames(file.path(opts$data_dir, "metadata_train.csv"))
subsamples <- read.csv(file.path(opts$data_dir, "subsamples.csv"), stringsAsFactors = FALSE)

stopifnot(identical(rownames(counts_train), rownames(clr_train)),
          identical(colnames(counts_train), colnames(clr_train)))
y_train <- get_labels(metadata_train, rownames(counts_train))
if (anyNA(y_train)) stop("Training samples without label.", call. = FALSE)

samples_of_run <- function(run) {
  if (run == FULL_TRAIN_RUN) return(rownames(counts_train))
  ids <- subsamples$sample[subsamples$run == run]
  if (length(ids) == 0) stop("Unknown run: ", run, call. = FALSE)
  ids
}

for (run in opts$runs) {
  ids <- samples_of_run(run)
  y <- y_train[match(ids, rownames(counts_train))]
  run_index <- if (run == FULL_TRAIN_RUN) 0L else match(run, subsample_runs())

  for (method in opts$methods) {
    if (method == "Random" && run == FULL_TRAIN_RUN) next
    out <- dir_create(selection_dir(run, method, opts$out_dir))
    unlink(file.path(out, "selected_features.csv"))
    x <- if (METHOD_INPUT[[method]] == "counts") counts_train[ids, , drop = FALSE] else clr_train[ids, , drop = FALSE]

    message(sprintf("[%s] %s on %d samples x %d OTUs", run, method, nrow(x), ncol(x)))
    selected <- SELECTION_FUNCTIONS[[method]](x, y, out, seed = PARAMS$seed + run_index)
    message(sprintf("[%s] %s: %d OTUs selected", run, method, length(selected)))
  }
}

write_session_info("02_run_selection")
