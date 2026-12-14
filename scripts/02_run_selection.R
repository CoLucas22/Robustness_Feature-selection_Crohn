# =============================================================================
# 02_run_selection.R - Runs the feature selection methods on each subsample of
# the training set and on the full training set (article, sections 2.2-2.3).
#
# Usage:
#   Rscript scripts/02_run_selection.R [--methods DESeq2,LDA] [--runs 1,2,full_train]
#                                      [--data-dir data_more] [--out-dir results_more_Remission_calpro]
#
# By default every method (and the random baseline) is run on the subsamples
# data_more/subsampled_data_run_<i>/, with results in
# results_more_Remission_calpro/subsampled_data_run_<i>/Results_<method>/, and
# every method on the full training set, with results in
# results_Remission_complete_train/Results_<method>/.
# --data-dir and --out-dir apply to the subsamples (e.g. a permuted dataset).
#
# To run one method on any pair of files, with the arguments of the original
# per-method scripts, use scripts/run_method.R.
# =============================================================================

source("config.R")
source("R/utils.R")
source("R/selection_methods.R")
check_repository_root()

parse_args <- function(args) {
  opts <- list(methods = c(PARAMS$methods, "Random"),
               runs = c(as.character(seq_len(PARAMS$n_subsamples)), FULL_TRAIN_RUN),
               data_dir = PATHS$subsamples,
               out_dir = PATHS$results_subsamples)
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

for (run in opts$runs) {
  full_train <- identical(run, FULL_TRAIN_RUN)
  for (method in opts$methods) {
    if (method == "Random" && full_train) next
    input_type <- METHOD_INPUT[[method]]
    abundance_file <- if (full_train) {
      if (input_type == "counts") PATHS$counts_train else PATHS$clr_train
    } else {
      subsample_file(run, input_type, root = opts$data_dir)
    }
    out <- if (full_train) method_dir(run, method) else method_dir(run, method, root = opts$out_dir)
    seed <- PARAMS$seed + if (full_train) 0L else as.integer(run)

    message(sprintf("[run %s] %s on %s", run, method, abundance_file))
    selected <- run_selection(method, abundance_file, PATHS$metadata_train,
                              PARAMS$label_column, out, seed)
    message(sprintf("[run %s] %s: %d OTUs selected", run, method, length(unique(selected))))
  }
}

write_session_info("02_run_selection")
