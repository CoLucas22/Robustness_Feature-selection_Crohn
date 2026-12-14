# =============================================================================
# R/utils.R - Helpers shared by the analysis scripts.
# =============================================================================

check_repository_root <- function() {
  if (!file.exists("config.R") || !dir.exists("R")) {
    stop("Run the scripts from the repository root (config.R not found).", call. = FALSE)
  }
}

dir_create <- function(...) {
  path <- file.path(...)
  dir.create(path, recursive = TRUE, showWarnings = FALSE)
  path
}

require_file <- function(path, what = "file") {
  if (!file.exists(path)) {
    stop(sprintf("Missing %s: %s", what, path), call. = FALSE)
  }
  invisible(path)
}

# ---- Input / output ------------------------------------------------------------

# Reads the OTU table (OTUs in rows, samples in columns, first column = OTU id)
# and returns a samples x OTUs numeric data frame. Sample ids go through
# make.names() as in read.csv() (e.g. "300732573_S51" -> "X300732573_S51").
read_otu_table <- function(path) {
  require_file(path, "OTU table")
  sep <- if (tolower(tools::file_ext(path)) == "csv") "," else "\t"
  raw <- read.csv(path, sep = sep, header = TRUE, row.names = 1, check.names = TRUE)
  counts <- as.data.frame(t(as.matrix(raw)))
  if (!all(vapply(counts, is.numeric, logical(1)))) {
    stop("The OTU table contains non-numeric columns.", call. = FALSE)
  }
  if (anyNA(counts) || any(counts < 0)) {
    stop("The OTU table contains missing or negative values.", call. = FALSE)
  }
  counts
}

# Tables written with write.csv(row.names = TRUE): samples in rows.
read_table_rownames <- function(path, what = "file") {
  require_file(path, what)
  read.csv(path, row.names = 1, header = TRUE, check.names = FALSE)
}

write_table_rownames <- function(x, path) {
  write.csv(x, path, row.names = TRUE)
}

# Activity labels as a factor with fixed levels ("Active", "Remission").
get_labels <- function(metadata, ids = rownames(metadata)) {
  y <- metadata[ids, PARAMS$label_column]
  unexpected <- setdiff(unique(na.omit(y)), PARAMS$label_levels)
  if (length(unexpected) > 0) {
    stop("Unexpected label values: ", paste(unexpected, collapse = ", "), call. = FALSE)
  }
  factor(y, levels = PARAMS$label_levels)
}

# ---- Transformations -----------------------------------------------------------

# Centred log-ratio transform of each sample: counts are converted to relative
# abundances, a pseudocount is added, and log values are centred on their mean.
# Equivalent to compositions::clr(compositions::acomp(prop + pseudocount)).
clr_transform <- function(counts, pseudocount = PARAMS$clr_pseudocount) {
  counts <- as.matrix(counts)
  prop <- counts / rowSums(counts)
  log_prop <- log(prop + pseudocount)
  as.data.frame(log_prop - rowMeans(log_prop))
}

# Indices of one subsample (sampling without replacement).
subsample_indices <- function(n, fraction, seed) {
  set.seed(seed)
  sample(seq_len(n), size = floor(fraction * n), replace = FALSE)
}

# Class weights w_c = n / (K * n_c), one value per sample.
class_weights <- function(y) {
  y <- droplevels(y)
  n_c <- table(y)
  w <- length(y) / (nlevels(y) * as.numeric(n_c))
  names(w) <- names(n_c)
  unname(w[as.character(y)])
}

# ---- Runs and selection results ------------------------------------------------

FULL_TRAIN_RUN <- "full_train"

# Subsample files written by 01_prepare_data.R
subsample_file <- function(i, type = c("counts", "clr"), root = PATHS$subsamples) {
  type <- match.arg(type)
  name <- if (type == "counts") "otu_data_reduced.csv" else "otu_data_reduced_CLR.csv"
  file.path(root, paste0("subsampled_data_run_", i), name)
}

# Folder of the results of one run: a subsample number or FULL_TRAIN_RUN
run_dir <- function(run, root = NULL) {
  if (identical(run, FULL_TRAIN_RUN)) return(if (is.null(root)) PATHS$results_full_train else root)
  file.path(if (is.null(root)) PATHS$results_subsamples else root, paste0("subsampled_data_run_", run))
}

# Result folder and file names of each method, as in the original scripts
METHOD_OUTPUT <- list(
  DESeq2   = list(folder = "Results_DESeq2", file = "significant_genes.csv", column = "gene"),
  ANCOMBC2 = list(folder = "Results_ANCOMBC", file = "ancombc2_results_significant.csv", column = "taxon"),
  LDA      = list(folder = "Results_LDA", file = "LDA_results.csv", column = "OTU"),
  MaAsLin3 = list(folder = "Results_Maaslin3", file = "significant_results.csv", column = "feature"),
  ALDEx2   = list(folder = "Results_ALDEx2", file = "ALDEx2_significant_OTUs.tsv", column = NULL),
  Random   = list(folder = "Results_Random_5_percent", file = "random_otus_5_percent.txt", column = "x")
)

method_dir <- function(run, method, root = NULL) {
  file.path(run_dir(run, root), METHOD_OUTPUT[[method]]$folder)
}

# OTUs selected by `method` on `run` (one entry per row of the result file, so
# an OTU significant in both MaAsLin3 models appears twice).
read_selected <- function(run, method, root = NULL) {
  spec <- METHOD_OUTPUT[[method]]
  path <- file.path(method_dir(run, method, root), spec$file)
  require_file(path, sprintf("selection result (%s, run %s)", method, run))
  if (is.null(spec$column)) {
    return(rownames(read.csv(path, sep = "\t", row.names = 1, check.names = FALSE)))
  }
  selected <- read.csv(path, stringsAsFactors = FALSE)[[spec$column]]
  as.character(selected[!is.na(selected)])
}

# features x runs logical matrix of the selections of one method.
selection_matrix <- function(method, runs, features, root = NULL) {
  m <- matrix(FALSE, nrow = length(features), ncol = length(runs),
              dimnames = list(features, paste0("run_", runs)))
  for (j in seq_along(runs)) {
    selected <- unique(read_selected(runs[j], method, root))
    unknown <- setdiff(selected, features)
    if (length(unknown) > 0) {
      stop(sprintf("%s (run %s) selected unknown features: %s", method, runs[j],
                   paste(unknown, collapse = ", ")), call. = FALSE)
    }
    m[selected, j] <- TRUE
  }
  m
}

read_consensus <- function() {
  require_file(PATHS$consensus, "consensus signatures (run scripts/03_stability_consensus.R)")
  lapply(jsonlite::fromJSON(PATHS$consensus, simplifyVector = TRUE), as.character)
}

# OTUs of the training matrix (column names of the counts file)
training_features <- function() {
  require_file(PATHS$counts_train, "training matrix (run scripts/01_prepare_data.R)")
  colnames(read.csv(PATHS$counts_train, row.names = 1, nrows = 1, check.names = FALSE))
}

# ---- Taxonomy ------------------------------------------------------------------

read_taxonomy <- function(path = PATHS$taxonomy) {
  require_file(path, "taxonomy file")
  taxo <- read.csv(path, header = TRUE, stringsAsFactors = FALSE)
  ranks <- c("Kingdom", "Phylum", "Class", "Order", "Family", "Genus")
  parts <- strsplit(as.character(taxo$NCBI_taxonomy), ";")
  if (any(lengths(parts) != length(ranks))) {
    stop("Each NCBI_taxonomy entry must have 6 ranks (Kingdom to Genus).", call. = FALSE)
  }
  out <- as.data.frame(do.call(rbind, lapply(parts, trimws)), stringsAsFactors = FALSE)
  colnames(out) <- ranks
  rownames(out) <- taxo$observation_name
  out
}

# ---- Figures -------------------------------------------------------------------

# Saves a ggplot as PDF and EPS (cairo, so that transparency is kept).
save_plot <- function(plot, file_stem, width, height) {
  ggplot2::ggsave(paste0(file_stem, ".pdf"), plot = plot, width = width, height = height)
  ggplot2::ggsave(paste0(file_stem, ".eps"), plot = plot, width = width, height = height,
                  device = grDevices::cairo_ps, fallback_resolution = 600)
}

# ROC curves of several pROC objects on one plot.
plot_roc_curves <- function(rocs, colours = c("blue", "red", "green3", "darkorange", "purple", "grey40"),
                            legend_title = "Signature", digits = 3) {
  stopifnot(!is.null(names(rocs)), length(colours) >= length(rocs))
  colours <- setNames(colours[seq_along(rocs)], names(rocs))

  roc_data <- do.call(rbind, lapply(names(rocs), function(nm) {
    r <- rocs[[nm]]
    d <- data.frame(fpr = 1 - r$specificities, tpr = r$sensitivities, signature = nm)
    d[order(d$fpr, d$tpr), ]
  }))
  roc_data$signature <- factor(roc_data$signature, levels = names(rocs))

  aucs <- vapply(rocs, function(r) as.numeric(pROC::auc(r)), numeric(1))
  annot <- data.frame(
    signature = factor(names(rocs), levels = names(rocs)),
    label = sprintf("%s (AUC = %s)", names(rocs), formatC(aucs, format = "f", digits = digits)),
    x = 0.55,
    y = 0.30 - 0.06 * (seq_along(rocs) - 1)
  )

  ggplot2::ggplot(roc_data, ggplot2::aes(x = fpr, y = tpr, colour = signature)) +
    ggplot2::geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "grey70") +
    ggplot2::geom_step(direction = "hv", linewidth = 0.6) +
    ggplot2::geom_text(data = annot, ggplot2::aes(x = x, y = y, label = label, colour = signature),
                       inherit.aes = FALSE, fontface = "bold", size = 3.5, show.legend = FALSE) +
    ggplot2::scale_colour_manual(values = colours, name = legend_title) +
    ggplot2::scale_x_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.25)) +
    ggplot2::scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.25)) +
    ggplot2::labs(x = "False Positive Rate", y = "True Positive Rate") +
    ggplot2::coord_equal() +
    ggplot2::theme_minimal(base_size = 12) +
    ggplot2::theme(panel.grid.minor = ggplot2::element_blank())
}

# ---- Reproducibility -----------------------------------------------------------

write_session_info <- function(step) {
  out_dir <- dir_create(PATHS$session_info)
  writeLines(capture.output(sessionInfo()), file.path(out_dir, paste0(step, ".txt")))
}
