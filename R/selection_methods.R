# =============================================================================
# R/selection_methods.R - The five feature selection methods compared in the
# article, plus the random selection baseline.
#
# Every function takes
#   x          samples x OTUs data frame (counts or CLR values, see METHOD_INPUT)
#   metadata   sample metadata, rows in the order of x
#   condition  name of the column of `metadata` holding the two groups
#   out_dir    existing output directory
#   seed       seed of the stochastic steps
# writes the same result files as the original scripts in out_dir and returns
# the selected OTUs.
# =============================================================================

# Input matrix used by each method.
METHOD_INPUT <- c(DESeq2 = "counts", ANCOMBC2 = "counts", ALDEx2 = "counts",
                  MaAsLin3 = "clr", LDA = "clr", Random = "clr")

round_counts <- function(x) {
  if (!all(x == round(x))) x <- round(x)
  x
}

# ---- DESeq2 ------------------------------------------------------------------
# Negative binomial model, "poscounts" size factors, Wald test, BH correction.
# Selected: padj < alpha and |log2 fold change| > PARAMS$deseq2_min_abs_lfc.
# Files: DESeq2_all_results.csv, significant_genes.csv
select_deseq2 <- function(x, metadata, condition, out_dir, seed = NULL) {
  counts <- round_counts(x)
  col_data <- data.frame(condition = metadata[[condition]], row.names = rownames(counts))
  dds <- DESeq2::DESeqDataSetFromMatrix(countData = t(as.matrix(counts)),
                                        colData = col_data, design = ~ condition)
  dds <- dds[rowSums(DESeq2::counts(dds)) >= PARAMS$deseq2_min_count, ]
  dds <- DESeq2::estimateSizeFactors(dds, type = "poscounts")
  dds <- DESeq2::estimateDispersions(dds)
  dds <- DESeq2::nbinomWaldTest(dds)
  levels_ <- levels(as.factor(metadata[[condition]]))
  message("Comparing conditions: ", levels_[1], " vs ", levels_[2])
  res <- DESeq2::results(dds, contrast = c("condition", levels_[1], levels_[2]))

  res_df <- as.data.frame(res[order(res$padj), ])
  res_df$gene <- rownames(res_df)
  res_df$diffexpressed <- "NO"
  significant <- !is.na(res_df$padj) & res_df$padj < PARAMS$alpha
  res_df$diffexpressed[significant & res_df$log2FoldChange > PARAMS$deseq2_min_abs_lfc] <- "UP"
  res_df$diffexpressed[significant & res_df$log2FoldChange < -PARAMS$deseq2_min_abs_lfc] <- "DOWN"
  write.csv(res_df, file.path(out_dir, "DESeq2_all_results.csv"), row.names = FALSE)

  selected <- res_df[res_df$diffexpressed != "NO", ]
  selected <- selected[order(selected$padj), ]
  write.csv(selected, file.path(out_dir, "significant_genes.csv"), row.names = FALSE)
  selected$gene
}

# ---- ANCOM-BC2 ---------------------------------------------------------------
# Fixed effect: activity status (no random effect). BH correction, structural
# zero detection, conservative variance (neg_lb). Selected: q < alpha and passed
# the sensitivity analysis to pseudo-counts.
# Files: ancombc2_results_full.csv, ancombc2_results_significant.csv
select_ancombc2 <- function(x, metadata, condition, out_dir, seed) {
  set.seed(seed)
  metadata[[condition]] <- as.factor(metadata[[condition]])
  fit <- ANCOMBC::ancombc2(
    data = x, taxa_are_rows = FALSE, meta_data = metadata,
    fix_formula = condition, p_adj_method = "BH",
    prv_cut = 0, lib_cut = 0,
    struc_zero = TRUE, group = condition, neg_lb = TRUE,
    global = FALSE, pairwise = FALSE, dunnet = FALSE, trend = FALSE,
    alpha = PARAMS$alpha, n_cl = PARAMS$n_cores, verbose = TRUE
  )
  res <- fit$res
  write.csv(res, file.path(out_dir, "ancombc2_results_full.csv"), row.names = FALSE)

  term <- paste0(condition, levels(metadata[[condition]])[2])
  cols <- setNames(paste0(c("diff_", "q_", "lfc_", "passed_ss_"), term),
                   c("diff", "q", "lfc", "passed_ss"))
  if (!all(cols %in% colnames(res))) {
    stop("ANCOM-BC2 output lacks the expected columns: ",
         paste(setdiff(cols, colnames(res)), collapse = ", "), call. = FALSE)
  }
  keep <- res[[cols["diff"]]] & res[[cols["q"]]] < PARAMS$alpha & res[[cols["passed_ss"]]]
  keep[is.na(keep)] <- FALSE
  selected <- res[keep, , drop = FALSE]
  selected <- selected[order(-abs(selected[[cols["lfc"]]])), , drop = FALSE]
  write.csv(selected, file.path(out_dir, "ancombc2_results_significant.csv"), row.names = FALSE)
  selected$taxon
}

# ---- ALDEx2 ------------------------------------------------------------------
# 128 Monte Carlo Dirichlet instances, CLR with all features as denominator,
# Welch's t test with BH correction. Selected: expected BH-adjusted p < alpha.
# Files: ALDEx2_all_results.csv, ALDEx2_significant_OTUs.tsv (OTUs as row names)
select_aldex2 <- function(x, metadata, condition, out_dir, seed) {
  set.seed(seed)
  counts <- round_counts(x)
  x_clr <- ALDEx2::aldex.clr(as.data.frame(t(counts)), conds = metadata[[condition]],
                             mc.samples = PARAMS$aldex2_mc_samples, denom = "all")
  res <- cbind(ALDEx2::aldex.ttest(x_clr, paired.test = FALSE), ALDEx2::aldex.effect(x_clr))
  res$OTU <- rownames(res)
  res <- res[order(res$we.eBH), ]
  write.csv(res, file.path(out_dir, "ALDEx2_all_results.csv"), row.names = FALSE)

  selected <- res[!is.na(res$we.eBH) & res$we.eBH < PARAMS$alpha, ]
  write.table(selected, file.path(out_dir, "ALDEx2_significant_OTUs.tsv"), sep = "\t", quote = FALSE)
  rownames(selected)
}

# ---- MaAsLin3 ----------------------------------------------------------------
# Run on the CLR values, with MaAsLin3's normalization and transform disabled.
# Fixed effect: activity status only. Selected: q (individual) < alpha in the
# abundance or the prevalence model.
# Files: MaAsLin3 outputs (all_results.tsv, ...) and significant_results.csv,
# one row per significant association (an OTU significant in both models
# appears twice).
# TODO(author): the article states that continuous and categorical covariates
# were included in the MaAsLin3 models, but the code only has the activity
# status as fixed effect. Add the covariates here or update the text.
select_maaslin3 <- function(x, metadata, condition, out_dir, seed) {
  set.seed(seed)   # the median comparison of MaAsLin3 uses random draws
  maaslin3::maaslin3(
    input_data = x, input_metadata = metadata, output = out_dir,
    fixed_effects = condition,
    normalization = "NONE", transform = "NONE",
    warn_prevalence = FALSE,
    plot_summary_plot = FALSE, plot_associations = FALSE,
    verbosity = "WARN"
  )
  res <- read.csv(file.path(out_dir, "all_results.tsv"), sep = "\t", header = TRUE)
  qcol <- intersect(c("qval_individual", "qval", "qval_joint"), colnames(res))[1]
  if (is.na(qcol)) stop("No q-value column in the MaAsLin3 output.", call. = FALSE)
  res$qval <- res[[qcol]]

  selected <- res[!is.na(res$qval) & res$qval < PARAMS$alpha, ]
  selected <- selected[order(selected$qval), ]
  write.csv(selected, file.path(out_dir, "significant_results.csv"), row.names = FALSE)
  selected$feature
}

# ---- LDA ---------------------------------------------------------------------
# Kruskal-Wallis test of each OTU (CLR values) against the status; OTUs with a
# raw p-value < alpha (no multiple testing correction) are entered in a linear
# discriminant analysis and ranked by the absolute value of their coefficient
# on the first discriminant. Selected: the PARAMS$lda_max_features best-ranked.
# The LDA is only fitted when at least two OTUs pass the Kruskal-Wallis step;
# otherwise no OTU is selected.
# Files: LDA_full_results.csv, LDA_results.csv
select_lda <- function(x, metadata, condition, out_dir, seed = NULL) {
  groups <- metadata[[condition]]
  p_values <- vapply(colnames(x), function(f) {
    stats::kruskal.test(split(x[[f]], groups))$p.value
  }, numeric(1))
  ranked_p <- names(sort(p_values))
  significant <- ranked_p[which(p_values[ranked_p] < PARAMS$alpha)]
  message(length(significant), " OTUs with a Kruskal-Wallis p-value < ", PARAMS$alpha)

  empty <- data.frame(OTU = character(0), LDA_score = numeric(0), Group_enriched = character(0))
  if (length(significant) <= 1) {
    write.csv(empty, file.path(out_dir, "LDA_results.csv"), row.names = FALSE)
    return(character(0))
  }

  df <- data.frame(y = as.factor(groups), x[, significant, drop = FALSE], check.names = FALSE)
  fit <- MASS::lda(y ~ ., data = df)
  scores <- abs(fit$scaling[, 1])
  names(scores) <- gsub("`", "", names(scores))
  lda_results <- data.frame(OTU = names(scores), LDA_score = unname(scores))
  lda_results <- lda_results[order(-lda_results$LDA_score), ]

  # Group with the highest mean CLR value for each OTU
  group_means <- do.call(cbind, lapply(split(x, groups), colMeans))
  lda_results$Group_enriched <- colnames(group_means)[apply(group_means[lda_results$OTU, , drop = FALSE], 1, which.max)]
  write.csv(lda_results, file.path(out_dir, "LDA_full_results.csv"), row.names = FALSE)

  selected <- head(lda_results, PARAMS$lda_max_features)
  write.csv(selected, file.path(out_dir, "LDA_results.csv"), row.names = FALSE)
  selected$OTU
}

# ---- Random baseline ----------------------------------------------------------
# PARAMS$random_fraction of the OTUs drawn at random (Figure 3).
# File: random_otus_5_percent.txt (CSV, column `x`)
select_random <- function(x, metadata, condition, out_dir, seed) {
  set.seed(seed)
  random_otu <- sample(colnames(x), round(ncol(x) * PARAMS$random_fraction), replace = FALSE)
  write.csv(random_otu, file.path(out_dir, "random_otus_5_percent.txt"), row.names = FALSE)
  random_otu
}

SELECTION_FUNCTIONS <- list(
  DESeq2   = select_deseq2,
  ANCOMBC2 = select_ancombc2,
  ALDEx2   = select_aldex2,
  MaAsLin3 = select_maaslin3,
  LDA      = select_lda,
  Random   = select_random
)

# Runs one method on an abundance file and a metadata file, as the original
# per-method scripts did: samples present in both files, samples without a
# value in `condition` excluded.
run_selection <- function(method, abundance_file, metadata_file, condition, out_dir, seed) {
  x <- read_table_rownames(abundance_file, "abundance table")
  metadata <- read_table_rownames(metadata_file, "metadata file")
  common <- intersect(rownames(x), rownames(metadata))
  common <- common[!is.na(metadata[common, condition])]
  x <- x[common, , drop = FALSE]
  metadata <- metadata[common, , drop = FALSE]
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  SELECTION_FUNCTIONS[[method]](x, metadata, condition, out_dir, seed)
}
