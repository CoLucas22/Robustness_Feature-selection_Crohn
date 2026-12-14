# =============================================================================
# R/selection_methods.R - The five feature selection methods compared in the
# article, plus the random selection baseline.
#
# Every function takes
#   x        samples x OTUs data frame (counts or CLR values, see METHOD_INPUT)
#   y        factor of labels (levels PARAMS$label_levels), in the row order of x
#   out_dir  existing output directory
#   seed     seed of the stochastic steps
# writes `all_results.csv` and `selected_features.csv` (column `feature`) in
# out_dir, and returns the selected OTUs.
# =============================================================================

# Input matrix used by each method.
METHOD_INPUT <- c(DESeq2 = "counts", ANCOMBC2 = "counts", ALDEx2 = "counts",
                  MaAsLin3 = "clr", LDA = "clr", Random = "clr")

write_selection <- function(selected, out_dir) {
  write.csv(selected, file.path(out_dir, "selected_features.csv"), row.names = FALSE)
  as.character(selected$feature)
}

round_counts <- function(x) {
  if (!all(x == round(x))) x <- round(x)
  x
}

# ---- DESeq2 ------------------------------------------------------------------
# Negative binomial model, "poscounts" size factors, Wald test, BH correction.
# Selected: padj < alpha and |log2 fold change| > PARAMS$deseq2_min_abs_lfc.
select_deseq2 <- function(x, y, out_dir, seed = NULL) {
  counts <- round_counts(x)
  col_data <- data.frame(condition = y, row.names = rownames(counts))
  dds <- DESeq2::DESeqDataSetFromMatrix(countData = t(as.matrix(counts)),
                                        colData = col_data, design = ~ condition)
  dds <- dds[rowSums(DESeq2::counts(dds)) >= PARAMS$deseq2_min_count, ]
  dds <- DESeq2::estimateSizeFactors(dds, type = "poscounts")
  dds <- DESeq2::estimateDispersions(dds)
  dds <- DESeq2::nbinomWaldTest(dds)
  res <- DESeq2::results(dds, contrast = c("condition", levels(y)[1], levels(y)[2]))
  res <- as.data.frame(res[order(res$padj), ])
  res <- cbind(feature = rownames(res), res)
  write.csv(res, file.path(out_dir, "all_results.csv"), row.names = FALSE)

  selected <- res[!is.na(res$padj) & res$padj < PARAMS$alpha &
                    abs(res$log2FoldChange) > PARAMS$deseq2_min_abs_lfc, ]
  write_selection(selected[, c("feature", "log2FoldChange", "padj")], out_dir)
}

# ---- ANCOM-BC2 ---------------------------------------------------------------
# Fixed effect: activity status (no random effect). BH correction, structural
# zero detection, conservative variance (neg_lb). Selected: q < alpha and passed
# the sensitivity analysis to pseudo-counts.
select_ancombc2 <- function(x, y, out_dir, seed) {
  set.seed(seed)
  meta <- data.frame(condition = y, row.names = rownames(x))
  fit <- ANCOMBC::ancombc2(
    data = x, taxa_are_rows = FALSE, meta_data = meta,
    fix_formula = "condition", p_adj_method = "BH",
    prv_cut = 0, lib_cut = 0,
    struc_zero = TRUE, group = "condition", neg_lb = TRUE,
    global = FALSE, pairwise = FALSE, dunnet = FALSE, trend = FALSE,
    alpha = PARAMS$alpha, n_cl = PARAMS$n_cores, verbose = TRUE
  )
  res <- fit$res
  write.csv(res, file.path(out_dir, "all_results.csv"), row.names = FALSE)

  term <- paste0("condition", levels(y)[2])
  cols <- setNames(paste0(c("diff_", "q_", "lfc_", "passed_ss_"), term),
                   c("diff", "q", "lfc", "passed_ss"))
  if (!all(cols %in% colnames(res))) {
    stop("ANCOM-BC2 output lacks the expected columns: ",
         paste(setdiff(cols, colnames(res)), collapse = ", "), call. = FALSE)
  }
  keep <- res[[cols["diff"]]] & res[[cols["q"]]] < PARAMS$alpha & res[[cols["passed_ss"]]]
  keep[is.na(keep)] <- FALSE
  selected <- data.frame(feature = res$taxon[keep],
                         lfc = res[[cols["lfc"]]][keep],
                         q = res[[cols["q"]]][keep])
  write_selection(selected[order(-abs(selected$lfc)), ], out_dir)
}

# ---- ALDEx2 ------------------------------------------------------------------
# 128 Monte Carlo Dirichlet instances, CLR with all features as denominator,
# Welch's t test with BH correction. Selected: expected BH-adjusted p < alpha.
select_aldex2 <- function(x, y, out_dir, seed) {
  set.seed(seed)
  counts <- round_counts(x)
  x_clr <- ALDEx2::aldex.clr(as.data.frame(t(counts)), conds = as.character(y),
                             mc.samples = PARAMS$aldex2_mc_samples, denom = "all")
  res <- cbind(ALDEx2::aldex.ttest(x_clr, paired.test = FALSE),
               ALDEx2::aldex.effect(x_clr))
  res <- cbind(feature = rownames(res), res)
  res <- res[order(res$we.eBH), ]
  write.csv(res, file.path(out_dir, "all_results.csv"), row.names = FALSE)

  selected <- res[!is.na(res$we.eBH) & res$we.eBH < PARAMS$alpha, ]
  write_selection(selected[, c("feature", "effect", "we.eBH")], out_dir)
}

# ---- MaAsLin3 ----------------------------------------------------------------
# Run on the CLR values, with MaAsLin3's normalization and transform disabled.
# Fixed effect: activity status only. Selected: q (individual) < alpha in the
# abundance or the prevalence model. selected_features.csv has one row per
# significant association, so an OTU significant in both models appears twice.
# TODO(author): the article states that continuous and categorical covariates
# were included in the MaAsLin3 models, but the code only has the activity
# status as fixed effect. Add the covariates here or update the text.
select_maaslin3 <- function(x, y, out_dir, seed) {
  set.seed(seed)   # the median comparison of MaAsLin3 uses random draws
  meta <- data.frame(condition = y, row.names = rownames(x))
  maaslin3::maaslin3(
    input_data = x, input_metadata = meta, output = out_dir,
    fixed_effects = "condition",
    normalization = "NONE", transform = "NONE",
    warn_prevalence = FALSE,
    plot_summary_plot = FALSE, plot_associations = FALSE,
    verbosity = "WARN"
  )
  res <- read.csv(file.path(out_dir, "all_results.tsv"), sep = "\t", header = TRUE)
  qcol <- intersect(c("qval_individual", "qval", "qval_joint"), colnames(res))[1]
  if (is.na(qcol)) stop("No q-value column in the MaAsLin3 output.", call. = FALSE)
  res$q_used <- res[[qcol]]
  write.csv(res, file.path(out_dir, "all_results.csv"), row.names = FALSE)

  significant <- res[!is.na(res$q_used) & res$q_used < PARAMS$alpha, ]
  significant <- significant[order(significant$q_used), ]
  write_selection(significant[, c("feature", "model", "coef", "q_used")], out_dir)
}

# ---- LDA ---------------------------------------------------------------------
# Kruskal-Wallis test of each OTU (CLR values) against the status; OTUs with a
# raw p-value < alpha (no multiple testing correction) are entered in a linear
# discriminant analysis and ranked by the absolute value of their coefficient
# on the first discriminant. Selected: the PARAMS$lda_max_features best-ranked.
# The LDA is only fitted when at least two OTUs pass the Kruskal-Wallis step;
# otherwise no OTU is selected.
select_lda <- function(x, y, out_dir, seed = NULL) {
  p_values <- vapply(colnames(x), function(f) {
    stats::kruskal.test(split(x[[f]], y))$p.value
  }, numeric(1))
  kw <- data.frame(feature = colnames(x), kw_pvalue = p_values)
  kw <- kw[order(kw$kw_pvalue), ]
  significant <- kw$feature[which(kw$kw_pvalue < PARAMS$alpha)]

  # Group with the highest mean CLR value for each OTU
  group_means <- do.call(cbind, lapply(split(x, y), colMeans))
  kw$group_enriched <- colnames(group_means)[apply(group_means[kw$feature, , drop = FALSE], 1, which.max)]

  kw$lda_score <- NA_real_
  if (length(significant) > 1) {
    df <- data.frame(y = y, x[, significant, drop = FALSE], check.names = FALSE)
    fit <- MASS::lda(y ~ ., data = df)
    scores <- abs(fit$scaling[, 1])
    names(scores) <- gsub("`", "", names(scores))
    kw$lda_score[match(names(scores), kw$feature)] <- scores
  }
  write.csv(kw, file.path(out_dir, "all_results.csv"), row.names = FALSE)

  ranked <- kw[!is.na(kw$lda_score), ]
  ranked <- ranked[order(-ranked$lda_score), ]
  selected <- head(ranked, PARAMS$lda_max_features)
  write_selection(selected[, c("feature", "lda_score", "kw_pvalue", "group_enriched")], out_dir)
}

# ---- Random baseline ----------------------------------------------------------
# PARAMS$random_fraction of the OTUs drawn at random (Figure 3).
select_random <- function(x, y, out_dir, seed) {
  set.seed(seed)
  features <- sample(colnames(x), round(ncol(x) * PARAMS$random_fraction), replace = FALSE)
  write.csv(data.frame(feature = colnames(x)), file.path(out_dir, "all_results.csv"), row.names = FALSE)
  write_selection(data.frame(feature = features), out_dir)
}

SELECTION_FUNCTIONS <- list(
  DESeq2   = select_deseq2,
  ANCOMBC2 = select_ancombc2,
  ALDEx2   = select_aldex2,
  MaAsLin3 = select_maaslin3,
  LDA      = select_lda,
  Random   = select_random
)
