# =============================================================================
# 04_classification.R - Prediction of the activity status from each signature
# (article, sections 2.5 and 3.6).
#
# For each signature, a weighted logistic regression is trained on the CLR
# values of the training set and evaluated on the test set:
#   - consensus signatures: ROC curves with pROC's default orientation
#     (direction = "auto");
#   - signatures of each method on the full training set (and the majority vote,
#     for comparison): samples with a calprotectin value, ROC curves with the
#     orientation "Active" < "Remission" (direction = "<").
#
# Inputs : data_more/otu_data_preprocessed_{train,test}_CLR_Remission.csv,
#          data_more/metadata_{train,test}_with_new_labels.csv,
#          consensus_OTUs_Remission_calpro.json,
#          results_Remission_complete_train/Results_<method>/
# Outputs: tables/   auc_consensus.csv, auc_single_methods.csv
#          figures/  ROC_Curves (Figure 5), ROC_single_methods,
#                    VennDiagram_OTUs_methods (Figure 6) (.pdf, .eps)
# =============================================================================

source("config.R")
source("R/utils.R")
check_repository_root()
suppressPackageStartupMessages({
  library(ggplot2)
  library(pROC)
})

out_dir <- dir_create(PATHS$tables)
fig_dir <- dir_create(PATHS$figures)

# Labelled samples of the CLR matrices; labels and values are matched by sample id
load_set <- function(clr_path, metadata_path) {
  clr <- read_table_rownames(clr_path)
  meta <- read_table_rownames(metadata_path)
  ids <- rownames(clr)[rownames(clr) %in% rownames(meta)]
  ids <- ids[!is.na(meta[ids, PARAMS$label_column])]
  list(clr = clr[ids, , drop = FALSE], meta = meta[ids, , drop = FALSE])
}
train <- load_set(PATHS$clr_train, PATHS$metadata_train)
test <- load_set(PATHS$clr_test, PATHS$metadata_test)
clr_train <- train$clr
clr_test <- test$clr
meta_train <- train$meta
meta_test <- test$meta
y_train <- get_labels(meta_train)
y_test <- get_labels(meta_test)
message(sprintf("Training: %d samples, test: %d samples", length(y_train), length(y_test)))

consensus <- read_consensus()
single_method <- lapply(setNames(PARAMS$methods, PARAMS$methods), read_selected, run = FULL_TRAIN_RUN)
single_method <- lapply(single_method, unique)

# Weighted logistic regression on the training samples `train`, predicted
# probability of "Remission" for the test samples `test`. The class weights
# n / (K * n_c) differ from 1 / n_c or (n_Remission / n_Active, 1) only by a
# constant factor, which leaves the fitted model unchanged.
predict_signature <- function(features, train, test) {
  df <- data.frame(.y = y_train[train], clr_train[train, features, drop = FALSE], check.names = FALSE)
  w <- class_weights(y_train[train])
  fit <- suppressWarnings(glm(.y ~ ., data = df, family = binomial, weights = w))
  as.numeric(predict(fit, newdata = clr_test[test, features, drop = FALSE], type = "response"))
}

# ---- 1. Consensus signatures (Figure 5) ---------------------------------------------

all_train <- rep(TRUE, nrow(clr_train))
all_test <- rep(TRUE, nrow(clr_test))
consensus_rocs <- list()
for (nm in names(consensus)) {
  if (length(consensus[[nm]]) == 0) {
    message(sprintf("%s: empty signature, not evaluated", nm))
    next
  }
  prob <- predict_signature(consensus[[nm]], all_train, all_test)
  consensus_rocs[[nm]] <- roc(y_test, prob, quiet = TRUE)
}
auc_consensus <- data.frame(
  signature = names(consensus_rocs),
  n_features = lengths(consensus[names(consensus_rocs)]),
  auc = sapply(consensus_rocs, function(r) as.numeric(auc(r))),
  roc_direction = sapply(consensus_rocs, function(r) r$direction),
  row.names = NULL
)
write.csv(auc_consensus, file.path(out_dir, "auc_consensus.csv"), row.names = FALSE)
print(auc_consensus, digits = 3)

names(consensus_rocs) <- gsub("_", " ", names(consensus_rocs))
if (length(consensus_rocs) > 0) {
  save_plot(plot_roc_curves(consensus_rocs), file.path(fig_dir, "ROC_Curves"), width = 10, height = 7)
}

# ---- 2. Single-method signatures on the full training set ------------------------------

calpro <- PARAMS$calprotectin_column
train_calpro <- !is.na(meta_train[rownames(clr_train), calpro])
test_calpro <- !is.na(meta_test[rownames(clr_test), calpro])

compared <- c(single_method[lengths(single_method) > 0], consensus[PARAMS$signature_of_interest])
single_rocs <- lapply(compared, function(features) {
  prob <- predict_signature(features, train_calpro, test_calpro)
  y <- droplevels(y_test[test_calpro])
  roc(y, prob, levels = levels(y), direction = "<", quiet = TRUE)
})
auc_single <- data.frame(signature = names(single_rocs),
                         n_features = lengths(compared),
                         auc = sapply(single_rocs, function(r) as.numeric(auc(r))),
                         row.names = NULL)
write.csv(auc_single, file.path(out_dir, "auc_single_methods.csv"), row.names = FALSE)
print(auc_single, digits = 3)

names(single_rocs) <- gsub("_", " ", names(single_rocs))
save_plot(plot_roc_curves(single_rocs, legend_title = "Signature"),
          file.path(fig_dir, "ROC_single_methods"), width = 10, height = 7)

# ---- 3. Overlap between single-method and consensus signatures (Figure 6) --------------

venn_sets <- c(single_method[PARAMS$venn_methods], consensus[PARAMS$signature_of_interest])
venn_sets <- venn_sets[lengths(venn_sets) > 0]
if (length(venn_sets) >= 2) {
  fig6 <- ggVennDiagram::ggVennDiagram(venn_sets, label = "count", label_alpha = 1,
                                       set_color = c("#4A6FA5", "#C1666B", "#D4B483", "#8B7BA8")[seq_along(venn_sets)],
                                       set_size = 7, edge_size = 1.5, label_size = 8) +
    scale_fill_gradient(low = "#FAFAFA", high = "#FAFAFA") +
    scale_x_continuous(expand = expansion(mult = 0.2)) +
    theme(legend.position = "none")
  save_plot(fig6, file.path(fig_dir, "VennDiagram_OTUs_methods"), width = 8, height = 6)
}

write_session_info("04_classification")
