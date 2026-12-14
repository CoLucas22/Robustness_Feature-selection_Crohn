otu_abundance_file <- "./data_more/otu_data_preprocessed_train_CLR_Remission.csv"
otu_consensus_file <- "./consensus_OTUs_Remission_calpro.json"
metadata_file <- "./data_more/metadata_train_with_new_labels.csv"
test_file <- "./data_more/"
library(ggplot2)
library(jsonlite)
consensus_results <- fromJSON(otu_consensus_file)
OTU_majority<- consensus_results$Majority_Vote
OTU_majority_weighted <- consensus_results$Weighted_Majority_Vote
OTU_selected_average <- consensus_results$Average_Selection_Frequency

data_df <- read.csv(otu_abundance_file, row.names = 1)
metadata <- read.csv(metadata_file, row.names = 1)

data_df <- data_df[rownames(metadata), ]



data_df_majority<- data_df[, OTU_majority]
data_df_majority_weighted <- data.frame(data_df[, OTU_majority_weighted])
data_df_selected_average <- data.frame(data_df[, OTU_selected_average])

check_balance <- table(metadata$Categorie_3GROUPES)
print(check_balance)
data_df_selected_average

weights <- ifelse(metadata$Categorie_3GROUPES == "Active",
                  293/105,
                  1)

#logistic regression on selected OTUs
metadata$Categorie_3GROUPES <- as.factor(metadata$Categorie_3GROUPES)
model_majority <- glm(metadata$Categorie_3GROUPES ~ ., data = data_df_majority, family = binomial, weights = weights)
model_majority_weighted <- glm(metadata$Categorie_3GROUPES ~ ., data = data_df_majority_weighted, family = binomial, weights = weights)
model_selected_average <- glm(metadata$Categorie_3GROUPES ~ ., data = data_df_selected_average, family = binomial , weights = weights)


data_test <- read.csv("./data_more/otu_data_preprocessed_test_CLR_Remission.csv", row.names = 1)
metadata_test <- read.csv("./data_more/metadata_test_with_new_labels.csv", row.names = 1)

data_test <- data_test[,colnames(data_df) ]



#auc calculation
library(pROC)
roc_majority <- roc(metadata_test$Categorie_3GROUPES, predict(model_majority, newdata = data_test[, OTU_majority], type = "response"))
roc_majority_weighted <- roc(metadata_test$Categorie_3GROUPES, predict(model_majority_weighted, newdata = data_test[, OTU_majority_weighted], type = "response"))
data_predict_selected_average <- data.frame(data_test[, OTU_selected_average])
colnames(data_predict_selected_average) <- colnames(data_df_selected_average)
roc_selected_average <- roc(metadata_test$Categorie_3GROUPES, predict(model_selected_average, newdata = data_predict_selected_average, type = "response"))

thr_majority <- coords(roc_majority, "best", ret="threshold")
thr_majority_weighted <- coords(roc_majority_weighted, "best", ret="threshold")
thr_selected_average <- coords(roc_selected_average, "best", ret="threshold")


cat("AUC Majority Vote:", auc(roc_majority), "\n")
cat("AUC Weighted Majority Vote:", auc(roc_majority_weighted), "\n")
cat("AUC Average Selection Frequency:", auc(roc_selected_average), "\n")


roc_list <- list(
  "Majority Vote" = roc_majority,
  "Weighted Majority Vote" = roc_majority_weighted,
  "Average Selection Frequency" = roc_selected_average
)
auc_df <- data.frame(
  Method = names(roc_list),
  AUC = sapply(roc_list, auc)
)
colors <- c(
  "Majority Vote" = "blue",
  "Weighted Majority Vote" = "red",
  "Average Selection Frequency" = "green"
)
plot_roc_style <- function(rocs,
                           couleurs = c("blue", "red", "green3", "darkorange", "purple"),
                           titre    = NULL,
                           legende  = "Method",
                           x_annot  = 0.55,
                           y_annot  = NULL,
                           digits   = 3,
                           axe_specificite = FALSE) {
 
  stopifnot(!is.null(names(rocs)), length(couleurs) >= length(rocs))
  couleurs <- setNames(couleurs[seq_along(rocs)], names(rocs))
 
  # Un data.frame construit courbe par courbe : aucune hypothese sur le fait
  # que les 3 ROC aient le meme nombre de seuils.
  roc_data <- do.call(rbind, lapply(names(rocs), function(nm) {
    r <- rocs[[nm]]
    d <- data.frame(fpr    = 1 - r$specificities,
                    tpr    = r$sensitivities,
                    method = nm)
    d[order(d$fpr, d$tpr), ]
  }))
  roc_data$method <- factor(roc_data$method, levels = names(rocs))
 
  aucs <- vapply(rocs, function(r) as.numeric(pROC::auc(r)), numeric(1))
  if (is.null(y_annot)) y_annot <- 0.30 - 0.06 * (seq_along(rocs) - 1)
 
  annot <- data.frame(
    method = factor(names(rocs), levels = names(rocs)),
    label  = sprintf("%s (AUC = %s)", names(rocs),
                     formatC(aucs, format = "f", digits = digits)),
    x = x_annot,
    y = y_annot
  )
 
  p <- ggplot(roc_data, aes(x = fpr, y = tpr, colour = method)) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "grey70") +
    geom_step(direction = "hv", linewidth = 0.6) +
    geom_text(data = annot,
              aes(x = x, y = y, label = label, colour = method),
              inherit.aes = FALSE, hjust = 0.5,
              fontface = "bold", size = 3.5, show.legend = FALSE) +
    scale_colour_manual(values = couleurs, name = legende) +
    scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.25)) +
    labs(title = titre, y = "True Positive Rate") +
    coord_equal() +
    theme_minimal(base_size = 12) +
    theme(panel.grid.minor = element_blank(),
          legend.key       = element_blank(),
          plot.title       = element_text(size = 12))
 
  if (axe_specificite) {
    # Reproduit exactement l'aspect de la figure existante (axe inverse),
    # mais avec le libelle correct : ces graduations sont de la SPECIFICITE.
    p + scale_x_reverse(limits = c(1, 0), breaks = seq(0, 1, 0.25)) +
        labs(x = "Specificity")
  } else {
    p + scale_x_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.25)) +
        labs(x = "False Positive Rate")
  }
}

p <- plot_roc_style(rocs = roc_list, 
               couleurs = c("blue", "red", "green3"), 
               #titre = "ROC curves for DAA signatures", 
               legende = "Signature",
               x_annot = 0.55,
               y_annot = c(0.30, 0.24, 0.18),
               digits = 3,
               axe_specificite = FALSE)

ggsave(
  "ROC_Curves.eps",
  plot = p,
  width = 10,
  height = 7,
  dpi = 300
)




#confusion matrix
library(caret)


pred_majority <- ifelse(predict(model_majority, newdata = data_test[, OTU_majority], type = "response") > thr_majority$threshold, "Remission", "Active")
pred_majority_weighted <- ifelse(predict(model_majority_weighted, newdata = data_test[, OTU_majority_weighted], type = "response") > thr_majority_weighted$threshold, "Remission", "Active")
pred_selected_average <- ifelse(predict(model_selected_average, newdata = data_predict_selected_average, type = "response") > thr_selected_average$threshold, "Remission", "Active")


confusion_majority <- confusionMatrix(as.factor(pred_majority), as.factor(metadata_test$Categorie_3GROUPES))
confusion_majority_weighted <- confusionMatrix(as.factor(pred_majority_weighted), as.factor(metadata_test$Categorie_3GROUPES))
confusion_selected_average <- confusionMatrix(as.factor(pred_selected_average), as.factor(metadata_test$Categorie_3GROUPES))

cat("Confusion Matrix Majority Vote:\n")
print(confusion_majority)
cat("Confusion Matrix Weighted Majority Vote:\n")
print(confusion_majority_weighted)
cat("Confusion Matrix Average Selection Frequency:\n")
print(confusion_selected_average)


#plot les 3 confusion matrices
library(ggplot2)
library(reshape2)
plot_confusion_matrices <- function(confusion_matrices, titles) {
    par(mfrow=c(1,3))
    for (i in 1:length(confusion_matrices)) {
        cm <- confusion_matrices[[i]]$table
        cm_melt <- melt(cm)
        ggplot(data = cm_melt, aes(x = Reference, y = Prediction)) +
            geom_tile(aes(fill = value), color = "white") +
            scale_fill_gradient(low = "white", high = "blue") +
            geom_text(aes(label = value), vjust = 1) +
            ggtitle(titles[i]) +
            theme_minimal()
        ggsave(paste0("confusion_matrix_", titles[i], ".png"))

    }
}
plot_confusion_matrices(
    list(confusion_majority, confusion_majority_weighted, confusion_selected_average),
    c("Majority Vote", "Weighted Majority Vote", "Average Selection Frequency")
)

# On complete train results


results_complete_train_DESeq2 <- read.csv("./results_Remission_complete_train/Results_DESeq2/significant_genes.csv")
results_complete_train_ANCOMBC <- read.csv("./results_Remission_complete_train/Results_ANCOMBC/ancombc2_results_significant.csv")
results_complete_train_LDA <- read.csv("./results_Remission_complete_train/Results_LDA/LDA_results.csv")
results_complete_train_MAASLIN3 <- read.csv("./results_Remission_complete_train/Results_Maaslin3/significant_results.csv")
results_complete_train_ALDEX2 <- read.csv("./results_Remission_complete_train/Results_ALDEx2/ALDEx2_significant_OTUs.tsv", sep = "\t", row.names = 1)

aggregated_results_complete_train <- data.frame(
    OTU = rownames_list,
    DESeq2 = ifelse(rownames_list %in% results_complete_train_DESeq2$gene, 1, 0),
    ANCOMBC = ifelse(rownames_list %in% results_complete_train_ANCOMBC$taxon, 1, 0),
    LDA = ifelse(rownames_list %in% results_complete_train_LDA$OTU, 1, 0),
    MAASLIN3 = ifelse(rownames_list %in% results_complete_train_MAASLIN3$feature, 1, 0),
    ALDEx2 = ifelse(rownames_list %in% rownames(results_complete_train_ALDEX2), 1, 0))

OTU_majority_complete_train <- aggregated_results_complete_train$OTU[rowSums(aggregated_results_complete_train[,-1]) >= 3]

model_majority_complete_train <- glm(metadata$Categorie_3GROUPES ~ ., data = data_df[, OTU_majority_complete_train], family = binomial)

roc_majority_complete_train <- roc(metadata_test$Categorie_3GROUPES, predict(model_majority_complete_train, newdata = data_test[, OTU_majority_complete_train], type = "response"))

thr_majority_complete_train <- coords(roc_majority_complete_train, "best", ret="threshold")

cat("AUC Majority Vote Complete Train:", auc(roc_majority_complete_train), "\n")

pred_majority_complete_train <- ifelse(predict(model_majority_complete_train, newdata = data_test[, OTU_majority_complete_train], type = "response") > thr_majority_complete_train, "Remission", "Active")

confusion_majority_complete_train <- confusionMatrix(as.factor(pred_majority_complete_train), as.factor(metadata_test$Categorie_3GROUPES))
cat("Confusion Matrix Majority Vote Complete Train:\n")
print(confusion_majority_complete_train)