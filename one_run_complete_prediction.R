# =================================================================
#  Comparaison des signatures DAA (LDA / ANCOM-BC2 / DESeq2)
#  Regression logistique entrainee sur le train, evaluee sur le test
# =================================================================
 
library(pROC)
library(ggplot2)
 
# ---- 1. Signatures ----------------------------------------------
signatures <- list(
  LDA      = read.csv('results_Remission_complete_train/Results_LDA/LDA_results.csv')$OTU,
  ANCOMBC2 = read.csv('results_Remission_complete_train/Results_ANCOMBC/ancombc2_results_significant.csv')$taxon,
  DESeq2   = read.csv('results_Remission_complete_train/Results_DESeq2/significant_genes.csv')$gene
)
 
# read.csv applique make.names() aux noms de COLONNES de la matrice d'OTUs,
# mais pas aux noms stockes en VALEURS dans les fichiers de signature.
# Sans cette ligne, "Bacteroides;s__X" ne matchera jamais "Bacteroides.s__X".
signatures <- lapply(signatures, function(s) make.names(as.character(s)))
# signatures 


Majority_Vote = c("OTU_369", "OTU_46", "OTU_377", "OTU_18", "OTU_215", "OTU_196", "OTU_49")

signatures$Majority_Vote = Majority_Vote

#remove sets$/Results_ALDEx2
#signatures$`/Results_ALDEx2` <- NULL

signatures

#changer nom des sets from /Results_DESeq2 to DESeq2, /Results_ANCOMBC to ANCOMBC, /Results_LDA to LDA, /Results_Maaslin3 to MAASLIN3
#names(signatures) <- c("LDA", "ANCOM-BC2", "DESeq2", "Majority_Vote")

library(ggVennDiagram)
library(ggplot2)

cols <- c("#4A6FA5", "#C1666B", "#D4B483", "#8B7BA8")

p <-ggVennDiagram(signatures, label = "count", label_alpha = 1,
              set_color = cols, set_size = 7, edge_size = 1.5,  label_size = 8) +
  scale_fill_gradient(low = "#FAFAFA", high = "#FAFAFA") +
  scale_x_continuous(expand = expansion(mult = 0.2)) +
  theme(legend.position = "none")

print(p)

ggsave("VennDiagram_OTUs_methods.eps", plot = p,
       width = 8, height = 6,
       device = cairo_ps, fallback_resolution = 600)




# ---- 2. Donnees --------------------------------------------------
metadata_train <- read.csv('data_more/metadata_train_with_new_labels.csv', row.names = 1)
metadata_test  <- read.csv('data_more/metadata_test_with_new_labels.csv',  row.names = 1)
metadata_train <- metadata_train[!is.na(metadata_train$Fecal_calprotectin), ]
metadata_test  <- metadata_test[!is.na(metadata_test$Fecal_calprotectin), ]
 
train_data <- read.csv('data_more/otu_data_preprocessed_train_CLR_Remission.csv', row.names = 1)
test_data  <- read.csv('data_more/otu_data_preprocessed_test_CLR_Remission.csv',  row.names = 1)
train_data <- train_data[rownames(metadata_train), , drop = FALSE]
test_data  <- test_data[rownames(metadata_test), colnames(train_data), drop = FALSE]
 
y_train <- droplevels(factor(metadata_train$Categorie_3GROUPES))
y_test  <- droplevels(factor(metadata_test$Categorie_3GROUPES))
stopifnot(nlevels(y_train) == 2, identical(levels(y_train), levels(y_test)))
cat("Niveaux :", paste(levels(y_train), collapse = " -> "),
    "  (le 2e est traite comme la classe positive)\n")
 
 
# ---- 3. Diagnostic AVANT de tracer quoi que ce soit ---------------
cat(sprintf("n_train = %d   n_test = %d\n", nrow(train_data), nrow(test_data)))
for (nm in names(signatures)) {
  k <- sum(colnames(train_data) %in% signatures[[nm]])
  cat(sprintf("%-9s : %3d taxons dans la signature | %3d retrouves | p/n = %.2f\n",
              nm, length(signatures[[nm]]), k, k / nrow(train_data)))
}
 
 
# ---- 4. Ajustement + prediction ----------------------------------
fit_signature <- function(feats) {
  feats <- intersect(feats, colnames(train_data))
  if (!length(feats)) stop("aucun taxon de la signature retrouve dans la matrice")
  df_tr <- data.frame(.y = y_train, train_data[, feats, drop = FALSE])
  weights <- ifelse(metadata$Categorie_3GROUPES == "Active",
                     1 / table(metadata$Categorie_3GROUPES)[["Active"]],
                     1 / table(metadata$Categorie_3GROUPES)[["Remission"]])
  m <- glm(.y ~ ., data = df_tr, family = binomial, weights = weights)
  # separation complete = probabilites saturees a 0/1 = ROC en gros escaliers
  sep <- any(fitted(m) < 1e-8 | fitted(m) > 1 - 1e-8)
  p <- as.numeric(predict(m, newdata = test_data[, feats, drop = FALSE], type = "response"))
  list(model = m, pred = p, k = length(feats), separation = sep)
}
 
fits <- lapply(signatures, fit_signature)

 
# direction et levels FIXES : sinon pROC choisit l'orientation qui maximise
# l'AUC, ce qui la biaise vers le haut sur un petit jeu de test.
rocs <- lapply(fits, function(f)
  roc(y_test, f$pred, levels = levels(y_test), direction = "<", quiet = TRUE))
 
for (nm in names(rocs)) {
  cat(sprintf("%-9s : AUC = %.3f | %2d taxons | %2d predictions distinctes/%d | separation : %s\n",
              nm, as.numeric(auc(rocs[[nm]])), fits[[nm]]$k,
              length(unique(signif(fits[[nm]]$pred, 10))), length(fits[[nm]]$pred),
              ifelse(fits[[nm]]$separation, "OUI", "non")))
}
 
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

plot_roc_style(rocs, titre = "", legende = "Tools")

