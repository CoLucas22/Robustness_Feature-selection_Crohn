# ============================================================================
# Analyse ANCOMBC2 pour données d'abondance OTU
# ============================================================================

# Installation des packages (si nécessaire)
# if (!require("BiocManager", quietly = TRUE))
#     install.packages("BiocManager")
# BiocManager::install("ANCOMBC")

library(ANCOMBC)
#library(phyloseq)
library(tidyverse)

# ============================================================================
# 1. CHARGEMENT DES DONNÉES
# ============================================================================

args = commandArgs(trailingOnly=TRUE)


# test if there is at least one argument: if not, return an error
if (length(args)==0) {
  stop("At least one argument must be supplied (input file).n", call.=FALSE)
} else {
    otu_file <- args[1]
    metadata_file <- args[2]
    condition_column <- args[3]
    out_folder <- args[4]

    if(!dir.exists(out_folder)){
        dir.create(out_folder)
    }
}

# otu_file = "./data/subsampled_data_run_1/otu_data_reduced.csv"
# metadata_file = "./data/metadata_preprocessed.csv"
# condition_column = "Categorie_3GROUPES"
# out_folder = "./results/subsampled_data_run_1/Results_ANCOMBC"
otu_table <- read.csv(otu_file, row.names = 1, header = TRUE)
metadata <- read.csv(metadata_file, row.names = 1, header = TRUE)
#match rows
common <- intersect(rownames(otu_table), rownames(metadata))

metadata <- metadata[common, , drop = FALSE]
otu_table <- otu_table[common, , drop = FALSE]

metadata[[condition_column]] <- as.factor(metadata[[condition_column]])
ancombc2_output <- ancombc2(
  # Données d'entrée
  data = otu_table,      # Table d'abondance
  meta_data = metadata,            # Métadonnées
  taxa_are_rows = FALSE,        # OTUs en colonnes
  
  # Formule pour les effets fixes
  fix_formula = condition_column,       
  
  # Ajustement pour tests multiples
  p_adj_method = "BH",      #ou bonferroni 
  
  # Paramètres de prévalence et abondance
  prv_cut = 0,                 # Prévalence minimale (10%)
  lib_cut = 0,                 # Profondeur de séquençage minimale
  
  # Détection des zéros structurels
  struc_zero = TRUE,              # Détecter les zéros biologiques vs techniques
  group = condition_column,               # Variable de groupe pour zéros structurels
  neg_lb = TRUE,                  # Utiliser la borne inférieure conservative
  
  # Options de tests statistiques
  global = FALSE,                  # Test global (pour variables >2 niveaux)
  pairwise = FALSE,               # Comparaisons par paires (mettre TRUE si besoin)
  dunnet = FALSE,                 # Test de Dunnett (comparaison à un contrôle)
  trend = FALSE,                  # Test de tendance (pour variables ordinales)
  
  # Contrôle du taux de fausses découvertes
  alpha = 0.05,                   # Seuil de significativité
  
  # Calcul parallèle
  n_cl = 6,                       # Nombre de cœurs (augmenter pour données volumineuses)
  
  # Affichage
  verbose = TRUE
)

#cat("\n✓ Analyse ANCOMBC2 terminée!\n\n")

# ============================================================================
# 5. EXTRACTION DES RÉSULTATS
# ============================================================================

# Résultats principaux
res_diff <- ancombc2_output$res

# Résultats d'analyse de sensibilité
res_sens <- ancombc2_output$res_sens

# Zéros structurels détectés
zero_ind <- ancombc2_output$zero_ind

# Afficher un aperçu
# cat("=== APERÇU DES RÉSULTATS ===\n")
# print(head(res_diff))

# ============================================================================
# 6. FILTRER LES TAXONS SIGNIFICATIFS
# ============================================================================

alpha <- 0.05  # Seuil de significativité

# IMPORTANT : Adapter les noms de colonnes selon votre variable
# Format général : diff_[variable], q_[variable], lfc_[variable], passed_ss_[variable]
# Exemple : si votre variable est "treatment", utilisez diff_treatment, q_treatment, etc.

# Extraire les noms de colonnes disponibles
# cat("\n=== COLONNES DISPONIBLES ===\n")
# print(colnames(res_diff))


# Exemple pour une variable "condition" :
# Adapter le nom de la variable selon votre formule
diff_col <- paste0("diff_", condition_column, levels(metadata[[condition_column]])[2])
q_col <- paste0("q_", condition_column, levels(metadata[[condition_column]])[2])
lfc_col <- paste0("lfc_", condition_column, levels(metadata[[condition_column]])[2])
passed_ss_col <- paste0("passed_ss_", condition_column, levels(metadata[[condition_column]])[2])

# diff_col
# q_col
# lfc_col
# passed_ss_col

write.csv(res_diff, paste0(out_folder, "/ancombc2_results_full.csv"), row.names = FALSE)

# Vérifier que les colonnes existent
print("\n=== VÉRIFICATION DES COLONNES ATTENDUES ===\n")
print(colnames(res_diff))

if(!all(c(diff_col, q_col, lfc_col, passed_ss_col) %in% colnames(res_diff))) {
  print("\nATTENTION : Colonnes attendues non trouvées.\n")
  print("Vérifiez le nom de votre variable dans fix_formula.\n")
  print(paste0("Colonnes recherchées :", diff_col, q_col, lfc_col, passed_ss_col, "\n"))
} else {
  # Filtrer les taxons significatifs
  sig_taxa <- res_diff %>%
    filter(
      !!sym(diff_col) == TRUE,          # Différentiel détecté
      !!sym(q_col) < alpha,              # q-value < seuil
      !!sym(passed_ss_col) == TRUE       # Passe le test de sensibilité
    )
  
#   cat("\n=== RÉSULTATS SIGNIFICATIFS ===\n")
#   cat("Nombre total de taxons testés:", nrow(res_diff), "\n")
#   cat("Nombre de taxons significatifs:", nrow(sig_taxa), "\n")
  
  if(nrow(sig_taxa) > 0) {
    # Trier par valeur absolue du log-fold change
    sig_taxa_sorted <- sig_taxa %>%
      arrange(desc(abs(!!sym(lfc_col))))
    
    # cat("\nTop 10 taxons les plus différentiellement abondants:\n")
    # print(head(sig_taxa_sorted[, c("taxon", lfc_col, q_col)], 10))
  } else {
    sig_taxa_sorted <- data.frame(matrix(ncol = ncol(res_diff), nrow = 0))
    colnames(sig_taxa_sorted) <- colnames(res_diff)
  }
  # cat("\nAucun taxon significatif détecté.\n")
  
  
}

# ============================================================================
# 7. VISUALISATION
# ============================================================================

if(exists("sig_taxa")) {
  
  # Préparer les données pour visualisation
  plot_data <- res_diff %>%
    mutate(
      significant = !!sym(diff_col) & !!sym(q_col) < alpha & !!sym(passed_ss_col),
      direction = case_when(
        !significant ~ "Non-significatif",
        !!sym(lfc_col) > 0 ~ "Enrichi",
        !!sym(lfc_col) < 0 ~ "Appauvri"
      )
    )
  
  # Volcano plot
  p_volcano <- ggplot(plot_data, aes(x = !!sym(lfc_col), y = -log10(!!sym(q_col)))) +
    geom_point(aes(color = direction), alpha = 0.6, size = 2.5) +
    scale_color_manual(
      values = c("Enrichi" = "#E41A1C", 
                 "Appauvri" = "#377EB8", 
                 "Non-significatif" = "gray70")
    ) +
    geom_hline(yintercept = -log10(alpha), linetype = "dashed", color = "black", alpha = 0.5) +
    geom_vline(xintercept = 0, linetype = "solid", color = "black", alpha = 0.3) +
    labs(
      title = "Volcano Plot - ANCOMBC2",
      subtitle = paste("Variable:", condition_column),
      x = "Log Fold Change",
      y = "-log10(q-value)",
      color = "Statut"
    ) +
    theme_bw() +
    theme(
      legend.position = "bottom",
      plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
      plot.subtitle = element_text(hjust = 0.5, size = 11),
      axis.title = element_text(size = 12),
      legend.title = element_text(face = "bold")
    )
  
  print(p_volcano)
  
  # Bar plot des taxons les plus significatifs
  if(nrow(sig_taxa_sorted) > 0) {
    top_n_taxa <- min(20, nrow(sig_taxa_sorted))
    top_taxa <- head(sig_taxa_sorted, top_n_taxa)
    
    p_bar <- ggplot(top_taxa, aes(x = reorder(taxon, !!sym(lfc_col)), 
                                   y = !!sym(lfc_col), 
                                   fill = !!sym(lfc_col) > 0)) +
      geom_col(alpha = 0.8) +
      coord_flip() +
      scale_fill_manual(
        values = c("TRUE" = "#E41A1C", "FALSE" = "#377EB8"),
        labels = c("Appauvri", "Enrichi")
      ) +
      labs(
        title = paste("Top", top_n_taxa, "taxons différentiellement abondants"),
        subtitle = paste("Variable:", condition_column),
        x = "Taxon",
        y = "Log Fold Change",
        fill = "Direction"
      ) +
      theme_bw() +
      theme(
        legend.position = "bottom",
        plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
        plot.subtitle = element_text(hjust = 0.5, size = 11),
        axis.title = element_text(size = 12),
        axis.text.y = element_text(size = 9),
        legend.title = element_text(face = "bold")
      )
    
    print(p_bar)
  }
} else {
  print("Aucun taxon significatif à visualiser.")
  print("Aucun taxon significatif à visualiser.")
}

# ============================================================================
# 8. EXPORT DES RÉSULTATS
# ============================================================================

# Sauvegarder tous les résultats
# write.csv(res_diff, paste0(out_folder, "/ancombc2_results_full.csv"), row.names = FALSE)
# cat("\n✓ Résultats complets sauvegardés : ancombc2_results_full.csv\n")

# # Sauvegarder les résultats de sensibilité
# write.csv(res_sens, paste0(out_folder, "/ancombc2_sensitivity.csv"), row.names = FALSE)
# cat("✓ Analyse de sensibilité sauvegardée : ancombc2_sensitivity.csv\n")

# Sauvegarder uniquement les taxons significatifs
if(exists("sig_taxa_sorted")) {
  write.csv(sig_taxa_sorted, paste0(out_folder, "/ancombc2_results_significant.csv"), row.names = FALSE)
  cat("✓ Taxons significatifs sauvegardés : ancombc2_results_significant.csv\n")
} 

# ============================================================================