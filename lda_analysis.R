# --------------------------------------------
# Chargement des librairies nécessaires
# --------------------------------------------
library(MASS)     # pour lda()
library(dplyr)
library(ggplot2)
library(readr)
library(tidyr)

args = commandArgs(trailingOnly=TRUE)
# Rscript lda_analysis.R ./data_more/subsampled_data_run_1/otu_data_reduced_CLR.csv ./data_more/metadata_train_with_new_labels.csv Categorie_3GROUPES results_test

errors <- c()

for (i in 1:10){
  
  #args <- c(paste0("./data_more/subsampled_data_run_", i, "/pathways_data_reduced_CLR.csv"), "./data_more/metadata_train_with_new_labels.csv", "Categorie_3GROUPES", "results_test")

  # test if there is at least one argument: if not, return an error
  if (length(args)==0) {
    stop("At least one argument must be supplied (input file).n", call.=FALSE)
  } else {
      otu_file_clr <- args[1]
      metadata_file <- args[2]
      condition_column <- args[3]
      out_folder <- args[4]

      if(!dir.exists(out_folder)){
          dir.create(out_folder)
      }
  }


  otu_table <- read.csv(otu_file_clr, sep = ",", row.names = 1, header = TRUE)
  metadata <- read.csv(metadata_file, sep = ",", row.names = 1, header = TRUE)

  #match rows
  common <- intersect(rownames(otu_table), rownames(metadata))





  metadata <- metadata[common, , drop = FALSE]
  otu_table <- otu_table[common, , drop = FALSE]
  otu_names <- colnames(otu_table)


  dim(otu_table)

  # cat("Nombre d'échantillons :", nrow(otu_table), "\n")
  # cat("Nombre d'OTUs :", ncol(otu_table), "\n")

  # head(otu_table)
  # head(metadata)

  # --------------------------------------------
  # 2️⃣ Test statistique Kruskal-Wallis
  # --------------------------------------------
  p_values <- sapply(otu_names, function(otu) {
    # données par groupe
    data_by_group <- split(otu_table[[otu]], metadata[[condition_column]])
    # test non paramétrique
    test <- kruskal.test(data_by_group)
    return(test$p.value)
  })

  results <- data.frame(
    OTU = otu_names,
    pvalue = p_values
  ) %>%
    arrange(pvalue)



  # seuil de sélection
  significant_otus <- results %>%
    filter(pvalue < 0.05) %>%
    pull(OTU)
  

  #significant_otus <- colnames(otu_table)

  cat(length(significant_otus))

  # cat(length(significant_otus), "OTUs significatifs (p < 0.05)\n")

  # --------------------------------------------
  # 3️⃣ Analyse discriminante linéaire (LDA)
  # --------------------------------------------
  if (length(significant_otus) > 1) {
    groups <- metadata[[condition_column]]
    X <- otu_table[, significant_otus, drop = FALSE]
    #X <- scale(X)
    y <- as.factor(groups)
    
    lda_model <- lda(y ~ ., data = as.data.frame(X))
    
    # Coefficients des discriminants
    lda_scores <- abs(lda_model$scaling[, 1])
    
    lda_results <- data.frame(
      OTU = names(lda_scores),
      LDA_score = lda_scores
    ) %>%
      arrange(desc(LDA_score))
    
    # --------------------------------------------
    # 4️⃣ Calcul du groupe enrichi pour chaque OTU
    # --------------------------------------------
    group_means <- otu_table %>%
      mutate(disease = metadata[[condition_column]]) %>%
      group_by(disease) %>%
      summarise(across(everything(), mean)) %>%
      pivot_longer(-disease, names_to = "OTU", values_to = "mean_abundance")
    
    group_enriched <- group_means %>%
      group_by(OTU) %>%
      slice_max(mean_abundance, n = 1) %>%
      ungroup() %>%
      rename(Group_enriched = disease) %>%
      select(OTU, Group_enriched)
      
    lda_results <- lda_results %>%
      left_join(group_enriched, by = "OTU")

    write.csv(lda_results, paste0(out_folder, "/LDA_full_results.csv"), row.names = FALSE)

    # --------------------------------------------
    # 5️⃣ Visualisation des top OTUs
    # --------------------------------------------
    top_n <- 30
    top_lda <- head(lda_results, top_n)
  }else {
    cat("Aucun OTU significatif, LDA non effectuée.\n")
    top_lda <- NA
  }
    write.csv(top_lda, paste0(out_folder, "/LDA_results.csv"), row.names = FALSE)
    
  #   ggplot(top_lda, aes(x = reorder(OTU, LDA_score), y = LDA_score, fill = Group_enriched)) +
  #     geom_bar(stat = "identity") +
  #     coord_flip() +
  #     theme_minimal() +
  #     labs(title = paste("Top", top_n, "OTUs discriminants (LDA)"),
  #          x = "OTU",
  #          y = "LDA score",
  #          fill = "Groupe enrichi")
    
  # } else {
  #   cat("Aucun OTU significatif, LDA non effectuée.\n")
  # }

  all_data <- read.csv("./data_more/pathways_data_preprocessed_train_CLR_Remission.csv", sep = ",", row.names = 1, header = TRUE)
  data_test <- all_data[!(rownames(all_data) %in% common), , drop = FALSE]
  metadata <- read.csv(metadata_file, sep = ",", row.names = 1, header = TRUE)
  y_test <- metadata[(rownames(metadata) %in% rownames(data_test)), condition_column, drop = FALSE]
  data_test <- data_test[rownames(data_test) %in% rownames(y_test),,drop = FALSE]

  dim(otu_table)
  dim(data_test)

  # get the LDA visualization in 1 dimension
  if (length(significant_otus) > 1) {
    lda_pred <- predict(lda_model, newdata = as.data.frame(data_test[, significant_otus, drop = FALSE]))
    lda_df <- data.frame(
      LDA1 = lda_pred$x[, 1],
      Group = y_test[[condition_column]]
    )
    
    ggplot(lda_df, aes(x = LDA1, fill = Group)) +
      geom_density(alpha = 0.5) +
      theme_minimal() +
      labs(title = "Distribution des scores LDA (1er discriminant)",
          x = "LDA1",
          y = "Densité",
          fill = "Groupe")
    error_rate <- mean(lda_pred$class != y_test[[condition_column]])
    errors <- c(errors, round(error_rate * 100, 2))
    cat("Taux d'erreur sur le test set :", round(error_rate * 100, 2), "%\n")
  ggsave(paste0(out_folder, "/LDA_density_plot_",i,".png"), width = 8, height = 6)
  }
}

mean(errors)