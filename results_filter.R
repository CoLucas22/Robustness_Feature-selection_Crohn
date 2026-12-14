# --- Chemins ---
data_prefix          <- "./data_more"
results_prefix       <- "./results_more_Remission_calpro"
results_prefix_shuf  <- "./results_shuffled_Remission_calpro"
figure_prefix        <- "./Heatmap_more_calpro"
folder_prefix        <- "/subsampled_data_run_"
 
DESeq2_prefix   <- "/Results_DESeq2"
ANCOMBC_prefix  <- "/Results_ANCOMBC"
LDA_prefix      <- "/Results_LDA"
MAASLIN3_prefix <- "/Results_Maaslin3"
ALDEX2_prefix   <- "/Results_ALDEx2"
 
tools <- c(DESeq2_prefix, ANCOMBC_prefix, LDA_prefix, MAASLIN3_prefix, ALDEX2_prefix)
 
# --- Fichiers de sortie ---
file_out      <- paste0(figure_prefix, "_Remission.eps")
file_out_shuf <- paste0(figure_prefix, "_Remission_shuffled.eps")
 
# ============================================================================
# 1. LECTURE DES OTUs DE RÉFÉRENCE
# ============================================================================
 
rownames_list <- colnames(
  read.csv(paste0(data_prefix, "/subsampled_data_run_1/otu_data_reduced.csv"), row.names = 1)
)
n_otu <- length(rownames_list)
n_run <- 10
 
# ============================================================================
# 2. INITIALISATION DES STRUCTURES
# ============================================================================
 
make_result_df <- function(otus, n_run) {
  df <- data.frame(OTU = otus, matrix(NA, nrow = length(otus), ncol = n_run))
  colnames(df)[-1] <- paste0("run_", seq_len(n_run))
  df
}

results   <- setNames(lapply(tools, function(t) make_result_df(rownames_list, n_run)), tools)

results_s <- setNames(lapply(tools, function(t) make_result_df(rownames_list, n_run)), tools)

nb_found   <- setNames(lapply(tools, function(t) c()), tools)
nb_found_s <- setNames(lapply(tools, function(t) c()), tools)
 
# ============================================================================
# 3. LECTURE DES RÉSULTATS PAR RUN
# ============================================================================
 
read_sig_otus <- function(tool, folder) {
  if (tool == DESeq2_prefix) {
    f <- paste0(folder, "/significant_genes.csv")
    if (file.exists(f)) return(read.csv(f)$gene)
 
  } else if (tool == ANCOMBC_prefix) {
    f <- paste0(folder, "/ancombc2_results_significant.csv")
    if (file.exists(f)) return(read.csv(f)$taxon)
 
  } else if (tool == LDA_prefix) {
    f <- paste0(folder, "/LDA_results.csv")
    if (file.exists(f)) return(read.csv(f)$OTU)
 
  } else if (tool == MAASLIN3_prefix) {
    f <- paste0(folder, "/significant_results.csv")
    if (file.exists(f)) return(read.csv(f)$feature)
 
  } else if (tool == ALDEX2_prefix) {
    f <- paste0(folder, "/ALDEx2_significant_OTUs.tsv")
    if (file.exists(f)) return(rownames(read.csv(f, sep = "\t", row.names = 1)))
  }
  return(character(0))
}
 
for (i in seq_len(n_run)) {
  run <- paste0("run_", i)
  for (tool in tools) {
    # Données réelles
    tool_folder <- paste0(results_prefix, folder_prefix, i, tool)
    if (dir.exists(tool_folder)) {
      sig <- read_sig_otus(tool, tool_folder)
      results[[tool]][results[[tool]]$OTU %in% sig, run] <- TRUE
      nb_found[[tool]] <- c(nb_found[[tool]], length(sig))
    }
    # Données shufflées
    tool_folder_s <- paste0(results_prefix_shuf, folder_prefix, i, tool)
    if (dir.exists(tool_folder_s)) {
      sig_s <- read_sig_otus(tool, tool_folder_s)
      results_s[[tool]][results_s[[tool]]$OTU %in% sig_s, run] <- TRUE
      nb_found_s[[tool]] <- c(nb_found_s[[tool]], length(sig_s))
    }
  }
}

#mean number of true per colonne for each table of results
results_summary <- lapply(results, function(df) colSums(df[, -1], na.rm = TRUE))
mean(results_summary$`/Results_ANCOMBC`)
mean(results_summary$`/Results_DESeq2`)
mean(results_summary$`/Results_LDA`)
mean(results_summary$`/Results_Maaslin3`)
mean(results_summary$`/Results_ALDEx2`)



# ============================================================================
# 4. RÉSUMÉ PAR OTU
# ============================================================================
 
tool_names <- c("DESeq2", "ANCOMBC", "LDA", "MAASLIN3", "ALDEx2")
names(tool_names) <- tools
 
# Affichage des moyennes
cat("Nombre moyen d'OTUs significatifs par méthode :\n")
for (tool in tools) {
  cat(sprintf("  %-10s réel: %.1f  |  shufflé: %.1f\n",
    tool_names[tool],
    mean(nb_found[[tool]]),
    mean(nb_found_s[[tool]])
  ))
}

# Agrégation
make_summary_df <- function(results_list, tools, tool_names, otus) {
  df <- data.frame(OTU = otus)
  for (tool in tools) {
    df[[tool_names[tool]]] <- rowSums(results_list[[tool]][, -1], na.rm = TRUE)
  }
  df <- df[rowSums(df[, -1]) > 0, ]
  df$Sum_of_Selections <- rowSums(df[, -1])
  df$Nb_methods        <- rowSums(df[, -c(1, ncol(df))] > 0)
  df
}


data_df   <- make_summary_df(results,   tools, tool_names, rownames_list)
data_df_s <- make_summary_df(results_s, tools, tool_names, rownames_list)

head(data_df)
# ============================================================================
# 5. TAXONOMIE
# ============================================================================
 
library(scales)
library(tidyr)
library(dplyr)
library(tibble)
library(ComplexHeatmap)
library(circlize)
library(grid)
 
taxo_raw <- read.csv("../data/TAXONOMY.csv", header = TRUE)[, c("observation_name", "NCBI_taxonomy")]
colnames(taxo_raw) <- c("OTU", "NCBI_taxonomy")
 
taxo_split <- as.data.frame(
  do.call(rbind, strsplit(as.character(taxo_raw$NCBI_taxonomy), ";")),
  stringsAsFactors = FALSE
)
rownames(taxo_split) <- taxo_raw$OTU
colnames(taxo_split) <- c("Kingdom", "Phylum", "Class", "Order", "Family", "Genus")
 
# Couleurs taxonomiques
make_tax_colors <- function(taxo_df,
                            levels = c("Phylum", "Class", "Order", "Family", "Genus")) {
  ref_taxa  <- sort(unique(na.omit(taxo_df[["Genus"]])))
  base_cols <- hue_pal(h = c(0, 360), l = 60, c = 110)(length(ref_taxa))
  lapply(setNames(levels, levels), function(lvl) {
    taxa <- sort(unique(na.omit(taxo_df[[lvl]])))
    setNames(base_cols[seq_along(taxa)], taxa)
  })
}
 
# ============================================================================
# 6. CONSTRUCTION DE LA HEATMAP
# ============================================================================



build_heatmap <- function(data_df, taxo_split, tax_colors, file_out) {
  otus <- data_df$OTU

  # Matrice méthodes
  mat_methods <- as.matrix(data_df[, c("LDA", "DESeq2", "ANCOMBC", "MAASLIN3", "ALDEx2")])
  rownames(mat_methods) <- otus

  # Matrice synthèse
  mat_summary <- as.matrix(data_df[, c("Sum_of_Selections", "Nb_methods")])
  rownames(mat_summary) <- otus

  # Taxonomie alignée
  taxo_otu <- taxo_split[otus, ]

  # Labels lignes (Family ; Genus)
  row_labels_all <- paste0(taxo_otu$Family, ";", taxo_otu$Genus)

  # --- Tri : Nb_methods (desc) puis taxonomie (asc) ---
  row_order <- order(
    -data_df$Nb_methods,
    taxo_otu$Phylum, taxo_otu$Class, taxo_otu$Order, taxo_otu$Family, taxo_otu$Genus
  )

  mat_methods <- mat_methods[row_order, ]
  mat_summary <- mat_summary[row_order, ]
  taxo_sorted <- taxo_otu[row_order, ]
  nb_methods_sorted <- data_df$Nb_methods[row_order]

  nb_methods_factor <- factor(nb_methods_sorted,
                              levels = sort(unique(nb_methods_sorted), decreasing = TRUE))


  #ICI
  row_labels_final <- ifelse(nb_methods_sorted >= 1, row_labels_all[row_order], "")

  # Palette méthodes
  col_methods <- colorRampPalette(c("#ffffff", "#ed8e52", "#f80d15"))(11)
  row_gap_val <- unit(2, "mm")

  # --- Échelles indépendantes pour la synthèse ---
  mat_sum <- mat_summary[, "Sum_of_Selections", drop = FALSE]
  mat_nb  <- mat_summary[, "Nb_methods",        drop = FALSE]

  sum_max <- max(mat_sum, na.rm = TRUE)
  nb_max  <- max(mat_nb,  na.rm = TRUE)

  # Une fonction de couleur par colonne (échelle propre à chacune)
  col_fun_sum <- circlize::colorRamp2(
    seq(0, sum_max, length.out = 7),
    c("#f0f9ff", "#ccece6", "#99d8c9", "#66c2a4", "#41ae76", "#238b45", "#005824")
  )
  col_fun_nb <- circlize::colorRamp2(
    seq(0, nb_max, length.out = 7),
    c("#f7fbff", "#deebf7", "#c6dbef", "#9ecae1", "#6baed6", "#3182bd", "#08519c")
  )

  # Annotation taxonomique
  left_ann <- rowAnnotation(
    Phylum = taxo_sorted$Phylum,
    Class  = taxo_sorted$Class,
    Order  = taxo_sorted$Order,
    Family = taxo_sorted$Family,
    Genus  = taxo_sorted$Genus,
    col    = tax_colors,
    show_annotation_name = TRUE,
    annotation_width     = unit(rep(3, 5), "mm"),
    annotation_name_gp   = gpar(fontsize = 10),
    annotation_name_rot  = 45
  )

  # Heatmap méthodes
  ht_methods <- Heatmap(
    mat_methods,
    name              = "Fréquence",
    col               = col_methods,
    border            = TRUE,
    row_labels        = row_labels_final,
    row_names_side    = "left",
    row_names_gp      = gpar(fontsize = 12, fontface = "italic"),
    row_title         = NULL,
    cluster_rows      = FALSE,
    cluster_columns   = FALSE,
    column_title      = "Feature Selection Methods",
    column_title_gp   = gpar(fontsize = 14, fontface = "bold"),
    column_names_gp   = gpar(fontsize = 13, fontface = "bold"),
    column_names_rot  = 45,
    heatmap_width     = unit(15, "cm"),
    left_annotation   = left_ann,
    row_split         = nb_methods_factor,
    row_gap           = row_gap_val,
    show_row_names    = TRUE,
    show_column_names = TRUE
  )

  # Fonction cell_fun générique (le seuil de texte blanc est relatif au max de la colonne)
  make_cell_fun <- function(mat, vmax) {
    function(j, i, x, y, width, height, fill) {
      val <- mat[i, j]
      grid.rect(x, y, width * 0.9, height * 0.9, gp = gpar(fill = fill, col = NA))
      if (!is.na(val) && val > 0)
        grid.text(as.character(val), x, y,
                  gp = gpar(fontsize = 12, fontface = "bold",
                            col = ifelse(val > 0.55 * vmax, "white", "black")))
    }
  }

  # Colonne 1 : Sum_of_Selections (échelle verte)
  ht_sum <- Heatmap(
    mat_sum,
    name              = "Sum_of_Selections",
    col               = col_fun_sum,
    cluster_rows      = FALSE,
    cluster_columns   = FALSE,
    column_title      = "",
    column_title_gp   = gpar(fontsize = 14, fontface = "bold"),
    column_names_gp   = gpar(fontsize = 13, fontface = "bold"),
    column_names_rot  = 45,
    heatmap_width     = unit(2, "cm"),
    row_split         = nb_methods_factor,
    row_gap           = row_gap_val,
    show_row_names    = FALSE,
    show_column_names = TRUE,
    cell_fun          = make_cell_fun(mat_sum, sum_max)
  )

  # Colonne 2 : Nb_methods (échelle bleue, propre à sa plage)
  ht_nb <- Heatmap(
    mat_nb,
    name              = "Nb_methods",
    col               = col_fun_nb,
    cluster_rows      = FALSE,
    cluster_columns   = FALSE,
    column_title      = " ",   # espace pour aligner la hauteur avec ht_sum
    column_title_gp   = gpar(fontsize = 14, fontface = "bold"),
    column_names_gp   = gpar(fontsize = 13, fontface = "bold"),
    column_names_rot  = 45,
    heatmap_width     = unit(2, "cm"),
    row_split         = nb_methods_factor,
    row_gap           = row_gap_val,
    show_row_names    = FALSE,
    show_column_names = TRUE,
    cell_fun          = make_cell_fun(mat_nb, nb_max)
  )

  # Export to eps
  setEPS()
  postscript("heatmapcomplete.eps", width = 15, height = 12,
            horizontal = FALSE, onefile = FALSE, paper = "special")
  draw(ht_methods + ht_sum + ht_nb,
      heatmap_legend_side    = "right",
      annotation_legend_side = "right",
      gap                    = unit(1, "mm"))
  dev.off()

  cat("Figure générée :", file_out, "\n")
}
 
# ============================================================================
# 7. GÉNÉRATION DES FIGURES
# ============================================================================
 
# Données réelles
data_df_heatmap <- data_df[data_df$Nb_methods >= 1, ]

summary(data_df_heatmap)

taxo_real  <- taxo_split[rownames(taxo_split) %in% data_df$OTU, ]
tax_colors <- make_tax_colors(taxo_real)


build_heatmap(data_df_heatmap, taxo_split, tax_colors, file_out)

# Shuffled data
taxo_shuf    <- taxo_split[rownames(taxo_split) %in% data_df_s$OTU, ]
tax_colors_s <- make_tax_colors(taxo_shuf)
build_heatmap(data_df_s, taxo_split, tax_colors_s, file_out_shuf)



#data_df Maaslin3>0 ou Aldex2>0
# cat("OTUs found by (at least 3 methods or Maaslin3 or Aldex2) AND length(set(values_df)) == 1:\n")
# check_cell <- function(s) {
#   if (is.na(s) || trimws(s) == "" || nchar(trimws(s)) == 0) {
#     return(NA)  # Retourner NA pour les cellules vides
#   }
#   vals <- unlist(strsplit(s, ";"))
#   unique_vals <- unique(vals)
#   if (length(unique_vals) == 1) {
#     return(unique_vals[1])  # Retourner la valeur unique
#   } else {
#     return(NA)  # Plusieurs valeurs différentes dans la cellule
#   }
# }
# unique_value_on_line <- apply(data_df[match(data_df$OTU, data_df$OTU), ], 1, function(x) {
#   cell_values <- sapply(x, check_cell)
#   cell_values <- cell_values[!is.na(cell_values)]  # Ignorer les cellules vides
#   if (length(cell_values) == 0) return(FALSE)  # Que des cellules vides
#   length(unique(cell_values)) == 1  # Toutes les valeurs non-vides sont identiques
# })

# otus_sup_3 <- data_df[((rowSums(data_df[,-1] > 0) >= 3)) & unique_value_on_line, ]
# otus_sup_3 <- data_df[unique_value_on_line, ]

# print(otus_sup_3)
# esme <- read.csv("../data/esmecata_results.tsv", sep = "\t", header =  TRUE)
# colnames(esme)[1] <- "OTU"

# get_unique_value <- function(row_name, df) {
#   row_data <- df[df$OTU == row_name, ]
#   for (cell in row_data[,-1]) {
#     if (!is.na(cell) && trimws(cell) != "") {
#       return(unlist(strsplit(as.character(cell), ";"))[1])
#     }
#   }
#   return(NA)
# }

# for (otu in otus_sup_3$OTU) {
#   if (otu %in% taxo_data$OTU) {
#     cat(paste(otu, "found in EsmeCata results:"))
#     print(taxo_data[taxo_data$OTU == otu, "NCBI_taxonomy"])
#     print(data_df[data_df$OTU == otu, ])
#     cat("Value", get_unique_value(otu, values_df), "\n\n")
#   }
# }

##############
library(stabm)
results_resume_random_5_percent <- data.frame(OTU = rownames_list, 
                                    run_1 = NA, run_2 = NA, run_3 = NA,
                                    run_4 = NA, run_5 = NA, run_6 = NA,
                                    run_7 = NA, run_8 = NA, run_9 = NA,
                                    run_10 = NA)
nb_OTU_found_per_run_random_5_percent <- c()

for (i in 1:10){
  random_otus_file <- paste0("./results_more_Remission_calpro/subsampled_data_run_", i, "/Results_Random_5_percent/random_otus_5_percent.txt")
  random_otus <- read.csv(random_otus_file, header = TRUE)$x
  random_otus
  results_resume_random_5_percent[results_resume_random_5_percent$OTU %in% random_otus, paste0("run_", i)] <- TRUE
  nb_OTU_found_per_run_random_5_percent <- c(nb_OTU_found_per_run_random_5_percent, length(random_otus))
}

results_resume_DESeq2 <- results$`/Results_DESeq2`
results_resume_ANCOMBC <- results$`/Results_ANCOMBC`
results_resume_LDA <- results$`/Results_LDA`
results_resume_MAASLIN3 <- results$`/Results_Maaslin3`
results_resume_ALDEX2 <- results$`/Results_ALDEx2`

all_results <- list(
  DESeq2 = results_resume_DESeq2,
  ANCOMBC = results_resume_ANCOMBC,
  LDA = results_resume_LDA,
  MAASLIN3 = results_resume_MAASLIN3,
  ALDEX2 = results_resume_ALDEX2,
  RANDOM_5_PERCENT = results_resume_random_5_percent
)

#sapply(all_results, function(x) sum(unlist(x[sapply(x, is.logical)]), na.rm = TRUE))

results_resume_DESeq2_shuffled <- results_s["/Results_DESeq2"]$`/Results_DESeq2`
results_resume_ANCOMBC_shuffled <- results_s["/Results_ANCOMBC"]$`/Results_ANCOMBC`
results_resume_LDA_shuffled <- results_s["/Results_LDA"]$`/Results_LDA`
results_resume_MAASLIN3_shuffled <- results_s["/Results_MAASLIN3"]$`/Results_MAASLIN3`
results_resume_ALDEX2_shuffled <- results_s["/Results_ALDX2"]$`/Results_ALDX2`

all_results_shuffled <- list(
  DESeq2 = results_resume_DESeq2_shuffled,
  ANCOMBC = results_resume_ANCOMBC_shuffled,
  LDA = results_resume_LDA_shuffled,
  MAASLIN3 = results_resume_MAASLIN3_shuffled,
  ALDEX2 = results_resume_ALDEX2_shuffled
)


#plot histogram of mean selections as function of stability score
stability_scores <- c()

# means_shuffled <- data.frame(
#   DESeq2 = mean_OTU_found_DESeq2_shuffled,
#   ANCOMBC = mean_OTU_found_ANCOMBC_shuffled,
#   LDA = mean_OTU_found_LDA_shuffled,
#   MAASLIN3 = mean_OTU_found_MAASLIN3_shuffled,
#   ALDEx2 = mean_OTU_found_ALDEX2_shuffled
# )

means_shuffled <- data.frame(
  DESeq2 = 0,
  ANCOMBC = 0,
  LDA = 0,
  MAASLIN3 = 0,
  ALDEx2 = 0,
  RANDOM_5_PERCENT = 0
)
stabJaccard=c()
stabDice=c()



nb_found$Results_Random_5_percent <- nb_OTU_found_per_run_random_5_percent


mean_selections <- c(mean(nb_found$`/Results_DESeq2`),
  mean(nb_found$`/Results_ANCOMBC`),
  mean(nb_found$`/Results_LDA`),
  mean(nb_found$`/Results_Maaslin3`),
  mean(nb_found$`/Results_ALDEx2`),
  mean(nb_found$Results_Random_5_percent)
)


mean_selections <- ifelse(is.na(mean_selections), 0, mean_selections)

mean_selections

for (method_name in names(all_results)) {
  results_resume <- all_results[[method_name]]
  liste_OTUs <- list()
  for (i in 1:10){
    run_col = paste0("run_",i)
    #get otu_col != NA when run_col is true
    tempo_list <- results_resume[results_resume[[run_col]] == TRUE, "OTU"]
    tempo_list <- tempo_list[!is.na(tempo_list)]
    #print(length(tempo_list))
    liste_OTUs[[i]] <- tempo_list
  }
  stability_score <- stabilityNogueira(liste_OTUs, p = length(rownames_list), impute.na = 0)
  stability_scores <- c(stability_scores, stability_score)

  stabJaccard <- c(stabJaccard, stabilityJaccard(liste_OTUs, p = length(rownames_list), impute.na = 0))
  stabDice <- c(stabDice, stabilityDice(liste_OTUs, p = length(rownames_list), impute.na = 0))

}



mean_selections <- mean_selections - means_shuffled
mean_selections

corrplot::corrplot(cor(data.frame(stability_scores, stabJaccard, stabDice)), method = "number")

stability_df <- data.frame(
  Method = names(all_results),
  Stability_Score = stability_scores,
  Mean_Selections = (as.numeric(mean_selections[1,])/length(rownames_list) )*100
)


names(all_results)


(as.numeric(mean_selections[1,])/length(rownames_list) )*100

#2D plot
library(ggrepel)

ggplot(stability_df,
       aes(x = Mean_Selections,
           y = Stability_Score,
           label = Method)) +
  geom_point(size = 4, color = "blue") +
  geom_text_repel(
    size = 8,
    box.padding = 0.4,
    point.padding = 0.3,
    max.overlaps = Inf
  ) +
  labs(
    #title = "Stability Score vs Mean Number of Selections",
    x = "Percentage of OTUs Selected (Mean over 10 runs)",
    y = "Stability Score (Nogueira Index)"
  ) +
  ylim(-0.1, 1) +
  theme_minimal(base_size = 20)


ggsave("Stability_vs_MeanSelections.eps", width = 10, height = 6)

#########################################

#Kappa de Fleiss par run entre les méthodes
data_kappa <- data.frame()
results_fleisskappa <- c()

for (i in 1:10) {
  run_col = paste0("run_",i)
  data_kappa <- data.frame(
    DESeq2 = results_resume_DESeq2[[run_col]],
    ANCOMBC = results_resume_ANCOMBC[[run_col]],
    LDA = results_resume_LDA[[run_col]]#,
    #MAASLIN3 = results_resume_MAASLIN3[[run_col]]#,
    #ALDEX2 = results_resume_ALDEX2[[run_col]]
  )
  #remplacer NA par FALSE
  data_kappa[is.na(data_kappa)] <- FALSE
  #convert TRUE/FALSE to 1/0
  data_kappa <- data_kappa * 1

  kappa_result <- irr::kappam.fleiss(data_kappa)
  cat(paste0("Kappa de Fleiss pour le run ", i, ": ", round(kappa_result$value, 4), "\n"))
  results_fleisskappa <- c(results_fleisskappa, round(kappa_result$value, 4))
}

mean(results_fleisskappa)

############################

## Methods agreement to detect consensus OTUs linked to the label

# OTU_dataframe <- data.frame(OTU = rownames_list, 
#                             DESeq2 = summary_DESeq2,
#                             ANCOMBC = summary_ANCOMBC,
#                             LDA = summary_LDA,
#                             MAASLIN3 = summary_MAASLIN3,
#                             ALDEx2 = summary_ALDEX2)
 
OTU_dataframe <- data_df[, c("OTU", "DESeq2", "ANCOMBC", "LDA", "MAASLIN3", "ALDEx2")]
# Majority vote

OTU_selected <- OTU_dataframe[rowSums(OTU_dataframe[,-1] > 0) >= (ncol(OTU_dataframe[,-1])/2), ]
OTU_selected <- OTU_selected$OTU
OTU_selected
stability_df
#Weighted majority vote
weights <- stability_df$Stability_Score[-length(stability_df$Stability_Score)] # Exclude RANDOM_5_PERCENT
colnames(OTU_dataframe)
names(weights) <- colnames(OTU_dataframe)[-c(1,7)]


weighted_votes <- sweep(
  OTU_dataframe[, -1] > 0,
  2,
  weights,
  `*`
)
OTU_selected_weighted <- OTU_dataframe[
  rowSums(weighted_votes) >= (sum(weights) / 2),
  "OTU"
]



# Averga selection frequency of each OTU
OTU_dataframe$Mean_Selection_Frequency <- rowMeans(OTU_dataframe[,-1]/10)
OTU_dataframe <- OTU_dataframe[order(-OTU_dataframe$Mean_Selection_Frequency), ]
#OTU_selected_average <- head(OTU_dataframe, 20)$OTU
OTU_selected_average <- OTU_dataframe[OTU_dataframe$Mean_Selection_Frequency >= 0.5, ]$OTU
OTU_selected_average
for (i in OTU_selected) {
  cat(i, "\n")
}
for (i in OTU_selected_weighted) {
  cat(i, "\n")
}
for (i in OTU_selected_average) {
  cat(i, "\n")
}


# if (VENN == TRUE){
#   #save to json file
#   library(jsonlite)
#   consensus_results <- list(
#     Majority_Vote = OTU_selected,
#     Weighted_Majority_Vote = OTU_selected_weighted,
#     Average_Selection_Frequency = OTU_selected_average
#   )
#   write_json(consensus_results, path = "consensus_OTUs_Remission_calpro.json", pretty = TRUE)

#   # SUPP MAT FIGURES
#   # nb de bactéries en fonction de la robustesse 
#   # fréquence de bactérie en fonction de la robustesse

#   results_complete_train_DESeq2 <- read.csv("./results_Remission_complete_train/Results_DESeq2/significant_genes.csv")
#   results_complete_train_ANCOMBC <- read.csv("./results_Remission_complete_train/Results_ANCOMBC/ancombc2_results_significant.csv")
#   results_complete_train_LDA <- read.csv("./results_Remission_complete_train/Results_LDA/LDA_results.csv")
#   results_complete_train_MAASLIN3 <- read.csv("./results_Remission_complete_train/Results_Maaslin3/significant_results.csv")
#   results_complete_train_ALDEX2 <- read.csv("./results_Remission_complete_train/Results_ALDEx2/ALDEx2_significant_OTUs.tsv", sep = "\t", row.names = 1)

#   aggregated_results_complete_train <- data.frame(
#     OTU = rownames_list,
#     DESeq2 = ifelse(rownames_list %in% results_complete_train_DESeq2$gene, 1, 0),
#     ANCOMBC = ifelse(rownames_list %in% results_complete_train_ANCOMBC$taxon, 1, 0),
#     LDA = ifelse(rownames_list %in% results_complete_train_LDA$OTU, 1, 0),
#     MAASLIN3 = ifelse(rownames_list %in% results_complete_train_MAASLIN3$feature, 1, 0),
#     ALDEx2 = ifelse(rownames_list %in% rownames(results_complete_train_ALDEX2), 1, 0)
#   )
#   #select only OTUs found at least once
#   aggregated_results_complete_train <- aggregated_results_complete_train[rowSums(aggregated_results_complete_train[,-1]) > 0, ]

#   library(ggvenn)
#   venn_data = list(Majority_Vote = OTU_selected,
#                   Weighted_Majority_Vote = OTU_selected_weighted,
#                   Average_Selection_Frequency = OTU_selected_average,
#                   Complete_Train = aggregated_results_complete_train$OTU)

#   png("Venn_consensus_methods_Remission_calpro.png", width = 8, height = 8, units = "in", res = 300)
#   ggvenn(venn_data,
#         fill_color = c("#3fe41a", "#377EB8", "#c95141", "#a48c34"),
#         stroke_size = 0.5,
#         set_name_size = 4)
#   dev.off()
# }


UPSET <- TRUE
#UpSet plot of OTUs selected (majority vote, majority weighted, average selection frequency, complete train)
if (UPSET == TRUE){
  
library(ComplexUpset)
library(ggplot2)
  upset_data <- data.frame(
    OTU = rownames_list,
    Majority_Vote = ifelse(rownames_list %in% OTU_selected, 1, 0),
    Weighted_Majority_Vote = ifelse(rownames_list %in% OTU_selected_weighted, 1, 0),
    Average_Selection_Frequency = ifelse(rownames_list %in% OTU_selected_average, 1, 0)
    #Complete_Train = ifelse(rownames_list %in% aggregated_results_complete_train[rowSums(aggregated_results_complete_train[,-1]) >= 3, ]$OTU, 1, 0)
  )
  #select only OTUs found at least once
  upset_data <- upset_data[rowSums(upset_data[,-1]) > 0, ]

  ComplexUpset::upset(
  upset_data,
  intersect = c(
    "Majority_Vote",
    "Weighted_Majority_Vote",
    "Average_Selection_Frequency"
  ),
  min_size = 1,
  
  # --- Taille des éléments textuels ---
  base_annotations = list(
    'Intersection size' = intersection_size(
      text = list(size = 11),           # taille des chiffres au-dessus des barres
      text_colors = c(on_background = 'black', on_bar = 'white'),
    )
  ),
  
  # --- Thème global pour poster (grands textes) ---
  themes = upset_themes,               # remplacé ci-dessous par theme_combmatrix
  set_sizes = (
    upset_set_size(
      geom = geom_bar(width = 0.6),
      filter_intersections = FALSE    )
    + theme(
        axis.text.x = element_text(size = 14),
        axis.title.x = element_text(size = 16)
      )
  ),
  
  width_ratio = 0.25,                  # plus d'espace pour les noms des sets
  height_ratio = 0.6
) +
  
  # --- Thème ggplot appliqué après ---
  theme(
    # Titres des axes
    axis.title.x = element_text(size = 16, face = "bold"),
    strip.text.y = element_text(size = 18, face = "bold"),
    # Légende
    legend.text  = element_text(size = 14),
    legend.title = element_text(size = 16, face = "bold"),
    
    # Noms des sets (intersection matrix)
    text = element_text(size = 20),
    
    # Marges
    plot.margin = margin(20, 20, 20, 20, "pt"),
    
    # Fond blanc pour poster imprimé
    panel.background = element_rect(fill = "white"),
    plot.background  = element_rect(fill = "white", color = NA)
  )
  ggsave("UpSet_consensus_methods_Remission_calpro.eps", width = 10, height = 6)
} 
