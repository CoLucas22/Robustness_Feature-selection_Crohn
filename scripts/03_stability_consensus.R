# =============================================================================
# 03_stability_consensus.R - Selectiveness, intra-method stability, inter-method
# agreement and consensus signatures (article, sections 2.3-2.4 and 3.2-3.5).
#
# Inputs : results_more_Remission_calpro/subsampled_data_run_<i>/Results_<method>/
#          (results_shuffled_Remission_calpro/, optional)
# Outputs: consensus_OTUs_Remission_calpro.json
#          tables/   selectiveness.csv (Table 2), stability.csv, fleiss_kappa.csv
#                    (Table 3), consensus_table.csv
#          figures/  Heatmap_more_calpro_Remission_2methods (Figure 2),
#                    Heatmap_more_calpro_Remission (Figure S1),
#                    Stability_vs_MeanSelections (Figure 3),
#                    UpSet_consensus_methods_Remission_calpro (Figure 4) (.pdf, .eps)
# =============================================================================

source("config.R")
source("R/utils.R")
check_repository_root()
suppressPackageStartupMessages({
  library(ggplot2)
  library(ComplexHeatmap)
})

stab_dir <- dir_create(PATHS$tables)
cons_dir <- stab_dir
fig_dir <- dir_create(PATHS$figures)

methods <- PARAMS$methods
runs <- seq_len(PARAMS$n_subsamples)
features <- training_features()

# features x runs logical matrices
selections <- lapply(setNames(c(methods, "Random"), c(methods, "Random")),
                     selection_matrix, runs = runs, features = features)

# Number of subsamples in which each OTU was selected, per method
n_selected <- sapply(selections[methods], rowSums)

# ---- 1. Selectiveness (Table 2) -------------------------------------------------

selectiveness <- data.frame(
  method = methods,
  extended_signature = colSums(n_selected > 0),
  mean_selected = sapply(selections[methods], function(m) mean(colSums(m))),
  row.names = NULL
)
selectiveness$mean_selected_pct <- 100 * selectiveness$mean_selected / length(features)
write.csv(selectiveness, file.path(stab_dir, "selectiveness.csv"), row.names = FALSE)
print(selectiveness)

# ---- 2. Intra-method stability (Figure 3) ----------------------------------------

# The Nogueira index is undefined when no feature is selected in any run: the
# value is then set to 0 (impute.na = 0), as for ALDEx2 in the article.
stability_scores <- function(m) {
  sets <- lapply(seq_len(ncol(m)), function(j) rownames(m)[m[, j]])
  c(nogueira = stabm::stabilityNogueira(sets, p = nrow(m), impute.na = 0),
    jaccard = stabm::stabilityJaccard(sets, impute.na = 0),
    dice = stabm::stabilityDice(sets, impute.na = 0))
}
# x-axis of Figure 3: mean number of rows of the selection files, as a
# percentage of the OTUs (for MaAsLin3, an OTU significant in both the
# abundance and the prevalence model counts twice).
mean_rows <- sapply(names(selections), function(mt) {
  mean(sapply(runs, function(run) length(read_selected(run, mt))))
})
stability <- data.frame(method = names(selections),
                        t(sapply(selections, stability_scores)),
                        mean_selected_pct = 100 * mean_rows / length(features),
                        row.names = NULL)
stability$nogueira_undefined <- sapply(selections, function(m) sum(m) == 0)
write.csv(stability, file.path(stab_dir, "stability.csv"), row.names = FALSE)
print(stability)

plot_data <- stability
plot_data$label <- ifelse(plot_data$method == "Random",
                          sprintf("Random (%g%%)", 100 * PARAMS$random_fraction), plot_data$method)
fig3 <- ggplot(plot_data, aes(x = mean_selected_pct, y = nogueira, label = label)) +
  geom_point(size = 4, colour = "blue") +
  ggrepel::geom_text_repel(size = 6, box.padding = 0.4, point.padding = 0.3, max.overlaps = Inf) +
  coord_cartesian(ylim = c(-0.1, 1)) +
  labs(x = sprintf("Percentage of OTUs selected (mean over %d runs)", length(runs)),
       y = "Stability score (Nogueira index)") +
  theme_minimal(base_size = 18)
save_plot(fig3, file.path(fig_dir, "Stability_vs_MeanSelections"), width = 10, height = 6)

# ---- 3. Inter-method agreement (Table 3) -------------------------------------------

fleiss_by_run <- function(method_subset) {
  sapply(seq_along(runs), function(run) {
    ratings <- sapply(method_subset, function(mt) as.integer(selections[[mt]][, run]))
    irr::kappam.fleiss(ratings)$value
  })
}
kept_methods <- setdiff(methods, PARAMS$kappa_excluded_methods)
kappa <- data.frame(run = runs,
                    all_methods = fleiss_by_run(methods),
                    selected_methods = fleiss_by_run(kept_methods),
                    row.names = NULL)
kappa <- rbind(kappa, data.frame(run = "mean",
                                 all_methods = mean(kappa$all_methods),
                                 selected_methods = mean(kappa$selected_methods)))
names(kappa)[3] <- paste0("without_", paste(PARAMS$kappa_excluded_methods, collapse = "_"))
write.csv(kappa, file.path(stab_dir, "fleiss_kappa.csv"), row.names = FALSE)
print(kappa, digits = 4)

# ---- 4. Consensus signatures ---------------------------------------------------------

# delta[p, m] = 1 if OTU p was selected by method m in at least one subsample
delta <- n_selected > 0
weights <- setNames(stability$nogueira, stability$method)[methods]
threshold <- PARAMS$consensus_threshold

# Majority vote: selected by at least half of the methods
majority_vote <- features[rowMeans(delta) >= threshold]
# Weighted majority vote: weighted votes reach half of the sum of the weights
weighted_majority_vote <- features[as.vector(delta %*% weights) >= threshold * sum(weights)]
# Average selection frequency over the methods x subsamples analyses
average_selection_frequency <- features[rowMeans(n_selected / length(runs)) >= threshold]

consensus <- list(Majority_Vote = majority_vote,
                  Weighted_Majority_Vote = weighted_majority_vote,
                  Average_Selection_Frequency = average_selection_frequency)
jsonlite::write_json(consensus, PATHS$consensus, pretty = TRUE)
for (nm in names(consensus)) {
  message(sprintf("%s: %d OTUs (%s)", nm, length(consensus[[nm]]), paste(consensus[[nm]], collapse = ", ")))
}

taxonomy <- read_taxonomy()
consensus_table <- data.frame(
  feature = features,
  n_selected,
  sum_of_selections = rowSums(n_selected),
  n_methods = rowSums(delta),
  mean_selection_frequency = rowMeans(n_selected / length(runs)),
  weighted_vote = as.vector(delta %*% weights),
  sapply(consensus, function(s) features %in% s),
  taxonomy[features, c("Phylum", "Class", "Order", "Family", "Genus")],
  row.names = NULL, check.names = FALSE
)
consensus_table <- consensus_table[consensus_table$sum_of_selections > 0, ]
consensus_table <- consensus_table[order(-consensus_table$n_methods, -consensus_table$sum_of_selections), ]
write.csv(consensus_table, file.path(cons_dir, "consensus_table.csv"), row.names = FALSE)

# ---- 5. Selection heatmaps (Figure 2 and Figure S1) -------------------------------------

taxonomy_colours <- function(taxo, ranks = c("Phylum", "Class", "Order", "Family", "Genus")) {
  base <- scales::hue_pal(h = c(0, 360), l = 60, c = 110)(length(unique(na.omit(taxo$Genus))))
  lapply(setNames(ranks, ranks), function(rank) {
    taxa <- sort(unique(na.omit(taxo[[rank]])))
    setNames(base[seq_along(taxa)], taxa)
  })
}

draw_selection_heatmap <- function(n_selected, taxonomy, file_stem, min_methods = 1) {
  n_methods <- rowSums(n_selected > 0)
  keep <- n_methods >= min_methods
  if (!any(keep)) {
    message("No OTU selected by at least ", min_methods, " methods: ", basename(file_stem), " not drawn")
    return(invisible(NULL))
  }
  mat <- n_selected[keep, c("LDA", "DESeq2", "ANCOMBC2", "MaAsLin3", "ALDEx2"), drop = FALSE]
  n_methods <- n_methods[keep]
  taxo <- taxonomy[rownames(mat), ]
  ord <- order(-n_methods, taxo$Phylum, taxo$Class, taxo$Order, taxo$Family, taxo$Genus)
  mat <- mat[ord, , drop = FALSE]
  taxo <- taxo[ord, ]
  n_methods <- n_methods[ord]
  summary_sum <- matrix(rowSums(mat), dimnames = list(rownames(mat), "Sum_of_selections"))
  summary_nb <- matrix(n_methods, dimnames = list(rownames(mat), "Nb_methods"))
  split <- factor(n_methods, levels = sort(unique(n_methods), decreasing = TRUE))
  gap <- unit(2, "mm")

  cell_text <- function(m, vmax) {
    function(j, i, x, y, width, height, fill) {
      val <- m[i, j]
      grid::grid.rect(x, y, width * 0.9, height * 0.9, gp = grid::gpar(fill = fill, col = NA))
      if (!is.na(val) && val > 0) {
        grid::grid.text(as.character(val), x, y,
                        gp = grid::gpar(fontsize = 12, fontface = "bold",
                                        col = ifelse(val > 0.55 * vmax, "white", "black")))
      }
    }
  }

  left <- rowAnnotation(
    Phylum = taxo$Phylum, Class = taxo$Class, Order = taxo$Order,
    Family = taxo$Family, Genus = taxo$Genus,
    col = taxonomy_colours(taxo), show_annotation_name = TRUE,
    annotation_width = unit(rep(3, 5), "mm"),
    annotation_name_gp = grid::gpar(fontsize = 10), annotation_name_rot = 45
  )
  frequency_colours <- setNames(colorRampPalette(c("#ffffff", "#ed8e52", "#f80d15"))(length(runs) + 1),
                                0:length(runs))
  ht_methods <- Heatmap(
    mat, name = "Frequency", border = TRUE, col = frequency_colours,
    row_labels = paste0(taxo$Family, ";", taxo$Genus), row_names_side = "left",
    row_names_gp = grid::gpar(fontsize = 12, fontface = "italic"),
    cluster_rows = FALSE, cluster_columns = FALSE,
    column_title = "Feature Selection Methods",
    column_title_gp = grid::gpar(fontsize = 14, fontface = "bold"),
    column_names_gp = grid::gpar(fontsize = 13, fontface = "bold"), column_names_rot = 45,
    heatmap_width = unit(15, "cm"), left_annotation = left,
    row_split = split, row_gap = gap, row_title = NULL
  )
  summary_heatmap <- function(m, name, colours) {
    vmax <- max(m)
    Heatmap(m, name = name, col = circlize::colorRamp2(seq(0, vmax, length.out = 7), colours),
            cluster_rows = FALSE, cluster_columns = FALSE, column_title = " ",
            column_names_gp = grid::gpar(fontsize = 13, fontface = "bold"), column_names_rot = 45,
            heatmap_width = unit(2, "cm"), row_split = split, row_gap = gap,
            show_row_names = FALSE, cell_fun = cell_text(m, vmax))
  }
  ht_sum <- summary_heatmap(summary_sum, "Sum_of_selections",
                            c("#f0f9ff", "#ccece6", "#99d8c9", "#66c2a4", "#41ae76", "#238b45", "#005824"))
  ht_nb <- summary_heatmap(summary_nb, "Nb_methods",
                           c("#f7fbff", "#deebf7", "#c6dbef", "#9ecae1", "#6baed6", "#3182bd", "#08519c"))
  ht_list <- ht_methods + ht_sum + ht_nb

  height <- max(5, 2.5 + 0.25 * nrow(mat))
  draw_to <- function(open_device) {
    open_device()
    draw(ht_list, heatmap_legend_side = "right", annotation_legend_side = "right",
         gap = unit(1, "mm"))
    invisible(dev.off())
  }
  draw_to(function() pdf(paste0(file_stem, ".pdf"), width = 15, height = height))
  draw_to(function() {
    setEPS()
    postscript(paste0(file_stem, ".eps"), width = 15, height = height,
               horizontal = FALSE, onefile = FALSE, paper = "special")
  })
}

draw_selection_heatmap(n_selected, taxonomy, file.path(fig_dir, "Heatmap_more_calpro_Remission_2methods"), min_methods = 2)
draw_selection_heatmap(n_selected, taxonomy, file.path(fig_dir, "Heatmap_more_calpro_Remission"), min_methods = 1)

# ---- 6. Overlap of the consensus signatures (Figure 4) ----------------------------------

upset_data <- data.frame(feature = features, sapply(consensus, function(s) features %in% s))
upset_data <- upset_data[rowSums(upset_data[, names(consensus)]) > 0, ]
if (nrow(upset_data) > 0) {
  fig4 <- ComplexUpset::upset(
    upset_data, intersect = names(consensus), min_size = 1,
    base_annotations = list("Intersection size" = ComplexUpset::intersection_size(
      text = list(size = 6), text_colors = c(on_background = "black", on_bar = "white"))),
    set_sizes = ComplexUpset::upset_set_size(geom = geom_bar(width = 0.6), filter_intersections = FALSE),
    themes = ComplexUpset::upset_default_themes(text = element_text(size = 16)),
    width_ratio = 0.25, height_ratio = 0.6
  )
  save_plot(fig4, file.path(fig_dir, "UpSet_consensus_methods_Remission_calpro"), width = 10, height = 6)
}

# ---- 7. Negative control on permuted data (optional) -------------------------------------

# TODO(author): the code that generated the permuted dataset used as negative
# control is not part of the repository. When its selections are available in
# PATHS$results_shuffled (same layout as results_more_Remission_calpro), they
# are summarised here.
if (dir.exists(PATHS$results_shuffled)) {
  shuffled <- lapply(setNames(methods, methods), selection_matrix, runs = runs,
                     features = features, root = PATHS$results_shuffled)
  n_selected_shuffled <- sapply(shuffled, rowSums)
  write.csv(data.frame(method = methods,
                       extended_signature = colSums(n_selected_shuffled > 0),
                       mean_selected = sapply(shuffled, function(m) mean(colSums(m))),
                       row.names = NULL),
            file.path(stab_dir, "selectiveness_shuffled.csv"), row.names = FALSE)
  draw_selection_heatmap(n_selected_shuffled, taxonomy,
                         file.path(fig_dir, "Heatmap_more_calpro_Remission_shuffled"), min_methods = 1)
}

write_session_info("03_stability_consensus")
