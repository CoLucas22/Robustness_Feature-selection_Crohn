library(dplyr)
library(reshape2)
library(ggplot2)
library(RColorBrewer)
library(tidyr)
library(phyloseq)
library(ape)
library(ComplexHeatmap)
library(phangorn)
library(circlize)
library(tibble)


DESeq2_prefix <- "/Results_DESeq2"
ANCOMBC_prefix <- "/Results_ANCOMBC"
LDA_prefix <- "/Results_LDA"
MAASLIN3_prefix <- "/Results_Maaslin3"
ALDEX2_prefix <- "/Results_ALDEx2"

results_prefix <- "./results_Remission_complete_train"
figure_prefix <- "./Heatmap_Remission_complete_train"

data_file <- "data_more/otu_data_preprocessed_train_Remission.csv"
data_file_CLR <- "data_more/otu_data_preprocessed_train_CLR_Remission.csv"

tools <- c(DESeq2_prefix, ANCOMBC_prefix, LDA_prefix, MAASLIN3_prefix, ALDEX2_prefix)

condition <- "Remission"

rownames_list <- colnames(read.csv(data_file, row.names = 1))

length(rownames_list)

results_DESeq2 <- data.frame(OTU = rownames_list, run_1 = NA)
results_ANCOMBC <- data.frame(OTU = rownames_list, run_1 = NA)
results_LDA <- data.frame(OTU = rownames_list, run_1 = NA)
results_MAASLIN3 <- data.frame(OTU = rownames_list, run_1 = NA)
results_ALDEX2 <- data.frame(OTU = rownames_list, run_1 = NA)


nb_OTU_found_DESeq2 <- c()
nb_OTU_found_ANCOMBC <- c()
nb_OTU_found_LDA <- c()
nb_OTU_found_MAASLIN3 <- c()
nb_OTU_found_ALDEX2 <- c()


for (tool in tools) {
    tool_folder <- paste0(results_prefix, tool)
    print(tool_folder)

    if (dir.exists(tool_folder)) {
        if (tool == DESeq2_prefix) {
            results_file <- paste0(tool_folder, "/significant_genes.csv")
            if (file.exists(results_file)) {
                sig_otus <- read.csv(results_file)$gene
                results_DESeq2[results_DESeq2$OTU %in% sig_otus, "run_1"] <- TRUE
                nb_OTU_found_DESeq2 <-  length(sig_otus)
            }
        } else if (tool == ANCOMBC_prefix) {
            results_file <- paste0(tool_folder, "/ancombc2_results_significant.csv")
            if (file.exists(results_file)) {
                sig_otus <- read.csv(results_file)$taxon
                results_ANCOMBC[results_ANCOMBC$OTU %in% sig_otus, "run_1"] <- TRUE
                nb_OTU_found_ANCOMBC <- length(sig_otus)
            }
        } else if (tool == LDA_prefix) {
            results_file <- paste0(tool_folder, "/LDA_results.csv")
            if (file.exists(results_file)) {
                sig_otus <- read.csv(results_file)$OTU
                results_LDA[results_LDA$OTU %in% sig_otus, "run_1"] <- TRUE
                nb_OTU_found_LDA <- length(sig_otus)
            }
        } else if (tool == MAASLIN3_prefix) {
            results_file <- paste0(tool_folder, "/significant_results.csv")
            if (file.exists(results_file)) {
                sig_otus <- read.csv(results_file)$feature
                results_MAASLIN3[results_MAASLIN3$OTU %in% sig_otus, "run_1"] <- TRUE
                nb_OTU_found_MAASLIN3 <- length(sig_otus)
            }
        } else if (tool == ALDEX2_prefix) {
            results_file <- paste0(tool_folder, "/ALDEx2_significant_OTUs.tsv")
            if (file.exists(results_file)) {
                sig_otus <- read.csv(results_file, sep = "\t", row.names = 1)
                sig_otu_names <- rownames(sig_otus)
                results_ALDEX2[results_ALDEX2$OTU %in% sig_otu_names, "run_1"] <- TRUE
                nb_OTU_found_ALDEX2 <- length(sig_otu_names)
                }
            }
        }
    }



summary_DESeq2 <- results_DESeq2[results_DESeq2$run_1 == TRUE, ]
summary_ANCOMBC <- results_ANCOMBC[results_ANCOMBC$run_1 == TRUE, ]
summary_LDA <- results_LDA[results_LDA$run_1 == TRUE, ]
summary_MAASLIN3 <- results_MAASLIN3[results_MAASLIN3$run_1 == TRUE, ]
summary_ALDEX2 <- results_ALDEX2[results_ALDEX2$run_1 == TRUE, ]

data_df <- data.frame(
    OTU = results_DESeq2$OTU,
    DESeq2 = as.integer(results_DESeq2$OTU %in% summary_DESeq2$OTU),
    ANCOMBC = as.integer(results_DESeq2$OTU %in% summary_ANCOMBC$OTU),
    LDA = as.integer(results_DESeq2$OTU %in% summary_LDA$OTU),
    MAASLIN3 = as.integer(results_DESeq2$OTU %in% summary_MAASLIN3$OTU),
    ALDEx2 = as.integer(results_DESeq2$OTU %in% summary_ALDEX2$OTU)
)
data_df <- data_df[rowSums(data_df[,-1]) > 0, ]

data_plot <- melt(data_df, id.vars = "OTU")
data_plot


taxo_data <- read.csv("../data/TAXONOMY.csv", header = TRUE)
taxo_data <- taxo_data[, c("observation_name", "NCBI_taxonomy")]
colnames(taxo_data) <- c("OTU", "NCBI_taxonomy")

taxo_data_split <- do.call(rbind, strsplit(as.character(taxo_data$NCBI_taxonomy), ";"))
taxo_data_split <- as.data.frame(taxo_data_split)
rownames(taxo_data_split) <- taxo_data$OTU
colnames(taxo_data_split) <- c("Kingdom", "Phylum", "Class", "Order", "Family", "Genus")
taxo_data_split <- taxo_data_split[rownames(taxo_data_split) %in% data_plot$OTU, ]

library(scales)


make_tax_colors <- function(taxo_df,
                            ref_level = "Genus",
                            levels = c("Phylum", "Class", "Order", "Family", "Genus")) {

  # Taxons du niveau de référence
  ref_taxa <- sort(unique(na.omit(taxo_df[[ref_level]])))
  n_ref <- length(ref_taxa)

  # Palette globale basée sur le niveau le plus fin
base_colors <- hue_pal(
  h = c(0, 360),
  l = 60,
  c = 110)(n_ref)

  tax_colors <- list()

  for (lvl in levels) {
    taxa <- sort(unique(na.omit(taxo_df[[lvl]])))
    n <- length(taxa)

    cols <- base_colors[seq_len(n)]
    names(cols) <- taxa

    tax_colors[[lvl]] <- cols
  }
  tax_colors
}

tax_colors <- make_tax_colors(taxo_df = taxo_data_split, ref_level = "Genus")

mat_heat <- data_plot %>%
  select(OTU, variable, value) %>%
  pivot_wider(id_cols = OTU,
              names_from = variable,
              values_from = value) %>%
  column_to_rownames("OTU") %>%
  as.matrix()

mat_heat <- as.matrix(
  data.matrix(mat_heat)
)
mat_heat

left_annot <- rowAnnotation(
  Phylum = taxo_data_split$Phylum,
  Class = taxo_data_split$Class,
  Order = taxo_data_split$Order,
  Family = taxo_data_split$Family,
  Genus = taxo_data_split$Genus,
  col = tax_colors,
  show_annotation_name = TRUE,
  annotation_width = unit(c(4, 4, 4, 4, 4), "mm")
)

file_out <- "Heatmap_Remission_complete_train.png"

taxo_order_df <- taxo_data_split[
  rownames(mat_heat),
  c("Phylum", "Class", "Order", "Family", "Genus")
]
row_order <- do.call(order, taxo_order_df)
row_labels_genus <- taxo_data_split[rownames(mat_heat), "Genus"]

png(file_out, width = 16, height = 10, units = "in", res = 300)
ht <- Heatmap(
  mat_heat,
  name = "Count",
  row_labels = row_labels_genus,
  cluster_rows = FALSE, 
  row_title = "OTUs",
  cluster_columns = FALSE,
  col = colorRampPalette(c("#ffffff","#ffc3a7","#fd9670","#fd5934","#f80d15"))(10),
  row_names_gp = gpar(fontsize = 6),       # texte plus petit
  left_annotation = left_annot,
  row_order = row_order,
  row_split = taxo_order_df$Phylum,
  cell_fun = function(j, i, x, y, width, height, fill) {
    grid.rect(x, y, width*0.5, height*0.5, gp = gpar(fill = fill, col = NA))
    val <- mat_heat[i, j]
    if(!is.na(val) && val > 0) {
      grid.text(as.character(val), x, y, gp = gpar(fontsize = 6))
    }
  },
  heatmap_width = unit(150, "mm")

)

draw(ht)
dev.off()
