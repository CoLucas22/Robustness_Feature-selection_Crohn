library(ggplot2)
library(jsonlite)


get_strong_correlated_otus <- function(dataframe,display=TRUE){

    #matrice de correlation entre les OTUs
    cor_matrix <- cor(dataframe)

    #distribution des correlations
    cor_values <- cor_matrix[upper.tri(cor_matrix)]
    #hist(cor_values, breaks = 100, main = "Distribution of OTU correlations", xlab = "Correlation coefficient", xlim = c(0.5,1), ylim = c(0, 100))

    #afficher les paires d'OTUs avec une correlation > 0.8
    high_cor_pairs <- which(cor_matrix > 0.8 & cor_matrix < 1, arr.ind = TRUE)
    high_cor_pairs_df <- data.frame(OTU1 = rownames(cor_matrix)[high_cor_pairs[,1]],
                                    OTU2 = colnames(cor_matrix)[high_cor_pairs[,2]],
                                    Correlation = cor_matrix[high_cor_pairs])
    high_cor_pairs_df <- high_cor_pairs_df[!duplicated(t(apply(high_cor_pairs_df, 1, sort))), ]

    taxo <- read.csv("../data/TAXONOMY.csv", header = TRUE)

    #récupérer les noms des OTUs
    if (display){
        cat("Strongly correlated OTU pairs (correlation > 0.8):\n")
        for (i in 1:nrow(high_cor_pairs_df)){
        otu1 <- high_cor_pairs_df$OTU1[i]
        otu2 <- high_cor_pairs_df$OTU2[i]
        taxo_otu1 <- taxo[taxo$observation_name == otu1, ]
        taxo_otu2 <- taxo[taxo$observation_name == otu2, ]
        cat(paste0(otu1, " (", taxo_otu1$NCBI_taxonomy, ") - ", otu2, " (", taxo_otu2$NCBI_taxonomy, "): ", high_cor_pairs_df$Correlation[i], "\n"))
    }
    }
    
    return(high_cor_pairs_df)
}

get_strong_correlated_pathways <- function(dataframe,display=TRUE, plotting=FALSE){
    #matrice de correlation entre les pathways
    cor_matrix <- cor(dataframe)
    #afficher les paires de pathways avec une correlation > 0.8
    high_cor_pairs <- which(cor_matrix > 0.9 & cor_matrix < 1, arr.ind = TRUE)
    high_cor_pairs_df <- data.frame(Pathway1 = rownames(cor_matrix)[high_cor_pairs[,1]],
                                    Pathway2 = colnames(cor_matrix)[high_cor_pairs[,2]],
                                    Correlation = cor_matrix[high_cor_pairs])
    high_cor_pairs_df <- high_cor_pairs_df[!duplicated(t(apply(high_cor_pairs_df, 1, sort))), ] 
    file_out = "Pathways_correlation.csv"
    if (display){
        cat("Strongly correlated Pathway pairs (correlation > 0.9):\n")
        for (i in 1:nrow(high_cor_pairs_df)){
        pathway1 <- high_cor_pairs_df$Pathway1[i]
        pathway2 <- high_cor_pairs_df$Pathway2[i]
        write(paste0(pathway1, ",", pathway2, ",", high_cor_pairs_df$Correlation[i]), file = file_out, append = TRUE, sep = ",")
    }
    }
if (plotting) {

    # Filter correlations by threshold
    cor_matrix_filtered <- cor_matrix
    cor_matrix_filtered[abs(cor_matrix_filtered) < 0.9] <- NA

    # Keep only lower triangle (remove diagonal + upper triangle)
    cor_matrix_filtered[upper.tri(cor_matrix_filtered, diag = TRUE)] <- NA

    # Remove empty rows / columns
    cor_matrix_filtered <- cor_matrix_filtered[
        rowSums(!is.na(cor_matrix_filtered)) > 0,
        colSums(!is.na(cor_matrix_filtered)) > 0
    ]

    library(reshape2)
    cor_melted <- melt(cor_matrix_filtered, na.rm = TRUE)

    ggplot(cor_melted, aes(x = Var1, y = Var2, fill = value)) +
        geom_tile() +
        scale_fill_gradient2(
            low = "blue",
            mid = "white",
            high = "red",
            limits = c(-1, 1),
            name = "Correlation"
        ) +
        theme_minimal() +
        theme(
            axis.text.x = element_text(angle = 45, hjust = 1, size = 8),
            axis.text.y = element_text(size = 8)
        ) +
        coord_fixed() +
        ggtitle("Pathway Correlation Matrix (|r| ≥ 0.9)") +
        xlab("Pathways") +
        ylab("Pathways")

    ggsave("pathway_correlation_matrix.png", width = 10, height = 8)}

    return(high_cor_pairs_df)
}


check_otu_correlation_to_Calpro <- function(consensus_otus_file, metadata_file, otus_abundance_file){
    otu_list <- read_json(consensus_otus_file, simplifyVector = TRUE)$Majority_Vote
    metadata <- read.csv(metadata_file, header = TRUE, row.names = 1)
    otus_abundance <- read.csv(otus_abundance_file, header = TRUE, row.names = 1)
    otus_abundance <- otus_abundance[,otu_list]
    metadata <- metadata[rownames(otus_abundance),]
    metadata <- metadata[!is.na(metadata$Fecal_calprotectin),]
    otus_abundance <- otus_abundance[rownames(metadata),]
    calpro_values <- metadata$Fecal_calprotectin
    correlations <- sapply(1:ncol(otus_abundance), function(i) cor(otus_abundance[,i], calpro_values, method = "spearman"))
    correlation_df <- data.frame(OTU = colnames(otus_abundance), Correlation = correlations)
    correlation_df <- correlation_df[order(abs(correlation_df$Correlation), decreasing = TRUE),]
    print(correlation_df)
}

#check_otu_correlation_to_Calpro(consensus_otus_file = "./consensus_OTUs_Remission_calpro.json", metadata_file = "./data_more/metadata_train_with_new_labels.csv", otus_abundance_file = "./data_more/otu_data_preprocessed_train_CLR_Remission.csv")


