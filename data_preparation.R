library(readxl)
set.seed(123)

RANDOM_values_per_col = FALSE
# args = commandArgs(trailingOnly=TRUE)


# # test if there is at least one argument: if not, return an error
# if (length(args)==0) {
#   stop("At least one argument must be supplied (input file).n", call.=FALSE)
# } else {
#     otu_file <- args[1]
#     metadata_file <- args[2]
#     prevalence_threshold <- as.numeric(args[3])
#     variance_percentage_threshold <- as.numeric(args[4])
#     Num_of_runs <- as.numeric(args[5])
#     }


open_files <- function(otu, metadata){
    if ("csv" %in% tools::file_ext(otu)){
        data <- read.csv(otu, sep = ",", header = TRUE)
    } else{
        data <- read.csv(otu, sep = "\t", header = TRUE)
    }

    data <- as.data.frame(t(data))
    colnames(data) <- data[1, ]
    data <- data[-1, ]
    #all columns as numeric
    data[] <- lapply(data, function(x) as.numeric(as.character(x)))
    # summary(data)

    metadata <- as.data.frame(read_excel(metadata))
    colnames(metadata)[1] <- "SampleXID"
    rownames(metadata) <- metadata$SampleXID
    metadata <- metadata[, -c(1,3,4,15)]
    colnames(metadata) <- gsub(" ", "_", colnames(metadata))
    metadata$Categorie_3GROUPES <- as.factor(metadata$Categorie_3GROUPES)
    metadata$ATCD_CHIR <- as.factor(metadata$ATCD_CHIR)
    metadata$BMI <- as.numeric(metadata$BMI)
    metadata$Age <- as.numeric(metadata$Age)
    metadata$Sex <- as.factor(metadata$Sex)
    metadata$SMOKING <- as.factor(metadata$SMOKING)
    metadata$Montreal_A <- as.factor(metadata$Montreal_A)
    metadata$Montreal_L <- as.factor(metadata$Montreal_L)
    metadata$Montreal_L4 <- as.factor(metadata$Montreal_L4)
    metadata$Montreal_B <- as.factor(metadata$Montreal_B)
    metadata$Fecal_calprotectin <- as.numeric(metadata$Fecal_calprotectin)
    metadata$Infliximab <- as.factor(metadata$Infliximab)
    metadata$Adalimumab <- as.factor(metadata$Adalimumab)
    metadata$Golimumab <- as.factor(metadata$Golimumab)
    metadata$`Anti-TFNalpha` <- as.factor(metadata$`Anti-TFNalpha`)
    metadata$Vedolizumab <- as.factor(metadata$Vedolizumab)
    metadata$Ustekinumab <- as.factor(metadata$Ustekinumab)
    metadata$Azathioprine <- as.factor(metadata$Azathioprine)
    metadata$Methotrexate <- as.factor(metadata$Methotrexate)

    #replace NA values
    # metadata$BMI[is.na(metadata$BMI)] <- median(metadata$BMI, na.rm = TRUE)
    # metadata$Fecal_calprotectin[is.na(metadata$Fecal_calprotectin)] <- median(metadata$Fecal_calprotectin, na.rm = TRUE)

    rownames(metadata)[rownames(metadata)=="300732573_S51"] = "X300732573_S51"
    # summary(metadata)

    levels(metadata$Categorie_3GROUPES) <- c("Active", "Remission", "Active")

    #levels(metadata$Categorie_3GROUPES) <- c("No-Severe", "No-Severe", "Severe")

    #metadata$`Anti-TFNalpha` to metadata$Anti_TNFalpha
    colnames(metadata)[colnames(metadata) == "Anti-TFNalpha"] <- "Anti_TNFalpha"
    return(list(data=data, metadata=metadata))
}


preprocess_otu_data <- function(data, prevalence_threshold = 0.1, top_number_of_otus_to_keep = 50, CLR_transform = TRUE){
    # Remove low prevalence features
    prevalence <- colSums(data > 0) / nrow(data)
    print(prevalence)
    data <- data[, prevalence >= prevalence_threshold]

    # CLR transformation
    if (CLR_transform) {
        library(compositions)
        # Convert to relative abundance
        data <- data / rowSums(data)
        # Add pseudocount and apply CLR
        data <- as.data.frame(clr(acomp(data + 1e-6)))
    }


    # keep
    variances <- apply(data, 2, var)
    ### AJOUTER LA DIVISIION PAR LA MOYENNE DE LA VARIANCE
    variances <- variances / mean(variances)
    top_x_variances_to_keep <- min(top_number_of_otus_to_keep, ncol(data))
    data <- data[, order(variances, decreasing = TRUE)[1:top_x_variances_to_keep]]


    return(data)
}


otu_file =  "../data/taxon_abundance_383patients_567ech_rms.tsv"
pathway_file = "../data/pathway_profile.csv"
metadata_file = "../data/Metadata_Crohn_567_TOUTES_VARIABLES.xlsx"
prevalence_threshold = 0.20
#variance_top_threshold = 200
Num_of_runs = 10

result <- open_files(pathway_file, metadata_file)
data <- result$data
metadata <- result$metadata

variance_top_threshold <- round(ncol(data)*0.4)


# #compter les NA dans data
# na_count <- sum(is.na(data))
# cat("Number of NA values in data:", na_count, "\n")

#train_indexes <- sample(seq_len(nrow(data)), size = 0.8 * nrow(data), replace=FALSE)
train_indexes <- rownames(read.csv("./data_more/metadata_train_with_new_labels.csv", row.names = 1))
test_indexes <- rownames(read.csv("./data_more/metadata_test_with_new_labels.csv", row.names = 1))


data_train <- data[rownames(data) %in% train_indexes, ]

cat("base", dim(data_train), "\n")

data_train_CLR <- preprocess_otu_data(data_train, prevalence_threshold = prevalence_threshold, top_number_of_otus_to_keep = variance_top_threshold, CLR_transform = TRUE)
cat("DIMENSION CLR",dim(data_train_CLR),"\n")

if ("OTU" %in% colnames(data_train_CLR)[1]){
    data_train_CLR <- data_train_CLR[, order(as.numeric(gsub("OTU_", "", colnames(data_train_CLR))))]
    cat("DIMENSION CLR",dim(data_train_CLR),"\n")
}


data_train <- data_train[, colnames(data_train) %in% colnames(data_train_CLR)]

dim(data_train)



if ("OTU" %in% colnames(data_train)[1]){
    data_train <- data_train[, order(as.numeric(gsub("OTU_", "", colnames(data_train))))]
    cat("DIMENSION",dim(data_train),"\n")
}
data_train






source("correlation_otu.R")
if ("OTU_1" %in% colnames(data_train)[1]){
    strongly_correlated_otus <- get_strong_correlated_otus(data_train, display=TRUE)
} else {
    strongly_correlated_pathways <- get_strong_correlated_pathways(data_train, display=TRUE, plotting=TRUE)
    source("reseau_correlation.R")
    representative <- graph_correlation(strongly_correlated_pathways)
    #keep strongly correlated pathways for clustering
    data_cluster <- data_train[, !colnames(data_train) %in% unique(c(strongly_correlated_pathways$Pathway1, strongly_correlated_pathways$Pathway2))]
    data_cluster_representative <- data_train[, colnames(data_train) %in% representative]
    data_cluster <- cbind(data_cluster, data_cluster_representative)


    # pathway_mat <- as.matrix(data_cluster)
    # pathway_mat_t <- t(pathway_mat)
    # dist_pathways <- dist(pathway_mat_t, method = "euclidean")
    # hc_pathways <- hclust(dist_pathways, method = "ward.D2")
    # cor_mat <- cor(pathway_mat_t, method = "spearman")

    # plot(hc_pathways, cex = 0.6, main = "Clustering des pathways basé sur l'abondance")
    # clusters <- cutree(hc_pathways, k = 5)  # à ajuster
    # cluster_df <- data.frame(
    # Pathway = names(clusters),
    # Cluster = clusters
    # )

    # strongly_correlated_pathways$Cluster1 <-
    # cluster_df$Cluster[match(strongly_correlated_pathways$Pathway1,
    #                         cluster_df$Pathway)]

    # strongly_correlated_pathways$Cluster2 <-
    # cluster_df$Cluster[match(strongly_correlated_pathways$Pathway2,
    #                         cluster_df$Pathway)]
    # print(table(
    # SameCluster = strongly_correlated_pathways$Cluster1 ==
    #                 strongly_correlated_pathways$Cluster2))
    # print(aggregate(
    # abs(Correlation) ~ I(Cluster1 == Cluster2),
    # data = strongly_correlated_pathways,
    # FUN = mean
    # ))

    # summary(cor_mat[upper.tri(cor_mat)])
    # library(ComplexHeatmap)

    # Heatmap(
    # cor_mat,
    # name = "|Spearman|",
    # cluster_rows = TRUE,
    # cluster_columns = TRUE,
    # row_split = 5,
    # column_split = 5,
    # show_row_names = FALSE,
    # show_column_names = FALSE,
    # )
}


# pca_pathways <- prcomp(t(pathway_mat), scale. = FALSE)

# pca_df <- data.frame(
#   PC1 = pca_pathways$x[,1],
#   PC2 = pca_pathways$x[,2],
#   Cluster = factor(clusters)
# )

# library(ggplot2)

# ggplot(pca_df, aes(PC1, PC2, color = Cluster)) +
#   geom_point(size = 3) +
#   theme_minimal()

data_train <- data_train[, colnames(data_train) %in% colnames(data_cluster)]
data_train_CLR <- data_train_CLR[, colnames(data_train_CLR) %in% colnames(data_cluster)]

dim(data_train)

write.csv(data_train, file = "data_more/pathways_data_preprocessed_train_Remission.csv", row.names = TRUE)
write.csv(data_train_CLR, file = "data_more/pathways_data_preprocessed_train_CLR_Remission.csv", row.names = TRUE)

for (run in 1:10){
    folder = paste0("./data_more/subsampled_data_run_", run)
    file = paste0(folder, "/otu_data_reduced_CLR.csv")
    samples = rownames(read.csv(file, row.names = 1))
    data_train_subset = data_train[rownames(data_train) %in% samples, ]
    data_train_subset
    data_train_CLR_subset = data_train_CLR[rownames(data_train_CLR) %in% samples, ]
    write.csv(data_train_subset, file = paste0(folder, "/pathways_data_reduced.csv"), row.names = TRUE)
    write.csv(data_train_CLR_subset, file = paste0(folder, "/pathways_data_reduced_CLR.csv"), row.names = TRUE)
}





#remove one of each pair of strongly correlated OTUs from data_train and data_train_CLR
# otus_to_remove <- unique(strongly_correlated_otus$OTU2)
# otus_to_remove
# data_train <- data_train[, !colnames(data_train) %in% otus_to_remove]
# data_tr=)
#write.csv(data_test, file = "data/otu_data_test.csv", row.names = TRUE)

data_test <- data[test_indexes %in% rownames(data), ]
data_test <- data_test[, colnames(data_test) %in% colnames(data_train)]
write.csv(data_test, file = "data_more/pathways_data_test_Remission.csv", row.names = TRUE)

data_test[1:5,1:5]

data_test_CLR <- preprocess_otu_data(data_test, prevalence_threshold = 0, top_number_of_otus_to_keep = ncol(data), CLR_transform = TRUE)
data_test_CLR <- data_test_CLR[, colnames(data_train_CLR)]
colnames(data_test_CLR) == colnames(data_train_CLR)
data_test_CLR <- data_test_CLR[, order(as.numeric(gsub("OTU_", "", colnames(data_test_CLR))))]
colnames(data_test_CLR) == colnames(data_train_CLR)
length(colnames(data_test_CLR))
length(colnames(data_train_CLR))
cat("DIMENSION TEST CLR",dim(data_test_CLR),"\n")


if ("OTU" %in% colnames(data_train)[1]){
    write.csv(data_test_CLR, file = "data_more/otu_data_preprocessed_test_CLR_Remission.csv", row.names = TRUE)

} else {
    write.csv(data_test_CLR, file = "data_more/pathways_data_preprocessed_test_CLR_Remission.csv", row.names = TRUE)
}






cat("Train and test created \n")













source("subsampling.R")
seeds = 1:Num_of_runs
cat("Number of features after preprocessing:", ncol(data_train), "\n")

reduced_datasets <- list()
reduced_datasets_CLR <- list()

if (RANDOM_values_per_col){
    prefix <- "data_shuffled/subsampled_data_run_"
} else {
    prefix <- "data_more/subsampled_data_run_"
}


cat("Starting subsampling \n")
for (i in seeds){
    cat("Subsampling run:", i, "\n")
    dir.create(paste0(prefix, i), showWarnings = FALSE)
    cat("Created directory:", paste0(prefix, i), "\n")
    data_reduced <- subsampling(data_train,  seed = i)
    data_reduced_CLR <- subsampling(data_train_CLR, seed = i)

    reduced_datasets[[i]] <- data_reduced
    reduced_datasets_CLR[[i]] <- data_reduced_CLR

    cat("Subsampled dataset dimensions:", dim(data_reduced), "\n")
    cat("Subsampled CLR dataset dimensions:", dim(data_reduced_CLR), "\n")

    # OTUs <- c("1", "6", "15", "19", "59")

    # #duplicate these OTUs to OTU_X_DUP in data_reduced and data_reduced_CLR and shuffle all values in these new columns
    # for (otu in OTUs){
    #     otu_col <- paste0("OTU_", otu)
    #     otu_dup_col <- paste0(otu_col, "_DUP")
    #     data_reduced[[otu_dup_col]] <- sample(data_reduced[[otu_col]])
    #     data_reduced_CLR[[otu_dup_col]] <- sample(data_reduced_CLR[[otu_col]])
    # }

    write.csv(data_reduced_CLR, file = paste0(prefix, i, "/otu_data_reduced_CLR.csv"), row.names = TRUE)
    write.csv(data_reduced, file = paste0(prefix, i, "/otu_data_reduced.csv"), row.names = TRUE)


    #passer en relative abundance pour GDMicro
    # otu_cols <- setdiff(colnames(data_reduced), c("class", "disease", "study", "subject_id"))
    # (otu_cols)

    # # Conversion en abondance relative UNIQUEMENT sur les colonnes OTU
    # data_reduced_rel <- data_reduced
    # data_reduced_rel[, otu_cols] <- data_reduced[, otu_cols] / rowSums(data_reduced[, otu_cols])

    # data_reduced_rel_TNF <- data_reduced
    # data_reduced_rel_TNF[, otu_cols] <- data_reduced[, otu_cols] / rowSums(data_reduced[, otu_cols])

    # cat("Converted to relative abundance \n")
    # #add columns class	disease	study
    # data_reduced_rel$class <- "train"
    # data_reduced_rel_TNF$class <- "train"
    # #make the last rown class as test
    # data_reduced_rel[nrow(data_reduced_rel), "class"] <- "test"
    # data_reduced_rel_TNF[nrow(data_reduced_rel_TNF), "class"] <- "test"
    # cat("Added class column \n")

    # data_reduced_rel$disease <- metadata[rownames(data_reduced_rel), "Categorie_3GROUPES"]
    # #data_reduced_rel$disease <- ifelse(data_reduced_rel$disease == "Severe", "IBD", "healthy")
    # data_reduced_rel$disease <- ifelse(data_reduced_rel$disease == "Active", "IBD", "healthy")

    # data_reduced_rel$study <- "Own"
    # cat("Added study column \n")
    
    # data_reduced_rel_TNF$disease <- metadata[rownames(data_reduced_rel_TNF), "Anti_TNFalpha"]
    # data_reduced_rel_TNF$disease <- ifelse(data_reduced_rel_TNF$disease == "OUI", "IBD", "healthy")
    # data_reduced_rel_TNF$disease <- ifelse(data_reduced_rel_TNF$disease == "Active", "IBD", "healthy")
    # data_reduced_rel_TNF$study <- "Own"
    # cat("Added disease and study columns \n")
    
    # # put rownames as a col named subject_id
    # data_reduced_rel$subject_id <- rownames(data_reduced_rel)
    # data_reduced_rel_TNF$subject_id <- rownames(data_reduced_rel_TNF)
    # cat("Renamed first column to subject_id \n")
    # #reorder columns to have subject_id, class, disease, study at the beginning
    # data_reduced_rel <- data_reduced_rel[, c("subject_id", "class", "disease", "study", setdiff(colnames(data_reduced_rel), c("subject_id", "class", "disease", "study")))]
    # data_reduced_rel_TNF <- data_reduced_rel_TNF[, c("subject_id", "class", "disease", "study", setdiff(colnames(data_reduced_rel_TNF), c("subject_id", "class", "disease", "study")))]
    # cat("Reordered columns \n")

    # write.csv(data_reduced_rel, file = paste0(prefix, i, "/otu_data_reduced_rel_abundance_GDMicro.csv"), row.names = FALSE, quote=FALSE)
    # write.csv(data_reduced_rel_TNF, file = paste0(prefix, i, "/otu_data_reduced_rel_abundance_GDMicro_TNF.csv"), row.names = FALSE, quote=FALSE)
    cat("Saved relative abundance datasets \n")

}

all_features <- unique(unlist(lapply(reduced_datasets, rownames)))
presence_matrix <- matrix(0, nrow = length(all_features), ncol = 10)
rownames(presence_matrix) <- all_features
colnames(presence_matrix) <- paste0("Dataset", 1:10)

for(i in 1:10) {
    features <- rownames(reduced_datasets[[i]])
    presence_matrix[features, i] <- 1
}

# Ajouter l'union des 10 datasets comme 11eme colonne
# Convertir le booléen en numérique (0/1)
union_col <- as.integer(rowSums(presence_matrix) > 0)
presence_matrix <- cbind(presence_matrix, Union = union_col)

# Heatmap

# library(pheatmap)


# png("feature_presence_heatmap.png", width = 800, height = 600)

# pheatmap(presence_matrix,
#          cluster_rows = TRUE,
#          cluster_cols = FALSE,
#          color = colorRampPalette(c("lightgrey", "steelblue"))(2),
#          main = "Feature Presence Across Datasets",
#          legend_breaks = c(0, 1),
#          legend_labels = c("Absent", "Present"),
#          show_rownames = FALSE)

# dev.off()

# data_juliette <- data_train_CLR
# colnames(data_juliette)

# data_juliette$Condition <- metadata[rownames(data_juliette), "Categorie_3GROUPES"]
# #passer condition en premier colonne
# data_juliette <- data_juliette[, c("Condition", setdiff(colnames(data_juliette), "Condition"))]
# write.csv(data_juliette, file = "data/otu_data_preprocessed_juliette.csv", row.names = TRUE)



metadata_train <- metadata[match(rownames(data_train), rownames(metadata)), ]
metadata_test <- metadata[match(rownames(data_test), rownames(metadata)), ]

if (RANDOM_values_per_col) {write.csv(data_train, file = "data_shuffled/otu_data_preprocessed_train_Remission.csv", row.names = TRUE)
write.csv(data_train_CLR, file = "data_shuffled/otu_data_preprocessed_train_CLR_Remission.csv", row.names = TRUE)
write.csv(metadata_train, file = "data_shuffled/metadata_preprocessed_train_Remission.csv", row.names = TRUE)
write.csv(data_test, file = "data_shuffled/otu_data_preprocessed_test_Remission.csv", row.names = TRUE)
write.csv(metadata_test, file = "data_shuffled/metadata_preprocessed_test_Remission.csv", row.names = TRUE)
} else {
    write.csv(data_train, file = "data_more/otu_data_preprocessed_train_Remission.csv", row.names = TRUE)
    write.csv(data_train_CLR, file = "data_more/otu_data_preprocessed_train_CLR_Remission.csv", row.names = TRUE)
    write.csv(metadata_train, file = "data_more/metadata_preprocessed_train_Remission.csv", row.names = TRUE)
    write.csv(data_test, file = "data_more/otu_data_preprocessed_test_Remission.csv", row.names = TRUE)
    write.csv(metadata_test, file = "data_more/metadata_preprocessed_test_Remission.csv", row.names = TRUE)
}
cat("Data preprocessing completed \n")
