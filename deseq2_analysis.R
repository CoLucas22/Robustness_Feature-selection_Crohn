library("DESeq2")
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

data <- read.csv(otu_file, sep = ",", row.names = 1, header = TRUE)
metadata <- read.csv(metadata_file, sep = ",", row.names = 1, header = TRUE)

#check if values are integers else round
if(!all(data == round(data))){
  data <- round(data)
}

# cat("DIMENSIONS DATA :", dim(data), "\n")
# cat("DIMENSIONS METADATA :", dim(metadata), "\n")
# cat("JE CHERCHE DES NA",sum(is.na(data)), "\n")

# # setdiff(rownames(metadata), rownames(data))
# # setdiff(rownames(data), rownames(metadata))
# cat("setdiff","\n")
# setdiff(rownames(data), rownames(metadata))

# setdiff(rownames(metadata), rownames(data))
common <- intersect(rownames(data), rownames(metadata))
metadata <- metadata[common, , drop = FALSE]
# setdiff(rownames(metadata), rownames(data))
data <- data[common, , drop = FALSE]
# all(rownames(data) == rownames(metadata))  # doit être TRUE

# cat("APRES MATCH DIMENSIONS DATA :", dim(data), "\n")
# cat("APRES MATCH DIMENSIONS METADATA :", dim(metadata), "\n")
# cat("APRES MATCH  JE CHERCHE DES NA",sum(is.na(data)), "\n")

# head(data)

colData <- data.frame(
    row.names = rownames(metadata),
    condition = metadata[[condition_column]]
)



data <- data[match(rownames(colData), rownames(data)), ]

data <- as.data.frame(t(data))

dds <- DESeqDataSetFromMatrix(
    countData = data,
    colData = colData,
    design = ~ condition
)

# Filtrer les OTUs avec peu de comptages
keep <- rowSums(counts(dds)) >= 10
#plus strict
#keep <- rowSums(counts(dds) >= 10) >= ncol(counts(dds))/2

dds <- dds[keep, ]

# ====================================
# 3. ANALYSE DIFFÉRENTIELLE
# ====================================

dds <- estimateSizeFactors(dds, type = "poscounts")
dds <- estimateDispersions(dds)
dds <- nbinomWaldTest(dds)

# Extraire les résultats
condition_levels <- levels(as.factor(metadata[[condition_column]]))
cat("Comparing conditions:", condition_levels[1], "vs", condition_levels[2], "\n")
# res <- results(dds, contrast = c("condition", "No-Severe", "Severe"))
res <- results(dds, contrast = c("condition", condition_levels[1], condition_levels[2]))


# Ordonner par p-value ajustée
resOrdered <- res[order(res$padj), ]k

# Créer un dataframe des résultats
res_df <- as.data.frame(resOrdered)
res_df$gene <- rownames(res_df)

res_df$diffexpressed <- "NO"
res_df$diffexpressed[res_df$log2FoldChange > 1 & res_df$padj < 0.05] <- "UP"
res_df$diffexpressed[res_df$log2FoldChange < -1 & res_df$padj < 0.05] <- "DOWN"

write.csv(res_df, paste0(out_folder, "/DESeq2_all_results.csv"), row.names = FALSE)

sig_genes <- subset(res_df, padj < 0.05 & abs(log2FoldChange) > 1)
sig_genes_ordered <- sig_genes[order(sig_genes$padj), ]

# Sauvegarder les gènes significatifs
write.csv(sig_genes_ordered, paste0(out_folder, "/significant_genes.csv"), row.names = FALSE)