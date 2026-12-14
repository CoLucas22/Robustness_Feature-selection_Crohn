args = commandArgs(trailingOnly=TRUE)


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

otu_clr <- read.csv(otu_file_clr, sep = ",", row.names = 1, header = TRUE)
metadata <- read.csv(metadata_file, sep = ",", row.names = 1, header = TRUE)

#match rows
common <- intersect(rownames(otu_clr), rownames(metadata))

metadata <- metadata[common, , drop = FALSE]
otu_clr <- otu_clr[common, , drop = FALSE]

otus_names <- colnames(otu_clr)

random_otu <- sample(otus_names, round(length(otus_names)*0.05), replace = FALSE)

write.csv(random_otu, file = paste0(out_folder,"/random_otus_5_percent.txt"), row.names=FALSE)


