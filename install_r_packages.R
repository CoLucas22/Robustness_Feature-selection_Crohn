
if (!requireNamespace("BiocManager", quietly = TRUE))
  install.packages("BiocManager")

options(repos = c(CRAN = "https://cloud.r-project.org"))

# Installer les packages Bioconductor manquants
BiocManager::install(c("ANCOMBC","ComplexHeatmap", "ALDEx2"), ask = FALSE)

install.packages(c("readxl", "coda4microbiome"))
library("devtools")
install_github("biobakery/maaslin3")

# Vérifier les installations
packages_to_check <- c("dplyr", "ggplot2", "readr", "tidyr", "readxl", 
                       "pheatmap", "tidyverse", "MASS", "DESeq2", 
                       "limma", "edgeR", "ANCOMBC", "maaslin3")

for (pkg in packages_to_check) {
  if (requireNamespace(pkg, quietly = TRUE)) {
    cat("✅", pkg, "- OK\n")
  } else {
    cat("❌", pkg, "- MANQUANT\n")
  }
}