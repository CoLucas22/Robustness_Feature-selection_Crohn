# =============================================================================
# install.R - Installs the R packages used by the analysis.
#
# The results of the article were obtained with R 4.4, Bioconductor 3.20
# (DESeq2 1.46.0, ANCOMBC 2.8.1, ALDEx2 1.38.0), MaAsLin3 0.99.16 and MASS 7.3-64.
# The exact versions used by each step are written to results/session_info/.
# =============================================================================

options(repos = c(CRAN = "https://cloud.r-project.org"))
BIOC_VERSION <- "3.20"   # Bioconductor release used for the article (requires R 4.4)

cran_packages <- c("MASS", "ggplot2", "ggrepel", "scales", "circlize", "jsonlite",
                   "knitr", "xml2", "readxl", "pROC", "stabm", "irr", "ComplexUpset",
                   "ggVennDiagram", "BiocManager", "remotes")
bioc_packages <- c("DESeq2", "ANCOMBC", "ALDEx2", "ComplexHeatmap")

missing_cran <- setdiff(cran_packages, rownames(installed.packages()))
if (length(missing_cran) > 0) install.packages(missing_cran)

r_version <- paste(R.version$major, strsplit(R.version$minor, ".", fixed = TRUE)[[1]][1], sep = ".")
if (r_version == "4.4") {
  BiocManager::install(bioc_packages, version = BIOC_VERSION, ask = FALSE, update = FALSE)
} else {
  warning(sprintf("R %s: Bioconductor %s requires R 4.4; the current Bioconductor release is installed, ",
                  r_version, BIOC_VERSION),
          "so package versions may differ from those of the article.", call. = FALSE)
  BiocManager::install(bioc_packages, ask = FALSE, update = FALSE)
}

# MaAsLin3, version used in the article (GitHub tag)
remotes::install_github("biobakery/maaslin3@0.99.16", upgrade = "never")

all_packages <- c(cran_packages, bioc_packages, "maaslin3")
missing <- all_packages[!vapply(all_packages, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing) > 0) {
  stop("Packages not installed: ", paste(missing, collapse = ", "), call. = FALSE)
}
message("All packages are installed.")
