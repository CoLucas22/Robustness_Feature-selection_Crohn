# =============================================================================
# 05_table1_cohort.R - Characteristics of the cohort (Table 1).
#
# The Total column describes all the samples of the two metadata files,
# including samples without activity label; the other columns describe each
# activity group.
#
# Inputs : PATHS$metadata_train, PATHS$metadata_test
# Outputs: tables/table1_baseline_characteristics.csv, table1_landscape.tex
# =============================================================================

source("config.R")
source("R/utils.R")
check_repository_root()
out_dir <- dir_create(PATHS$tables)

PM <- "±"      # plus-minus sign
EN_DASH <- "–"

meta_train <- read_table_rownames(PATHS$metadata_train)
meta_test <- read_table_rownames(PATHS$metadata_test)
common_columns <- intersect(colnames(meta_train), colnames(meta_test))
meta <- rbind(meta_train[, common_columns, drop = FALSE], meta_test[, common_columns, drop = FALSE])
group <- factor(meta[[PARAMS$label_column]], levels = rev(PARAMS$label_levels))   # NA = no label

continuous_vars <- c(Age = "Age (years)",
                     BMI = "BMI (kg/m²)",
                     Fecal_calprotectin = "Fecal calprotectin (µg/g)")
# TODO(author): Montreal_L4 only contains "L4" or missing values, so its
# percentage over the non-missing values is always 100%. Decide whether a
# missing value means "no L4 involvement" (percentage over all samples) or an
# unknown status.
categorical_vars <- c(Sex = "Sex, n (%)", ATCD_CHIR = "Previous surgery, n (%)",
                      Montreal_A = "Montreal A classification, n (%)",
                      Montreal_B = "Montreal B classification, n (%)",
                      Montreal_L = "Montreal L classification, n (%)",
                      Montreal_L4 = "Montreal L4, n (%)",
                      SMOKING = "Smoking status, n (%)",
                      Infliximab = "Infliximab, n (%)", Adalimumab = "Adalimumab, n (%)",
                      Golimumab = "Golimumab, n (%)", Anti_TNFalpha = "Anti-TNFα, n (%)",
                      Ustekinumab = "Ustekinumab, n (%)", Vedolizumab = "Vedolizumab, n (%)",
                      Azathioprine = "Azathioprine, n (%)", Methotrexate = "Methotrexate, n (%)")

# Columns of the table: all samples, then each activity group
subsets <- c(list(Total = rep(TRUE, nrow(meta))),
             lapply(setNames(levels(group), levels(group)), function(g) !is.na(group) & group == g))
column_names <- c("Total", sprintf("%s (N=%d)", levels(group), as.vector(table(group))))

mean_sd <- function(x) sprintf("%.1f %s %.1f", mean(x, na.rm = TRUE), PM, sd(x, na.rm = TRUE))
median_iqr <- function(x) {
  q <- quantile(x, c(0.5, 0.25, 0.75), na.rm = TRUE)
  sprintf("%.1f [%.1f%s%.1f]", q[1], q[2], EN_DASH, q[3])
}
# Percentages over the non-missing values of the column
n_pct <- function(x, category) {
  n <- sum(x == category, na.rm = TRUE)
  sprintf("%d (%.1f%%)", n, 100 * n / sum(!is.na(x)))
}

rows <- list()
add_row <- function(label, values = rep("", length(subsets)), header = FALSE) {
  rows[[length(rows) + 1]] <<- data.frame(characteristic = label, header = header,
                                          t(setNames(values, column_names)), check.names = FALSE)
}

for (var in intersect(names(continuous_vars), colnames(meta))) {
  x <- as.numeric(meta[[var]])
  add_row(continuous_vars[[var]], header = TRUE)
  add_row(paste("Mean", PM, "SD"), sapply(subsets, function(s) mean_sd(x[s])))
  add_row("Median [IQR]", sapply(subsets, function(s) median_iqr(x[s])))
}
for (var in intersect(names(categorical_vars), colnames(meta))) {
  x <- as.character(meta[[var]])
  add_row(categorical_vars[[var]], header = TRUE)
  for (category in unique(na.omit(x))) {
    add_row(category, sapply(subsets, function(s) n_pct(x[s], category)))
  }
}

table1 <- do.call(rbind, rows)
write.csv(table1, file.path(out_dir, "table1_baseline_characteristics.csv"), row.names = FALSE, fileEncoding = "UTF-8")

# ---- LaTeX version (booktabs) --------------------------------------------------------

latex_escape <- function(x) {
  x <- gsub("%", "\\\\%", x)
  x <- gsub(PM, "$\\pm$", x, fixed = TRUE)
  x <- gsub("µ", "$\\mu$", x, fixed = TRUE)
  x <- gsub("²", "$^2$", x, fixed = TRUE)
  x <- gsub("α", "$\\alpha$", x, fixed = TRUE)
  gsub(EN_DASH, "--", x, fixed = TRUE)
}
body <- vapply(seq_len(nrow(table1)), function(i) {
  label <- latex_escape(table1$characteristic[i])
  if (table1$header[i]) {
    sprintf("\\textbf{%s} %s\\\\", label, strrep("& ", length(column_names)))
  } else {
    values <- latex_escape(unlist(table1[i, column_names]))
    sprintf("\\quad %s & %s \\\\", label, paste(values, collapse = " & "))
  }
}, character(1))
latex <- c("\\begin{table}[htbp]", "\\centering",
           "\\caption{Characteristics of the cohort}", "\\label{tab:cohort}",
           sprintf("\\begin{tabular}{l%s}", strrep("c", length(column_names))), "\\toprule",
           paste0("Characteristic & ", paste(latex_escape(column_names), collapse = " & "), " \\\\"),
           "\\midrule", body, "\\bottomrule", "\\end{tabular}", "\\end{table}")
writeLines(latex, file.path(out_dir, "table1_landscape.tex"), useBytes = TRUE)

message(sprintf("Table 1: %d samples in total (%d without label), %s",
                nrow(meta), sum(is.na(group)), paste(column_names[-1], collapse = ", ")))
write_session_info("05_table1_cohort")
