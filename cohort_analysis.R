metadata_file <-"./data_more/metadata_train_with_new_labels.csv"
metadata_test_file <- "./data_more/metadata_test_with_new_labels.csv"
metadata <- read.csv(metadata_file, row.names = 1)
metadata_test <- read.csv(metadata_test_file, row.names = 1)
all_metadata <- rbind(metadata, metadata_test)

colnames(metadata)

# Publication-ready Table 1 function for cohort characteristics
create_table1 <- function(data, group_var = "Categorie_3GROUPES", 
                         output_format = "dataframe") {
  
  require(dplyr)
  require(tidyr)
  
  # Define variable labels for publication
  var_labels <- list(
    "Sex" = "Sex, n (%)",
    "Age" = "Age (years)",
    "BMI" = "BMI (kg/m²)",
    "ATCD_CHIR" = "Previous surgery, n (%)",
    "Montreal_A" = "Montreal A classification, n (%)",
    "Montreal_B" = "Montreal B classification, n (%)",
    "Montreal_L" = "Montreal L classification, n (%)",
    "Montreal_L4" = "Montreal L4, n (%)",
    "SMOKING" = "Smoking status, n (%)",
    "Fecal_calprotectin" = "Fecal calprotectin (μg/g)",
    "Infliximab" = "Infliximab, n (%)",
    "Adalimumab" = "Adalimumab, n (%)",
    "Golimumab" = "Golimumab, n (%)",
    "Anti_TNFalpha" = "Anti-TNFα, n (%)",
    "Ustekinumab" = "Ustekinumab, n (%)",
    "Vedolizumab" = "Vedolizumab, n (%)",
    "Azathioprine" = "Azathioprine, n (%)",
    "Methotrexate" = "Methotrexate, n (%)"
  )
  
  # Define continuous vs categorical variables
  continuous_vars <- c("Age", "BMI", "Fecal_calprotectin")
  categorical_vars <- setdiff(names(var_labels), continuous_vars)
  
  # Get group levels
  groups <- unique(data[[group_var]])
  groups <- groups[!is.na(groups)]
  n_groups <- length(groups)
  
  # Initialize results list
  results <- list()
  
  # Calculate N for each group
  group_n <- data %>%
    group_by(!!sym(group_var)) %>%
    summarise(n = n(), .groups = "drop")
  
  # Function to create header with N
  create_header <- function() {
    header <- c("Characteristic", "Total")
    for (g in groups) {
      n <- group_n$n[group_n[[group_var]] == g]
      header <- c(header, paste0(g, " (N=", n, ")"))
    }
    return(header)
  }
  
  # Process continuous variables
  for (var in continuous_vars) {
    if (!var %in% names(data)) next
    
    row_data <- c(var_labels[[var]], "")
    
    # Total
    total_mean <- mean(data[[var]], na.rm = TRUE)
    total_sd <- sd(data[[var]], na.rm = TRUE)
    total_median <- median(data[[var]], na.rm = TRUE)
    total_q1 <- quantile(data[[var]], 0.25, na.rm = TRUE)
    total_q3 <- quantile(data[[var]], 0.75, na.rm = TRUE)
    
    # By group
    for (g in groups) {
      group_data <- data %>% filter(!!sym(group_var) == g)
      mean_val <- mean(group_data[[var]], na.rm = TRUE)
      sd_val <- sd(group_data[[var]], na.rm = TRUE)
      median_val <- median(group_data[[var]], na.rm = TRUE)
      q1_val <- quantile(group_data[[var]], 0.25, na.rm = TRUE)
      q3_val <- quantile(group_data[[var]], 0.75, na.rm = TRUE)
      
      row_data <- c(row_data, sprintf("%.1f ± %.1f", mean_val, sd_val))
    }
    
    # Add mean±SD row
    results[[length(results) + 1]] <- c(paste0("  Mean ± SD"), 
                                        sprintf("%.1f ± %.1f", total_mean, total_sd),
                                        row_data[3:length(row_data)])
    
    # Calculate median and IQR for each group
    median_row <- c(paste0("  Median [IQR]"), 
                   sprintf("%.1f [%.1f-%.1f]", total_median, total_q1, total_q3))
    
    for (g in groups) {
      group_data <- data %>% filter(!!sym(group_var) == g)
      median_val <- median(group_data[[var]], na.rm = TRUE)
      q1_val <- quantile(group_data[[var]], 0.25, na.rm = TRUE)
      q3_val <- quantile(group_data[[var]], 0.75, na.rm = TRUE)
      median_row <- c(median_row, sprintf("%.1f [%.1f-%.1f]", median_val, q1_val, q3_val))
    }
    
    results[[length(results) + 1]] <- median_row
  }
  
  # Process categorical variables
  for (var in categorical_vars) {
    if (!var %in% names(data)) next
    
    # Add variable name header
    results[[length(results) + 1]] <- c(var_labels[[var]], rep("", n_groups + 1))
    
    # Get unique categories
    categories <- unique(data[[var]])
    categories <- categories[!is.na(categories)]
    
    for (cat in categories) {
      row_data <- c(paste0("  ", cat), "")
      
      # Total
      total_n <- sum(data[[var]] == cat, na.rm = TRUE)
      total_pct <- total_n / sum(!is.na(data[[var]])) * 100
      row_data[2] <- sprintf("%d (%.1f%%)", total_n, total_pct)
      
      # By group
      for (g in groups) {
        group_data <- data %>% filter(!!sym(group_var) == g)
        n <- sum(group_data[[var]] == cat, na.rm = TRUE)
        pct <- n / sum(!is.na(group_data[[var]])) * 100
        row_data <- c(row_data, sprintf("%d (%.1f%%)", n, pct))
      }
      
      results[[length(results) + 1]] <- row_data
    }
  }
  
  # Convert to data frame
  table1 <- do.call(rbind, results) %>% as.data.frame()
  colnames(table1) <- create_header()
  
  # Output based on format
  if (output_format == "kable") {
    require(knitr)
    return(kable(table1, align = c("l", rep("c", ncol(table1) - 1))))
  } else if (output_format == "gt") {
    require(gt)
    return(gt(table1) %>%
             tab_header(title = "Table 1. Baseline Characteristics of Study Population") %>%
             cols_align(align = "center", columns = -1) %>%
             cols_align(align = "left", columns = 1))
  } else if (output_format == "flextable") {
    require(flextable)
    ft <- flextable(table1) %>%
      set_header_labels(Characteristic = "Characteristic") %>%
      align(align = "center", part = "all") %>%
      align(j = 1, align = "left", part = "all") %>%
      bold(part = "header") %>%
      autofit()
    return(ft)
  } else {
    return(table1)
  }
}

# Usage examples:
table1 <- create_table1(all_metadata, group_var = "Categorie_3GROUPES")
# 
# For knitr/rmarkdown
# create_table1(metadata, output_format = "kable")
# 
# # For gt package (beautiful HTML tables)
# create_table1(metadata, output_format = "gt")
# 
# # For Word/PowerPoint via flextable
# create_table1(metadata, output_format = "flextable")
# 
# # Export to CSV
write.csv(table1, "table1_baseline_characteristics.csv", row.names = FALSE)

table1_to_latex <- function(data, group_var = "Categorie_3GROUPES", 
                           caption = "Baseline Characteristics of Study Population",
                           label = "tab:baseline",
                           booktabs = TRUE,
                           landscape = FALSE,
                           output_file = NULL) {
  require(dplyr)
  require(tidyr)
    
    # Define variable labels for publication
    var_labels <- list(
        "Sex" = "Sex, n (\\%)",
        "Age" = "Age (years)",
        "BMI" = "BMI (kg/m²)",
        "ATCD_CHIR" = "Previous surgery, n (\\%)",
        "Montreal_A" = "Montreal A classification, n (\\%)",
        "Montreal_B" = "Montreal B classification, n (\\%)",
        "Montreal_L" = "Montreal L classification, n (\\%)",
        "Montreal_L4" = "Montreal L4, n (\\%)",
        "SMOKING" = "Smoking status, n (\\%)",
        "Fecal_calprotectin" = "Fecal calprotectin ($\\mu$g/g)",
        "Infliximab" = "Infliximab, n (\\%)",
        "Adalimumab" = "Adalimumab, n (\\%)",
        "Golimumab" = "Golimumab, n (\\%)",
        "Anti_TNFalpha" = "Anti-TNF$\\alpha$, n (\\%)",
        "Ustekinumab" = "Ustekinumab, n (\\%)",
        "Vedolizumab" = "Vedolizumab, n (\\%)",
        "Azathioprine" = "Azathioprine, n (\\%)",
        "Methotrexate" = "Methotrexate, n (\\%)"
    )

    # Define continuous vs categorical variables
    continuous_vars <- c("Age", "BMI", "Fecal_calprotectin")
    categorical_vars <- setdiff(names(var_labels), continuous_vars)

    # Get group levels
    groups <- unique(data[[group_var]])
    groups <- groups[!is.na(groups)]
    n_groups <- length(groups)

    # Calculate N for each group
    group_n <- data %>%
    group_by(!!sym(group_var)) %>%
    summarise(n = n(), .groups = "drop")

    # Start building LaTeX code
    latex_lines <- c()

    # Add landscape if requested
    if (landscape) {
    latex_lines <- c(latex_lines, "\\begin{landscape}")
    }

    # Table environment
    latex_lines <- c(latex_lines, "\\begin{table}[htbp]")
    latex_lines <- c(latex_lines, "\\centering")
    latex_lines <- c(latex_lines, paste0("\\caption{", caption, "}"))
    latex_lines <- c(latex_lines, paste0("\\label{", label, "}"))

    # Column specification
    n_cols <- n_groups + 2  # Characteristic + Total + Groups
    col_spec <- paste0("l", paste(rep("c", n_cols - 1), collapse = ""))

    if (booktabs) {
    latex_lines <- c(latex_lines, paste0("\\begin{tabular}{", col_spec, "}"))
    latex_lines <- c(latex_lines, "\\toprule")
    } else {
    latex_lines <- c(latex_lines, paste0("\\begin{tabular}{|", 
                                        gsub("", "|", col_spec), "||}"))
    latex_lines <- c(latex_lines, "\\hline")
    }

    # Header row
    header <- c("Characteristic", "Total")
    for (i in seq_along(groups)) {
    g <- groups[i]
    n <- group_n$n[group_n[[group_var]] == g]
    header <- c(header, paste0(g, " (N=", n, ")"))
    }
    header_line <- paste(header, collapse = " & ")
    latex_lines <- c(latex_lines, paste0(header_line, " \\\\"))

    if (booktabs) {
    latex_lines <- c(latex_lines, "\\midrule")
    } else {
    latex_lines <- c(latex_lines, "\\hline")
    }

    # Process continuous variables
    for (var in continuous_vars) {
    if (!var %in% names(data)) next

    # Variable name (bolded)
    latex_lines <- c(latex_lines, paste0("\\textbf{", var_labels[[var]], "} & & ",
                                        paste(rep("", n_groups), collapse = " & "), " \\\\"))

    # Mean ± SD row
    total_mean <- mean(data[[var]], na.rm = TRUE)
    total_sd <- sd(data[[var]], na.rm = TRUE)

    mean_row <- c("\\quad Mean $\\pm$ SD", 
                    sprintf("%.1f $\\pm$ %.1f", total_mean, total_sd))

    for (g in groups) {
        group_data <- data %>% filter(!!sym(group_var) == g)
        mean_val <- mean(group_data[[var]], na.rm = TRUE)
        sd_val <- sd(group_data[[var]], na.rm = TRUE)
        mean_row <- c(mean_row, sprintf("%.1f $\\pm$ %.1f", mean_val, sd_val))
    }

    latex_lines <- c(latex_lines, paste(mean_row, collapse = " & "), " \\\\")

    # Median [IQR] row
    total_median <- median(data[[var]], na.rm = TRUE)
    total_q1 <- quantile(data[[var]], 0.25, na.rm = TRUE)
    total_q3 <- quantile(data[[var]], 0.75, na.rm = TRUE)

    median_row <- c("\\quad Median [IQR]", 
                    sprintf("%.1f [%.1f--%.1f]", total_median, total_q1, total_q3))

    for (g in groups) {
        group_data <- data %>% filter(!!sym(group_var) == g)
        median_val <- median(group_data[[var]], na.rm = TRUE)
        q1_val <- quantile(group_data[[var]], 0.25, na.rm = TRUE)
        q3_val <- quantile(group_data[[var]], 0.75, na.rm = TRUE)
        median_row <- c(median_row, sprintf("%.1f [%.1f--%.1f]", median_val, q1_val, q3_val))
    }

    latex_lines <- c(latex_lines, paste(median_row, collapse = " & "), " \\\\")
    }

    # Process categorical variables
    for (var in categorical_vars) {
    if (!var %in% names(data)) next

    # Variable name (bolded)
    latex_lines <- c(latex_lines, paste0("\\textbf{", var_labels[[var]], "} & & ",
                                        paste(rep("", n_groups), collapse = " & "), " \\\\"))

    # Get unique categories
    categories <- unique(data[[var]])
    categories <- categories[!is.na(categories)]

    for (cat in categories) {
        row_data <- c(paste0("\\quad ", cat), "")
        
        # Total
        total_n <- sum(data[[var]] == cat, na.rm = TRUE)
        total_pct <- total_n / sum(!is.na(data[[var]])) * 100
        row_data[2] <- sprintf("%d (%.1f\\%%)", total_n, total_pct)
        
        # By group
        for (g in groups) {
        group_data <- data %>% filter(!!sym(group_var) == g)
        n <- sum(group_data[[var]] == cat, na.rm = TRUE)
        pct <- n / sum(!is.na(group_data[[var]])) * 100
        row_data <- c(row_data, sprintf("%d (%.1f\\%%)", n, pct))
        }
        
        latex_lines <- c(latex_lines, paste(row_data, collapse = " & "), " \\\\")
    }
    }

    # Close table
    if (booktabs) {
    latex_lines <- c(latex_lines, "\\bottomrule")
    } else {
    latex_lines <- c(latex_lines, "\\hline")
    }

    latex_lines <- c(latex_lines, "\\end{tabular}")
    latex_lines <- c(latex_lines, "\\end{table}")

    if (landscape) {
    latex_lines <- c(latex_lines, "\\end{landscape}")
    }

    # Combine all lines
    latex_code <- paste(latex_lines, collapse = "\n")

    # Write to file if specified
    if (!is.null(output_file)) {
    # Add necessary LaTeX packages info at the top of file
    preamble <- paste(
        "% Required LaTeX packages:",
        "% \\usepackage{booktabs}  % for professional tables",
        "% \\usepackage{pdflscape} % for landscape (if used)",
        "% \\usepackage{array}     % for better column formatting",
        "",
        sep = "\n"
    )
    writeLines(paste0(preamble, latex_code), output_file)
    cat("LaTeX code written to:", output_file, "\n")
    }

    # Return the LaTeX code
    return(latex_code)
    }

    # Alternative: Use existing packages
    table1_to_latex_simple <- function(table1_df, 
                                    caption = "Baseline Characteristics",
                                    label = "tab:baseline",
                                    output_file = NULL) {
    require(xtable)

    xt <- xtable(table1_df, 
                caption = caption,
                label = label,
                align = c("l", "l", rep("c", ncol(table1_df) - 1)))

    latex_code <- print(xt, 
                        type = "latex",
                        include.rownames = FALSE,
                        booktabs = TRUE,
                        sanitize.text.function = function(x) x,
                        print.results = FALSE)

    if (!is.null(output_file)) {
    writeLines(latex_code, output_file)
    cat("LaTeX code written to:", output_file, "\n")
    }

return(latex_code)
}


latex_code <- table1_to_latex(
  all_metadata, 
  landscape = FALSE,
  output_file = "table1_landscape.tex"
)
