# Helper utilities for data preparation steps in the pipeline.

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(tools)
})

#' Combine differential expression CSVs within a directory.
#' @param input_dir Directory containing CSV files to concatenate.
#' @param output_dir Destination directory for the combined CSV.
#' @param output_prefix Prefix for the output filename.
#' @param output_suffix File extension to append (default `.csv`).
#' @param drop_columns Character vector of columns to drop if present.
#' @return Path to the written combined CSV, or NULL if skipped.
combine_de_tables <- function(input_dir,
                              output_dir = input_dir,
                              output_prefix = "combined_",
                              output_suffix = ".csv",
                              drop_columns = c("empirical_pval", "empirical_pval_adj")) {
  if (!dir.exists(input_dir)) {
    warning("Input directory not found: ", input_dir, call. = FALSE)
    return(NULL)
  }
  if (!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE)

  csv_files <- list.files(input_dir, pattern = "\\.csv$", full.names = TRUE)
  if (length(csv_files) == 0) {
    message("No CSV files found in: ", input_dir, "; skipping combination step.")
    return(NULL)
  }

  combined_df <- do.call(rbind, lapply(csv_files, function(path) {
    message("Reading: ", basename(path))
    read.csv(path, stringsAsFactors = FALSE)
  }))

  combined_df <- combined_df %>% select(-any_of(drop_columns))

  output_name <- paste0(output_prefix, basename(normalizePath(input_dir, winslash = "/")), output_suffix)
  output_path <- file.path(output_dir, output_name)
  write.csv(combined_df, output_path, row.names = FALSE)
  message("Combined file written to: ", output_path)
  output_path
}

#' Pivot a differential expression table to wide gene-by-cluster format.
#' @param input_csv Path to long-format CSV.
#' @param output_csv Path for the wide-format CSV. If NULL, replaces filename
#'        with `_lfc_mean_wide_matrix.csv` suffix in the same directory.
#' @return Path to the written wide CSV, or NULL if skipped.
pivot_de_to_wide <- function(input_csv, output_csv = NULL) {
  if (!file.exists(input_csv)) {
    message("Input CSV not found for pivot: ", input_csv, "; skipping.")
    return(NULL)
  }
  if (is.null(output_csv)) {
    base <- file_path_sans_ext(basename(input_csv))
    dir <- dirname(input_csv)
    output_csv <- file.path(dir, paste0(base, "_lfc_mean_wide_matrix.csv"))
  } else {
    dir <- dirname(output_csv)
    if (!dir.exists(dir)) dir.create(dir, recursive = TRUE)
  }

  df <- read.csv(input_csv, stringsAsFactors = FALSE)

  matrix_df <- df %>%
    pivot_wider(
      id_cols = gene,
      names_from = cluster,
      values_from = lfc_mean
    )

  write.csv(matrix_df, file = output_csv, row.names = FALSE)
  message("Pivoted wide matrix written to: ", output_csv)
  output_csv
}

#' Reverse a log2 fold-change matrix back to linear fold-change space.
#' @param input_csv Path to the log2FC matrix (wide format).
#' @param output_csv Optional output path; defaults to appending
#'        `_reversed_log2FC.csv` alongside the input file.
#' @return Path to the written reversed matrix CSV, or NULL if skipped.
reverse_log2fc_matrix <- function(input_csv, output_csv = NULL) {
  if (!file.exists(input_csv)) {
    message("Input CSV not found for log2FC reversal: ", input_csv, "; skipping.")
    return(NULL)
  }
  if (is.null(output_csv)) {
    dir <- dirname(input_csv)
    base <- file_path_sans_ext(basename(input_csv))
    output_csv <- file.path(dir, paste0(base, "_reversed_log2FC.csv"))
  } else {
    dir <- dirname(output_csv)
    if (!dir.exists(dir)) dir.create(dir, recursive = TRUE)
  }

  df <- read.csv(input_csv, row.names = 1, check.names = FALSE)
  df_numeric <- as.data.frame(lapply(df, as.numeric),
                              row.names = rownames(df),
                              check.names = FALSE)
  df_reversed <- 2^df_numeric

  write.csv(df_reversed, output_csv, quote = FALSE, row.names = TRUE)
  message("Saved reversed log2FC matrix to: ", output_csv)
  output_csv
}

