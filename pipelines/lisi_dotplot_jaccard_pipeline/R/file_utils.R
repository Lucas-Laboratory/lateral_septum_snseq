suppressPackageStartupMessages({
  library(utils)
})

#' Resolve a CSV path or directory containing exactly one CSV.
#' Returns the resolved file path or NULL if validation fails.
resolve_single_csv <- function(path_or_dir,
                               required_cols = NULL,
                               label = "file") {
  if (is.null(path_or_dir) || !nzchar(path_or_dir)) {
    message("Skipping stage (", label, " path not provided).")
    return(NULL)
  }

  resolved <- NULL
  if (dir.exists(path_or_dir)) {
    csv_files <- list.files(path_or_dir, pattern = "\\.csv$", full.names = TRUE)
    if (length(csv_files) == 0) {
      message("Skipping stage (no CSV files found in directory for ", label, "): ", path_or_dir)
      return(NULL)
    }
    if (length(csv_files) > 1) {
      warning(
        "Skipping stage (multiple CSV files found in ",
        path_or_dir, " for ", label, "; expected exactly one).",
        call. = FALSE
      )
      return(NULL)
    }
    resolved <- csv_files[[1]]
  } else if (file.exists(path_or_dir)) {
    resolved <- path_or_dir
  } else {
    message("Skipping stage (", label, " path not found): ", path_or_dir)
    return(NULL)
  }

  if (!is.null(required_cols)) {
    header <- names(read.csv(resolved, nrows = 1, check.names = FALSE))
    missing <- setdiff(required_cols, header)
    if (length(missing) > 0) {
      warning(
        "Skipping stage (", label, " missing required columns: ",
        paste(missing, collapse = ", "), ")",
        call. = FALSE
      )
      return(NULL)
    }
  }
  resolved
}

