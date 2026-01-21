suppressPackageStartupMessages({
  library(dplyr)
})

compute_weighted_jaccard_for_file <- function(input_csv,
                                              output_dir,
                                              enable_clustering = TRUE) {
  if (!file.exists(input_csv)) {
    message("Skipping weighted Jaccard (input CSV missing): ", input_csv)
    return(NULL)
  }
  if (!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE)
  if (!requireNamespace("pheatmap", quietly = TRUE)) {
    warning("Package 'pheatmap' is required for heatmap generation; skipping Jaccard heatmap.", call. = FALSE)
    return(NULL)
  }

  data <- read.csv(input_csv, check.names = FALSE, row.names = 1)
  data[] <- lapply(data, function(x) as.numeric(as.character(x)))
  data[is.na(data)] <- 0

  calculate_weighted_jaccard <- function(col1, col2) {
    a <- pmax(as.numeric(col1), 0)
    b <- pmax(as.numeric(col2), 0)
    num <- sum(pmin(a, b))
    denom <- sum(pmax(a, b))
    if (denom == 0) return(NA_real_)
    num / denom
  }

  cols <- colnames(data)
  results <- outer(
    cols,
    cols,
    Vectorize(function(x, y) calculate_weighted_jaccard(data[[x]], data[[y]]))
  )
  rownames(results) <- cols
  colnames(results) <- cols

  base_name <- tools::file_path_sans_ext(basename(input_csv))
  index_csv <- file.path(output_dir, paste0("weighted_jaccard_", base_name, "_indices.csv"))
  write.csv(results, index_csv, row.names = TRUE)

  results_clustering <- suppressWarnings(
    matrix(as.numeric(results), nrow = nrow(results), ncol = ncol(results), dimnames = dimnames(results))
  )
  results_clustering[is.na(results_clustering) | is.nan(results_clustering) | is.infinite(results_clustering)] <- 0.5

  n_r <- nrow(results_clustering)
  is_square <- n_r == ncol(results_clustering) && n_r > 1
  do_cluster <- isTRUE(enable_clustering) && is_square

  clust_dist <- NULL
  if (do_cluster) {
    sim <- pmin(pmax(results_clustering, 0), 1)
    diag(sim) <- 1
    d <- 1 - sim
    diag(d) <- 0
    clust_dist <- as.dist(d)
  }

  colors <- colorRampPalette(c("black", "purple4", "turquoise4", "chartreuse4", "yellow"))(100)
  heatmap_pdf <- file.path(output_dir, paste0("weighted_jaccard_", base_name, "_heatmap.pdf"))
  grDevices::pdf(heatmap_pdf, width = 8, height = 8)
  pheatmap::pheatmap(
    as.matrix(results),
    cluster_rows = do_cluster,
    cluster_cols = do_cluster,
    clustering_distance_rows = clust_dist,
    clustering_distance_cols = clust_dist,
    clustering_method = "complete",
    color = colors,
    na_col = "grey80",
    fontsize = 6,
    display_numbers = FALSE,
    border_color = NA,
    angle_col = 45
  )
  grDevices::dev.off()

  list(indices_csv = index_csv, heatmap_pdf = heatmap_pdf)
}

compute_weighted_jaccard_directory <- function(input_dir,
                                               output_dir,
                                               enable_clustering = TRUE) {
  if (!dir.exists(input_dir)) {
    message("Skipping weighted Jaccard directory (missing input dir): ", input_dir)
    return(list())
  }
  csv_files <- list.files(input_dir, pattern = "\\.csv$", full.names = TRUE)
  if (length(csv_files) == 0) {
    warning("No CSV files found in: ", input_dir)
    return(list())
  }

  lapply(csv_files, compute_weighted_jaccard_for_file,
         output_dir = output_dir,
         enable_clustering = enable_clustering)
}
