"
Add a prefix to barcodes per sample, save the h5 with prefixes, and 
merge multiple 10x Genomics HDF5 matrices.

Required inputs:
- --samples_csv: CSV with columns sample_id and h5_path
- --output_dir: directory for output HDF5 files and summary

Outputs:
- Per-sample prefixed HDF5 files written to --output_dir
- Combined HDF5 file written to --combined_output
- Summary text file written to --summary

CLI flags:
- --samples_csv: CSV mapping sample IDs to HDF5 paths
- --output_dir: output directory
- --sample_id_column: column name for sample IDs (default: sample_id)
- --path_column: column name for HDF5 paths (default: h5_path)
- --prefix_separator: separator between sample ID and barcode (default: _)
- --sample_output_prefix: prefix for per-sample output files (default: sample_prefixed_)
- --combined_output: output path for merged HDF5 file
- --summary: path to summary text file
"

suppressPackageStartupMessages(library(optparse))
suppressPackageStartupMessages(library(rhdf5))
suppressPackageStartupMessages(library(Matrix))
suppressPackageStartupMessages(library(data.table))

option_list <- list(
  make_option(c("--samples_csv", dest = "samples_csv"), type = "character", help = "CSV with sample IDs and HDF5 paths"),
  make_option(c("--output_dir", dest = "output_dir"), type = "character", help = "Output directory"),
  make_option(c("--sample_id_column", dest = "sample_id_column"), type = "character", default = "sample_id",
              help = "Column name for sample IDs"),
  make_option(c("--path_column", dest = "path_column"), type = "character", default = "h5_path",
              help = "Column name for HDF5 paths"),
  make_option(c("--prefix_separator", dest = "prefix_separator"), type = "character", default = "_",
              help = "Separator between sample ID and barcode"),
  make_option(c("--sample_output_prefix", dest = "sample_output_prefix"), type = "character", default = "sample_prefixed_",
              help = "Prefix for per-sample output files"),
  make_option(c("--combined_output", dest = "combined_output"), type = "character", default = NULL,
              help = "Output path for merged HDF5 file"),
  make_option(c("--summary"), type = "character", default = NULL,
              help = "Path to summary text file")
)

parser <- OptionParser(option_list = option_list)
args <- parse_args(parser)

if (is.null(args$samples_csv) || is.null(args$output_dir)) {
  print_help(parser)
  stop("--samples_csv and --output_dir are required", call. = FALSE)
}

if (!dir.exists(args$output_dir)) {
  dir.create(args$output_dir, recursive = TRUE)
}

samples <- fread(args$samples_csv)
if (!(args$sample_id_column %in% colnames(samples)) || !(args$path_column %in% colnames(samples))) {
  stop("Samples CSV must include sample ID and HDF5 path columns.", call. = FALSE)
}

summary_path <- args$summary
if (is.null(summary_path) || nchar(summary_path) == 0) {
  summary_path <- file.path(args$output_dir, "h5_summary.txt")
}

combined_output <- args$combined_output
if (is.null(combined_output) || nchar(combined_output) == 0) {
  combined_output <- file.path(args$output_dir, "combined_10x.h5")
}

summary_lines <- c("H5 Processing Summary", "")

load_and_prefix_h5 <- function(sample_id, file_path) {
  barcodes <- h5read(file_path, "matrix/barcodes")
  feature_names <- h5read(file_path, "matrix/features/name")
  feature_ids <- h5read(file_path, "matrix/features/id")
  feature_types <- h5read(file_path, "matrix/features/feature_type")

  data <- as.numeric(h5read(file_path, "matrix/data"))
  indices <- as.integer(h5read(file_path, "matrix/indices"))
  indptr <- as.integer(h5read(file_path, "matrix/indptr"))
  shape <- as.integer(h5read(file_path, "matrix/shape"))

  if (length(barcodes) != (length(indptr) - 1)) {
    stop("Barcode count mismatch in dataset for ", sample_id, call. = FALSE)
  }

  new_barcodes <- paste0(sample_id, args$prefix_separator, barcodes)

  count_matrix <- sparseMatrix(
    i = indices + 1,
    p = indptr,
    x = data,
    dims = shape
  )

  count_matrix <- as(count_matrix, "dgCMatrix")
  colnames(count_matrix) <- new_barcodes
  rownames(count_matrix) <- feature_names

  output_filename <- file.path(
    args$output_dir,
    paste0(args$sample_output_prefix, basename(file_path))
  )

  if (file.exists(output_filename)) {
    file.remove(output_filename)
  }

  h5createFile(output_filename)
  h5createGroup(output_filename, "matrix")
  h5createGroup(output_filename, "matrix/features")

  h5write(new_barcodes, output_filename, "matrix/barcodes")
  h5write(count_matrix@x, output_filename, "matrix/data")
  h5write(count_matrix@i, output_filename, "matrix/indices")
  h5write(count_matrix@p, output_filename, "matrix/indptr")
  h5write(dim(count_matrix), output_filename, "matrix/shape")
  h5write(feature_ids, output_filename, "matrix/features/id")
  h5write(feature_names, output_filename, "matrix/features/name")
  h5write(feature_types, output_filename, "matrix/features/feature_type")

  summary_lines <<- c(
    summary_lines,
    paste("Sample ID:", sample_id),
    paste("Features:", length(feature_names)),
    paste("Barcodes:", length(new_barcodes)),
    paste("Total UMIs:", sum(count_matrix@x)),
    ""
  )

  list(
    matrix = count_matrix,
    barcodes = new_barcodes,
    features = feature_names,
    feature_types = feature_types
  )
}

processed_samples <- lapply(seq_len(nrow(samples)), function(i) {
  sample_id <- samples[[args$sample_id_column]][i]
  file_path <- samples[[args$path_column]][i]
  load_and_prefix_h5(sample_id, file_path)
})

valid_genes <- Reduce(intersect, lapply(processed_samples, function(x) x$features))
if (length(valid_genes) == 0) {
  stop("No common genes found across datasets.", call. = FALSE)
}

aligned_matrices <- lapply(processed_samples, function(x) x$matrix[valid_genes, , drop = FALSE])
combined_matrix <- do.call(cbind, aligned_matrices)

summary_lines <- c(
  summary_lines,
  "Combined",
  paste("Features:", length(valid_genes)),
  paste("Barcodes:", ncol(combined_matrix)),
  paste("Total UMIs:", sum(combined_matrix@x)),
  ""
)

if (file.exists(combined_output)) {
  file.remove(combined_output)
}

h5createFile(combined_output)
h5createGroup(combined_output, "matrix")
h5createGroup(combined_output, "matrix/features")

feature_types <- processed_samples[[1]]$feature_types
if (!is.null(feature_types)) {
  h5write(feature_types, combined_output, "matrix/features/feature_type")
}

h5write(valid_genes, combined_output, "matrix/features/id")
h5write(valid_genes, combined_output, "matrix/features/name")
h5write(colnames(combined_matrix), combined_output, "matrix/barcodes")
h5write(combined_matrix@x, combined_output, "matrix/data")
h5write(combined_matrix@i, combined_output, "matrix/indices")
h5write(combined_matrix@p, combined_output, "matrix/indptr")
h5write(dim(combined_matrix), combined_output, "matrix/shape")

writeLines(summary_lines, con = summary_path)

message("Processing complete. Outputs saved to: ", args$output_dir)
