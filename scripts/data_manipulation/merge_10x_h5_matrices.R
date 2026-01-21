"
Merge multiple 10x Genomics HDF5 matrices into a single HDF5 matrix.

Required inputs:
- --input_dir: directory containing 10x HDF5 files
- --output: path to output merged 10x HDF5 file

Outputs:
- Merged 10x HDF5 file written to --output
- Summary table written to --summary (default: matrix_summary.txt next to output)

CLI flags:
- --input_dir: directory of 10x HDF5 files
- --output: output merged 10x HDF5 file
- --pattern: regex pattern to match input files (default: [backslash].h5$)
- --summary: path to summary table
"

suppressPackageStartupMessages(library(optparse))
suppressPackageStartupMessages(library(rhdf5))
suppressPackageStartupMessages(library(Matrix))

option_list <- list(
  make_option(c("--input_dir", dest = "input_dir"), type = "character", help = "Directory of 10x HDF5 files"),
  make_option(c("--output"), type = "character", help = "Path to output merged HDF5 file"),
  make_option(c("--pattern"), type = "character", default = "\\.h5$",
              help = "Regex pattern for input files"),
  make_option(c("--summary"), type = "character", default = NULL,
              help = "Path to summary table")
)

parser <- OptionParser(option_list = option_list)
args <- parse_args(parser)

if (is.null(args$input_dir) || is.null(args$output)) {
  print_help(parser)
  stop("--input_dir and --output are required", call. = FALSE)
}

h5_files <- list.files(args$input_dir, pattern = args$pattern, full.names = TRUE)
if (length(h5_files) == 0) {
  stop("No HDF5 files found in the input directory.", call. = FALSE)
}

load_h5_matrix <- function(file_path) {
  barcodes <- tryCatch(h5read(file_path, "matrix/barcodes"), error = function(e) NULL)
  features <- tryCatch(h5read(file_path, "matrix/features/name"), error = function(e) NULL)
  feature_ids <- tryCatch(h5read(file_path, "matrix/features/id"), error = function(e) NULL)
  feature_types <- tryCatch(h5read(file_path, "matrix/features/feature_type"), error = function(e) NULL)
  data <- tryCatch(as.numeric(h5read(file_path, "matrix/data")), error = function(e) NULL)
  indices <- tryCatch(as.integer(h5read(file_path, "matrix/indices")), error = function(e) NULL)
  indptr <- tryCatch(as.integer(round(h5read(file_path, "matrix/indptr"))), error = function(e) NULL)
  shape <- tryCatch(as.integer(h5read(file_path, "matrix/shape")), error = function(e) NULL)
  if (is.null(barcodes) || is.null(features) || is.null(data) || is.null(indices) ||
      is.null(indptr) || is.null(shape)) {
    warning("Skipping ", basename(file_path), ": error reading datasets.")
    return(NULL)
  }
  count_matrix <- sparseMatrix(
    i = indices + 1,
    p = indptr,
    x = data,
    dims = shape
  )
  colnames(count_matrix) <- barcodes
  rownames(count_matrix) <- features
  list(
    matrix = count_matrix,
    features = features,
    feature_ids = feature_ids,
    feature_types = feature_types
  )
}

sample_data <- list()
for (file_path in h5_files) {
  result <- load_h5_matrix(file_path)
  if (!is.null(result)) {
    sample_data[[basename(file_path)]] <- result
  }
}

if (length(sample_data) == 0) {
  stop("No valid datasets loaded.", call. = FALSE)
}

stats <- data.frame(
  File = character(),
  Features = integer(),
  Barcodes = integer(),
  TotalUMI = numeric(),
  stringsAsFactors = FALSE
)

for (file_name in names(sample_data)) {
  mat <- sample_data[[file_name]]$matrix
  stats <- rbind(stats, data.frame(
    File = file_name,
    Features = nrow(mat),
    Barcodes = ncol(mat),
    TotalUMI = sum(mat@x)
  ))
}

gene_intersect <- Reduce(intersect, lapply(sample_data, function(x) x$features))
if (length(gene_intersect) == 0) {
  stop("No common genes found across datasets.", call. = FALSE)
}

aligned_matrices <- lapply(sample_data, function(x) x$matrix[gene_intersect, , drop = FALSE])
combined_matrix <- do.call(cbind, aligned_matrices)

stats <- rbind(stats, data.frame(
  File = "COMBINED",
  Features = nrow(combined_matrix),
  Barcodes = ncol(combined_matrix),
  TotalUMI = sum(combined_matrix@x)
))

output_h5 <- args$output
if (file.exists(output_h5)) {
  file.remove(output_h5)
}

h5createFile(output_h5)
h5createGroup(output_h5, "matrix")
h5createGroup(output_h5, "matrix/features")

h5write(gene_intersect, output_h5, "matrix/features/id")
h5write(gene_intersect, output_h5, "matrix/features/name")
feature_types <- sample_data[[1]]$feature_types
if (!is.null(feature_types)) {
  h5write(feature_types, output_h5, "matrix/features/feature_type")
}

h5write(colnames(combined_matrix), output_h5, "matrix/barcodes")
h5write(combined_matrix@x, output_h5, "matrix/data")
h5write(combined_matrix@i, output_h5, "matrix/indices")
h5write(combined_matrix@p, output_h5, "matrix/indptr")
h5write(dim(combined_matrix), output_h5, "matrix/shape")

summary_path <- args$summary
if (is.null(summary_path) || nchar(summary_path) == 0) {
  summary_path <- file.path(dirname(output_h5), "matrix_summary.txt")
}

write.table(stats, file = summary_path, sep = "\t", row.names = FALSE, quote = FALSE)

message("Processing complete. Output saved to: ", output_h5)
