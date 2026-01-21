"
Filter barcodes from a 10x Genomics HDF5 matrix based on mitochondrial percentage.

Required inputs:
- --input: path to input 10x HDF5 file
- --metrics_csv: CSV with barcode-level mitochondrial percentage

Outputs:
- Filtered 10x HDF5 file written to --output (default: filtered_<input_basename> in input directory)

CLI flags:
- --input: input 10x HDF5 file
- --metrics_csv: CSV with barcode mitochondrial metrics
- --barcode_column: column name for barcodes (default: barcode)
- --pct_mt_column: column name for mitochondrial percent (default: pct_mt)
- --threshold: mitochondrial percentage cutoff (default: 5)
- --output: output 10x HDF5 file path
"

suppressPackageStartupMessages(library(optparse))
suppressPackageStartupMessages(library(rhdf5))
suppressPackageStartupMessages(library(data.table))

option_list <- list(
  make_option(c("--input"), type = "character", help = "Path to input 10x HDF5 file"),
  make_option(c("--metrics_csv", dest = "metrics_csv"), type = "character", help = "CSV with barcode mitochondrial metrics"),
  make_option(c("--barcode_column", dest = "barcode_column"), type = "character", default = "barcode",
              help = "CSV column containing barcodes"),
  make_option(c("--pct_mt_column", dest = "pct_mt_column"), type = "character", default = "pct_mt",
              help = "CSV column containing mitochondrial percent"),
  make_option(c("--threshold"), type = "double", default = 5,
              help = "Mitochondrial percent cutoff"),
  make_option(c("--output"), type = "character", default = NULL,
              help = "Path to output 10x HDF5 file")
)

parser <- OptionParser(option_list = option_list)
args <- parse_args(parser)

if (is.null(args$input) || is.null(args$metrics_csv)) {
  print_help(parser)
  stop("--input and --metrics_csv are required", call. = FALSE)
}

metrics <- fread(args$metrics_csv)
if (!(args$barcode_column %in% colnames(metrics))) {
  stop("Barcode column not found in metrics CSV.", call. = FALSE)
}
if (!(args$pct_mt_column %in% colnames(metrics))) {
  stop("Mitochondrial percent column not found in metrics CSV.", call. = FALSE)
}

input_h5 <- args$input
output_path <- args$output
if (is.null(output_path) || nchar(output_path) == 0) {
  output_path <- file.path(dirname(input_h5), paste0("filtered_", basename(input_h5)))
}

barcodes <- h5read(input_h5, "/matrix/barcodes")
data <- h5read(input_h5, "/matrix/data")
indices <- h5read(input_h5, "/matrix/indices")
indptr <- h5read(input_h5, "/matrix/indptr")
shape <- h5read(input_h5, "/matrix/shape")

feature_type <- h5read(input_h5, "/matrix/features/feature_type")
feature_id <- h5read(input_h5, "/matrix/features/id")
feature_name <- h5read(input_h5, "/matrix/features/name")

high_mt_barcodes <- metrics[metrics[[args$pct_mt_column]] >= args$threshold, ][[args$barcode_column]]
retain_mask <- !(barcodes %in% high_mt_barcodes)

filtered_barcodes <- barcodes[retain_mask]
keep_cells <- which(retain_mask)
filtered_indptr <- c(0L, cumsum(as.integer(diff(indptr)[keep_cells])))

filtered_data <- unlist(lapply(keep_cells, function(i) {
  start <- indptr[i] + 1
  end <- indptr[i + 1]
  if (end < start) {
    return(numeric(0))
  }
  data[start:end]
}))

filtered_indices <- unlist(lapply(keep_cells, function(i) {
  start <- indptr[i] + 1
  end <- indptr[i + 1]
  if (end < start) {
    return(integer(0))
  }
  indices[start:end]
}))

stopifnot(length(filtered_indptr) == (length(filtered_barcodes) + 1))
stopifnot(length(filtered_data) == length(filtered_indices))

cat("Initial barcodes:         ", length(barcodes), "\n")
cat("High-mito barcodes:       ", sum(!retain_mask), "\n")
cat("Final barcodes:           ", length(filtered_barcodes), "\n")
cat("Features:                 ", length(feature_name), "\n")

if (file.exists(output_path)) {
  file.remove(output_path)
}

h5createFile(output_path)
h5createGroup(output_path, "matrix")
h5createGroup(output_path, "matrix/features")

h5write(filtered_barcodes, output_path, "/matrix/barcodes")
h5write(filtered_data, output_path, "/matrix/data")
h5write(filtered_indices, output_path, "/matrix/indices")
h5write(filtered_indptr, output_path, "/matrix/indptr")
h5write(c(length(feature_name), length(filtered_barcodes)), output_path, "/matrix/shape")

h5write(feature_type, output_path, "/matrix/features/feature_type")
h5write(feature_id, output_path, "/matrix/features/id")
h5write(feature_name, output_path, "/matrix/features/name")

H5close()

cat("Filtered H5 saved to: ", output_path, "\n")
