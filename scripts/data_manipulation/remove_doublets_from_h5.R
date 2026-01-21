"
Remove barcodes classified as doublets from 10x Genomics HDF5 matrices using CSV annotations.

Required inputs:
- --input_dir: directory containing input 10x HDF5 files
- --csv_dir: directory containing CSV files with barcode classifications
- --output_dir: directory for filtered HDF5 outputs and summaries

Outputs:
- Filtered 10x HDF5 files written to --output_dir
- Summary text files written to --output_dir

CLI flags:
- --input_dir: directory of 10x HDF5 files
- --csv_dir: directory of CSV annotation files
- --output_dir: output directory
- --h5_pattern: regex pattern for HDF5 files (default: [backslash].h5$)
- --csv_pattern: regex pattern for CSV files (default: [backslash].csv$)
- --key_regex: regex with capture group used to extract matching keys
  (default: '(.[star])')
  Example: --key_regex '^(.[star])_(filtered|annotations)[backslash].(h5|csv)$'
  Example mapping: sampleA_filtered.h5 -> sampleA; sampleA_annotations.csv -> sampleA
- --barcode_column: column name for barcodes (default: barcode)
- --class_column: column name for class labels (default: doublet_class)
- --class_value: class label to remove (default: doublet)
- --output_prefix: prefix for output HDF5 files (default: filtered_)
- --summary_prefix: prefix for summary files (default: summary_)
Replace star and backslash with actual characters in regex
"

suppressPackageStartupMessages(library(optparse))
suppressPackageStartupMessages(library(rhdf5))
suppressPackageStartupMessages(library(data.table))

option_list <- list(
  make_option(c("--input_dir", dest = "input_dir"), type = "character", help = "Directory of 10x HDF5 files"),
  make_option(c("--csv_dir", dest = "csv_dir"), type = "character", help = "Directory of CSV annotation files"),
  make_option(c("--output_dir", dest = "output_dir"), type = "character", help = "Output directory"),
  make_option(c("--h5_pattern", dest = "h5_pattern"), type = "character", default = "\\.h5$",
              help = "Regex pattern for HDF5 files"),
  make_option(c("--csv_pattern", dest = "csv_pattern"), type = "character", default = "\\.csv$",
              help = "Regex pattern for CSV files"),
  make_option(c("--key_regex", dest = "key_regex"), type = "character", default = "(.*)",
              help = "Regex with capture group used to match files"),
  make_option(c("--barcode_column", dest = "barcode_column"), type = "character", default = "barcode",
              help = "CSV column containing barcodes"),
  make_option(c("--class_column", dest = "class_column"), type = "character", default = "doublet_class",
              help = "CSV column containing class labels"),
  make_option(c("--class_value", dest = "class_value"), type = "character", default = "doublet",
              help = "Class label to remove"),
  make_option(c("--output_prefix", dest = "output_prefix"), type = "character", default = "filtered_",
              help = "Prefix for output HDF5 files"),
  make_option(c("--summary_prefix", dest = "summary_prefix"), type = "character", default = "summary_",
              help = "Prefix for summary files")
)

parser <- OptionParser(option_list = option_list)
args <- parse_args(parser)

if (is.null(args$input_dir) || is.null(args$csv_dir) || is.null(args$output_dir)) {
  print_help(parser)
  stop("--input_dir, --csv_dir, and --output_dir are required", call. = FALSE)
}

if (!dir.exists(args$output_dir)) {
  dir.create(args$output_dir, recursive = TRUE)
}

extract_key <- function(path, regex_pattern) {
  name <- basename(path)
  key <- sub(regex_pattern, "\\1", name)
  if (identical(key, name)) {
    return(NA_character_)
  }
  key
}

h5_files <- list.files(args$input_dir, pattern = args$h5_pattern, full.names = TRUE)
csv_files <- list.files(args$csv_dir, pattern = args$csv_pattern, full.names = TRUE)

csv_keys <- sapply(csv_files, extract_key, regex_pattern = args$key_regex)
csv_key_map <- setNames(csv_files, csv_keys)

for (h5_file in h5_files) {
  h5_key <- extract_key(h5_file, args$key_regex)
  if (is.na(h5_key)) {
    cat("Could not extract key from:", basename(h5_file), "\n")
    next
  }
  matching_csv <- unname(csv_key_map[h5_key])
  if (length(matching_csv) == 0 || is.na(matching_csv[1])) {
    cat("No matching CSV for:", basename(h5_file), "| key:", h5_key, "\n")
    next
  }

  barcode_data <- fread(matching_csv[1])
  if (!(args$barcode_column %in% colnames(barcode_data)) ||
      !(args$class_column %in% colnames(barcode_data))) {
    stop("CSV is missing required columns.", call. = FALSE)
  }

  input_h5 <- h5_file
  output_h5 <- file.path(args$output_dir, paste0(args$output_prefix, basename(input_h5)))

  barcodes <- h5read(input_h5, "/matrix/barcodes")
  data <- h5read(input_h5, "/matrix/data")
  indices <- h5read(input_h5, "/matrix/indices")
  indptr <- h5read(input_h5, "/matrix/indptr")
  shape <- h5read(input_h5, "/matrix/shape")

  feature_type <- h5read(input_h5, "/matrix/features/feature_type")
  feature_id <- h5read(input_h5, "/matrix/features/id")
  feature_name <- h5read(input_h5, "/matrix/features/name")

  doublet_barcodes <- barcode_data[get(args$class_column) == args$class_value, ][[args$barcode_column]]
  retain_mask <- !(barcodes %in% doublet_barcodes)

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

  summary_txt <- file.path(args$output_dir, paste0(args$summary_prefix, h5_key, ".txt"))
  writeLines(c(
    paste("Sample ID:", h5_key),
    paste("Initial barcodes:", length(barcodes)),
    paste("Barcodes removed:", sum(!retain_mask)),
    paste("Final barcodes:", length(filtered_barcodes)),
    paste("Initial features:", length(feature_name)),
    paste("Final features:", length(feature_name)),
    paste("Total UMIs:", sum(filtered_data))
  ), con = summary_txt)

  if (file.exists(output_h5)) {
    file.remove(output_h5)
  }

  h5createFile(output_h5)
  h5createGroup(output_h5, "matrix")
  h5createGroup(output_h5, "matrix/features")

  h5write(filtered_barcodes, output_h5, "/matrix/barcodes")
  h5write(filtered_data, output_h5, "/matrix/data")
  h5write(filtered_indices, output_h5, "/matrix/indices")
  h5write(filtered_indptr, output_h5, "/matrix/indptr")
  h5write(c(length(feature_name), length(filtered_barcodes)), output_h5, "/matrix/shape")

  h5write(feature_type, output_h5, "/matrix/features/feature_type")
  h5write(feature_id, output_h5, "/matrix/features/id")
  h5write(feature_name, output_h5, "/matrix/features/name")

  H5close()

  cat("Filtered H5 saved to:", output_h5, "\n")
}
