"
Summarize basic metrics from a 10x Genomics HDF5 matrix.

Required inputs:
- --input: path to input 10x HDF5 file

Outputs:
- Text summary printed to stdout
- Summary text file written to --output (default: matrix_summary.txt in input directory)

CLI flags:
- --input: input 10x HDF5 file
- --output: output summary text file
- --assay_preference: comma-separated assay names to select (default: Gene Expression,RNA)
"

suppressPackageStartupMessages(library(optparse))
suppressPackageStartupMessages(library(Seurat))

option_list <- list(
  make_option(c("--input"), type = "character", help = "Path to input 10x HDF5 file"),
  make_option(c("--output"), type = "character", default = NULL,
              help = "Path to output summary text file"),
  make_option(c("--assay_preference", dest = "assay_preference"), type = "character", default = "Gene Expression,RNA",
              help = "Comma-separated assay names to select")
)

parser <- OptionParser(option_list = option_list)
args <- parse_args(parser)

if (is.null(args$input)) {
  print_help(parser)
  stop("--input is required", call. = FALSE)
}

data <- Read10X_h5(args$input, use.names = TRUE)

if (is.list(data)) {
  assay_names <- trimws(unlist(strsplit(args$assay_preference, ",")))
  matched <- assay_names[assay_names %in% names(data)]
  if (length(matched) == 0) {
    stop(
      "Unrecognized assay. Available: ",
      paste(names(data), collapse = ", "),
      call. = FALSE
    )
  }
  data <- data[[matched[1]]]
}

num_genes <- nrow(data)
num_barcodes <- ncol(data)
total_umis <- sum(data)

summary_text <- sprintf(
  "Number of genes   : %d\nNumber of barcodes: %d\nTotal UMIs        : %d\n",
  num_genes,
  num_barcodes,
  total_umis
)

output_path <- args$output
if (is.null(output_path) || nchar(output_path) == 0) {
  output_path <- file.path(dirname(args$input), "matrix_summary.txt")
}

writeLines(summary_text, output_path)
cat(summary_text)
