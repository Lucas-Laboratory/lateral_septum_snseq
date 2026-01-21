"
Inspect the internal structure of an HDF5 file.

Required inputs:
- --input: path to input HDF5 file

Outputs:
- HDF5 listing printed to stdout

CLI flags:
- --input: input HDF5 file
"

suppressPackageStartupMessages(library(optparse))
suppressPackageStartupMessages(library(rhdf5))

option_list <- list(
  make_option(c("--input"), type = "character", help = "Path to input HDF5 file")
)

parser <- OptionParser(option_list = option_list)
args <- parse_args(parser)

if (is.null(args$input)) {
  print_help(parser)
  stop("--input is required", call. = FALSE)
}

print(h5ls(args$input))
