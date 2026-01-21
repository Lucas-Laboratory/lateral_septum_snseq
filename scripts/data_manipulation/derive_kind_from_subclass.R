"
Derive a simplified kind label from a subclass name column.

Required inputs:
- --input: path to input CSV
- --output: path to output CSV

Outputs:
- CSV with columns for the cell identifier and derived kind label

CLI flags:
- --input: input CSV file
- --output: output CSV file
- --cell_id_column: column name for cell identifiers (default: cell_id)
- --subclass_column: column name for subclass names (default: subclass_name)
- --kind_column: output column name for kind labels (default: kind_name)
"

suppressPackageStartupMessages(library(optparse))
suppressPackageStartupMessages(library(stringr))

option_list <- list(
  make_option(c("--input"), type = "character", help = "Path to input CSV file"),
  make_option(c("--output"), type = "character", help = "Path to output CSV file"),
  make_option(c("--cell_id_column", dest = "cell_id_column"), type = "character", default = "cell_id", dest = "cell_id_column",
              help = "Column name for cell identifiers"),
  make_option(c("--subclass_column", dest = "subclass_column"), type = "character", default = "subclass_name", dest = "subclass_column",
              help = "Column name for subclass names"),
  make_option(c("--kind_column", dest = "kind_column"), type = "character", default = "kind_name", dest = "kind_column",
              help = "Output column name for kind labels")
)

parser <- OptionParser(option_list = option_list)
args <- parse_args(parser)

if (is.null(args$input) || is.null(args$output)) {
  print_help(parser)
  stop("--input and --output are required", call. = FALSE)
}

data <- read.csv(args$input, stringsAsFactors = FALSE)

if (!(args$cell_id_column %in% colnames(data))) {
  stop("Cell ID column not found in input.", call. = FALSE)
}
if (!(args$subclass_column %in% colnames(data))) {
  stop("Subclass column not found in input.", call. = FALSE)
}

kind_values <- sapply(strsplit(data[[args$subclass_column]], " "), function(parts) {
  last <- tail(parts, 1)
  if (last == "NN" && length(parts) >= 2) {
    candidate <- parts[length(parts) - 1]
    if (grepl("-", candidate)) {
      strsplit(candidate, "-")[[1]][1]
    } else {
      candidate
    }
  } else {
    last
  }
})

output_df <- data.frame(
  cell_id = data[[args$cell_id_column]],
  kind_name = kind_values,
  stringsAsFactors = FALSE
)

colnames(output_df) <- c(args$cell_id_column, args$kind_column)

write.csv(output_df, args$output, row.names = FALSE)

cat("Saved:", args$output, "\n")
