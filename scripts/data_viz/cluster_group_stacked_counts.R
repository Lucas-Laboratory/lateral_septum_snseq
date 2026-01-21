"
Create stacked bar plots and summary tables of barcode counts by cluster and group.

Required inputs:
- --input: CSV with barcode and cluster columns
- --output_dir: directory for plots and CSV outputs
- --group_patterns: comma-separated group=regex patterns for assigning groups

Outputs:
- Stacked bar plot PDFs (absolute and proportion)
- CSV summary of total barcodes per group (optional)

CLI flags:
- --input: input CSV file
- --output_dir: output directory
- --group_patterns: comma-separated group=regex patterns
- --barcode_column: barcode column name (default: barcode)
- --cluster_column: cluster column name (default: cluster)
- --output_mode: plots, csv, or both (default: both)
- --group_colors: comma-separated group=#hex color mappings (optional)
- --abs_output: output path for absolute count plot
- --prop_output: output path for proportion plot
- --csv_output: output path for group totals CSV
- --plot_width: plot width in inches (default: 8)
- --plot_height: plot height in inches (default: 5)

For typical use, regex to find prefixes and defined them would be:
  --group_patterns \"control=^control_,treatment=^treatment_\",
  Where barcodes contain prefixes like 'control_XXXX' or 'treatment_XXXX'
"

suppressPackageStartupMessages(library(optparse))
suppressPackageStartupMessages(library(dplyr))
suppressPackageStartupMessages(library(ggplot2))

option_list <- list(
  make_option(c("--input"), type = "character", help = "Input CSV file"),
  make_option(c("--output_dir", dest = "output_dir"), type = "character", help = "Output directory"),
  make_option(c("--group_patterns", dest = "group_patterns"), type = "character", help = "Comma-separated group=regex patterns"),
  make_option(c("--barcode_column", dest = "barcode_column"), type = "character", default = "barcode",
              help = "Barcode column name"),
  make_option(c("--cluster_column", dest = "cluster_column"), type = "character", default = "cluster",
              help = "Cluster column name"),
  make_option(c("--output_mode", dest = "output_mode"), type = "character", default = "both",
              help = "plots, csv, or both"),
  make_option(c("--group_colors", dest = "group_colors"), type = "character", default = NULL,
              help = "Comma-separated group=#hex color mappings"),
  make_option(c("--abs_output", dest = "abs_output"), type = "character", default = NULL,
              help = "Output path for absolute count plot"),
  make_option(c("--prop_output", dest = "prop_output"), type = "character", default = NULL,
              help = "Output path for proportion plot"),
  make_option(c("--csv_output", dest = "csv_output"), type = "character", default = NULL,
              help = "Output path for group totals CSV"),
  make_option(c("--plot_width", dest = "plot_width"), type = "double", default = 8,
              help = "Plot width in inches"),
  make_option(c("--plot_height", dest = "plot_height"), type = "double", default = 5,
              help = "Plot height in inches")
)

parser <- OptionParser(option_list = option_list)
args <- parse_args(parser)

if (is.null(args$input) || is.null(args$output_dir) || is.null(args$group_patterns)) {
  print_help(parser)
  stop("--input, --output_dir, and --group_patterns are required", call. = FALSE)
}

if (!dir.exists(args$output_dir)) {
  dir.create(args$output_dir, recursive = TRUE)
}

abs_output_file <- args$abs_output
if (is.null(abs_output_file) || nchar(abs_output_file) == 0) {
  abs_output_file <- file.path(args$output_dir, "stacked_barcode_counts_absolute.pdf")
}

prop_output_file <- args$prop_output
if (is.null(prop_output_file) || nchar(prop_output_file) == 0) {
  prop_output_file <- file.path(args$output_dir, "stacked_barcode_counts_proportion.pdf")
}

csv_output_file <- args$csv_output
if (is.null(csv_output_file) || nchar(csv_output_file) == 0) {
  csv_output_file <- file.path(args$output_dir, "barcode_counts_per_group.csv")
}

annot_df <- read.csv(args$input, stringsAsFactors = FALSE)

required_cols <- c(args$barcode_column, args$cluster_column)
missing_cols <- setdiff(required_cols, colnames(annot_df))
if (length(missing_cols) > 0) {
  stop("Missing required columns in CSV: ", paste(missing_cols, collapse = ", "), call. = FALSE)
}

pattern_pairs <- trimws(unlist(strsplit(args$group_patterns, ",")))
pattern_map <- lapply(pattern_pairs, function(pair) {
  parts <- strsplit(pair, "=", fixed = TRUE)[[1]]
  if (length(parts) != 2) {
    stop("Invalid group-pattern pair: ", pair, call. = FALSE)
  }
  list(group = parts[1], pattern = parts[2])
})

assign_group <- function(barcode) {
  for (pair in pattern_map) {
    if (grepl(pair$pattern, barcode)) {
      return(pair$group)
    }
  }
  NA_character_
}

annot_df$group <- vapply(annot_df[[args$barcode_column]], assign_group, character(1))

if (all(is.na(annot_df$group))) {
  stop("No barcodes matched any of the specified patterns.", call. = FALSE)
}

annot_df <- annot_df[!is.na(annot_df$group), , drop = FALSE]

annot_df[[args$cluster_column]] <- factor(
  annot_df[[args$cluster_column]],
  levels = sort(unique(annot_df[[args$cluster_column]]))
)

count_df <- annot_df %>%
  count(.data[[args$cluster_column]], group, name = "n") %>%
  rename(cluster = .data[[args$cluster_column]])

group_totals <- count_df %>%
  group_by(group) %>%
  summarise(total_barcodes = sum(n), .groups = "drop")

if (args$output_mode %in% c("csv", "both")) {
  write.csv(group_totals, csv_output_file, row.names = FALSE)
}

cluster_totals <- count_df %>%
  group_by(cluster) %>%
  summarise(cluster_total = sum(n), .groups = "drop")

color_map <- NULL
if (!is.null(args$group_colors) && nchar(args$group_colors) > 0) {
  color_pairs <- trimws(unlist(strsplit(args$group_colors, ",")))
  color_map <- vapply(color_pairs, function(pair) {
    parts <- strsplit(pair, "=", fixed = TRUE)[[1]]
    if (length(parts) != 2) {
      stop("Invalid group-color pair: ", pair, call. = FALSE)
    }
    parts[2]
  }, character(1))
  names(color_map) <- vapply(color_pairs, function(pair) {
    strsplit(pair, "=", fixed = TRUE)[[1]][1]
  }, character(1))
}

if (args$output_mode %in% c("plots", "both")) {
  p_abs <- ggplot(count_df, aes(x = cluster, y = n, fill = group)) +
    geom_col() +
    geom_text(
      data = cluster_totals,
      aes(x = cluster, y = cluster_total, label = cluster_total),
      vjust = -0.3,
      angle = 45,
      size = 2,
      inherit.aes = FALSE
    ) +
    labs(
      x = "cluster",
      y = "number of barcodes",
      title = "Barcodes per cluster by group (absolute counts)"
    ) +
    theme_bw() +
    theme(
      axis.text.x = element_text(angle = 45, hjust = 1),
      panel.grid.major.x = element_blank()
    ) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.1)))

  if (!is.null(color_map)) {
    p_abs <- p_abs + scale_fill_manual(values = color_map, name = "group")
  }

  ggsave(
    filename = abs_output_file,
    plot = p_abs,
    width = args$plot_width,
    height = args$plot_height,
    units = "in"
  )

  prop_df <- count_df %>%
    group_by(cluster) %>%
    mutate(prop = n / sum(n)) %>%
    ungroup()

  p_prop <- ggplot(prop_df, aes(x = cluster, y = prop, fill = group)) +
    geom_col() +
    geom_text(
      data = cluster_totals,
      aes(x = cluster, y = 1, label = cluster_total),
      vjust = -0.3,
      angle = 45,
      size = 2,
      inherit.aes = FALSE
    ) +
    labs(
      x = "cluster",
      y = "proportion of barcodes",
      title = "Barcodes per cluster by group (proportions)"
    ) +
    theme_bw() +
    theme(
      axis.text.x = element_text(angle = 45, hjust = 1),
      panel.grid.major.x = element_blank()
    ) +
    scale_y_continuous(
      limits = c(0, 1),
      expand = expansion(mult = c(0, 0.1))
    )

  if (!is.null(color_map)) {
    p_prop <- p_prop + scale_fill_manual(values = color_map, name = "group")
  }

  ggsave(
    filename = prop_output_file,
    plot = p_prop,
    width = args$plot_width,
    height = args$plot_height,
    units = "in"
  )
}
