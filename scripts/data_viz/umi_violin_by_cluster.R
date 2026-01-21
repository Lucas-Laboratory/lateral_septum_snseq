"
Create a violin plot of UMI counts per barcode by cluster.

Required inputs:
- --annotations: CSV with barcode and cluster columns
- --h5_dir: directory containing 10x HDF5 files
- --output: output PDF path

Outputs:
- PDF violin plot of UMI counts by cluster

CLI flags:
- --annotations: CSV file with barcode annotations
- --h5_dir: directory of 10x HDF5 files
- --output: output PDF path
- --barcode_column: barcode column name (default: barcode)
- --cluster_column: cluster column name (default: cluster)
- --color_column: optional hex color column name (default: cluster_hex_color)
- --plot_width: plot width in inches (default: 8)
- --plot_height: plot height in inches (default: 5)
"

suppressPackageStartupMessages(library(optparse))
suppressPackageStartupMessages(library(Seurat))
suppressPackageStartupMessages(library(Matrix))
suppressPackageStartupMessages(library(dplyr))
suppressPackageStartupMessages(library(ggplot2))

option_list <- list(
  make_option(c("--annotations"), type = "character", help = "CSV with barcode annotations"),
  make_option(c("--h5_dir", dest = "h5_dir"), type = "character", help = "Directory of 10x HDF5 files"),
  make_option(c("--output"), type = "character", help = "Output PDF path"),
  make_option(c("--barcode_column", dest = "barcode_column"), type = "character", default = "barcode",
              help = "Barcode column name"),
  make_option(c("--cluster_column", dest = "cluster_column"), type = "character", default = "cluster",
              help = "Cluster column name"),
  make_option(c("--color_column", dest = "color_column"), type = "character", default = "cluster_hex_color",
              help = "Hex color column name"),
  make_option(c("--plot_width", dest = "plot_width"), type = "double", default = 8,
              help = "Plot width in inches"),
  make_option(c("--plot_height", dest = "plot_height"), type = "double", default = 5,
              help = "Plot height in inches")
)

parser <- OptionParser(option_list = option_list)
args <- parse_args(parser)

if (is.null(args$annotations) || is.null(args$h5_dir) || is.null(args$output)) {
  print_help(parser)
  stop("--annotations, --h5_dir, and --output are required", call. = FALSE)
}

get_umi_from_h5 <- function(h5_file) {
  mat <- Read10X_h5(h5_file)
  if (is.list(mat)) {
    if ("Gene Expression" %in% names(mat)) {
      mat <- mat[["Gene Expression"]]
    } else {
      mat <- mat[[1]]
    }
  }
  umi_vec <- Matrix::colSums(mat)
  data.frame(
    barcode = names(umi_vec),
    umi_count = as.numeric(umi_vec),
    stringsAsFactors = FALSE
  )
}

h5_files <- list.files(args$h5_dir, pattern = "\\.h5$", full.names = TRUE)
if (length(h5_files) == 0) {
  stop("No .h5 files found in directory.", call. = FALSE)
}

umi_list <- lapply(h5_files, get_umi_from_h5)
umi_df <- bind_rows(umi_list)

annot_df <- read.csv(args$annotations, stringsAsFactors = FALSE)

required_cols <- c(args$barcode_column, args$cluster_column)
missing_cols <- setdiff(required_cols, colnames(annot_df))
if (length(missing_cols) > 0) {
  stop("Missing required columns in CSV: ", paste(missing_cols, collapse = ", "), call. = FALSE)
}

merged_df <- inner_join(
  annot_df,
  umi_df,
  by = setNames("barcode", args$barcode_column)
)

if (nrow(merged_df) == 0) {
  stop("No overlapping barcodes between HDF5 data and annotations.", call. = FALSE)
}

merged_df$cluster <- merged_df[[args$cluster_column]]
merged_df$cluster <- factor(merged_df$cluster, levels = sort(unique(merged_df$cluster)))

p <- ggplot(merged_df, aes(x = cluster, y = umi_count, fill = cluster)) +
  geom_violin(trim = FALSE) +
  scale_y_log10() +
  labs(
    x = "cluster",
    y = "UMI count per barcode",
    title = "UMI counts per barcode by cluster"
  ) +
  theme_bw() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    panel.grid.major.x = element_blank()
  )

if (args$color_column %in% colnames(merged_df)) {
  cluster_color_df <- merged_df %>% distinct(cluster, .data[[args$color_column]])
  color_check <- cluster_color_df %>% count(cluster)
  if (any(color_check$n > 1L)) {
    warning("Some clusters have multiple hex colors in the CSV.")
  }
  cluster_colors <- setNames(cluster_color_df[[args$color_column]], cluster_color_df$cluster)
  p <- p + scale_fill_manual(values = cluster_colors, guide = "none")
} else {
  p <- p + guides(fill = "none")
}

ggsave(
  filename = args$output,
  plot = p,
  width = args$plot_width,
  height = args$plot_height,
  units = "in"
)
