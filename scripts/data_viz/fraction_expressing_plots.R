"
Create dot plots and bar plots of gene expression fractions by
  cluster from raw 10x HDF5 data.

Required inputs:
- --input_dir: directory containing 10x HDF5 files
- --metadata: embedding CSV with barcode, cluster, embedding columns
  or directory of such CSVs
- --output_dir: directory for output PDFs
- --genes: a cli string of comma-separated gene names such as 'GeneA,GeneB'

Outputs:
- PDF dot plots of raw counts and fraction expressing
- PDF bar plots of raw counts and fraction expressing

CLI flags:
- --input_dir: directory containing 10x HDF5 files
- --metadata: embedding CSV file or directory
- --output_dir: output directory for PDFs
- --genes: comma-separated gene list
- --min_count: minimum count threshold to call expression (default: 0)
- --embedding_column: metadata embedding column name (default: embedding)
- --embedding_value: embedding value to filter (default: umap)
- --cluster_column: metadata cluster column name (default: cluster)
- --barcode_column: metadata barcode column name (default: barcode)
- --clusters_include: comma-separated cluster IDs to include
- --cluster_names: comma-separated replacement names for clusters
- --plot_width: plot width in inches (default: 6)
- --plot_height: plot height in inches (default: 4)
"

suppressPackageStartupMessages(library(optparse))
suppressPackageStartupMessages(library(Seurat))
suppressPackageStartupMessages(library(Matrix))
suppressPackageStartupMessages(library(dplyr))
suppressPackageStartupMessages(library(ggplot2))

option_list <- list(
  make_option(c("--input_dir", dest = "input_dir"), type = "character", help = "Directory with 10x HDF5 files"),
  make_option(c("--metadata"), type = "character", help = "Metadata CSV file or directory"),
  make_option(c("--output_dir", dest = "output_dir"), type = "character", help = "Output directory for PDFs"),
  make_option(c("--genes"), type = "character", help = "Comma-separated gene list"),
  make_option(c("--min_count", dest = "min_count"), type = "integer", default = 0,
              help = "Minimum count threshold"),
  make_option(c("--embedding_column", dest = "embedding_column"), type = "character", default = "embedding",
              help = "Embedding column name"),
  make_option(c("--embedding_value", dest = "embedding_value"), type = "character", default = "umap",
              help = "Embedding value to keep"),
  make_option(c("--cluster_column", dest = "cluster_column"), type = "character", default = "cluster",
              help = "Cluster column name"),
  make_option(c("--barcode_column", dest = "barcode_column"), type = "character", default = "barcode",
              help = "Barcode column name"),
  make_option(c("--clusters_include", dest = "clusters_include"), type = "character", default = NULL,
              help = "Comma-separated cluster IDs to include"),
  make_option(c("--cluster_names", dest = "cluster_names"), type = "character", default = NULL,
              help = "Comma-separated cluster replacement names"),
  make_option(c("--plot_width", dest = "plot_width"), type = "double", default = 6,
              help = "Plot width in inches"),
  make_option(c("--plot_height", dest = "plot_height"), type = "double", default = 4,
              help = "Plot height in inches")
)

parser <- OptionParser(option_list = option_list)
args <- parse_args(parser)

if (is.null(args$input_dir) || is.null(args$metadata) || is.null(args$output_dir) || is.null(args$genes)) {
  print_help(parser)
  stop("--input_dir, --metadata, --output_dir, and --genes are required", call. = FALSE)
}

if (!dir.exists(args$output_dir)) {
  dir.create(args$output_dir, recursive = TRUE)
}

gene_list <- trimws(unlist(strsplit(args$genes, ",")))

h5_files <- list.files(args$input_dir, pattern = "\\.h5$", full.names = TRUE)
if (length(h5_files) == 0L) {
  stop("No .h5 files found in input-dir.", call. = FALSE)
}

mat_list <- lapply(h5_files, function(file_path) {
  mat <- Read10X_h5(file_path)
  if (is.list(mat)) {
    mat <- mat[[1]]
  }
  mat
})

gene_sets <- lapply(mat_list, rownames)
if (!all(vapply(gene_sets, function(gs) identical(gs, gene_sets[[1]]), logical(1)))) {
  all_genes <- Reduce(union, gene_sets)
  mat_list <- lapply(mat_list, function(mat) {
    aligned <- Matrix::Matrix(0, nrow = length(all_genes), ncol = ncol(mat),
                              dimnames = list(all_genes, colnames(mat)))
    aligned[rownames(mat), colnames(mat)] <- mat
    aligned
  })
}

expr_mat <- do.call(cbind, mat_list)

meta <- NULL
if (dir.exists(args$metadata)) {
  csv_files <- list.files(args$metadata, pattern = "\\.csv$", full.names = TRUE)
  if (length(csv_files) == 0L) {
    stop("No .csv files found in metadata directory.", call. = FALSE)
  }
  meta <- dplyr::bind_rows(lapply(csv_files, function(file_path) {
    read.csv(file_path, stringsAsFactors = FALSE)
  }))
} else if (file.exists(args$metadata)) {
  meta <- read.csv(args$metadata, stringsAsFactors = FALSE)
} else {
  stop("metadata does not exist as a file or directory.", call. = FALSE)
}

required_cols <- c(args$cluster_column, args$barcode_column, args$embedding_column)
missing_cols <- setdiff(required_cols, colnames(meta))
if (length(missing_cols) > 0L) {
  stop("Metadata CSV is missing required columns: ", paste(missing_cols, collapse = ", "), call. = FALSE)
}

meta_filtered <- meta[meta[[args$embedding_column]] == args$embedding_value, , drop = FALSE]
if (nrow(meta_filtered) == 0L) {
  stop("No rows with requested embedding value found in metadata.", call. = FALSE)
}

meta_filtered[[args$cluster_column]] <- as.character(meta_filtered[[args$cluster_column]])

common_barcodes <- intersect(meta_filtered[[args$barcode_column]], colnames(expr_mat))
if (length(common_barcodes) == 0L) {
  stop("No metadata barcodes match column names in expression matrix.", call. = FALSE)
}

meta_filtered <- meta_filtered[match(common_barcodes, meta_filtered[[args$barcode_column]]), ]
expr_mat <- expr_mat[, common_barcodes, drop = FALSE]

clusters_to_include <- NULL
cluster_new_names <- NULL
if (!is.null(args$clusters_include) && nchar(args$clusters_include) > 0) {
  clusters_to_include <- trimws(unlist(strsplit(args$clusters_include, ",")))
}
if (!is.null(args$cluster_names) && nchar(args$cluster_names) > 0) {
  cluster_new_names <- trimws(unlist(strsplit(args$cluster_names, ",")))
}

if (!is.null(clusters_to_include) && length(clusters_to_include) > 0L) {
  keep_idx <- meta_filtered[[args$cluster_column]] %in% clusters_to_include
  if (!any(keep_idx)) {
    stop("None of the requested clusters were found in metadata.", call. = FALSE)
  }
  meta_filtered <- meta_filtered[keep_idx, , drop = FALSE]
  expr_mat <- expr_mat[, meta_filtered[[args$barcode_column]], drop = FALSE]
}

stopifnot(identical(meta_filtered[[args$barcode_column]], colnames(expr_mat)))

genes_present <- intersect(gene_list, rownames(expr_mat))
if (length(genes_present) == 0L) {
  stop("None of the requested genes are present in the expression matrix.", call. = FALSE)
}

expr_mat <- expr_mat[genes_present, , drop = FALSE]

cluster_vec <- as.character(meta_filtered[[args$cluster_column]])
names(cluster_vec) <- meta_filtered[[args$barcode_column]]

if (!is.null(clusters_to_include) && !is.null(cluster_new_names) &&
    length(clusters_to_include) == length(cluster_new_names)) {
  cluster_vec_renamed <- cluster_vec
  idx_map <- cluster_vec %in% clusters_to_include
  if (any(idx_map)) {
    map_index <- match(cluster_vec[idx_map], clusters_to_include)
    cluster_vec_renamed[idx_map] <- cluster_new_names[map_index]
  }
  cluster_vec <- cluster_vec_renamed
}

uniq_clusters <- unique(cluster_vec)
if (!is.null(cluster_new_names) && any(cluster_new_names %in% uniq_clusters)) {
  cluster_levels <- c(
    cluster_new_names[cluster_new_names %in% uniq_clusters],
    setdiff(sort(uniq_clusters), cluster_new_names)
  )
} else {
  cluster_levels <- sort(uniq_clusters)
}

res_list <- lapply(genes_present, function(gene_name) {
  expr_g <- as.numeric(expr_mat[gene_name, ])
  barcode_vec <- colnames(expr_mat)
  cluster_g <- cluster_vec[barcode_vec]
  df <- data.frame(
    cluster = cluster_g,
    gene = gene_name,
    expr = expr_g,
    stringsAsFactors = FALSE
  )
  df %>%
    group_by(cluster, gene) %>%
    summarize(
      barcode_count = sum(expr > args$min_count),
      total_barcodes = dplyr::n(),
      frac_expressing = ifelse(total_barcodes > 0, barcode_count / total_barcodes, NA_real_),
      .groups = "drop"
    )
})

res <- bind_rows(res_list)
res$cluster <- factor(res$cluster, levels = cluster_levels)
res$gene <- factor(res$gene, levels = genes_present)

pdf_file_raw <- file.path(args$output_dir, "cluster_gene_barcode_counts_dotplot_raw.pdf")
pdf(pdf_file_raw, width = args$plot_width, height = args$plot_height)
p_raw <- ggplot(res, aes(x = cluster, y = gene)) +
  geom_point(aes(size = barcode_count), color = "mediumorchid") +
  scale_size_continuous(name = "Barcode count", range = c(1.5, 10)) +
  theme_bw() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    panel.grid.major = element_line(linewidth = 0.2),
    panel.grid.minor = element_blank()
  ) +
  labs(
    x = "Cluster",
    y = "Gene",
    title = paste0("Raw barcodes with counts > ", args$min_count)
  )
print(p_raw)
dev.off()

pdf_file_rel <- file.path(args$output_dir, "cluster_gene_barcode_counts_dotplot_relative.pdf")
pdf(pdf_file_rel, width = args$plot_width, height = args$plot_height)
p_rel <- ggplot(res, aes(x = cluster, y = gene)) +
  geom_point(aes(size = frac_expressing), color = "mediumorchid") +
  scale_size_continuous(name = "Fraction expressing", range = c(1.5, 10)) +
  theme_bw() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    panel.grid.major = element_line(linewidth = 0.2),
    panel.grid.minor = element_blank()
  ) +
  labs(
    x = "Cluster",
    y = "Gene",
    title = paste0("Relative barcodes expressing (counts > ", args$min_count, ")")
  )
print(p_rel)
dev.off()

pdf_file_bar_raw <- file.path(args$output_dir, "cluster_gene_barcode_counts_barplot_raw.pdf")
pdf(pdf_file_bar_raw, width = args$plot_width, height = args$plot_height)
p_bar_raw <- ggplot(res, aes(x = cluster, y = barcode_count)) +
  geom_col(fill = "mediumorchid") +
  facet_wrap(~ gene, ncol = 1, scales = "free_y") +
  theme_bw() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    panel.grid.major = element_line(linewidth = 0.2),
    panel.grid.minor = element_blank()
  ) +
  labs(
    x = "Cluster",
    y = "Barcode count",
    title = paste0("Raw barcode counts per cluster (counts > ", args$min_count, ")")
  )
print(p_bar_raw)
dev.off()

pdf_file_bar_rel <- file.path(args$output_dir, "cluster_gene_barcode_counts_barplot_relative.pdf")
pdf(pdf_file_bar_rel, width = args$plot_width, height = args$plot_height)
p_bar_rel <- ggplot(res, aes(x = cluster, y = frac_expressing)) +
  geom_col(fill = "mediumorchid") +
  facet_wrap(~ gene, ncol = 1, scales = "free_y") +
  theme_bw() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    panel.grid.major = element_line(linewidth = 0.2),
    panel.grid.minor = element_blank()
  ) +
  labs(
    x = "Cluster",
    y = "Fraction expressing",
    title = paste0("Relative barcode counts per cluster (counts > ", args$min_count, ")")
  )
print(p_bar_rel)
dev.off()

message("Plots saved to: ", args$output_dir)
