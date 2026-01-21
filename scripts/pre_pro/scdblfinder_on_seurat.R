"
Run scDblFinder on Seurat RDS files and export diagnostic plots.

Required inputs:
- --input_dir: directory containing Seurat RDS files
- --output_dir: output directory

Outputs:
- CSV of doublet scores per file
- Diagnostic PDF plots per file

CLI flags:
- --input_dir: directory containing Seurat RDS files
- --output_dir: output directory
- --pattern: regex pattern for RDS files (default: [backslash].[Rr][Dd][Ss]$)
- --use_clusters: run scDblFinder with clustering (default: false)
Replace backslash with actual backslash in regex
"

suppressPackageStartupMessages(library(optparse))
suppressPackageStartupMessages(library(Seurat))
suppressPackageStartupMessages(library(scDblFinder))
suppressPackageStartupMessages(library(SingleCellExperiment))
suppressPackageStartupMessages(library(ggplot2))
suppressPackageStartupMessages(library(Matrix))

option_list <- list(
  make_option(c("--input_dir", dest = "input_dir"), type = "character", help = "Directory with Seurat RDS files"),
  make_option(c("--output_dir", dest = "output_dir"), type = "character", help = "Output directory"),
  make_option(c("--pattern"), type = "character", default = "\\.[Rr][Dd][Ss]$",
              help = "Regex pattern for RDS files"),
  make_option(c("--use_clusters", dest = "use_clusters"), action = "store_true", default = FALSE,
              help = "Use clustering in scDblFinder")
)

parser <- OptionParser(option_list = option_list)
args <- parse_args(parser)

if (is.null(args$input_dir) || is.null(args$output_dir)) {
  print_help(parser)
  stop("--input_dir and --output_dir are required", call. = FALSE)
}

if (!dir.exists(args$output_dir)) {
  dir.create(args$output_dir, recursive = TRUE)
}

rds_files <- list.files(args$input_dir, pattern = args$pattern, full.names = TRUE, recursive = FALSE)

if (length(rds_files) == 0) {
  stop("No RDS files found in input directory.", call. = FALSE)
}

process_seurat <- function(file_path) {
  base_name <- tools::file_path_sans_ext(basename(file_path))
  seurat_obj <- readRDS(file_path)
  if (!inherits(seurat_obj, "Seurat")) stop("File does not contain a Seurat object: ", file_path)

  sce <- as.SingleCellExperiment(seurat_obj)
  sce <- scDblFinder(sce, clusters = args$use_clusters)

  doublet_data <- data.frame(
    barcode = colnames(sce),
    doublet_score = sce$scDblFinder.score,
    doublet_class = sce$scDblFinder.class
  )

  write.csv(doublet_data, file.path(args$output_dir, paste0("doublet_metadata_", base_name, ".csv")), row.names = FALSE)

  pdf(file.path(args$output_dir, paste0("doublet_score_distribution_", base_name, ".pdf")))
  hist(sce$scDblFinder.score, breaks = 50, main = "Doublet Score Distribution",
       xlab = "Doublet Score", col = "lightblue", border = "black")
  dev.off()

  seurat_obj$doublet_class <- factor(sce$scDblFinder.class, levels = c("singlet", "doublet"))
  has_umap <- "umap" %in% names(seurat_obj@reductions)
  has_clusters <- "seurat_clusters" %in% colnames(seurat_obj@meta.data)

  if (has_umap) {
    pdf(file.path(args$output_dir, paste0("umap_doublet_classification_", base_name, ".pdf")))
    print(DimPlot(seurat_obj, reduction = "umap", group.by = "doublet_class") +
            ggtitle("UMAP: Doublet Classification"))
    dev.off()
  }

  if (has_clusters) {
    pdf(file.path(args$output_dir, paste0("boxplot_doublet_scores_", base_name, ".pdf")))
    boxplot(sce$scDblFinder.score ~ seurat_obj$seurat_clusters,
            main = "Doublet Scores per Cluster",
            xlab = "Cluster", ylab = "Doublet Score", col = "lightgray")
    dev.off()
  }

  pdf(file.path(args$output_dir, paste0("scatter_nUMI_vs_doublet_", base_name, ".pdf")))
  plot(seurat_obj$nCount_RNA, sce$scDblFinder.score, pch = 16, col = rgb(0, 0, 0, 0.5),
       xlab = "nUMI", ylab = "Doublet Score", main = "Doublet Score vs nUMI")
  dev.off()

  pdf(file.path(args$output_dir, paste0("histogram_doublet_singlet_nUMI_", base_name, ".pdf")))
  cells <- colnames(sce)
  if ("nCount_RNA" %in% colnames(seurat_obj@meta.data)) {
    nUMI_vec <- seurat_obj@meta.data[cells, "nCount_RNA", drop = TRUE]
  } else if ("nCount_SCT" %in% colnames(seurat_obj@meta.data)) {
    nUMI_vec <- seurat_obj@meta.data[cells, "nCount_SCT", drop = TRUE]
  } else {
    da <- DefaultAssay(seurat_obj)
    counts_mat <- tryCatch({
      GetAssayData(seurat_obj, assay = da, layer = "counts")
    }, error = function(e) {
      GetAssayData(seurat_obj, assay = da, slot = "counts")
    })
    counts_mat <- counts_mat[, cells, drop = FALSE]
    nUMI_vec <- Matrix::colSums(counts_mat)
  }

  df_numi <- data.frame(
    nUMI = as.numeric(nUMI_vec),
    class = factor(sce$scDblFinder.class, levels = c("singlet", "doublet"))
  )
  df_numi <- df_numi[is.finite(df_numi$nUMI) & !is.na(df_numi$class), , drop = FALSE]

  if (nrow(df_numi) > 0) {
    print(
      ggplot(df_numi, aes(x = nUMI, fill = class)) +
        geom_histogram(bins = 50, position = "stack") +
        labs(title = "nUMI distribution by doublet class",
             x = "nUMI", y = "Number of barcodes", fill = "Class") +
        theme_classic()
    )
  } else {
    plot.new()
    title("No valid nUMI data to plot")
  }
  dev.off()
}

for (fp in rds_files) {
  message("Processing: ", fp)
  tryCatch({
    process_seurat(fp)
    message("Completed: ", fp)
  }, error = function(e) {
    message("Failed: ", fp, " | ", conditionMessage(e))
  })
}

cat("Processing completed. Files saved in:", args$output_dir, "\n")
