"
Compute barcode-level UMI and mitochondrial metrics from 10x HDF5 files and save QC plots and CSVs.

Required inputs:
- --input_dir: directory containing 10x HDF5 files
- --output_dir: directory for output plots and CSVs

Outputs:
- Histogram PDFs for UMI and mitochondrial percentage per input file
- CSVs listing barcodes above mt threshold, outside UMI range, and all barcodes with metrics

CLI flags:
- --input_dir: directory of 10x HDF5 files
- --output_dir: directory for outputs
- --mt_threshold: mitochondrial percent threshold (default: 5)
- --umi_min: minimum UMI threshold (default: 1000)
- --umi_max: maximum UMI threshold (default: 100000)
- --umi_ticks: comma-separated tick marks for log10 UMI axis
- --mt_pattern: regex pattern for mitochondrial genes (default: ^mt-)
- --bins: histogram bins (default: 100)
"

suppressPackageStartupMessages(library(optparse))
suppressPackageStartupMessages(library(Seurat))
suppressPackageStartupMessages(library(ggplot2))
suppressPackageStartupMessages(library(scales))

option_list <- list(
  make_option(c("--input_dir", dest = "input_dir"), type = "character", help = "Directory of 10x HDF5 files"),
  make_option(c("--output_dir", dest = "output_dir"), type = "character", help = "Directory for output files"),
  make_option(c("--mt_threshold", dest = "mt_threshold"), type = "double", default = 5,
              help = "Mitochondrial percent threshold"),
  make_option(c("--umi_min", dest = "umi_min"), type = "double", default = 1000,
              help = "Minimum UMI threshold"),
  make_option(c("--umi_max", dest = "umi_max"), type = "double", default = 100000,
              help = "Maximum UMI threshold"),
  make_option(c("--umi_ticks", dest = "umi_ticks"), type = "character",
              default = "0,10,25,50,100,250,500,1000,2500,5000,10000,25000,50000,100000",
              help = "Comma-separated tick marks for log10 UMI axis"),
  make_option(c("--mt_pattern", dest = "mt_pattern"), type = "character", default = "^mt-",
              help = "Regex pattern for mitochondrial genes"),
  make_option(c("--bins"), type = "integer", default = 100,
              help = "Histogram bins")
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

umi_ticks <- as.numeric(trimws(unlist(strsplit(args$umi_ticks, ","))))

h5_files <- list.files(args$input_dir, pattern = "\\.h5$", full.names = TRUE)

process_h5 <- function(h5_path) {
  file_base <- tools::file_path_sans_ext(basename(h5_path))
  data <- Read10X_h5(h5_path)
  seurat_obj <- CreateSeuratObject(counts = data, min.cells = 0, min.features = 0)
  metadata <- seurat_obj@meta.data
  metadata$barcode <- rownames(metadata)
  metadata$total_UMI <- metadata$nCount_RNA
  mt_genes <- grep(args$mt_pattern, rownames(seurat_obj), value = TRUE)
  if (length(mt_genes) > 0) {
    metadata$pct_mt <- PercentageFeatureSet(seurat_obj, pattern = args$mt_pattern)
  } else {
    metadata$pct_mt <- rep(NA, nrow(metadata))
  }

  p1 <- ggplot(metadata, aes(x = total_UMI)) +
    geom_histogram(bins = args$bins, fill = "dodgerblue", color = "black") +
    scale_x_log10(
      breaks = umi_ticks[umi_ticks > 0],
      labels = scales::label_number()
    ) +
    labs(
      title = paste("Total UMIs per Barcode -", file_base),
      x = "Total UMIs (log10 scale)",
      y = "Count"
    ) +
    theme_minimal()

  p2 <- ggplot(metadata, aes(x = pct_mt)) +
    geom_histogram(bins = args$bins, fill = "firebrick", color = "black") +
    labs(
      title = paste("Percent mt-RNA per Barcode -", file_base),
      x = "Percent mt-RNA",
      y = "Count"
    ) +
    theme_minimal()

  pdf(file.path(args$output_dir, paste0(file_base, "_UMI_hist.pdf")))
  print(p1)
  dev.off()

  pdf(file.path(args$output_dir, paste0(file_base, "_mtRNA_hist.pdf")))
  print(p2)
  dev.off()

  above_mt <- metadata[!is.na(metadata$pct_mt) & metadata$pct_mt > args$mt_threshold, c("barcode", "pct_mt")]
  above_below_umi <- metadata[
    metadata$total_UMI > args$umi_max | metadata$total_UMI < args$umi_min,
    c("barcode", "total_UMI")
  ]

  write.csv(
    above_mt,
    file.path(args$output_dir, paste0(file_base, "_above_mt.csv")),
    row.names = FALSE
  )
  write.csv(
    above_below_umi,
    file.path(args$output_dir, paste0(file_base, "_above_below_UMI.csv")),
    row.names = FALSE
  )
  write.csv(
    metadata[, c("barcode", "total_UMI", "pct_mt")],
    file.path(args$output_dir, paste0(file_base, "_all_barcodes.csv")),
    row.names = FALSE
  )
}

lapply(h5_files, process_h5)

cat("Processing complete. Files saved in:", args$output_dir, "\n")
