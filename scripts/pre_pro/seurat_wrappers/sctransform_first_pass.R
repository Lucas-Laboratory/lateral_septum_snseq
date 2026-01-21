"
Run a first-pass SCTransform on a combined 10x HDF5 matrix and export variable feature diagnostics.

Required inputs:
- --input: path to input 10x HDF5 file
- --output_dir: output directory for plots and CSV

Outputs:
- Variable feature plots (linear, log2, log10)
- CSV of variable features

CLI flags:
- --input: input 10x HDF5 file
- --output_dir: output directory
- --min_cells: minimum cells per gene to keep (default: 30)
- --variable_features: number of variable features (default: 5000)
- --patterns_remove: semicolon-separated regex patterns to remove (default: 
  ^mt-;[backslash]d+Rik$;^Gm[backslash]d+;os$;os[backslash]d+$;^[0-9]+$;^[0-9]{4,}$;^[A-Z][0-9]{4,}$;^[A-Z]{2}[0-9]{4,}([backslash].[0-9]+)?$;^D[0-9]{1,2}E.*$;^[0-9]{5}$)
  replace backslash with actual backslash in regex
- --plot_prefix: prefix for output plot filenames (default: VarFeat_FirstPass)
Replace backslash with actual backslash in regex
"

suppressPackageStartupMessages(library(optparse))
suppressPackageStartupMessages(library(Seurat))
suppressPackageStartupMessages(library(ggplot2))
suppressPackageStartupMessages(library(ggrepel))

option_list <- list(
  make_option(c("--input"), type = "character", help = "Input 10x HDF5 file"),
  make_option(c("--output_dir", dest = "output_dir"), type = "character", help = "Output directory"),
  make_option(c("--min_cells", dest = "min_cells"), type = "integer", default = 30,
              help = "Minimum cells per gene"),
  make_option(c("--variable_features", dest = "variable_features"), type = "integer", default = 5000,
              help = "Number of variable features"),
  make_option(c("--patterns_remove", dest = "patterns_remove"), type = "character",
              default = "^mt-;\\d+Rik$;^Gm\\d+;os$;os\\d+$;^[0-9]+$;^[0-9]{4,}$;^[A-Z][0-9]{4,}$;^[A-Z]{2}[0-9]{4,}(\\.[0-9]+)?$;^D[0-9]{1,2}E.*$;^[0-9]{5}$",
              help = "Semicolon-separated regex patterns to remove"),
  make_option(c("--plot_prefix", dest = "plot_prefix"), type = "character", default = "VarFeat_FirstPass",
              help = "Prefix for output plot filenames")
)

parser <- OptionParser(option_list = option_list)
args <- parse_args(parser)

if (is.null(args$input) || is.null(args$output_dir)) {
  print_help(parser)
  stop("--input and --output_dir are required", call. = FALSE)
}

if (!dir.exists(args$output_dir)) {
  dir.create(args$output_dir, recursive = TRUE)
}

h5_object <- Read10X_h5(args$input, use.names = TRUE)
seurat_obj <- CreateSeuratObject(h5_object)

patterns_to_remove <- trimws(unlist(strsplit(args$patterns_remove, ";")))
if (length(patterns_to_remove) > 0) {
  features_to_remove <- rownames(seurat_obj)[grepl(paste(patterns_to_remove, collapse = "|"), rownames(seurat_obj))]
  filtered_features <- setdiff(rownames(seurat_obj), features_to_remove)
  seurat_obj <- subset(seurat_obj, features = filtered_features)
}

gene_counts <- rowSums(GetAssayData(seurat_obj, layer = "counts") > 0)
filtered_genes <- names(gene_counts[gene_counts >= args$min_cells])
seurat_obj <- subset(seurat_obj, features = filtered_genes)

total_cells <- ncol(seurat_obj)

seurat_obj <- SCTransform(
  seurat_obj,
  ncells = total_cells,
  residual.features = NULL,
  variable.features.n = args$variable_features,
  do.scale = TRUE,
  do.center = TRUE,
  verbose = TRUE
)

variable_features <- VariableFeatures(seurat_obj, assay = "SCT")
feature_data <- HVFInfo(seurat_obj, assay = "SCT")
feature_data$gene <- rownames(feature_data)
filtered_features <- feature_data[variable_features, , drop = FALSE]
filtered_features <- filtered_features[order(filtered_features$residual_variance, decreasing = TRUE), ]

top10_features <- head(filtered_features, 10)

plot_base <- file.path(args$output_dir, paste0("plot_", args$plot_prefix))

pdf(paste0(plot_base, ".pdf"))
VariableFeaturePlot(seurat_obj, assay = "SCT") +
  theme_minimal() +
  ggtitle("Variable Feature Plot - First Pass") +
  geom_text_repel(
    data = top10_features,
    aes(x = gmean, y = residual_variance, label = gene),
    size = 3, box.padding = 0.5, max.overlaps = Inf
  )
dev.off()

pdf(paste0(plot_base, "_log2.pdf"))
VariableFeaturePlot(seurat_obj, assay = "SCT") +
  theme_minimal() +
  ggtitle("Variable Feature Plot - First Pass") +
  scale_y_continuous(trans = "log2") +
  geom_text_repel(
    data = top10_features,
    aes(x = gmean, y = residual_variance, label = gene),
    size = 3, box.padding = 0.5, max.overlaps = Inf
  )
dev.off()

pdf(paste0(plot_base, "_log10.pdf"))
VariableFeaturePlot(seurat_obj, assay = "SCT") +
  theme_minimal() +
  ggtitle("Variable Feature Plot - First Pass") +
  scale_y_continuous(trans = "log10") +
  geom_text_repel(
    data = top10_features,
    aes(x = gmean, y = residual_variance, label = gene),
    size = 3, box.padding = 0.5, max.overlaps = Inf
  )
dev.off()

write.csv(variable_features, file.path(args$output_dir, paste0("dataframe_", args$plot_prefix, ".csv")), row.names = FALSE)
