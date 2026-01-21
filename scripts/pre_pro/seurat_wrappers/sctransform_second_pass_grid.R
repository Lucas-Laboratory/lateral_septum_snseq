"
Run a second-pass SCTransform and grid-search clustering/UMAP parameters on a 10x HDF5 input.

Required inputs:
- --input: path to input 10x HDF5 file
- --features_csv: CSV of variable features from first pass
- --output_dir: output directory

Outputs:
- Variable feature plots (linear, log2, log10)
- PCA scree and loading heatmaps
- UMAP plots, barcode/cluster embeddings CSVs, and Seurat object RDS files per grid setting

CLI flags:
- --input: input 10x HDF5 file
- --features_csv: CSV with variable features
- --output_dir: output directory
- --file_label: label for output files (default: sample)
- --feature_column: column name in features CSV (default: x)
- --dims: PCA dimensions for clustering (default: 1:50)
- --npcs: number of PCs to compute (default: 100)
- --heatmap_dims: number of PCA heatmaps (default: 50)
- --k_params: comma-separated k.param values (default: 15)
- --resolutions: comma-separated resolution values (default: 0.5)
- --metric: neighbor metric (default: cosine)
- --algorithm: clustering algorithm (default: 2)
- --umap_neighbors: UMAP neighbors (default: 50)
- --umap_min_dist: UMAP min.dist (default: 0.4)
- --umap_repulsion: UMAP repulsion strength (default: 1)
"

suppressPackageStartupMessages(library(optparse))
suppressPackageStartupMessages(library(Seurat))
suppressPackageStartupMessages(library(ggplot2))
suppressPackageStartupMessages(library(ggrepel))

option_list <- list(
  make_option(c("--input"), type = "character", help = "Input 10x HDF5 file"),
  make_option(c("--features_csv", dest = "features_csv"), type = "character", help = "CSV with variable features"),
  make_option(c("--output_dir", dest = "output_dir"), type = "character", help = "Output directory"),
  make_option(c("--file_label", dest = "file_label"), type = "character", default = "sample",
              help = "Label for output files"),
  make_option(c("--feature_column", dest = "feature_column"), type = "character", default = "x",
              help = "Feature column name in CSV"),
  make_option(c("--dims"), type = "character", default = "1:50",
              help = "PCA dims for clustering"),
  make_option(c("--npcs"), type = "integer", default = 100,
              help = "Number of PCs"),
  make_option(c("--heatmap_dims", dest = "heatmap_dims"), type = "integer", default = 50,
              help = "Number of PCA heatmap dimensions"),
  make_option(c("--k_params", dest = "k_params"), type = "character", default = "15",
              help = "Comma-separated k.param values"),
  make_option(c("--resolutions"), type = "character", default = "0.5",
              help = "Comma-separated resolution values"),
  make_option(c("--metric"), type = "character", default = "cosine",
              help = "Neighbor metric"),
  make_option(c("--algorithm"), type = "integer", default = 2,
              help = "Clustering algorithm"),
  make_option(c("--umap_neighbors", dest = "umap_neighbors"), type = "integer", default = 50,
              help = "UMAP neighbors"),
  make_option(c("--umap_min_dist", dest = "umap_min_dist"), type = "double", default = 0.4,
              help = "UMAP min.dist"),
  make_option(c("--umap_repulsion", dest = "umap_repulsion"), type = "double", default = 1,
              help = "UMAP repulsion strength")
)

parser <- OptionParser(option_list = option_list)
args <- parse_args(parser)

if (is.null(args$input) || is.null(args$features_csv) || is.null(args$output_dir)) {
  print_help(parser)
  stop("--input, --features_csv, and --output_dir are required", call. = FALSE)
}

if (!dir.exists(args$output_dir)) {
  dir.create(args$output_dir, recursive = TRUE)
}

parse_dims <- function(dims_str) {
  if (grepl(":", dims_str)) {
    parts <- strsplit(dims_str, ":")[[1]]
    as.integer(seq(as.integer(parts[1]), as.integer(parts[2])))
  } else {
    as.integer(trimws(unlist(strsplit(dims_str, ","))))
  }
}

dims_set <- parse_dims(args$dims)

parse_numeric_list <- function(x) {
  as.numeric(trimws(unlist(strsplit(x, ","))))
}

k_param_list <- parse_numeric_list(args$k_params)
res_list <- parse_numeric_list(args$resolutions)

h5_object <- Read10X_h5(args$input, use.names = TRUE)
seurat_obj <- CreateSeuratObject(h5_object)

feature_list <- read.csv(args$features_csv, stringsAsFactors = FALSE)
if (!(args$feature_column %in% colnames(feature_list))) {
  stop("Feature column not found in features CSV.", call. = FALSE)
}

variable_features <- feature_list[[args$feature_column]]
variable_features <- intersect(variable_features, rownames(seurat_obj))

total_cells <- ncol(seurat_obj)

seurat_obj <- SCTransform(
  seurat_obj,
  ncells = total_cells,
  residual.features = variable_features,
  do.scale = TRUE,
  do.center = TRUE,
  verbose = TRUE
)

feature_data <- HVFInfo(seurat_obj, assay = "SCT")
feature_data$gene <- rownames(feature_data)
variable_features <- VariableFeatures(seurat_obj)
filtered_features <- feature_data[variable_features, , drop = FALSE]
filtered_features <- filtered_features[order(filtered_features$residual_variance, decreasing = TRUE), ]

top10_features <- head(filtered_features, 10)

pdf(file.path(args$output_dir, paste0("plot-VarFeat_SecondPass_", args$file_label, ".pdf")))
VariableFeaturePlot(seurat_obj, assay = "SCT") +
  theme_minimal() +
  ggtitle(paste0("Variable Feature Plot - Second Pass - ", args$file_label)) +
  geom_text_repel(
    data = top10_features,
    aes(x = gmean, y = residual_variance, label = gene),
    size = 3, box.padding = 0.5, max.overlaps = Inf
  )
dev.off()

pdf(file.path(args$output_dir, paste0("plot-VarFeat_log2_SecondPass_", args$file_label, ".pdf")))
VariableFeaturePlot(seurat_obj, assay = "SCT") +
  theme_minimal() +
  ggtitle(paste0("Log2 Variable Feature Plot - Second Pass - ", args$file_label)) +
  scale_y_continuous(trans = "log2") +
  geom_text_repel(
    data = top10_features,
    aes(x = gmean, y = residual_variance, label = gene),
    size = 3, box.padding = 0.5, max.overlaps = Inf
  )
dev.off()

pdf(file.path(args$output_dir, paste0("plot-VarFeat_log10_SecondPass_", args$file_label, ".pdf")))
VariableFeaturePlot(seurat_obj, assay = "SCT") +
  theme_minimal() +
  ggtitle(paste0("Log10 Variable Feature Plot - Second Pass - ", args$file_label)) +
  scale_y_continuous(trans = "log10") +
  geom_text_repel(
    data = top10_features,
    aes(x = gmean, y = residual_variance, label = gene),
    size = 3, box.padding = 0.5, max.overlaps = Inf
  )
dev.off()

seurat_obj <- RunPCA(seurat_obj, assay = "SCT", npcs = args$npcs, features = variable_features, verbose = TRUE)

pdf(file.path(args$output_dir, paste0("plot-Scree_", args$file_label, ".pdf")))
ElbowPlot(seurat_obj, ndims = args$npcs)
dev.off()

pdf(file.path(args$output_dir, paste0("plot-PCALoadingHeatmap_", args$file_label, ".pdf")))
par(mfrow = c(1, 1))
for (dim_idx in seq_len(args$heatmap_dims)) {
  DimHeatmap(seurat_obj, dims = dim_idx, cells = 500, balanced = TRUE)
}
dev.off()

for (k_param_value in k_param_list) {
  for (res_value in res_list) {
    output_subdir <- file.path(args$output_dir, paste0(args$file_label, "_k-", k_param_value, "_res-", res_value))
    if (!dir.exists(output_subdir)) {
      dir.create(output_subdir, recursive = TRUE)
    }

    seurat_obj <- FindNeighbors(
      seurat_obj,
      dims = dims_set,
      k.param = k_param_value,
      nn.method = "rann",
      annoy.metric = args$metric,
      verbose = TRUE
    )

    seurat_obj <- FindClusters(
      seurat_obj,
      algorithm = args$algorithm,
      resolution = res_value,
      group.singletons = TRUE,
      verbose = TRUE
    )

    seurat_obj <- RunUMAP(
      seurat_obj,
      dims = dims_set,
      min.dist = args$umap_min_dist,
      metric = args$metric,
      umap.method = "uwot",
      n.neighbors = args$umap_neighbors,
      repulsion.strength = args$umap_repulsion,
      verbose = TRUE
    )

    dims_set_cleaned <- paste0(min(dims_set), "-", max(dims_set))
    file_name <- paste0(
      "plot-UMAP_SecondPass_",
      args$file_label,
      "_dims-", dims_set_cleaned,
      "_kparam-", k_param_value,
      "_metric-", args$metric,
      "_algo-", args$algorithm,
      "_res-", res_value,
      "_opt-", args$umap_min_dist,
      "_umapneighbors-", args$umap_neighbors,
      "_umaprepel-", args$umap_repulsion,
      ".pdf"
    )

    pdf(file.path(output_subdir, file_name))
    p <- DimPlot(
      seurat_obj,
      label = TRUE,
      shuffle = TRUE,
      label.size = 2,
      label.box = TRUE,
      repel = FALSE,
      reduction = "umap"
    ) +
      theme_minimal() +
      theme(
        aspect.ratio = 1,
        legend.position = "right",
        legend.box = "vertical"
      )
    print(p)
    dev.off()

    umap_coords <- Embeddings(seurat_obj, "umap")
    clusters <- Idents(seurat_obj)
    barcode_data <- data.frame(
      Barcode = rownames(umap_coords),
      Cluster = clusters,
      UMAP_1 = umap_coords[, 1],
      UMAP_2 = umap_coords[, 2]
    )

    file_name <- paste0(
      "dataframe-BarcodeClusterUMAP_SecondPass_",
      args$file_label,
      "_dims-", dims_set_cleaned,
      "_kparam-", k_param_value,
      "_metric-", args$metric,
      "_algo-", args$algorithm,
      "_res-", res_value,
      "_opt-", args$umap_min_dist,
      "_umapneighbors-", args$umap_neighbors,
      "_umaprepel-", args$umap_repulsion,
      ".csv"
    )

    write.csv(barcode_data, file.path(output_subdir, file_name), row.names = FALSE)

    file_name <- paste0(
      "datafile-ClusteredSeuratObject_SecondPass_",
      args$file_label,
      "_dims-", dims_set_cleaned,
      "_kparam-", k_param_value,
      "_metric-", args$metric,
      "_algo-", args$algorithm,
      "_res-", res_value,
      "_opt-", args$umap_min_dist,
      ".rds"
    )

    saveRDS(seurat_obj, file.path(output_subdir, file_name))
  }
}
