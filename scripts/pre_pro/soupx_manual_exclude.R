"
Run SoupX contamination correction with optional barcode exclusion and diagnostic plots.

Required inputs:
- --filtered_h5: filtered 10x HDF5 file
- --raw_h5: raw 10x HDF5 file
- --output_dir: output directory
- --sample_label: label for outputs

Outputs:
- Seurat object RDS, UMAP plot, droplet rank plot
- SoupX corrected counts (H5 and RDS)
- SoupChannel summary and diagnostics

CLI flags:
- --filtered_h5: filtered 10x HDF5 file
- --raw_h5: raw 10x HDF5 file
- --output_dir: output directory
- --sample_label: label for outputs
- --exclude_barcodes: CSV with barcodes to exclude from contamination estimation
- --rapid_markers: CSV of marker genes for diagnostics
- --kind_csv: CSV mapping cell_id to kind_name
- --kind_column: kind column name (default: kind_name)
- --cell_id_column: cell ID column name (default: cell_id)
- --umi_threshold: droplet rank threshold (default: 500)
- --nonexpressed_genes: CSV with columns cell_type,gene for non-expressed sets
- --umap_dims: UMAP dims (default: 1:50)
- --neighbors_dims: neighbors dims (default: 1:50)
"

suppressPackageStartupMessages(library(optparse))
suppressPackageStartupMessages(library(Seurat))
suppressPackageStartupMessages(library(SoupX))
suppressPackageStartupMessages(library(ggplot2))
suppressPackageStartupMessages(library(dplyr))
suppressPackageStartupMessages(library(hdf5r))
suppressPackageStartupMessages(library(Matrix))

option_list <- list(
  make_option(c("--filtered_h5", dest = "filtered_h5"), type = "character", help = "Filtered 10x HDF5 file"),
  make_option(c("--raw_h5", dest = "raw_h5"), type = "character", help = "Raw 10x HDF5 file"),
  make_option(c("--output_dir", dest = "output_dir"), type = "character", help = "Output directory"),
  make_option(c("--sample_label", dest = "sample_label"), type = "character", help = "Sample label"),
  make_option(c("--exclude_barcodes", dest = "exclude_barcodes"), type = "character", default = NULL,
              help = "CSV with barcodes to exclude"),
  make_option(c("--rapid_markers", dest = "rapid_markers"), type = "character", default = NULL,
              help = "CSV of marker genes"),
  make_option(c("--kind_csv", dest = "kind_csv"), type = "character", default = NULL,
              help = "CSV mapping cell_id to kind_name"),
  make_option(c("--kind_column", dest = "kind_column"), type = "character", default = "kind_name",
              help = "Kind column name"),
  make_option(c("--cell_id_column", dest = "cell_id_column"), type = "character", default = "cell_id",
              help = "Cell ID column name"),
  make_option(c("--umi_threshold", dest = "umi_threshold"), type = "integer", default = 500,
              help = "Droplet rank UMI threshold"),
  make_option(c("--nonexpressed_genes", dest = "nonexpressed_genes"), type = "character", default = NULL,
              help = "CSV with columns cell_type,gene"),
  make_option(c("--umap_dims", dest = "umap_dims"), type = "character", default = "1:50",
              help = "UMAP dims"),
  make_option(c("--neighbors_dims", dest = "neighbors_dims"), type = "character", default = "1:50",
              help = "Neighbors dims")
)

parser <- OptionParser(option_list = option_list)
args <- parse_args(parser)

if (is.null(args$filtered_h5) || is.null(args$raw_h5) || is.null(args$output_dir) || is.null(args$sample_label)) {
  print_help(parser)
  stop("--filtered_h5, --raw_h5, --output_dir, and --sample_label are required", call. = FALSE)
}

if (!dir.exists(args$output_dir)) {
  dir.create(args$output_dir, showWarnings = FALSE, recursive = TRUE)
}

parse_dims <- function(dims_str) {
  if (grepl(":", dims_str)) {
    parts <- strsplit(dims_str, ":")[[1]]
    as.integer(seq(as.integer(parts[1]), as.integer(parts[2])))
  } else {
    as.integer(trimws(unlist(strsplit(dims_str, ","))))
  }
}

umap_dims <- parse_dims(args$umap_dims)
neighbor_dims <- parse_dims(args$neighbors_dims)

filtered_matrix <- Read10X_h5(args$filtered_h5, use.names = TRUE)[["Gene Expression"]]
raw_matrix <- Read10X_h5(args$raw_h5, use.names = TRUE)[["Gene Expression"]]

if (!inherits(filtered_matrix, "dgCMatrix")) filtered_matrix <- as(filtered_matrix, "dgCMatrix")
if (!inherits(raw_matrix, "dgCMatrix")) raw_matrix <- as(raw_matrix, "dgCMatrix")

rownames(raw_matrix) <- make.unique(rownames(raw_matrix))
rownames(filtered_matrix) <- make.unique(rownames(filtered_matrix))

common_genes <- intersect(rownames(raw_matrix), rownames(filtered_matrix))
if (length(common_genes) < 2) stop("No overlapping genes between raw and filtered matrices.")
raw_matrix <- raw_matrix[common_genes, , drop = FALSE]
filtered_matrix <- filtered_matrix[common_genes, , drop = FALSE]

common_bcs <- intersect(colnames(filtered_matrix), colnames(raw_matrix))
filtered_matrix <- filtered_matrix[, common_bcs, drop = FALSE]

keep_genes <- (Matrix::rowSums(raw_matrix) > 0) | (Matrix::rowSums(filtered_matrix) > 0)
raw_matrix <- raw_matrix[keep_genes, , drop = FALSE]
filtered_matrix <- filtered_matrix[keep_genes, , drop = FALSE]

if (nrow(raw_matrix) < 2 || ncol(raw_matrix) < 2) stop("Raw matrix must be at least 2x2 after harmonization.")
if (nrow(filtered_matrix) < 2 || ncol(filtered_matrix) < 2) stop("Filtered matrix must be at least 2x2 after harmonization.")

seurat_obj <- CreateSeuratObject(counts = filtered_matrix, assay = "RNA", min.cells = 0, min.features = 0)
seurat_obj <- SCTransform(seurat_obj, verbose = TRUE)
seurat_obj <- RunPCA(seurat_obj, verbose = TRUE)
seurat_obj <- RunUMAP(seurat_obj, dims = umap_dims, verbose = TRUE)
seurat_obj <- FindNeighbors(seurat_obj, dims = neighbor_dims, verbose = TRUE)
seurat_obj <- FindClusters(seurat_obj, verbose = TRUE)

if (!is.null(args$kind_csv)) {
  mapmy_data <- read.csv(args$kind_csv, stringsAsFactors = FALSE)
  if (!(args$cell_id_column %in% colnames(mapmy_data)) || !(args$kind_column %in% colnames(mapmy_data))) {
    stop("kind-csv missing required columns.", call. = FALSE)
  }
  mapmy_data$kind_name <- dplyr::case_when(
    grepl("Gaba", mapmy_data[[args$kind_column]], ignore.case = TRUE) ~ "Gaba",
    grepl("Glut", mapmy_data[[args$kind_column]], ignore.case = TRUE) ~ "Glut",
    TRUE ~ mapmy_data[[args$kind_column]]
  )
  seurat_obj@meta.data <- seurat_obj@meta.data %>%
    tibble::rownames_to_column(var = "cell_id") %>%
    left_join(mapmy_data, by = setNames("cell_id", args$cell_id_column)) %>%
    tibble::column_to_rownames(var = "cell_id")
}

umap_cluster_plot <- DimPlot(seurat_obj, reduction = "umap", group.by = "seurat_clusters", label = TRUE, shuffle = TRUE, label.box = TRUE) +
  ggtitle("UMAP by Cluster") +
  theme_minimal()

pdf(file = file.path(args$output_dir, paste0("UMAP_by_Cluster_", args$sample_label, ".pdf")))
print(umap_cluster_plot)
dev.off()

saveRDS(seurat_obj, file.path(args$output_dir, paste0("seurat-object_", args$sample_label, ".rds")))

total_UMIs_raw <- colSums(raw_matrix)
total_UMIs_filtered <- colSums(filtered_matrix)

droplet_data <- data.frame(
  barcode = names(total_UMIs_raw),
  total_UMIs = total_UMIs_raw
) %>%
  filter(total_UMIs > 0) %>%
  arrange(desc(total_UMIs)) %>%
  mutate(
    droplet_number = row_number(),
    filtered = barcode %in% names(total_UMIs_filtered)
  )

droplet_data$filtered <- factor(droplet_data$filtered, levels = c(TRUE, FALSE), labels = c("Filtered", "Background"))

log_breaks <- c(5, 10, 50, 100, 500, 1000, 5000, 10000, 50000, 100000, 500000, 1e6, 5e6, 1e7)

droplet_rank_plot <- ggplot(droplet_data, aes(x = droplet_number, y = total_UMIs, color = filtered)) +
  geom_line(linewidth = 0.8) +
  geom_hline(yintercept = args$umi_threshold, linetype = "dotted", color = "firebrick3", linewidth = 0.8) +
  annotate(
    "text",
    x = max(droplet_data$droplet_number) * 0.2,
    y = args$umi_threshold * 1.2,
    label = paste("Threshold =", args$umi_threshold, "UMIs"),
    color = "firebrick3",
    size = 3
  ) +
  scale_x_log10(labels = scales::comma) +
  scale_y_log10(breaks = log_breaks, labels = scales::comma) +
  scale_color_manual(values = c("Filtered" = "dodgerblue3", "Background" = "black")) +
  annotation_logticks(sides = "lb") +
  labs(title = "Droplet Rank vs. UMI Count", x = "Number of Droplets", y = "Total UMI Count") +
  theme_minimal()

pdf(file.path(args$output_dir, paste0("droplet_rank_vs_UMI_", args$sample_label, ".pdf")))
print(droplet_rank_plot)
dev.off()

sc <- SoupChannel(raw_matrix, filtered_matrix, calcSoupProfile = TRUE)

meta <- seurat_obj@meta.data
umap <- seurat_obj@reductions$umap@cell.embeddings

sc <- setDR(sc, umap)
sc <- setClusters(sc, setNames(meta$seurat_clusters, rownames(meta)))

if (!is.null(args$exclude_barcodes)) {
  exclude_df <- read.csv(args$exclude_barcodes, stringsAsFactors = FALSE)
  if (!"barcode" %in% colnames(exclude_df)) stop("Exclude CSV must have a column named 'barcode'.")
  exclude_vec <- as.character(exclude_df$barcode)
  exclude_vec <- exclude_vec[!is.na(exclude_vec) & nzchar(exclude_vec)]
  all_cells <- rownames(sc$metaData)
  use_mask <- !(all_cells %in% exclude_vec)
  names(use_mask) <- all_cells
  sc$metaData$useToEst <- use_mask
}

nonExpressedGeneList <- list(
  Gaba = c("Slc32a1", "Gad1", "Gad2"),
  Oligo = c("Mog", "Mobp"),
  Glut = c("Slc17a6", "Slc17a7"),
  Astro = c("Aldoc", "Slc1a2", "Etnppl"),
  OPC = c("Pdgfra", "Sox10", "Vcan"),
  Endo = c("Mecom", "Adgrl4"),
  Microglia = c("Itgam", "Inpp5d", "Ikzf1"),
  Peri = c("Pdgfrb", "Slc38a11"),
  VLMC = c("Dcn", "Bmp6"),
  CHOR = c("Ttr", "Prlr", "Folr1")
)

if (!is.null(args$nonexpressed_genes)) {
  ne <- read.csv(args$nonexpressed_genes, stringsAsFactors = FALSE)
  if (!all(c("cell_type", "gene") %in% colnames(ne))) {
    stop("nonexpressed-genes CSV must have columns cell_type and gene.", call. = FALSE)
  }
  nonExpressedGeneList <- split(ne$gene, ne$cell_type)
}

if (!is.null(args$kind_csv)) {
  cell_types <- meta[[args$kind_column]]
  names(cell_types) <- rownames(meta)
  available_cell_types <- unique(cell_types[!is.na(cell_types)])
  nonExpressedGeneList <- nonExpressedGeneList[names(nonExpressedGeneList) %in% available_cell_types]
  nonExpressedGeneList <- lapply(nonExpressedGeneList, function(genes) intersect(genes, rownames(sc$toc)))
  nonExpressedGeneList <- Filter(function(genes) length(genes) > 0, nonExpressedGeneList)
  if (length(nonExpressedGeneList) > 0) {
    gene_set_names <- names(nonExpressedGeneList)
    useToEst <- matrix(FALSE, nrow = length(colnames(sc$toc)), ncol = length(gene_set_names),
                       dimnames = list(colnames(sc$toc), gene_set_names))
    for (cell in colnames(sc$toc)) {
      cell_type <- cell_types[cell]
      if (!is.na(cell_type)) {
        for (gene_set in gene_set_names) {
          if (cell_type == "Other") {
            useToEst[cell, gene_set] <- !(gene_set %in% c("Oligodendrocyte", "Glutamatergic"))
          } else if (cell_type != gene_set) {
            useToEst[cell, gene_set] <- TRUE
          }
        }
      }
    }
    if (!is.null(args$exclude_barcodes)) {
      excluded_cells <- intersect(colnames(sc$toc), names(sc$metaData$useToEst)[!sc$metaData$useToEst])
      if (length(excluded_cells) > 0) {
        useToEst[excluded_cells, ] <- FALSE
      }
    }
    sc <- calculateContaminationFraction(sc, nonExpressedGeneList, useToEst)
  }
}

autoEst_pdf <- file.path(args$output_dir, paste0("autoEstCont_", args$sample_label, ".pdf"))
pdf(file = autoEst_pdf)
sc <- autoEstCont(sc, doPlot = TRUE, verbose = TRUE, forceAccept = TRUE)
dev.off()

corrected_counts <- adjustCounts(sc, verbose = 2, clusters = NULL, method = "subtraction", roundToInt = TRUE)

if ("est" %in% colnames(sc$soupProfile)) {
  sc_background <- sc$soupProfile[order(sc$soupProfile$est, decreasing = TRUE), ]
  write.csv(sc_background, file.path(args$output_dir, paste0("background-gene-counts_", args$sample_label, ".csv")), row.names = TRUE)
}

corrected_h5_output <- file.path(args$output_dir, paste0("soupx-corrected-counts_", args$sample_label, ".h5"))

corrected_counts_sparse <- as(corrected_counts, "dgCMatrix")

genes <- rownames(corrected_counts_sparse)
barcodes <- colnames(corrected_counts_sparse)
data <- corrected_counts_sparse@x
indices <- corrected_counts_sparse@i
indptr <- corrected_counts_sparse@p
shape <- c(nrow(corrected_counts_sparse), ncol(corrected_counts_sparse))

if (file.exists(corrected_h5_output)) {
  file.remove(corrected_h5_output)
}

h5_file <- H5File$new(corrected_h5_output, mode = "w")
h5_file$create_group("matrix")
h5_file$create_group("matrix/features")

h5_file[["matrix/data"]] <- data
h5_file[["matrix/indices"]] <- indices
h5_file[["matrix/indptr"]] <- indptr
h5_file[["matrix/shape"]] <- shape
h5_file[["matrix/barcodes"]] <- as.character(barcodes)
h5_file[["matrix/features/name"]] <- as.character(genes)
h5_file[["matrix/features/id"]] <- as.character(genes)
h5_file[["matrix/features/feature_type"]] <- rep("Gene Expression", length(genes))

h5_file$close()

umap_df <- data.frame(x = sc$metaData$umap_1, y = sc$metaData$umap_2)
rownames(umap_df) <- rownames(sc$metaData)

if (!is.null(args$rapid_markers)) {
  rapid_markers <- read.csv(args$rapid_markers, stringsAsFactors = FALSE)
  rapid_markers_genes <- rapid_markers[[1]]
  valid_markers <- rapid_markers_genes[rapid_markers_genes %in% rownames(sc$toc)]

  top_background <- if (exists("sc_background")) head(rownames(sc_background), 50) else character(0)
  if (length(top_background) > 0) {
    change_map_pdf <- file.path(args$output_dir, paste0("plotAll-top50-ChangeMap_", args$sample_label, ".pdf"))
    pdf(change_map_pdf)
    for (gene_identity in top_background) {
      p <- plotChangeMap(sc, cleanedMatrix = corrected_counts, geneSet = gene_identity, DR = umap_df) +
        ggtitle(paste(gene_identity, "-", args$sample_label))
      print(p)
    }
    dev.off()
  }

  if (length(valid_markers) > 0) {
    change_map_pdf <- file.path(args$output_dir, paste0("plotAll-rapidMarkers-ChangeMap_", args$sample_label, ".pdf"))
    pdf(change_map_pdf)
    for (gene_identity in valid_markers) {
      p <- plotChangeMap(sc, cleanedMatrix = corrected_counts, geneSet = gene_identity, DR = umap_df) +
        ggtitle(paste(gene_identity, "-", args$sample_label))
      print(p)
    }
    dev.off()

    marker_map_pdf <- file.path(args$output_dir, paste0("plotMarkerMap_AllMarkers_", args$sample_label, ".pdf"))
    pdf(marker_map_pdf)
    for (gene_identity in valid_markers) {
      p <- plotMarkerMap(sc, geneSet = gene_identity, DR = umap_df) +
        ggtitle(paste(gene_identity, "-", args$sample_label))
      print(p)
    }
    dev.off()
  }
}

soup_channel_txt <- file.path(args$output_dir, paste0("SoupChannel_summary_", args$sample_label, ".txt"))
sink(soup_channel_txt)
print(str(sc))
sink()

saveRDS(sc, file = file.path(args$output_dir, paste0("SoupChannel_", args$sample_label, ".rds")))
saveRDS(corrected_counts, file = file.path(args$output_dir, paste0("SoupX-corrected-data_", args$sample_label, ".rds")))
