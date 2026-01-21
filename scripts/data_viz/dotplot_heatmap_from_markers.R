"
Create dot plots and heatmaps for marker genes using differential expression results.

Required inputs:
- --markers: marker CSV file with gene column
- --de_csv: differential expression CSV file
- --output_dir: output directory

Outputs:
- PDF dot plot and heatmap files

CLI flags:
- --markers: marker CSV file
- --de_csv: differential expression CSV file
- --output_dir: output directory
- --gene_column: marker gene column name (default: gene)
- --cluster_column: cluster column name in DE table (default: cluster)
- --lfc_column: log fold change column name (default: lfc_mean)
- --nz_column: non-zero proportion column name (default: non_zeros_proportion1)
- --fdr_column: FDR significance column name (default: is_de_fdr_0.05)
- --clusters_include: comma-separated cluster IDs to include
- --cluster_names: comma-separated cluster display names
- --max_bubble_size: max dot size (default: 5)
- --plot_height: plot height in inches (default: 7)
- --plot_width: plot width in inches (default: 5)
- --lfc_limit: absolute cap for LFC color scale (default: 3.5)
- --dot_low: dot plot low color (default: dodgerblue)
- --dot_mid: dot plot mid color (default: white)
- --dot_high: dot plot high color (default: firebrick)
- --heat_low: heatmap low color (default: darkblue)
- --heat_mid: heatmap mid color (default: black)
- --heat_high: heatmap high color (default: yellow)
"

suppressPackageStartupMessages(library(optparse))
suppressPackageStartupMessages(library(ggplot2))
suppressPackageStartupMessages(library(dplyr))
suppressPackageStartupMessages(library(tidyr))

option_list <- list(
  make_option(c("--markers"), type = "character", help = "Marker CSV file"),
  make_option(c("--de_csv", dest = "de_csv"), type = "character", help = "Differential expression CSV file"),
  make_option(c("--output_dir", dest = "output_dir"), type = "character", help = "Output directory"),
  make_option(c("--gene_column", dest = "gene_column"), type = "character", default = "gene",
              help = "Marker gene column name"),
  make_option(c("--cluster_column", dest = "cluster_column"), type = "character", default = "cluster",
              help = "Cluster column name"),
  make_option(c("--lfc_column", dest = "lfc_column"), type = "character", default = "lfc_mean",
              help = "Log fold change column name"),
  make_option(c("--nz_column", dest = "nz_column"), type = "character", default = "non_zeros_proportion1",
              help = "Non-zero proportion column name"),
  make_option(c("--fdr_column", dest = "fdr_column"), type = "character", default = "is_de_fdr_0.05",
              help = "FDR significance column name"),
  make_option(c("--clusters_include", dest = "clusters_include"), type = "character", default = NULL,
              help = "Comma-separated cluster IDs to include"),
  make_option(c("--cluster_names", dest = "cluster_names"), type = "character", default = NULL,
              help = "Comma-separated cluster display names"),
  make_option(c("--max_bubble_size", dest = "max_bubble_size"), type = "double", default = 5,
              help = "Max dot size"),
  make_option(c("--plot_height", dest = "plot_height"), type = "double", default = 7,
              help = "Plot height in inches"),
  make_option(c("--plot_width", dest = "plot_width"), type = "double", default = 5,
              help = "Plot width in inches"),
  make_option(c("--lfc_limit", dest = "lfc_limit"), type = "double", default = 3.5,
              help = "Absolute cap for LFC color scale"),
  make_option(c("--dot_low", dest = "dot_low"), type = "character", default = "dodgerblue",
              help = "Dot plot low color"),
  make_option(c("--dot_mid", dest = "dot_mid"), type = "character", default = "white",
              help = "Dot plot mid color"),
  make_option(c("--dot_high", dest = "dot_high"), type = "character", default = "firebrick",
              help = "Dot plot high color"),
  make_option(c("--heat_low", dest = "heat_low"), type = "character", default = "darkblue",
              help = "Heatmap low color"),
  make_option(c("--heat_mid", dest = "heat_mid"), type = "character", default = "black",
              help = "Heatmap mid color"),
  make_option(c("--heat_high", dest = "heat_high"), type = "character", default = "yellow",
              help = "Heatmap high color")
)

parser <- OptionParser(option_list = option_list)
args <- parse_args(parser)

if (is.null(args$markers) || is.null(args$de_csv) || is.null(args$output_dir)) {
  print_help(parser)
  stop("--markers, --de_csv, and --output_dir are required", call. = FALSE)
}

if (!dir.exists(args$output_dir)) {
  dir.create(args$output_dir, recursive = TRUE)
}

marker_genes <- read.csv(args$markers, stringsAsFactors = FALSE, check.names = FALSE)
if (!(args$gene_column %in% colnames(marker_genes))) {
  stop("Marker CSV missing gene column.", call. = FALSE)
}

if ("rank" %in% colnames(marker_genes)) {
  marker_genes <- marker_genes %>% arrange(desc(.data[["rank"]]))
}

de_data <- read.csv(args$de_csv, stringsAsFactors = FALSE, check.names = FALSE)

output_base <- paste0(
  tools::file_path_sans_ext(basename(args$markers)),
  "_",
  tools::file_path_sans_ext(basename(args$de_csv))
)
output_file_path <- file.path(args$output_dir, paste0(output_base, ".pdf"))

clusters_to_include <- NULL
cluster_new_names <- NULL
if (!is.null(args$clusters_include) && nchar(args$clusters_include) > 0) {
  clusters_to_include <- trimws(unlist(strsplit(args$clusters_include, ",")))
}
if (!is.null(args$cluster_names) && nchar(args$cluster_names) > 0) {
  cluster_new_names <- trimws(unlist(strsplit(args$cluster_names, ",")))
}

create_dot_plot <- function(data, markers, output_file) {
  data_filtered <- data %>%
    filter(.data[[args$gene_column]] %in% markers[[args$gene_column]]) %>%
    mutate(
      lfc_value = suppressWarnings(as.numeric(.data[[args$lfc_column]])),
      nz_value = suppressWarnings(as.numeric(.data[[args$nz_column]])),
      cluster_value = suppressWarnings(as.numeric(as.character(.data[[args$cluster_column]]))),
      fdr_sig = case_when(
        .data[[args$fdr_column]] %in% c(TRUE, "True", "true", "TRUE", 1, "1") ~ TRUE,
        .data[[args$fdr_column]] %in% c(FALSE, "False", "false", "FALSE", 0, "0") ~ FALSE,
        TRUE ~ NA
      )
    ) %>%
    arrange(factor(.data[[args$gene_column]], levels = markers[[args$gene_column]]), cluster_value)

  if (!is.null(clusters_to_include)) {
    clust_include_num <- suppressWarnings(as.numeric(clusters_to_include))
    valid_idx <- !is.na(clust_include_num)
    clust_include_num <- clust_include_num[valid_idx]
    data_filtered <- data_filtered %>% filter(cluster_value %in% clust_include_num)
    data_filtered <- data_filtered %>% mutate(cluster_factor = factor(cluster_value, levels = clust_include_num))
    if (!is.null(cluster_new_names)) {
      cluster_new_names <- cluster_new_names[valid_idx]
      if (length(cluster_new_names) != length(clust_include_num)) {
        stop("Length of cluster-names must match clusters-include after removing invalid entries.", call. = FALSE)
      }
      cluster_label_map <- setNames(cluster_new_names, clust_include_num)
    } else {
      cluster_label_map <- setNames(as.character(clust_include_num), clust_include_num)
    }
  } else {
    data_filtered <- data_filtered %>% mutate(cluster_factor = factor(cluster_value, levels = sort(unique(cluster_value))))
    cluster_label_map <- setNames(levels(data_filtered$cluster_factor), levels(data_filtered$cluster_factor))
  }

  data_filtered <- data_filtered %>% mutate(lfc_value = pmax(pmin(lfc_value, args$lfc_limit), -args$lfc_limit))

  output_file_dotplot <- sub("\\.pdf$", "_dotplot.pdf", output_file)

  p_dot <- ggplot(data_filtered, aes(x = cluster_factor, y = factor(.data[[args$gene_column]], levels = markers[[args$gene_column]]))) +
    geom_hline(aes(yintercept = as.numeric(factor(.data[[args$gene_column]], levels = markers[[args$gene_column]]))),
               color = "gray70", linetype = "solid", linewidth = 0.3) +
    geom_point(aes(size = nz_value, fill = lfc_value, color = fdr_sig), shape = 21) +
    scale_size_continuous(
      range = c(1, args$max_bubble_size),
      limits = c(0, 1),
      breaks = c(0, 0.25, 0.5, 0.75, 1.0)
    ) +
    scale_x_discrete(name = "Cluster", labels = cluster_label_map, drop = FALSE) +
    scale_fill_gradient2(
      low = args$dot_low,
      mid = args$dot_mid,
      high = args$dot_high,
      midpoint = 0,
      limits = c(-args$lfc_limit, args$lfc_limit),
      oob = scales::squish
    ) +
    scale_color_manual(
      name = "FDR <= 0.05",
      values = c(`FALSE` = "white", `TRUE` = "black"),
      na.value = "grey80"
    ) +
    labs(y = "Gene", size = "Non-zero proportion", fill = "LFC Mean") +
    theme_minimal(base_size = 12) +
    theme(
      axis.text.y = element_text(size = 10),
      axis.text.x = element_text(size = 10, angle = 90, hjust = 1),
      legend.position = "right",
      legend.box = "vertical",
      panel.grid.major = element_blank(),
      panel.grid.minor = element_blank()
    )

  ggsave(
    filename = output_file_dotplot,
    plot = p_dot,
    width = args$plot_width,
    height = args$plot_height,
    device = "pdf",
    useDingbats = FALSE,
    family = "Helvetica"
  )

  output_file_heatmap <- sub("\\.pdf$", "_heatmap.pdf", output_file)

  p_heat <- ggplot(data_filtered, aes(x = cluster_factor, y = factor(.data[[args$gene_column]], levels = markers[[args$gene_column]]), fill = lfc_value)) +
    geom_tile() +
    scale_x_discrete(name = "Cluster", labels = cluster_label_map, drop = FALSE) +
    scale_fill_gradient2(
      low = args$heat_low,
      mid = args$heat_mid,
      high = args$heat_high,
      midpoint = 0,
      limits = c(-args$lfc_limit, args$lfc_limit),
      oob = scales::squish
    ) +
    labs(x = "Cluster", y = "Gene", fill = "LFC Mean") +
    theme_minimal(base_size = 12) +
    theme(
      axis.text.y = element_text(size = 10),
      axis.text.x = element_text(size = 10, angle = 90, hjust = 1),
      legend.position = "right",
      legend.box = "vertical",
      panel.grid.major = element_blank(),
      panel.grid.minor = element_blank()
    )

  ggsave(
    filename = output_file_heatmap,
    plot = p_heat,
    width = args$plot_width,
    height = args$plot_height,
    device = "pdf",
    useDingbats = FALSE,
    family = "Helvetica"
  )
}

create_dot_plot(de_data, marker_genes, output_file_path)
