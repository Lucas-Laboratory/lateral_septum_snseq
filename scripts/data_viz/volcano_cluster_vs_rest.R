"
Create per-cluster volcano plots from a differential expression CSV.

Required inputs:
- --input: input CSV file
- --output_dir: output directory

Outputs:
- PDF with one volcano plot per cluster
- PDF legend describing color criteria

CLI flags:
- --input: input CSV file
- --output_dir: output directory
- --min_non_zeros_diff: minimum abs difference in non-zero proportions (default: 0.1)
- --min_abs_lfc: minimum absolute log fold change (default: 1.5)
- --clusters: comma-separated cluster IDs to plot (optional)
- --label_count: number of labels for top positive genes (default: 15)
- --remove_patterns: comma-separated regex patterns to exclude genes (default: ^mt-)
- --plot_width: plot width in inches (default: 4)
- --plot_height: plot height in inches (default: 4)
- --point_size: point size (default: 1)
- --text_size: base text size (default: 5)
- --axis_color: axis color (default: gray10)
- --axis_thickness: axis line thickness (default: 0.3)
- --line_color: threshold line color (default: gray20)
- --line_thickness: threshold line thickness (default: 0.3)
- --line_dash: threshold line type (default: dashed)
- --ns_color: non-significant color (default: gray90)
- --low_pos_color: low diff positive color (default: pink2)
- --low_neg_color: low diff negative color (default: lightblue2)
- --high_pos_color: high diff positive color (default: firebrick)
- --high_neg_color: high diff negative color (default: dodgerblue3)
- --label_color: label text color (default: gray5)
- --label_line_color: label line color (default: gray5)
- --label_line_thickness: label line thickness (default: 0.3)
- --label_text_size: label text size (default: 1.5)
"

suppressPackageStartupMessages(library(optparse))
suppressPackageStartupMessages(library(ggplot2))
suppressPackageStartupMessages(library(dplyr))
suppressPackageStartupMessages(library(ggrepel))

option_list <- list(
  make_option(c("--input"), type = "character", help = "Input CSV file"),
  make_option(c("--output_dir", dest = "output_dir"), type = "character", help = "Output directory"),
  make_option(c("--min_non_zeros_diff", dest = "min_non_zeros_diff"), type = "double", default = 0.1,
              help = "Minimum abs non-zero proportion difference"),
  make_option(c("--min_abs_lfc", dest = "min_abs_lfc"), type = "double", default = 1.5,
              help = "Minimum absolute log fold change"),
  make_option(c("--clusters"), type = "character", default = NULL,
              help = "Comma-separated cluster IDs to plot"),
  make_option(c("--label_count", dest = "label_count"), type = "integer", default = 15,
              help = "Number of labels per cluster"),
  make_option(c("--remove_patterns", dest = "remove_patterns"), type = "character", default = "^mt-",
              help = "Comma-separated regex patterns to exclude"),
  make_option(c("--plot_width", dest = "plot_width"), type = "double", default = 4,
              help = "Plot width in inches"),
  make_option(c("--plot_height", dest = "plot_height"), type = "double", default = 4,
              help = "Plot height in inches"),
  make_option(c("--point_size", dest = "point_size"), type = "double", default = 1,
              help = "Point size"),
  make_option(c("--text_size", dest = "text_size"), type = "double", default = 5,
              help = "Base text size"),
  make_option(c("--axis_color", dest = "axis_color"), type = "character", default = "gray10",
              help = "Axis color"),
  make_option(c("--axis_thickness", dest = "axis_thickness"), type = "double", default = 0.3,
              help = "Axis line thickness"),
  make_option(c("--line_color", dest = "line_color"), type = "character", default = "gray20",
              help = "Threshold line color"),
  make_option(c("--line_thickness", dest = "line_thickness"), type = "double", default = 0.3,
              help = "Threshold line thickness"),
  make_option(c("--line_dash", dest = "line_dash"), type = "character", default = "dashed",
              help = "Threshold line type"),
  make_option(c("--ns_color", dest = "ns_color"), type = "character", default = "gray90",
              help = "Non-significant color"),
  make_option(c("--low_pos_color", dest = "low_pos_color"), type = "character", default = "pink2",
              help = "Low diff positive color"),
  make_option(c("--low_neg_color", dest = "low_neg_color"), type = "character", default = "lightblue2",
              help = "Low diff negative color"),
  make_option(c("--high_pos_color", dest = "high_pos_color"), type = "character", default = "firebrick",
              help = "High diff positive color"),
  make_option(c("--high_neg_color", dest = "high_neg_color"), type = "character", default = "dodgerblue3",
              help = "High diff negative color"),
  make_option(c("--label_color", dest = "label_color"), type = "character", default = "gray5",
              help = "Label text color"),
  make_option(c("--label_line_color", dest = "label_line_color"), type = "character", default = "gray5",
              help = "Label line color"),
  make_option(c("--label_line_thickness", dest = "label_line_thickness"), type = "double", default = 0.3,
              help = "Label line thickness"),
  make_option(c("--label_text_size", dest = "label_text_size"), type = "double", default = 1.5,
              help = "Label text size")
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

df <- read.csv(args$input, stringsAsFactors = FALSE)

required_columns <- c(
  "gene",
  "proba_de",
  "lfc_mean",
  "non_zeros_proportion1",
  "non_zeros_proportion2",
  "cluster",
  "proba_not_de",
  "is_de_fdr_0.05"
)
missing_columns <- setdiff(required_columns, colnames(df))
if (length(missing_columns) > 0) {
  stop("Missing columns in input file: ", paste(missing_columns, collapse = ", "), call. = FALSE)
}

df <- df %>%
  mutate(
    non_zeros_proportion1 = as.numeric(non_zeros_proportion1),
    non_zeros_proportion2 = as.numeric(non_zeros_proportion2),
    non_zeros_diff = non_zeros_proportion1 - non_zeros_proportion2,
    lfc_mean = as.numeric(lfc_mean),
    proba_de = as.numeric(proba_de),
    proba_not_de = pmin(pmax(as.numeric(proba_not_de), 1e-324), 1),
    neg_log_proba_not_de = -log10(proba_not_de)
  )

fdr_vals <- tolower(trimws(as.character(df$is_de_fdr_0.05)))
valid_fdr <- fdr_vals %in% c("true", "t", "1", "false", "f", "0")
if (any(!valid_fdr)) {
  bad_vals <- sort(unique(df$is_de_fdr_0.05[!valid_fdr]))
  stop("Invalid is_de_fdr_0.05 values: ", paste(bad_vals, collapse = ", "), call. = FALSE)
}
df$is_de_fdr_0.05 <- fdr_vals %in% c("true", "t", "1")

patterns_to_remove <- trimws(unlist(strsplit(args$remove_patterns, ",")))
if (length(patterns_to_remove) > 0) {
  df <- df %>% filter(!grepl(paste0(patterns_to_remove, collapse = "|"), gene))
}

df <- df %>%
  mutate(
    abs_non_zeros_diff = abs(non_zeros_diff),
    vector_length = sqrt(lfc_mean^2 + neg_log_proba_not_de^2)
  )

min_proba <- suppressWarnings(min(df$proba_not_de[is.finite(df$proba_not_de) & df$proba_not_de > 0], na.rm = TRUE))
if (!is.finite(min_proba)) {
  min_proba <- 1
}

global_y_max <- (-log10(min_proba)) * 1.1
if (!is.finite(global_y_max) || global_y_max <= 0) {
  global_y_max <- 1
}

clusters_to_plot <- NULL
if (!is.null(args$clusters) && nchar(args$clusters) > 0) {
  clusters_to_plot <- trimws(unlist(strsplit(args$clusters, ",")))
} else {
  clu <- unique(df$cluster)
  suppressWarnings({
    clu_num <- as.numeric(as.character(clu))
  })
  if (all(!is.na(clu_num))) {
    clusters_to_plot <- sort(clu_num)
  } else {
    ord <- order(is.na(clu_num), clu_num, as.character(clu))
    clusters_to_plot <- as.character(clu)[ord]
  }
}

pdf_filename <- file.path(
  args$output_dir,
  paste0("plot-volcano_clust_rest_mnd-", args$min_non_zeros_diff, "_mlm-", args$min_abs_lfc, ".pdf")
)

pdf(pdf_filename, width = args$plot_width, height = args$plot_height)

for (cluster_id in clusters_to_plot) {
  cluster_data <- df %>% filter(cluster == cluster_id)

  cluster_data <- cluster_data %>%
    mutate(color = case_when(
      (!is_de_fdr_0.05 | abs(lfc_mean) < args$min_abs_lfc) ~ args$ns_color,
      (abs_non_zeros_diff < args$min_non_zeros_diff & lfc_mean > 0) ~ args$low_pos_color,
      (abs_non_zeros_diff < args$min_non_zeros_diff & lfc_mean < 0) ~ args$low_neg_color,
      (abs_non_zeros_diff >= args$min_non_zeros_diff & lfc_mean > 0) ~ args$high_pos_color,
      (abs_non_zeros_diff >= args$min_non_zeros_diff & lfc_mean < 0) ~ args$high_neg_color
    ))

  labeled_data <- cluster_data %>%
    filter(color == args$high_pos_color, lfc_mean > 0) %>%
    mutate(
      proba_de = as.numeric(proba_de),
      lfc_mean = as.numeric(lfc_mean)
    ) %>%
    mutate(
      lfc_mean_norm = {
        lfc_max <- max(lfc_mean[is.finite(lfc_mean)], na.rm = TRUE)
        if (is.finite(lfc_max) && lfc_max > 0) lfc_mean / lfc_max else lfc_mean
      },
      label_distance = sqrt(proba_de^2 + lfc_mean_norm^2)
    ) %>%
    arrange(desc(label_distance)) %>%
    slice_head(n = args$label_count)

  finite_x <- is.finite(cluster_data$lfc_mean)
  finite_y <- is.finite(cluster_data$neg_log_proba_not_de)
  finite_both <- finite_x & finite_y

  if (sum(finite_both) == 0) {
    message("Skipping cluster ", cluster_id, ": no finite x/y values for plotting.")
    next
  }

  x_vals <- cluster_data$lfc_mean[finite_x]
  y_vals <- cluster_data$neg_log_proba_not_de[finite_y]

  if (length(x_vals) == 0 || length(y_vals) == 0) {
    message("Skipping cluster ", cluster_id, ": empty finite axis values.")
    next
  }

  x_min <- suppressWarnings(min(x_vals, na.rm = TRUE))
  x_max <- suppressWarnings(max(x_vals, na.rm = TRUE))
  if (!is.finite(x_min) || !is.finite(x_max)) {
    message("Skipping cluster ", cluster_id, ": non-finite x-range.")
    next
  }
  if (x_min == x_max) {
    x_min <- x_min - 0.1
    x_max <- x_max + 0.1
  }
  x_pad <- max(1e-6, (x_max - x_min) * 0.05)
  x_lim <- c(x_min - x_pad, x_max + x_pad)

  y_min <- 0
  y_max <- global_y_max
  y_lim <- c(y_min, y_max)

  cluster_data <- cluster_data %>%
    mutate(order = case_when(
      color == args$ns_color ~ 1,
      color %in% c(args$low_pos_color, args$low_neg_color) ~ 2,
      color %in% c(args$high_pos_color, args$high_neg_color) ~ 3
    )) %>%
    arrange(order)

  plot <- ggplot(cluster_data, aes(x = lfc_mean, y = neg_log_proba_not_de, color = color)) +
    geom_point(size = args$point_size) +
    geom_vline(
      xintercept = c(-args$min_abs_lfc, args$min_abs_lfc),
      linetype = args$line_dash,
      color = args$line_color,
      linewidth = args$line_thickness
    ) +
    scale_color_identity() +
    theme_minimal(base_size = args$text_size) +
    theme(
      axis.line = element_line(linewidth = args$axis_thickness, color = args$axis_color),
      axis.title = element_text(size = args$text_size),
      axis.text = element_text(size = args$text_size),
      panel.grid = element_blank(),
      legend.position = "none",
      plot.margin = unit(c(6, 6, 6, 6), "pt")
    ) +
    labs(
      title = paste0("Cluster ", cluster_id),
      x = "lfc_mean",
      y = "-log10(proba_not_de)"
    ) +
    coord_cartesian(xlim = x_lim, ylim = y_lim, clip = "off")

  if (nrow(labeled_data) > 0) {
    plot <- plot +
      geom_label_repel(
        aes(label = gene),
        data = labeled_data,
        size = args$label_text_size,
        color = args$label_color,
        fill = "white",
        segment.color = args$label_line_color,
        segment.size = args$label_line_thickness,
        min.segment.length = 0,
        force = 1.5,
        force_pull = 1,
        max.overlaps = Inf,
        box.padding = unit(0.2, "lines"),
        point.padding = unit(0.15, "lines"),
        na.rm = TRUE,
        seed = 123
      )
  }

  print(plot)
}

dev.off()

legend_df <- data.frame(
  category = c("ns_feat", "low_pct_pos", "low_pct_neg", "high_pct_pos", "high_pct_neg"),
  color = c(args$ns_color, args$low_pos_color, args$low_neg_color, args$high_pos_color, args$high_neg_color),
  description = c(
    paste0("not significant (is_de_fdr_0.05 == FALSE) OR |lfc_mean| < ", args$min_abs_lfc),
    paste0("significant, lfc_mean > 0, abs(non_zeros_diff) < ", args$min_non_zeros_diff),
    paste0("significant, lfc_mean < 0, abs(non_zeros_diff) < ", args$min_non_zeros_diff),
    paste0("significant, lfc_mean > 0, abs(non_zeros_diff) >= ", args$min_non_zeros_diff),
    paste0("significant, lfc_mean < 0, abs(non_zeros_diff) >= ", args$min_non_zeros_diff)
  )
)

legend_plot <- ggplot(legend_df, aes(x = 1, y = seq_along(category))) +
  geom_point(aes(color = color), size = 3) +
  scale_color_identity() +
  geom_text(aes(label = description), hjust = 0, nudge_x = 0.05, size = 3) +
  scale_y_reverse() +
  coord_cartesian(xlim = c(0.9, 1.6)) +
  theme_void() +
  labs(title = "Volcano color criteria")

legend_filename <- file.path(
  args$output_dir,
  paste0("legend-volcano_criteria_mnd-", args$min_non_zeros_diff, "_mlm-", args$min_abs_lfc, ".pdf")
)

pdf(legend_filename, width = 8.5, height = 3)
print(legend_plot)
dev.off()
