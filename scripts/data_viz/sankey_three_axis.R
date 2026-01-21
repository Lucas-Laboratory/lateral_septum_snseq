"
Create a three-axis Sankey plot from a CSV table.

Required inputs:
- --input: input MapMyCells CSV file
- --output_dir: output directory

Outputs:
- PDF Sankey plot written to --output_file

CLI flags:
- --input: input MapMyCells CSV file with 
- --output_dir: output directory
- --output_file: output PDF filename (default: sankey_plot.pdf)
- --axis1: column name for axis 1 (default: user_cluster)
  user_cluster refers to the user-defined clusters or groups in the dataset rather than
  the MapMyCells-specific hierarchical annotation columns.
- --axis2: column name for axis 2 (default: class_name)
- --axis3: column name for axis 3 (default: subclass_name)
- --axis1_include: comma-separated axis1 labels to include
- --axis1_rename: comma-separated axis1 replacement labels
- --axis1_color_column: hex color column for axis1 strata (optional)
- --axis2_color_column: hex color column for axis2 strata (optional)
- --axis3_color_column: hex color column for axis3 strata (optional)
- --other_label: replacement label for exact 'Other' values (default: 00 Other)
- --width: PDF width in inches (default: 14)
- --height: PDF height in inches (default: 8)
- --flow_alpha: flow alpha (default: 0.7)
- --stratum_border: stratum border color (default: grey30)

IMPORTANT NOTE: There appears to be a bug in galluvial where strata for the third axis are misordered.
There is a minimal script included (sankey_three_axis_minimal.R) that reproduces this issue.
Manual reordering in a vector editor may be necessary after exporting the PDF.

"

suppressPackageStartupMessages(library(optparse))
suppressPackageStartupMessages(library(ggplot2))
suppressPackageStartupMessages(library(dplyr))
suppressPackageStartupMessages(library(ggalluvial))
suppressPackageStartupMessages(library(colorspace))
suppressPackageStartupMessages(library(tidyr))

option_list <- list(
  make_option(c("--input"), type = "character", help = "Input CSV file"),
  make_option(c("--output_dir", dest = "output_dir"), type = "character", help = "Output directory"),
  make_option(c("--output_file", dest = "output_file"), type = "character", default = "sankey_plot.pdf",
              help = "Output PDF filename"),
  make_option(c("--axis1"), type = "character", default = "user_cluster",
              help = "Axis 1 column name"),
  make_option(c("--axis2"), type = "character", default = "class_name",
              help = "Axis 2 column name"),
  make_option(c("--axis3"), type = "character", default = "subclass_name",
              help = "Axis 3 column name"),
  make_option(c("--axis1_include", dest = "axis1_include"), type = "character", default = NULL,
              help = "Comma-separated axis1 labels to include"),
  make_option(c("--axis1_rename", dest = "axis1_rename"), type = "character", default = NULL,
              help = "Comma-separated axis1 replacement labels"),
  make_option(c("--axis1_color_column", dest = "axis1_color_column"), type = "character", default = NULL,
              help = "Axis 1 hex color column name"),
  make_option(c("--axis2_color_column", dest = "axis2_color_column"), type = "character", default = NULL,
              help = "Axis 2 hex color column name"),
  make_option(c("--axis3_color_column", dest = "axis3_color_column"), type = "character", default = NULL,
              help = "Axis 3 hex color column name"),
  make_option(c("--other_label", dest = "other_label"), type = "character", default = "00 Other",
              help = "Replacement for exact 'Other' labels"),
  make_option(c("--width"), type = "double", default = 14,
              help = "PDF width in inches"),
  make_option(c("--height"), type = "double", default = 8,
              help = "PDF height in inches"),
  make_option(c("--flow_alpha", dest = "flow_alpha"), type = "double", default = 0.7,
              help = "Flow alpha"),
  make_option(c("--stratum_border", dest = "stratum_border"), type = "character", default = "grey30",
              help = "Stratum border color")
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

out_path <- file.path(args$output_dir, args$output_file)

df <- read.csv(args$input, check.names = FALSE, stringsAsFactors = FALSE)

required_cols <- c(args$axis1, args$axis2, args$axis3)
missing_cols <- setdiff(required_cols, colnames(df))
if (length(missing_cols) > 0) {
  stop("Missing required columns: ", paste(missing_cols, collapse = ", "), call. = FALSE)
}

df[[args$axis1]] <- as.character(df[[args$axis1]])
df[[args$axis2]] <- as.character(df[[args$axis2]])
df[[args$axis3]] <- as.character(df[[args$axis3]])

if (!is.null(args$axis1_include) && nchar(args$axis1_include) > 0) {
  include_vals <- trimws(unlist(strsplit(args$axis1_include, ",")))
  df <- df %>% filter(.data[[args$axis1]] %in% include_vals)
}

if (!is.null(args$axis1_rename) && nchar(args$axis1_rename) > 0) {
  include_vals <- trimws(unlist(strsplit(args$axis1_include, ",")))
  rename_vals <- trimws(unlist(strsplit(args$axis1_rename, ",")))
  if (length(include_vals) != length(rename_vals)) {
    stop("--axis1_include and --axis1_rename must have the same length.", call. = FALSE)
  }
  name_map <- stats::setNames(rename_vals, include_vals)
  df[[args$axis1]] <- dplyr::recode(df[[args$axis1]], !!!name_map)
}

if (!is.null(args$other_label) && nchar(args$other_label) > 0) {
  df <- df %>% mutate(across(where(is.character), ~ gsub("^Other$", args$other_label, .)))
}

wide <- df %>%
  count(.data[[args$axis1]], .data[[args$axis2]], .data[[args$axis3]], name = "freq") %>%
  arrange(desc(freq))

if (nrow(wide) == 0) {
  stop("No rows remain after filtering.", call. = FALSE)
}

axis1_freq <- df %>% count(.data[[args$axis1]], name = "n") %>% arrange(desc(n))
axis2_freq <- df %>% count(.data[[args$axis2]], name = "n") %>% arrange(desc(n))
axis3_freq <- df %>% count(.data[[args$axis3]], name = "n") %>% arrange(desc(n))

axis1_levels <- as.character(axis1_freq[[args$axis1]])
axis2_levels <- as.character(axis2_freq[[args$axis2]])
axis3_levels <- as.character(axis3_freq[[args$axis3]])

wide$alluvium_id <- seq_len(nrow(wide))

lodes <- ggalluvial::to_lodes_form(
  data = wide,
  axes = c(args$axis1, args$axis2, args$axis3),
  id = "alluvium_id",
  key = "axis",
  value = "label"
)

lodes$y <- lodes$freq

flow_key <- wide %>%
  select(alluvium_id, .data[[args$axis1]]) %>%
  rename(flow_cluster = .data[[args$axis1]])

lodes <- left_join(lodes, flow_key, by = "alluvium_id")

color_map <- c()

if (!is.null(args$axis1_color_column) && args$axis1_color_column %in% colnames(df)) {
  axis1_color_map <- df %>%
    select(.data[[args$axis1]], .data[[args$axis1_color_column]]) %>%
    distinct() %>%
    tidyr::drop_na() %>%
    group_by(.data[[args$axis1]]) %>%
    slice_head(n = 1) %>%
    ungroup()
  axis1_colors <- setNames(axis1_color_map[[args$axis1_color_column]], axis1_color_map[[args$axis1]])
  color_map <- c(color_map, axis1_colors)
} else {
  if (length(axis1_levels) > 0) {
    axis1_colors <- colorspace::qualitative_hcl(length(axis1_levels), palette = "Dark 3")
    names(axis1_colors) <- axis1_levels
    color_map <- c(color_map, axis1_colors)
  }
}

if (!is.null(args$axis2_color_column) && args$axis2_color_column %in% colnames(df)) {
  axis2_color_map <- df %>%
    select(.data[[args$axis2]], .data[[args$axis2_color_column]]) %>%
    distinct() %>%
    tidyr::drop_na() %>%
    group_by(.data[[args$axis2]]) %>%
    slice_head(n = 1) %>%
    ungroup()
  axis2_colors <- setNames(axis2_color_map[[args$axis2_color_column]], axis2_color_map[[args$axis2]])
  color_map <- c(color_map, axis2_colors)
}

if (!is.null(args$axis3_color_column) && args$axis3_color_column %in% colnames(df)) {
  axis3_color_map <- df %>%
    select(.data[[args$axis3]], .data[[args$axis3_color_column]]) %>%
    distinct() %>%
    tidyr::drop_na() %>%
    group_by(.data[[args$axis3]]) %>%
    slice_head(n = 1) %>%
    ungroup()
  axis3_colors <- setNames(axis3_color_map[[args$axis3_color_column]], axis3_color_map[[args$axis3]])
  color_map <- c(color_map, axis3_colors)
}

labels_all <- unique(lodes$label)
unmapped <- setdiff(labels_all, names(color_map))
if (length(unmapped) > 0) {
  fallback_cols <- colorspace::qualitative_hcl(length(unmapped), palette = "Set 2")
  names(fallback_cols) <- unmapped
  color_map <- c(color_map, fallback_cols)
}

axis_levels <- c(args$axis1, args$axis2, args$axis3)

lodes$axis <- factor(lodes$axis, levels = axis_levels)

lodes <- lodes %>%
  mutate(
    label = dplyr::case_when(
      axis == args$axis1 ~ factor(label, levels = axis1_levels),
      axis == args$axis2 ~ factor(label, levels = axis2_levels),
      axis == args$axis3 ~ factor(label, levels = axis3_levels),
      TRUE ~ factor(label)
    )
  )

p <- ggplot(
  lodes,
  aes(x = axis, stratum = label, alluvium = alluvium_id, y = y, fill = label)
) +
  geom_alluvium(
    aes(fill = flow_cluster),
    lode.guidance = "frontback",
    decreasing = FALSE,
    aes.bind = "alluvia",
    absolute = TRUE,
    color = NA,
    alpha = args$flow_alpha,
    show.legend = FALSE
  ) +
  geom_stratum(color = args$stratum_border, width = 0.3, show.legend = FALSE) +
  geom_text(
    stat = "stratum",
    aes(label = after_stat(stratum)),
    size = 3.2,
    color = "black",
    vjust = 0.5
  ) +
  scale_x_discrete(limits = axis_levels, expand = c(0.05, 0.05)) +
  scale_fill_manual(values = color_map) +
  labs(x = NULL, y = "cell count") +
  theme_minimal(base_size = 12) +
  theme(
    axis.text.x = element_text(face = "bold"),
    panel.grid.major.x = element_blank(),
    panel.grid.minor = element_blank()
  )

pdf(out_path, width = args$width, height = args$height, useDingbats = TRUE)
print(p)
dev.off()

message("Saved Sankey PDF: ", out_path)
