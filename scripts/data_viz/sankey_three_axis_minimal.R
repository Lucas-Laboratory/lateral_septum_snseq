"
Create a three-axis Sankey plot from a CSV table without reordering or special handling.

Required inputs:
- --input: input CSV file
- --output_dir: output directory

Outputs:
- PDF Sankey plot written to --output_file

CLI flags:
- --input: input CSV file
- --output_dir: output directory
- --output_file: output PDF filename (default: sankey_plot_minimal.pdf)
- --axis1: column name for axis 1 (default: user_cluster)
- --axis2: column name for axis 2 (default: class_name)
- --axis3: column name for axis 3 (default: subclass_name)
- --width: PDF width in inches (default: 14)
- --height: PDF height in inches (default: 8)
- --flow_alpha: flow alpha (default: 0.7)
- --stratum_border: stratum border color (default: grey30)

IMPORTANT NOTE: This minimal version of the script is meant for 
reproducing a bug in ggalluvial with three-axis Sankey plots.

"

suppressPackageStartupMessages(library(optparse))
suppressPackageStartupMessages(library(ggplot2))
suppressPackageStartupMessages(library(dplyr))
suppressPackageStartupMessages(library(ggalluvial))

option_list <- list(
  make_option(c("--input"), type = "character", help = "Input CSV file"),
  make_option(c("--output_dir", dest = "output_dir"), type = "character", help = "Output directory"),
  make_option(c("--output_file", dest = "output_file"), type = "character", default = "sankey_plot_minimal.pdf",
              help = "Output PDF filename"),
  make_option(c("--axis1"), type = "character", default = "user_cluster",
              help = "Axis 1 column name"),
  make_option(c("--axis2"), type = "character", default = "class_name",
              help = "Axis 2 column name"),
  make_option(c("--axis3"), type = "character", default = "subclass_name",
              help = "Axis 3 column name"),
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

wide <- df %>%
  count(.data[[args$axis1]], .data[[args$axis2]], .data[[args$axis3]], name = "freq")

if (nrow(wide) == 0) {
  stop("No rows remain after counting.", call. = FALSE)
}

axis1_levels <- df %>%
  count(.data[[args$axis1]], name = "total") %>%
  arrange(desc(total)) %>%
  pull(.data[[args$axis1]]) %>%
  as.character()

axis2_levels <- df %>%
  count(.data[[args$axis2]], name = "total") %>%
  arrange(desc(total)) %>%
  pull(.data[[args$axis2]]) %>%
  as.character()

axis3_levels <- df %>%
  count(.data[[args$axis3]], name = "total") %>%
  arrange(desc(total)) %>%
  pull(.data[[args$axis3]]) %>%
  as.character()

wide$alluvium_id <- seq_len(nrow(wide))

lodes <- ggalluvial::to_lodes_form(
  data = wide,
  axes = c(args$axis1, args$axis2, args$axis3),
  id = "alluvium_id",
  key = "axis",
  value = "label"
)

lodes$y <- lodes$freq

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
