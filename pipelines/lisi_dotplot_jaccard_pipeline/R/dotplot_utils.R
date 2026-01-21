suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(tidyr)
})

generate_dotplot <- function(
  de_csv,
  markers_csv,
  output_pdf,
  dataset_label,
  size_mode = c("primary", "delta"),
  lfc_multiplier = 1,
  max_bubble_size = 5,
  plot_height = 10,
  plot_width = 8
) {
  size_mode <- match.arg(size_mode)
  if (!file.exists(de_csv)) {
    message("Skipping dot plot (missing DE CSV): ", de_csv)
    return(NULL)
  }
  if (!file.exists(markers_csv)) {
    message("Skipping dot plot (missing marker CSV): ", markers_csv)
    return(NULL)
  }
  dir.create(dirname(output_pdf), showWarnings = FALSE, recursive = TRUE)

  marker_genes <- read.csv(markers_csv) %>%
    arrange(desc(rank))
  de_data <- read.csv(de_csv)

  data_filtered <- de_data %>%
    filter(gene %in% marker_genes$gene) %>%
    mutate(
      lfc_mean = suppressWarnings(as.numeric(lfc_mean)),
      non_zeros_proportion1 = suppressWarnings(as.numeric(non_zeros_proportion1)),
      non_zeros_proportion2 = suppressWarnings(as.numeric(non_zeros_proportion2)),
      cluster = suppressWarnings(as.numeric(as.character(cluster))),
      fdr_sig = case_when(
        is_de_fdr_0.05 %in% c(TRUE, "True", "true", "TRUE", 1, "1") ~ TRUE,
        is_de_fdr_0.05 %in% c(FALSE, "False", "false", "FALSE", 0, "0") ~ FALSE,
        TRUE ~ NA
      )
    ) %>%
    arrange(factor(gene, levels = marker_genes$gene), cluster) %>%
    mutate(lfc_mean = pmax(pmin(lfc_mean, 3.5), -3.5))

  if (nrow(data_filtered) == 0) {
    message("Skipping dot plot (no overlap between markers and DE genes): ", markers_csv)
    return(NULL)
  }

  size_aes <- if (size_mode == "delta") {
    abs(data_filtered$non_zeros_proportion1 - data_filtered$non_zeros_proportion2)
  } else {
    data_filtered$non_zeros_proportion1
  }

  p <- ggplot(
    data_filtered,
    aes(
      x = factor(cluster),
      y = factor(gene, levels = marker_genes$gene)
    )
  ) +
    geom_hline(
      aes(yintercept = as.numeric(factor(gene, levels = marker_genes$gene))),
      color = "gray70",
      linetype = "solid",
      linewidth = 0.3
    ) +
    geom_point(
      aes(
        size = size_aes,
        fill = lfc_multiplier * lfc_mean,
        color = fdr_sig
      ),
      shape = 21
    ) +
    scale_size_continuous(
      range = c(1, max_bubble_size),
      limits = c(0, 1),
      breaks = c(0, 0.25, 0.5, 0.75, 1.0)
    ) +
    scale_fill_gradient2(
      low = "dodgerblue",
      mid = "white",
      high = "firebrick",
      midpoint = 0,
      limits = c(-3.5, 3.5),
      oob = scales::squish
    ) +
    scale_color_manual(
      name = "FDR <= 0.05",
      values = c(`FALSE` = "white", `TRUE` = "black"),
      na.value = "grey80"
    ) +
    labs(
      title = dataset_label,
      x = "Cluster",
      y = "Gene",
      size = if (size_mode == "delta") "Delta non-zero proportion" else "Non-zero proportion",
      fill = "LFC mean"
    ) +
    theme_minimal(base_size = 12) +
    theme(
      axis.text.y = element_text(size = if (plot_height > 12) 6 else 8),
      axis.text.x = element_text(size = 6, angle = 90, hjust = 1),
      legend.position = "right",
      legend.box = "vertical",
      panel.grid.major = element_blank(),
      panel.grid.minor = element_blank()
    )

  ggsave(
    filename = output_pdf,
    plot = p,
    width = plot_width,
    height = plot_height,
    device = "pdf",
    useDingbats = FALSE,
    family = "Helvetica"
  )

  output_pdf
}

