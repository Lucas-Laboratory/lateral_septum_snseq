suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(FNN)
  library(scales)
})

infer_sample_group <- function(barcodes, group_pairs) {
  if (!is.data.frame(group_pairs) || !all(c("pattern", "label") %in% names(group_pairs))) {
    stop("group_pairs must be a data.frame with columns 'pattern' and 'label'.")
  }
  if (nrow(group_pairs) == 0) stop("group_pairs must include at least one pattern/label pair.")
  if (any(!nzchar(group_pairs$pattern)) || any(!nzchar(group_pairs$label))) {
    stop("group_pairs patterns and labels must be non-empty strings.")
  }
  vapply(
    barcodes,
    function(bc) {
      for (i in seq_len(nrow(group_pairs))) {
        if (grepl(group_pairs$pattern[i], bc)) return(group_pairs$label[i])
      }
      "Unknown"
    },
    character(1)
  )
}

compute_ilisi <- function(coords_csv,
                          latent_csv,
                          neighbors_csv = NULL,
                          output_dir = "output/ilisi",
                          base_filename = "analysis",
                          k_neighbors = 90,
                          set_seed = 4242,
                          group_pairs,
                          neighbor_mode = c("latent", "knn")) {
  neighbor_mode <- match.arg(neighbor_mode)
  if (missing(group_pairs) || is.null(group_pairs)) {
    stop("iLISI requires group_pairs (pattern/label mappings).")
  }

  if (!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE)
  coords_csv <- resolve_single_csv(
    coords_csv,
    required_cols = c("barcode", "cluster", "embedding", "dim1", "dim2"),
    label = "coords"
  )
  if (is.null(coords_csv)) return(NULL)

  if (neighbor_mode == "latent") {
    latent_csv <- resolve_single_csv(
      latent_csv,
      required_cols = c("barcode"),
      label = "latent"
    )
    if (is.null(latent_csv)) return(NULL)
  }

  if (neighbor_mode == "knn") {
    neighbors_csv <- resolve_single_csv(
      neighbors_csv,
      required_cols = c("source", "target", "weight"),
      label = "neighbors"
    )
    if (is.null(neighbors_csv)) return(NULL)
  }

  coords <- read.csv(coords_csv, stringsAsFactors = FALSE)
  required_cols <- c("barcode", "cluster", "embedding", "dim1", "dim2")
  missing_cols <- setdiff(required_cols, names(coords))
  if (length(missing_cols) > 0) {
    warning(
      "Skipping iLISI (coords CSV missing columns: ",
      paste(missing_cols, collapse = ", "),
      ")",
      call. = FALSE
    )
    return(NULL)
  }

  coords <- coords %>%
    filter(tolower(embedding) == "umap")
  if (nrow(coords) == 0) {
    message("Skipping iLISI (no UMAP rows in coords CSV): ", coords_csv)
    return(NULL)
  }

  coords$cluster <- as.factor(coords$cluster)
  barcodes <- coords$barcode
  barcode_index <- setNames(seq_along(barcodes), barcodes)

  knn_result <- if (neighbor_mode == "knn") {
    edges <- read.csv(neighbors_csv, stringsAsFactors = FALSE)
    required_cols_edges <- c("source", "target", "weight")
    missing_edges <- setdiff(required_cols_edges, names(edges))
    if (length(missing_edges) > 0) {
      warning(
        "Skipping iLISI (neighbors CSV missing columns: ",
        paste(missing_edges, collapse = ", "),
        ")",
        call. = FALSE
      )
      return(NULL)
    }

    edges <- edges %>% filter(source %in% barcodes & target %in% barcodes)
    if (nrow(edges) == 0) {
      message("Skipping iLISI (neighbor graph has no edges among provided barcodes).")
      return(NULL)
    }

    build_knn_index_from_edges(edges, barcode_index, k_neighbors)
  } else {
    latent <- read.csv(latent_csv, stringsAsFactors = FALSE, check.names = FALSE)
    if (!("barcode" %in% names(latent))) {
      warning("Skipping iLISI (latent CSV missing 'barcode' column): ", latent_csv, call. = FALSE)
      return(NULL)
    }
    common <- intersect(barcodes, latent$barcode)
    if (length(common) < 2) {
      message("Skipping iLISI (too few common barcodes between coords and latent).")
      return(NULL)
    }

    coords <- coords[coords$barcode %in% common, ]
    barcodes <- coords$barcode
    barcode_index <- setNames(seq_along(barcodes), barcodes)
    latent_idx <- match(barcodes, latent$barcode)
    if (any(is.na(latent_idx))) {
      warning("Skipping iLISI (failed to align barcodes between coords and latent CSV).", call. = FALSE)
      return(NULL)
    }
    X <- as.matrix(latent[latent_idx, setdiff(names(latent), "barcode")])
    nn <- FNN::get.knn(X, k = k_neighbors)$nn.index
    list(nn.index = nn)
  }

  group_labels <- infer_sample_group(barcodes, group_pairs)
  group_levels <- unique(group_pairs$label)
  group_factor <- factor(
    group_labels,
    levels = c(group_levels, "Unknown")
  )

  lisi_scores <- compute_lisi_from_neighbors(knn_result, group_factor)
  if (all(is.na(lisi_scores))) {
    message("Skipping iLISI output (all scores NA).")
    return(NULL)
  }

  lisi_df <- data.frame(
    barcode = barcodes,
    cluster = coords$cluster,
    lisi_score = lisi_scores,
    umap_1 = coords$dim1,
    umap_2 = coords$dim2,
    group = group_factor,
    stringsAsFactors = FALSE
  )

  set.seed(set_seed)
  lisi_df <- lisi_df[sample(nrow(lisi_df)), ]

  cluster_stats <- lisi_df %>%
    group_by(cluster) %>%
    summarise(
      mean_lisi = mean(lisi_score, na.rm = TRUE),
      sd_lisi = sd(lisi_score, na.rm = TRUE),
      .groups = "drop"
    )

  lisi_df <- lisi_df %>%
    left_join(cluster_stats, by = "cluster") %>%
    mutate(
      is_outlier = (lisi_score < (mean_lisi - 2 * sd_lisi)) |
                   (lisi_score > (mean_lisi + 2 * sd_lisi))
    )

  tag <- paste0("ilisi_", neighbor_mode)
  outputs <- list(
    scores_csv = file.path(output_dir, sprintf("%s_scores_%s.csv", tag, base_filename)),
    proportions_csv = file.path(output_dir, sprintf("%s_cluster_proportions_%s.csv", tag, base_filename)),
    lisi_pdf = file.path(output_dir, sprintf("%s_cluster_scores_%s.pdf", tag, base_filename)),
    umap_lisi_pdf = file.path(output_dir, sprintf("%s_umap_scores_%s.pdf", tag, base_filename)),
    umap_groups_pdf = file.path(output_dir, sprintf("%s_umap_groups_%s.pdf", tag, base_filename))
  )

  write.csv(lisi_df, outputs$scores_csv, row.names = FALSE)

  proportions <- lisi_df %>%
    group_by(cluster, group) %>%
    summarise(n = n(), .groups = "drop") %>%
    group_by(cluster) %>%
    mutate(prop = n / sum(n)) %>%
    arrange(cluster, desc(prop))
  write.csv(proportions, outputs$proportions_csv, row.names = FALSE)

  plot_lisi_cluster(lisi_df, outputs$lisi_pdf)
  plot_lisi_umap_scores(lisi_df, outputs$umap_lisi_pdf)
  plot_lisi_umap_groups(lisi_df, outputs$umap_groups_pdf)

  outputs
}

compute_lisi_from_neighbors <- function(index_list, labels_factor) {
  idx <- index_list$nn.index
  n <- nrow(idx)
  lisi_values <- numeric(n)
  lab_int <- as.integer(labels_factor)

  for (i in seq_len(n)) {
    neigh_idx <- idx[i, ]
    neigh_idx <- neigh_idx[is.finite(neigh_idx)]
    labs <- lab_int[neigh_idx]
    if (length(labs) == 0) {
      lisi_values[i] <- NA_real_
    } else {
      tab <- table(labs)
      freqs <- as.numeric(tab) / sum(tab)
      simpson <- sum(freqs^2)
      lisi_values[i] <- if (simpson > 0) 1 / simpson else NA_real_
    }
  }
  lisi_values
}

build_knn_index_from_edges <- function(edges_df, barcode_index, k) {
  edges_df <- edges_df %>% arrange(source, desc(weight))
  split_edges <- split(edges_df, edges_df$source)

  pad_vec <- function(v, k) {
    if (length(v) == 0) return(rep(NA_integer_, k))
    if (length(v) >= k) return(v[seq_len(k)])
    vv <- rep(v, length.out = k)
    vv
  }

  n <- length(barcode_index)
  idx_mat <- matrix(NA_integer_, nrow = n, ncol = k)
  for (src in names(split_edges)) {
    src_i <- barcode_index[[src]]
    if (is.null(src_i)) next
    tgts <- split_edges[[src]]$target
    tgt_idx <- unname(barcode_index[tgts])
    tgt_idx <- tgt_idx[!is.na(tgt_idx) & tgt_idx != src_i]
    if (length(tgt_idx) == 0) {
      fallback <- setdiff(seq_len(n), src_i)
      idx_mat[src_i, ] <- pad_vec(fallback, k)
    } else {
      idx_mat[src_i, ] <- pad_vec(tgt_idx, k)
    }
  }

  na_rows <- which(!is.finite(idx_mat[, 1]))
  if (length(na_rows) > 0) {
    for (ri in na_rows) {
      fallback <- setdiff(seq_len(n), ri)
      idx_mat[ri, ] <- pad_vec(fallback, k)
    }
  }

  list(nn.index = idx_mat)
}

plot_lisi_cluster <- function(lisi_df, output_path) {
  cluster_colors <- setNames(hue_pal()(length(levels(lisi_df$cluster))), levels(lisi_df$cluster))
  p <- ggplot(lisi_df, aes(x = cluster, y = lisi_score, fill = cluster)) +
    geom_violin(alpha = 0.7, color = NA) +
    geom_boxplot(width = 0.2, outlier.shape = NA, fill = "white") +
    geom_point(
      data = subset(lisi_df, is_outlier),
      aes(x = cluster, y = lisi_score),
      color = "black",
      shape = 21,
      fill = "yellow",
      size = 1.5,
      inherit.aes = FALSE
    ) +
    scale_fill_manual(values = cluster_colors) +
    labs(x = "Cluster", y = "iLISI score") +
    theme_bw(base_size = 11) +
    theme(legend.position = "none")
  ggsave(output_path, p, width = 10, height = 6, device = "pdf", useDingbats = FALSE)
}

plot_lisi_umap_scores <- function(lisi_df, output_path) {
  p <- ggplot(lisi_df, aes(x = umap_1, y = umap_2, color = lisi_score)) +
    geom_point(size = 0.3) +
    scale_color_viridis_c(option = "magma", na.value = "grey80") +
    theme_void() +
    labs(color = "iLISI")
  ggsave(output_path, p, width = 6, height = 6, device = "pdf", useDingbats = FALSE)
}

plot_lisi_umap_groups <- function(lisi_df, output_path) {
  group_levels <- levels(lisi_df$group)
  known <- setdiff(group_levels, "Unknown")
  group_colors <- setNames(hue_pal()(length(known)), known)
  if ("Unknown" %in% group_levels) group_colors <- c(group_colors, Unknown = "gray80")
  p <- ggplot(lisi_df, aes(x = umap_1, y = umap_2, color = group)) +
    geom_point(size = 0.3) +
    scale_color_manual(values = group_colors) +
    theme_void() +
    labs(color = "Group")
  ggsave(output_path, p, width = 6, height = 6, device = "pdf", useDingbats = FALSE)
}

`%||%` <- function(a, b) if (!is.null(a)) a else b
