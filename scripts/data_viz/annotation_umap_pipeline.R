"
Run a multi-step annotation and visualization pipeline for UMAP and 
  stacked plots.

Required inputs:
- --mapmy_csv: annotation CSV with cell_id and name columns
- --cluster_csv: embedding CSV with barcode, cluster, embedding, dim1, dim2
- --palette_dir: directory containing palette CSVs (required unless 
  one or more palette CSVs are provided)
- --output_dir: output directory for generated CSVs and PDFs

Outputs:
- Annotated CSVs with ratios and hex colors
- UMAP PDF plots and legends
- Stacked bar plot PDFs and legends

CLI flags:
- --mapmy_csv: annotation CSV with class/subclass/supertype/cluster labels
- --cluster_csv: embedding CSV with cluster and UMAP columns
- --palette_dir: directory with palette CSVs
- --class_pal: path to class palette CSV (optional override)
- --subclass_pal: path to subclass palette CSV (optional override)
- --supertype_pal: path to supertype palette CSV (optional override)
- --cluster_pal: path to cluster palette CSV (optional override)
- If --palette_dir is omitted, only palettes provided via --*_pal 
  are used and only those annotations are plotted
- --output_dir: output directory
- --relabel_mode: ratio or count (default: count)
- --min_ratio: minimum ratio threshold for relabeling (default: 0.1)
- --min_count: minimum count threshold for relabeling (default: 20)
- --point_size: point size for UMAP plots (default: 0.8)
- --alpha: point alpha for UMAP plots (default: 1.0)
- --legend_row_height: legend row height in inches (default: 0.22)
- --legend_min_height: minimum legend height in inches (default: 1.5)
- --legend_width: legend width in inches (default: 4)
- --legend_title_extra: extra legend title height in inches (default: 0.6)
"

suppressPackageStartupMessages(library(optparse))

option_list <- list(
  make_option(c("--mapmy_csv", dest = "mapmy_csv"), type = "character", help = "Annotation CSV file"),
  make_option(c("--cluster_csv", dest = "cluster_csv"), type = "character", help = "Embedding CSV file"),
  make_option(c("--palette_dir", dest = "palette_dir"), type = "character", help = "Palette directory"),
  make_option(c("--class_pal", dest = "class_pal"), type = "character", default = NULL,
              help = "Path to class palette CSV"),
  make_option(c("--subclass_pal", dest = "subclass_pal"), type = "character", default = NULL,
              help = "Path to subclass palette CSV"),
  make_option(c("--supertype_pal", dest = "supertype_pal"), type = "character", default = NULL,
              help = "Path to supertype palette CSV"),
  make_option(c("--cluster_pal", dest = "cluster_pal"), type = "character", default = NULL,
              help = "Path to cluster palette CSV"),
  make_option(c("--output_dir", dest = "output_dir"), type = "character", help = "Output directory"),
  make_option(c("--relabel_mode", dest = "relabel_mode"), type = "character", default = "count",
              help = "Relabel mode: ratio or count"),
  make_option(c("--min_ratio", dest = "min_ratio"), type = "double", default = 0.1,
              help = "Minimum ratio threshold"),
  make_option(c("--min_count", dest = "min_count"), type = "integer", default = 20,
              help = "Minimum count threshold"),
  make_option(c("--point_size", dest = "point_size"), type = "double", default = 0.8,
              help = "Point size for UMAP plots"),
  make_option(c("--alpha"), type = "double", default = 1.0,
              help = "Point alpha for UMAP plots"),
  make_option(c("--legend_row_height", dest = "legend_row_height"), type = "double", default = 0.22,
              help = "Legend row height in inches"),
  make_option(c("--legend_min_height", dest = "legend_min_height"), type = "double", default = 1.5,
              help = "Minimum legend height in inches"),
  make_option(c("--legend_width", dest = "legend_width"), type = "double", default = 4,
              help = "Legend width in inches"),
  make_option(c("--legend_title_extra", dest = "legend_title_extra"), type = "double", default = 0.6,
              help = "Extra legend title height in inches")
)

parser <- OptionParser(option_list = option_list)
args <- parse_args(parser)

palette_overrides <- c(args$class_pal, args$subclass_pal, args$supertype_pal, args$cluster_pal)
missing_palette_dir <- is.null(args$palette_dir) || nchar(args$palette_dir) == 0
has_any_override <- any(!is.null(palette_overrides) & nchar(palette_overrides) > 0)

if (is.null(args$mapmy_csv) || is.null(args$cluster_csv) || is.null(args$output_dir) ||
    (missing_palette_dir && !has_any_override)) {
  print_help(parser)
  stop("--mapmy_csv, --cluster_csv, and --output_dir are required; --palette_dir is required unless one or more palette CSVs are provided", call. = FALSE)
}

enabled_types <- c("class_names", "subclass_names", "supertype_names", "cluster_names")
if (missing_palette_dir) {
  enabled_types <- character(0)
  if (!is.null(args$class_pal) && nchar(args$class_pal) > 0) enabled_types <- c(enabled_types, "class_names")
  if (!is.null(args$subclass_pal) && nchar(args$subclass_pal) > 0) enabled_types <- c(enabled_types, "subclass_names")
  if (!is.null(args$supertype_pal) && nchar(args$supertype_pal) > 0) enabled_types <- c(enabled_types, "supertype_names")
  if (!is.null(args$cluster_pal) && nchar(args$cluster_pal) > 0) enabled_types <- c(enabled_types, "cluster_names")
}

run_step1 <- function(mapmy_csv, cluster_csv, relabel_mode, min_ratio_per_cluster, min_count_per_cluster) {
  suppressPackageStartupMessages(library(dplyr))

  stopifnot(file.exists(mapmy_csv), file.exists(cluster_csv))
  out_dir <- dirname(mapmy_csv)
  if (!dir.exists(out_dir)) {
    dir.create(out_dir, recursive = TRUE)
  }

  mapmy <- read.csv(mapmy_csv, stringsAsFactors = FALSE, check.names = FALSE)
  clusters <- read.csv(cluster_csv, stringsAsFactors = FALSE, check.names = FALSE)

  req_mapmy <- c("cell_id", "class_name", "subclass_name", "supertype_name", "cluster_name")
  req_clust <- c("barcode", "cluster", "embedding", "dim1", "dim2")
  missing_mapmy <- setdiff(req_mapmy, names(mapmy))
  missing_clust <- setdiff(req_clust, names(clusters))
  if (length(missing_mapmy) > 0) stop("Missing in mapmy-csv: ", paste(missing_mapmy, collapse = ", "))
  if (length(missing_clust) > 0) stop("Missing in cluster-csv: ", paste(missing_clust, collapse = ", "))

  clusters <- clusters[clusters$embedding == "umap", ]

  clusters_renamed <- clusters %>%
    transmute(
      cell_id = barcode,
      seurat_cluster = cluster,
      umap_1 = dim1,
      umap_2 = dim2
    )

  merged <- mapmy %>% left_join(clusters_renamed, by = "cell_id")
  merged <- merged[!is.na(merged$seurat_cluster), ]

  merged_ratios <- merged %>%
    add_count(seurat_cluster, name = "n_cluster_total") %>%
    add_count(seurat_cluster, class_name, name = "n_class_in_cluster") %>%
    mutate(class_ratio = ifelse(n_cluster_total > 0, n_class_in_cluster / n_cluster_total, NA_real_)) %>%
    add_count(seurat_cluster, subclass_name, name = "n_subclass_in_cluster") %>%
    mutate(subclass_ratio = ifelse(n_cluster_total > 0, n_subclass_in_cluster / n_cluster_total, NA_real_)) %>%
    add_count(seurat_cluster, supertype_name, name = "n_supertype_in_cluster") %>%
    mutate(supertype_ratio = ifelse(n_cluster_total > 0, n_supertype_in_cluster / n_cluster_total, NA_real_)) %>%
    add_count(seurat_cluster, cluster_name, name = "n_clustername_in_cluster") %>%
    mutate(clustername_ratio = ifelse(n_cluster_total > 0, n_clustername_in_cluster / n_cluster_total, NA_real_))

  merged_flagged <- merged_ratios %>%
    mutate(
      class_name = ifelse(
        (relabel_mode == "ratio" & !is.na(class_ratio) & class_ratio < min_ratio_per_cluster) |
          (relabel_mode == "count" & !is.na(n_class_in_cluster) & n_class_in_cluster < min_count_per_cluster),
        "Other", class_name
      ),
      subclass_name = ifelse(
        (relabel_mode == "ratio" & !is.na(subclass_ratio) & subclass_ratio < min_ratio_per_cluster) |
          (relabel_mode == "count" & !is.na(n_subclass_in_cluster) & n_subclass_in_cluster < min_count_per_cluster),
        "Other", subclass_name
      ),
      supertype_name = ifelse(
        (relabel_mode == "ratio" & !is.na(supertype_ratio) & supertype_ratio < min_ratio_per_cluster) |
          (relabel_mode == "count" & !is.na(n_supertype_in_cluster) & n_supertype_in_cluster < min_count_per_cluster),
        "Other", supertype_name
      ),
      cluster_name = ifelse(
        (relabel_mode == "ratio" & !is.na(clustername_ratio) & clustername_ratio < min_ratio_per_cluster) |
          (relabel_mode == "count" & !is.na(n_clustername_in_cluster) & n_clustername_in_cluster < min_count_per_cluster),
        "Other", cluster_name
      )
    )

  merged_out <- merged_flagged %>%
    select(
      cell_id,
      class_name, subclass_name, supertype_name, cluster_name,
      seurat_cluster, umap_1, umap_2,
      class_ratio, subclass_ratio, supertype_ratio, clustername_ratio
    )

  suffix <- if (relabel_mode == "ratio") {
    paste0("ratio-", format(min_ratio_per_cluster, trim = TRUE, scientific = FALSE))
  } else {
    paste0("count-", as.integer(min_count_per_cluster))
  }

  merged_out_path <- file.path(out_dir, paste0("mapmy_with_seurat_and_ratios_", suffix, ".csv"))
  write.csv(merged_out, merged_out_path, row.names = FALSE)

  hex_dir <- file.path(out_dir, "hex_color_assignments")
  if (!dir.exists(hex_dir)) dir.create(hex_dir, recursive = TRUE)

  class_unique <- merged_out %>% filter(!is.na(class_name)) %>% distinct(class_name) %>% arrange(class_name)
  write.csv(class_unique, file.path(hex_dir, paste0("class_names_unique_", suffix, ".csv")), row.names = FALSE)

  subclass_unique <- merged_out %>% filter(!is.na(subclass_name)) %>% distinct(subclass_name) %>% arrange(subclass_name)
  write.csv(subclass_unique, file.path(hex_dir, paste0("subclass_names_unique_", suffix, ".csv")), row.names = FALSE)

  supertype_unique <- merged_out %>% filter(!is.na(supertype_name)) %>% distinct(supertype_name) %>% arrange(supertype_name)
  write.csv(supertype_unique, file.path(hex_dir, paste0("supertype_names_unique_", suffix, ".csv")), row.names = FALSE)

  clustername_unique <- merged_out %>% filter(!is.na(cluster_name)) %>% distinct(cluster_name) %>% arrange(cluster_name)
  write.csv(clustername_unique, file.path(hex_dir, paste0("cluster_names_unique_", suffix, ".csv")), row.names = FALSE)

  list(
    merged_out_path = merged_out_path,
    suffix = suffix,
    hex_dir = hex_dir
  )
}

run_step2 <- function(assign_dir, palette_dir, class_pal, subclass_pal, supertype_pal, cluster_pal, enabled_types) {
  suppressPackageStartupMessages(library(dplyr))

  stopifnot(dir.exists(assign_dir))
  base_palette_dir <- NULL
  if (!is.null(palette_dir) && nchar(palette_dir) > 0) {
    stopifnot(dir.exists(palette_dir))
    base_palette_dir <- palette_dir
  }
  out_dir <- file.path(assign_dir, "assigned")
  if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)

  palette_map <- list(
    class_names = if (!is.null(class_pal) && nchar(class_pal) > 0) class_pal else if (!is.null(base_palette_dir)) file.path(base_palette_dir, "emission_desat.csv") else NA_character_,
    subclass_names = if (!is.null(subclass_pal) && nchar(subclass_pal) > 0) subclass_pal else if (!is.null(base_palette_dir)) file.path(base_palette_dir, "emission.csv") else NA_character_,
    supertype_names = if (!is.null(supertype_pal) && nchar(supertype_pal) > 0) supertype_pal else if (!is.null(base_palette_dir)) file.path(base_palette_dir, "vivaldi_desat.csv") else NA_character_,
    cluster_names = if (!is.null(cluster_pal) && nchar(cluster_pal) > 0) cluster_pal else if (!is.null(base_palette_dir)) file.path(base_palette_dir, "vivaldi.csv") else NA_character_
  )

  read_palette <- function(path) {
    stopifnot(file.exists(path))
    df <- read.csv(path, stringsAsFactors = FALSE, check.names = FALSE)
    if (!"hex_col" %in% names(df)) stop("Palette missing hex_col column: ", path)
    df$hex_col
  }

  assign_colors_even <- function(names_vec, colors_vec) {
    n <- length(names_vec)
    k <- length(colors_vec)
    if (n == 0) {
      return(data.frame(name = character(0), hex_col = character(0), stringsAsFactors = FALSE))
    }
    if (k < n) {
      stop("Palette colors (", k, ") fewer than names (", n, ")")
    }
    step <- floor(k / n)
    if (step < 1) {
      stop("Computed step < 1. k=", k, ", n=", n)
    }
    idx <- seq(1, k, by = step)
    idx <- idx[seq_len(n)]
    data.frame(name = names_vec, hex_col = colors_vec[idx], stringsAsFactors = FALSE)
  }

  unique_files <- character(0)
  if ("class_names" %in% enabled_types) {
    unique_files <- c(unique_files, Sys.glob(file.path(assign_dir, "class_names_unique_*.csv")))
  }
  if ("subclass_names" %in% enabled_types) {
    unique_files <- c(unique_files, Sys.glob(file.path(assign_dir, "subclass_names_unique_*.csv")))
  }
  if ("supertype_names" %in% enabled_types) {
    unique_files <- c(unique_files, Sys.glob(file.path(assign_dir, "supertype_names_unique_*.csv")))
  }
  if ("cluster_names" %in% enabled_types) {
    unique_files <- c(unique_files, Sys.glob(file.path(assign_dir, "cluster_names_unique_*.csv")))
  }

  if (length(unique_files) == 0) {
    stop("No unique name CSVs found in ", assign_dir)
  }

  for (uf in unique_files) {
    base <- basename(uf)
    type <- sub("_unique.*$", "", base)

    pal_path <- palette_map[[type]]
    if (is.null(pal_path) || is.na(pal_path) || nchar(pal_path) == 0) {
      next
    }
    if (!file.exists(pal_path)) {
      next
    }

    df <- read.csv(uf, stringsAsFactors = FALSE, check.names = FALSE)
    name_col <- names(df)[1]
    vals <- df[[name_col]]

    other_mask <- !is.na(vals) & tolower(trimws(vals)) == "other"
    names_no_other <- sort(unique(vals[!is.na(vals) & !other_mask]))

    pal <- read_palette(pal_path)

    mapping <- NULL
    ok <- TRUE
    tryCatch({
      mapping <- assign_colors_even(names_no_other, pal)
    }, error = function(e) {
      ok <<- FALSE
    })
    if (!ok) next

    if (any(other_mask)) {
      mapping <- bind_rows(mapping, data.frame(name = "Other", hex_col = "#cccccc", stringsAsFactors = FALSE))
    }

    out <- mapping %>% transmute(!!name_col := name, hex_col)
    out_path <- file.path(out_dir, paste0(sub("\\.csv$", "", base), "_hex.csv"))
    write.csv(out, out_path, row.names = FALSE)
  }

  list(assigned_dir = out_dir)
}

run_step3 <- function(hex_dir, mapmy_csv, enabled_types) {
  read_table_auto <- function(path) {
    line1 <- readLines(path, n = 1L, warn = FALSE)
    comma_count <- length(strsplit(line1, ",", fixed = TRUE)[[1]]) - 1L
    tab_count <- length(strsplit(line1, "\t", fixed = TRUE)[[1]]) - 1L
    if (comma_count >= tab_count) {
      df <- tryCatch(read.csv(path, stringsAsFactors = FALSE, check.names = FALSE), error = function(e) NULL)
      if (!is.null(df)) return(df)
    }
    read.delim(path, stringsAsFactors = FALSE, check.names = FALSE)
  }

  trim_ws <- function(x) sub("^\\s+|\\s+$", "", x)

  safe_load_hex_map <- function(path) {
    if (!file.exists(path)) return(character(0))
    df <- read_table_auto(path)
    if (ncol(df) < 2) stop("Hex map file must have 2 columns: <name>, hex_col: ", path)
    name_col <- names(df)[1]
    if (!"hex_col" %in% names(df)) stop("Missing hex_col column in ", path)
    keys <- tolower(trim_ws(df[[name_col]]))
    vals <- df$hex_col
    keep <- !duplicated(keys)
    stats::setNames(vals[keep], keys[keep])
  }

  append_color_for <- function(dt, col_name, map_vec, color_col_out) {
    if (!col_name %in% names(dt)) stop("Column missing: ", col_name)
    v <- dt[[col_name]]
    key <- tolower(v)
    hit <- map_vec[key]
    is_na <- is.na(hit)
    v[is_na] <- "Other"
    hit[is_na] <- "#cccccc"
    dt[[col_name]] <- v
    dt[[color_col_out]] <- hit
    dt
  }

  out_dir <- dirname(mapmy_csv)
  if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

  mm <- read_table_auto(mapmy_csv)

  base_map <- basename(mapmy_csv)
  sfx <- sub("^mapmy_with_seurat_and_ratios_", "", tools::file_path_sans_ext(base_map))
  if (identical(sfx, base_map)) stop("mapmy_csv filename must start with 'mapmy_with_seurat_and_ratios_'")

  req <- character(0)
  if ("class_names" %in% enabled_types) req <- c(req, "class_name")
  if ("subclass_names" %in% enabled_types) req <- c(req, "subclass_name")
  if ("supertype_names" %in% enabled_types) req <- c(req, "supertype_name")
  if ("cluster_names" %in% enabled_types) req <- c(req, "cluster_name")
  missing_cols <- setdiff(req, names(mm))
  if (length(missing_cols) > 0) {
    stop("Input table missing required columns: ", paste(missing_cols, collapse = ", "))
  }

  class_map <- if ("class_names" %in% enabled_types) {
    safe_load_hex_map(file.path(hex_dir, paste0("class_names_unique_", sfx, "_hex.csv")))
  } else character(0)
  subclass_map <- if ("subclass_names" %in% enabled_types) {
    safe_load_hex_map(file.path(hex_dir, paste0("subclass_names_unique_", sfx, "_hex.csv")))
  } else character(0)
  supertype_map <- if ("supertype_names" %in% enabled_types) {
    safe_load_hex_map(file.path(hex_dir, paste0("supertype_names_unique_", sfx, "_hex.csv")))
  } else character(0)
  cluster_map <- if ("cluster_names" %in% enabled_types) {
    safe_load_hex_map(file.path(hex_dir, paste0("cluster_names_unique_", sfx, "_hex.csv")))
  } else character(0)

  if ("class_names" %in% enabled_types) {
    mm <- append_color_for(mm, "class_name", class_map, "class_hex_color")
  }
  if ("subclass_names" %in% enabled_types) {
    mm <- append_color_for(mm, "subclass_name", subclass_map, "subclass_hex_color")
  }
  if ("supertype_names" %in% enabled_types) {
    mm <- append_color_for(mm, "supertype_name", supertype_map, "supertype_hex_color")
  }
  if ("cluster_names" %in% enabled_types) {
    mm <- append_color_for(mm, "cluster_name", cluster_map, "cluster_hex_color")
  }

  base <- tools::file_path_sans_ext(basename(mapmy_csv))
  out_csv <- file.path(out_dir, paste0(base, "_with_hexcolors.csv"))
  write.csv(mm, out_csv, row.names = FALSE)

  list(mapmy_with_hexcolors = out_csv)
}

run_step4 <- function(input_csv, out_dir, point_size, alpha_val, enabled_types) {
  suppressWarnings(suppressMessages({
    library(ggplot2)
    library(dplyr)
    library(cowplot)
  }))

  if (!dir.exists(out_dir)) {
    dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  }

  df <- read.csv(input_csv, stringsAsFactors = FALSE, check.names = FALSE)

  need_cols <- c("umap_1", "umap_2")
  if ("class_names" %in% enabled_types) {
    need_cols <- c(need_cols, "class_name", "class_hex_color")
  }
  if ("subclass_names" %in% enabled_types) {
    need_cols <- c(need_cols, "subclass_name", "subclass_hex_color")
  }
  if ("supertype_names" %in% enabled_types) {
    need_cols <- c(need_cols, "supertype_name", "supertype_hex_color")
  }
  if ("cluster_names" %in% enabled_types) {
    need_cols <- c(need_cols, "cluster_name", "cluster_hex_color")
  }
  miss <- setdiff(need_cols, names(df))
  if (length(miss) > 0) {
    stop("Missing required columns: ", paste(miss, collapse = ", "))
  }

  normalize_level <- function(data, name_col, hex_col) {
    nms <- data[[name_col]]
    hex <- data[[hex_col]]
    nms[is.na(nms) | nms == ""] <- "Other"
    hex[is.na(hex) | hex == ""] <- "#cccccc"
    data[[name_col]] <- nms
    data[[hex_col]] <- hex
    data
  }

  if ("class_names" %in% enabled_types) {
    df <- normalize_level(df, "class_name", "class_hex_color")
  }
  if ("subclass_names" %in% enabled_types) {
    df <- normalize_level(df, "subclass_name", "subclass_hex_color")
  }
  if ("supertype_names" %in% enabled_types) {
    df <- normalize_level(df, "supertype_name", "supertype_hex_color")
  }
  if ("cluster_names" %in% enabled_types) {
    df <- normalize_level(df, "cluster_name", "cluster_hex_color")
  }

  xr <- range(df$umap_1, na.rm = TRUE)
  yr <- range(df$umap_2, na.rm = TRUE)

  save_umap_and_legend <- function(data, group_col, hex_col, title_text, file_path_umap, file_path_legend) {
    map_tbl <- data %>%
      dplyr::select(all_of(c(group_col, hex_col))) %>%
      distinct(.keep_all = TRUE)
    map_tbl <- map_tbl[!duplicated(map_tbl[[group_col]]), ]
    cols_vec <- setNames(map_tbl[[hex_col]], map_tbl[[group_col]])

    p_base <- ggplot(data, aes(x = umap_1, y = umap_2)) +
      geom_point(aes(color = .data[[group_col]]), size = point_size, alpha = alpha_val, stroke = 0) +
      scale_color_manual(values = cols_vec, guide = "none") +
      coord_fixed() +
      xlim(xr[1], xr[2]) +
      ylim(yr[1], yr[2]) +
      labs(title = title_text, x = "UMAP_1", y = "UMAP_2") +
      theme_minimal(base_size = 11) +
      theme(plot.title = element_text(hjust = 0.5, face = "bold"))

    ggsave(filename = file_path_umap, plot = p_base, width = 7, height = 7, units = "in", device = "pdf")

    p_with_legend <- ggplot(data, aes(x = umap_1, y = umap_2)) +
      geom_point(aes(color = .data[[group_col]]), size = point_size, alpha = alpha_val, stroke = 0) +
      scale_color_manual(values = cols_vec, guide = guide_legend(ncol = 1, override.aes = list(size = 3))) +
      theme_void() + theme(legend.position = "right")

    leg <- cowplot::get_legend(p_with_legend)
    h_in <- tryCatch(grid::convertHeight(sum(leg$heights), "in", valueOnly = TRUE), error = function(e) NA_real_)
    w_in <- tryCatch(grid::convertWidth(sum(leg$widths), "in", valueOnly = TRUE), error = function(e) NA_real_)
    if (is.na(h_in)) h_in <- max(1.5, nrow(map_tbl) * 0.25 + 0.75)
    if (is.na(w_in)) w_in <- 3.0
    h_in <- h_in + 0.15
    w_in <- max(3.0, w_in + 0.15)
    grDevices::pdf(file_path_legend, width = w_in, height = h_in, useDingbats = TRUE)
    grid::grid.newpage()
    grid::grid.draw(leg)
    grDevices::dev.off()
  }

  if ("class_names" %in% enabled_types) {
    f_class_umap <- file.path(out_dir, "umap_by_class.pdf")
    f_class_legend <- file.path(out_dir, "legend_umap_by_class.pdf")
    save_umap_and_legend(df, "class_name", "class_hex_color", "UMAP colored by class", f_class_umap, f_class_legend)
  }
  if ("subclass_names" %in% enabled_types) {
    f_subclass_umap <- file.path(out_dir, "umap_by_subclass.pdf")
    f_subclass_legend <- file.path(out_dir, "legend_umap_by_subclass.pdf")
    save_umap_and_legend(df, "subclass_name", "subclass_hex_color", "UMAP colored by subclass", f_subclass_umap, f_subclass_legend)
  }
  if ("supertype_names" %in% enabled_types) {
    f_supertype_umap <- file.path(out_dir, "umap_by_supertype.pdf")
    f_supertype_legend <- file.path(out_dir, "legend_umap_by_supertype.pdf")
    save_umap_and_legend(df, "supertype_name", "supertype_hex_color", "UMAP colored by supertype", f_supertype_umap, f_supertype_legend)
  }
  if ("cluster_names" %in% enabled_types) {
    f_cluster_umap <- file.path(out_dir, "umap_by_cluster.pdf")
    f_cluster_legend <- file.path(out_dir, "legend_umap_by_cluster.pdf")
    save_umap_and_legend(df, "cluster_name", "cluster_hex_color", "UMAP colored by cluster", f_cluster_umap, f_cluster_legend)
  }
}

run_step5 <- function(input_csv, out_dir,
                      legend_row_height_in, legend_min_height_in,
                      legend_width_in, legend_title_extra_in,
                      enabled_types) {
  suppressWarnings(suppressMessages({
    library(dplyr)
    library(ggplot2)
    library(cowplot)
    library(grid)
    library(grDevices)
  }))

  if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

  debug_dir <- file.path(out_dir, "Debug")
  if (!dir.exists(debug_dir)) dir.create(debug_dir, recursive = TRUE, showWarnings = FALSE)

  df <- read.csv(input_csv, stringsAsFactors = FALSE, check.names = FALSE)

  need <- c("seurat_cluster")
  if ("class_names" %in% enabled_types) {
    need <- c(need, "class_name", "class_hex_color")
  }
  if ("subclass_names" %in% enabled_types) {
    need <- c(need, "subclass_name", "subclass_hex_color")
  }
  if ("supertype_names" %in% enabled_types) {
    need <- c(need, "supertype_name", "supertype_hex_color")
  }
  if ("cluster_names" %in% enabled_types) {
    need <- c(need, "cluster_name", "cluster_hex_color")
  }
  miss <- setdiff(need, names(df))
  if (length(miss) > 0) stop("Missing required columns: ", paste(miss, collapse = ", "))

  norm_level <- function(d, name_col, hex_col) {
    d[[name_col]][is.na(d[[name_col]]) | d[[name_col]] == ""] <- "Other"
    d[[hex_col]][is.na(d[[hex_col]]) | d[[hex_col]] == ""] <- "#cccccc"
    d
  }

  if ("class_names" %in% enabled_types) {
    df <- norm_level(df, "class_name", "class_hex_color")
  }
  if ("subclass_names" %in% enabled_types) {
    df <- norm_level(df, "subclass_name", "subclass_hex_color")
  }
  if ("supertype_names" %in% enabled_types) {
    df <- norm_level(df, "supertype_name", "supertype_hex_color")
  }
  if ("cluster_names" %in% enabled_types) {
    df <- norm_level(df, "cluster_name", "cluster_hex_color")
  }

  if (!is.factor(df$seurat_cluster)) {
    if (suppressWarnings(!any(is.na(as.integer(as.character(df$seurat_cluster)))))) {
      ord <- sort(unique(as.integer(as.character(df$seurat_cluster))))
      df$seurat_cluster <- factor(df$seurat_cluster, levels = as.character(ord), ordered = TRUE)
    } else {
      df$seurat_cluster <- factor(df$seurat_cluster, levels = sort(unique(df$seurat_cluster)), ordered = TRUE)
    }
  }

  build_cols <- function(data, name_col, hex_col) {
    m <- data %>%
      select(all_of(c(name_col, hex_col))) %>%
      distinct(.keep_all = TRUE) %>%
      filter(!is.na(.data[[name_col]]), !is.na(.data[[hex_col]]))
    m <- m[!duplicated(m[[name_col]]), ]
    m <- m %>% arrange(.data[[name_col]])
    setNames(m[[hex_col]], m[[name_col]])
  }

  prep_prop <- function(data, name_col) {
    data %>%
      group_by(seurat_cluster, .level = .data[[name_col]]) %>%
      summarise(n = n(), .groups = "drop_last") %>%
      mutate(prop = n / sum(n)) %>%
      ungroup()
  }

  save_legend_pdf <- function(plot_with_legend, n_entries, file_path) {
    lg <- cowplot::get_legend(plot_with_legend + guides(fill = guide_legend(ncol = 1)))
    h_in <- tryCatch(grid::convertHeight(sum(lg$heights), "in", valueOnly = TRUE), error = function(e) NA_real_)
    w_in <- tryCatch(grid::convertWidth(sum(lg$widths), "in", valueOnly = TRUE), error = function(e) NA_real_)
    if (is.na(h_in)) h_in <- n_entries * legend_row_height_in + legend_title_extra_in
    if (is.na(w_in)) w_in <- legend_width_in
    height_in <- max(legend_min_height_in, h_in + 0.15)
    width_in <- max(legend_width_in, w_in + 0.15)
    grDevices::pdf(file_path, width = width_in, height = height_in, useDingbats = TRUE)
    grid::grid.newpage(); grid::grid.draw(lg); grDevices::dev.off()
  }

  make_and_save <- function(data, name_col, hex_col, title_txt, plot_file, legend_file) {
    cols_vec <- build_cols(data, name_col, hex_col)
    prop_df <- prep_prop(data, name_col)

    prop_df$.level <- factor(prop_df$.level, levels = names(cols_vec))

    bad_rows <- !is.finite(prop_df$prop) | is.na(prop_df$prop)
    if (any(bad_rows)) {
      bad_df <- prop_df[bad_rows, ]
      bad_path <- file.path(debug_dir, paste0("debug_nonfinite_", name_col, ".csv"))
      write.csv(bad_df, bad_path, row.names = FALSE)
    }

    totals_df <- prop_df %>%
      dplyr::group_by(seurat_cluster) %>%
      dplyr::summarise(total_prop = sum(prop, na.rm = TRUE), .groups = "drop")
    totals_path <- file.path(debug_dir, paste0("stacked_props_totals_", name_col, ".csv"))
    write.csv(totals_df, totals_path, row.names = FALSE)

    missing_levels <- setdiff(unique(as.character(prop_df$.level)), names(cols_vec))
    if (length(missing_levels) > 0) {
      miss_df <- data.frame(level_missing_in_palette = missing_levels)
      miss_path <- file.path(debug_dir, paste0("debug_palette_missing_", name_col, ".csv"))
      write.csv(miss_df, miss_path, row.names = FALSE)
    }

    p_legend <- ggplot(prop_df, aes(x = seurat_cluster, y = prop, fill = .level)) +
      geom_col(position = "stack", width = 0.9) +
      scale_y_continuous(limits = c(0, 1.001), expand = expansion(mult = c(0, 0))) +
      scale_fill_manual(values = cols_vec, breaks = names(cols_vec), name = NULL, guide = guide_legend(ncol = 1)) +
      labs(title = title_txt, x = "seurat_cluster", y = "proportion") +
      theme_minimal(base_size = 11) +
      theme(plot.title = element_text(hjust = 0.5, face = "bold"),
            legend.position = "right")

    p_noleg <- p_legend + theme(legend.position = "none")
    ggsave(filename = file.path(out_dir, plot_file),
           plot = p_noleg, width = 8, height = 5, units = "in", device = "pdf")

    save_legend_pdf(p_legend, n_entries = length(cols_vec), file.path(out_dir, legend_file))
  }

  specs <- list()
  if ("class_names" %in% enabled_types) {
    specs <- c(specs, list(list(name_col = "class_name", hex_col = "class_hex_color",
                                title = "Proportion by class within seurat_cluster",
                                plot = "stacked_by_class.pdf", legend = "legend_stacked_by_class.pdf")))
  }
  if ("subclass_names" %in% enabled_types) {
    specs <- c(specs, list(list(name_col = "subclass_name", hex_col = "subclass_hex_color",
                                title = "Proportion by subclass within seurat_cluster",
                                plot = "stacked_by_subclass.pdf", legend = "legend_stacked_by_subclass.pdf")))
  }
  if ("supertype_names" %in% enabled_types) {
    specs <- c(specs, list(list(name_col = "supertype_name", hex_col = "supertype_hex_color",
                                title = "Proportion by supertype within seurat_cluster",
                                plot = "stacked_by_supertype.pdf", legend = "legend_stacked_by_supertype.pdf")))
  }
  if ("cluster_names" %in% enabled_types) {
    specs <- c(specs, list(list(name_col = "cluster_name", hex_col = "cluster_hex_color",
                                title = "Proportion by cluster_name within seurat_cluster",
                                plot = "stacked_by_cluster.pdf", legend = "legend_stacked_by_cluster.pdf")))
  }

  for (sp in specs) {
    make_and_save(df, sp$name_col, sp$hex_col, sp$title, sp$plot, sp$legend)
  }
}

step1_res <- run_step1(
  mapmy_csv = args$mapmy_csv,
  cluster_csv = args$cluster_csv,
  relabel_mode = args$relabel_mode,
  min_ratio_per_cluster = args$min_ratio,
  min_count_per_cluster = args$min_count
)

step2_res <- run_step2(
  assign_dir = step1_res$hex_dir,
  palette_dir = args$palette_dir,
  class_pal = args$class_pal,
  subclass_pal = args$subclass_pal,
  supertype_pal = args$supertype_pal,
  cluster_pal = args$cluster_pal,
  enabled_types = enabled_types
)

step3_res <- run_step3(
  hex_dir = step2_res$assigned_dir,
  mapmy_csv = step1_res$merged_out_path,
  enabled_types = enabled_types
)

run_step4(
  input_csv = step3_res$mapmy_with_hexcolors,
  out_dir = args$output_dir,
  point_size = args$point_size,
  alpha_val = args$alpha,
  enabled_types = enabled_types
)

run_step5(
  input_csv = step3_res$mapmy_with_hexcolors,
  out_dir = args$output_dir,
  legend_row_height_in = args$legend_row_height,
  legend_min_height_in = args$legend_min_height,
  legend_width_in = args$legend_width,
  legend_title_extra_in = args$legend_title_extra,
  enabled_types = enabled_types
)
