pipeline_config <- list(
  prep = list(
    clust_rest = list(
      input_dir = "prep/clust_rest",
      output_dir = "input/clust_rest"
    ),
    per_clust = list(
      input_dir = "prep/per_clust",
      output_dir = "input/per_clust"
    )
  ),
  ilisi = list(
    # Each directory should contain exactly one CSV with the expected columns.
    coords_csv = "input/clust_embed",
    latent_csv = "input/latent",
    neighbors_csv = "input/knn",
    output_dir = "output/ilisi",
    base_filename = "analysis",
    k_neighbors = 90,
    group_pairs = NULL,
    neighbor_modes = c("latent", "knn")
  ),
  dotplots = list(
    clust_rest = list(
      de_dir = "input/clust_rest",
      markers_dir = "input/gene_set_markers/clust_rest",
      output_dir = "output/dotplots/clust_rest",
      size_mode = "primary",
      plot_height = 16,
      plot_width = 8
    ),
    per_clust = list(
      de_dir = "input/per_clust",
      markers_dir = "input/gene_set_markers/per_clust",
      output_dir = "output/dotplots/per_clust",
      size_mode = "delta",
      plot_height = 10,
      plot_width = 8,
      lfc_multiplier = 1
    )
  ),
  jaccard = list(
    de_dir = "input/clust_rest",
    lfc_wide_dir = "input/clust_rest_lfc_wide",
    fc_linear_dir = "input/clust_rest_fc_wide",
    output_dir = "output/jaccard",
    enable_clustering = TRUE
  )
)

pipeline_config
