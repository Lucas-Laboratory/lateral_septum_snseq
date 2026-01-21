# Code Repository for Baumgartner et al.

***This repository contains standalone scientific data processing and visualization scripts and pipelines refactored into consistent command-line interfaces for archival and reproduction purposes.***

## Scripts:
- scripts/data_manipulation/convert_10x_h5_to_h5ad.py: Convert a 10x Genomics HDF5 matrix to H5AD.
- scripts/data_manipulation/summarize_10x_h5_matrix.R: Summarize basic metrics from a 10x Genomics HDF5 matrix.
- scripts/data_manipulation/remove_barcodes_from_10x_h5.R: Remove listed barcodes from a 10x Genomics HDF5 matrix.
- scripts/data_manipulation/filter_high_mito_10x_h5.R: Filter barcodes based on mitochondrial percentage thresholds.
- scripts/data_manipulation/remove_barcodes_from_csv_h5.R: Remove barcodes listed in a CSV file from a 10x Genomics HDF5 matrix.
- scripts/data_manipulation/merge_10x_h5_matrices.R: Merge multiple 10x Genomics HDF5 matrices into one output.
- scripts/data_manipulation/remove_doublets_from_h5.R: Remove barcodes classified as doublets based on CSV annotations.
- scripts/data_manipulation/derive_kind_from_subclass.R: Derive a simplified kind label from a subclass name column.
- scripts/data_manipulation/inspect_h5_structure.R: Inspect the internal structure of an HDF5 file.
- scripts/data_manipulation/qc_barcodes_umi_mito.R: Generate UMI and mitochondrial QC metrics, plots, and CSVs.
- scripts/data_manipulation/prefix_barcodes_merge_h5.R: Prefix barcodes per sample and merge multiple 10x HDF5 matrices.
- scripts/data_manipulation/dotplot_from_marker_csvs.R: Create dot plots from marker CSVs and a differential expression table.
- scripts/data_viz/fraction_expressing_plots.R: Plot fraction of barcodes expressing genes by cluster.
- scripts/data_viz/cluster_group_stacked_counts.R: Plot stacked barcode counts by cluster and group patterns.
- scripts/data_viz/umi_violin_by_cluster.R: Create violin plots of UMI counts per barcode by cluster.
- scripts/data_viz/sankey_three_axis.R: Create a three-axis Sankey plot from a CSV table.
- scripts/data_viz/sankey_three_axis_minimal.R: Create a three-axis Sankey plot without reordering or special handling.
- scripts/data_viz/volcano_cluster_vs_rest.R: Create per-cluster volcano plots from differential expression results.
- scripts/data_viz/volcano_per_cluster.R: Create per-cluster volcano plots from differential expression results.
- scripts/data_viz/annotation_umap_pipeline.R: Run a multi-step annotation and visualization pipeline for UMAP and stacked plots.
- scripts/data_viz/dotplot_heatmap_from_markers.R: Create dot plots and heatmaps for marker genes using differential expression results.
- scripts/pre_pro/SeuratWrappers/sctransform_first_pass.R: Run first-pass SCTransform and export variable feature diagnostics.
- scripts/pre_pro/SeuratWrappers/sctransform_second_pass_grid.R: Run second-pass SCTransform with grid search clustering and UMAP outputs.
- scripts/pre_pro/soupx_manual_exclude.R: Run SoupX correction with barcode exclusion and diagnostic outputs.
- scripts/pre_pro/scdblfinder_on_seurat.R: Run scDblFinder on Seurat RDS files and generate diagnostics.

## Pipelines:
- pipelines/lisi_dotplot_jaccard_pipeline: R pipeline for DE prep, iLISI scoring, dot plots, and weighted Jaccard summaries.
- pipelines/scvi_tools_cli_studio: Python CLI pipeline for scVI/scANVI/multiVI training, inference, clustering, and DE.

## Color palettes
Custom color palettes are provided in `/color_pals`. Color palettes were designed for data visualization of large sets of qualitative variables. 

## A note on expected `.csv` formats
Scripts do not always define expected CSV columns, look at optional flags to infer expected CSV format.

## A note on documentation
Generally, all documentation is contained in docstrings and can be converted to markdown formatted and rendered as markdown with a helper script if desired.

## Requirements:
- Python: `requirements/python/requirements.txt`
- R: `requirements/R/requirements.txt`

**NOTE:** Requirements are for non-pipeline wrappers and helper scripts. Please reference documentation for `/pipelines` for additional requirements for those processes.

## Usage examples:
- Python install: `pip install -r requirements/python/requirements.txt`
- R install (example): `Rscript -e "install.packages(readLines('requirements/R/requirements.txt'))"`
- Python: `python scripts/data_manipulation/convert_10x_h5_to_h5ad.py --input input.h5 --output output.h5ad`
- R: `Rscript scripts/data_manipulation/summarize_10x_h5_matrix.R --input input.h5 --output matrix_summary.txt`
- R scripts use underscore-separated long flags (for example, `--output_dir`).

## Known issues:
- Sankey plots may show "Other" or other potential categories at the top of the third axis even when it is not the largest stratum in `scripts/data_viz/sankey_three_axis.R` and `scripts/data_viz/sankey_three_axis_minimal.R`. This behavior could not be corrected with multiple wrapper-side patches, suggesting the behavior likely ggalluvial-related.
- The max() funct warning message in `scripts/data_viz/volcano_culster_vs_rest.R` and `scripts/data_viz/volcano_per_cluster,R` is expected.

## Testing statement
After CLI refactor was performed (argparse and optparse), standard smokescreens were performed as well as validation testing with live data. Multi-file inputs were not tested during live data validation.

## Archive notice: 
This repository is an archive associated with a publication and is not under active development or maintenance.

## Legal / license
This repository is provided **as-is**, without warranty of any kind, see `LICENSE.md`. You are responsible for installing third-party dependencies and complying with their licenses. Any reference to `scvi-tools`, the **Allen Institute for Brain Science**, or `MapMyCells` does not imply endorsement or affiliation.

**This repository includes code derived from: Yosef Lab, Weizmann Institute of Science**
**BSD 3-Clause License (see `pipelines/scvi_tools_cli_studio/module/scvi_tools_hotpatch/LICENSE.bsd3-clause`)**
