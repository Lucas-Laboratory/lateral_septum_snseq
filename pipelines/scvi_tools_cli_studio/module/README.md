# scvi_tools_cli_studio

NOTE: This pipeline does not install `scvi-tools` (or any modifications) at runtime. Install dependencies manually before running `init.py`. Drop-in patch instructions are in `module/scvi_tools_drop_in/DROPINPATCHINSTRUCTIONS.md`. Tested in `scvi-tools v1.3.3` and `scvi-tools v1.4.1`.

Legal / license / affiliation note: This repository is provided **as-is**, without warranty of any kind. You are responsible for installing third-party dependencies and complying with their licenses. Compatibility with MapMyCells (Allen Institute) does not imply endorsement or affiliation.

<p align="left">
  <strong>Version:</strong> 0.5<br>
  <strong>Last Updated:</strong> 02 November 2025
</p>

`scvi_tools_cli_studio` packages the scripts required to run GEX-only and multi-modal pipelines built on scvi-tools, including standalone scVI, standalone scANVI, multiVI, and the staged scVI→scANVI refinement track. The CLI handles preprocessing, model training, inference, clustering, and differential expression for single-nucleus RNA-seq (snSEQ) and ATAC-seq experiments.

---

## Table of Contents

1. [Quick Start](#quick-start)
2. [Input Layout](#input-layout)
   - [ATAC Inputs](#atac-inputs)
   - [GEX Inputs](#gex-inputs)
   - [MapMyCells Annotations](#allen-brain-institute-abi-mapmycells-annotations)
3. [Outputs](#outputs)
4. [Pipeline Overview](#pipeline-overview)
5. [Implementation Notes](#implementation-notes)
6. [Checkpointing & Reentry](#checkpointing--reentry)
7. [Flags / Arguments](#flags--arguments)
8. [Design Covariate Strings](#design-covariate-strings)
9. [Python Modules](#python-modules)
10. [Reference Scripts](#reference-scripts)
11. [Maintenance Statement](#maintenance-statement)

---

## Quick Start

1. Create and activate a Python environment that includes at minimum `anndata`, `scanpy`, `scvi-tools`, `pandas`, `numpy`, `scipy`, `igraph`, `leidenalg`, and `h5py`. (The scran-like latent DE mode introduced in v0.4 relies only on the standard library for threading—no additional packages are required.) Alternatively, all dependencies can be installed using `pip install -r requirements.txt` from within `/module` directory. Patch `scvi-tools` if necessary.
2. Place your inputs beneath `module/input/` using the directory structure described below (e.g. H5 matrices under `input/atac` and `input/gex`, annotation CSVs under `input/mapmycells`).
    - ATAC-seq h5 files are only required for the multiVI branch.
    - The MapMyCells annotations are used in scANVI fine tuning, which is only available in the stand alone branch or the scVI branch. They can also be used for supplementing the `design matrix`, ***S*** which may improve performance or reduce cell type variation representation in the model weights: registered in the `--use_cell_type_covar True` flag.
    - The MapMyCells file is derived from `https://knowledge.brain-map.org/mapmycells/process/ → Hierarchical Mapping` with the metadata head stripped.
3. From the `module/` directory, launch the pipeline:
   ```bash
   python init.py \
     --h5_atac_dir input/atac \
     --h5_gex_dir input/gex \
     --h5_mapmy_dir input/mapmycells \
     --output_dir output \
     --de_per_cluster False
   ```
    - The flag `--de_per_cluster False` obviates the need to define a DE comparison between samples and will only perform descriptive analysis, without experiemental comparison.
   Add any additional flags you need (for example `--seed 4242`, one of the `--reenter_*` options, or the new scran-like latent comparisons via `--de_scran_like True --de_scran_workers 4`).
   Without extra flags the command runs the RNA-only scVI pipeline; add `--select_model scanvi` to train scANVI directly, `--select_model multivi` for the multiVI (RNA+ATAC) workflow, or `--select_model scvi_scanvi` to pretrain scVI and immediately fine-tune scANVI using MapMyCells labels.
   On macOS you can wrap the command with `stay_active.py` to prevent the machine from sleeping (on other platforms the helper simply re-runs the command without modifying sleep behavior):
   ```bash
   python stay_active.py -- python init.py \
     --h5_atac_dir input/atac \
     --h5_gex_dir input/gex \
     --h5_mapmy_dir input/mapmycells \
     --output_dir output
   ```
4. Monitor progress in `output/log/pipeline.log` (or stage-specific logs when `--concat_log False`).
5. Review generated artifacts in the `output/` tree detailed later in this document.
6. GPU acceleration is auto-detected (Apple `mps` or CUDA). Pass `--use_gpu False` to force CPU, or `--use_gpu True` to require a GPU.

---

## Input Layout

Unless otherwise specified, all inputs live under `module/input/`. ATAC and GEX H5 files must share overlapping barcodes; non-overlapping barcodes are excluded downstream. Provide as many `.h5` files per modality as needed (see below).

### Expected Input File Structure
```
    module/
    └── input/
        ├── atac/
        │   └── .H5 files containing project-related ATAC-seq data matricies and metadata. (optional for multiVI model branch)
        ├── gex/
        │   └── .H5 files containing project-related RNA-seq data matricies and metadata. (required for all model branches)
        └── mapmycells/
            └── .CSV file containing MapMyCells metadata. (optional for scANVI fine tuning)
```

### ATAC Inputs

`input/atac/` should contain the ATAC-seq H5 matrices produced by `build_atac_H5_from_outs_fragbarcodes.py` and `correct_atac_gene_names.py` (available in `module/reference/`, though not used directly during the multiVI run).

#### Example ATAC H5 Structure

```text
GROUP    : /matrix  keys(sample)=['barcodes', 'data', 'features', 'indices', 'indptr', 'shape']
DATASET  : /matrix/barcodes  shape=(590158,)  dtype=|S46
DATASET  : /matrix/data  shape=(70675588,)  dtype=int32
GROUP    : /matrix/features  keys(sample)=['feature_type', 'gene_distance', 'gene_name', 'genome', 'id', 'name', 'peak_type']
DATASET  : /matrix/features/feature_type  shape=(144006,)  dtype=|S5
DATASET  : /matrix/features/gene_distance  shape=(144006,)  dtype=|S7
DATASET  : /matrix/features/gene_name  shape=(144006,)  dtype=|S14
DATASET  : /matrix/features/genome  shape=(144006,)  dtype=|S4
DATASET  : /matrix/features/id  shape=(144006,)  dtype=|S12
DATASET  : /matrix/features/name  shape=(144006,)  dtype=|S25
DATASET  : /matrix/features/peak_type  shape=(144006,)  dtype=|S10
DATASET  : /matrix/indices  shape=(70675588,)  dtype=int32
DATASET  : /matrix/indptr  shape=(590159,)  dtype=int32
DATASET  : /matrix/shape  shape=(2,)  dtype=int64
```

**Note:** `gene_name` stores the gene symbol associated with each fragment (may be blank). Multiple fragments may share a gene symbol.

### GEX Inputs

`input/gex/` contains standard 10x-style snSEQ/scSEQ expression matrices (`rm_dbl_10xh5_loop_sink_log.R` in `module/reference/` can create them, though it is not invoked by the pipeline).

#### Example GEX H5 Structure

```text
GROUP    : /matrix  keys(sample)=['barcodes', 'data', 'features', 'indices', 'indptr', 'shape']
DATASET  : /matrix/barcodes  shape=(7894,)  dtype=|S46
DATASET  : /matrix/data  shape=(14163750,)  dtype=float64
GROUP    : /matrix/features  keys(sample)=['feature_type', 'id', 'name']
DATASET  : /matrix/features/feature_type  shape=(25602,)  dtype=|S15
DATASET  : /matrix/features/id  shape=(25602,)  dtype=|S15
DATASET  : /matrix/features/name  shape=(25602,)  dtype=|S15
DATASET  : /matrix/indices  shape=(14163750,)  dtype=int32
DATASET  : /matrix/indptr  shape=(7895,)  dtype=float64
DATASET  : /matrix/shape  shape=(2,)  dtype=int32
```

### Allen Brain Institute (ABI) MapMyCells Annotations

`input/mapmycells/` contains CSV annotations used for scANVI training.

#### Example Header

| cell_id | class_label | class_name | class_bootstrapping_probability | subclass_label | subclass_name | subclass_bootstrapping_probability | supertype_label | supertype_name | supertype_bootstrapping_probability | cluster_label | cluster_name | cluster_alias | cluster_bootstrapping_probability |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| "control_barcodestring" | "string_CLASS_##" | "## name" | ... | ... | ... | ... | ... | ... | ... | ... | ... | ... | ... |

*Key columns:* `cell_id` (barcode metadata), `cluster|class|subclass|supertype_name` (annotation labels), and the corresponding `_bootstrapping_probability` columns (confidence scores).

---

## Outputs

All artifacts are written beneath the directory passed to `--output_dir` (defaults to `output/`). Filenames inherit any prefix provided via `--prefix` (e.g. `run01`) and the active pipeline token (`scvi`, `scanvi`, `multivi`, or `scvi_scanvi_<stage>` for staged runs).

```text
output/
├── log/
│   ├── pipeline.log                     # Concatenated log (or per-stage when --concat_log False)
│   ├── cli_YYYYMMDDTHHMMSSZ.txt         # Saved CLI invocations (controlled by --save_cli)
│   ├── *_model_summary.txt              # Torch module summaries for trained models (scVI / scANVI / multiVI)
│   ├── clustering_parameters*.txt       # Neighbors / embedding params (when --cluster_metrics True)
│   ├── mudata_summary.json              # Optional MuData summary (when --debugging True)
│   └── adata_summary.json               # Optional AnnData summary (when --debugging True)
├── train_viz/
│   ├── *scvi_training_history*.csv      # Per-epoch metrics (ELBO, KL, reconstruction loss)
│   ├── *scanvi_training_history*.csv
│   ├── *multivi_training_history*.csv
│   ├── *scvi_training_curves*.pdf       # Training diagnostics PDFs
│   ├── *scanvi_training_curves*.pdf
│   └── *multivi_training_curves*.pdf
├── models/
│   ├── scvi/<stage_prefix>_scvi_model/
│   │   ├── model.pt                     # scVI checkpoint
│   │   └── adata.h5ad                   # AnnData snapshot
│   ├── scanvi/<stage_prefix>_scanvi_model/
│   │   ├── model.pt                     # scANVI checkpoint
│   │   └── adata.h5ad                   # AnnData snapshot
│   └── multivi/<stage_prefix>_multivi_model/
│       ├── model.pt                     # multiVI checkpoint
│       └── mdata.h5mu                   # MuData snapshot
├── object/
│   ├── <pipeline_prefix>_preprocessed.h5mu         # MuData after preprocessing (and optional ATAC feature selection)
│   ├── <stage_prefix>_post_inference.h5ad          # AnnData after inference (latent key stored in .uns)
│   ├── <stage_prefix>_post_clustering.h5ad         # AnnData with Leiden clusters and embeddings
│   └── prefilter/
│       ├── <pipeline_prefix>_rna_prefilter.h5ad    # RNA matrix prior to ATAC feature filtering
│       └── <pipeline_prefix>_atac_prefilter.h5ad   # ATAC matrix prior to feature filtering
├── clust/
│   ├── data/
│   │   ├── <stage_prefix>_latent_representation*.csv   # Latent embeddings (rows = barcodes)
│   │   ├── <stage_prefix>_neighbor_graph*.csv          # Graph exported from scanpy.pp.neighbors
│   │   ├── <stage_prefix>_cluster_hex_colors*.csv      # Hex color assigned to each barcode for embedding plots
│   │   ├── <stage_prefix>_cluster_embeddings*.csv      # Barcode / cluster / embedding coordinates (long format)
│   │   ├── <stage_prefix>_scanvi_predictions*.csv      # scANVI predictions (when scANVI inference is run)
│   │   └── <stage_prefix>_cluster_reindex*.csv         # Mapping of original Leiden IDs to size-ranked labels with barcode counts
│   └── viz/
│       ├── <stage_prefix>_umap_clusters*.pdf        # UMAP projections colored by Leiden clusters
│       └── <stage_prefix>_tsne_clusters*.pdf        # t-SNE projections colored by Leiden clusters
└── de/
    ├── clust_rest/
    │   └── latent/
    │       └── cluster_*_vs_rest_latent*.csv   # Latent DE (gene, Bayes stats, empirical p-values)
    ├── per_clust/
    │   └── latent/
    │       └── cluster_*_<group1>_vs_<group2>_latent*.csv
    └── scran_like/
        ├── latent/
        │   └── scran_like_cluster_*_vs_*_latent*.csv
        └── summary/
            ├── scran_like_de_lfc_mean_cluster_*.csv
            ├── scran_like_de_fdr_cluster_*.csv
            ├── scran_like_de_prob_not_cluster_*.csv
            └── scran_like_de_pct_diff_cluster_*.csv
```

`<stage_prefix>` denotes the stage-specific token applied in this release (e.g. `scvi`, `scanvi`, `multivi`, or `scvi_scanvi_scvi`). `<pipeline_prefix>` captures the pipeline-wide tag such as `scvi`, `scanvi`, `multivi`, or `scvi_scanvi`, combined with any user-specified prefix.

*Tip:* Shared directories (e.g. Dropbox) may introduce extra metadata files such as `.DS_Store`. These are not generated by the pipeline itself.

---

## Pipeline Overview

1. Load ATAC and GEX `.h5` files.
2. Harmonise file structure for multiVI input; filter to intersecting barcodes (GEX ∩ ATAC).
3. Optionally perform ATAC variable feature selection (controlled by `--atac_feats`).
4. Train multiVI when `--select_model multivi` (or a multiVI reentry path is supplied) and persist the checkpoint.
5. Train scVI when requested (`--select_model scvi` or `scvi_scanvi`), saving the RNA-only checkpoint.
6. Load and threshold MapMyCells annotations when an scANVI run is requested (`--select_model scanvi` or `scvi_scanvi`).
7. Train scANVI either from scratch (scanvi) or by fine-tuning the freshly trained scVI weights (scvi_scanvi).
8. Run inference for the chosen model branch (`--choose_inference`) to obtain latent representations.
9. Persist intermediate AnnData/MuData snapshots.
10. Perform Leiden clustering on the latent space.
11. Export latent embeddings, neighbor graphs, and barcode-level metadata; render UMAP/t-SNE plots.
12. Run differential expression (cluster vs rest, optional per-cluster sample comparisons, and optional scran-like pairwise testing) on the latent representation.
13. Save DE outputs (long-format CSVs) and training histories.
14. Optionally run debugging exports (summaries of MuData / AnnData structures).

---

## Implementation Notes

- `init.py` is the CLI entrypoint orchestrating preprocessing, training, inference, clustering, and DE. Reentry flags (`--reenter_scvi`, `--reenter_multi`, `--reenter_anvi`, `--reenter_infer`, `--reenter_clust`) resume from artifacts under `output/`.
- `utils.OutputPaths` ensures a consistent output layout and handles directory creation.
- Input validation (`load_h5.py`) logs each `.h5` schema before harmonisation (`prep_filter_data.py`).
- `var_feats_atac.py` selects variable ATAC features when requested.
- Barcode alignment propagates the RNA `source_file` batch label to the matched ATAC barcodes so both modalities share a batch key.
- ATAC peak coordinates are harmonised by rounding their start and end positions to the nearest multiple of `--atac_peak_bin` (default 200 bp). The rounded intervals act as canonical peak IDs within each batch so that sites like `chr1:100015-100185` and `chr1:100020-100200` collapse to the same `chr1:100000-100200` window. We never rebuild peaks around summits or tile the genome; instead, we preserve the original peak name alongside the canonicalised bin so downstream QC can reconcile back to the source intervals.
- `fast_run.py` enables the `--fast_run` mode, subsampling to 100 barcodes/features per modality for rapid smoke tests.
- `multivi_wrapper.py`, `scvi_wrapper.py`, `scanvi_wrapper.py`, and `run_inference.py` auto-select GPU acceleration (MPS or CUDA when available), write checkpoints to `output/models`, and record training histories in `output/train_viz`. The scANVI stage either trains from scratch or fine-tunes a detached copy of the scVI weights (when using the `scvi_scanvi` workflow); base checkpoints remain untouched.
- `clustering_viz.py` generates neighbor graphs, latent embeddings, UMAP/t-SNE plots, and logs clustering hyperparameters when requested.
- Differential expression modules (`latent_de_*`, `latent_de_scran_like.py`) stream CSV outputs into the structured `output/de` hierarchy.
- The pipeline snapshots key AnnData/MuData objects (`preprocessed.h5mu`, `post_inference.h5ad`, `post_clustering.h5ad`) to support modular reentry.
- Clusters are renumbered immediately after Leiden so that `0` corresponds to the largest barcode set; the mapping (including original IDs and barcode counts) is exported to `output/clust/data/*cluster_reindex.csv` and propagated to every downstream model before DE.

**Example invocation**

```bash
python init.py \
  --h5_atac_dir input/atac \
  --h5_gex_dir input/gex \
  --h5_mapmy_dir input/mapmycells \
  --output_dir output \
  --seed 4242
```

---

## Checkpointing & Reentry

You may resume the pipeline from intermediate artifacts by supplying one or more `--reenter_*` flags (hyphenated forms like `--reenter-infer` are also accepted):

1. `--reenter_scvi`: directory containing `model.pt` and `adata.h5ad` (scVI checkpoint).
2. `--reenter_multi`: directory containing `model.pt` and `mdata.h5mu` (multiVI checkpoint).
3. `--reenter_anvi`: directory containing `model.pt` and `adata.h5ad` (scANVI checkpoint).
4. `--reenter_infer`: path to `post_inference.h5ad`.
5. `--reenter_clust`: path to `post_clustering.h5ad` (contains cluster labels and latent key).

### Example Commands

All commands assume execution from the `module/` directory with standard outputs under `output/`.

**Resume scVI→scANVI after scVI pretraining**

```bash
python init.py \
  --select_model scvi_scanvi \
  --reenter_scvi output/models/scvi/scvi_model \
  --h5_atac_dir input/atac \
  --h5_gex_dir input/gex \
  --h5_mapmy_dir input/mapmycells \
  --output_dir output
```

**Resume multiVI pipeline for clustering/DE**

```bash
python init.py \
  --select_model multivi \
  --choose_inference multivi \
  --reenter_multi output/models/multivi/multivi_model \
  --output_dir output
```

**Reuse a saved post-inference AnnData (rerun clustering / DE)**

```bash
python init.py \
  --select_model scanvi \
  --choose_inference scanvi \
  --reenter_infer output/object/post_inference.h5ad \
  --reenter_anvi output/models/scanvi/scanvi_model \
  --output_dir output
```

*Tip:* Provide `--reenter_multi` instead of `--reenter_anvi` when only the multiVI checkpoint is available. At least one model path is required for downstream DE.

**Resume directly at differential expression (using clustered AnnData)**

```bash
python init.py \
  --reenter_clust output/object/post_clustering.h5ad \
  --reenter_anvi output/models/scanvi/scanvi_model \
  --select_model scanvi \
  --choose_inference scanvi \
  --output_dir output
```

**Combine clusters during DE reentry**

```bash
python init.py \
  --reenter_clust output/object/post_clustering.h5ad \
  --reenter_anvi output/models/scanvi/scanvi_model \
  --combine_clusters "0,3,4;1,2;21,45" \
  --output_dir output
```

Ensure the AnnData supplied to `--reenter_clust` includes both the stored `latent_key` and cluster assignments (written during clustering). As above, `--reenter_multi` can replace `--reenter_anvi` when the scANVI checkpoint is unavailable.

### Combining Clusters During Reentry

`--combine_clusters` is only honoured alongside `--reenter_clust` and takes a semicolon-delimited list of cluster groups. Within each group, clusters are comma-separated: `"0,3,4;1,2;21,45"` merges clusters 0/3/4, 1/2, and 21/45. Each cluster may appear at most once; duplicate usage (for example `"0,4;25,0"`) fails fast. The pipeline assigns alphabetical placeholders (`a`, `b`, `c`, … `aa`, `ab`, …) to the supplied groups, recomputes cluster sizes, renumbers all clusters from largest to smallest, and re-exports every clustering artifact with a `_comb_clust` suffix:

- `output/clust/data/*_comb_clust.csv` (neighbor graph, embeddings, renumbering map)
- `output/clust/viz/*_comb_clust.pdf` (UMAP / t-SNE cluster plots)
- `output/de/**/**/*_comb_clust.csv` (latent DE outputs that were requested)
- `output/object/post_clustering_comb_clust*.h5ad` (combined AnnData snapshot)

The combined AnnData includes `uns["leiden_combined_groups"]`, enumerating which original clusters contributed to each placeholder.
Original clustering outputs (without the suffix) remain available alongside the combined versions for comparison.

---

## Flags / Arguments

### Input & Output
- `--h5_atac_dir` *(path, default `input/atac`)*: Location of ATAC `.h5` files.
- `--h5_gex_dir` *(path, default `input/gex`)*: Location of GEX `.h5` files.
- `--h5_mapmy_dir` *(path, default `input/mapmycells`)*: Location of MapMyCells annotations.
- `--default_h5_load` *(bool, default `False`)*: Skip internal reformatting and rely on scvi-tools defaults.
- `--output_dir` *(path, default `output`)*: Root directory for all pipeline artifacts.
- `--save_cli` *(bool, default `True`)*: Persist each CLI invocation to `output/log/`.
- `--prefix` *(str, optional)*: Prepends (using an `_` symbol) a string (e.g. `run01`) to every generated file.

### Feature Selection & Preprocessing
- `--atac_feats` *(int or `None`)*: Limit ATAC features to the top N variable peaks (`Inf` keeps all).
- `--atac_peak_bin` *(int, default `200`)*: Bin size (bp) for aligning ATAC peaks; set `0` to disable rounding.
- `--design_covars` *(str or `None`)*: Barcode-derived covariates for the design matrix (see [Design Covariate Strings](#design-covariate-strings)).
- `--batch_key_def` *(str or `None`)*: Selects which design covariate should serve as `batch_key`; all other covariates are passed as categorical covariates.

### MapMyCells Annotation Options
- `--mapmy_annotation` *(str, default `supertype_name`)*: Annotation column used as scANVI labels.
- `--mapmy_barcode` *(str, default `cell_id`)*: Column containing barcode IDs.
- `--mapmy_prob` *(str, derived)*: Probability column; defaults to `<annotation>_bootstrapping_probability`.
- `--mapmy_prob_threshold` *(float, default `0.95`)*: Minimum probability to keep a label; lower values become `unlabeled`.
- `--mapmy_count_threshold` *(int, default `50`)*: Minimum label count before collapsing to `unlabeled`.
- `--use_cell_type_covar` *(bool, default `False`)*: Derive a broad `Category` covariate from the MapMyCells `class_name` column and append it to the design matrix (`other` is assigned when a barcode lacks a match).
- `--cell_type_covar_unmod` *(bool, default `False`)*: When paired with `--use_cell_type_covar True`, keep the lowercase class-name suffix as-is (no `other` fallback or mixing rules) so every distinct suffix becomes its own category.

### Shared Model Hyperparameters
- `--shared_hidden_n` *(int, default `128`)*: Hidden layer width shared across scVI, multiVI, and scANVI.
- `--shared_hidden_layers` *(int, default `2`)*: Encoder/decoder depth (number of hidden layers) applied to each model family.
- `--shared_latent_n` *(int, default `30`)*: Latent dimensionality shared across scVI, multiVI, and scANVI.
- `--shared_dropout_rate` *(float, default `0.1`)*: Dropout rate applied when instantiating all models.
- `--shared_batch_size` *(int, default `128`)*: Mini-batch size leveraged by scVI, multiVI, and scANVI training loops.
- `--shared_validation_size` *(float, default `0.1`)*: Fraction of cells reserved as a validation split during training. Set to `0` (or a negative value) to disable validation.

### scVI Training
- `--scvi_epochs` *(int, default `200`)*: scVI training epochs.
- `--scvi_plots` *(bool, default `True`)*: Save scVI training curves to PDF.
- `--scvi_model` *(bool, default `True`)*: Emit scVI model summary text.
- `--scvi_learning_rate` *(float, default `1e-3`)*: Learning rate passed to the scVI trainer.
- `--scvi_kl_weight` *(float, default `None`)*: Override the `kl_weight` used in the scVI training plan.
- `--scvi_n_epochs_kl_warmup` *(int, default `None`)*: Override KL warmup epochs for scVI.
- `--scvi_weight_decay` *(float, default `None`)*: Override weight decay applied during scVI training.
- `--scvi_early_stopping_monitor` *(str, default `None`)*: Target metric for scVI early stopping.
- `--scvi_early_stopping_patience` *(int, default `None`)*: Epoch patience before triggering scVI early stopping.
- `--scvi_early_stopping_min_delta` *(float, default `None`)*: Minimum improvement required for scVI early stopping.
- `--scvi_early_stopping_warmup_epochs` *(int, default `None`)*: Epochs to skip before considering scVI early stopping.
- `--scvi_early_stopping_mode` *(str, default `None`)*: Early stopping mode (`min`, `max`, or `auto`) for scVI.
- `--scvi_reduce_lr_on_plateau` *(bool, default `None`)*: Toggle learning-rate reduction on plateau for scVI training.

### multiVI Training
- `--multi_epochs` *(int, default `200`)*: multiVI training epochs.
- `--multi_plots` *(bool, default `True`)*: Save multiVI training curves to PDF.
- `--multi_model` *(bool, default `True`)*: Emit multiVI model summary text.
- `--multivi_learning_rate` *(float, default `1e-3`)*: Learning rate passed to the multiVI trainer.
- `--multi_kl_weight` *(float, default `None`)*: Override the `kl_weight` used in the multiVI training plan.
- `--multi_n_epochs_kl_warmup` *(int, default `None`)*: Override the KL warmup epochs for multiVI.
- `--multi_weight_decay` *(float, default `None`)*: Override the weight decay applied during multiVI training.
- `--multi_early_stopping_monitor` *(str, default `None`)*: Target metric for multiVI early stopping.
- `--multi_early_stopping_patience` *(int, default `None`)*: Patience (epochs) before triggering multiVI early stopping.
- `--multi_early_stopping_min_delta` *(float, default `None`)*: Minimum improvement required for multiVI early stopping.
- `--multi_early_stopping_warmup_epochs` *(int, default `None`)*: Epochs to skip before considering multiVI early stopping.
- `--multi_early_stopping_mode` *(str, default `None`)*: Early stopping mode (`min`, `max`, or `auto`) for multiVI.
- `--multi_reduce_lr_on_plateau` *(bool, default `None`)*: Toggle learning-rate reduction on plateau for multiVI training.

### scANVI Training
- `--anvi_epoch` *(int, default `50`)*: scANVI training epochs.
- `--anvi_plots` *(bool, default `True`)*: Save scANVI training curves to PDF.
- `--anvi_model` *(bool, default `True`)*: Emit scANVI model summary text.
- `--anvi_learning_rate` *(float, default `1e-3`)*: Learning rate used during scANVI training.
- `--anvi_kl_weight` *(float, default `None`)*: Override the `kl_weight` used in the scANVI training plan.
- `--anvi_n_epochs_kl_warmup` *(int, default `None`)*: Override the KL warmup epochs for scANVI.
- `--anvi_weight_decay` *(float, default `None`)*: Override the weight decay applied during scANVI training.
- `--anvi_early_stopping_monitor` *(str, default `None`)*: Target metric for scANVI early stopping.
- `--anvi_early_stopping_patience` *(int, default `None`)*: Patience (epochs) before triggering scANVI early stopping.
- `--anvi_early_stopping_min_delta` *(float, default `None`)*: Minimum improvement required for scANVI early stopping.
- `--anvi_early_stopping_warmup_epochs` *(int, default `None`)*: Epochs to skip before considering scANVI early stopping.
- `--anvi_early_stopping_mode` *(str, default `None`)*: Early stopping mode (`min`, `max`, or `auto`) for scANVI.
-- **Note:** When `--select_model scvi_scanvi`, scANVI fine-tunes from the freshly trained scVI weights; both checkpoints are persisted side by side.

### Workflow Controls
- `--select_model` *(`scvi` \| `scanvi` \| `multivi` \| `scvi_scanvi`, default `scvi`)*: Choose which training pipeline(s) to execute. `scvi` trains the RNA-only variational model. `scanvi` trains scANVI directly (semi-supervised). `multivi` trains the joint RNA+ATAC multiVI model. `scvi_scanvi` pretrains scVI and immediately fine-tunes scANVI using MapMyCells labels.
- `--choose_inference` *(`scvi` \| `scanvi` \| `multivi` \| `scvi_scanvi`, default `scvi`)*: Select which trained model(s) drive inference, clustering, and differential expression. `scvi_scanvi` runs both stages sequentially (scVI latent embedding followed by scANVI). If you omit this flag, the CLI aligns the default with `--select_model`.
- `--use_gpu` *(bool or `None`, default `None`)*: Let the pipeline auto-detect GPUs (`True` demands GPU, `False` forces CPU).
- `--seed` *(int, default `4242`)*: Deterministic seed applied across numpy/torch/scvi.

### Clustering & Embedding
- `--neighbors_k` *(int, default `15`)*: K for the KNN graph.
- `--knn_distance` *(cosine \| euclidean, default `cosine`)*: Distance metric used when building the latent-space KNN graph.
- `--leiden_resolution` *(float, default `1.0`)*: Resolution parameter passed to Leiden clustering.
- `--leiden_iterations` *(int, default `2`)*: Maximum number of Leiden refinement iterations.
- `--umap_min_dist` *(float, default `0.3`)*: UMAP minimum distance parameter.
- `--umap_spread` *(float, default `1.0`)*: UMAP spread parameter.
- `--umap_n_components` *(int or `both`, default `2`)*: Dimensionality of the UMAP embedding (`both` exports 2D and 3D projections).
- `--umap_rand` *(int, default `4242`)*: Random state for UMAP and t-SNE.
- `--tsne_perplexity` *(float, default `30.0`)*: t-SNE perplexity.
- `--cluster_metrics` *(bool, default `True`)*: Save clustering hyperparameters to `output/log/`.
- `--embedding_point_size` *(float, default `18.0`)*: Marker area for UMAP and t-SNE scatter plots.
- `--embedding_alpha` *(float, default `1.0`)*: Point transparency for embeddings (`1.0` is opaque).
- `--embedding_labels` *(bool, default `True`)*: Overlay cluster IDs at centroid locations with rounded, color-matched labels on UMAP/t-SNE plots.
- `--plot_font` *(str, default `Helvetica`)*: Font family applied to all generated plots (UMAP/t-SNE, training curves, etc.).

### Differential Expression
- `--de_disable` *(bool, default `False`)*: Skip all differential expression stages and finish after clustering.
- `--de_clust_rest` *(bool, default `True`)*: Run cluster-vs-rest latent DE; set `False` to jump straight to per-cluster comparisons.
- `--de_per_cluster` *(bool, default `True`)*: Run per-cluster contrasts between user-defined sample groups.
- `--de_scran_like` *(bool, default `False`)*: Run scran-inspired pairwise cluster comparisons (all cells in each cluster, no sample filters).
- `--de_scran_workers` *(int, default `1`)*: Thread count for scran-like comparisons; increase to parallelise cluster pairs (Apple Silicon-friendly).
- `--sample_num` *(int, required when `--de_per_cluster True`)*: Number of sample tokens supplied via `--sample_strings`.
- `--sample_strings` *(list[str], required when `--de_per_cluster True`)*: Barcode substrings defining sample groups (count must equal `--sample_num`).
- `--de_latent_mode` *(`change` \| `vanilla` \| `bayes`, default `change`)*: Select the scvi-tools latent DE estimator for cluster-vs-rest and per-cluster comparisons.
- `--de_batch_corr_clust_rest` *(bool, default `False`)*: Apply scvi latent DE batch correction to cluster-vs-rest comparisons.
- `--de_batch_corr_per_clust` *(bool, default `False`)*: Apply scvi latent DE batch correction to per-cluster sample contrasts.
- `--de_batch_corr_scran_like` *(bool, default `False`)*: Apply scvi latent DE batch correction to scran-like cluster-pair comparisons.
- `--de_delta` *(float, default `0.25`)*: Minimum effect size threshold (`delta`) supplied to scvi latent DE (must be non-negative).

### Pipeline Reentry
- `--reenter_scvi` *(path to directory)*: Use an existing scVI checkpoint to skip RNA-only pretraining.
- `--reenter_multi` *(path to directory)*: Use an existing multiVI checkpoint to skip initial training.
- `--reenter_anvi` *(path to directory)*: Use a saved scANVI checkpoint to resume after scANVI training.
- `--reenter_infer` *(path to `.h5ad`)*: Supply a post-inference AnnData to rerun clustering/DE.
- `--reenter_clust` *(path to `.h5ad`)*: Supply a post-clustering AnnData to rerun only differential expression; existing Leiden labels/embeddings are reused without recomputing clustering (unless `--combine_clusters` requests new combinations).
- `--combine_clusters` *(str, default `None`)*: Merge Leiden clusters during DE reentry using the "a,b,c;d,e" syntax (see [Combining Clusters During Reentry](#combining-clusters-during-reentry)).

### Diagnostics
- `--debugging` *(bool, default `False`)*: Export MuData/AnnData summaries and additional logs.
- `--concat_log` *(bool, default `True`)*: Write a single consolidated `pipeline.log`; `False` creates per-stage logs.
- `--fast_run` *(bool, default `False`)*: Restrict to 100 barcodes/features per modality for quick smoke tests.

---

## Design Covariate Strings

Use `--design_covars` to build a design matrix `S` that tags each barcode with categorical covariates. Provide a comma-separated list of covariate specs, each formatted as `Name: 'Level1' 'Level2' ...`. Tokens are matched case-insensitively against barcode prefixes, assigning the first (longest) match; barcodes with no match fall back to `Unassigned`.

```bash
--design_covars "'Condition': 'Control' 'Experiment', 'Replicate': 'Rep1' 'Rep2' 'Rep3'"
```

The example above produces two covariate columns (`Condition`, `Replicate`) and a one-hot design matrix saved to `output/data/<prefix>_design_matrix_S.csv`. The covariate annotations are attached to RNA, ATAC, and MuData objects before training, enabling multiVI and scANVI to adjust for observed technical factors. Optionally supply `--batch_key_def` with one of the defined covariate names (for example `--batch_key_def Replicate`) to use that covariate as the `batch_key`; all remaining covariates are passed as `categorical_covariate_keys`.

### Sample Group Tokens for Per-Cluster DE

`--sample_strings` defines the sample group tokens used by per-cluster differential expression (`--de_per_cluster True`). Each token is matched as a case-sensitive literal substring against barcode IDs; the first matching token in the provided list wins, so order matters for group assignment. Barcodes without a match are labeled `unassigned` and excluded from group comparisons. Provide at least two tokens (for example `--sample_strings "Control" "Experiment"`). The per-cluster DE step compares all pairwise combinations among tokens that match at least one barcode. `--sample_num` is an optional guardrail that must equal the number of provided tokens if set; the pipeline will error if they disagree.

### MapMyCells Cell-Type Covariate

Set `--use_cell_type_covar True` to derive a cell-type `Category` covariate from MapMyCells metadata. By default the pipeline maps each `class_name` suffix through the table below (for example `10 LSX GABA → gaba`, `02 NP-CT-L6b Glut → glut`) and falls back to `other` when a suffix is unknown. Add `--cell_type_covar_unmod True` to keep the lowercase suffixes verbatim instead—every unique suffix becomes its own category, and barcodes without metadata stay unassigned. The categorical assignments are attached to RNA/ATAC observations, saved in `output/data/<prefix>_design_matrix_S.csv` as one-hot `Category_*` columns, and can be selected via `--batch_key_def Category`.

| `mapmy_designation` | `Category` |
| --- | --- |
| `dopa` | `dopa` |
| `dopa-gaba` | `mixed` |
| `gaba` | `gaba` |
| `gaba-chol` | `mixed` |
| `gaba-glut` | `mixed` |
| `glut-chol` | `mixed` |
| `glut-sero` | `mixed` |
| `gly` | `glyc` |
| `gly-gaba` | `mixed` |
| `glyc` | `glyc` |
| `glyc-gaba` | `mixed` |
| `hist` | `hist` |
| `hist-gaba` | `mixed` |
| `sero` | `sero` |
| `chol` | `chol` |
| *(any other value)* | `other` |

---

## Python Modules

| Module | Purpose |
| --- | --- |
| `init.py` | CLI entrypoint that orchestrates the entire pipeline. |
| `load_h5.py` | Validates input H5 files, logging their structure and failing fast on unexpected schemas. |
| `prep_filter_data.py` | Harmonises H5 inputs, concatenates modalities, aligns barcodes, and optionally filters ATAC features. |
| `save_prefiltered_modalities.py` | Writes concatenated RNA/ATAC AnnData objects to `output/object/prefilter/`. |
| `var_feats_atac.py` | Calculates variable ATAC features for optional subsetting. |
| `multivi_wrapper.py` | Trains multiVI, exports training curves (CSV + PDF), and saves checkpoints. |
| `scvi_wrapper.py` | Trains the RNA-only scVI model, exports training curves, and saves checkpoints. |
| `scanvi_wrapper.py` | Trains scANVI using MapMyCells annotations (multiVI weights are untouched) and saves checkpoints. |
| `run_inference.py` | Generates latent representations and scANVI predictions. |
| `clustering_viz.py` | Performs Leiden clustering, computes UMAP/t-SNE embeddings, and exports CSV/PDF artifacts. |
| `latent_de_clust_rest.py` | Runs cluster-vs-rest latent differential expression (exports CSV with gene column). |
| `latent_de_per_clust.py` | Performs latent DE per cluster across user-defined sample groups. |
| `latent_de_scran_like.py` | Executes scran-like pairwise latent DE between every cluster pair and summarizes results. |
| `save_data_object.py` | Persists AnnData/MuData objects at key checkpoints. |
| `fast_run.py` | Utilities that power the `--fast_run` debugging workflow. |
| `stay_active.py` | Wraps the macOS `caffeinate` utility to keep the system awake during long runs (no-op passthrough on other OS). |
| `load_model.py` | Loads saved scVI, multiVI, or scANVI models for reentry scenarios. |
| `load_saved_obj.py` | Loads cached AnnData or MuData objects for reentry. |
| `debugging.py` | Helper routines invoked when `--debugging True` to export dataset summaries. |
| `de_utils.py`, `utils.py`, `plotting.py` | Shared helpers for differential expression, logging, output management, and plotting. |

---

## Reference Scripts

The `module/reference/` directory contains utility scripts used to prepare raw inputs; they are provided for reproducibility but are not executed during the pipeline.

| Script | Description |
| --- | --- |
| `build_atac_h5_from_outs_fragbarcodes.py` | Generates ATAC H5 matrices from Cell Ranger ARC outputs (`.bin`, `.tsv.gz`, and `.tsv`). |
| `correct_atac_gene_names.py` | Normalises ATAC gene annotations prior to pipeline ingestion. |
| `rm_dbl_10xh5_loop_sink_log.R` | Preprocesses RNA counts into 10x-style H5 matrices and removes doublets. |

---

## Maintenance Statement

This repository is no longer maintained. For questions, please contact the email address listed in the accompanying publication.



**This repository includes code derived from: Yosef Lab, Weizmann Institute of Science**
**BSD 3-Clause License (see `pipelines/scvi_tools_cli_studio/module/scvi_tools_drop_in/LICENSE.bsd3-clause`)**
