"""Clustering and visualization utilities."""

from __future__ import annotations

import inspect
import logging
from dataclasses import dataclass
from pathlib import Path
from typing import Iterator, Optional, Sequence, Tuple, Union

import colorsys
import matplotlib.pyplot as plt
from matplotlib.offsetbox import AnnotationBbox, TextArea
import numpy as np
import pandas as pd
import scanpy as sc
from anndata import AnnData
from mpl_toolkits.mplot3d import Axes3D  # noqa: F401  # ensures 3D projection is registered
from scipy import sparse

from utils import OutputPaths, apply_prefix, apply_suffix


def _ordered_cluster_labels(series: pd.Series) -> Tuple[pd.Series, pd.DataFrame, dict[str, str]]:
    """Renumber clusters by descending barcode count and build a mapping table."""
    labels = series.astype(str)
    counts = labels.value_counts().sort_values(ascending=False)
    new_labels = [str(i) for i in range(len(counts))]
    mapping = {orig: new for new, orig in zip(new_labels, counts.index)}
    remapped = labels.map(mapping)
    category = pd.Categorical(remapped, categories=new_labels, ordered=True)

    mapping_df = pd.DataFrame(
        {
            "clust_orig": counts.index,
            "barcode_count": counts.values,
            "clust_new": [mapping[orig] for orig in counts.index],
        }
    )
    mapping_df["clust_new"] = mapping_df["clust_new"].astype(int)
    return pd.Series(category, index=series.index, name=series.name), mapping_df, mapping


def _legend_order(labels: pd.Series) -> list[str]:
    """Generate legend order respecting categorical order and numeric sorting."""
    if pd.api.types.is_categorical_dtype(labels.dtype):
        categories = list(labels.cat.categories)
    else:
        categories = list(pd.Index(labels.unique()))
    try:
        return [str(cat) for cat in sorted(categories, key=lambda c: int(str(c)))]
    except ValueError:
        return [str(cat) for cat in sorted(categories)]


def _seurat_palette() -> list[str]:
    """Return a Seurat-inspired desaturated palette (no greys/browns)."""

    return [
        "#F8766D",  # coral
        "#A3A500",  # olive yellow
        "#00BF7D",  # teal green
        "#00B0F6",  # sky blue
        "#E76BF3",  # soft magenta
        "#FF9F4A",  # warm peach
        "#7CAE00",  # lime
        "#C77CFF",  # lavender
        "#F1E45B",  # lemon
        "#1F78B4",  # deep azure
        "#8DD3C7",  # seafoam
        "#FB8072",  # salmon
        "#80B1D3",  # steel blue
        "#FDB462",  # goldenrod
        "#B3DE69",  # apple green
        "#FCCDE5",  # rose pink
        "#BC80BD",  # plum
        "#CCEBC5",  # mint
        "#FFED6F",  # pastel yellow
        "#6A3D9A",  # violet
        "#4DAF4A",  # fresh green
        "#F781BF",  # fuchsia
        "#A6CEE3",  # powder blue
        "#CAB2D6",  # lilac
        "#FD8D3C",  # orange
        "#7FC97F",  # soft green
        "#BEAED4",  # lavender grey
        "#FDC086",  # apricot
        "#FFFF99",  # pale yellow
        "#386CB0",  # royal blue
    ]


def _iter_palette(n: int) -> Iterator[str]:
    """Generate a palette of at least `n` visually distinct colors."""

    base = _seurat_palette()
    total = max(n, len(base))

    # Use the base palette first (covers up to 30 colors nicely).
    for idx, color in enumerate(base):
        if idx >= n:
            return
        yield color

    if n <= len(base):
        return

    # Add additional hues using golden-ratio spacing for variety.
    golden_ratio_conjugate = 0.61803398875
    hue = 0.15
    saturation_cycle = [0.58, 0.52, 0.64]
    lightness_cycle = [0.62, 0.56, 0.68]
    extra = n - len(base)
    for idx in range(extra):
        hue = (hue + golden_ratio_conjugate) % 1.0
        s = saturation_cycle[idx % len(saturation_cycle)]
        l = lightness_cycle[idx % len(lightness_cycle)]
        r, g, b = colorsys.hls_to_rgb(hue, l, s)
        yield "#{:02X}{:02X}{:02X}".format(int(r * 255), int(g * 255), int(b * 255))


def _prepare_color_metadata(labels: pd.Series) -> Tuple[pd.Series, list[str], dict[str, str]]:
    """Return categorical labels, legend order, and hex color map for clusters."""

    if not pd.api.types.is_categorical_dtype(labels.dtype):
        categorical = pd.Categorical(labels.astype(str), ordered=True)
        labels = pd.Series(categorical, index=labels.index, name=labels.name)
    else:
        labels = labels.copy()
    legend_labels = _legend_order(labels)
    palette = list(_iter_palette(len(legend_labels)))
    color_map = {label: palette[idx % len(palette)] for idx, label in enumerate(legend_labels)}
    return labels, legend_labels, color_map


@dataclass
class ClusteringResult:
    adata: AnnData
    cluster_csv: Path
    neighbor_csv: Path
    umap_pdf: Path
    tsne_pdf: Path
    cluster_map_csv: Path
    color_csv: Path
    umap_pdf_3d: Optional[Path] = None


def export_cluster_outputs(
    adata: AnnData,
    outputs: OutputPaths,
    logger: logging.Logger,
    prefix: Optional[str],
    leiden_key: str = "leiden",
    suffix: Optional[str] = None,
    embedding_point_size: float = 18.0,
    embedding_alpha: float = 1.0,
    embedding_labels: bool = True,
    plot_font: str = "Helvetica",
    export_neighbor_graph: bool = True,
    umap_n_components: Optional[Union[int, str]] = None,
) -> ClusteringResult:
    outputs.ensure()
    if leiden_key not in adata.obs:
        raise ValueError(f"Cluster key '{leiden_key}' not present in AnnData observations.")

    reordered, mapping_df, mapping = _ordered_cluster_labels(adata.obs[leiden_key])
    adata.obs[leiden_key] = reordered
    logger.info(
        "Renumbered clusters by size: %s",
        ", ".join(f"{mapping[old]}:{old}" for old in sorted(mapping, key=mapping.get)),
    )
    adata.uns[f"{leiden_key}_mapping"] = mapping
    adata.uns[f"{leiden_key}_order"] = sorted(mapping, key=mapping.get)

    mapping_name = apply_suffix(apply_prefix("cluster_reindex", prefix), suffix)
    mapping_csv = outputs.cluster_data / f"{mapping_name}.csv"
    mapping_df = mapping_df.sort_values("clust_new").reset_index(drop=True)
    mapping_df.to_csv(mapping_csv, index=False)
    logger.info("Saved cluster renumbering map to %s", mapping_csv)

    neighbor_name = apply_suffix(apply_prefix("neighbor_graph", prefix), suffix)
    neighbor_csv = outputs.cluster_data / f"{neighbor_name}.csv"
    if export_neighbor_graph:
        _export_neighbor_graph(adata, neighbor_csv)
        logger.info("Saved neighbor graph to %s", neighbor_csv)
    else:
        logger.info("Skipping neighbor graph export for %s", neighbor_csv)

    clusters, legend_labels, color_map = _prepare_color_metadata(adata.obs[leiden_key])

    color_df = pd.DataFrame(
        {
            "barcode": adata.obs_names,
            "hex_color": clusters.astype(str).map(color_map),
        }
    )
    color_name = apply_suffix(apply_prefix("cluster_hex_colors", prefix), suffix)
    color_csv = outputs.cluster_data / f"{color_name}.csv"
    color_df.to_csv(color_csv, index=False)
    logger.info("Saved cluster hex colors to %s", color_csv)

    embeddings: list[pd.DataFrame] = []
    if "X_umap" in adata.obsm:
        umap = adata.obsm["X_umap"]
        current_components = umap.shape[1]
        payload = {
            "barcode": adata.obs_names,
            "cluster": clusters.astype(str),
            "embedding": "umap",
            "dim1": umap[:, 0],
            "dim2": umap[:, 1] if current_components > 1 else 0.0,
        }
        if current_components > 2:
            payload["dim3"] = umap[:, 2]
        embeddings.append(pd.DataFrame(payload))
    if "X_umap_3d" in adata.obsm:
        umap3d = adata.obsm["X_umap_3d"]
        comps3d = umap3d.shape[1]
        payload3d = {
            "barcode": adata.obs_names,
            "cluster": clusters.astype(str),
            "embedding": "umap_3d",
            "dim1": umap3d[:, 0],
            "dim2": umap3d[:, 1] if comps3d > 1 else 0.0,
            "dim3": umap3d[:, 2] if comps3d > 2 else 0.0,
        }
        embeddings.append(pd.DataFrame(payload3d))
    if "X_tsne" in adata.obsm:
        tsne = adata.obsm["X_tsne"]
        embeddings.append(
            pd.DataFrame(
                {
                    "barcode": adata.obs_names,
                    "cluster": clusters.astype(str),
                    "embedding": "tsne",
                    "dim1": tsne[:, 0],
                    "dim2": tsne[:, 1] if tsne.shape[1] > 1 else 0.0,
                }
            )
        )

    if not embeddings:
        raise RuntimeError("No embeddings computed to export.")

    cluster_df = pd.concat(embeddings, ignore_index=True)
    cluster_name = apply_suffix(apply_prefix("cluster_embeddings", prefix), suffix)
    cluster_csv = outputs.cluster_data / f"{cluster_name}.csv"
    cluster_df.to_csv(cluster_csv, index=False)
    logger.info("Saved cluster embeddings to %s", cluster_csv)

    umap_base = outputs.cluster_viz / apply_suffix(apply_prefix("umap_clusters", prefix), suffix)
    tsne_base = outputs.cluster_viz / apply_suffix(apply_prefix("tsne_clusters", prefix), suffix)

    component_mode = umap_n_components
    both_requested = isinstance(component_mode, str) and component_mode == "both"
    primary_target = component_mode if isinstance(component_mode, int) else None

    umap_pdf = Path(umap_base).with_suffix(".pdf")
    umap_pdf_3d: Optional[Path] = None

    if "X_umap" in adata.obsm:
        umap_coords = adata.obsm["X_umap"]
        current_components = umap_coords.shape[1]
        effective_target = primary_target if primary_target is not None else current_components
        use_three_dim = (not both_requested) and effective_target == 3 and current_components >= 3
        if use_three_dim:
            umap_pdf = _scatter_plot_3d(
                umap_coords[:, :3],
                clusters,
                "UMAP Clusters",
                Path(umap_base),
                ("UMAP1", "UMAP2", "UMAP3"),
                point_size=embedding_point_size,
                point_alpha=embedding_alpha,
                legend_labels=legend_labels,
                color_map=color_map,
                embedding_labels=embedding_labels,
                plot_font=plot_font,
            )
        else:
            umap_pdf = _scatter_plot(
                umap_coords[:, :2],
                clusters,
                "UMAP Clusters",
                Path(umap_base),
                "UMAP1",
                "UMAP2",
                point_size=embedding_point_size,
                point_alpha=embedding_alpha,
                legend_labels=legend_labels,
                color_map=color_map,
                embedding_labels=embedding_labels,
                plot_font=plot_font,
            )
    else:
        umap_pdf = Path(umap_base).with_suffix(".pdf")

    if "X_umap_3d" in adata.obsm:
        umap_coords_3d = adata.obsm["X_umap_3d"]
        if umap_coords_3d.shape[1] >= 3:
            umap_pdf_3d = _scatter_plot_3d(
                umap_coords_3d[:, :3],
                clusters,
                "UMAP Clusters (3D)",
                Path(f"{umap_base}_3d"),
                ("UMAP1", "UMAP2", "UMAP3"),
                point_size=embedding_point_size,
                point_alpha=embedding_alpha,
                legend_labels=legend_labels,
                color_map=color_map,
                embedding_labels=embedding_labels,
                plot_font=plot_font,
            )
        else:
            logger.warning(
                "Stored X_umap_3d embedding has %d dimensions; skipping 3D plot export.",
                umap_coords_3d.shape[1],
            )

    if "X_tsne" in adata.obsm:
        tsne_coords = adata.obsm["X_tsne"]
        tsne_pdf = _scatter_plot(
            tsne_coords[:, :2],
            clusters,
            "tSNE Clusters",
            Path(tsne_base),
            "tSNE1",
            "tSNE2",
            point_size=embedding_point_size,
            point_alpha=embedding_alpha,
            legend_labels=legend_labels,
            color_map=color_map,
            embedding_labels=embedding_labels,
            plot_font=plot_font,
        )
    else:
        tsne_pdf = Path(tsne_base).with_suffix(".pdf")

    return ClusteringResult(
        adata=adata,
        cluster_csv=cluster_csv,
        neighbor_csv=neighbor_csv,
        umap_pdf=umap_pdf,
        tsne_pdf=tsne_pdf,
        cluster_map_csv=mapping_csv,
        color_csv=color_csv,
        umap_pdf_3d=umap_pdf_3d,
    )


def _export_neighbor_graph(adata: AnnData, path: Path) -> Path:
    graph = adata.obsp.get("connectivities")
    if graph is None:
        raise ValueError("Neighbor graph 'connectivities' not found; run scanpy.pp.neighbors first.")
    if not sparse.isspmatrix(graph):
        raise TypeError("Neighbor graph must be a sparse matrix.")
    coo = graph.tocoo()
    mask = coo.row <= coo.col
    df = pd.DataFrame(
        {
            "source": adata.obs_names.to_numpy()[coo.row[mask]],
            "target": adata.obs_names.to_numpy()[coo.col[mask]],
            "weight": coo.data[mask],
        }
    )
    df.to_csv(path, index=False)
    return path


def _scatter_plot(
    coords: np.ndarray,
    labels: pd.Series,
    title: str,
    output_path: Path,
    xlabel: str,
    ylabel: str,
    point_size: float = 18.0,
    point_alpha: float = 1.0,
    *,
    legend_labels: Sequence[str],
    color_map: dict[str, str],
    embedding_labels: bool = True,
    plot_font: str = "Helvetica",
) -> Path:
    if point_size <= 0:
        raise ValueError(f"Point size must be positive; received {point_size}.")
    if not 0.0 <= point_alpha <= 1.0:
        raise ValueError(f"Point alpha must be between 0 and 1; received {point_alpha}.")
    if not pd.api.types.is_categorical_dtype(labels.dtype):
        categorical = pd.Categorical(labels.astype(str), ordered=True)
        labels = pd.Series(categorical, index=labels.index, name=labels.name)
    else:
        labels = labels.copy()

    fig, ax = plt.subplots(figsize=(7, 7))
    fig.subplots_adjust(right=0.78)
    for label in legend_labels:
        mask = labels.astype(str) == label
        if not np.any(mask):
            continue
        ax.scatter(
            coords[mask, 0],
            coords[mask, 1],
            s=point_size,
            alpha=point_alpha,
            label=label,
            color=color_map[label],
            edgecolors="none",
        )

    ax.set_title(title, pad=14)
    ax.set_xlabel(xlabel)
    ax.set_ylabel(ylabel)
    ax.set_aspect("equal", adjustable="box")
    ax.grid(True, linestyle="--", alpha=0.3)

    legend = ax.legend(
        title="Cluster",
        loc="center left",
        bbox_to_anchor=(1.02, 0.5),
        borderaxespad=0.0,
        frameon=False,
        markerscale=1.2,
    )
    for text in legend.get_texts():
        text.set_fontsize(9)
    legend.get_title().set_fontsize(10)

    if embedding_labels:
        label_series = labels.astype(str)
        for label in legend_labels:
            mask = label_series == label
            if not np.any(mask):
                continue
            if isinstance(mask, pd.Series):
                mask_array = mask.to_numpy(dtype=bool, na_value=False)
            else:
                mask_array = np.asarray(mask, dtype=bool)
            if mask_array.ndim != 1:
                mask_array = mask_array.reshape(-1)
            if mask_array.size != coords.shape[0]:
                continue
            center_x = float(np.median(coords[mask_array, 0]))
            center_y = float(np.median(coords[mask_array, 1]))
            ax.text(
                center_x,
                center_y,
                label,
                fontsize=4,
                fontfamily=plot_font,
                fontweight="bold",
                ha="center",
                va="center",
                color="black",
                bbox={
                    "boxstyle": "round,pad=0.3",
                    "fc": color_map[label],
                    "edgecolor": "black",
                    "linewidth": 0.5,
                },
                zorder=5,
            )

    output_path = output_path.with_suffix(".pdf")
    fig.savefig(output_path, bbox_inches="tight", dpi=300)
    plt.close(fig)
    return output_path


def _scatter_plot_3d(
    coords: np.ndarray,
    labels: pd.Series,
    title: str,
    output_path: Path,
    axis_labels: Sequence[str],
    point_size: float = 18.0,
    point_alpha: float = 1.0,
    *,
    legend_labels: Sequence[str],
    color_map: dict[str, str],
    embedding_labels: bool = True,
    plot_font: str = "Helvetica",
) -> Path:
    if coords.shape[1] < 3:
        raise ValueError("3D scatter requires at least three coordinate dimensions.")
    if point_size <= 0:
        raise ValueError(f"Point size must be positive; received {point_size}.")
    if not 0.0 <= point_alpha <= 1.0:
        raise ValueError(f"Point alpha must be between 0 and 1; received {point_alpha}.")
    if not pd.api.types.is_categorical_dtype(labels.dtype):
        categorical = pd.Categorical(labels.astype(str), ordered=True)
        labels = pd.Series(categorical, index=labels.index, name=labels.name)
    else:
        labels = labels.copy()

    fig = plt.figure(figsize=(7, 7))
    ax = fig.add_subplot(111, projection="3d")
    for label in legend_labels:
        mask = labels.astype(str) == label
        if not np.any(mask):
            continue
        ax.scatter(
            coords[mask, 0],
            coords[mask, 1],
            coords[mask, 2],
            s=point_size,
            alpha=point_alpha,
            label=label,
            color=color_map[label],
            edgecolors="none",
        )

    ax.set_title(title, pad=14)
    ax.set_xlabel(axis_labels[0])
    ax.set_ylabel(axis_labels[1])
    ax.set_zlabel(axis_labels[2])

    legend = ax.legend(
        title="Cluster",
        loc="center left",
        bbox_to_anchor=(1.02, 0.5),
        borderaxespad=0.0,
        frameon=False,
        markerscale=1.2,
    )
    for text in legend.get_texts():
        text.set_fontsize(9)
    legend.get_title().set_fontsize(10)

    if embedding_labels:
        label_series = labels.astype(str)
        for label in legend_labels:
            mask = label_series == label
            if not np.any(mask):
                continue
            if isinstance(mask, pd.Series):
                mask_array = mask.to_numpy(dtype=bool, na_value=False)
            else:
                mask_array = np.asarray(mask, dtype=bool)
            if mask_array.ndim != 1:
                mask_array = mask_array.reshape(-1)
            if mask_array.size != coords.shape[0]:
                continue
            center_x = float(np.median(coords[mask_array, 0]))
            center_y = float(np.median(coords[mask_array, 1]))
            center_z = float(np.median(coords[mask_array, 2]))
            ax.text(
                center_x,
                center_y,
                center_z,
                label,
                fontsize=4,
                fontfamily=plot_font,
                fontweight="bold",
                ha="center",
                va="center",
                color="black",
                bbox={
                    "boxstyle": "round,pad=0.3",
                    "fc": color_map[label],
                    "edgecolor": "black",
                    "linewidth": 0.5,
                },
                zorder=5,
            )

    output_path = output_path.with_suffix(".pdf")
    fig.savefig(output_path, bbox_inches="tight", dpi=300)
    plt.close(fig)
    return output_path


def perform_clustering_and_visualization(
    adata: AnnData,
    outputs: OutputPaths,
    logger: logging.Logger,
    latent_key: str,
    neighbors_k: int,
    neighbors_metric: str,
    umap_min_dist: float,
    umap_spread: float,
    umap_n_components: Union[int, str],
    umap_random_state: int,
    tsne_perplexity: float,
    cluster_metrics: bool,
    prefix: Optional[str] = None,
    leiden_resolution: float = 1.0,
    leiden_iterations: int = 2,
    leiden_seed: Optional[int] = None,
    leiden_key: str = "leiden",
    embedding_point_size: float = 18.0,
    embedding_alpha: float = 1.0,
    embedding_labels: bool = True,
    plot_font: str = "Helvetica",
) -> ClusteringResult:
    outputs.ensure()
    logger.info(
        "Running neighbors with k=%d, metric=%s using latent key '%s'.",
        neighbors_k,
        neighbors_metric,
        latent_key,
    )
    sc.pp.neighbors(
        adata,
        use_rep=latent_key,
        n_neighbors=neighbors_k,
        metric=neighbors_metric,
    )

    if isinstance(umap_n_components, str):
        both_requested = umap_n_components == "both"
        if not both_requested:
            raise ValueError(
                f"Unsupported UMAP component option '{umap_n_components}'. Expected a positive integer or 'both'."
            )
    else:
        both_requested = False
    requested_components = (2, 3) if both_requested else (umap_n_components,)
    component_summary = "both" if both_requested else str(requested_components[0])

    if cluster_metrics:
        metrics_path = outputs.log / f"{apply_prefix('clustering_parameters', prefix)}.txt"
        metrics_path.write_text(
            "\n".join(
                [
                    f"neighbors_k={neighbors_k}",
                    f"neighbors_metric={neighbors_metric}",
                    f"umap_min_dist={umap_min_dist}",
                    f"umap_spread={umap_spread}",
                    f"umap_n_components={component_summary}",
                    f"umap_random_state={umap_random_state}",
                    f"tsne_perplexity={tsne_perplexity}",
                    f"leiden_resolution={leiden_resolution}",
                    f"leiden_iterations={leiden_iterations}",
                    f"leiden_seed={leiden_seed}",
                    f"embedding_point_size={embedding_point_size}",
                    f"embedding_alpha={embedding_alpha}",
                    f"embedding_labels={embedding_labels}",
                    f"plot_font={plot_font}",
                ]
            )
        )
        logger.info("Wrote clustering parameters to %s", metrics_path)

    logger.info("Computing Leiden clustering.")
    leiden_params = inspect.signature(sc.tl.leiden).parameters
    leiden_kwargs = {
        "adata": adata,
        "key_added": leiden_key,
        "resolution": leiden_resolution,
    }
    if "n_iterations" in leiden_params:
        leiden_kwargs["n_iterations"] = leiden_iterations
    else:
        logger.info("scanpy.tl.leiden does not accept 'n_iterations'; using library default iterations.")
    if "random_state" in leiden_params:
        leiden_kwargs["random_state"] = leiden_seed
    if "flavor" in leiden_params:
        # Explicitly request the current backend to avoid future default changes clobbering results.
        leiden_kwargs["flavor"] = "leidenalg"
    if "directed" in leiden_params:
        # Maintain the existing directed-graph behaviour even if future defaults flip.
        leiden_kwargs["directed"] = True
    sc.tl.leiden(**leiden_kwargs)

    if both_requested:
        logger.info("Computing UMAP embeddings for 2D and 3D representations.")
    else:
        logger.info("Computing UMAP embedding with %s components.", component_summary)

    umap_params = inspect.signature(sc.tl.umap).parameters
    base_umap_kwargs = {
        "adata": adata,
        "min_dist": umap_min_dist,
        "spread": umap_spread,
        "random_state": umap_random_state,
    }
    if "init" in umap_params:
        base_umap_kwargs["init"] = "spectral"

    adata.obsm.pop("X_umap_2d", None)
    adata.obsm.pop("X_umap_3d", None)

    stored_umaps: dict[int, np.ndarray] = {}
    for components in requested_components:
        logger.info("Running UMAP with %d components.", components)
        umap_kwargs = dict(base_umap_kwargs)
        umap_kwargs["n_components"] = components
        sc.tl.umap(**umap_kwargs)
        coords = adata.obsm["X_umap"].copy()
        stored_umaps[components] = coords
        if components == 2:
            adata.obsm["X_umap_2d"] = coords
        elif components == 3:
            adata.obsm["X_umap_3d"] = coords
        else:
            adata.obsm[f"X_umap_{components}d"] = coords

    if both_requested:
        two_dim = stored_umaps.get(2)
        if two_dim is None:
            logger.warning(
                "Requested both 2D and 3D UMAP embeddings but 2D coordinates were unavailable; retaining the most recent embedding."
            )
        else:
            adata.obsm["X_umap"] = two_dim

    logger.info("Computing tSNE embedding.")
    if latent_key in adata.obsm:
        tsne_matrix = adata.obsm[latent_key]
    else:
        logger.warning(
            "Latent key '%s' not found in adata.obsm; using adata.X for tSNE input.",
            latent_key,
        )
        tsne_matrix = adata.X
    if sparse.issparse(tsne_matrix):
        tsne_array = tsne_matrix.toarray()
    else:
        tsne_array = np.asarray(tsne_matrix)
    tsne_array = np.asarray(tsne_array, dtype=np.float32)
    tsne_clean = np.nan_to_num(tsne_array, copy=True, nan=0.0, posinf=0.0, neginf=0.0)
    if not np.all(np.isfinite(tsne_array)):
        logger.warning(
            "Non-finite values detected in tSNE input; replaced NaN/Inf with zero before running tSNE."
        )
    tsne_rep_key = "__tsne_input"
    if tsne_rep_key in adata.obsm:
        logger.warning("Temporary tSNE key '%s' already exists; overwriting for current run.", tsne_rep_key)
    adata.obsm[tsne_rep_key] = tsne_clean
    try:
        tsne_use_rep = tsne_rep_key
        sc.tl.tsne(
            adata,
            use_rep=tsne_use_rep,
            random_state=umap_random_state,
            perplexity=tsne_perplexity,
            n_pcs=None,
        )
    finally:
        del adata.obsm[tsne_rep_key]

    return export_cluster_outputs(
        adata=adata,
        outputs=outputs,
        logger=logger,
        prefix=prefix,
        leiden_key=leiden_key,
        suffix=None,
        embedding_point_size=embedding_point_size,
        embedding_alpha=embedding_alpha,
        embedding_labels=embedding_labels,
        plot_font=plot_font,
        umap_n_components=umap_n_components,
    )


__all__ = ["ClusteringResult", "export_cluster_outputs", "perform_clustering_and_visualization"]
