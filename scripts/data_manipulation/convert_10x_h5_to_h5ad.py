"""
Convert a 10x Genomics HDF5 matrix to H5AD.

Required inputs:
- --input: path to input 10x HDF5 file
- --output: path to output .h5ad file

Outputs:
- H5AD file written to --output

CLI flags:
- --input: input 10x HDF5 file
- --output: output H5AD file
- --feature-type: feature type to retain (default: Gene Expression)
- --compression: H5AD compression algorithm (default: gzip)
- --compression-level: H5AD compression level (default: 6)
"""

import argparse
import os

import anndata as ad
import h5py
import numpy as np
import pandas as pd
from scipy.sparse import csc_matrix


def load_10x_gene_expression(h5_path: str, feature_type: str) -> ad.AnnData:
    with h5py.File(h5_path, "r") as handle:
        matrix = handle["matrix"]
        data = matrix["data"][...]
        indices = matrix["indices"][...]
        indptr = matrix["indptr"][...]
        shape = tuple(matrix["shape"][...])
        expr = csc_matrix((data, indices, indptr), shape=shape)
        features = matrix["features"]
        name_dataset = features["name"] if "name" in features else features["gene_names"]
        if hasattr(name_dataset, "asstr"):
            names = name_dataset.asstr()[...]
        else:
            names = name_dataset[...].astype(str)
        type_dataset = features.get("feature_type", None)
        if type_dataset is None:
            feature_types = np.array([feature_type] * len(names))
        elif hasattr(type_dataset, "asstr"):
            feature_types = type_dataset.asstr()[...]
        else:
            feature_types = type_dataset[...].astype(str)
        feature_rows = expr.shape[0]
        if len(names) < feature_rows or len(feature_types) < feature_rows:
            raise ValueError(
                "Feature metadata shorter than matrix rows: "
                f"names={len(names)}, types={len(feature_types)}, rows={feature_rows}"
            )
        if len(names) != feature_rows:
            names = names[:feature_rows]
        if len(feature_types) != feature_rows:
            feature_types = feature_types[:feature_rows]
        keep = feature_types == feature_type
        if keep.sum() == 0:
            raise ValueError("No matching feature types found after alignment.")
        expr = expr[keep, :].T.tocsr()
        names = names[keep]
        if "barcodes" in matrix:
            barcode_dataset = matrix["barcodes"]
        elif "barcodes" in handle:
            barcode_dataset = handle["barcodes"]
        else:
            raise ValueError("No barcodes found in input file.")
        if hasattr(barcode_dataset, "asstr"):
            barcodes = barcode_dataset.asstr()[...]
        else:
            barcodes = barcode_dataset[...].astype(str)
        var = pd.DataFrame(index=pd.Index(names, name="gene_symbol"))
        obs = pd.DataFrame(index=pd.Index(barcodes, name="barcode"))
    expr.data = expr.data.astype(np.float32)
    adata = ad.AnnData(X=expr, obs=obs, var=var)
    adata.var_names_make_unique()
    for column in adata.obs.select_dtypes(include="object").columns:
        adata.obs[column] = adata.obs[column].astype("category")
    for column in adata.var.select_dtypes(include="object").columns:
        adata.var[column] = adata.var[column].astype("category")
    return adata


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Convert a 10x Genomics HDF5 matrix to H5AD."
    )
    parser.add_argument("--input", required=True, help="Path to input 10x HDF5 file")
    parser.add_argument("--output", required=True, help="Path to output .h5ad file")
    parser.add_argument(
        "--feature-type",
        default="Gene Expression",
        help="Feature type to keep",
    )
    parser.add_argument(
        "--compression",
        default="gzip",
        help="H5AD compression algorithm",
    )
    parser.add_argument(
        "--compression-level",
        type=int,
        default=6,
        help="H5AD compression level",
    )
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    output_dir = os.path.dirname(args.output)
    if output_dir:
        os.makedirs(output_dir, exist_ok=True)
    adata = load_10x_gene_expression(args.input, args.feature_type)
    adata.write_h5ad(
        args.output,
        compression=args.compression,
        compression_opts=args.compression_level,
    )
    print(f"wrote {args.output}\nCells: {adata.n_obs}  Genes: {adata.n_vars}")


if __name__ == "__main__":
    main()
