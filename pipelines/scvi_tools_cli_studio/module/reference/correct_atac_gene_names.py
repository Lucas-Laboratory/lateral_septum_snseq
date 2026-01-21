# correct_atac_gene_names.py

import argparse
import sys
import numpy as np
import pandas as pd
import h5py
import os
import re
import traceback
from typing import Dict, Tuple

def peak_key_from_parts(chrom: str, start: int, end: int) -> str:
    return f"{chrom}:{int(start)}-{int(end)}"

def build_mapping(tsv_path: str) -> Dict[str, Tuple[str, str, str]]:
    df = pd.read_csv(tsv_path, sep="\t", dtype={"chrom": str, "gene": str, "peak_type": str})
    for col in ("start", "end", "distance"):
        if col in df.columns:
            df[col] = pd.to_numeric(df[col], errors="coerce")
    if not {"chrom", "start", "end", "gene", "distance", "peak_type"}.issubset(df.columns):
        missing = {"chrom", "start", "end", "gene", "distance", "peak_type"} - set(df.columns)
        raise ValueError(f"TSV missing required columns: {sorted(missing)}")

    df["peak_key"] = [peak_key_from_parts(c, s, e) for c, s, e in zip(df["chrom"], df["start"], df["end"])]
    mapping: Dict[str, Tuple[str, str, str]] = {}
    for pk, g in df.groupby("peak_key"):
        g = g.copy()
        g["gene"] = g["gene"].fillna("")
        g["distance"] = pd.to_numeric(g["distance"], errors="coerce")
        zero = g[(g["distance"] == 0) & (g["gene"] != "")]
        if len(zero) > 0:
            row = zero.iloc[0]
        else:
            g["absd"] = g["distance"].abs()
            g_sorted = g.sort_values(["absd"]).copy()
            non_empty = g_sorted[g_sorted["gene"] != ""]
            row = non_empty.iloc[0] if len(non_empty) > 0 else g_sorted.iloc[0]
        gene_name = str(row["gene"]) if pd.notna(row["gene"]) else ""
        gene_distance_str = "" if pd.isna(row["distance"]) else str(int(row["distance"]))
        peak_type = str(row["peak_type"]) if pd.notna(row["peak_type"]) else ""
        mapping[pk] = (gene_name, gene_distance_str, peak_type)
    return mapping

def decode_bytes(a):
    if isinstance(a, np.ndarray) and a.dtype.kind == "S":
        return np.array([x.decode("utf-8") for x in a], dtype=object)
    return a

def encode_bytes_str_list(lst):
    return np.array([s.encode("utf-8") for s in lst], dtype="S")

COORD_RE = re.compile(r"^chr[0-9XYM]+:[0-9]+-[0-9]+$")

def _as_str_1d(x):
    x = decode_bytes(np.asarray(x))
    if getattr(x, "ndim", 1) != 1:
        x = np.ravel(x)
    return x.astype(str)

def _score_coord_like(arr, sample=200):
    n = min(len(arr), sample)
    if n == 0:
        return 0.0
    hits = sum(1 for v in arr[:n] if COORD_RE.match(v) is not None)
    return hits / n

def read_feature_keys(h5_in: h5py.File) -> np.ndarray:
    gf = h5_in["matrix/features"]
    have_name = "name" in gf
    have_id = "id" in gf
    if not (have_name or have_id):
        raise ValueError("H5 missing both features/name and features/id")
    cand = []
    if have_name:
        name_arr = _as_str_1d(gf["name"])
        cand.append(("name", name_arr, _score_coord_like(name_arr)))
    if have_id:
        id_arr = _as_str_1d(gf["id"])
        cand.append(("id", id_arr, _score_coord_like(id_arr)))
    cand.sort(key=lambda t: t[2], reverse=True)
    chosen, arr, score = cand[0]
    if score == 0.0:
        print(f"WARNING: neither features/name nor features/id look like 'chr:start-end'. Using '{chosen}'.", file=sys.stderr)
    else:
        print(f"INFO: using features/{chosen} as peak keys (coord-like score={score:.2f}).", file=sys.stderr)
    return arr

def copy_matrix(src: h5py.File, dst: h5py.File):
    g_src = src["matrix"]
    g_dst = dst.create_group("matrix")
    for dset in ("data", "indices", "indptr", "shape", "barcodes"):
        g_dst.create_dataset(dset, data=np.asarray(g_src[dset]))

    gf_src = g_src["features"]
    gf_dst = g_dst.create_group("features")
    for dset in ("id", "name", "feature_type", "genome"):
        if dset in gf_src:
            gf_dst.create_dataset(dset, data=np.asarray(gf_src[dset]))
    for key in gf_src.keys():
        if key in {"gene_name", "gene_distance", "peak_type", "id", "name", "feature_type", "genome"}:
            continue
        obj = gf_src[key]
        if isinstance(obj, h5py.Dataset):
            gf_dst.create_dataset(key, data=np.asarray(obj))

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--tsv", required=True)
    ap.add_argument("--h5", required=True)
    ap.add_argument("--out", required=True)
    args = ap.parse_args()

    print("correct_atac_gene_names.py starting", file=sys.stderr)
    print(f"Python: {sys.version.split()[0]}  PID: {os.getpid()}", file=sys.stderr)
    if not os.path.exists(args.tsv):
        print(f"ERROR: TSV not found: {args.tsv}", file=sys.stderr)
        sys.exit(2)
    if not os.path.exists(args.h5):
        print(f"ERROR: H5 not found: {args.h5}", file=sys.stderr)
        sys.exit(2)

    try:
        print("Reading TSV…", file=sys.stderr)
        mapping = build_mapping(args.tsv)
        print(f"TSV peaks mapped: {len(mapping):,}", file=sys.stderr)

        with h5py.File(args.h5, "r") as f_in:
            print("Scanning H5 feature keys…", file=sys.stderr)
            feat_keys = read_feature_keys(f_in)
            n_feat = feat_keys.shape[0]
            print(f"H5 features: {n_feat:,}", file=sys.stderr)
            if n_feat == 0:
                print("ERROR: H5 has zero features", file=sys.stderr)
                sys.exit(3)

            missing = [pk for pk in feat_keys if pk not in mapping]
            if missing:
                print(f"ERROR: {len(missing):,} H5 peaks absent from TSV mapping. First 10 examples:", file=sys.stderr)
                for ex in missing[:10]:
                    print(f"  {ex}", file=sys.stderr)
                sys.exit(1)

            print("Building aligned annotations…", file=sys.stderr)
            gene_names = []
            gene_dists = []
            peak_types = []
            for pk in feat_keys:
                gname, gdist, ptype = mapping[pk]
                gene_names.append(gname if gname is not None else "")
                gene_dists.append(gdist if gdist is not None else "")
                peak_types.append(ptype if ptype is not None else "")

            gene_names_b = encode_bytes_str_list(gene_names)
            gene_dists_b = encode_bytes_str_list(gene_dists)
            peak_types_b = encode_bytes_str_list(peak_types)

            print("Writing output H5…", file=sys.stderr)
            with h5py.File(args.out, "w") as f_out:
                copy_matrix(f_in, f_out)
                gf_out = f_out["matrix/features"]
                for key in ("gene_name", "gene_distance", "peak_type"):
                    if key in gf_out:
                        del gf_out[key]
                gf_out.create_dataset("gene_name", data=gene_names_b)
                gf_out.create_dataset("gene_distance", data=gene_dists_b)
                gf_out.create_dataset("peak_type", data=peak_types_b)

        print("Wrote:", args.out)
        print("Features:", len(gene_names))
        for i in range(min(5, len(gene_names))):
            print(f"{feat_keys[i]} -> gene={gene_names[i]} dist={gene_dists[i]} type={peak_types[i]}")
    except Exception:
        print("\nFATAL: unhandled exception:\n" + traceback.format_exc(), file=sys.stderr)
        sys.exit(99)

if __name__ == "__main__":
    main()