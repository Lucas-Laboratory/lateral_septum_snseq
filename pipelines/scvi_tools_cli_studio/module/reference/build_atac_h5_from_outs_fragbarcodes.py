#!/usr/bin/env python3
# build_atac_h5_from_outs_fragbarcodes.py
# Example:
#   python build_atac_h5_from_outs_fragbarcodes.py --outs_dir /path/to/outs --output atac_matrix.h5 --genome mm10

import os, gzip, argparse
import numpy as np, pandas as pd, h5py
from scipy import sparse
import pyranges as pr

def load_frag_barcodes(frag_path: str, barcode_prefix: str = "", max_rows: int | None = None, debug: bool = False, outs_dir: str | None = None, mp: dict | None = None) -> np.ndarray:
    """Extract unique barcodes from column 4 of atac_fragments.tsv.gz by streaming.
    Falls back to singlecell.csv if fragment scan yields zero.
    """
    uniq = set()
    total = 0
    import gzip as _gzip
    open_fn = _gzip.open if frag_path.endswith(".gz") else open
    with open_fn(frag_path, "rt") as fh:
        for i, line in enumerate(fh):
            if max_rows is not None and i >= max_rows:
                break
            if not line or line[0] == '#':
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 4:
                continue
            bc = parts[3]
            if mp is not None:
                bc = mp.get(bc, None)
                if bc is None:
                    continue
            if bc:
                uniq.add(bc)
            total += 1
            # light early stop if enormous file and not limiting
            if max_rows is None and i % 5_000_000 == 0 and i > 0 and debug:
                print(f"[DEBUG] scanned {i:,} lines, current unique barcodes: {len(uniq):,}")
    if debug:
        print(f"[DEBUG] fragments scanned lines: {total:,}, unique barcodes found: {len(uniq):,}")
    # Fallback to singlecell.csv if none found
    if len(uniq) == 0 and outs_dir is not None:
        sc_csv = os.path.join(outs_dir, "singlecell.csv")
        if os.path.exists(sc_csv):
            try:
                df_sc = pd.read_csv(sc_csv)
                for col in ["barcode", "barcodes", "Barcode"]:
                    if col in df_sc.columns:
                        vals = df_sc[col].dropna().astype(str).unique().tolist()
                        uniq.update(vals)
                        if debug:
                            print(f"[DEBUG] fallback barcodes from singlecell.csv: {len(vals):,}")
                        break
            except Exception as e:
                if debug:
                    print(f"[DEBUG] failed to read singlecell.csv: {e}")
    # Optional limit for testing
    if max_rows is not None:
        # max_rows here is used as scan limit; --limit_barcodes controls trimming
        pass
    bcs = sorted(uniq)
    # allow user to trim to first N for testing
    # (we pass limit via --limit_barcodes in main, not here)
    if barcode_prefix:
        bcs = [f"{barcode_prefix}_{bc}" for bc in bcs]
    arr = np.array(bcs, dtype="S")
    if debug and len(arr) > 0:
        print(f"[DEBUG] first 5 barcodes (prefixed): {[x.decode() for x in arr[:5]]}")
    return arr


def load_peaks_bed(bed_path: str):
    # Read BED, ignore comment/header lines starting with '#', and coerce coords to integers
    df = pd.read_csv(
        bed_path,
        sep="\t",
        header=None,
        usecols=[0, 1, 2],
        names=["chr", "start", "end"],
        comment="#",           # skip cellranger-arc metadata lines
        dtype={0: str, 1: object, 2: object},
        engine="python",
    )
    # Drop rows with non-numeric start/end, then cast to int
    df["start"] = pd.to_numeric(df["start"], errors="coerce")
    df["end"]   = pd.to_numeric(df["end"],   errors="coerce")
    df = df.dropna(subset=["chr", "start", "end"]).copy()
    # Remove any residual 'track' header lines accidentally parsed
    df = df[~df["chr"].astype(str).str.startswith("track", na=False)]
    # Ensure start < end and integer type
    df = df[df["end"] > df["start"]].copy()
    df["start"] = df["start"].astype(int)
    df["end"]   = df["end"].astype(int)
    # Deduplicate peaks
    df = df.drop_duplicates(subset=["chr", "start", "end"]).reset_index(drop=True)

    names = [f"{r.chr}:{r.start}-{r.end}" for r in df.itertuples(index=False)]
    ids   = [f"peak_{i:07d}" for i in range(len(df))]
    return df, np.array(ids, dtype="S"), np.array(names, dtype="S")

def build_csc_counts(frag_path: str, barcodes_bytes: np.ndarray, peaks_df: pd.DataFrame, barcode_prefix: str = "", max_rows=None, debug: bool = False, mp: dict | None = None):
    # fragments dataframe
    fr = pd.read_csv(frag_path, sep="\t", header=None, usecols=[0,1,2,3], nrows=max_rows,
                     names=["Chromosome","Start","End","barcode"])
    if mp is not None:
        fr["barcode"] = fr["barcode"].map(mp)
        fr = fr.dropna(subset=["barcode"])  # keep only mapped barcodes
    # Map original barcodes (from fragments) -> column index of prefixed barcodes
    def unprefix(s: str) -> str:
        pref = f"{barcode_prefix}_"
        return s[len(pref):] if barcode_prefix and s.startswith(pref) else s
    # Build mapping from ORIGINAL -> index by unprefixing the stored barcodes
    bc_to_idx = {}
    for i, b in enumerate(barcodes_bytes):
        dec = b.decode()
        orig = unprefix(dec)
        bc_to_idx[orig] = i

    if debug:
        print(f"[DEBUG] fragments before filtering: {len(fr)}")
    fr = fr[fr["barcode"].isin(pd.Index(bc_to_idx.keys()))]
    if debug:
        print(f"[DEBUG] fragments after filtering: {len(fr)}")
    if len(fr) == 0:
        # print diagnostics: show first 5 barcodes from fragments and from bc_to_idx
        if debug:
            print("[DEBUG] No fragment rows matched barcodes. Examples:")
            try:
                sample_fr_bcs = pd.read_csv(frag_path, sep='\t', header=None, usecols=[3], nrows=10, names=["barcode"])['barcode'].tolist()
                print(f"[DEBUG] sample fragment barcodes: {sample_fr_bcs}")
            except Exception:
                pass
            sample_idx_keys = list(bc_to_idx.keys())[:10]
            print(f"[DEBUG] sample expected original barcodes (from prefixed array): {sample_idx_keys}")

    # peaks to PyRanges (use numeric columns to avoid NaN string parsing)
    pk = peaks_df.dropna(subset=["chr","start","end"]).copy()
    pk["start"] = pk["start"].astype(int)
    pk["end"] = pk["end"].astype(int)
    pk_chr = pk["chr"].astype(str).to_list()
    pk_st  = pk["start"].astype(int).to_list()
    pk_en  = pk["end"].astype(int).to_list()
    pk_pr  = pr.PyRanges(pd.DataFrame({"Chromosome": pk_chr, "Start": pk_st, "End": pk_en}))
    fr_pr  = pr.PyRanges(fr.rename(columns={"barcode":"Barcode"}))

    # overlap fragments with peaks
    ov = fr_pr.join(pk_pr, suffix="_peak").as_df()  # contains Barcode and *_peak coords

    if debug:
        try:
            print(f"[DEBUG] overlap dataframe columns: {list(ov.columns)}")
            print(f"[DEBUG] overlap head:\n{ov.head()}\n")
        except Exception:
            pass

    # If no overlaps, return empty matrix and debug warning
    if ov.shape[0] == 0:
        if debug:
            print("[DEBUG] No overlaps between fragments and peaks were found. Returning empty matrix.")
        return sparse.csc_matrix((len(pk_chr), len(barcodes_bytes)), dtype=np.int32)

    # Resolve peak coordinate column names from join result
    def pick(colbase: str) -> str:
        for c in (f"{colbase}_peak", f"{colbase}_b", f"{colbase}_right", f"{colbase}_2", colbase):
            if c in ov.columns:
                return c
        raise KeyError(f"Cannot find column for {colbase} in overlap dataframe; have {list(ov.columns)}")

    peak_chr_col = pick("Chromosome")
    peak_st_col  = pick("Start")
    peak_en_col  = pick("End")

    # index maps
    peak_to_idx = {(c, s, e): i for i, (c, s, e) in enumerate(zip(pk_chr, pk_st, pk_en))}

    # rows (peaks), cols (barcodes)
    rows = [peak_to_idx[(getattr(r, peak_chr_col), int(getattr(r, peak_st_col)), int(getattr(r, peak_en_col)))] for r in ov.itertuples(index=False)]
    cols = [bc_to_idx[r.Barcode] for r in ov.itertuples(index=False)]
    data = np.ones(len(rows), dtype=np.int32)

    mat = sparse.csc_matrix((data, (rows, cols)),
                            shape=(len(pk_chr), len(barcodes_bytes)),
                            dtype=np.int32)
    return mat

def write_10x_h5(path: str, mat: sparse.csc_matrix, barcodes: np.ndarray,
                 feat_id: np.ndarray, feat_name: np.ndarray, genome: str, gene_info: dict | None = None):
    with h5py.File(path, "w") as f:
        g = f.create_group("matrix")
        g.create_dataset("data", data=mat.data)
        g.create_dataset("indices", data=mat.indices)
        g.create_dataset("indptr", data=mat.indptr)
        g.create_dataset("shape", data=np.array(mat.shape, dtype=np.int64))
        g.create_dataset("barcodes", data=barcodes)
        gf = g.create_group("features")
        gf.create_dataset("id", data=feat_id)
        gf.create_dataset("name", data=feat_name)
        gf.create_dataset("feature_type", data=np.array(["Peaks"]*len(feat_id), dtype="S"))
        gf.create_dataset("genome", data=np.array([genome]*len(feat_id), dtype="S"))
        if gene_info is not None:
            if "gene_name" in gene_info:
                gf.create_dataset("gene_name", data=np.array(gene_info["gene_name"], dtype="S"))
            if "gene_distance" in gene_info:
                gf.create_dataset("gene_distance", data=np.array(gene_info["gene_distance"], dtype="S"))
            if "peak_type" in gene_info:
                gf.create_dataset("peak_type", data=np.array(gene_info["peak_type"], dtype="S"))

def load_arc_barcode_map(outs_dir: str, debug: bool=False) -> dict | None:
    path = os.path.join(outs_dir, "per_barcode_metrics.csv")
    if not os.path.exists(path):
        if debug: print(f"[DEBUG] per_barcode_metrics.csv not found in {outs_dir}")
        return None
    try:
        df = pd.read_csv(path)
        if not {"atac_barcode","barcode"}.issubset(df.columns):
            if debug: print("[DEBUG] per_barcode_metrics.csv missing required columns 'atac_barcode' and 'barcode'")
            return None
        m = df.dropna(subset=["atac_barcode","barcode"])  \
             .astype({"atac_barcode":"string","barcode":"string"})
        mp = dict(zip(m["atac_barcode"].tolist(), m["barcode"].tolist()))
        if debug: print(f"[DEBUG] loaded ARC barcode map: {len(mp):,} entries")
        return mp
    except Exception as e:
        if debug: print(f"[DEBUG] failed to load per_barcode_metrics.csv: {e}")
        return None

def process_one(outs_dir: str, output_path: str, genome: str, max_frag_rows: int | None,
                barcode_prefix: str, debug: bool, limit_barcodes: int | None, use_annotation: bool, use_map: bool):
    frag = os.path.join(outs_dir, "atac_fragments.tsv.gz")
    bed  = os.path.join(outs_dir, "atac_peaks.bed")
    if not os.path.exists(frag):
        raise FileNotFoundError(frag)
    if not os.path.exists(bed):
        raise FileNotFoundError(bed)

    # Load optional ARC barcode map
    mp = load_arc_barcode_map(outs_dir, debug=debug) if use_map else None

    # 1) barcodes from fragments
    barcodes = load_frag_barcodes(frag, barcode_prefix=barcode_prefix, max_rows=None, debug=debug, outs_dir=outs_dir, mp=mp)
    if limit_barcodes is not None and barcodes.size > limit_barcodes:
        barcodes = barcodes[:limit_barcodes]
        if debug:
            print(f"[DEBUG] trimmed barcodes to first {limit_barcodes}")

    # 2) peaks
    peaks_df, feat_id, feat_name = load_peaks_bed(bed)

    gene_info = None
    if use_annotation:
        # default empty arrays so datasets are always created
        empty = np.array([""] * len(peaks_df), dtype=object)
        gene_info_arrays = {
            "gene_name": empty.copy(),
            "gene_distance": empty.copy(),
            "peak_type": empty.copy(),
        }
        # locate annotation file (.tsv or .tsv.gz)
        ann_path_tsv = os.path.join(outs_dir, "atac_peak_annotation.tsv")
        ann_path_gz  = ann_path_tsv + ".gz"
        ann_path = ann_path_tsv if os.path.exists(ann_path_tsv) else (ann_path_gz if os.path.exists(ann_path_gz) else None)
        if ann_path is not None:
            try:
                ann = pd.read_csv(ann_path, sep="\t", compression="infer")
                ann = ann.dropna(subset=["chrom", "start", "end"])
                # coerce numeric for stable merge
                ann["start"] = pd.to_numeric(ann["start"], errors="coerce")
                ann["end"]   = pd.to_numeric(ann["end"],   errors="coerce")
                ann = ann.dropna(subset=["start", "end"]).copy()
                ann["start"] = ann["start"].astype(int)
                ann["end"]   = ann["end"].astype(int)
                # normalize column names from annotation to match peaks_df
                ann = ann.rename(columns={"chrom": "chr"})
                merged = peaks_df.merge(ann, how="left", on=["chr","start","end"])
                gene_info_arrays["gene_name"]    = merged.get("gene", pd.Series([""]*len(merged))).fillna("").astype(str).to_numpy()
                gene_info_arrays["gene_distance"] = merged.get("distance", pd.Series([""]*len(merged))).fillna("").astype(str).to_numpy()
                gene_info_arrays["peak_type"]     = merged.get("peak_type", pd.Series([""]*len(merged))).fillna("").astype(str).to_numpy()
                if debug:
                    n_match = int((merged["gene"].notna()).sum()) if "gene" in merged.columns else 0
                    print(f"[DEBUG] Loaded {os.path.basename(ann_path)}, merged {len(merged)} peaks; non-null gene annotations: {n_match}")
            except Exception as e:
                print(f"[DEBUG] Failed to load {os.path.basename(ann_path)}: {e}")
        else:
            if debug:
                print("[DEBUG] atac_peak_annotation.tsv(.gz) not found, writing empty metadata datasets.")
        # finalize gene_info with string arrays for HDF5 writing
        gene_info = {
            k: np.array(v, dtype="S") for k, v in gene_info_arrays.items()
        }

    # Debug heads next to the output file
    out_dir = os.path.dirname(output_path)
    if debug:
        os.makedirs(out_dir, exist_ok=True)
        with open(os.path.join(out_dir, "debug_barcodes_head.txt"), "w") as fb:
            for x in [y.decode() for y in barcodes[:20]]:
                fb.write(x + "\n")
        peaks_df.head(20).to_csv(os.path.join(out_dir, "debug_peaks_head.bed"), sep='\t', header=False, index=False)

    # 3) counts
    mat = build_csc_counts(frag, barcodes, peaks_df, barcode_prefix=barcode_prefix, max_rows=max_frag_rows, debug=debug, mp=mp)

    if debug and (mat.shape[1] == 0 or mat.nnz == 0):
        print(f"[DEBUG] WARNING: empty matrix. peaks={mat.shape[0]}, barcodes={mat.shape[1]}, nnz={mat.nnz}")

    # 4) write 10x-style H5
    write_10x_h5(output_path, mat, barcodes, feat_id, feat_name, genome=genome, gene_info=gene_info)
    print(f"Wrote {output_path}: {mat.shape[0]} peaks x {mat.shape[1]} barcodes, nnz={mat.nnz}")


def main():
    ap = argparse.ArgumentParser()
    mg = ap.add_mutually_exclusive_group(required=True)
    mg.add_argument("--outs_dir", help="Path to a single 10x 'outs' directory")
    mg.add_argument("--outs_dirs", nargs='+', help="One or more 10x 'outs' directories to process in a batch")
    ap.add_argument("--output", help="Output HDF5 file for single-mode")
    ap.add_argument("--output_dir", help="Directory to write outputs when using --outs_dirs")
    ap.add_argument("--genome", default="mm10")
    ap.add_argument("--max_frag_rows", type=int, default=None, help="for testing only")
    ap.add_argument("--barcode_prefix", default="", help="prefix to add to each barcode")
    ap.add_argument("--debug", action="store_true", help="print debug info and write small debug files")
    ap.add_argument("--limit_barcodes", type=int, default=None, help="limit number of barcodes for testing")
    ap.add_argument("--no_annotation_tsv", action="store_true", help="If set, skip atac_peak_annotation.tsv metadata.")
    ap.add_argument("--map_arc_barcodes", type=lambda s: s.lower()!="false", default=False,
                    help="Map ATAC barcodes to ARC unified barcodes via per_barcode_metrics.csv (default false)")
    args = ap.parse_args()

    use_annotation = not args.no_annotation_tsv
    use_map = bool(args.map_arc_barcodes)

    if args.outs_dir:
        if not args.output:
            raise SystemExit("When using --outs_dir, you must also provide --output")
        process_one(args.outs_dir, args.output, args.genome, args.max_frag_rows,
                    args.barcode_prefix, args.debug, args.limit_barcodes, use_annotation, use_map)
    else:
        if not args.output_dir:
            raise SystemExit("When using --outs_dirs, you must also provide --output_dir")
        os.makedirs(args.output_dir, exist_ok=True)
        for od in args.outs_dirs:
            base = os.path.basename(os.path.abspath(od)).rstrip(os.sep)
            out_path = os.path.join(args.output_dir, f"{base}_ATAC.h5")
            print(f"[INFO] Processing {od} -> {out_path}")
            process_one(od, out_path, args.genome, args.max_frag_rows,
                        args.barcode_prefix, args.debug, args.limit_barcodes, use_annotation, use_map)

if __name__ == "__main__":
    main()