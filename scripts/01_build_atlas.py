"""Build one sparse AnnData from the 21 GSE146685 expression matrices (genes x cells CSVs).

Resumable: each CSV is converted to <cache>/<name>.npz (+ cell ids) and skipped if already done.
Usage:
  python -I 01_build_atlas.py convert <dir_with_csv_gz> <cache_dir> [max_files]
  python -I 01_build_atlas.py merge   <cache_dir> <meta.csv> <out.h5ad>
"""
import sys, glob, os
import numpy as np, pandas as pd, scipy.sparse as sp

PREFIX = {"UI": "WT", "6000R": "6K", "1250R": "1250"}


def convert(src, cache, max_files):
    os.makedirs(cache, exist_ok=True)
    done = 0
    for f in sorted(glob.glob(os.path.join(src, "GSM*_expression_matrix.csv.gz"))):
        name = os.path.basename(f).replace("_expression_matrix.csv.gz", "")
        if os.path.exists(os.path.join(cache, name + ".npz")):
            continue
        blocks, genes, cols = [], [], None
        for chunk in pd.read_csv(f, index_col=0, chunksize=2000):
            cols = chunk.columns
            genes.extend(chunk.index)
            blocks.append(sp.csr_matrix(chunk.values.astype(np.float32)))
        m = sp.vstack(blocks).T.tocsr()  # cells x genes
        ids = []
        for c in cols:
            t, d, bc = c.split("_", 2)
            ids.append(f"{PREFIX[t]}_{d}|{bc}")
        pd.Series(genes).to_csv(os.path.join(cache, name + ".genes.csv"), index=False, header=False)
        pd.Series(ids).to_csv(os.path.join(cache, name + ".cells.csv"), index=False, header=False)
        sp.save_npz(os.path.join(cache, name + ".npz"), m)  # written last = completion marker
        print(name, m.shape, flush=True)
        done += 1
        if done >= max_files:
            break


def merge(cache, meta_path, out):
    import anndata as ad
    names = sorted(p[:-4] for p in os.listdir(cache) if p.endswith(".npz"))
    if len(names) != 21:
        sys.exit(f"only {len(names)}/21 converted")
    ref = None; mats = []; cells = []
    for n in names:
        g = pd.read_csv(os.path.join(cache, n + ".genes.csv"), header=None)[0].tolist()
        m = sp.load_npz(os.path.join(cache, n + ".npz"))
        if ref is None:
            ref = g
        elif g != ref:
            idx = pd.Index(g).get_indexer(ref)
            if (idx < 0).any():
                sys.exit(f"gene mismatch in {n}")
            m = m[:, idx]
        mats.append(m)
        cells += pd.read_csv(os.path.join(cache, n + ".cells.csv"), header=None)[0].tolist()
    X = sp.vstack(mats).tocsr()
    meta = pd.read_csv(meta_path)
    meta.index = meta["sample"] + "|" + meta["barcode"]
    cells = pd.Index(cells)
    keep = cells.isin(meta.index)
    print("cells in matrices:", len(cells), "| matched to metadata:", int(keep.sum()),
          "| duplicated ids:", int(cells.duplicated().sum()))
    a = ad.AnnData(X=X[keep], obs=meta.loc[cells[keep]].copy(), var=pd.DataFrame(index=ref))
    a.obs_names_make_unique()
    a.write_h5ad(out)
    print("wrote", out, a.shape)


if __name__ == "__main__":
    if sys.argv[1] == "convert":
        convert(sys.argv[2], sys.argv[3], int(sys.argv[4]) if len(sys.argv) > 4 else 99)
    else:
        merge(*sys.argv[2:5])
