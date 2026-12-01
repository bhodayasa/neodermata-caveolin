"""Pseudobulk table: mean CP10k and detection fraction per gene for every treatment x tissue x time point.

Usage: python -I 05_pseudobulk.py <atlas.h5ad> <out.parquet>
"""
import sys
import numpy as np, pandas as pd, scipy.sparse as sp, anndata as ad

atlas, out = sys.argv[1:3]
a = ad.read_h5ad(atlas)
X = a.X.tocsr()
lib = np.asarray(X.sum(1)).ravel()
Xn = (sp.diags(1e4 / lib) @ X).tocsr()
B = (X > 0).astype(np.float32).tocsr()
groups = a.obs.groupby(["treatment", "tissue_type", "timepoint"], observed=True).indices
recs = []
for (trt, tis, tp), idx in groups.items():
    if len(idx) < 30:
        continue
    recs.append(pd.DataFrame({
        "gene": a.var_names, "treatment": trt, "tissue": tis, "timepoint": tp, "n_cells": len(idx),
        "mean": np.asarray(Xn[idx].mean(0)).ravel().astype(np.float32),
        "det": np.asarray(B[idx].mean(0)).ravel().astype(np.float32)}))
df = pd.concat(recs, ignore_index=True)
df.to_parquet(out)
print("wrote", out, df.shape, "groups:", len(recs))
