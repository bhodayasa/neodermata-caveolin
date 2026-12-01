"""Per-tissue wound-induction table for every gene.

For each treatment (WT, Lethal) and tissue_type: CPM-normalize cells, average per time point,
and compute log2 fold change of early (D01, D02 pooled) vs D00, plus detection fractions.
Only one sample per time point exists, so no per-gene p-values are reported here: the
statistics happen at the gene-set level (permutation test in a later script).

Usage: python -I 02_wound_induction.py <atlas.h5ad> <out.csv>
"""
import sys
import numpy as np, pandas as pd, scipy.sparse as sp, anndata as ad

atlas, out = sys.argv[1:3]
a = ad.read_h5ad(atlas)
X = a.X.tocsr()
libsize = np.asarray(X.sum(1)).ravel()
Xn = sp.diags(1e4 / libsize) @ X  # counts per 10k
Xn = Xn.tocsr()

rows = []
MIN_CELLS = 50
for trt in ["WT", "Lethal"]:
    for tis in sorted(a.obs.tissue_type.unique()):
        base = (a.obs.treatment == trt) & (a.obs.tissue_type == tis)
        m0 = (base & (a.obs.timepoint == "D00")).values
        m1 = (base & a.obs.timepoint.isin(["D01", "D02"])).values
        if m0.sum() < MIN_CELLS or m1.sum() < MIN_CELLS:
            print("skip", trt, tis, m0.sum(), m1.sum()); continue
        mean0 = np.asarray(Xn[m0].mean(0)).ravel()
        mean1 = np.asarray(Xn[m1].mean(0)).ravel()
        det0 = np.asarray((X[m0] > 0).mean(0)).ravel()
        det1 = np.asarray((X[m1] > 0).mean(0)).ravel()
        lfc = np.log2(mean1 + 0.01) - np.log2(mean0 + 0.01)
        rows.append(pd.DataFrame({
            "gene": a.var_names, "treatment": trt, "tissue": tis,
            "n_cells_d00": m0.sum(), "n_cells_early": m1.sum(),
            "mean_d00": mean0, "mean_early": mean1,
            "det_d00": det0, "det_early": det1, "log2fc_early_vs_d00": lfc}))
        print(trt, tis, m0.sum(), m1.sum(), flush=True)

df = pd.concat(rows)
df.to_csv(out, index=False)
print("wrote", out, df.shape)
