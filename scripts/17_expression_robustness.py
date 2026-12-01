"""Robustness of the epidermal enrichment of planarian caveolin (referee requests).

1. All five SMED3 caveolins: detection fraction and mean CP10k per tissue (WT, all time points).
2. Per-time-point replication: for each WT time point (7 samples), detection in epidermis vs all other cells;
   paired sign test across time points (each sample = one replicate, no cell-level pseudoreplication).
3. Library-size control: logistic regression of detection (>= 1 count) on epidermis membership plus
   log10 total UMIs per cell, WT cells only.
Usage: python -I 17_expression_robustness.py <atlas.h5ad> <out_dir>
"""
import sys, os
import numpy as np, pandas as pd, anndata as ad
from scipy.stats import binomtest
import statsmodels.api as sm

atlas, out = sys.argv[1:3]
os.makedirs(out, exist_ok=True)
CAV = ["SMED30021874", "SMED30022151", "SMED30000881", "SMED30001542", "SMED30031305"]
a = ad.read_h5ad(atlas)
wt = a[a.obs.treatment == "WT"]
X = wt.X.tocsr()
umi = np.asarray(X.sum(1)).ravel()
idx = [wt.var_names.get_loc(g) for g in CAV]
sub = X[:, idx].toarray()
obs = wt.obs[["tissue_type", "timepoint"]].copy()
obs["log10_umi"] = np.log10(umi)
for j, g in enumerate(CAV):
    obs[g] = sub[:, j]

# 1. per tissue, all five
rows = []
for g in CAV:
    for tis, grp in obs.groupby("tissue_type", observed=True):
        rows.append(dict(gene=g, tissue=tis, cells=len(grp), pct_detected=round(100 * (grp[g] > 0).mean(), 2),
                         mean_cp10k=round(float((grp[g] / (10 ** grp.log10_umi) * 1e4).mean()), 4)))
t1 = pd.DataFrame(rows)
t1.to_csv(f"{out}/caveolin_paralogs_by_tissue.csv", index=False)
print(t1.pivot(index="tissue", columns="gene", values="pct_detected").to_string())

# 2. per time point, SMED30021874
g = "SMED30021874"; rows = []
for tp, grp in obs.groupby("timepoint", observed=True):
    ep = grp[grp.tissue_type == "Epidermis"]; ot = grp[grp.tissue_type != "Epidermis"]
    rows.append(dict(timepoint=tp, epi_cells=len(ep), epi_pct=round(100 * (ep[g] > 0).mean(), 2),
                     other_cells=len(ot), other_pct=round(100 * (ot[g] > 0).mean(), 2)))
t2 = pd.DataFrame(rows)
wins = int((t2.epi_pct > t2.other_pct).sum())
p_sign = binomtest(wins, len(t2), 0.5, alternative="greater").pvalue
t2.to_csv(f"{out}/SMED30021874_by_timepoint.csv", index=False)
print(t2.to_string(index=False)); print(f"epidermis higher in {wins}/{len(t2)} time points; one-sided sign test p = {p_sign:.4f}")

# 3. logistic regression with library size
y = (obs[g] > 0).astype(int)
Xd = pd.DataFrame({"epidermis": (obs.tissue_type == "Epidermis").astype(int), "log10_umi": obs.log10_umi})
Xd = sm.add_constant(Xd)
fit = sm.Logit(y, Xd).fit(disp=0)
or_epi = float(np.exp(fit.params["epidermis"])); ci = np.exp(fit.conf_int().loc["epidermis"]).tolist()
umi_med = obs.groupby(obs.tissue_type == "Epidermis").log10_umi.median().rename({True: "epidermis", False: "other"})
res = dict(odds_ratio_epidermis_adj_for_umi=or_epi, ci95=ci, p=float(fit.pvalues["epidermis"]),
           median_log10_umi=umi_med.to_dict(), sign_test=dict(wins=wins, n=len(t2), p=p_sign))
pd.Series(res).to_json(f"{out}/SMED30021874_regression.json", indent=1)
print(res)
