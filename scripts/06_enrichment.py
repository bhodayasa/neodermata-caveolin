"""Expression-matched permutation test: are membrane-repair genes shifted at D01-D02 vs a baseline?

Usage: python -I 06_enrichment.py <pseudobulk.parquet> <smed_repair_gene_set.csv> <out_dir>
"""
import sys, os
import numpy as np, pandas as pd
from statsmodels.stats.multitest import multipletests

pb_path, gs_path, out = sys.argv[1:4]
rng = np.random.default_rng(20261130)
NPERM = 10000
DET = 0.02
CORE = {"annexin", "ferlin", "caveolin", "ESCRT-III (CHMP/IST1)", "VPS4", "ALG-2 (PDCD6)",
        "ALIX (PDCD6IP)", "TSG101", "EHD", "acid sphingomyelinase (+ like)"}

pb = pd.read_parquet(pb_path)
gs = pd.read_csv(gs_path)
sets = {"core": set(gs[gs.family.isin(CORE)].smed_gene), "all": set(gs.smed_gene)}
print({k: len(v) for k, v in sets.items()})


def wide(sub, col):
    return sub.pivot(index="gene", columns="timepoint", values=col)


rows, gene_rows = [], []
for (trt, tis), sub in pb.groupby(["treatment", "tissue"]):
    m, det, n = wide(sub, "mean"), wide(sub, "det"), sub.groupby("timepoint").n_cells.first()
    if not {"D00", "D01", "D02", "D14"} <= set(m.columns):
        continue
    w1, w2 = n["D01"], n["D02"]
    early = (m["D01"] * w1 + m["D02"] * w2) / (w1 + w2)
    early_det = (det["D01"] * w1 + det["D02"] * w2) / (w1 + w2)
    for base in ["D00", "D14"]:
        expressed = (np.maximum(early_det, det[base]) >= DET)
        lfc = (np.log2(early + 0.01) - np.log2(m[base] + 0.01))[expressed]
        level = np.log2((early + m[base])[expressed] / 2 + 0.01)
        bins = pd.qcut(level, 10, labels=False, duplicates="drop")
        by_bin = {b: lfc.index[bins == b].to_numpy() for b in np.unique(bins)}
        for name, s in sets.items():
            genes = [g for g in s if g in lfc.index]
            if len(genes) < 5:
                continue
            obs = float(np.median(lfc[genes]))
            gb = bins[genes].value_counts()
            null = np.empty(NPERM)
            lv = lfc
            draws = [rng.choice(by_bin[b], size=(NPERM, k), replace=True) for b, k in gb.items()]
            allg = np.concatenate(draws, axis=1)
            vals = lv.reindex(allg.ravel()).to_numpy().reshape(allg.shape)
            null = np.median(vals, axis=1)
            c = np.median(null)
            p = (np.sum(np.abs(null - c) >= abs(obs - c)) + 1) / (NPERM + 1)
            rows.append(dict(treatment=trt, tissue=tis, baseline=base, gene_set=name, n_genes=len(genes),
                             median_log2fc=obs, null_median=c, null_sd=null.std(), p=p))
            if name == "all":
                gene_rows.append(pd.DataFrame({"treatment": trt, "tissue": tis, "baseline": base,
                                               "gene": genes, "log2fc": lfc[genes].values}))

res = pd.DataFrame(rows)
res["q"] = multipletests(res.p, method="fdr_bh")[1]
res["z"] = (res.median_log2fc - res.null_median) / res.null_sd
res.to_csv(os.path.join(out, "enrichment_tests.csv"), index=False)
pd.concat(gene_rows).merge(gs, left_on="gene", right_on="smed_gene").drop(columns="smed_gene") \
    .to_csv(os.path.join(out, "repair_gene_log2fc.csv"), index=False)
pd.set_option("display.width", 200)
print(res.round(4).sort_values(["gene_set", "treatment", "tissue", "baseline"]).to_string(index=False))
