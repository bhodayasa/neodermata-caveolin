"""Figures for the caveolin-loss note.
Fig 1: gene presence matrix across species (counts; absence shown as an outlined empty cell).
Fig 2: expression of the planarian caveolin SMED30021874 by tissue (WT, all time points), plus Fisher test.
Usage: python -I 09_figures.py <project_dir>
"""
import sys, os
import numpy as np, pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.stats import fisher_exact

P = sys.argv[1]
out = os.path.join(P, "results", "figures"); os.makedirs(out, exist_ok=True)
BLUE, INK, INK2, GRID = "#257de0", "#191919", "#666666", "#e6e6e6"
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 9, "axes.edgecolor": INK2})

# ---------- Figure 1 ----------
s = pd.read_csv(os.path.join(P, "results/caveolin/caveolin_survey_summary.csv"), index_col=0)
order = [
    ("Outgroups", [("human_OUTGROUP", "Homo sapiens"), ("drosophila_OUTGROUP", "Drosophila melanogaster"),
                   ("celegans_OUTGROUP", "Caenorhabditis elegans")]),
    ("Lophotrochozoa\n(non-flatworm)", [("crassostrea_gigas_OUTGROUP", "Crassostrea gigas"),
                                        ("capitella_teleta_OUTGROUP", "Capitella teleta")]),
    ("Free-living\nflatworms", [("macrostomum_lignano", "Macrostomum lignano"),
                                ("schmidtea_mediterranea", "Schmidtea mediterranea")]),
    ("Monogenea", [("gyrodactylus_salaris", "Gyrodactylus salaris*"),
                   ("protopolystoma_xenopodis", "Protopolystoma xenopodis")]),
    ("Cestoda", [("echinococcus_multilocularis", "Echinococcus multilocularis*"),
                 ("hymenolepis_microstoma", "Hymenolepis microstoma"), ("taenia_solium", "Taenia solium"),
                 ("mesocestoides_corti", "Mesocestoides corti"), ("schistocephalus_solidus", "Schistocephalus solidus")]),
    ("Trematoda", [("schistosoma_mansoni", "Schistosoma mansoni*"), ("schistosoma_japonicum", "Schistosoma japonicum"),
                   ("fasciola_hepatica", "Fasciola hepatica"), ("clonorchis_sinensis", "Clonorchis sinensis"),
                   ("opisthorchis_viverrini", "Opisthorchis viverrini"), ("paragonimus_westermani", "Paragonimus westermani")]),
]
cols = [("caveolins", "Caveolin"), ("FLOT1", "Flotillin"), ("CHMP4B", "CHMP4"),
        ("VPS4A", "VPS4"), ("TSG101", "TSG101"), ("EHD1", "EHD")]
rows, groups = [], []
for g, sp in order:
    for key, lab in sp:
        rows.append((key, lab)); groups.append(g)
n = len(rows)
fig, ax = plt.subplots(figsize=(7.6, 0.30 * n + 1.6))
for i, (key, lab) in enumerate(rows):
    for j, (c, _) in enumerate(cols):
        v = int(s.loc[key, c])
        x, y = j, n - 1 - i
        if v > 0:
            ax.add_patch(plt.Rectangle((x - 0.42, y - 0.38), 0.84, 0.76, color=BLUE, lw=0))
            ax.text(x, y, str(v), ha="center", va="center", color="white", fontsize=8, fontweight="bold")
        else:
            ax.add_patch(plt.Rectangle((x - 0.42, y - 0.38), 0.84, 0.76, fill=False, ec=INK2, lw=1))
            ax.text(x, y, "0", ha="center", va="center", color=INK2, fontsize=8)
    ax.text(-0.6, n - 1 - i, lab, ha="right", va="center", style="italic", color=INK)
# group brackets
start = 0
for g, sp in order:
    k = len(sp); top, bot = n - 1 - start + 0.4, n - start - k - 0.4
    ax.plot([-5.6, -5.6], [bot, top], color=INK2, lw=1)
    ax.text(-5.75, (top + bot) / 2, g, ha="right", va="center", fontsize=8, color=INK2)
    start += k
    if g != order[-1][0]:
        ax.axhline(n - start - 0.5 + 0.0, color=GRID, lw=1, xmin=0, xmax=1)
# Neodermata bracket
neo_top = n - 1 - sum(len(sp) for g, sp in order[:3]) + 0.45
ax.plot([len(cols) - 0.35] * 2, [-0.45, neo_top], color=INK, lw=1.5)
ax.text(len(cols) - 0.2, (neo_top - 0.45) / 2, "Neodermata\n(parasitic)", ha="left", va="center", fontsize=8)
ax.set_xticks(range(len(cols)), [c[1] for c in cols], fontsize=8, rotation=40, ha="left")
ax.xaxis.tick_top()
ax.set_xlim(-0.6, len(cols) + 0.9); ax.set_ylim(-0.6, n - 0.4)
ax.set_yticks([]); [sp.set_visible(False) for sp in ax.spines.values()]
ax.tick_params(length=0)
fig.text(0.01, 0.01, "Numbers = genes detected (reciprocal best hit to the human family). "
         "* = absence also confirmed by six-frame genome scan.", fontsize=7, color=INK2)
fig.subplots_adjust(left=0.52, right=0.84, top=0.88, bottom=0.05)
fig.savefig(os.path.join(out, "fig1_presence_matrix.png"), dpi=300)
fig.savefig(os.path.join(out, "fig1_presence_matrix.pdf"))

# ---------- Figure 2 ----------
pb = pd.read_parquet(os.path.join(P, "results/pseudobulk.parquet"))
g = pb[(pb.gene == "SMED30021874") & (pb.treatment == "WT")].copy()
g["pos"] = g.det * g.n_cells
t = g.groupby("tissue").agg(cells=("n_cells", "sum"), pos=("pos", "sum"),
                             wsum=("mean", lambda x: (x * g.loc[x.index, "n_cells"]).sum()))
t["mean_cp10k"] = t.wsum / t.cells
t["pct"] = 100 * t.pos / t.cells
t = t.sort_values("mean_cp10k", ascending=False)
ep = t.loc["Epidermis"]; rest = t.drop("Epidermis").sum()
table = [[round(ep.pos), round(ep.cells - ep.pos)], [round(rest.pos), round(rest.cells - rest.pos)]]
odds, p = fisher_exact(table)
t[["cells", "pos", "mean_cp10k", "pct"]].round(4).to_csv(os.path.join(out, "fig2_data.csv"))
fig, ax = plt.subplots(figsize=(6.0, 3.0))
y = np.arange(len(t))[::-1]
ax.barh(y, t.mean_cp10k, color=[BLUE if i == "Epidermis" else "#84b9f3" for i in t.index], height=0.62)
for yi, (idx, r) in zip(y, t.iterrows()):
    ax.text(r.mean_cp10k + 0.006, yi, f"{r.pct:.1f}% of cells", va="center", fontsize=7.5, color=INK2)
ax.set_yticks(y, t.index); ax.set_xlabel("Mean expression (counts per 10k), WT, days 0–14")
ax.grid(axis="x", color=GRID, lw=0.8); ax.set_axisbelow(True)
for sp in ["top", "right"]: ax.spines[sp].set_visible(False)
ax.set_title(f"Planarian caveolin SMED30021874 is epidermis-enriched\nFisher exact test, epidermis vs all other cells: odds ratio {odds:.1f}, p = {p:.1e}",
             fontsize=8.5, loc="left", color=INK)
ax.set_xlim(0, t.mean_cp10k.max() * 1.35)
fig.tight_layout()
fig.savefig(os.path.join(out, "fig2_planarian_caveolin_expression.png"), dpi=300)
fig.savefig(os.path.join(out, "fig2_planarian_caveolin_expression.pdf"))
print(t.round(3).to_string()); print("Fisher epidermis vs rest:", table, "OR", round(odds, 2), "p", p)
