"""Figure 1 (v2): caveolin evidence per taxon across proteomes, genome scans and transcriptome scans.

Cells: filled = caveolin found (count of confirmed proteins/ORFs); outlined 0 = searched, not found;
blank = not searched. A flotillin column shows the control for every searched dataset.
Usage: python -I 14_figure_evidence.py <project_dir>
"""
import sys, os, json, glob
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

P = sys.argv[1]
out = os.path.join(P, "results", "figures"); os.makedirs(out, exist_ok=True)
BLUE, INK, INK2, GRID = "#257de0", "#191919", "#666666", "#e6e6e6"
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 8.5})

prot = pd.read_csv(os.path.join(P, "results/caveolin/caveolin_survey_summary.csv"), index_col=0)
gen = {}
for f in glob.glob(os.path.join(P, "results/genome_scan_hmm/*.json")):
    d = json.load(open(f)); lab = d["label"].replace("_LOO", "")
    if d["label"].endswith("_LOO") or lab not in gen:
        gen[lab] = d
tx = {json.load(open(f))["label"][3:]: json.load(open(f)) for f in glob.glob(os.path.join(P, "results/transcriptome_scan/*.json"))}

groups = [
    ("Non-flatworm\noutgroups", [("Homo sapiens", "human_OUTGROUP", None, None), ("Crassostrea gigas", "crassostrea_gigas_OUTGROUP", None, None),
                                ("Capitella teleta", "capitella_teleta_OUTGROUP", None, None), ("Caenorhabditis elegans", "celegans_OUTGROUP", "caenorhabditis_elegans", None),
                                ("Drosophila melanogaster", "drosophila_OUTGROUP", None, None), ("Lepidodermella squamata (Gastrotricha)", None, None, "Lepidodermella_squamata"),
                                ("Lepadella patella (Rotifera)", None, None, "Lepadella_patella"), ("Austrognathia sp. (Gnathostomulida)", None, None, "Austrognathia_sp")]),
    ("Free-living\nflatworms", [("Stenostomum leucops (Catenulida)", None, None, "Stenostomum_leucops"),
                                ("Macrostomum lignano", "macrostomum_lignano", "macrostomum_lignano", None),
                                ("Macrostomum cf. ruebushi", None, None, "Macrostomum_cf_ruebushi"), ("Microstomum lineare", None, None, "Microstomum_lineare"),
                                ("Stylochus ellipticus (Polycladida)", None, None, "Stylochus_ellipticus"), ("Prorhynchus alpinus", None, None, "Prorhynchus_alpinus"),
                                ("Geocentrophora applanata", None, None, "Geocentrophora_applanata"), ("Gnosonesimida sp.", None, None, "Gnosonesimida_spIV"),
                                ("Rhynchomesostoma rostratum", None, None, "Rhynchomesostoma_rostratum"), ("Microdalyellia sp.", None, None, "Microdalyellia_sp"),
                                ("Monocelis fusca", None, None, "Monocelis_fusca"), ("Bothriomolus balticus", None, None, "Bothriomolus_balticus"),
                                ("Prosogynopora riseri", None, None, "Prosogynopora_riseri"),
                                ("Schmidtea mediterranea", "schmidtea_mediterranea", "schmidtea_mediterranea", None),
                                ("Dendrocoelum lacteum", None, None, "Dendrocoelum_lacteum"), ("Bdelloura candida", None, None, "Bdelloura_candida"),
                                ("Bothrioplana semperi (sister of Neodermata)", None, None, "Bothrioplana_semperi")]),
    ("Non-neodermatan\nparasite", [("Kronborgia cf. amphipodicola (Fecampiida)", None, None, "Kronborgia_cf_amphipodicola")]),
    ("Monogenea", [("Gyrodactylus salaris", "gyrodactylus_salaris", "gyrodactylus_salaris", None),
                   ("Protopolystoma xenopodis", "protopolystoma_xenopodis", "protopolystoma_xenopodis", None)]),
    ("Cestoda", [(n, k, k, None) for n, k in [("Echinococcus multilocularis", "echinococcus_multilocularis"), ("Hymenolepis microstoma", "hymenolepis_microstoma"),
                                              ("Taenia solium", "taenia_solium"), ("Mesocestoides corti", "mesocestoides_corti"),
                                              ("Schistocephalus solidus", "schistocephalus_solidus")]]),
    ("Trematoda", [(n, k, k, None) for n, k in [("Schistosoma mansoni", "schistosoma_mansoni"), ("Schistosoma japonicum", "schistosoma_japonicum"),
                                                ("Fasciola hepatica", "fasciola_hepatica"), ("Clonorchis sinensis", "clonorchis_sinensis"),
                                                ("Opisthorchis viverrini", "opisthorchis_viverrini"), ("Paragonimus westermani", "paragonimus_westermani")]]
                  + [("Fascioloides magna", None, None, "Fascioloides_magna")]),
]
cols = ["Proteome", "Genome scan", "Transcriptome", "Flotillin (control)"]
rows = []
for g, items in groups:
    for name, pk, gk, tk in items:
        p = int(prot.loc[pk, "caveolins"]) if pk in prot.index else None
        gg = gen.get(gk)
        gv = int(gg["cav_confirmed"]) if gg else None
        t = tx.get(tk)
        tv = int(t["cav_confirmed"]) if t else None
        flot_vals = [int(prot.loc[pk, "FLOT1"]) if pk in prot.index else None,
                     int(gg["flot_confirmed"]) if gg else None, int(t["flot_confirmed"]) if t else None]
        fv = max([v for v in flot_vals if v is not None], default=None)
        rows.append((g, name, [p, gv, tv, fv]))
rows_df = pd.DataFrame([(g, n, *v) for g, n, v in rows], columns=["group", "taxon"] + cols)
rows_df.to_csv(os.path.join(out, "fig1_evidence_table.csv"), index=False)

n = len(rows)
fig, ax = plt.subplots(figsize=(8.2, 0.24 * n + 1.4))
for i, (g, name, vals) in enumerate(rows):
    y = n - 1 - i
    for j, v in enumerate(vals):
        x = j * 1.15
        if v is None:
            ax.text(x, y, "–", ha="center", va="center", color="#bbbbbb"); continue
        if v > 0:
            ax.add_patch(plt.Rectangle((x - 0.45, y - 0.38), 0.9, 0.76, color=BLUE if j < 3 else "#84b9f3", lw=0))
            ax.text(x, y, str(v), ha="center", va="center", color="white" if j < 3 else INK, fontsize=7.5, fontweight="bold")
        else:
            ax.add_patch(plt.Rectangle((x - 0.45, y - 0.38), 0.9, 0.76, fill=False, ec=INK2, lw=1))
            ax.text(x, y, "0", ha="center", va="center", color=INK2, fontsize=7.5)
    ax.text(-0.7, y, name, ha="right", va="center", style="italic" if "(" not in name else "normal", color=INK, fontsize=8)
start = 0
for g, items in groups:
    k = len(items); top, bot = n - 1 - start + 0.45, n - start - k - 0.45
    ax.plot([-9.3, -9.3], [bot, top], color=INK2, lw=1)
    ax.text(-9.45, (top + bot) / 2, g, ha="right", va="center", fontsize=8, color=INK2)
    start += k
    ax.axhline(n - start - 0.5, color=GRID, lw=0.8)
neo_rows = sum(len(it) for g, it in groups if g in ("Monogenea", "Cestoda", "Trematoda"))
ax.plot([3 * 1.15 + 0.7] * 2, [-0.45, neo_rows - 0.55], color=INK, lw=1.6)
ax.text(3 * 1.15 + 0.85, (neo_rows - 1) / 2, "Neodermata\n(parasitic\nflatworms)", ha="left", va="center", fontsize=8)
ax.set_xticks([j * 1.15 for j in range(4)], cols, fontsize=8, rotation=35, ha="left")
ax.xaxis.tick_top(); ax.tick_params(length=0)
ax.set_xlim(-0.7, 3 * 1.15 + 2.2); ax.set_ylim(-0.6, n - 0.4); ax.set_yticks([])
for s in ax.spines.values(): s.set_visible(False)
fig.text(0.01, 0.008, "Numbers: caveolin proteins/ORFs confirmed by reverse search (first three columns); flotillin hits (last). "
         "0 = searched, none found; – = not searched.", fontsize=6.8, color=INK2)
fig.subplots_adjust(left=0.60, right=0.88, top=0.92, bottom=0.03)
for ext in ("png", "pdf"):
    fig.savefig(os.path.join(out, f"fig1_caveolin_evidence.{ext}"), dpi=300)
print(rows_df.to_string(index=False))
