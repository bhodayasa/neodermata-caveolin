"""Family-level homolog counts using full human paralog sets, plus the planarian repair-gene list.

A target protein counts toward a family if its best reverse hit in the human proteome is any human
member of that family (regex on the human gene symbol). Gene-level reciprocal best hits are kept for
families that are ancient and largely 1:1 (ESCRT, ALIX, ALG-2, TSG101, BIN1).
Usage: python -I 04_family_counts.py <ortholog_hits.csv> <smed.fa> <out_dir>
"""
import sys, re, os
import pandas as pd

hits_csv, smed_fa, out = sys.argv[1:4]
FAMILIES = {
    "annexin": r"^ANXA\d+$",
    "ferlin": r"^(DYSF|MYOF|OTOF|FER1L\d+)$",
    "MG53/TRIM72": r"^TRIM72$",
    "caveolin": r"^CAV\d$",
    "calpain (classical + others)": r"^CAPN\d+$",
    "acid sphingomyelinase (+ like)": r"^(SMPD1|SMPDL3[AB])$",
    "anoctamin": r"^ANO\d+$",
    "synaptotagmin": r"^SYT\d+$",
    "EHD": r"^EHD\d$",
    "ESCRT-III (CHMP/IST1)": r"^(CHMP\d[A-C]?|IST1)$",
    "VPS4": r"^VPS4[AB]$",
    "ALG-2 (PDCD6)": r"^PDCD6$",
    "ALIX (PDCD6IP)": r"^PDCD6IP$",
    "TSG101": r"^TSG101$",
    "AHNAK": r"^AHNAK2?$",
    "S100A10": r"^S100A10$",
    "BIN1/amphiphysin": r"^(BIN1|AMPH)$",
    "LAMP": r"^LAMP\d$",
}
d = pd.read_csv(hits_csv)
d = d[d.best_human_back.notna()]
# collapse UniProt isoform entries to genes (GN=); proteins without GN keep their accession
pdir = os.path.dirname(smed_fa)
gn = {}
for sp in ["schisto", "fly", "worm"]:
    for line in open(os.path.join(pdir, sp + ".fa")):
        if line.startswith(">"):
            acc = line.split("|")[1]
            m = re.search(r"GN=(\S+)", line)
            gn[(sp, acc)] = m.group(1) if m else acc
d["target"] = [gn.get((sp, t), t) for sp, t in zip(d.species, d.target)]
rows = []
members = {}
for fam, rx in FAMILIES.items():
    m = d[d.best_human_back.str.match(rx)]
    for sp in ["smed", "schisto", "fly", "worm"]:
        t = sorted(m[m.species == sp].target.unique())
        rows.append(dict(family=fam, species=sp, n=len(t)))
        if sp == "smed":
            members[fam] = t
tab = pd.DataFrame(rows).pivot(index="family", columns="species", values="n").reindex(list(FAMILIES))
tab = tab[["smed", "schisto", "fly", "worm"]]
tab.to_csv(os.path.join(out, "family_copy_number.csv"))
print(tab.to_string())

# planarian repair gene set (gene IDs) with family label
ann = {}
for line in open(smed_fa):
    if line.startswith(">"):
        p = line[1:].split(None, 1)
        ann[p[0].split(":")[0]] = p[1].strip() if len(p) > 1 else ""
gs = pd.DataFrame([(g, f, ann.get(g, "")[:120]) for f, ids in members.items() for g in ids],
                  columns=["smed_gene", "family", "stowers_label"]).drop_duplicates("smed_gene")
gs.to_csv(os.path.join(out, "smed_repair_gene_set.csv"), index=False)
print("planarian repair gene set:", len(gs), "genes")
