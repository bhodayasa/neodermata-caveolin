"""Caveolin survey across flatworms and outgroups.

Database = all proteomes, each sequence renamed "<species>|<id>".
1. jackhmmer (5 iterations) seeded with each human/worm/planarian caveolin; union of included hits.
2. Reverse check: phmmer each candidate against the human proteome; keep if best human hit is CAV1/2/3.
3. Controls per species: phmmer with conserved human queries (CHMP4B, VPS4A, TSG101, EHD1, FLOT1, FLOT2),
   reported as number of hits whose best human back-hit is the query gene family.
Usage: python -I 07_caveolin_survey.py <survey_dir> <human.fa> <worm.fa> <smed.fa> <out_dir>
"""
import sys, os, re, glob
import pandas as pd, pyhmmer
from pyhmmer.easel import SequenceFile, Alphabet

sdir, human_fa, worm_fa, smed_fa, out = sys.argv[1:6]
os.makedirs(out, exist_ok=True)
A = Alphabet.amino()


def txt(x):
    return x.decode() if isinstance(x, bytes) else (x or "")


def load(p):
    with SequenceFile(p, digital=True, alphabet=A) as f:
        return list(f)


def gn(s):
    m = re.search(r"GN=(\S+)", txt(s.description))
    return m.group(1) if m else None


db, sizes = [], {}
for p in sorted(glob.glob(os.path.join(sdir, "*.fa"))):
    sp = os.path.basename(p)[:-3]
    seqs = load(p)
    sizes[sp] = len(seqs)
    for s in seqs:
        s.name = f"{sp}|{txt(s.name)}"
        db.append(s)
human = load(human_fa)
hg = {txt(s.name): gn(s) for s in human}
print("species:", sizes, flush=True)

seeds = []
for s in human:
    if gn(s) in {"CAV1", "CAV2", "CAV3"}:
        q = s.copy(); q.name = "human_" + gn(s); seeds.append(q)
for s in load(worm_fa):
    if gn(s) in {"cav-1", "cav-2"}:
        q = s.copy(); q.name = "worm_" + gn(s) + "_" + txt(s.name).split("|")[1]; seeds.append(q)
for s in load(smed_fa):
    n = txt(s.name).split(":")[0]
    if n in {"SMED30022151", "SMED30000881", "SMED30001542", "SMED30021874", "SMED30031305"}:
        q = s.copy(); q.name = "smed_" + n; seeds.append(q)
print("seeds:", [txt(q.name) for q in seeds], flush=True)

cand = {}
for res in pyhmmer.jackhmmer(seeds, db, cpus=2, max_iterations=5, E=1e-3, incE=1e-3):
    seed = txt(res.hmm.name) if res.hmm is not None else "?"
    for h in res.hits:
        if h.included:
            n = txt(h.name)
            if n not in cand or h.evalue < cand[n][0]:
                cand[n] = (h.evalue, seed)
print("jackhmmer candidates:", len(cand), flush=True)

name2seq = {txt(s.name): s for s in db}
cseqs = [name2seq[n] for n in cand]
back = {}
for hits in pyhmmer.phmmer(cseqs, human, cpus=2, E=1e-3):
    top = next((h for h in hits if h.included), None)
    back[txt(hits.query.name)] = hg.get(txt(top.name)) if top else None
rows = [dict(species=n.split("|")[0], protein=n.split("|", 1)[1], evalue=e, seed=sd, best_human=back.get(n),
             length=len(name2seq[n]))
        for n, (e, sd) in cand.items()]
c = pd.DataFrame(rows)
c["is_caveolin"] = c.best_human.fillna("").str.match(r"^CAV[123]$")
c.to_csv(os.path.join(out, "caveolin_candidates.csv"), index=False)

ctrl_genes = {"CHMP4B": r"^CHMP4[ABC]$", "VPS4A": r"^VPS4[AB]$", "TSG101": r"^TSG101$", "EHD1": r"^EHD\d$",
              "FLOT1": r"^FLOT[12]$", "FLOT2": r"^FLOT[12]$"}
cq = []
for s in human:
    if gn(s) in ctrl_genes and not any(txt(x.name) == gn(s) for x in cq):
        q = s.copy(); q.name = gn(s); cq.append(q)
fwd = {}
for hits in pyhmmer.phmmer(cq, db, cpus=2, E=1e-10):
    fwd[txt(hits.query.name)] = [txt(h.name) for h in hits if h.included][:200]
allh = sorted({n for v in fwd.values() for n in v})
bk = {}
for hits in pyhmmer.phmmer([name2seq[n] for n in allh], human, cpus=2, E=1e-3):
    top = next((h for h in hits if h.included), None)
    bk[txt(hits.query.name)] = hg.get(txt(top.name)) if top else None
ctrl = {}
for g, v in fwd.items():
    for n in v:
        if re.match(ctrl_genes[g], bk.get(n) or ""):
            ctrl.setdefault((n.split("|")[0], g), set()).add(n)

summ = pd.DataFrame({"n_proteins": pd.Series(sizes)})
summ["caveolins"] = c[c.is_caveolin].groupby("species").protein.nunique()
for g in ctrl_genes:
    summ[g] = [len(ctrl.get((sp, g), ())) for sp in summ.index]
summ = summ.fillna(0).astype(int)
summ.to_csv(os.path.join(out, "caveolin_survey_summary.csv"))
print(summ.to_string())
print(c.sort_values(["species", "evalue"]).to_string(index=False))
