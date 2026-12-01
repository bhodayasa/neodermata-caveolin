"""Reciprocal-best-hit ortholog search for membrane-repair genes with pyhmmer phmmer.

1. Pull one reviewed human protein per repair gene (GN= exact match; longest if several).
2. Forward: phmmer each human query against each target proteome (E <= 1e-5), keep top 20 hits.
3. Reverse: phmmer every forward hit against the human proteome; record its best human gene.
4. Call per target protein:
     ortholog   = best human hit is the query gene itself (gene-level reciprocal best hit)
     family     = best human hit is another gene in the same family (paralog-level homolog)
Usage: python -I 03_orthologs.py <proteome_dir> <repair_genes.csv> <out_dir>
"""
import sys, os, re
import pandas as pd
import pyhmmer
from pyhmmer.easel import SequenceFile, TextSequence, Alphabet

pdir, genes_csv, out = sys.argv[1:4]
os.makedirs(out, exist_ok=True)
alpha = Alphabet.amino()
EVAL = 1e-5
TOPN = 20


def load(path):
    with SequenceFile(path, digital=True, alphabet=alpha) as f:
        return list(f)


def txt(x):
    return x.decode() if isinstance(x, bytes) else (x or "")


def gene_of(seq):
    desc = txt(seq.description)
    m = re.search(r"GN=(\S+)", desc)
    return m.group(1) if m else None


def short_id(name, species):
    n = txt(name)
    if species == "smed":
        return n.split(":")[0]  # SMED30000001:pep -> SMED30000001
    return n.split("|")[1] if "|" in n else n


genes = pd.read_csv(genes_csv)
fam = dict(zip(genes.gene_symbol, genes.family))
human = load(os.path.join(pdir, "human.fa"))
hgene = {s.name: gene_of(s) for s in human}

queries = {}
for s in human:
    g = hgene[s.name]
    if g in fam and (g not in queries or len(s) > len(queries[g])):
        queries[g] = s
missing = sorted(set(fam) - set(queries))
print("human queries:", len(queries), "| not found in Swiss-Prot human:", missing, flush=True)
qlist = []
for g, s0 in queries.items():
    q = s0.copy()
    q.name = g  # name the copy by gene symbol; the human database keeps UniProt names
    qlist.append(q)

rows = []
for sp_name in ["smed", "schisto", "fly", "worm"]:
    target = load(os.path.join(pdir, f"{sp_name}.fa"))
    fwd = {}
    for hits in pyhmmer.phmmer(qlist, target, cpus=2, E=EVAL):
        qg = txt(hits.query.name)
        kept = [h for h in hits if h.included][:TOPN]
        fwd[qg] = [(h.name, h.evalue, h.score) for h in kept]
    hit_names = {n for v in fwd.values() for n, _, _ in v}
    tseqs = [s for s in target if s.name in hit_names]
    best_back = {}
    for hits in pyhmmer.phmmer(tseqs, human, cpus=2, E=EVAL):
        top = next((h for h in hits if h.included), None)
        best_back[hits.query.name] = hgene.get(top.name) if top else None
    for qg, v in fwd.items():
        for rank, (n, ev, sc) in enumerate(v, 1):
            bb = best_back.get(n)
            call = "ortholog" if bb == qg else ("family" if bb in fam and fam.get(bb) == fam[qg] else "other")
            rows.append(dict(species=sp_name, query_gene=qg, family=fam[qg], target=short_id(n, sp_name),
                             rank=rank, evalue=ev, score=sc, best_human_back=bb, call=call))
    print(sp_name, "forward hits:", len(hit_names), flush=True)

df = pd.DataFrame(rows)
df.to_csv(os.path.join(out, "ortholog_hits.csv"), index=False)
summ = (df[df.call == "ortholog"].groupby(["query_gene", "species"]).target.nunique()
        .unstack(fill_value=0).reindex(list(fam), fill_value=0))
summ.insert(0, "family", [fam[g] for g in summ.index])
summ.to_csv(os.path.join(out, "ortholog_copy_number.csv"))
print(summ.to_string())
