"""Caveolin alignment, profile HMM, profile search of all proteomes, and a neighbor-joining tree.

1. Collect caveolins that passed the reverse check (script 07) plus the 5 planarian SMED3 caveolins;
   drop exact duplicates; cap redundant transcript sets (Macrostomum, oyster) at 12 per species.
2. Align with FAMSA (pyfamsa), build a profile HMM (pyhmmer), save both.
3. hmmsearch every proteome in the survey folder; reverse-check hits against human (best hit CAV1-3).
4. NJ tree (identity distance, gap-trimmed columns) with 100 bootstrap replicates.
Usage: python -I 10_caveolin_hmm_tree.py <project_dir>
"""
import sys, os, re, glob, random
import pandas as pd, pyhmmer, pyfamsa
from pyhmmer.easel import SequenceFile, TextSequence, TextMSA, Alphabet
from Bio import SeqIO, Phylo
from Bio.Align import MultipleSeqAlignment
from Bio.SeqRecord import SeqRecord
from Bio.Seq import Seq
from Bio.Phylo.TreeConstruction import DistanceCalculator, DistanceTreeConstructor
from Bio.Phylo.Consensus import bootstrap_trees, get_support

P = sys.argv[1]
out = os.path.join(P, "results", "caveolin"); os.makedirs(out, exist_ok=True)
A = Alphabet.amino()
random.seed(1)


def txt(x):
    return x.decode() if isinstance(x, bytes) else (x or "")


cand = pd.read_csv(os.path.join(out, "caveolin_candidates.csv"))
cand = cand[cand.is_caveolin & (cand.species != "schmidtea_mediterranea")]  # use SMED3 set for planarian
seqs = {}
for sp, g in cand.groupby("species"):
    want = set(g.protein)
    recs = [r for r in SeqIO.parse(os.path.join(P, "data/survey", sp + ".fa"), "fasta") if r.id.split("|")[-1] in want or r.id in want]
    seen, kept = set(), []
    for r in sorted(recs, key=lambda r: -len(r.seq)):
        s = str(r.seq).replace("*", "")
        if s in seen or len(s) < 80:
            continue
        seen.add(s); kept.append((r.id, s))
    for i, (rid, s) in enumerate(kept[:12]):
        short = sp.replace("_OUTGROUP", "")
        seqs[f"{short}_{i+1}"] = s
for r in SeqIO.parse(os.path.join(P, "data/proteomes/smed.fa"), "fasta"):
    gid = r.id.split(":")[0]
    if gid in {"SMED30022151", "SMED30000881", "SMED30001542", "SMED30021874", "SMED30031305"}:
        seqs[f"schmidtea_mediterranea_{gid}"] = str(r.seq).replace("*", "")
print("sequences:", len(seqs), pd.Series([k.rsplit("_", 1)[0] for k in seqs]).value_counts().to_dict(), flush=True)

aligner = pyfamsa.Aligner(guide_tree="upgma")
msa = aligner.align([pyfamsa.Sequence(k.encode(), v.encode()) for k, v in seqs.items()])
names = [s.id.decode() for s in msa]; rows = [s.sequence.decode() for s in msa]
with open(os.path.join(out, "caveolin_alignment.fasta"), "w") as fh:
    for n, r in zip(names, rows):
        fh.write(f">{n}\n{r}\n")

tmsa = TextMSA(name=b"caveolin_flatworm_lophotrochozoa", sequences=[TextSequence(name=n.encode(), sequence=r) for n, r in zip(names, rows)])
dmsa = tmsa.digitize(A)
builder = pyhmmer.plan7.Builder(A); bg = pyhmmer.plan7.Background(A)
hmm, _, _ = builder.build_msa(dmsa, bg)
with open(os.path.join(out, "caveolin.hmm"), "wb") as fh:
    hmm.write(fh)
print("HMM length:", hmm.M, flush=True)

# profile search of all proteomes
with SequenceFile(os.path.join(P, "data/proteomes/human.fa"), digital=True, alphabet=A) as f:
    human = list(f)
hg = {txt(s.name): (re.search(r"GN=(\S+)", txt(s.description)) or [None, None])[1] for s in human}
rows_out = []
for p in sorted(glob.glob(os.path.join(P, "data/survey", "*.fa"))):
    sp = os.path.basename(p)[:-3]
    with SequenceFile(p, digital=True, alphabet=A) as f:
        db = list(f)
    hits = next(iter(pyhmmer.hmmsearch([hmm], db, cpus=2, E=10.0)))
    allh = list(hits)
    inc = [h for h in allh if h.evalue <= 1e-3]
    byname = {txt(s.name): s for s in db}
    back = {}
    if inc:
        for bh in pyhmmer.phmmer([byname[txt(h.name)] for h in inc], human, cpus=2, E=1e-3):
            top = next((x for x in bh if x.included), None)
            back[txt(bh.query.name)] = hg.get(txt(top.name)) if top else None
    ncav = sum(1 for h in inc if re.match(r"^CAV\d$", back.get(txt(h.name)) or ""))
    best = min((h.evalue for h in allh), default=None)
    rows_out.append(dict(species=sp, hits_E_le_1e3=len(inc), confirmed_caveolins=ncav,
                         best_evalue_any_hit=best, best_score=max((h.score for h in allh), default=None)))
res = pd.DataFrame(rows_out)
res.to_csv(os.path.join(out, "hmm_profile_search.csv"), index=False)
print(res.to_string(index=False), flush=True)

# NJ tree on gap-trimmed columns (keep columns with <50% gaps)
L = len(rows[0])
keep = [i for i in range(L) if sum(r[i] == "-" for r in rows) < 0.5 * len(rows)]
trim = MultipleSeqAlignment([SeqRecord(Seq("".join(r[i] for i in keep)), id=n) for n, r in zip(names, rows)])
calc = DistanceCalculator("identity"); cons = DistanceTreeConstructor(calc, "nj")
tree = cons.build_tree(trim)
boots = list(bootstrap_trees(trim, 100, cons))
tree = get_support(tree, boots)
tree.root_at_midpoint()
Phylo.write(tree, os.path.join(out, "caveolin_nj_tree.nwk"), "newick")
print("trimmed columns:", len(keep), "| tree written", flush=True)
