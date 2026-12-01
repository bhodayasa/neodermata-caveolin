"""Contamination checks for transcriptome caveolin hits, saved to a results table.

For each reverse-confirmed caveolin ORF in the named transcriptomes:
- percent identity (local BLOSUM62 alignment, identities / aligned positions) to every reference caveolin
  in the script-10 alignment; reports the top 3 by identity and the best crustacean caveolin
- GC content of the contig, and the median and 5th-95th percentile GC of all contigs >= 500 nt
Reference set: results/caveolin/reference_caveolins_extended.fasta if present (profile caveolins + crustacean
caveolins from Hyalella azteca and Daphnia magna + the best caveolin ORF of every other transcriptome, which
also serves as an all-vs-all check for cross-library contamination); otherwise the script-10 alignment.
Usage: python -I 15_contamination_checks.py <project_dir> <trinity_dir> <out.csv> Species1 [Species2 ...]
"""
import sys, json, gzip, statistics
import pandas as pd
from Bio import SeqIO
from Bio.Align import PairwiseAligner, substitution_matrices

P, T, out = sys.argv[1:4]
species = sys.argv[4:]
import os
ext = f"{P}/results/caveolin/reference_caveolins_extended.fasta"
src = ext if os.path.exists(ext) else f"{P}/results/caveolin/caveolin_alignment.fasta"
lines = [l.strip() for l in open(src)]
ref = {n[1:]: s.replace("-", "") for n, s in zip(lines[0::2], lines[1::2])}
al = PairwiseAligner(); al.mode = "local"
al.substitution_matrix = substitution_matrices.load("BLOSUM62"); al.open_gap_score = -10; al.extend_gap_score = -0.5


def identity(q, r):
    a = al.align(q, r)[0]; i = L = 0
    for (qa, qb), (ra, rb) in zip(*a.aligned):
        for k in range(qb - qa):
            L += 1; i += q[qa + k] == r[ra + k]
    return 100 * i / max(L, 1), L


def gc(s):
    s = s.upper(); return 100 * (s.count("G") + s.count("C")) / len(s)


rows = []
for sp in species:
    d = json.load(open(f"{P}/results/transcriptome_scan/TX_{sp}.json"))
    want = {}
    for h in d["cav_hits"]:
        if (h["back"] or "").startswith("CAV"):
            c, f, p = h["orf"].rsplit(":", 2); want.setdefault(c, []).append((f, int(p), h["E"]))
    all_gc = []
    with gzip.open(f"{T}/{sp}_trinity.fasta.gz", "rt") as fh:
        for r in SeqIO.parse(fh, "fasta"):
            s = str(r.seq)
            if len(s) >= 500:
                all_gc.append(gc(s))
            if r.id in want:
                for f, p, e in want[r.id]:
                    seq = r.seq.upper() if f[0] == "+" else r.seq.upper().reverse_complement()
                    fr = int(f[1]); sub = seq[fr:]; sub = sub[: len(sub) - len(sub) % 3]
                    prot = str(sub.translate())[p:].split("*")[0].replace("X", "")
                    ids = sorted(((*identity(prot, rs), rn) for rn, rs in ref.items()), reverse=True)[:3]
                    crus = max((*identity(prot, rs), rn) for rn, rs in ref.items() if rn.startswith(("hyalella", "daphnia")))
                    rows.append(dict(species=sp, orf=f"{r.id}:{f}:{p}", E=e, orf_len=len(prot), contig_gc=round(gc(s), 1),
                                     **{f"top{i+1}": f"{n} ({pid:.1f}% over {L} aa)" for i, (pid, L, n) in enumerate(ids)},
                                     best_crustacean=f"{crus[2]} ({crus[0]:.1f}% over {crus[1]} aa)"))
    q = statistics.quantiles(all_gc, n=20)
    for r_ in rows:
        if r_["species"] == sp:
            r_.update(tx_gc_median=round(statistics.median(all_gc), 1), tx_gc_p5=round(q[0], 1), tx_gc_p95=round(q[-1], 1))
df = pd.DataFrame(rows)
df.to_csv(out, index=False)
pd.set_option("display.width", 250); pd.set_option("display.max_colwidth", 60)
print(df.to_string(index=False))
