"""Caveolin NJ tree including the best caveolin ORF from each transcriptome (script 11 output).

Adds, per transcriptome, the single best-scoring reverse-confirmed caveolin ORF (>= 100 aa when available)
to the reference set (script 10 alignment, unaligned), realigns with FAMSA, trims columns with >= 50% gaps,
builds an identity-distance NJ tree with 100 bootstraps, midpoint-rooted.
Usage: python -I 13_tree_with_transcriptomes.py <project_dir> <trinity_dir>
"""
import sys, json, gzip, glob, os
import pyfamsa
from Bio import SeqIO, Phylo
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
from Bio.Align import MultipleSeqAlignment
from Bio.Phylo.TreeConstruction import DistanceCalculator, DistanceTreeConstructor
from Bio.Phylo.Consensus import bootstrap_trees, get_support

P, T = sys.argv[1:3]
lines = [l.strip() for l in open(f"{P}/results/caveolin/caveolin_alignment.fasta")]
seqs = {n[1:]: s.replace("-", "") for n, s in zip(lines[0::2], lines[1::2])}
# thin redundant sets for readability: keep 3 per oyster / Macrostomum
for pre in ("crassostrea_gigas_", "macrostomum_lignano_"):
    ks = sorted(k for k in seqs if k.startswith(pre))
    for k in ks[3:]:
        del seqs[k]
for js in sorted(glob.glob(f"{P}/results/transcriptome_scan/TX_*.json")):
    d = json.load(open(js)); sp = d["label"][3:]
    hits = sorted([h for h in d["cav_hits"] if (h["back"] or "").startswith("CAV")], key=lambda h: h["E"])
    if not hits:
        continue
    wanted = {}
    for h in hits:
        c, f, p = h["orf"].rsplit(":", 2); wanted.setdefault(c, []).append((f, int(p), h["E"]))
    best = None
    with gzip.open(f"{T}/{sp}_trinity.fasta.gz", "rt") as fh:
        for r in SeqIO.parse(fh, "fasta"):
            if r.id not in wanted:
                continue
            for f, p, e in wanted[r.id]:
                s = r.seq.upper() if f[0] == "+" else r.seq.upper().reverse_complement()
                fr = int(f[1]); sub = s[fr:]; sub = sub[: len(sub) - len(sub) % 3]
                prot = str(sub.translate())[p:].split("*")[0].replace("X", "")
                key = (len(prot) >= 100, -e)
                if best is None or key > best[0]:
                    best = (key, prot)
    if best:
        seqs[f"TX_{sp}"] = best[1]
print("sequences in tree:", len(seqs))
msa = pyfamsa.Aligner(guide_tree="upgma").align([pyfamsa.Sequence(k.encode(), v.encode()) for k, v in seqs.items()])
names = [s.id.decode() for s in msa]; rows = [s.sequence.decode() for s in msa]
keep = [i for i in range(len(rows[0])) if sum(r[i] == "-" for r in rows) < 0.5 * len(rows)]
aln = MultipleSeqAlignment([SeqRecord(Seq("".join(r[i] for i in keep)), id=n) for n, r in zip(names, rows)])
with open(f"{P}/results/caveolin/caveolin_alignment_with_transcriptomes.fasta", "w") as fh:
    for n, r in zip(names, rows):
        fh.write(f">{n}\n{r}\n")
cons = DistanceTreeConstructor(DistanceCalculator("identity"), "nj")
tree = cons.build_tree(aln)
tree = get_support(tree, list(bootstrap_trees(aln, 100, cons)))
tree.root_at_midpoint()
Phylo.write(tree, f"{P}/results/caveolin/caveolin_nj_tree_with_transcriptomes.nwk", "newick")
print("trimmed columns:", len(keep))
Phylo.draw_ascii(tree)
