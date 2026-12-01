"""Contamination check for transcriptome caveolin hits: which known caveolin is each hit closest to?

Each confirmed caveolin ORF from a transcriptome scan is searched (phmmer) against the reference caveolin
set (alignment from script 10: human, worm, oyster, annelid, Macrostomum, Schmidtea). A flatworm-derived
hit should match flatworm caveolins best; a contaminant would match its own lineage.
Usage: python -I 12_hit_origin.py <project_dir> <label> <transcriptome.fa.gz>
"""
import sys, json, gzip
import pyhmmer
from Bio import SeqIO
from pyhmmer.easel import TextSequence, Alphabet

P, label, tx = sys.argv[1:4]
A = Alphabet.amino()
d = json.load(open(f"{P}/results/transcriptome_scan/{label}.json"))
want = {}
for h in d["cav_hits"]:
    if h["back"] and h["back"].startswith("CAV"):
        contig, frame, pos = h["orf"].rsplit(":", 2)
        want.setdefault(contig, []).append((frame, int(pos), h["orf"]))
orfs = []
with gzip.open(tx, "rt") as fh:
    for rec in SeqIO.parse(fh, "fasta"):
        if rec.id not in want:
            continue
        s = rec.seq.upper()
        for frame, pos, name in want[rec.id]:
            seq = s if frame[0] == "+" else s.reverse_complement()
            f = int(frame[1]); sub = seq[f:]; sub = sub[: len(sub) - len(sub) % 3]
            prot = str(sub.translate())[pos:].split("*")[0].replace("X", "")
            orfs.append(TextSequence(name=name, sequence=prot).digitize(A))
ref = []
lines = [l.strip() for l in open(f"{P}/results/caveolin/caveolin_alignment.fasta")]
for n, s in zip(lines[0::2], lines[1::2]):
    ref.append(TextSequence(name=n[1:], sequence=s.replace("-", "")).digitize(A))
for hits in pyhmmer.phmmer(orfs, ref, cpus=2, E=1e-3):
    top = [(h.name if isinstance(h.name, str) else h.name.decode(), round(h.score, 1)) for h in list(hits)[:3]]
    q = hits.query.name if isinstance(hits.query.name, str) else hits.query.name.decode()
    print(q, "->", top)
