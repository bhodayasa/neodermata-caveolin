"""Chunked six-frame genome scan with the caveolin profile HMM (script 10) plus a flotillin control.

Accepts one or more genome files (parts of one assembly are pooled). ORFs >= 40 aa, stop to stop,
are searched in chunks of 1.5 million with hmmsearch (caveolin.hmm) and phmmer (human FLOT1).
Hits at E <= 1e-3 are reverse-checked against the human proteome.
Usage: python -I 11_genome_scan_hmm.py <label> <hmm> <human.fa> <out_dir> <genome.fa.gz> [more parts...]
"""
import sys, gzip, re, os, json
import pyhmmer
from Bio import SeqIO
from pyhmmer.easel import TextSequence, SequenceFile, Alphabet

label, hmm_path, human_fa, out_dir = sys.argv[1:5]
parts = sys.argv[5:]
A = Alphabet.amino()
CHUNK = 1_500_000


def txt(x):
    return x.decode() if isinstance(x, bytes) else (x or "")


with pyhmmer.plan7.HMMFile(hmm_path) as f:
    hmm = f.read()
with SequenceFile(human_fa, digital=True, alphabet=A) as f:
    human = list(f)
hg = {txt(s.name): (re.search(r"GN=(\S+)", txt(s.description)) or [None, None])[1] for s in human}
flot = [s.copy() for s in human if hg[txt(s.name)] == "FLOT1"][:1]
flot[0].name = "FLOT1"

stats = dict(label=label, bp=0, orfs=0, cav_hits=[], cav_best_E=None, flot_confirmed=0)


def orfs_iter():
    for p in parts:
        with gzip.open(p, "rt") as fh:
            for rec in SeqIO.parse(fh, "fasta"):
                s = rec.seq.upper(); stats["bp"] += len(s)
                for strand, seq in (("+", s), ("-", s.reverse_complement())):
                    for fr in range(3):
                        sub = seq[fr:]; sub = sub[: len(sub) - len(sub) % 3]
                        pos = 0
                        for piece in str(sub.translate()).split("*"):
                            if len(piece) >= 40 and piece.count("X") < 0.2 * len(piece):
                                yield f"{rec.id}:{strand}{fr}:{pos}", piece.replace("X", "")
                            pos += len(piece) + 1


def process(chunk):
    stats["orfs"] += len(chunk)
    db = [TextSequence(name=n, sequence=s).digitize(A) for n, s in chunk]
    byname = {txt(s.name): s for s in db}
    hits = next(iter(pyhmmer.hmmsearch([hmm], db, cpus=2, E=10.0)))
    for h in hits:
        e = h.evalue * 1.0  # per-chunk E-value; reported as such
        if stats["cav_best_E"] is None or e < stats["cav_best_E"]:
            stats["cav_best_E"] = e
        if e <= 1e-3:
            bh = next(iter(pyhmmer.phmmer([byname[txt(h.name)]], human, cpus=2, E=1e-3)))
            top = next((x for x in bh if x.included), None)
            stats["cav_hits"].append(dict(orf=txt(h.name), E=e, back=hg.get(txt(top.name)) if top else None))
    fh_ = next(iter(pyhmmer.phmmer(flot, db, cpus=2, E=1e-10)))
    inc = [h for h in fh_ if h.included]
    if inc:
        for bh in pyhmmer.phmmer([byname[txt(h.name)] for h in inc], human, cpus=2, E=1e-3):
            top = next((x for x in bh if x.included), None)
            if top and re.match(r"^FLOT[12]$", hg.get(txt(top.name)) or ""):
                stats["flot_confirmed"] += 1
    print(f"{label}: {stats['orfs']:,} ORFs searched", flush=True)


chunk = []
for item in orfs_iter():
    chunk.append(item)
    if len(chunk) >= CHUNK:
        process(chunk); chunk = []
if chunk:
    process(chunk)
stats["cav_confirmed"] = sum(1 for h in stats["cav_hits"] if re.match(r"^CAV\d$", h["back"] or ""))
os.makedirs(out_dir, exist_ok=True)
json.dump(stats, open(os.path.join(out_dir, f"{label}.json"), "w"), indent=1, default=float)
print(json.dumps({k: v for k, v in stats.items() if k != "cav_hits"}, default=float),
      "| caveolin hits E<=1e-3:", len(stats["cav_hits"]))
