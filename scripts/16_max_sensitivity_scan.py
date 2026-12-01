"""Maximum-sensitivity six-frame scan with a top-hit table (referee request: fragment sensitivity and a null).

Differences from script 11: ORFs >= 30 aa (to keep short exon-sized pieces); hmmsearch with acceleration filters relaxed (F1 = 0.1, F2 = 0.01, F3 = 1e-3, about 5-100x default) and
no bias filter; the 10 best-scoring ORFs per genome are kept
whatever their E-value, each with bit score, E-value (per chunk), profile coverage (HMM positions spanned)
and its best human reverse hit at E <= 10 (so weak hits are still labelled).
Usage: python -I 16_max_sensitivity_scan.py <label> <hmm> <human.fa> <out_dir> <genome.fa.gz> [more parts]
"""
import sys, gzip, re, os, json, heapq
import pyhmmer
from Bio import SeqIO
from pyhmmer.easel import TextSequence, SequenceFile, Alphabet

label, hmm_path, human_fa, out_dir = sys.argv[1:5]
parts = sys.argv[5:]
A = Alphabet.amino(); CHUNK = 1_500_000; MINLEN = 30; TOP = 10


def txt(x):
    return x.decode() if isinstance(x, bytes) else (x or "")


with pyhmmer.plan7.HMMFile(hmm_path) as f:
    hmm = f.read()
with SequenceFile(human_fa, digital=True, alphabet=A) as f:
    human = list(f)
hg = {txt(s.name): (re.search(r"GN=(\S+)", txt(s.description)) or [None, None])[1] for s in human}
top, n_orfs, bp = [], 0, 0


def orfs():
    global bp
    for p in parts:
        with gzip.open(p, "rt") as fh:
            for rec in SeqIO.parse(fh, "fasta"):
                s = rec.seq.upper(); bp += len(s)
                for strand, seq in (("+", s), ("-", s.reverse_complement())):
                    for fr in range(3):
                        sub = seq[fr:]; sub = sub[: len(sub) - len(sub) % 3]; pos = 0
                        for piece in str(sub.translate()).split("*"):
                            if len(piece) >= MINLEN and piece.count("X") < 0.2 * len(piece):
                                yield f"{rec.id}:{strand}{fr}:{pos}", piece.replace("X", "")
                            pos += len(piece) + 1


def run(chunk):
    global n_orfs
    n_orfs += len(chunk)
    db = [TextSequence(name=n, sequence=s).digitize(A) for n, s in chunk]
    hits = next(iter(pyhmmer.hmmsearch([hmm], db, cpus=2, E=1000, F1=0.1, F2=0.01, F3=1e-3, bias_filter=False)))
    for h in hits:
        dom = max(h.domains, key=lambda d: d.score)
        cov = dom.alignment.hmm_to - dom.alignment.hmm_from + 1
        item = (h.score, txt(h.name), h.evalue, cov, db[[txt(x.name) for x in db].index(txt(h.name))] if False else None)
        heapq.heappush(top, (h.score, txt(h.name), h.evalue, cov))
        if len(top) > TOP:
            heapq.heappop(top)
    # keep sequences of current top hits for reverse search
    names = {t[1] for t in top}
    for s in db:
        if txt(s.name) in names:
            keep[txt(s.name)] = s
    print(f"{label}: {n_orfs:,} ORFs", flush=True)


keep, chunk = {}, []
for item in orfs():
    chunk.append(item)
    if len(chunk) >= CHUNK:
        run(chunk); chunk = []
if chunk:
    run(chunk)
best = sorted(top, reverse=True)
seqs = [keep[n] for _, n, _, _ in best if n in keep]
back = {}
for bh in pyhmmer.phmmer(seqs, human, cpus=2, E=10):
    tp = next(iter(bh), None)
    back[txt(bh.query.name)] = (hg.get(txt(tp.name)), tp.evalue) if tp else (None, None)
rows = [dict(orf=n, score=round(sc, 1), E_chunk=e, hmm_coverage=cov, best_human=back.get(n, (None, None))[0],
             best_human_E=back.get(n, (None, None))[1]) for sc, n, e, cov in best]
os.makedirs(out_dir, exist_ok=True)
json.dump(dict(label=label, bp=bp, orfs=n_orfs, hmm_length=hmm.M, top=rows), open(f"{out_dir}/{label}.json", "w"), indent=1, default=float)
print(json.dumps(dict(label=label, bp=bp, orfs=n_orfs)))
for r in rows:
    print(r)
