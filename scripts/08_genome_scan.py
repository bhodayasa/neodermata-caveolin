"""Gene-prediction-independent check: search a genome's six-frame translation for caveolins.

ORFs = stop-to-stop segments >= 40 aa in all six frames. Queries: caveolins from several species plus
human FLOT1/FLOT2 as a positive control. Each ORF hit is reverse-searched against the human proteome.
Usage: python -I 08_genome_scan.py <genome.fa.gz> <queries.fa> <human.fa> <out.csv>
"""
import sys, gzip, re
import pandas as pd, pyhmmer
from Bio import SeqIO
from Bio.Seq import Seq
from pyhmmer.easel import TextSequence, SequenceFile, Alphabet

genome, qpath, human_fa, out = sys.argv[1:5]
A = Alphabet.amino()
MINLEN = 40


def txt(x):
    return x.decode() if isinstance(x, bytes) else (x or "")


orfs, total_bp = [], 0
with gzip.open(genome, "rt") as fh:
    for rec in SeqIO.parse(fh, "fasta"):
        s = rec.seq.upper()
        total_bp += len(s)
        for strand, seq in (("+", s), ("-", s.reverse_complement())):
            for f in range(3):
                sub = seq[f:]
                sub = sub[: len(sub) - len(sub) % 3]
                prot = str(sub.translate())
                pos = 0
                for piece in prot.split("*"):
                    if len(piece) >= MINLEN and piece.count("X") < 0.2 * len(piece):
                        nm = f"{rec.id}:{strand}{f}:{pos}"
                        orfs.append(TextSequence(name=nm, sequence=piece.replace("X", "")).digitize(A))
                    pos += len(piece) + 1
print("genome bp:", total_bp, "| ORFs >=40 aa:", len(orfs), flush=True)

with SequenceFile(qpath, digital=True, alphabet=A) as f:
    queries = list(f)
with SequenceFile(human_fa, digital=True, alphabet=A) as f:
    human = list(f)
hg = {txt(s.name): (re.search(r"GN=(\S+)", txt(s.description)) or [None, None])[1] for s in human}

hits_rows, names = [], {}
for hits in pyhmmer.phmmer(queries, orfs, cpus=2, E=1e-3):
    for h in hits:
        if h.included:
            hits_rows.append(dict(query=txt(hits.query.name), orf=txt(h.name), evalue=h.evalue, score=h.score))
orf_by = {txt(o.name): o for o in orfs}
cand = sorted({r["orf"] for r in hits_rows})
back = {}
if cand:
    for hits in pyhmmer.phmmer([orf_by[c] for c in cand], human, cpus=2, E=1e-3):
        top = next((h for h in hits if h.included), None)
        back[txt(hits.query.name)] = hg.get(txt(top.name)) if top else None
df = pd.DataFrame(hits_rows, columns=["query", "orf", "evalue", "score"])
df["best_human_back"] = df.orf.map(back)
df.to_csv(out, index=False)
q_is_cav = df["query"].str.contains("CAV|cav|SMED|crassostrea|capitella", regex=True)
print("caveolin-query ORF hits:", int(q_is_cav.sum()),
      "| of which reverse-hit a human CAV:", int(df[q_is_cav].best_human_back.fillna("").str.match(r"^CAV\d$").sum()))
print("FLOT-query ORF hits reverse-hitting FLOT1/2:",
      int(df[df["query"].str.startswith("FLOT")].best_human_back.fillna("").str.match(r"^FLOT[12]$").sum()))
print(df.sort_values("evalue").head(15).to_string(index=False))
