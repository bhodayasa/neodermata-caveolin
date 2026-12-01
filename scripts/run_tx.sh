#!/bin/bash
# Transcriptome caveolin scan for each staged Trinity assembly not yet done.
cd "$(dirname "$0")/.."
for f in ${TRINITY_DIR:-data/trinity}/*_trinity.fasta.gz; do
  sp=$(basename $f _trinity.fasta.gz)
  [ -f results/transcriptome_scan/TX_$sp.json ] && continue
  python3 -I scripts/11_genome_scan_hmm.py TX_$sp results/caveolin/caveolin.hmm data/proteomes/human.fa results/transcriptome_scan $f 2>&1 | tail -1
done
