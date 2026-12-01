#!/bin/bash
# Runs the HMM genome scan for each species named on the command line whose genome is staged and not yet done.
# Usage: bash run_scans.sh <hmm> species1 species2 ...
cd "$(dirname "$0")/.."
U=${DATA_DIR:-data/downloads}
HMM=$1; shift
for sp in "$@"; do
  [ -f results/genome_scan_hmm/$sp.json ] && { echo "$sp done already"; continue; }
  files=$(ls $U/${sp}.*.genomic*.fa.gz 2>/dev/null)
  [ -z "$files" ] && { echo "$sp: no genome staged"; continue; }
  python3 -I scripts/11_genome_scan_hmm.py $sp $HMM data/proteomes/human.fa results/genome_scan_hmm $files 2>&1 | tail -1
done
