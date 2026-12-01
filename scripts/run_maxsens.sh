#!/bin/bash
cd "$(dirname "$0")/.."
U=${DATA_DIR:-data/downloads}; H=data/proteomes/human.fa; O=results/max_sensitivity
python3 -I scripts/16_max_sensitivity_scan.py gyrodactylus_salaris results/caveolin/caveolin.hmm $H $O $U/gyrodactylus_salaris.PRJNA244375.WBPS19.genomic.fa.gz | tail -1
python3 -I scripts/16_max_sensitivity_scan.py drosophila_melanogaster_NEG results/caveolin/caveolin.hmm $H $O $U/GCF_000001215.4_Release_6_plus_ISO1_MT_genomic.fna.gz | tail -1
python3 -I scripts/16_max_sensitivity_scan.py caenorhabditis_elegans_LOO results/caveolin/caveolin_no_celegans.hmm $H $O $U/caenorhabditis_elegans.PRJNA13758.WBPS19.genomic.fa.gz | tail -1
python3 -I scripts/16_max_sensitivity_scan.py echinococcus_multilocularis results/caveolin/caveolin.hmm $H $O $U/echinococcus_multilocularis.PRJEB122.WBPS19.genomic.fa.gz | tail -1
python3 -I scripts/16_max_sensitivity_scan.py schistosoma_mansoni results/caveolin/caveolin.hmm $H $O $U/schistosoma_mansoni.PRJEA36577.WBPS19.genomic.fa.gz | tail -1
