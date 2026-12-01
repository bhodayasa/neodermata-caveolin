#!/bin/bash
cd "$(dirname "$0")/.."
U=${DATA_DIR:-data/downloads}
H=data/proteomes/human.fa; O=results/genome_scan_hmm
python3 -I scripts/11_genome_scan_hmm.py opisthorchis_viverrini results/caveolin/caveolin.hmm $H $O $U/opisthorchis_viverrini.PRJNA222628.WBPS19.genomic.fa.gz | tail -1
python3 -I scripts/11_genome_scan_hmm.py fasciola_hepatica results/caveolin/caveolin.hmm $H $O $U/fasciola_split/fasciola_hepatica.part1.genomic.fa.gz $U/fasciola_split/fasciola_hepatica.part2.genomic.fa.gz | tail -1
python3 -I scripts/11_genome_scan_hmm.py schmidtea_mediterranea_LOO results/caveolin/caveolin_no_schmidtea.hmm $H $O $U/schmidtea_mediterranea.PRJNA12585.WBPS19.genomic.fa.gz | tail -1
