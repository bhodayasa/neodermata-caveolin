# neodermata-caveolin

Code and results for: **Loss of caveolin in parasitic flatworms (Neodermata)**.
Author: Yash Bhoda. Status: preprint in preparation.

## Main finding

Caveolin genes are present in every free-living flatworm tested, including *Bothrioplana semperi*
(the closest free-living relative of the parasitic flatworms) and the early-branching *Stenostomum*,
but not detected in any parasitic flatworm (Neodermata) tested, at both the predicted-protein and
whole-genome level. Flotillin and other conserved membrane genes are present in every parasite,
so the absence is not an artifact of incomplete data.

## What is in this repository

| Path | Contents |
| --- | --- |
| `scripts/01-06` | Planarian single-cell atlas analysis (GSE146685) and the original wound-induction hypothesis test (not preregistered) (negative result) |
| `scripts/07_caveolin_survey.py` | jackhmmer + reverse-check caveolin survey across 20 proteomes, with completeness controls |
| `scripts/08_genome_scan.py` | First-pass six-frame genome scan (phmmer queries) |
| `scripts/10_caveolin_hmm_tree.py` | Caveolin alignment (FAMSA), profile HMM, profile search, NJ tree |
| `scripts/11_genome_scan_hmm.py` | Chunked six-frame genome/transcriptome scan with the caveolin HMM and a flotillin control |
| `scripts/12_hit_origin.py` | Contamination check: closest known caveolin for each transcriptome hit |
| `scripts/13_tree_with_transcriptomes.py` | NJ tree including transcriptome caveolins (supplementary; low resolution) |
| `scripts/15_contamination_checks.py` | Percent identity (vs profile, crustacean and all other transcriptome caveolins) and GC checks for transcriptome hits |
| `scripts/16_max_sensitivity_scan.py` | High-sensitivity scan (ORFs >= 30 aa, relaxed filters) with top-10 hit tables; Drosophila negative control |
| `scripts/17_expression_robustness.py` | All five planarian caveolins by tissue; per-time-point sign test; library-size-adjusted logistic regression |
| `scripts/09_figures.py`, `scripts/14_figure_evidence.py` | Figures |
| `scripts/run_*.sh` | Batch runners used for the scans (set `DATA_DIR` to the folder of downloaded genomes and `TRINITY_DIR` to the Dryad Trinity assemblies; defaults `data/downloads`, `data/trinity`) |
| `results/` | Per-species tables (JSON/CSV), alignment, HMMs, trees |
| `figures/` | Figure PNG/PDF files |

## Inputs (all public; not redistributed here)

- WormBase ParaSite release WBPS19: protein and genome FASTA for 15 flatworms and *C. elegans*
- UniProt reference proteomes: UP000005640 (human, reviewed), UP000000803, UP000001940, UP000005408, UP000014760
- SIMRbase: *S. mediterranea* smed_20140614 proteins (SMED3 IDs)
- Dryad doi:10.5061/dryad.622q4: Trinity transcriptome assemblies (Laumer, Hejnol & Giribet 2015)
- GEO GSE146685: planarian regeneration single-cell atlas

Downloaded 30 Nov 2026. Put files under `data/` as named in each script's usage line.

## How to run

```
pip install -r requirements.txt
python -I scripts/07_caveolin_survey.py data/survey data/proteomes/human.fa data/proteomes/worm.fa data/proteomes/smed.fa results/caveolin
python -I scripts/10_caveolin_hmm_tree.py .
python -I scripts/11_genome_scan_hmm.py <label> results/caveolin/caveolin.hmm data/proteomes/human.fa results/genome_scan_hmm <genome.fa.gz> [more parts]
```

Tested with Python 3.13 and the versions pinned in `requirements.txt`.

## Notes and limitations

- E-values in chunked genome scans are computed per chunk of 1.5 million ORFs. This is more lenient
  than a whole-genome E-value, so it errs toward finding hits, not missing them.
- A transcriptome lacking a gene is weak evidence (the gene may not have been expressed); presence is strong evidence.
- The caveolin NJ tree does not resolve deep relationships and is not used for any claim.
- Not yet done (tools unavailable in the analysis environment): spliced protein-to-genome alignment, Pfam PF01146 search, BUSCO, maximum-likelihood gene tree.

## License

MIT (code). Input data remain under their original licenses.
