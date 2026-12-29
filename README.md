# Recombination maps tip the balance between competing models of deep African history

**Author:** R. Taylor (Independent Researcher)  
**ORCID:** [0009-0008-3130-7327](https://orcid.org/0009-0008-3130-7327)  
**Date:** December 2026  
**Version:** v1.0  
**Repository:** https://github.com/FloridaHurricane/african-deep-history-recombination-maps

Preprint, supplementary information, figures, result tables, and analysis code.

## Overview

Deeply diverged intervals in African genomes are used to test competing histories of human origins, including a pulse of gene flow from an unsampled "ghost" population, a long-lived and weakly structured ancestral stem, and a deep split followed by an approximately 80/20 rejoining. This study asks how far summaries of those intervals, measured in present-day genomes, can separate these histories.

Phased long-read genomes yield a catalog of **4,257 scanner-defined deeply diverged autosomal intervals** (221.14 Mb; 80.9% shared between sampled West and East African haplotypes), including the 34,260 bp chr10 Block D segment. Alleles marking these intervals occur in every sampled African group and in 91 of 94 ancient African genomes, without robust enrichment above matched controls.

Three methodological traps shape the apparent signal:

1. **Recombination maps.** Which demographic model fits best depends on the recombination map. Refitting three model classes separately on each map, with evaluation on fully held-out chromosomes, gives a clear split-and-rejoin lead on the frozen map (distance 5.81 versus 11.07 and 12.94) but overlapping classes on the shifted map (16.73–18.68).
2. **Search filters and matched controls.** A gene-density placement gradient and an apparent depletion in archaic-ancestry deserts disappear once matched controls are used. Only a depletion of constrained sequence remains, and its cause is unresolved.
3. **Denisovan-matching ascertainment.** Selecting segments for Denisovan-matching alleles reproduces a substantial fraction of the Denisovan-matching signal in simulations with zero archaic gene flow into Africa. Applied directly to the long-read catalog, the rule flags 25 intervals (8.0 per 1,000 eligible), within the range of a refitted near-80/20 null (3.3–9.8 per 1,000).

**Conclusion.** Living African DNA supports deep, connected ancestral structure within Africa, but tract summaries from present-day genomes alone cannot crown the 80/20 split-and-rejoin model, or any single rival, as settled while recombination-map turnover is uncertain. The study does not establish or rule out any published model and does not show Denisovan ancestry in Africa.

## Documents

- [Main paper (19 pages)](Taylor_2026_African_History_Main_Paper.pdf) — [`Taylor_2026_African_History_Main_Paper.pdf`](Taylor_2026_African_History_Main_Paper.pdf); source text in [`manuscript.md`](manuscript.md).
- [Supplementary Information (8 pages)](Taylor_2026_African_History_Supplement.pdf) — [`Taylor_2026_African_History_Supplement.pdf`](Taylor_2026_African_History_Supplement.pdf); source text in [`Supplementary_Information_R_Taylor.md`](Supplementary_Information_R_Taylor.md).

## Contents

- `figures/` — Figures 1–5 (`fig1.png`–`fig5.png`) and `figure_values.json`, the plotted values.
- `tables/` — Table 1 (comparison with studies from 2011–2026), Table 2 (verified metrics), and `tables/supplement/references_full_author_lists.csv`.
- `results/` — per-map refit results (`b1_per_map_refit.json`), the direct Denisovan-matching rule (`b2_direct_denisovan_rule.json`), the recent West-to-East gene-flow sensitivity analysis (`b3_geneflow_sensitivity.json`), chr10 Block D quality control (`blockD_qc.json`), and formatted references.
- `scripts/` — simulation, scoring, surrogate-fitting, design, analysis, figure, table, supplement, and PDF build scripts, plus `scripts/si_sources/`.

## Reproducing the analyses

All analyses use public data, as described in Section 4.1 of the main paper (HGSVC, 1000 Genomes, HGDP, and the Allen Ancient DNA Resource).

The result files in `results/`, the tables, and `figures/figure_values.json` are included, so every number reported in the paper can be checked directly against them. The build scripts regenerate the figures, tables, supplement, and PDFs from those files:

```bash
python -m pip install numpy scipy pandas matplotlib markdown
python scripts/build_figures.py
python scripts/build_tables.py
python scripts/build_si.py
python scripts/build_pdf.py
```

PDF rendering uses headless Chrome or Chromium. The simulation and scoring scripts (`sim_core.py`, `score_core.py`, `surrogate_core.py`, `designs_core.py`, and the `b1`/`b2`/`b3` scripts) read intermediate inputs produced by earlier analysis steps. Those inputs are not bundled here. Point the scripts at a directory that contains them by setting `AFRICAN_HISTORY_INPUTS` (default: `inputs/` in the repository root). Paths are resolved relative to the repository root, and intermediate files are written to `_scratch/`.

The earlier 4,257-interval catalog release remains available for provenance: Taylor, R. (2026). *A Long-Read Catalog of Deeply Diverged African Haplotypes Constrains Pleistocene Human Demographic Models*. Zenodo. https://doi.org/10.5281/zenodo.25470161

## Open peer review

This is an unreviewed preprint. Comments, corrections, and independent reanalyses are welcome through [GitHub Issues](https://github.com/FloridaHurricane/african-deep-history-recombination-maps/issues).

## License

The manuscript, supplementary information, figures, and tables are licensed under [Creative Commons Attribution 4.0 International (CC BY 4.0)](https://creativecommons.org/licenses/by/4.0/). The code is released under the MIT License. See [`LICENSE`](LICENSE).

## Citation

See [`CITATION.cff`](CITATION.cff). Please cite as:

> Taylor, R. (2026). *Recombination maps tip the balance between competing models of deep African history*.
