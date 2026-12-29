# Shifting recombination maps reopen deep African origins

**Zenodo DOI (v2.0):** [10.5281/zenodo.25758557](https://doi.org/10.5281/zenodo.25758557)  

**Author:** R. Taylor (Independent Researcher)  
**ORCID:** [0009-0008-3130-7327](https://orcid.org/0009-0008-3130-7327)  
**Date:** December 2026  
**Version:** v2.0 (Paper 3.0)  
**Repository:** https://github.com/FloridaHurricane/african-deep-history-recombination-maps

Preprint, supplementary information, figures, results, and analysis code.

## Overview

Deeply diverged intervals in African genomes and short loci at which Africans and Neanderthals share unusually young common ancestors are both used to study deep human history. Both depend on recombination maps, linked selection, and how candidate segments are chosen.

From 114 phased long-read haplotypes, this study identifies 4,257 scanner-defined autosomal intervals (221.14 Mb; 80.9% shared between West and East African samples). Refitting three demographic model classes separately on each recombination map gives a clear lead for the split-and-rejoin model on a frozen modern map (distance 5.81 versus 11.07 and 12.94), but overlapping classes on a fully shifted map (16.73–18.68).

The study also examines the 141 loci (66 clusters) of a 2026 preprint proposing that an early modern-human lineage contributed to Neanderthals and supplied about 80% of later African ancestry, possibly from a West Asian core. These loci lie in low-recombination, constrained genomic regions. Simulations support gene flow from a modern-human lineage into Neanderthals around 300,000 years ago: the observed Neanderthal-to-Denisovan label ratio is 4.35, compared with 0.82–1.24 under zero gene flow. Several demographic scenarios produce overlapping ratios, however, and no tested model matches both the observed ratio and the locus density. The clusters therefore support early gene flow into Neanderthals but identify neither an 80% turnover of African ancestry nor a West Asian donor location.

## Documents

- [Main paper (16 pages)](Taylor_2026_African_History_Paper_3_0.pdf)
- [Supplementary Information (3 pages)](Taylor_2026_African_History_Paper_3_0_Supplement.pdf)

## Contents

- figures/ — Figures 1–5, plotted values (figure_values.json), and scenario labels (scenario_labels.json).
- data/reich_66_stress_test/ — Results of Tests A–D, derived metrics, bootstrap results, and Test D simulation parameters.
- data/previous/ — Results, plotted values, references, and manuscript text retained from the previous release, used to rebuild the combined paper.
- scripts/ — Figure and PDF build scripts, numerical verification, the manuscript template, and numbers.json and numbers_used.json, which record reported values and their sources.
- scripts/reich_66_stress_test/ — Empirical analysis, coalescent simulation, and bootstrap scripts for Tests A–D.

## Rebuilding the paper

Run from the repository root:

~~~bash
python -m pip install numpy scipy pandas matplotlib msprime pypdf
python scripts/figures.py
python scripts/build.py
python scripts/set_meta.py
python scripts/verify.py
~~~

PDF rendering uses headless Chrome or Chromium; set CHROME to specify another executable. Numerical verification uses Poppler's pdftotext and pdfinfo.

The bundled result files are sufficient to rebuild and check the paper. Rerunning the empirical analyses requires external genomic inputs and preprocessing modules that are not bundled here. Place them in inputs/, or point AFRICAN_HISTORY_INPUTS at the input directory. To rerun the analyses, copy the results from data/reich_66_stress_test/ into scripts/reich_66_stress_test/, because those scripts read and write results beside themselves. Raw simulation outputs are not bundled; rerun the simulation scripts to regenerate them. The previous release contains the earlier simulation and analysis code.

Public data sources are described in the paper and include HGSVC, 1000 Genomes, HGDP, and the Allen Ancient DNA Resource.

## Previous versions

- [Release v1.0](https://github.com/FloridaHurricane/african-deep-history-recombination-maps/releases/tag/v1.0): Taylor, R. (2026). *Recombination maps tip the balance between competing models of deep African history*. Zenodo. [10.5281/zenodo.25739593](https://doi.org/10.5281/zenodo.25739593).
- Earlier catalog: Taylor, R. (2026). *A Long-Read Catalog of Deeply Diverged African Haplotypes Constrains Pleistocene Human Demographic Models*. Zenodo. [10.5281/zenodo.25470161](https://doi.org/10.5281/zenodo.25470161).

## Open peer review

This is an unreviewed preprint. Comments, corrections, and independent reanalyses are welcome through [GitHub Issues](https://github.com/FloridaHurricane/african-deep-history-recombination-maps/issues).

## License

The manuscript, supplementary information, figures, and data are licensed under [Creative Commons Attribution 4.0 International (CC BY 4.0)](https://creativecommons.org/licenses/by/4.0/). The code is released under the MIT License. See [LICENSE](LICENSE).

## Citation

See [CITATION.cff](CITATION.cff). Please cite as:

> Taylor, R. (2026). *Shifting recombination maps reopen deep African origins*.
