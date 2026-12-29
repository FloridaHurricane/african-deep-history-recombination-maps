# Supplementary Information

**Recombination maps tip the balance between competing models of deep African history**

R. Taylor (Independent Researcher). December 2026.

Contents: Table S1 (summary statistics, formulas and scaling SDs); Table S2 (software, seeds, refitting budgets and per-map refits); Table S3 (direct long-read Denisovan-matching rule and archaic nulls); Table S4 (recent West-to-East gene-flow sensitivity); Table S5 (chr10 Block D quality control); Table S6 (full literature comparison); Supplementary Note 1 (overlap with 66 African–Neanderthal clusters); full author lists for all references.

## Supplementary Methods

{{SUPPMETH}}

## Table S1. Summary statistics, formulas and scaling standard deviations

All seven statistics are computed identically on the real held-out (even-chromosome) catalog and on every simulation, after the same missingness, callability, positional ≥80-SNV window rule and clean filter. The distance between a simulated model and the real catalog is

D = sqrt( Σ_k ((s_k − r_k) / σ_k)² ),

summed over the seven statistics k, where s_k is the simulated value, r_k the real held-out value and σ_k a fixed scaling SD. Standardized errors z_k = (s_k − r_k)/σ_k with |z_k| > 2 are counted as misses. D is descriptive; no probability is attached to it.

| Statistic | Definition | Real held-out value | Scaling SD σ_k | Source of σ_k |
|---|---|---:|---:|---|
| Interval density (per Gb) | Number of intervals passing all filters divided by the nominal length of the tiles scored (number of tiles × 5 Mb), expressed per Gb. The denominator is nominal tile length, not callable length, in both real and simulated data. | {{R_density}} | {{SD_density}} | (1,712 − 1,571)/3.92 from the genome-wide 5 Mb block bootstrap |
| Mean interval span (kb) | Mean stitched span of passing intervals. | {{R_span}} | {{SD_span}} | (52.9 − 51.0)/3.92, genome-wide block bootstrap |
| High-B placement, Pyrho YRI | Median Pyrho YRI fine-scale rate across intervals in high-B sequence divided by the median of same-length background windows. | {{R_hbp}} | {{SD_hbp}} | (0.811 − 0.739)/3.92 |
| High-B placement, deCODE 2019 | As above on the deCODE 2019 map. | {{R_hbd}} | {{SD_hbd}} | (0.747 − 0.630)/3.92 |
| East sharing | Fraction of intervals carried by at least one West African and at least one East African (LWK or MKK) haplotype. | {{R_share}} | {{SD_share}} | (0.821 − 0.797)/3.92 |
| Inside-diversity ratio | (Σ π_in / Σ d_xy,AFR) over interval cores divided by the same ratio over matched control windows; π_in is diversity among carrier haplotypes and d_xy,AFR the divergence between carriers and other African haplotypes. | {{R_age}} | {{SD_age}} | held-out even-tile bootstrap 95% CI width / 3.92 |
| West-East/West-West double ratio | For intervals with ≥2 West and ≥1 East carrier: (Σ π_WE / Σ π_WW) inside interval cores divided by (Σ π_WE / Σ π_WW) in flanking background, where π_WE is mean pairwise difference between West and East carrier haplotypes and π_WW between West carrier haplotypes; sums are taken across intervals before the ratios are formed. Values above 1 mean that West–East carrier pairs differ more, relative to West–West pairs, inside intervals than in background. | {{R_we}} | {{SD_we}} | held-out even-tile bootstrap 95% CI width / 3.92 |

Scanner definitions used in the Methods (as implemented in the scanner code). Pairwise distance between two haplotypes in a 30 kb window is the proportion of differing sites among the filtered SNVs called in both. *Carrier group:* candidate groups are clusters formed by average-linkage (UPGMA) merging at heights ≤0.25 that contain 4–30 haplotypes, at least four of them African and at least 75% African; in each window the candidate maximizing d_xy × separation is kept. *Separation statistic (0.25 threshold):* the mean distance between carrier and non-carrier haplotypes (all 114 panel haplotypes outside the group, non-Africans included) minus the mean pairwise distance within the carrier group; a window is a hit only if this is at least 0.25. *Private-site reference panel:* a site counts as a shared private site for allele a if every called carrier haplotype carries a, at least 80% of all carrier haplotypes are called with a, and at most 5% of the called haplotypes outside the group, across the whole 114-haplotype panel, carry a; at least 18 such sites are required. *d_xy versus divergence:* d_xy is the mean carrier–non-carrier distance converted to differences per kb (mean distance × window SNV count / 30 kb) and must be at least 1.8 per kb; divergence is a unitless ratio, the mean carrier–non-carrier distance divided by the mean pairwise distance among the non-carrier haplotypes, and must be at least 1.8.

## Table S2. Software, seeds, refitting budgets and per-map refits

Software: Python 3.12.16, msprime 1.4.5, tskit 1.0.4, NumPy 2.5.5, SciPy 1.18.1, on one local 8-core computer. Generation time 29 years; mutation rate 1.25 × 10⁻⁸ per bp per generation; gene conversion 5 × 10⁻⁹ per bp with 300 bp mean tracts; phasing switch error 0.002.

Seeds. Each tile simulation's seed is a deterministic function of the replicate, the tile index and an analysis-specific offset recorded in the design file; for the per-map refits, seed = 1 + (7,919 × replicate + 104,729 × tile + offset) mod (2³¹ − 300,000), with offsets 8,100,000 (frozen sweep), 8,200,000 (shifted sweep), 8,300,003 (refinement) and 8,400,017 (held-out evaluation). Evaluation replicates use common random numbers: within a replicate, every model class on a given map receives the same seed on the same tile. The gene-flow sensitivity (Table S4) reuses the seeds of the zero-pulse published replay, and the archaic nulls (Table S3) reuse the original null seeds.

Refitting budgets. The blended-map fits (main text) used 24 Latin-hypercube draws per model on 36 odd-chromosome training tiles and 17 refinement candidates. The per-map refits below cover the three primary classes only (ghost-pulse C, structured-stem E, split-and-rejoin R), with 24 draws per class on 18 training tiles and 3 refinement candidates per class and map. Because of this budget difference, per-map distances are compared only across classes within a map and are never ranked against the blended-fit distances.

{{B1_TABLE}}

## Table S3. Direct long-read Denisovan-matching rule and archaic nulls

Rule, applied identically to the real 4,257-interval catalog and to every simulated null: an Africa-only interval (no carrier among the 70 non-African haplotypes) is Denisovan-matching if it carries at least five derived Denisovan-only alleles among its polarized diagnostic sites and more than twice as many Denisovan-only as Neanderthal-only alleles; the mirror rule defines Neanderthal-matching intervals. Diagnostic sites are capped at 12 per interval, of which at most 8 are transversions, with the same class definitions. Archaic branch parameters (Denisovan and Neanderthal split times, sample ages and sizes) are the same in all nulls.

{{B2_TABLE}}

## Table S4. Unrefitted published translations with recent West-to-East gene flow

Design: the three unrefitted translations (2020 ghost-pulse, 2023 structured-stem, 2025 split-and-rejoin) were re-run on the 255 held-out even-chromosome tiles under each recombination map with an added recent pulse from the West African deme into the Luhya-like East African deme only (12 of the 14 East African haplotypes; the 2 Maasai-like haplotypes receive none) at 120 generations (3.48 ka). Seeds equal those of the zero-pulse replay, and the zero-pulse 2025 translation was re-run as a reproduction check. Single replicate; close distances are not ranked.

{{B3_TABLE}}

## Table S5. chr10 Block D quality control

Block D: chr10:64,664,651–64,698,911 (GRCh38; chr10:66,424,408–66,458,668 on hg19), 34,260 bp.

| Check | Window or sample definition | Block D value | Comparison distribution |
|---|---|---|---|
| Local recombination, Pyrho YRI | Mean rate across the block | 0.182 cM/Mb | 25.2nd percentile of 13,374 same-length chr10 windows (median 0.458 cM/Mb) |
| Local recombination, deCODE 2019 | Mean rate across the block | 0.098 cM/Mb | 28.9th percentile of 13,256 chr10 windows (median 0.411 cM/Mb) |
| Tajima's D, all 1000 Genomes Africans | Block D exact window; 558 segregating sites | −0.918 | 26 flanking 10 kb windows in chr10:66.30–66.60 Mb (hg19): mean −1.251, range −2.044 to 0.239; 21 of 26 lower than the block |
| Tajima's D by group | Block D exact window | YRI −0.439; ESN −0.200; GWD −0.404; MSL −0.553; LWK 0.029; African non-carriers −1.628; non-Africans (EUR, EAS, SAS) −1.713 | Non-carriers are African haplotypes with <50% of the 145 Africa-private Block D markers |
| Read depth, 30× 1000 Genomes | Block/flank depth ratio; 8 homozygous carriers vs 9 non-carriers | 0.996 (SD 0.018) vs 1.000 (SD 0.027); Mann–Whitney p = 0.48 | Mean flank depth 31.9× in both groups; mean MAPQ in block 59.94 in both (p = 0.61) |
| HGDP carrier-site QC | Block D sites in HGDP carriers | Mean GQ 75.9; 98.5% of sites PASS; missingness 4.1% in carriers vs 2.5% in non-carriers | Depth-ratio bins 0.77–1.13; 0% segmental duplication; 0.47% simple repeat |
| Human–chimpanzee divergence | Aligned bases in block (34,091 bp) | d = 0.00974 per bp | ±100 kb flanks 0.01277; ±1 Mb flanks 0.01266 |

Block D carriers (≥80% of core markers): 1000 Genomes Africans 171 of 1,322 haplotypes; HGDP Africans 28 of 196 (Bantu Kenya 7/22, Yoruba 6/42, Mbuti 5/24, San 3/12, Biaka 3/38, Mandenka 3/42, Bantu South Africa 1/16); HGDP Middle Eastern 11 of 312; European, East Asian and South Asian 0 of 2,992. The lower local divergence (about 0.77× the flank value) is the reason that the molecular-clock split times are reported both calibrated by local human–chimpanzee divergence and uncalibrated.

## Table S6. Full comparison with 11 peer-reviewed studies, 2011–2026

The complete version of main-text Table 1, including each study's data and method and the points on which this study is consistent with it. "Qualified" never means refuted.

{{T1FULL}}

## Supplementary Note 1. Overlap with 66 African–Neanderthal clusters (descriptive)

{{SN1}}

## Full references

Formatted references with complete author lists are in references_full_author_lists.csv; the main-text reference list gives up to six authors followed by et al.
