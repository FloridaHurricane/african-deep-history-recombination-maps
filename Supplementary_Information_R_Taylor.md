# Supplementary Information

**Recombination maps tip the balance between competing models of deep African history**

R. Taylor (Independent Researcher). December 2026.

Contents: Table S1 (summary statistics, formulas and scaling SDs); Table S2 (software, seeds, refitting budgets and per-map refits); Table S3 (direct long-read Denisovan-matching rule and archaic nulls); Table S4 (recent West-to-East gene-flow sensitivity); Table S5 (chr10 Block D quality control); Table S6 (full literature comparison); Supplementary Note 1 (overlap with 66 African–Neanderthal clusters); full author lists for all references.

## Supplementary Methods

**Demographic translations and refitted models (full parameters).** All demographic simulations used msprime with the 114-haplotype panel, a generation time of 29 years, gene conversion, phasing switch errors, and empirical missingness and callability applied before a missing-aware scanner. Translations (no refitting; 1,530 design–tile jobs on 255 held-out even-chromosome tiles; one replicate per model and map) were as follows. For 2020, I used a ghost split at 625 ka and an 11% pulse at 43 ka with a ghost population size of 25,000; because the translated West–East split (60 ka) predates the pulse, the pulse was applied to the West African deme. For 2023, I used the continuous-migration best fit (stem split 1,223,072 years, stem migration 6.263 × 10⁻⁵, sizes as published), with stem migration ending at 134.2 ka instead of 5 ka and omitting the 550 ka size change and the alternative merger model. For 2025, I used a split at 1.5 Ma, rejoining at 300 ka with 20% minority contribution, an assumed bottleneck of 3,000 for 125 ka and an assumed minority size of 30,000. The recent scaffold, where unspecified, used an African size of 20,000, an East/West size ratio of 0.8, a West–East split at 60 ka, West–East migration of 10⁻⁴, a mutation rate of 1.25 × 10⁻⁸, and zero recent West-to-East (Luhya and Maasai) transfer. Refitted models (ghost-pulse, structured-stem and split-and-rejoin classes plus one alternative each for the latter two) used 24 Latin-hypercube draws per model on 36 odd-chromosome training tiles, quadratic ridge surrogates optimized by differential evolution, and 17 refinement candidates. They were evaluated on all 255 even-chromosome tiles with three replicates on the blended map and one on each unblended map (6,375 tile simulations). East sharing is the fraction of intervals carried by both West and East African haplotypes. Interval density is per nominal tile length (5 Mb per tile). Standardized errors use fixed scaling standard deviations recorded with the result files, and distances are descriptive.

**Prospective ancient-DNA checklist.** A prospective checklist of sites that ancient-DNA or palaeoproteomic studies could test covers the union of 34 Denisovan-matching stretches and 33 stretches that were at least 90% intact in an earlier phase (54 unique targets). It lists 4,380 diagnostic SNVs that pass quality filters, with hg19 and hg38 coordinates and damage classes. It predates the final 4,257-interval catalog, has not been reconciled with it, and will be archived separately for provenance.

## Table S1. Summary statistics, formulas and scaling standard deviations

All seven statistics are computed identically on the real held-out (even-chromosome) catalog and on every simulation, after the same missingness, callability, positional ≥80-SNV window rule and clean filter. The distance between a simulated model and the real catalog is

D = sqrt( Σ_k ((s_k − r_k) / σ_k)² ),

summed over the seven statistics k, where s_k is the simulated value, r_k the real held-out value and σ_k a fixed scaling SD. Standardized errors z_k = (s_k − r_k)/σ_k with |z_k| > 2 are counted as misses. D is descriptive; no probability is attached to it.

| Statistic | Definition | Real held-out value | Scaling SD σ_k | Source of σ_k |
|---|---|---:|---:|---|
| Interval density (per Gb) | Number of intervals passing all filters divided by the nominal length of the tiles scored (number of tiles × 5 Mb), expressed per Gb. The denominator is nominal tile length, not callable length, in both real and simulated data. | 1,712.2 | 36.0 | (1,712 − 1,571)/3.92 from the genome-wide 5 Mb block bootstrap |
| Mean interval span (kb) | Mean stitched span of passing intervals. | 52.89 | 0.485 | (52.9 − 51.0)/3.92, genome-wide block bootstrap |
| High-B placement, Pyrho YRI | Median Pyrho YRI fine-scale rate across intervals in high-B sequence divided by the median of same-length background windows. | 0.783 | 0.0184 | (0.811 − 0.739)/3.92 |
| High-B placement, deCODE 2019 | As above on the deCODE 2019 map. | 0.691 | 0.0298 | (0.747 − 0.630)/3.92 |
| East sharing | Fraction of intervals carried by at least one West African and at least one East African (LWK or MKK) haplotype. | 0.822 | 0.0061 | (0.821 − 0.797)/3.92 |
| Inside-diversity ratio | (Σ π_in / Σ d_xy,AFR) over interval cores divided by the same ratio over matched control windows; π_in is diversity among carrier haplotypes and d_xy,AFR the divergence between carriers and other African haplotypes. | 0.428 | 0.0134 | held-out even-tile bootstrap 95% CI width / 3.92 |
| West-East/West-West double ratio | For intervals with ≥2 West and ≥1 East carrier: (Σ π_WE / Σ π_WW) inside interval cores divided by (Σ π_WE / Σ π_WW) in flanking background, where π_WE is mean pairwise difference between West and East carrier haplotypes and π_WW between West carrier haplotypes; sums are taken across intervals before the ratios are formed. Values above 1 mean that West–East carrier pairs differ more, relative to West–West pairs, inside intervals than in background. | 1.084 | 0.0208 | held-out even-tile bootstrap 95% CI width / 3.92 |

Scanner definitions used in the Methods (as implemented in the scanner code). Pairwise distance between two haplotypes in a 30 kb window is the proportion of differing sites among the filtered SNVs called in both. *Carrier group:* candidate groups are clusters formed by average-linkage (UPGMA) merging at heights ≤0.25 that contain 4–30 haplotypes, at least four of them African and at least 75% African; in each window the candidate maximizing d_xy × separation is kept. *Separation statistic (0.25 threshold):* the mean distance between carrier and non-carrier haplotypes (all 114 panel haplotypes outside the group, non-Africans included) minus the mean pairwise distance within the carrier group; a window is a hit only if this is at least 0.25. *Private-site reference panel:* a site counts as a shared private site for allele a if every called carrier haplotype carries a, at least 80% of all carrier haplotypes are called with a, and at most 5% of the called haplotypes outside the group, across the whole 114-haplotype panel, carry a; at least 18 such sites are required. *d_xy versus divergence:* d_xy is the mean carrier–non-carrier distance converted to differences per kb (mean distance × window SNV count / 30 kb) and must be at least 1.8 per kb; divergence is a unitless ratio, the mean carrier–non-carrier distance divided by the mean pairwise distance among the non-carrier haplotypes, and must be at least 1.8.

## Table S2. Software, seeds, refitting budgets and per-map refits

Software: Python 3.12.16, msprime 1.4.5, tskit 1.0.4, NumPy 2.5.5, SciPy 1.18.1, on one local 8-core computer. Generation time 29 years; mutation rate 1.25 × 10⁻⁸ per bp per generation; gene conversion 5 × 10⁻⁹ per bp with 300 bp mean tracts; phasing switch error 0.002.

Seeds. Each tile simulation's seed is a deterministic function of the replicate, the tile index and an analysis-specific offset recorded in the design file; for the per-map refits, seed = 1 + (7,919 × replicate + 104,729 × tile + offset) mod (2³¹ − 300,000), with offsets 8,100,000 (frozen sweep), 8,200,000 (shifted sweep), 8,300,003 (refinement) and 8,400,017 (held-out evaluation). Evaluation replicates use common random numbers: within a replicate, every model class on a given map receives the same seed on the same tile. The gene-flow sensitivity (Table S4) reuses the seeds of the zero-pulse published replay, and the archaic nulls (Table S3) reuse the original null seeds.

Refitting budgets. The blended-map fits (main text) used 24 Latin-hypercube draws per model on 36 odd-chromosome training tiles and 17 refinement candidates. The per-map refits below cover the three primary classes only (ghost-pulse C, structured-stem E, split-and-rejoin R), with 24 draws per class on 18 training tiles and 3 refinement candidates per class and map. Because of this budget difference, per-map distances are compared only across classes within a map and are never ranked against the blended-fit distances.

Per-map refits evaluated on the 255 held-out even-chromosome tiles (training tiles disjoint). For selection on the training tiles, the two internal ratios use the genome-wide real values because real per-tile internal ratios are not stored.

| Map | Class | Replicate distances (r0, r1, r2) | Mean (SD) | Range | Misses (abs z > 2) per replicate | East sharing mean | Parameters at a bound |
|---|---|---|---|---|---|---:|---|
| frozen | Ghost-population pulse (2020-style) | 13.59, 13.14, 12.10 | 12.94 (0.77) | 12.10–13.59 | 6, 4, 5 | 0.837 | m_we, bf_gen, f_bantu, bantu_gen, T_split_Ma, f_share, Ne_minor |
| frozen | Structured stem (2023-style) | 11.22, 10.05, 11.95 | 11.07 (0.96) | 10.05–11.95 | 7, 5, 4 | 0.870 | m_stem |
| frozen | Split-and-rejoin (2025-style) | 6.07, 5.66, 5.70 | 5.81 (0.23) | 5.66–6.07 | 3, 2, 2 | 0.828 | none |
| shifted | Ghost-population pulse (2020-style) | 18.88, 15.28, 16.04 | 16.73 (1.90) | 15.28–18.88 | 4, 4, 4 | 0.745 | Ne_AFR, mu, east_ratio, bf_gen, bantu_gen, T_split_Ma, f_share, Ne_minor |
| shifted | Structured stem (2023-style) | 17.00, 20.62, 16.11 | 17.91 (2.39) | 16.11–20.62 | 4, 5, 5 | 0.832 | none |
| shifted | Split-and-rejoin (2025-style) | 18.45, 20.28, 17.30 | 18.68 (1.50) | 17.30–20.28 | 5, 5, 5 | 0.804 | none |

*Frozen map:* per-replicate order (closest first; C ghost pulse, E structured stem, R split-and-rejoin) r0: R < E < C; r1: R < E < C; r2: R < E < C.

*Shifted map:* per-replicate order (closest first; C ghost pulse, E structured stem, R split-and-rejoin) r0: E < R < C; r1: C < R < E; r2: C < E < R.

Fitted parameters of the selected per-map designs:

- frozen, Ghost-population pulse (2020-style): Ne_AFR = 2.733e+04; mu = 1.529e-08; east_ratio = 0.7567; T_we_ka = 59.59; m_we = 0.001; bf_frac = 0.09154; bf_gen = 170; f_bantu = 0; bantu_gen = 160; T_split_Ma = 2.2; T_event_ka = 249.3; f_share = 0.5; Ne_minor = 2000; adm_frac = 0.17; adm_gen = 11
- frozen, Structured stem (2023-style): Ne_AFR = 1.68e+04; mu = 1.204e-08; east_ratio = 0.7001; T_we_ka = 29.36; m_we = 0.0008247; bf_frac = 0.09495; bf_gen = 105.5; f_bantu = 0.5807; bantu_gen = 56.72; T_split_Ma = 2.175; T_event_ka = 393; f_share = 0.2107; Ne_minor = 2127; m_stem = 1.017e-06; adm_frac = 0.17; adm_gen = 11
- frozen, Split-and-rejoin (2025-style): Ne_AFR = 1.611e+04; mu = 1.309e-08; east_ratio = 0.9933; T_we_ka = 25.46; m_we = 0.0001105; bf_frac = 0.06754; bf_gen = 83.03; f_bantu = 0.1644; bantu_gen = 57.99; T_split_R_Ma = 2.355; T_join_ka = 494.8; gamma = 0.1929; Ne_B = 3.482e+04; Ne_bott = 3247; bott_dur_ka = 138.1; adm_frac = 0.17; adm_gen = 11
- shifted, Ghost-population pulse (2020-style): Ne_AFR = 3.4e+04; mu = 1.6e-08; east_ratio = 1.2; T_we_ka = 72.93; m_we = 6.304e-05; bf_frac = 0.09086; bf_gen = 170; f_bantu = 0.387; bantu_gen = 160; T_split_Ma = 2.2; T_event_ka = 204.4; f_share = 0.0238; Ne_minor = 2000; adm_frac = 0.17; adm_gen = 11
- shifted, Structured stem (2023-style): Ne_AFR = 1.598e+04; mu = 1.143e-08; east_ratio = 1.1; T_we_ka = 47.86; m_we = 5.214e-06; bf_frac = 0.01764; bf_gen = 145.8; f_bantu = 0.5487; bantu_gen = 42.13; T_split_Ma = 1.716; T_event_ka = 439.9; f_share = 0.2619; Ne_minor = 3.188e+04; m_stem = 4.441e-06; adm_frac = 0.17; adm_gen = 11
- shifted, Split-and-rejoin (2025-style): Ne_AFR = 1.421e+04; mu = 1.299e-08; east_ratio = 0.7448; T_we_ka = 76.58; m_we = 7.123e-05; bf_frac = 0.09338; bf_gen = 152.5; f_bantu = 0.512; bantu_gen = 70.7; T_split_R_Ma = 1.871; T_join_ka = 400.4; gamma = 0.3311; Ne_B = 7734; Ne_bott = 832.7; bott_dur_ka = 384; adm_frac = 0.17; adm_gen = 11

## Table S3. Direct long-read Denisovan-matching rule and archaic nulls

Rule, applied identically to the real 4,257-interval catalog and to every simulated null: an Africa-only interval (no carrier among the 70 non-African haplotypes) is Denisovan-matching if it carries at least five derived Denisovan-only alleles among its polarized diagnostic sites and more than twice as many Denisovan-only as Neanderthal-only alleles; the mirror rule defines Neanderthal-matching intervals. Diagnostic sites are capped at 12 per interval, of which at most 8 are transversions, with the same class definitions. Archaic branch parameters (Denisovan and Neanderthal split times, sample ages and sizes) are the same in all nulls.

Reproduction check (replicate 0, original seeds): single stem 483 clean loci (stored 483), 16 Denisovan-matching (stored 16), 25 Neanderthal-matching (stored 25): exact; prior-draw split-and-rejoin 1293 clean loci (stored 1293), 6 Denisovan-matching (stored 6), 7 Neanderthal-matching (stored 7): exact.

| Data set | Replicate | Clean deep intervals | Africa-only, eligible | Denisovan-matching (direct rule) | Neanderthal-matching (direct rule) | Denisovan-branch share of usable TVs in Denisovan-matching set (%) | Per 1,000 eligible |
|---|---|---:|---:|---:|---:|---:|---:|
| Real catalog (4,257) | – | 4,257 | 3,116 | 25 | 32 | 55.0 (111 TVs; 95% CI 44.8–65.5) | 8.0 |
| Single-stem null | 0 | 483 | 299 | 4 | 3 | 59.4 (32 TVs) | 13.4 |
| Split-and-rejoin null, prior draws | 0 | 1,293 | 806 | 0 | 2 | – (0 TVs) | 0.0 |
| Split-and-rejoin null, refitted near-80/20 (R-alt) | 0 | 1,304 | 900 | 7 | 8 | 48.2 (56 TVs) | 7.8 |
| Split-and-rejoin null, refitted near-80/20 (R-alt) | 1 | 1,295 | 909 | 3 | 9 | 45.8 (24 TVs) | 3.3 |
| Split-and-rejoin null, refitted near-80/20 (R-alt) | 2 | 1,328 | 923 | 9 | 7 | 58.3 (72 TVs) | 9.8 |

Of the 20 intervals in the earlier short-read-defined Denisovan-matching set, 2 meet the direct long-read rule. Bootstrap 95% interval for the real count of Denisovan-matching intervals: 16–35. Because the direct rule selects on Denisovan-only derived alleles among the same diagnostic sites that are then counted, the share within the selected set is high by construction in both real and simulated data; the informative comparisons are the counts per eligible interval and the real-versus-null difference.

Original (short-read parent-style) rule under the refitted near-80/20 null, 3 replicates pooled: 92 Denisovan-matching intervals, Denisovan-branch share 12.1% of usable transversions (stored prior-draw split-and-rejoin null 15.5%; single-stem null 23.9%; observed 32.6%). Per replicate: r0: 27 intervals, 12.8%; r1: 33 intervals, 6.1%; r2: 32 intervals, 17.1%.

## Table S4. Unrefitted published translations with recent West-to-East gene flow

Design: the three unrefitted translations (2020 ghost-pulse, 2023 structured-stem, 2025 split-and-rejoin) were re-run on the 255 held-out even-chromosome tiles under each recombination map with an added recent pulse from the West African deme into the Luhya-like East African deme only (12 of the 14 East African haplotypes; the 2 Maasai-like haplotypes receive none) at 120 generations (3.48 ka). Seeds equal those of the zero-pulse replay, and the zero-pulse 2025 translation was re-run as a reproduction check. Single replicate; close distances are not ranked.

| Translation | Map | Pulse fraction | Distance | Misses | density | span | high-B Pyrho | high-B deCODE | East sharing | inside diversity | W-E/W-W |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 2020 ghost pulse | frozen | 0.00 | 58.22 | 7 | 1,195 | 45.916 | 0.636 | 0.575 | 0.498 | 0.545 | 1.150 |
| 2020 ghost pulse | frozen | 0.25 | 44.11 | 7 | 1,214 | 45.472 | 0.645 | 0.568 | 0.597 | 0.545 | 1.168 |
| 2020 ghost pulse | frozen | 0.50 | 30.15 | 6 | 1,285 | 47.131 | 0.674 | 0.602 | 0.686 | 0.552 | 1.077 |
| 2023 structured stem | frozen | 0.00 | 32.55 | 6 | 1,122 | 47.463 | 0.704 | 0.602 | 0.669 | 0.422 | 1.148 |
| 2023 structured stem | frozen | 0.25 | 25.20 | 7 | 1,166 | 46.133 | 0.619 | 0.495 | 0.775 | 0.399 | 1.184 |
| 2023 structured stem | frozen | 0.50 | 20.86 | 6 | 1,196 | 47.370 | 0.651 | 0.549 | 0.839 | 0.402 | 1.164 |
| 2025 split-and-rejoin | frozen | 0.00 | 26.51 | 6 | 1,602 | 51.214 | 0.687 | 0.613 | 0.669 | 0.445 | 1.169 |
| 2025 split-and-rejoin | frozen | 0.25 | 15.12 | 6 | 1,555 | 52.018 | 0.723 | 0.625 | 0.746 | 0.483 | 1.177 |
| 2025 split-and-rejoin | frozen | 0.50 | 10.74 | 6 | 1,658 | 51.632 | 0.679 | 0.588 | 0.784 | 0.482 | 1.141 |
| 2020 ghost pulse | shifted | 0.00 | 57.72 | 6 | 1,222 | 47.458 | 0.918 | 0.859 | 0.493 | 0.512 | 1.112 |
| 2020 ghost pulse | shifted | 0.25 | 39.25 | 7 | 1,208 | 47.721 | 0.911 | 0.924 | 0.624 | 0.538 | 1.130 |
| 2020 ghost pulse | shifted | 0.50 | 32.35 | 6 | 1,301 | 47.842 | 1.005 | 0.991 | 0.685 | 0.526 | 1.117 |
| 2023 structured stem | shifted | 0.00 | 29.39 | 6 | 1,193 | 48.120 | 0.951 | 0.889 | 0.700 | 0.356 | 1.078 |
| 2023 structured stem | shifted | 0.25 | 25.96 | 7 | 1,125 | 47.894 | 0.975 | 0.925 | 0.760 | 0.371 | 1.144 |
| 2023 structured stem | shifted | 0.50 | 24.55 | 6 | 1,174 | 47.622 | 1.004 | 0.938 | 0.802 | 0.349 | 1.054 |
| 2025 split-and-rejoin | shifted | 0.00 | 25.70 | 4 | 1,532 | 52.821 | 0.931 | 0.812 | 0.679 | 0.445 | 1.125 |
| 2025 split-and-rejoin | shifted | 0.25 | 20.68 | 5 | 1,548 | 51.991 | 0.974 | 0.967 | 0.737 | 0.452 | 1.157 |
| 2025 split-and-rejoin | shifted | 0.50 | 14.73 | 6 | 1,595 | 50.044 | 0.919 | 0.934 | 0.782 | 0.409 | 1.127 |
| Real held-out | – | – | – | – | 1,712 | 52.891 | 0.783 | 0.691 | 0.822 | 0.428 | 1.084 |

Zero-pulse 2025 reproduction check: shifted map 1,953 intervals (stored 1,953), distance 26.08 (stored 25.70), largest metric difference 0.054; frozen map 2,043 intervals (stored 2,043), distance 26.87 (stored 26.51), largest metric difference 0.052. Interval sets are identical; the small distance difference reflects rescoring with the Stage B scorer. Zero-pulse rows show the stored values.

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

| Study (venue) | Data and primary method | Proposed history or main finding | Consistent with this study | Qualified by this study or not tested here |
|---|---|---|---|---|
| Hammer et al. 2011 (PNAS) | Resequenced noncoding regions (61) in Mandenka, Biaka and San; approximate Bayesian computation | About 2% admixture about 35 ka from an archaic population that split about 700 ka | Deep, Africa-enriched haplotypes exist; documented here as 4,257 phased long-read intervals | Deep haplotypes alone do not require a discrete pulse; the admixture fraction and date were not re-estimated |
| Lachance et al. 2012 (Cell) | High-coverage genomes of Hadza, Sandawe and western Central African forager individuals; candidate-region scans | Candidate regions with deep coalescence consistent with archaic introgression; no genome-wide percentage | Deeply diverged haplotypes occur in several African populations; 80.9% of intervals here are shared between West and East African samples | SNV-dense window rankings need matched controls; no de novo discovery in Hadza or Sandawe here |
| Hsieh et al. 2016 (Genome Res.) | Whole genomes of Central African rainforest foragers; model-based inference | Archaic introgression into Central African foragers; single-wave date of about 9,048 years is a stated lower bound | Depletion of constrained sequence survives matched controls here (phastCons 0.886) | The broad gene-density gradient depends on the SNV filter (1.29 to 0.89); fixed modern recombination maps are a sensitivity issue |
| Xu et al. 2017 (Mol. Biol. Evol.) | Single locus (salivary mucin gene) in African and other populations | Deep Africa-restricted haplotype attributed to archaic introgression | chr10 Block D is a parallel single-locus case of a deep Africa-restricted haplotype that does not match Neanderthals | A single deep coalescence does not establish a discrete pulse; this locus is absent from the catalog and was not tested |
| Lorente-Galdos et al. 2019 (Genome Biol.) | Pan-African whole genomes; site-frequency-spectrum modelling | Gene flow from an extinct basal lineage (split about 528 ka) into sub-Saharan populations | Deep variation is widely shared between sampled West and East African haplotypes | A basal-lineage pulse is not the only model compatible with tract summaries; the spectrum analysis was not rerun |
| Wall et al. 2019 (Am. J. Hum. Genet.) | Reference-free scans of African genomes | African-specific archaic admixture, strongest in southern and central African foragers; functional depletion | Residual depletion of constrained sequence after joint matching | Depletion and divergence do not separate introgression from structure; the discovery panel here lacks forager genomes |
| Durvasula & Sankararaman 2020 (Sci. Adv.) | Conditional site-frequency spectrum and a local-ancestry classifier in four West African populations | Ghost population split about 625 ka; pulse about 43 ka contributing 2-19% (about 11% in Yoruba) | Abundant deep haplotypes in West Africans; refitted pulse fits were closest on blended and frozen maps | The simplified translation was farthest (57.72 and 58.22), mainly through East sharing; the refitted rank flips on the fully shifted map; the spectrum evidence was not re-estimated |
| Ragsdale et al. 2023 (Nature) | Linkage-disequilibrium statistics from diverse African genomes | Weakly structured stem: stems diverging about 1.2-1.7 Ma with continuous migration; earliest present-day split 120-135 ka | A structured stem without a discrete pulse produces many deep intervals | The simplified translation (stem migration ending at 134.2 ka) produced fewer and shorter intervals (29.39 and 32.55); no model fit every metric |
| Cousins et al. 2025 (Nat. Genet.) | Structured coalescent inference from present-day genomes | Deep split about 1.5 Ma and an approximately 80/20 rejoining about 300 ka, shared by all modern humans | The simplified translation was closest on both unblended maps and matched the mean span (52.82 vs 52.89 kb); the refitted near-80/20 fit was closest on the fully shifted map | The translation still missed 4-6 of 7 metrics; the refitted rank depends on the map; the model is not uniquely established by tract summaries |
| Tournebize & Chikhi 2025 (Nat. Ecol. Evol.) | Simulation of structured hominin models | Ignoring population structure can produce spurious admixture inferences | Candidate ascertainment applied to zero-flow simulations reproduces most of the Denisovan-matching signal | Showing that structure can mimic a pulse does not show that admixture never occurred; their Neanderthal analyses were not tested |
| Zhang et al. 2026 (Science) | Ancestral-recombination-graph detector of archaic introgression | Genome-wide signatures of archaic introgression, including deep unsampled sources | Block D, isolated while auditing calls from this method, is a well-supported deep haplotype | Disagreement concerns interpretation: Block D is compatible with retained ancestral polymorphism; the detector was not benchmarked here |

## Supplementary Note 1. Overlap with 66 African–Neanderthal clusters (descriptive)

I compared the 4,257 intervals with the 66 African–Neanderthal clusters (141 loci) reported by Reich (2026, version 2), lifted to GRCh38. Over 2,000 permutations, each interval was relocated to a random start within concatenated 100 kb bins of its own chromosome and of its stratum, defined by B tertile, recombination tertile and gene-density class. Intervals in strata that were missing or too small fell back to chromosome-only relocation. I counted intervals overlapping a cluster directly, within ±50 kb and within ±250 kb.

Under the covariate-matched null, 3 of 4,257 intervals directly overlapped the 66 clusters, compared with 8.56 expected (0.35×; two-sided p = 0.048), and 3 overlapped the 141 loci, compared with 8.19 expected (p = 0.062). Within ±50 kb, 16 intervals overlapped, compared with 20.57 expected (p = 0.32); within ±250 kb, 48 overlapped, compared with 67.60 expected (p = 0.013). Under chromosome-only relocation, the direct expectation was 10.47 (p = 0.0275). The clusters lie in lower-B, lower-recombination, fully genic sequence (median B 0.712, recombination 0.112 cM/Mb). The p-values are unadjusted across correlated comparisons, the strata are coarse, and relocation into concatenated bins can split an interval across non-contiguous sequence. I treat this as a modest, localized deficit, not as evidence of a separate biological layer.

## Full references

Formatted references with complete author lists are in references_full_author_lists.csv; the main-text reference list gives up to six authors followed by et al.
