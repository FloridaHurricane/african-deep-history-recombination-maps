#!/usr/bin/env python3
"""Write Main Tables 1-2 as CSV and inject them as markdown tables into manuscript.md between markers."""
import csv, json, os, re
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__))) + "/"  # repository root

INPUTS = os.environ.get("AFRICAN_HISTORY_INPUTS", os.path.join(ROOT, "inputs"))
P9 = os.path.join(INPUTS, "prior_analyses") + "/"

T1_HEAD = ["Study (venue)", "Data and primary method", "Proposed history or main finding", "Consistent with this study", "Qualified by this study or not tested here"]
T1 = [
 ["Hammer et al. 2011 (PNAS)", "Resequenced noncoding regions (61) in Mandenka, Biaka and San; approximate Bayesian computation", "About 2% admixture about 35 ka from an archaic population that split about 700 ka", "Deep, Africa-enriched haplotypes exist; documented here as 4,257 phased long-read intervals", "Deep haplotypes alone do not require a discrete pulse; the admixture fraction and date were not re-estimated"],
 ["Lachance et al. 2012 (Cell)", "High-coverage genomes of Hadza, Sandawe and western Central African forager individuals; candidate-region scans", "Candidate regions with deep coalescence consistent with archaic introgression; no genome-wide percentage", "Deeply diverged haplotypes occur in several African populations; 80.9% of intervals here are shared between West and East African samples", "SNV-dense window rankings need matched controls; no de novo discovery in Hadza or Sandawe here"],
 ["Hsieh et al. 2016 (Genome Res.)", "Whole genomes of Central African rainforest foragers; model-based inference", "Archaic introgression into Central African foragers; single-wave date of about 9,048 years is a stated lower bound", "Depletion of constrained sequence survives matched controls here (phastCons 0.886)", "The broad gene-density gradient depends on the SNV filter (1.29 to 0.89); fixed modern recombination maps are a sensitivity issue"],
 ["Xu et al. 2017 (Mol. Biol. Evol.)", "Single locus (salivary mucin gene) in African and other populations", "Deep Africa-restricted haplotype attributed to archaic introgression", "chr10 Block D is a parallel single-locus case of a deep Africa-restricted haplotype that does not match Neanderthals", "A single deep coalescence does not establish a discrete pulse; this locus is absent from the catalog and was not tested"],
 ["Lorente-Galdos et al. 2019 (Genome Biol.)", "Pan-African whole genomes; site-frequency-spectrum modelling", "Gene flow from an extinct basal lineage (split about 528 ka) into sub-Saharan populations", "Deep variation is widely shared between sampled West and East African haplotypes", "A basal-lineage pulse is not the only model compatible with tract summaries; the spectrum analysis was not rerun"],
 ["Wall et al. 2019 (Am. J. Hum. Genet.)", "Reference-free scans of African genomes", "African-specific archaic admixture, strongest in southern and central African foragers; functional depletion", "Residual depletion of constrained sequence after joint matching", "Depletion and divergence do not separate introgression from structure; the discovery panel here lacks forager genomes"],
 ["Durvasula & Sankararaman 2020 (Sci. Adv.)", "Conditional site-frequency spectrum and a local-ancestry classifier in four West African populations", "Ghost population split about 625 ka; pulse about 43 ka contributing 2-19% (about 11% in Yoruba)", "Abundant deep haplotypes in West Africans; refitted pulse fits were closest on blended and frozen maps", "The simplified translation was farthest (57.72 and 58.22), mainly through East sharing; the refitted rank flips on the fully shifted map; the spectrum evidence was not re-estimated"],
 ["Ragsdale et al. 2023 (Nature)", "Linkage-disequilibrium statistics from diverse African genomes", "Weakly structured stem: stems diverging about 1.2-1.7 Ma with continuous migration; earliest present-day split 120-135 ka", "A structured stem without a discrete pulse produces many deep intervals", "The simplified translation (stem migration ending at 134.2 ka) produced fewer and shorter intervals (29.39 and 32.55); no model fit every metric"],
 ["Cousins et al. 2025 (Nat. Genet.)", "Structured coalescent inference from present-day genomes", "Deep split about 1.5 Ma and an approximately 80/20 rejoining about 300 ka, shared by all modern humans", "The simplified translation was closest on both unblended maps and matched the mean span (52.82 vs 52.89 kb); the refitted near-80/20 fit was closest on the fully shifted map", "The translation still missed 4-6 of 7 metrics; the refitted rank depends on the map; the model is not uniquely established by tract summaries"],
 ["Tournebize & Chikhi 2025 (Nat. Ecol. Evol.)", "Simulation of structured hominin models", "Ignoring population structure can produce spurious admixture inferences", "Candidate ascertainment applied to zero-flow simulations reproduces most of the Denisovan-matching signal", "Showing that structure can mimic a pulse does not show that admixture never occurred; their Neanderthal analyses were not tested"],
 ["Zhang et al. 2026 (Science)", "Ancestral-recombination-graph detector of archaic introgression", "Genome-wide signatures of archaic introgression, including deep unsampled sources", "Block D, isolated while auditing calls from this method, is a well-supported deep haplotype", "Disagreement concerns interpretation: Block D is compatible with retained ancestral polymorphism; the detector was not benchmarked here"],
]

def load():
    p = json.load(open(P9 + "published_model_replays/published_models_unblended_replay.json"))
    f = json.load(open(P9 + "fitted_model_replay/fitted_model_replay_results.json"))["held_out_results"]["map_robustness"]
    return p, f

def t2():
    p, f = load()
    d = lambda k: p["results"][k]["standardized_distance"]; n = lambda k: p["results"][k]["n_metrics_abs_z_gt2"]
    sh = lambda k: p["results"][k]["metrics"]["sharing_LWK_MKK"]
    fd = lambda r, m: f[r]["distance"][m]
    rows = [
     ["1 Catalog", "Scanner-defined intervals; total span", "4,257 intervals; 221.14 Mb; median 40 kb; mean 51.95 kb", "Discovery panel: 30 West + 14 East African haplotypes; 519 callable 5 Mb tiles (2.595 Gb)", "Operational window clusters, not demonstrated unbroken haplotypes"],
     ["1 Catalog", "Sharing class", "West+East 3,445 (80.9%); West-only 781 (18.3%); East-only 31 (0.7%)", "-", "Ascertained only in West and East African samples"],
     ["1 Block D", "Carrier frequency; archaic matching", "171/1,322 African (1000 Genomes); 28/196 African (HGDP); 0/2,992 European, East and South Asian; 11/312 Middle Eastern (heterozygous, African flanks); 17 derived alleles shared only with the Altai Denisovan", "Conditional clock split from ordinary haplotypes 4.19-4.79 Ma calibrated (3.42 Ma uncalibrated)", "Compatible with retained ancestral polymorphism or deep structure; not evidence of Denisovan introgression into Africa"],
     ["2 Occurrence", "Deep-allele frequency relative to West Africa, all scorable intervals (n = 3,944)", "Bantu-speaking Kenya 0.924; Bantu-speaking South Africa 0.967; Mbuti + Biaka 0.927; San 0.837", "West African reference = 1", "Allele frequencies, not intact haplotypes"],
     ["2 Occurrence", "Normalized retention, caliper-matched controls (n = 766; 19.2%)", "1.170; 1.213; 1.164; 0.969 (same order)", "All paired intervals (n = 2,788): 0.912; 0.993; 0.879; 0.787", "Not robust; no uniform enrichment claimed"],
     ["2 Occurrence", "Ancient genomes (94 individuals; 58 transversions in 23 intervals)", "Deep-allele frequency 0.201; 91/94 carry at least one deep allele; oldest carrier 7,913 BP", "Modern AADR West African 0.239; ratio 0.841 [0.647-1.100]", "No matched ancient controls"],
     ["3 Controls", "10 kb bins below the frozen map's coldest-10% threshold", "Frozen 10.0%; fully shifted 10.5%; blended 3.8%", "-", "Map statistics; the effect on spans was not isolated"],
     ["3 Controls", "High-B (B >= 0.85) recombination placement, exact-filter replay", "Real 0.768", "Shifted-map nulls 0.98-1.01; frozen-map nulls 0.59-0.75", "Whether placement looks cold depends on the null map"],
     ["3 Controls", "Placement gradient across gene-density quartiles (Q3/Q0)", "1.24-1.29 against unmatched background", "0.89-0.90 against >=80-SNV, flank-matched controls", "A filter (ascertainment) effect"],
     ["3 Controls", "Overlap with archaic-ancestry deserts", "Raw ratio 0.75", "0.915 [0.47-1.40] after joint matching", "No depletion detectable after matching"],
     ["3 Controls", "Constrained sequence after joint matching", "phastCons 0.886 [0.860-0.911]; LOEUF < 0.35 coding sequence 0.605 [0.486-0.730]; cCREs 0.919", "Jointly matched control windows", "Background selection and residual ascertainment not separated"],
     ["3 Controls", "chrX interval density", "Raw chrX/autosome 0.60-0.62", "Neutral X simulations: no tested arm significantly depleted", "No claim of selection, enrichment or incompatibility"],
     ["4 Archaic null", "Denisovan-branch share, 20 ascertained Denisovan-matching intervals (CpG-masked transversions)", "32.58% (29/89) [18.95-47.00]", "Zero-flow single stem 23.90%; split-and-rejoin 15.53%", "Ascertainment reproduces most of the signal under the single-stem null (the split-and-rejoin null falls below the observed interval); an archaic contribution is not excluded"],
     ["4 Archaic null", "Neanderthal-branch share, 17 Neanderthal-only intervals", "21.43% (9/42)", "Single stem 21.61%; split-and-rejoin 13.49%", "Matches the single-stem null"],
     ["4 Archaic null", "Derived alleles absent from all four archaic genomes, whole catalog", "79.90%", "Single stem 80.08%; split-and-rejoin 96.59%", "Not evidence of an unusual archaic source"],
     ["5 Models", "Simplified unrefitted translations, distance on unfitted even-chromosome tiles (shifted / frozen; metrics with |z| > 2)",
      "Real held-out targets: 1,712.2 intervals/Gb; mean span 52.89 kb; East sharing 0.822",
      f"2025: {d('R_pub_shifted'):.2f} / {d('R_pub_frozen'):.2f} ({n('R_pub_shifted')}; {n('R_pub_frozen')}); 2023: {d('E_pub_shifted'):.2f} / {d('E_pub_frozen'):.2f} ({n('E_pub_shifted')}; {n('E_pub_frozen')}); 2020: {d('C_pub_shifted'):.2f} / {d('C_pub_frozen'):.2f} ({n('C_pub_shifted')}; {n('C_pub_frozen')})",
      "One replicate per model and map; translations, not the published analyses; distance is not a likelihood"],
     ["5 Models", "East sharing in translations (shifted / frozen)", "Real 0.822", f"2025 {sh('R_pub_shifted'):.3f} / {sh('R_pub_frozen'):.3f}; 2023 {sh('E_pub_shifted'):.3f} / {sh('E_pub_frozen'):.3f}; 2020 {sh('C_pub_shifted'):.3f} / {sh('C_pub_frozen'):.3f}", "Recent West-to-East (Luhya and Maasai) transfer set to zero in all translations"],
     ["5 Models", "Models refitted on the blended map; distance on partially held-out tiles by map (rank)",
      f"Blended: ghost-pulse fit {fd('rho=0.5','C'):.2f} (#1), near-80/20 fit {fd('rho=0.5','R_alt'):.2f} (#2); frozen: {fd('rho=1.0','C'):.2f} (#1), {fd('rho=1.0','R_alt'):.2f} (#3)",
      f"Fully shifted: near-80/20 fit {fd('rho=0.0','R_alt'):.2f} (#1), ghost-pulse fit {fd('rho=0.0','C'):.2f} (#5)",
      "Top rank flips with the scoring map; one replicate and no uncertainty estimate on frozen and shifted maps; not refitted per map; tract summaries alone cannot separate these histories while map turnover is uncertain"],
    ]
    return ["Pillar", "Analysis", "Observed", "Control, null or model", "Boundary"], rows

def md_table(head, rows):
    esc = lambda s: str(s).replace("|", "\\|")
    out = ["| " + " | ".join(head) + " |", "|" + "|".join(["---"] * len(head)) + "|"]
    out += ["| " + " | ".join(esc(c) for c in r) + " |" for r in rows]
    return "\n".join(out)

def main():
    with open(ROOT + "tables/table1_studies_2011_2026.csv", "w", newline="") as fh:
        w = csv.writer(fh); w.writerow(T1_HEAD); w.writerows(T1)
    h2, r2 = t2()
    with open(ROOT + "tables/table2_verified_metrics.csv", "w", newline="") as fh:
        w = csv.writer(fh); w.writerow(h2); w.writerows(r2)
    m = open(ROOT + "manuscript.md").read()
    for tag, (h, r) in {"TABLE1": (T1_HEAD, T1), "TABLE2": (h2, r2)}.items():
        pat = re.compile(rf"<!-- {tag} START -->.*?<!-- {tag} END -->", re.S)
        assert pat.search(m), tag
        m = pat.sub(f"<!-- {tag} START -->\n{md_table(h, r)}\n<!-- {tag} END -->", m)
    open(ROOT + "manuscript.md", "w").write(m)
    print("tables written:", len(T1), len(r2))

if __name__ == "__main__":
    main()
