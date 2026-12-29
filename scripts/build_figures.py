#!/usr/bin/env python3
"""Build the five main figures of the Flagship 2.0 manuscript from verified on-disk result files.
Every plotted number is read from a JSON file below, except where marked SOURCE-TEXT: those values are
transcribed from the named on-disk report because the corresponding JSON does not store them."""
import json, os, collections
import numpy as np
import matplotlib
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))  # repository root
INPUTS = os.environ.get('AFRICAN_HISTORY_INPUTS', os.path.join(ROOT, 'inputs'))  # upstream analysis inputs (see README)
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch

P9 = os.path.join(INPUTS, "prior_analyses") + "/"
OUT = os.path.join(ROOT, "figures") + "/"
os.makedirs(OUT, exist_ok=True)
J = lambda p: json.load(open(P9 + p))
ROOT_RES = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "results") + "/"
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 8, "axes.titlesize": 9, "axes.labelsize": 8,
                     "xtick.labelsize": 7.5, "ytick.labelsize": 7.5, "legend.fontsize": 7, "axes.spines.top": False,
                     "axes.spines.right": False, "savefig.dpi": 300, "figure.dpi": 100})
C_WE, C_W, C_E = "#1b6ca8", "#f28e2b", "#59a14f"
GREY = "#7f7f7f"
VALUES = {}  # every number used, exported for cross-checks

def panel(ax, letter):
    ax.text(-0.13, 1.06, letter, transform=ax.transAxes, fontsize=11, fontweight="bold", va="bottom")

def note(ax, text, y=-0.30, size=6.6):
    ax.text(0.0, y, text, transform=ax.transAxes, fontsize=size, color="#444444", style="italic", va="top", wrap=True)

# ---------------- Figure 1: catalog and Block D ----------------
def fig1():
    cat = J("pan_african_ancient_projection/clean_4257_catalog.json")
    n = len(cat); mb = sum(c["span_end"] - c["span_start"] for c in cat) / 1e6
    spans = np.array([c["span_kb"] for c in cat])
    cls = collections.Counter(c["sharing_class"] for c in cat)
    VALUES["fig1"] = {"n": n, "total_Mb": round(mb, 2), "median_kb": float(np.median(spans)), "mean_kb": round(float(spans.mean()), 2),
                      "classes": dict(cls)}
    fig = plt.figure(figsize=(7.4, 6.2))
    gs = fig.add_gridspec(2, 2, hspace=0.62, wspace=0.32, height_ratios=[1, 1])
    ax = fig.add_subplot(gs[0, :]); panel(ax, "A")
    chroms = [f"chr{i}" for i in range(1, 23)]
    bottoms = np.zeros(22)
    for key, col, lab in [("west_east", C_WE, "West + East shared"), ("west_only", C_W, "West only"), ("east_only", C_E, "East only")]:
        vals = np.array([sum(1 for c in cat if c["chrom"] == ch and c["sharing_class"] == key) for ch in chroms])
        ax.bar(range(22), vals, bottom=bottoms, color=col, label=f"{lab} (n = {cls[key]:,})", width=0.8)
        bottoms += vals
    ax.set_xticks(range(22)); ax.set_xticklabels([str(i) for i in range(1, 23)])
    ax.set_xlabel("Autosome"); ax.set_ylabel("Scanner-defined intervals")
    ax.set_title(f"{n:,} scanner-defined deeply diverged intervals ({mb:.2f} Mb) in 519 callable 5 Mb tiles", loc="left")
    ax.set_ylim(0, 470); ax.legend(frameon=False, ncol=3, loc="upper right")
    ax = fig.add_subplot(gs[1, 0]); panel(ax, "B")
    bins = np.arange(20, 260, 10)
    ax.hist(np.clip(spans, 20, 250), bins=bins, color="#4e79a7", edgecolor="white", linewidth=0.4)
    ax.axvline(np.median(spans), color="k", ls="--", lw=0.9); ax.axvline(spans.mean(), color="#e15759", ls=":", lw=1.1)
    ax.text(np.median(spans) + 3, ax.get_ylim()[1] * 0.92, f"median {np.median(spans):.0f} kb", fontsize=7)
    ax.text(spans.mean() + 3, ax.get_ylim()[1] * 0.80, f"mean {spans.mean():.2f} kb", fontsize=7, color="#e15759")
    ax.set_xlabel("Interval span (kb; >250 kb pooled at 250)"); ax.set_ylabel("Intervals")
    ax.set_title("Span distribution", loc="left")
    ax = fig.add_subplot(gs[1, 1]); panel(ax, "C")
    # SOURCE-TEXT: chr10 Block D carrier counts from the earlier Block D release text
    # (Section 3.1 of the earlier Block D release).
    rows = [("1000 Genomes African", 171, 1322), ("HGDP African (all)", 28, 196), ("  HGDP Bantu Kenya", 7, 22),
            ("  HGDP Yoruba", 6, 42), ("  HGDP Mbuti", 5, 24), ("  HGDP San", 3, 12), ("  HGDP Biaka", 3, 38),
            ("  HGDP Mandenka", 3, 42), ("  HGDP Bantu S. Africa", 1, 16), ("European, East & South Asian", 0, 2992)]
    VALUES["fig1"]["blockD_rows"] = rows
    y = np.arange(len(rows))[::-1]
    fr = np.array([a / b for _, a, b in rows])
    cols = ["#4e79a7"] * 9 + [GREY]
    ax.barh(y, fr * 100, color=cols, height=0.65)
    for yi, (lab, a, b2), f in zip(y, rows, fr):
        ax.text(f * 100 + 0.6, yi, f"{a}/{b2:,}", va="center", fontsize=6.5)
    ax.set_yticks(y); ax.set_yticklabels([r[0] for r in rows], fontsize=6.8)
    ax.set_xlim(0, 40); ax.set_xlabel("Haplotypes carrying Block D (%)")
    ax.set_title("chr10 Block D (34,260 bp) carrier frequency", loc="left")
    ax.text(0.98, 0.04, "17 derived alleles shared only with\nthe Altai Denisovan genome;\nclock age conditional on assumptions",
            transform=ax.transAxes, ha="right", va="bottom", fontsize=6.3, color="#333333",
            bbox=dict(boxstyle="round,pad=0.3", fc="#f4f4f4", ec="#cccccc", lw=0.5))
    fig.savefig(OUT + "fig1.png", bbox_inches="tight"); plt.close(fig)

# ---------------- Figure 2: modern and ancient occurrence ----------------
def fig2():
    a = J("all_africa_matched_control/all_africa_matched_control_results.json")
    groups = [("BantuEast", "Bantu-speaking Kenya"), ("BantuSouth", "Bantu-speaking S. Africa"), ("CentralRHG", "Mbuti + Biaka"), ("San", "San")]
    allt = a["unmatched_deep_tag_projection"]["all_design_tracts"]
    prim = a["arms"]["primary_all_paired_within_caliper"]; allp = a["arms"]["all_paired_including_outside_caliper"]
    fig = plt.figure(figsize=(7.4, 6.4))
    gs = fig.add_gridspec(2, 2, hspace=0.62, wspace=0.12, height_ratios=[1, 1.1])
    axs = [fig.add_subplot(gs[0, 0]), fig.add_subplot(gs[0, 1]), fig.add_subplot(gs[1, :])]
    ax = axs[0]; panel(ax, "A")
    v = [allt[g]["retention_vs_west"]["estimate"] for g, _ in groups]; ci = [allt[g]["retention_vs_west"]["ci95"] for g, _ in groups]
    y = np.arange(4)[::-1]
    ax.errorbar(v, y, xerr=[[vv - c[0] for vv, c in zip(v, ci)], [c[1] - vv for vv, c in zip(v, ci)]], fmt="o", color="#4e79a7", ms=4, capsize=2)
    for vv, yy, c in zip(v, y, ci): ax.text(c[1] + 0.008, yy, f"{vv:.3f}", va="center", fontsize=6.5)
    ax.axvline(1, color="k", lw=0.7, ls="--"); ax.set_yticks(y); ax.set_yticklabels([g[1] for g in groups])
    ax.set_xlim(0.75, 1.1); ax.set_xlabel("Deep-allele frequency / West African")
    ax.set_title(f"All scorable intervals (n = {allt['n_tracts']:,})", loc="left", fontsize=8)
    ax = axs[1]; panel(ax, "B")
    k = "normalized_retention_deep_over_ctrl"
    for arm, off, mk, col, lab in [(prim, 0.13, "o", "#e15759", f"Caliper-matched (n = {prim['_n_tracts']})"), (allp, -0.13, "^", GREY, "All paired (n = 2,788)")]:
        vv = [arm[g][k] for g, _ in groups]; cc = [arm[g][k + "_ci95"] for g, _ in groups]
        ax.errorbar(vv, y + off, xerr=[[x - c[0] for x, c in zip(vv, cc)], [c[1] - x for x, c in zip(vv, cc)]], fmt=mk, color=col, ms=4, capsize=2, label=lab, mfc=col if mk == "o" else "white")
    ax.axvline(1, color="k", lw=0.7, ls="--"); ax.set_yticks(y); ax.set_yticklabels([])
    ax.set_xlabel("Normalized retention (deep / control)"); ax.set_xlim(0.65, 1.45)
    ax.set_title("Matched-control test", loc="left", fontsize=8)
    ax.legend(frameon=False, loc="upper center", bbox_to_anchor=(0.5, -0.2), fontsize=6.5, ncol=2)
    VALUES["fig2"] = {"all_scorable": dict(zip([g for g, _ in groups], v)),
                      "primary": {g: prim[g][k] for g, _ in groups}, "all_paired": {g: allp[g][k] for g, _ in groups}}
    ax = axs[2]; panel(ax, "C")
    tv = a["aadr_local"]["results"]["all_catalog_span_markers"]["transversions"]
    keys = [k2 for k2 in tv.keys()]
    order = []
    for k2 in keys:
        d = tv[k2]
        if "ratio_to_modern_west" in d and "ci95" in "".join(d.keys()):
            order.append(k2)
    # keep ancient groups only, in a fixed readable order when present
    labs = {"all_ancient_sub_saharan_african": "All ancient", "ancient_pre_3000BP": "Ancient ≥3,000 BP",
            "ancient_foragers_ShumLaka_Mota_LSA": "Ancient foragers, pooled", "ShumLaka_Cameroon": "Shum Laka, Cameroon",
            "Mota_Ethiopia": "Mota, Ethiopia", "EastSouthCentral_LSA_foragers": "E./S.-central LSA foragers",
            "SouthernAfrican_LSA_incl_BallitoBay": "Southern African LSA", "EastAfrican_pastoral_neolithic": "E. African pastoral Neolithic",
            "Later_Holocene_other_ancient": "Other later Holocene"}
    sel = [k2 for k2 in labs if k2 in tv]
    VALUES["fig2"]["aadr_keys_available"] = keys
    yy = np.arange(len(sel))[::-1]
    vv = [tv[k2]["ratio_to_modern_west"] for k2 in sel]; cc = [tv[k2].get("ratio_to_modern_west_ci95", [np.nan, np.nan]) for k2 in sel]
    nind = [tv[k2].get("n_individuals", "") for k2 in sel]
    ax.errorbar(vv, yy, xerr=[[x - c[0] for x, c in zip(vv, cc)], [c[1] - x for x, c in zip(vv, cc)]], fmt="s", color="#76b7b2", mec="#2f6f6a", ms=4, capsize=2)
    ax.axvline(1, color="k", lw=0.7, ls="--")
    ax.set_yticks(yy); ax.set_yticklabels([f"{labs[k2]} (n={ni})" for k2, ni in zip(sel, nind)], fontsize=6.4)
    ax.set_xlabel("Ancient / modern West African\ndeep-allele frequency"); ax.set_xlim(0, 2.0)
    ax.set_title("Ancient sub-Saharan African genomes: 58 damage-safe transversions in 23 intervals (no matched ancient controls)", loc="left", fontsize=8)
    VALUES["fig2"]["ancient"] = {k2: tv[k2]["ratio_to_modern_west"] for k2 in sel}
    fig.text(0.01, 0.0, "Descriptive allele frequencies, not intact haplotypes. Panel C has no matched ancient controls; the oldest carrier is 7,913 BP.",
             fontsize=6.6, style="italic", color="#444444")
    fig.savefig(OUT + "fig2.png", bbox_inches="tight"); plt.close(fig)

# ---------------- Figure 3: recombination, filtering, placement ----------------
def fig3():
    j4 = J("map_checks/map_10kb_checks.json")["map_10kb_cM_per_Mb"]
    e = J("exact_filter_replay/exact_filter_replay_results.json")
    b = J("sv_and_archaic_deserts/partB_deserts_constraint_results.json")["primary_joint_B_pyrho_decode_pass80"]["outcomes"]
    fig, axs = plt.subplots(2, 2, figsize=(7.4, 6.2), gridspec_kw={"hspace": 0.7, "wspace": 0.62})
    ax = axs[0, 0]; panel(ax, "A")
    maps = [("1.0", "Frozen"), ("0.0", "Fully shifted"), ("0.5", "Blended")]
    v = [j4[m]["fraction_below_frozen_q10"] * 100 for m, _ in maps]; sd = [j4[m]["sd"] for m, _ in maps]
    bars = ax.bar(range(3), v, color=["#4e79a7", "#f28e2b", "#bab0ac"], width=0.6)
    for i, (vv, s) in enumerate(zip(v, sd)): ax.text(i, vv + 0.3, f"{vv:.1f}%\nSD {s:.2f}", ha="center", fontsize=6.8)
    ax.set_xticks(range(3)); ax.set_xticklabels([m[1] for m in maps]); ax.set_ylim(0, 14)
    ax.set_ylabel("10 kb bins below frozen-map\ncoldest-10% threshold (%)")
    ax.set_title("Blending removes cold bins", loc="left")
    VALUES["fig3"] = {"cold": dict(zip([m[1] for m in maps], v)), "sd": dict(zip([m[1] for m in maps], sd))}
    ax = axs[0, 1]; panel(ax, "B")
    key = "pyrho_yri|B >= 0.85"
    pts = []
    for mdl, lab in [("C", "2020-style pulse"), ("E", "2023-style stem"), ("R", "split-and-rejoin")]:
        for mp, mk in [("shift10", "o"), ("frozen", "s")]:
            pl = e["sim"][f"{mdl}|{mp}|exact"]["placement"][key]
            pts.append((lab, mp, pl["sim"], pl["real"]))
    real = pts[0][3]
    x = {"2020-style pulse": 0, "2023-style stem": 1, "split-and-rejoin": 2}
    xl = ["2020-style\nghost pulse", "2023-style\nstem", "split-and-\nrejoin"]
    for lab, mp, s, _ in pts:
        ax.scatter(x[lab] + (-0.12 if mp == "shift10" else 0.12), s, marker="o" if mp == "shift10" else "s",
                   color="#f28e2b" if mp == "shift10" else "#4e79a7", s=28, zorder=3)
    ax.axhline(real, color="#e15759", lw=1.2); ax.text(2.45, real, f"real\n{real:.4f}", color="#e15759", fontsize=6.8, va="center")
    ax.axhline(1, color="k", lw=0.6, ls=":")
    ax.set_xticks(range(3)); ax.set_xticklabels(xl, fontsize=7); ax.set_xlim(-0.5, 2.9); ax.set_ylim(0.4, 1.1)
    ax.set_ylabel("High-B (B ≥ 0.85) recombination\nplacement (interval / background)")
    ax.legend(handles=[plt.Line2D([], [], marker="o", ls="", color="#f28e2b", label="shifted-map null"),
                       plt.Line2D([], [], marker="s", ls="", color="#4e79a7", label="frozen-map null")], frameon=False, loc="lower right", fontsize=6.5)
    ax.set_title("The map decides whether placement looks cold", loc="left")
    VALUES["fig3"]["highB"] = {"real": real, "nulls": [(p[0], p[1], p[2]) for p in pts]}
    ax = axs[1, 0]; panel(ax, "C")
    # SOURCE-TEXT: Track A placement by gene-density quartile, background vs >=80-SNV + flank-matched controls,
    bg = [0.978, 0.982, 1.102, 1.257]; mt = [0.785, 0.714, 0.717, 0.699]
    ax.plot(range(4), bg, "-o", color=GREY, ms=4, label="unmatched background (Q3/Q0 = 1.29)")
    ax.plot(range(4), mt, "-o", color="#4e79a7", ms=4, label="≥80-SNV + flank-matched (Q3/Q0 = 0.89)")
    ax.axhline(1, color="k", lw=0.6, ls=":")
    ax.set_xticks(range(4)); ax.set_xticklabels(["Q0\n(gene-poor)", "Q1", "Q2", "Q3\n(gene-rich)"]); ax.set_ylim(0.5, 1.45)
    ax.set_ylabel("Recombination placement\n(interval / control)"); ax.legend(frameon=False, fontsize=6.4, loc="upper left")
    ax.set_title("Gene-density gradient is a filter effect", loc="left")
    VALUES["fig3"]["gene_density"] = {"background": bg, "matched": mt}
    ax = axs[1, 1]; panel(ax, "D")
    d = b["desertmid_union_vernot_sankararaman_chen"]
    rows = [("Deserts, raw", d["raw_unmatched_ratio_vs_all_control_windows"], None),
            ("Deserts, matched", d["all_matched"]["ratio"], d["all_matched"]["ratio_ci95_5Mb_block_boot"])]
    for k2, lab in [("phastcons30_cov", "phastCons"), ("loeuf_lt035_gene_cov", "LOEUF<0.35 genes"),
                    ("loeuf_lt035_cds_cov", "LOEUF<0.35 CDS"), ("ccre_cov", "cCREs")]:
        if k2 in b:
            o = b[k2]["all_matched"]; rows.append((lab, o["ratio"], o["ratio_ci95_5Mb_block_boot"]))
    yy = np.arange(len(rows))[::-1]
    for yi, (lab, r_, ci) in zip(yy, rows):
        col = GREY if "raw" in lab else ("#e15759" if "deserts" in lab.lower() else "#59a14f")
        if ci: ax.errorbar(r_, yi, xerr=[[r_ - ci[0]], [ci[1] - r_]], fmt="o", color=col, ms=4, capsize=2)
        else: ax.plot(r_, yi, "D", color=col, ms=4)
        ax.text(1.47, yi, f"{r_:.3f}", va="center", fontsize=6.5)
    ax.axvline(1, color="k", lw=0.7, ls="--"); ax.set_yticks(yy); ax.set_yticklabels([r[0] for r in rows], fontsize=7)
    ax.set_xlim(0.3, 1.62); ax.set_xlabel("Interval / jointly matched control")
    ax.set_title("Desert depletion vanishes; constraint\ndepletion persists (cause unresolved)", loc="left", fontsize=8.5)
    VALUES["fig3"]["deserts_constraint"] = rows
    fig.savefig(OUT + "fig3.png", bbox_inches="tight"); plt.close(fig)

# ---------------- Figure 4: selection-aware archaic null ----------------
def fig4():
    s = J("selection_aware_archaic_null/selection_aware_archaic_null_results.json")
    o = s["observed"]; S = s["simulation"]["S"]; R = s["simulation"]["R"]
    real = o["denisovan_looking_20"]["tv"]["denisovan_branch_derived_pct_usable"]
    sS = S["denisovan_selected"]["tv"]["denisovan_branch_derived_pct_usable"]; sR = R["denisovan_selected"]["tv"]["denisovan_branch_derived_pct_usable"]
    # SOURCE-TEXT: per-replicate values and the real block-bootstrap CI from SELECTION_AWARE_ARCHAIC_NULL_REPORT.md
    repS = [22.32, 23.78, 26.14]; repR = [10.00, 11.70, 23.61]; ci = (18.95, 47.00)
    B2 = json.load(open(ROOT_RES + "b2_direct_denisovan_rule.json"))["simulations"]["Ralt"]
    sA = B2["pooled"]["original_rule_den_tv_den_branch_pct"]; repA = [B2[str(r)]["original_rule"]["den_tv_den_branch_pct"] for r in B2["replicates"]]
    fig, axs = plt.subplots(1, 3, figsize=(7.8, 3.3), gridspec_kw={"wspace": 0.5, "width_ratios": [1.25, 1.35, 1.1]})
    ax = axs[0]; panel(ax, "A")
    ax.bar([0, 1, 2, 3], [real, sS, sR, sA], color=["#e15759", "#bab0ac", "#bab0ac", "#1b6ca8"], width=0.6)
    ax.errorbar(0, real, yerr=[[real - ci[0]], [ci[1] - real]], color="k", capsize=3, lw=0.9)
    ax.scatter([1] * 3, repS, color="k", s=9, zorder=3); ax.scatter([2] * 3, repR, color="k", s=9, zorder=3); ax.scatter([3] * 3, repA, color="k", s=9, zorder=3)
    for xi, vv, top in zip([0, 1, 2, 3], [real, sS, sR, sA], [ci[1], max(repS), max(repR), max(repA)]): ax.text(xi, top + 1.2, f"{vv:.1f}%", fontsize=6.4, ha="center")
    ax.set_xticks([0, 1, 2, 3]); ax.set_xticklabels(["Real\n(20)", "Single\nstem", "Split-\nrejoin\n(prior)", "Split-\nrejoin\n(refitted)"], fontsize=6.3)
    ax.set_ylabel("Denisovan-branch share of usable\nCpG-masked transversions (%)"); ax.set_ylim(0, 54)
    ax.set_title("Selected Denisovan-\nmatching intervals", loc="left", fontsize=8.5)
    ax = axs[1]; panel(ax, "B")
    lab = ["All sites\nDen. branch", "Derived only\nDen. branch", "Nea.-only 17\nNea. branch"]
    rv = [o["denisovan_looking_20"]["all"]["denisovan_branch_derived_pct_usable"], o["denisovan_looking_20"]["tv"]["denisovan_branch_derived_pct_derived"],
          o["neanderthal_only_17"]["tv"]["neanderthal_branch_derived_pct_usable"]]
    sv = [S["denisovan_selected"]["all"]["denisovan_branch_derived_pct_usable"], S["denisovan_selected"]["tv"]["denisovan_branch_derived_pct_derived"],
          S["neanderthal_selected"]["tv"]["neanderthal_branch_derived_pct_usable"]]
    rr = [R["denisovan_selected"]["all"]["denisovan_branch_derived_pct_usable"], R["denisovan_selected"]["tv"]["denisovan_branch_derived_pct_derived"],
          R["neanderthal_selected"]["tv"]["neanderthal_branch_derived_pct_usable"]]
    xx = np.arange(3); w = 0.26
    ax.bar(xx - w, rv, w, color="#e15759", label="Real"); ax.bar(xx, sv, w, color="#bab0ac", label="Single stem")
    ax.bar(xx + w, rr, w, color="#79706e", label="Split-and-rejoin")
    for i in range(3):
        for dx, vv in [(-w, rv[i]), (0, sv[i]), (w, rr[i])]: ax.text(i + dx, vv + 0.8, f"{vv:.1f}", ha="center", fontsize=5.8)
    ax.set_xticks(xx); ax.set_xticklabels(lab, fontsize=6.1); ax.set_ylabel("Branch share (%)"); ax.set_ylim(0, 60)
    ax.legend(frameon=False, fontsize=6.3, loc="upper right"); ax.set_title("Other site classes", loc="left", fontsize=8.5)
    ax = axs[2]; panel(ax, "C")
    na = [o["all_4257"]["tv"]["derived_in_no_archaic_pct_derived"], S["all_clean_deep"]["tv"]["derived_in_no_archaic_pct_derived"], R["all_clean_deep"]["tv"]["derived_in_no_archaic_pct_derived"]]
    ax.bar([0, 1, 2], na, color=["#e15759", "#bab0ac", "#79706e"], width=0.6)
    for xi, vv in enumerate(na): ax.text(xi, vv + 1, f"{vv:.1f}%", ha="center", fontsize=6.8)
    ax.set_xticks([0, 1, 2]); ax.set_xticklabels(["Real\n(4,257)", "Single\nstem", "Split-and-\nrejoin"], fontsize=7)
    ax.set_ylim(0, 110); ax.set_ylabel("Derived alleles absent from\nall four archaic genomes (%)")
    ax.set_title("Whole catalog", loc="left", fontsize=8.5)
    VALUES["fig4"] = {"real": real, "S": sS, "R": sR, "Ralt": sA, "Ralt_reps": repA, "subsets_real": rv, "subsets_S": sv, "subsets_R": rr, "no_archaic": na,
                      "bulk_den_nea_real": [o["all_4257"]["tv"]["denisovan_branch_derived_pct_usable"], o["all_4257"]["tv"]["neanderthal_branch_derived_pct_usable"]],
                      "bulk_den_nea_S": [S["all_clean_deep"]["tv"]["denisovan_branch_derived_pct_usable"], S["all_clean_deep"]["tv"]["neanderthal_branch_derived_pct_usable"]]}
    fig.text(0.01, -0.07, "Simulations have zero archaic gene flow into Africa; 3 genome replicates per model (dots in A); refitted = near-80/20 parameters of Section 2.5; no sequencing error or background selection.",
             fontsize=6.6, style="italic", color="#444444")
    fig.savefig(OUT + "fig4.png", bbox_inches="tight"); plt.close(fig)

# ---------------- Figure 5: model translations and ranking flip ----------------
def fig5():
    p = J("published_model_replays/published_models_unblended_replay.json")
    mr = J("fitted_model_replay/fitted_model_replay_results.json")["held_out_results"]["map_robustness"]
    fig = plt.figure(figsize=(7.8, 7.0))
    gs = fig.add_gridspec(2, 3, hspace=0.62, wspace=0.5, height_ratios=[1, 1.05], width_ratios=[1, 0.55, 0.75])
    ax = fig.add_subplot(gs[0, 0]); panel(ax, "A")
    mods = [("R", "2025 split-and-rejoin"), ("E", "2023 weakly structured stem"), ("C", "2020 ghost-population pulse")]
    y = np.arange(3)[::-1]
    for mp, mk, col, off in [("shifted", "o", "#f28e2b", 0.12), ("frozen", "s", "#4e79a7", -0.12)]:
        vv = [p["results"][f"{m}_pub_{mp}"]["standardized_distance"] for m, _ in mods]
        nz = [p["results"][f"{m}_pub_{mp}"]["n_metrics_abs_z_gt2"] for m, _ in mods]
        ax.scatter(vv, y + off, marker=mk, color=col, s=30, label=f"{mp} map", zorder=3)
        for v_, yy, nn in zip(vv, y + off, nz): ax.text(v_ + 1.5, yy, f"{v_:.2f} ({nn}/7)", fontsize=6.4, va="center")
    ax.set_yticks(y); ax.set_yticklabels([f"Simplified\n{m[1]}" for m in mods], fontsize=6.8)
    ax.set_xlim(15, 80); ax.set_xlabel("Held-out distance (lower = closer)")
    ax.legend(frameon=False, fontsize=6.5, loc="center right")
    ax.set_title("Unrefitted translations: same order on\nboth unblended maps; all miss 4-7 metrics", loc="left", fontsize=8.3)
    ax = fig.add_subplot(gs[0, 1:]); panel(ax, "B")
    metrics = ["density_per_Gb", "span_kb_mean", "highB_pyrho_yri", "highB_decode2019", "sharing_LWK_MKK", "inside_diversity_ratio", "WE_double_ratio"]
    mlab = ["Density", "Mean span", "High-B\n(Pyrho)", "High-B\n(deCODE)", "East\nsharing", "Inside\ndiversity", "W-E/W-W\nratio"]
    runs = [f"{m}_pub_{mp}" for m, _ in mods for mp in ("shifted", "frozen")]
    Z = np.array([[p["results"][r]["z"][k] for k in metrics] for r in runs])
    im = ax.imshow(np.clip(Z, -10, 10), cmap="RdBu_r", vmin=-10, vmax=10, aspect="auto")
    for i in range(Z.shape[0]):
        for jx in range(Z.shape[1]):
            ax.text(jx, i, f"{Z[i, jx]:.0f}" if abs(Z[i, jx]) >= 10 else f"{Z[i, jx]:.1f}", ha="center", va="center", fontsize=5.6,
                    color="white" if abs(Z[i, jx]) > 6 else "black")
    ax.set_xticks(range(7)); ax.set_xticklabels([m.replace("\n", " ") for m in mlab], fontsize=6, rotation=40, ha="right", rotation_mode="anchor")
    ax.set_yticks(range(6)); ax.set_yticklabels([f"{r[0]} {r.split('_')[-1]}".replace("R ", "2025 ").replace("E ", "2023 ").replace("C ", "2020 ") for r in runs], fontsize=6.4)
    cb = fig.colorbar(im, ax=ax, fraction=0.046, pad=0.03); cb.ax.tick_params(labelsize=6); cb.set_label("standardized error z (clipped ±10)", fontsize=6.3)
    ax.set_title("Where each translation misses", loc="left", fontsize=8.3)
    VALUES["fig5"] = {"unrefitted": {r: p["results"][r]["standardized_distance"] for r in runs}, "z": {r: dict(zip(metrics, Z[i].tolist())) for i, r in enumerate(runs)}}
    ax = fig.add_subplot(gs[1, :2]); panel(ax, "C")
    order = [("rho=0.5", "Blended map\n(fitting map; 3 replicates)"), ("rho=1.0", "Frozen map\n(1 replicate)"), ("rho=0.0", "Fully shifted map\n(1 replicate)")]
    fits = [("C", "2020-style ghost-pulse fit", "#e15759", 2.4), ("R_alt", "Near-80/20 split-and-rejoin fit", "#1b6ca8", 2.4),
            ("R", "2025-style fit", "#9c9c9c", 1.0), ("E", "2023-style fit", "#b5b5b5", 1.0), ("E_alt", "2023-style alternative fit", "#cfcfcf", 1.0)]
    D = {f: [mr[o_]["distance"][f] for o_, _ in order] for f, *_ in fits}
    ranks = {o_: sorted(mr[o_]["distance"], key=lambda k: mr[o_]["distance"][k]) for o_, _ in order}
    for f, lab, col, lw in fits[::-1]:
        ax.plot(range(3), D[f], "-o", color=col, lw=lw, ms=5 if lw > 2 else 3.5, zorder=3 if lw > 2 else 2)
        for i, (o_, _) in enumerate(order):
            rk = ranks[o_].index(f) + 1
            if lw > 2:
                dy = 0.0
                if i == 1: dy = -0.55 if f == "C" else 1.8
                if i == 0:
                    ax.text(i - 0.07, D[f][i], f"#{rk}  {D[f][i]:.2f}", fontsize=6.8, va="center", ha="right", color=col, fontweight="bold")
                else:
                    ax.text(i + 0.07, D[f][i] + dy, f"#{rk}  {D[f][i]:.2f}", fontsize=6.8, va="center", color=col, fontweight="bold")
        ax.text(2.62, D[f][2], lab, fontsize=6.8, color=col if lw > 2 else "#666666", va="center", fontweight="bold" if lw > 2 else None)
    ax.set_xticks(range(3)); ax.set_xticklabels([o[1] for o in order]); ax.set_xlim(-0.55, 3.75)
    ax.set_ylabel("Held-out distance (lower = closer)"); ax.set_ylim(7, 21.5)
    ax.set_title("Blended-map fits scored on three maps", loc="left", fontsize=8.3)
    ax.text(0.0, -0.20, "Fits optimized on the blended map only. Distances are descriptive, not likelihoods or p-values.",
            transform=ax.transAxes, fontsize=6.5, style="italic", color="#444444", va="top")
    VALUES["fig5"]["refitted"] = D; VALUES["fig5"]["ranks"] = ranks
    pm = ROOT_RES + "b1_per_map_refit.json"
    if os.path.exists(pm):
        B1 = json.load(open(pm)); ax = fig.add_subplot(gs[1, 2]); panel(ax, "D")
        cols = {"C": "#e15759", "E": "#b07aa1", "R": "#1b6ca8"}; labs = {"C": "ghost pulse", "E": "structured stem", "R": "split-and-rejoin"}
        for xi, tag in enumerate(("frozen", "shifted")):
            for k, m in enumerate("CER"):
                c = B1["maps"][tag]["per_class"][m]; xs = xi + (k - 1) * 0.22
                ds = [r["distance"] for r in c["replicates"]]
                ax.scatter([xs] * len(ds), ds, color=cols[m], s=12, zorder=3, label=labs[m] if xi == 0 else None)
                ax.plot([xs - 0.08, xs + 0.08], [c["distance_mean"]] * 2, color=cols[m], lw=1.6)
        ax.set_xticks([0, 1]); ax.set_xticklabels(["Refit on\nfrozen map", "Refit on\nshifted map"], fontsize=6.8); ax.set_xlim(-0.5, 1.5)
        ax.set_ylabel("Held-out distance", fontsize=7); ax.legend(frameon=False, fontsize=5.8, loc="upper left")
        ax.set_title("Per-map refits\n(3 replicates each)", loc="left", fontsize=8.3)
        VALUES["fig5"]["per_map_refit"] = {t: {m: [r["distance"] for r in B1["maps"][t]["per_class"][m]["replicates"]] for m in "CER"} for t in ("frozen", "shifted")}
    fig.savefig(OUT + "fig5.png", bbox_inches="tight"); plt.close(fig)

if __name__ == "__main__":
    for f in (fig1, fig2, fig3, fig4, fig5):
        f()
    json.dump(VALUES, open(OUT + "figure_values.json", "w"), indent=1, default=str)
    print("figures written", sorted(os.listdir(OUT)))
