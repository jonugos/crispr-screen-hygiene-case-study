"""Step 8a: Generate 4 Publication-Grade Okabe-Ito Figures (PNG 300 DPI + Vector PDF).

Figures produced in `figures/` and PNGs copied to the conversation artifact directory:
1. fig1_discovery_architecture_and_exploratory_screen
2. fig2_multi_cohort_functional_replication
3. fig3_human_tumors_multiomics_and_proteomics
4. fig4_mechanistic_causal_model_and_adversarial_robustness
"""

from __future__ import annotations

import json
import shutil
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
RES = ROOT / "results"
ADV = RES / "adversarial"
SEL = RES / "selectivity_pharmacology"
FIG = ROOT / "figures"
FIG.mkdir(parents=True, exist_ok=True)
_art_env = os.environ.get("OGC_ARTIFACT_DIR", "").strip()
ART = Path(_art_env) if _art_env else None

# Okabe-Ito colorblind-safe palette
OI = {
    "blue": "#0072B2",
    "vermillion": "#D55E00",
    "green": "#009E73",
    "orange": "#E69F00",
    "purple": "#CC79A7",
    "sky": "#56B4E9",
    "yellow": "#F0E442",
    "black": "#1A1A1A",
    "grey": "#8C8C8C",
    "lightgrey": "#D9D9D9",
}

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["DejaVu Sans", "Arial", "Helvetica"],
    "font.size": 9,
    "axes.titlesize": 10.5,
    "axes.titleweight": "bold",
    "axes.labelsize": 9.5,
    "xtick.labelsize": 8.5,
    "ytick.labelsize": 8.5,
    "legend.fontsize": 8,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "savefig.dpi": 300,
})


def save_fig(fig: plt.Figure, stem: str) -> None:
    png_path = FIG / f"{stem}.png"
    pdf_path = FIG / f"{stem}.pdf"
    fig.savefig(png_path, dpi=300, bbox_inches="tight", facecolor="white")
    fig.savefig(pdf_path, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    if ART is not None and ART.exists():
        shutil.copy2(png_path, ART / png_path.name)
    print(f"Saved {png_path.name} and {pdf_path.name}")


def make_fig1() -> None:
    manifest = json.loads((ROOT / "data" / "partitions" / "cohort_lock_manifest.json").read_text(encoding="utf-8"))
    exp_df = pd.read_csv(RES / "exploratory_broad2d_all_results.csv")
    rep_df = pd.read_csv(RES / "confirmatory_functional_replication.csv")

    fig, axes = plt.subplots(2, 2, figsize=(14.5, 10.4))
    plt.subplots_adjust(hspace=0.34, wspace=0.34)

    # Panel A: Partition Architecture (Model Counts & Patient Disjointness)
    ax = axes[0, 0]
    labels = [
        "All Paired 24Q4 Models",
        "Exploratory Broad 2D",
        "Holdout Broad 2D\n(0 Donor Overlap)",
        "Sanger Strict Disjoint\n(0 Donor/Deriv Overlap)",
        "Mixed/Unknown 2DS\n(0 3D in DepMap 24Q4)",
        "PRISM 24Q2 Drug Panel",
    ]
    cnt = manifest["counts"]
    vals = [
        cnt["paired_crispr_expr_cn_24q4"],
        cnt["Exploratory_Broad2D_models"],
        cnt["Holdout_Broad2D_models"],
        cnt["Confirm_Sanger_SCORE_donor_disjoint"],
        cnt["Confirm_MixedUnknown_2DS_strict_disjoint"],
        cnt["PRISM_Extended_models"],
    ]
    colors = [OI["grey"], OI["blue"], OI["green"], OI["sky"], OI["orange"], OI["purple"]]
    y = np.arange(len(labels))
    bars = ax.barh(y, vals, color=colors, edgecolor="none", height=0.62)
    ax.set_yticks(y)
    ax.set_yticklabels(labels)
    ax.invert_yaxis()
    ax.set_xlabel("Cancer Models (N)")
    ax.set_title("A. Strictly Disjoint 2D Partition Lock (Seed=20261130)")
    ax.set_xlim(0, max(vals) * 1.24)
    for bar, v in zip(bars, vals):
        ax.text(v + 18, bar.get_y() + bar.get_height() / 2, f"N={v:,}", va="center", fontsize=8.5, fontweight="bold")
    ax.text(0.98, 0.56, "Donor/derivative overlap = 0\nacross all 4 2D cohorts\n(0 3D models in 24Q4)",
            transform=ax.transAxes, ha="right", va="center", fontsize=8,
            bbox=dict(boxstyle="round,pad=0.35", fc="#F5F8FA", ec=OI["blue"], lw=0.8))

    # Panel B: Exploratory Broad 2D Volcano (251 Hypotheses + Benchmarks)
    ax = axes[0, 1]
    neg_or = exp_df[exp_df["Family"] == "Benchmark_Negative_OR"].copy()
    pos_b = exp_df[exp_df["Family"] == "Benchmark_Positive"].copy()
    cand = exp_df[~exp_df["Family"].isin(["Benchmark_Negative_OR", "Benchmark_Positive"])].copy()

    def neglog10p(s: pd.Series) -> np.ndarray:
        return -np.log10(np.clip(s.to_numpy(dtype=float), 1e-60, 1.0))

    ax.scatter(neg_or["M2_beta_lineage_adj"], neglog10p(neg_or["M2_p"]),
               c=OI["lightgrey"], s=24, alpha=0.85, label="50 Negative OR* Controls", zorder=2)
    non_sig = cand[cand["M2_q_BH_global"].fillna(1.0) >= 0.05]
    sig = cand[cand["M2_q_BH_global"].fillna(1.0) < 0.05]
    ax.scatter(non_sig["M2_beta_lineage_adj"], neglog10p(non_sig["M2_p"]),
               c=OI["grey"], s=26, alpha=0.65, label=f"Rejected / Null Hypotheses (n={len(non_sig)})", zorder=3)
    ax.scatter(sig["M2_beta_lineage_adj"], neglog10p(sig["M2_p"]),
               c=OI["blue"], s=38, alpha=0.9, label=f"FDR < 0.05 Hits (n={len(sig)})", zorder=4)
    ax.scatter(pos_b["M2_beta_lineage_adj"], neglog10p(pos_b["M2_p"]),
               c=OI["vermillion"], marker="D", s=44, label=f"Positive Benchmarks (n={len(pos_b)})", zorder=5)

    # Annotate key points cleanly without overlap
    highlights = [
        ("CDS2", (-0.19, 47.0), "CDS1low->CDS2"),
        ("UXS1", (-0.25, 22.0), "UGDH->UXS1"),
        ("PRKAR1A", (-0.28, 16.5), "GNAI2/PRKACA->PRKAR1A"),
        ("FDPS", (-0.29, 11.5), "HMGCS1/SQLE->FDPS"),
        ("TUBB4B", (-0.29, 7.0), "Neg_TUBB->TUBB4B"),
        ("UROD", (-0.28, 2.8), "ALAS1->UROD"),
    ]
    for tgt, text_xy, txt in highlights:
        sub = exp_df[exp_df["Target_Y"] == tgt].sort_values("M2_p")
        if len(sub):
            row = sub.iloc[0]
            xv = float(row["M2_beta_lineage_adj"])
            yv = float(np.clip(-np.log10(max(float(row["M2_p"]), 1e-60)), 0, 52))
            ax.annotate(txt, xy=(xv, yv), xytext=text_xy,
                        fontsize=7.4, fontweight="bold", ha="left" if text_xy[0] > -0.21 else "left",
                        arrowprops=dict(arrowstyle="-", color="#444444", lw=0.7))
    ax.axvline(0.0, color="#444444", linestyle="--", lw=0.8)
    ax.axhline(-np.log10(0.05), color=OI["vermillion"], linestyle=":", lw=0.9)
    ax.set_xlabel("Lineage & Growth Adjusted Effect (M2_beta)")
    ax.set_ylabel("-log10(M2 p-value)")
    ax.set_title("B. Exploratory Screen (N=567): 251 Curated/Scan Tests + Controls")
    ax.legend(loc="upper right", frameon=True, framealpha=0.92, fontsize=7.5)

    # Panel C: Positive vs Negative Benchmark Calibration (Exploratory)
    ax = axes[1, 0]
    cal_items = []
    for _, r in pos_b.sort_values("M2_beta_lineage_adj").iterrows():
        cal_items.append((f"{r['Predictor_X'].replace('_Low','low').replace('_Expr','')}->{r['Target_Y']}",
                          float(r["M2_beta_lineage_adj"]), float(r["M2_se_hc3"]), OI["vermillion"]))
    # Add median negative OR* control
    cal_items.append(("Median 50 OR* Controls", float(neg_or["M2_beta_lineage_adj"].median()),
                      float(neg_or["M2_se_hc3"].median()), OI["grey"]))
    yc = np.arange(len(cal_items))
    for i, (lbl, b, se, col) in enumerate(cal_items):
        ax.errorbar(b, i, xerr=1.96 * se, fmt="o", color=col, ecolor=col, elinewidth=1.4, capsize=3, markersize=5.5)
    ax.axvline(0.0, color="#444444", linestyle="--", lw=0.9)
    ax.set_yticks(yc)
    ax.set_yticklabels([x[0] for x in cal_items], fontsize=8)
    ax.invert_yaxis()
    ax.set_xlabel("M2_beta +/- 95% CI (HC3)")
    ax.set_title("C. Method Calibration: Positive SL Benchmarks vs Null OR* Controls")

    # Panel D: Hypothesis Funnel & Phase G Adversarial Attrition
    ax = axes[1, 1]
    stages = [
        "Phase B Catalogue\n(13 Disciplines)",
        "Exploratory Tests\n(L1-L5 + 76,925 Scan)",
        "Exploratory FDR < 0.05\n(Non-Benchmark Hits)",
        "Holdout + Sanger\nBroad 2D Replicated",
        "Survives PC10+TF &\nDirectional Asymmetry",
        "Clears Prospective Unused +\nAuthentic 3D Organoid Gates",
    ]
    counts_funnel = [108, 251, int(len(sig)), 4, 3, 0]
    notes = [
        "108 hypotheses",
        "251 curated + 76,925 scan",
        "39 hits (212 rejected)",
        "C1(PRKACA), C2, C3, C4 (2D)",
        "PRKACA, C3, C4 (C2 fails asym.)",
        "0 cleared (GO/NO-GO audit)",
    ]
    yf = np.arange(len(stages))
    cols_f = [OI["sky"], OI["blue"], OI["blue"], OI["green"], OI["orange"], OI["vermillion"]]
    bars_f = ax.barh(yf, [max(c, 2) for c in counts_funnel], color=cols_f, height=0.58)
    ax.set_xscale("log")
    ax.set_xlim(1, 1200)
    ax.set_yticks(yf)
    ax.set_yticklabels(stages, fontsize=8)
    ax.invert_yaxis()
    ax.set_xlabel("Surviving Items (log scale; 0 plotted at floor)")
    ax.set_title("D. Falsification Funnel Across Discovery & Phase G Audit")
    for bar, c, nt in zip(bars_f, counts_funnel, notes):
        xpos = max(c, 2) * 1.15
        ax.text(xpos, bar.get_y() + bar.get_height() / 2, f"{c} ({nt})", va="center", fontsize=7.8)

    fig.suptitle("Figure 1. Zero-Leakage Pan-Cancer Discovery Architecture, Calibration, and Falsification Funnel",
                 fontsize=12.5, fontweight="bold", y=0.995)
    save_fig(fig, "fig1_discovery_architecture_and_exploratory_screen")


def make_fig2() -> None:
    rep_df = pd.read_csv(RES / "confirmatory_functional_replication.csv")
    meta_df = pd.read_csv(ADV / "cross_cohort_meta_analysis.csv")
    ctx3d = pd.read_csv(RES / "confirmatory_3d_vs_2d_context.csv")
    prism = pd.read_csv(RES / "confirmatory_prism_drugs.csv")

    fig = plt.figure(figsize=(14.5, 10.8))
    gs = fig.add_gridspec(2, 2, width_ratios=[1.25, 1.0], height_ratios=[1.1, 1.0], hspace=0.35, wspace=0.32)

    # Panel A: Multi-Cohort Forest Plot (Exploratory, Holdout, Sanger_StrictDisjoint, Mixed2DS_Disjoint, ValOnly3_RE)
    ax = fig.add_subplot(gs[:, 0])
    pairs = [
        ("C2: Loss_6p21 -> TUBB4B", "Loss_6p21_3_NegCN", "TUBB4B", "C2_6p21_HLA_TUBB4B"),
        ("C2: Neg_TUBB_Expr -> TUBB4B", "Neg_TUBB_Expr", "TUBB4B", "C2_6p21_HLA_TUBB4B"),
        ("C1(rev): PRKACA_Expr -> PRKAR1A", "PRKACA_Expr", "PRKAR1A", "C1_PKA_SignalingTrap"),
        ("C1(abandoned): PKA_Flux -> PRKAR1A", "PKA_Flux_Composite", "PRKAR1A", "C1_PKA_SignalingTrap"),
        ("C4: HMGCS1_Expr -> FDPS (2D Only)", "HMGCS1_Expr", "FDPS", "C4_Mevalonate_SQLE_FDPS"),
        ("C3: ALAS1_Expr -> UROD", "ALAS1_Expr", "UROD", "C3_Porphyrin_ALAS1_UROD"),
        ("C5(neg): ALG1_Expr -> MPDU1", "ALG1_Expr", "MPDU1", "C5_Dolichol_ALG1_MPDU1"),
    ]
    cohorts = [
        ("Exploratory_Broad2D", "Exploratory 2D (N=567)", OI["grey"], "s"),
        ("Holdout_Broad2D", "Holdout 2D (N=238)", OI["blue"], "o"),
        ("Confirm_Sanger_StrictDisjoint", "Sanger Strict Disjoint (N=240)", OI["green"], "^"),
        ("Confirm_MixedUnknown_2DS_Disjoint", "Mixed/Unk 2DS (N=41, not 3D)", OI["orange"], "D"),
    ]

    yticks = []
    ylabels = []
    ypos = 0.0
    for pname, px, py, prog in pairs:
        sub_m = meta_df[(meta_df["Predictor_X"] == px) & (meta_df["Target_Y"] == py)]
        re_b = float(sub_m.iloc[0]["ValOnly3_RE_beta"]) if len(sub_m) else np.nan
        re_se = float(sub_m.iloc[0]["ValOnly3_RE_se"]) if len(sub_m) else np.nan
        re_p = float(sub_m.iloc[0]["ValOnly3_RE_p"]) if len(sub_m) else np.nan

        for offset_i, (coh_key, coh_lbl, col, mk) in enumerate(cohorts):
            r = rep_df[(rep_df["Cohort"] == coh_key) & (rep_df["Predictor_X"] == px) & (rep_df["Target_Y"] == py)]
            if len(r):
                b = float(r.iloc[0]["M2_beta"])
                se = float(r.iloc[0]["M2_se"])
                ci_lo = float(r.iloc[0]["M2_ci_low"]) if "M2_ci_low" in r.columns else b - 1.96 * se
                ci_hi = float(r.iloc[0]["M2_ci_high"]) if "M2_ci_high" in r.columns else b + 1.96 * se
                p = float(r.iloc[0]["M2_p"])
                yy = ypos + offset_i * 0.22
                ax.errorbar(b, yy, xerr=[[b - ci_lo], [ci_hi - b]], fmt=mk, color=col, ecolor=col,
                            elinewidth=1.3, capsize=2.8, markersize=5.2,
                            label=coh_lbl if ypos == 0 else None)
                if p < 0.05:
                    ax.text(ci_lo - 0.008, yy, "*", ha="right", va="center", color=col, fontsize=10, fontweight="bold")
        if np.isfinite(re_b):
            yy_re = ypos + 4 * 0.22
            ax.errorbar(re_b, yy_re, xerr=1.96 * re_se, fmt="*", color=OI["vermillion"], ecolor=OI["vermillion"],
                        elinewidth=1.6, capsize=3.2, markersize=8.0,
                        label="Disjoint 2D Val RE Meta (H+S+M)" if ypos == 0 else None)
            ax.text(0.115, yy_re, f"Val RE p={re_p:.1e}", va="center", ha="left", fontsize=7.6, color=OI["vermillion"], fontweight="bold")

        yticks.append(ypos + 0.44)
        ylabels.append(pname)
        ax.axhline(ypos + 1.15, color="#ECECEC", lw=0.8)
        ypos += 1.45

    ax.axvline(0.0, color="#333333", linestyle="--", lw=1.0)
    ax.set_yticks(yticks)
    ax.set_yticklabels(ylabels, fontsize=8.5, fontweight="bold")
    ax.invert_yaxis()
    ax.set_xlim(-0.49, 0.28)
    ax.set_xlabel("Lineage & Growth Adjusted Effect M2_beta (+/- 95% t-CI)")
    ax.set_title("A. Corrected 2D Replication Across Strictly Disjoint Cohorts")
    ax.legend(loc="lower left", frameon=True, framealpha=0.95, fontsize=7.6)

    # Panel B: Published NextGen 3D vs 2D Summary Means (Neiswender et al. 2026)
    ax = fig.add_subplot(gs[0, 1])
    ctx_sub = ctx3d.sort_values("MeanDifference").copy()
    y3 = np.arange(len(ctx_sub))
    ax.scatter(ctx_sub["AdherentMean"], y3, color=OI["blue"], marker="o", s=45, label="2D Adherent Summary (N=433)", zorder=3)
    ax.scatter(ctx_sub["OrganoidsMean"], y3, color=OI["vermillion"], marker="D", s=45, label="Published 3D Organoids Summary (N=94)", zorder=4)
    for idx_i, (_, r) in enumerate(ctx_sub.iterrows()):
        ax.plot([r["AdherentMean"], r["OrganoidsMean"]], [idx_i, idx_i], color="#666666", lw=1.2, zorder=2)
    ax.axvline(0.0, color="#333333", linestyle="--", lw=0.8)
    ax.axvline(-0.5, color=OI["grey"], linestyle=":", lw=0.8)
    ax.set_yticks(y3)
    ax.set_yticklabels(ctx_sub["Gene"], fontsize=8.2, fontweight="bold")
    ax.invert_yaxis()
    ax.set_xlabel("Mean CRISPR Gene Effect (Negative = More Essential)")
    ax.set_title("B. Published NextGen Summary: 3D vs 2D Essentiality Shift")
    ax.legend(loc="lower left", fontsize=7.6, frameon=True)

    # Panel C: PRISM 24Q2 Pharmacological Reality Check
    ax = fig.add_subplot(gs[1, 1])
    selected_drugs = [
        ("C1", "CGS-15943 (ADORA antag.)", "CGS-15943", "C1_PKA_cAMP_PDE"),
        ("C1", "MRS-1220 (ADORA2B/3 antag.)", "MRS-1220", "C1_PKA_cAMP_PDE"),
        ("C1", "COLFORSIN-DAPROATE (ADCY act.)", "COLFORSIN-DAPROATE", "C1_PKA_cAMP_PDE"),
        ("C1", "FORSKOLIN (ADCY act.)", "FORSKOLIN", "C1_PKA_cAMP_PDE"),
        ("C1", "ROFLUMILAST (PDE4 inh.)", "ROFLUMILAST", "C1_PKA_cAMP_PDE"),
        ("C2", "PLINABULIN (Tubulin depol.)", "PLINABULIN", "C2_6p21_Microtubule"),
        ("C2", "CEVIPABULIN (Tubulin binder)", "CEVIPABULIN", "C2_6p21_Microtubule"),
        ("C2", "PACLITAXEL (Taxane)", "PACLITAXEL", "C2_6p21_Microtubule"),
        ("C4", "SIMVASTATIN (HMGCR inh.)", "SIMVASTATIN", "C4_Mevalonate_Bisphosph_Statin"),
        ("Ctrl", "NUTLIN-3 (TP53-WT bench.)", "NUTLIN-3", "NegCtrl_MDM2_TP53WT"),
    ]
    rows_p = []
    for prog_t, lbl, dname, grp in selected_drugs:
        sub = prism[(prism["Group"] == grp) & (prism["Drug_Name"] == dname)].sort_values("M2_p")
        if len(sub):
            r = sub.iloc[0]
            rows_p.append((lbl, float(r["M2_beta_lineage_growth"]), float(r["M2_q_BH_within_group"]), prog_t))
    yp = np.arange(len(rows_p))
    cols_p = []
    for _, b, q, _ in rows_p:
        if q < 0.05 and b < 0:
            cols_p.append(OI["green"])
        elif q < 0.05 and b > 0:
            cols_p.append(OI["vermillion"])
        else:
            cols_p.append(OI["orange"] if b > 0 else OI["sky"])
    bars_p = ax.barh(yp, [r[1] for r in rows_p], color=cols_p, height=0.62)
    ax.axvline(0.0, color="#222222", lw=0.9)
    ax.set_yticks(yp)
    ax.set_yticklabels([r[0] for r in rows_p], fontsize=8)
    ax.invert_yaxis()
    ax.set_xlabel("M2_beta (LFC vs Biomarker; <0 Sensitizes, >0 Resists)")
    ax.set_title("C. PRISM 24Q2 Drug Response & Resistance Inversions")
    for i, (lbl, b, q, _) in enumerate(rows_p):
        tag = f"q={q:.3f}" if q >= 0.001 else f"q={q:.1e}"
        ax.text(b + (0.02 if b >= 0 else -0.02), i, tag, va="center", ha="left" if b >= 0 else "right", fontsize=7.3)
    ax.set_xlim(-0.55, 0.72)

    fig.suptitle("Figure 2. Corrected Disjoint 2D CRISPR Replication, NextGen 3D-vs-2D Summary Context, and PRISM Drug Sensitivity",
                 fontsize=12.5, fontweight="bold", y=0.995)
    save_fig(fig, "fig2_multi_cohort_functional_replication")


def make_fig3() -> None:
    tcga_sum = json.loads((RES / "tcga_pancan_summary.json").read_text(encoding="utf-8"))
    msk_sum = json.loads((RES / "msk_clinical_validation_summary.json").read_text(encoding="utf-8"))
    msk_ct = pd.read_csv(RES / "msk50k_hla_loh_by_cancer_type.csv")
    cptac = pd.read_csv(RES / "cptac_proteogenomic_validation.csv")
    sel = json.loads((SEL / "selectivity_pharmacology_summary.json").read_text(encoding="utf-8"))

    fig, axes = plt.subplots(2, 2, figsize=(15.2, 10.6))
    plt.subplots_adjust(hspace=0.38, wspace=0.46)

    # Panel A: TCGA PanCanAtlas (N=9,573) 6p21 Loss Top Cancers & Immune Subtypes
    ax = axes[0, 0]
    top_c = tcga_sum["C2_TCGA"]["Top_6p21_loss_cancers"]
    imm_c = tcga_sum["C2_TCGA"]["Immune_Subtype_6p21_loss_pct"]
    lbl_a = [f"{k} (TCGA)" for k in top_c.keys()] + [k.split(" (")[0] for k in imm_c.keys()]
    val_a = list(top_c.values()) + list(imm_c.values())
    col_a = [OI["blue"]] * len(top_c) + [OI["vermillion"]] * len(imm_c)
    ya = np.arange(len(lbl_a))
    bars = ax.barh(ya, val_a, color=col_a, height=0.64)
    ax.axhline(len(top_c) - 0.5, color="#444444", linestyle="--", lw=0.8)
    ax.set_yticks(ya)
    ax.set_yticklabels(lbl_a, fontsize=7.8)
    ax.invert_yaxis()
    ax.set_xlabel("6p21 / TUBB Loss Prevalence (%)")
    ax.set_title("A. TCGA (N=9,573): 6p21 Loss by Histology & Immune Subtype")
    ax.set_xlim(0, max(val_a) * 1.18)
    for bar, v in zip(bars, val_a):
        ax.text(v + 0.8, bar.get_y() + bar.get_height() / 2, f"{v:.1f}%", va="center", fontsize=7.5)
    ax.text(0.97, 0.36, f"HLA-A vs TUBB CNA r = {tcga_sum['C2_TCGA']['CNA_HLA_A_vs_TUBB_Pearson_r']:.4f}\n"
                        f"TUBB4B mRNA beta = -0.535\n(p = 8.15e-46)",
            transform=ax.transAxes, ha="right", va="bottom", fontsize=7.8,
            bbox=dict(boxstyle="round,pad=0.35", fc="#F5F8FA", ec=OI["blue"], lw=0.8))

    # Panel B: MSK-IMPACT 50K (N=29,799) HLA-I LOH Rates + Met/WGD Stratification
    ax = axes[0, 1]
    msk50 = msk_sum["msk_impact_50k_2026"]
    top_m = msk_ct.sort_values("HLA_LOH_pct", ascending=False).head(10)
    strat_lbl = ["Diploid Tumors", "WGD+ Tumors (p=4.5e-247)", "Primary Tumors", "Metastases (p=1.7e-19)"]
    strat_val = [msk50["hla_loh_diploid_pct"], msk50["hla_loh_WGD_pct"],
                 msk50["hla_loh_primary_pct"], msk50["hla_loh_metastasis_pct"]]
    lbl_b = list(top_m["CANCER_TYPE"]) + strat_lbl
    val_b = list(top_m["HLA_LOH_pct"]) + strat_val
    col_b = [OI["sky"]] * len(top_m) + [OI["green"], OI["vermillion"], OI["blue"], OI["orange"]]
    yb = np.arange(len(lbl_b))
    bars_b = ax.barh(yb, val_b, color=col_b, height=0.64)
    ax.axhline(len(top_m) - 0.5, color="#444444", linestyle="--", lw=0.8)
    ax.set_yticks(yb)
    ax.set_yticklabels(lbl_b, fontsize=7.8)
    ax.invert_yaxis()
    ax.set_xlabel("Class I HLA-LOH Frequency (%)")
    ax.set_title("B. MSK-50K (N=29,799 Evaluable): HLA-I LOH & WGD Enrichment")
    ax.set_xlim(0, 72)
    for bar, v in zip(bars_b, val_b):
        ax.text(v + 0.8, bar.get_y() + bar.get_height() / 2, f"{v:.1f}%", va="center", fontsize=7.5)

    # Panel C: CPTAC Proteogenomics Heatmap Across 8 Cohorts (N=989)
    ax = axes[1, 0]
    cohorts = sorted(cptac["Cohort"].unique())
    tests_keep = [
        ("mRNA_vs_Protein", "PRKAR1A", "PRKAR1A mRNA->Prot"),
        ("mRNA_vs_Protein", "PRKACA", "PRKACA mRNA->Prot"),
        ("mRNA_vs_Protein", "GNAI2", "GNAI2 mRNA->Prot"),
        ("mRNA_vs_Protein", "ACSL4", "ACSL4 mRNA->Prot"),
        ("Protein_PKA_vs_PRKAR1A", "GNAI2+PRKACA+ACSL4->PRKAR1A_Prot", "Prot PKA->PRKAR1A"),
        ("CNA_vs_Protein_TUBB", "TUBB_CNA->TUBB_Prot", "TUBB CNA->Prot"),
        ("mRNA_vs_Protein", "TUBB", "TUBB mRNA->Prot"),
        ("mRNA_vs_Protein", "TUBB4B", "TUBB4B mRNA->Prot"),
        ("mRNA_vs_Protein", "FDPS", "FDPS mRNA->Prot"),
        ("mRNA_vs_Protein", "UROD", "UROD mRNA->Prot"),
    ]
    mat = np.full((len(tests_keep), len(cohorts)), np.nan)
    pmat = np.full((len(tests_keep), len(cohorts)), np.nan)
    for i, (tname, gp, _) in enumerate(tests_keep):
        for j, coh in enumerate(cohorts):
            sub = cptac[(cptac["Cohort"] == coh) & (cptac["Test"] == tname) & (cptac["Gene_or_Pair"] == gp)]
            if len(sub):
                mat[i, j] = float(sub.iloc[0]["Stat_r_or_beta"])
                pmat[i, j] = float(sub.iloc[0]["p_value"])
    im = ax.imshow(mat, cmap="RdBu_r", vmin=-0.85, vmax=0.85, aspect="auto")
    ax.set_xticks(np.arange(len(cohorts)))
    ax.set_xticklabels([c.replace("_cptac_", "\n") for c in cohorts], fontsize=7.5, rotation=30, ha="right")
    ax.set_yticks(np.arange(len(tests_keep)))
    ax.set_yticklabels([t[2] for t in tests_keep], fontsize=8)
    for i in range(mat.shape[0]):
        for j in range(mat.shape[1]):
            if np.isfinite(mat[i, j]):
                star = "*" if pmat[i, j] < 0.05 else ""
                txtcol = "white" if abs(mat[i, j]) > 0.5 else "black"
                ax.text(j, i, f"{mat[i,j]:.2f}{star}", ha="center", va="center", fontsize=6.6, color=txtcol)
    cbar = fig.colorbar(im, ax=ax, fraction=0.04, pad=0.03)
    cbar.set_label("Spearman rho (* p < 0.05)", fontsize=8)
    ax.set_title("C. CPTAC MS Proteogenomics (8 Cohorts, N=989): Concordance & Buffering")

    # Panel D: GTEx v10 Normal Tissue Expression Envelope (Therapeutic Index Check)
    ax = axes[1, 1]
    gtex = sel["gtex_54_tissues"]
    glist = ["PRKAR1A", "PRKACA", "GNAI2", "ACSL4", "TUBB", "TUBB4B"]
    yg = np.arange(len(glist))
    medians = [gtex[g]["median_across_tissues"] for g in glist]
    mins = [gtex[g]["min"] for g in glist]
    maxs = [gtex[g]["max"] for g in glist]
    cols_g = [OI["vermillion"], OI["orange"], OI["sky"], OI["green"], OI["blue"], OI["purple"]]
    for i, (g, md, mn, mx, col) in enumerate(zip(glist, medians, mins, maxs, cols_g)):
        ax.plot([mn, mx], [i, i], color=col, lw=3.0, alpha=0.45)
        ax.scatter(md, i, color=col, s=75, zorder=4)
        top_tis, top_val = gtex[g]["top5"][0]
        ax.text(mx * 1.08, i, f"Med {md:.1f} TPM\nMax {top_val:.0f} ({top_tis[:16]})",
                va="center", ha="left", fontsize=7.2)
    ax.set_xscale("log")
    ax.set_xlim(2, 55000)
    ax.set_yticks(yg)
    ax.set_yticklabels(glist, fontsize=8.8, fontweight="bold")
    ax.invert_yaxis()
    ax.set_xlabel("GTEx v10 Median TPM Across 54 Normal Tissues (log scale; Range + Median)")
    ax.set_title("D. Normal-Tissue Liability Envelope (Zero Tumor-Restricted Target)")

    fig.suptitle("Figure 3. Human Tumor Genomics (TCGA & MSK-50K), CPTAC Proteomics, and Normal-Tissue Selectivity",
                 fontsize=12.5, fontweight="bold", y=0.995)
    save_fig(fig, "fig3_human_tumors_multiomics_and_proteomics")


def make_fig4() -> None:
    asym1 = pd.read_csv(ADV / "reverse_direction_asymmetry.csv")
    asym34 = pd.read_csv(ADV / "c3_c4_asymmetry_and_pc10_stress.csv")
    stress = pd.read_csv(ADV / "unmeasured_confounder_stress_test.csv")
    c2_aneu = pd.read_csv(ADV / "c2_aneuploidy_6q_and_mediation.csv")
    iso = pd.read_csv(ADV / "paralog_isoform_specificity.csv")
    reviews = json.loads((ADV / "reviewer_critiques.json").read_text(encoding="utf-8"))

    fig, axes = plt.subplots(2, 2, figsize=(15.6, 11.2))
    plt.subplots_adjust(hspace=0.40, wspace=0.56)

    # Panel A: Forward vs Reverse Causal Asymmetry
    ax = axes[0, 0]
    pairs_a = [
        ("C1: PRKACA <-> PRKAR1A",
         float(asym1.loc[asym1["Direction"].str.contains("C1_Forward: PRKACA"), "M2_beta"].iloc[0]),
         float(asym1.loc[asym1["Direction"].str.contains("C1_Reverse: PRKAR1A_Expr -> PRKACA"), "M2_beta"].iloc[0])),
        ("C2: TUBB <-> TUBB4B (Symmetric!)",
         float(asym1.loc[asym1["Direction"].str.contains("C2_Forward: Neg_TUBB"), "M2_beta"].iloc[0]),
         float(asym1.loc[asym1["Direction"].str.contains("C2_Reverse: Neg_TUBB4B"), "M2_beta"].iloc[0])),
        ("C3: ALAS1 <-> UROD",
         float(asym34.loc[asym34["Test"].str.contains("C3_Fwd"), "Base_M2_beta"].iloc[0]),
         float(asym34.loc[asym34["Test"].str.contains("C3_Rev"), "Base_M2_beta"].iloc[0])),
        ("C4: HMGCS1 <-> FDPS",
         float(asym34.loc[asym34["Test"].str.contains("C4_Fwd"), "Base_M2_beta"].iloc[0]),
         float(asym34.loc[asym34["Test"].str.contains("C4_Rev"), "Base_M2_beta"].iloc[0])),
    ]
    ya = np.arange(len(pairs_a))
    h = 0.34
    ax.barh(ya - h / 2, [p[1] for p in pairs_a], height=h, color=OI["blue"], label="Forward (X -> Y_Dep)")
    ax.barh(ya + h / 2, [p[2] for p in pairs_a], height=h, color=OI["vermillion"], label="Reverse (Y -> X_Dep)")
    ax.axvline(0.0, color="#333333", lw=0.9)
    ax.set_yticks(ya)
    ax.set_yticklabels([p[0] for p in pairs_a], fontsize=8.3, fontweight="bold")
    ax.invert_yaxis()
    ax.set_xlabel("Lineage & Growth Adjusted M2_beta (N=1,045)")
    ax.set_title("A. Directional Asymmetry Test: Unidirectional Traps vs Symmetric Buffering")
    ax.legend(loc="lower left", fontsize=7.8)

    # Panel B: Confounder Stress Test (Base vs PC10+TF and +FGA+6q)
    ax = axes[0, 1]
    s_rows = [
        ("C1 Composite:\nPKA_Flux -> PRKAR1A",
         float(stress.loc[stress["Test"] == "C1_PKA_Flux->PRKAR1A", "Base_M2_beta"].iloc[0]),
         float(stress.loc[stress["Test"] == "C1_PKA_Flux->PRKAR1A", "PC10_TF_M2_beta"].iloc[0]),
         float(stress.loc[stress["Test"] == "C1_PKA_Flux->PRKAR1A", "Holdout_PC10_TF_beta"].iloc[0]),
         float(stress.loc[stress["Test"] == "C1_PKA_Flux->PRKAR1A", "Holdout_PC10_TF_p"].iloc[0])),
        ("C1 Core:\nPRKACA -> PRKAR1A",
         float(stress.loc[stress["Test"] == "C1_PRKACA->PRKAR1A", "Base_M2_beta"].iloc[0]),
         float(stress.loc[stress["Test"] == "C1_PRKACA->PRKAR1A", "PC10_TF_M2_beta"].iloc[0]),
         float(stress.loc[stress["Test"] == "C1_PRKACA->PRKAR1A", "Holdout_PC10_TF_beta"].iloc[0]),
         float(stress.loc[stress["Test"] == "C1_PRKACA->PRKAR1A", "Holdout_PC10_TF_p"].iloc[0])),
        ("C2 Focal Locus:\nLoss_6p21 -> TUBB4B",
         float(stress.loc[stress["Test"] == "C2_Loss6p21->TUBB4B", "Base_M2_beta"].iloc[0]),
         float(stress.loc[stress["Test"] == "C2_Loss6p21->TUBB4B", "PC10_TF_M2_beta"].iloc[0]),
         float(stress.loc[stress["Test"] == "C2_Loss6p21->TUBB4B", "Holdout_PC10_TF_beta"].iloc[0]),
         float(stress.loc[stress["Test"] == "C2_Loss6p21->TUBB4B", "Holdout_PC10_TF_p"].iloc[0])),
        ("C3 Porphyrin:\nALAS1 -> UROD",
         float(asym34.loc[asym34["Test"].str.contains("C3_Fwd"), "Base_M2_beta"].iloc[0]),
         float(asym34.loc[asym34["Test"].str.contains("C3_Fwd"), "PC10_TF_M2_beta"].iloc[0]),
         float(asym34.loc[asym34["Test"].str.contains("C3_Fwd"), "Holdout_PC10_TF_beta"].iloc[0]),
         float(asym34.loc[asym34["Test"].str.contains("C3_Fwd"), "Holdout_PC10_TF_p"].iloc[0])),
        ("C4 Mevalonate:\nHMGCS1 -> FDPS",
         float(asym34.loc[asym34["Test"].str.contains("C4_Fwd"), "Base_M2_beta"].iloc[0]),
         float(asym34.loc[asym34["Test"].str.contains("C4_Fwd"), "PC10_TF_M2_beta"].iloc[0]),
         float(asym34.loc[asym34["Test"].str.contains("C4_Fwd"), "Holdout_PC10_TF_beta"].iloc[0]),
         float(asym34.loc[asym34["Test"].str.contains("C4_Fwd"), "Holdout_PC10_TF_p"].iloc[0])),
    ]
    yb = np.arange(len(s_rows))
    h2 = 0.25
    ax.barh(yb - h2, [x[1] for x in s_rows], height=h2, color=OI["grey"], label="Base M2 (All2D)")
    ax.barh(yb, [x[2] for x in s_rows], height=h2, color=OI["blue"], label="+10 Expr PCs + 8 TFs (All2D)")
    ax.barh(yb + h2, [x[3] for x in s_rows], height=h2, color=OI["green"], label="+10 Expr PCs + 8 TFs (Holdout N=238)")
    for i, (_, _, _, hb, hp) in enumerate(s_rows):
        ax.text(hb - 0.004, i + h2, f"p={hp:.3f}" if hp >= 0.01 else f"p={hp:.1e}",
                ha="right", va="center", fontsize=7.2, color=OI["vermillion"] if hp >= 0.05 else OI["black"], fontweight="bold")
    ax.axvline(0.0, color="#333333", lw=0.9)
    ax.set_yticks(yb)
    ax.set_yticklabels([x[0] for x in s_rows], fontsize=8)
    ax.invert_yaxis()
    ax.set_ylim(len(s_rows) + 0.65, -0.6)
    ax.set_xlim(-0.22, 0.03)
    ax.set_xlabel("Adjusted Effect M2_beta")
    ax.set_title("B. Latent Confounder Stress Test (Composite Fails Holdout, Core Survives)")
    ax.legend(loc="lower left", fontsize=7.3, framealpha=0.95)

    # Panel C: Paralog / Isoform Specificity (PKA R-subunits & Beta-tubulins)
    ax = axes[1, 0]
    iso_sub = iso.copy()
    yi = np.arange(len(iso_sub))
    cols_i = []
    for _, r in iso_sub.iterrows():
        if r["Target"] in ("PRKAR1A", "TUBB4B"):
            cols_i.append(OI["vermillion"])
        elif r["M2_beta"] > 0:
            cols_i.append(OI["green"])
        else:
            cols_i.append(OI["grey"])
    ax.barh(yi, iso_sub["M2_beta"], color=cols_i, height=0.62)
    ax.axvline(0.0, color="#222222", lw=0.9)
    ax.axhline(3.5, color="#444444", linestyle="--", lw=0.8)
    ax.set_yticks(yi)
    ax.set_yticklabels([f"{r['Predictor']} -> {r['Target']}" for _, r in iso_sub.iterrows()], fontsize=7.8)
    ax.invert_yaxis()
    ax.set_xlabel("M2_beta Across Isoform Family (N=1,045)")
    ax.set_title("C. Isoform Specificity: PRKAR1A & TUBB4B Selective Within Paralogs")
    for i, (_, r) in enumerate(iso_sub.iterrows()):
        p = float(r["M2_p"])
        ax.text(r["M2_beta"] + (0.004 if r["M2_beta"] >= 0 else -0.004), i,
                f"p={p:.1e}" if p < 0.01 else f"p={p:.2f}",
                va="center", ha="left" if r["M2_beta"] >= 0 else "right", fontsize=7.1)
    ax.set_xlim(-0.15, 0.17)

    # Panel D: Phase G 7-Reviewer Hostile Verdict Matrix (Zero Manufactured Consensus)
    ax = axes[1, 1]
    vmap = {"REJECT": 0, "DOWNGRADE_TO_HYPOTHESIS": 1, "SURVIVES_WITH_CAVEATS": 2}
    vmat = np.zeros((len(reviews), 2))
    rlabels = []
    for i, r in enumerate(reviews):
        p = r["reviewer_persona"].split(" (")[0]
        rlabels.append(p)
        vmat[i, 0] = vmap[r["verdict_C1_PKA_SignalingTrap"]]
        vmat[i, 1] = vmap[r["verdict_C2_6p21_HLA_TUBB4B"]]
    cmap = matplotlib.colors.ListedColormap([OI["vermillion"], OI["orange"], OI["green"]])
    ax.imshow(vmat, cmap=cmap, vmin=0, vmax=2, aspect="auto")
    ax.set_xticks([0, 1])
    ax.set_xticklabels(["C1 (PKA_Flux -> PRKAR1A)", "C2 (6p21/HLA -> TUBB4B)"], fontsize=8.5, fontweight="bold")
    ax.set_yticks(np.arange(len(rlabels)))
    ax.set_yticklabels(rlabels, fontsize=8.2)
    short_txt = {0: "REJECT", 1: "DOWNGRADE\nTO HYPOTHESIS", 2: "SURVIVES"}
    for i in range(len(reviews)):
        for j in range(2):
            ax.text(j, i, short_txt[int(vmat[i, j])], ha="center", va="center", color="white", fontsize=8, fontweight="bold")
    ax.set_title("D. Simulated AI Adversarial Verdicts (7 Personas, Not Human Referees)")

    fig.suptitle("Figure 4. Causal Asymmetry, Stress-Test Attenuation, Isoform Specificity, and Simulated AI Verdicts",
                 fontsize=12.5, fontweight="bold", y=0.995)
    save_fig(fig, "fig4_mechanistic_causal_model_and_adversarial_robustness")


def main() -> None:
    make_fig1()
    make_fig2()
    make_fig3()
    make_fig4()


if __name__ == "__main__":
    main()
