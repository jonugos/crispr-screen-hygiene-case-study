"""Go/No-Go Audit Step 5A: Generate Publication-Grade 4-Panel C3 & C2 Go/No-Go Figure (PNG 300 DPI + Vector PDF)."""

from __future__ import annotations

import os
import shutil
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results" / "go_nogo_audit"
FIG = ROOT / "figures"
_art_env = os.environ.get("OGC_ARTIFACT_DIR", "").strip()
ART = Path(_art_env) if _art_env else None
FIG.mkdir(parents=True, exist_ok=True)

OI = {
    "blue": "#0072B2",
    "vermillion": "#D55E00",
    "green": "#009E73",
    "orange": "#E69F00",
    "purple": "#CC79A7",
    "sky": "#56B4E9",
    "grey": "#7F7F7F",
    "black": "#1A1A1A",
}

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["DejaVu Sans", "Arial", "Helvetica"],
    "font.size": 8.8,
    "axes.titlesize": 10.2,
    "axes.titleweight": "bold",
    "axes.labelsize": 9.2,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "savefig.dpi": 300,
})


def main() -> None:
    c3 = pd.read_csv(OUT / "c3_full_cohort_and_prospective_results.csv")
    oos = pd.read_csv(OUT / "c3_oos_prediction_error.csv")
    c2 = pd.read_csv(OUT / "c2_hla_vs_tubb_identifiability.csv")

    fig, axes = plt.subplots(2, 2, figsize=(17.6, 11.8))
    plt.subplots_adjust(hspace=0.48, wspace=0.48)

    # =========================================================================
    # Panel A: C3 (ALAS1 -> UROD) Marginal vs Conditional | Heme6 Across Cohorts
    # =========================================================================
    ax = axes[0, 0]
    cohorts_a = [
        ("Exploratory_Broad2D", "Exploratory Broad 2D\n(Avana, N=567)", "retro"),
        ("Holdout_Broad2D", "Holdout Broad 2D\n(Avana, N=238)", "retro"),
        ("Confirm_Sanger_StrictDisjoint", "Sanger Strict Disjoint 2D\n(KY KO, N=240)", "retro"),
        ("Confirm_MixedUnknown_2DS_Disjoint", "Mixed/Unknown 2DS\n(Not 3D, N=41)", "retro"),
        ("U1_Unused_Sanger_CMP_CRISPR", "INTERNAL LOCK U1:\nSanger CMP 2D (N=59)", "prosp"),
        ("U2_Authentic_Sanger_3D_Organoids_Dedup", "INTERNAL LOCK U2:\nAuthentic 3D Organoids (N=155)", "prosp"),
    ]
    ax.axhspan(-0.4, 3.85, color="#F6F9FC", zorder=0)
    ax.axhspan(3.85, 6.25, color="#FFF9F3", zorder=0)
    yticks, ylabels = [], []
    y_pos = 0.0
    for ckey, clbl, kind in cohorts_a:
        rm = c3[(c3["Cohort"] == ckey) & (c3["Model"] == "Marginal_ALAS1")].iloc[0]
        rc = c3[(c3["Cohort"] == ckey) & (c3["Model"] == "Conditional_ALAS1_given_Heme6")].iloc[0]

        cm = OI["vermillion"] if kind == "prosp" else OI["blue"]
        cc = OI["orange"] if kind == "prosp" else OI["green"]

        ax.errorbar(rm["beta_std"], y_pos, xerr=[[rm["beta_std"] - rm["ci95_low_std"]], [rm["ci95_high_std"] - rm["beta_std"]]],
                    fmt="o", color=cm, ecolor=cm, elinewidth=1.5, capsize=3.2, markersize=5.8,
                    label="Marginal ALAS1 (SD/SD)" if y_pos == 0 else None)
        ax.text(0.42, y_pos, f"Marg: {rm['beta_std']:+.3f} (p={rm['p_std']:.3g})", va="center", ha="left", fontsize=7.4, color=cm, fontweight="bold")

        ax.errorbar(rc["beta_std"], y_pos + 0.30, xerr=[[rc["beta_std"] - rc["ci95_low_std"]], [rc["ci95_high_std"] - rc["beta_std"]]],
                    fmt="s", color=cc, ecolor=cc, elinewidth=1.5, capsize=3.2, markersize=5.4,
                    label="Conditional ALAS1 | Heme6" if y_pos == 0 else None)
        ax.text(0.42, y_pos + 0.30, f"|Heme6: {rc['beta_std']:+.3f} (p={rc['p_std']:.3g})", va="center", ha="left", fontsize=7.4, color=cc, fontweight="bold")

        if ckey == "U1_Unused_Sanger_CMP_CRISPR":
            ax.axhline(y_pos - 0.36, color=OI["vermillion"], linestyle="--", lw=1.0)
            ax.text(-0.56, y_pos - 0.41, "INTERNAL PRE-EVALUATION LOCK BELOW (SHA-256: 6538c379)", fontsize=7.0, color=OI["vermillion"], fontweight="bold")
        yticks.append(y_pos + 0.15)
        ylabels.append(clbl)
        y_pos += 1.05

    ax.axvline(0.0, color="#222222", lw=0.9)
    ax.axvline(-0.05, color=OI["grey"], linestyle=":", lw=0.9, label="Frozen |Heme6| Cutoff (-0.05 SD)")
    ax.set_yticks(yticks)
    ax.set_yticklabels(ylabels, fontsize=8.0, fontweight="bold")
    ax.invert_yaxis()
    ax.set_xlim(-0.62, 1.04)
    ax.set_xlabel("Standardized UROD Dependency Shift per SD of ALAS1 (95% t-CI)")
    ax.set_title("A. C3 (ALAS1 -> UROD): Collapses | Heme6 in Unused & 3D Cohorts", pad=22)
    ax.legend(loc="lower center", bbox_to_anchor=(0.48, 1.005), ncol=3, fontsize=7.0, frameon=True, framealpha=0.96)

    # =========================================================================
    # Panel B: C3 Out-of-Sample Delta-RMSE vs Pre-Frozen MUI Thresholds
    # =========================================================================
    ax = axes[0, 1]
    oos_plot = [
        ("Holdout_Broad2D", "Holdout 2D\n(Frozen Chronos, N=238)", -0.005 / 0.322843 * 100),
        ("Confirm_Sanger_StrictDisjoint", "Sanger Strict 2D\n(Calib, N=240)", -0.005 / 0.569462 * 100),
        ("Confirm_MixedUnknown_2DS_Disjoint", "Mixed/Unk 2DS\n(Frozen, N=41)", -0.005 / 0.415136 * 100),
        ("U1_Unused_Sanger_CMP_CRISPR", "INTERNAL LOCK U1:\nSanger CMP (Calib, N=59)", -0.005 / 0.532623 * 100),
        ("U2_Authentic_Sanger_3D_Organoids_Dedup", "INTERNAL LOCK U2:\n3D Organoids Frozen (N=155)", -1.0),
    ]
    rows_b = []
    for ckey, lbl, mui_pct in oos_plot:
        r = oos[(oos["Cohort"] == ckey) & (oos["Eval_Type"].str.contains("Frozen"))].iloc[0]
        pct = float(r["Pct_RMSE_Change"])
        lo = 100.0 * float(r["Delta_RMSE_CI95_low"]) / float(r["RMSE_Base_Heme6"])
        hi = 100.0 * float(r["Delta_RMSE_CI95_high"]) / float(r["RMSE_Base_Heme6"])
        rows_b.append((lbl, pct, lo, hi, float(r["p_boot"]), "LOCKED" if ckey.startswith("U") else "RETRO", mui_pct))

    yb = np.arange(len(rows_b))
    for i, (lbl, pct, lo, hi, pb, kind, mui_pct) in enumerate(rows_b):
        col = OI["vermillion"] if (pct > 0 or kind == "LOCKED") else OI["blue"]
        ax.errorbar(pct, i, xerr=[[pct - lo], [hi - pct]], fmt="D" if kind == "LOCKED" else "o",
                    color=col, ecolor=col, elinewidth=1.6, capsize=3.5, markersize=6.2)
        ax.text(hi + 0.18, i, f"{pct:+.2f}% (p={pb:.3g})", va="center", ha="left", fontsize=7.6, color=col, fontweight="bold")
    ax.axvline(0.0, color="#222222", lw=0.9)
    ax.axvline(-1.0, color=OI["green"], linestyle="--", lw=1.0, label="U2 MUI Gate (-1.0% RMSE reduction)")
    ax.set_yticks(yb)
    ax.set_yticklabels([x[0] for x in rows_b], fontsize=8.0, fontweight="bold")
    ax.invert_yaxis()
    ax.set_xlim(-6.5, 8.6)
    ax.set_xlabel("% Change in OOS RMSE (M_Base+Heme6+ALAS1 minus M_Base+Heme6)")
    ax.set_title("B. C3 OOS Error Change: Fails 3D & Unused Bootstrap Thresholds", pad=22)
    ax.legend(loc="lower center", bbox_to_anchor=(0.5, 1.005), fontsize=7.3, frameon=True)

    # =========================================================================
    # Panel C: C2 (HLA LOH vs TUBB Dosage & 6p Flank) Identifiability Collapse
    # =========================================================================
    ax = axes[1, 0]
    spec_order = [
        ("M1_HLA_Alone", "M1: Loss_HLA Alone (+Lineage+QC)"),
        ("M2_HLA_plus_6pFlank", "M2: + 6p_Flank_CN"),
        ("M3_HLA_plus_TUBB_CN", "M3: + Local TUBB_CN"),
        ("M4_HLA_plus_TUBB_CN_Expr_6pFlank_FGA_6q", "M4: + TUBB_CN + TUBB_Expr + 6p + FGA"),
    ]
    coh_c2 = [
        ("Exploratory_Broad2D", "Exploratory (N=567)", OI["grey"], "s"),
        ("Holdout_Broad2D", "Holdout (N=238)", OI["blue"], "o"),
        ("Confirm_Sanger_StrictDisjoint", "Sanger Strict Disjoint (N=240)", OI["green"], "^"),
    ]
    yc = 0.0
    ytc, ylc = [], []
    for skey, slbl in spec_order:
        for off, (ckey, clbl, col, mk) in enumerate(coh_c2):
            r = c2[(c2["Cohort"] == ckey) & (c2["Model_Spec"] == skey)].iloc[0]
            b = float(r["beta_Loss_HLA"])
            lo = float(r["ci95_low_HLA"])
            hi = float(r["ci95_high_HLA"])
            p = float(r["p_Loss_HLA"])
            yy = yc + off * 0.23
            ax.errorbar(b, yy, xerr=[[b - lo], [hi - b]], fmt=mk, color=col, ecolor=col,
                        elinewidth=1.4, capsize=3.0, markersize=5.2, label=clbl if yc == 0 else None)
            ax.text(0.28, yy, f"{b:+.3f} (p={p:.2g})", va="center", ha="left", fontsize=7.1, color=col, fontweight="bold")
        ytc.append(yc + 0.23)
        ylc.append(slbl)
        yc += 1.02

    ax.axvline(0.0, color="#222222", linestyle="--", lw=1.0)
    ax.set_yticks(ytc)
    ax.set_yticklabels(ylc, fontsize=8.0, fontweight="bold")
    ax.invert_yaxis()
    ax.set_xlim(-0.24, 0.56)
    ax.set_xlabel("beta_Loss_HLA predicting TUBB4B KO Sensitivity (+/- 95% t-CI)")
    ax.set_title("C. C2 Non-Identifiability: HLA LOH Collapses Given TUBB / 6p CN", pad=22)
    ax.legend(loc="lower center", bbox_to_anchor=(0.48, 1.005), ncol=3, fontsize=7.1, frameon=True)

    # =========================================================================
    # Panel D: Shared Pipeline Hygiene & Attrition Reconciliation Summary
    # =========================================================================
    ax = axes[1, 1]
    aud_labels = [
        "DepMap 24Q4 '3D Organoids'\n(57 2DS -> 41 disjoint; 0 true 3D)",
        "Sanger SCORE Disjoint\n(244 -> 240 excl. 4 derivs)",
        "C4 Unused DEMETER2 RNAi\n(106 -> 96 w/ CN; 1 no-D2, 9 no-CN)",
        "Unused Sanger CMP CRISPR\n(59 disjoint w/ CMP RNA-seq)",
        "Authentic Sanger 3D Organoids\n(161 paired -> 155 donors)",
    ]
    pre_vals = [57, 244, 106, 59, 161]
    post_vals = [41, 240, 96, 59, 155]
    yd = np.arange(len(aud_labels))
    h = 0.34
    ax.barh(yd - h / 2, pre_vals, height=h, color=OI["sky"], label="Initial / Planned Models")
    ax.barh(yd + h / 2, post_vals, height=h, color=OI["vermillion"], label="Audited Strictly Disjoint N")
    for i, (pv, qv) in enumerate(zip(pre_vals, post_vals)):
        ax.text(max(pv, qv) + 4, i, f"{pv} -> {qv}", va="center", fontsize=8.0, fontweight="bold")
    ax.set_yticks(yd)
    ax.set_yticklabels(aud_labels, fontsize=7.9, fontweight="bold")
    ax.invert_yaxis()
    ax.set_xlim(0, 315)
    ax.set_xlabel("Cancer Models (N)")
    ax.set_title("D. Pipeline Hygiene Audit, Reconciliation, & True 3D Coverage", pad=22)
    ax.legend(loc="lower center", bbox_to_anchor=(0.5, 1.005), ncol=2, fontsize=7.3, frameon=True)

    fig.suptitle("S1 Fig. Worked-Example Go/No-Go Audit: C3 (ALAS1 -> UROD) Fails Unused/3D Gates; C2 Collapses Beyond TUBB Dosage",
                 fontsize=11.8, fontweight="bold", y=1.01)
    for ext in (".png", ".pdf"):
        fig.savefig(FIG / f"go_nogo_c3_c2_audit{ext}", dpi=300, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    if ART is not None and ART.exists():
        shutil.copy2(FIG / "go_nogo_c3_c2_audit.png", ART / "go_nogo_c3_c2_audit.png")
    print("[OK] Saved figures/go_nogo_c3_c2_audit.png/.pdf and copied PNG to artifact dir.")


if __name__ == "__main__":
    main()
