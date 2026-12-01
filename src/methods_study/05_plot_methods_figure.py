"""Methods Study Step 5: Plot 4-panel figure leading with the external screen-format benchmark (A-B) and worked-example audit (C-D)."""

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
RES = ROOT / "results"
OUT = RES / "methods_study"
FIG = ROOT / "figures"
ART_ENV = os.environ.get("OGC_ARTIFACT_DIR", "").strip()
ART = Path(ART_ENV) if ART_ENV else None
FIG.mkdir(parents=True, exist_ok=True)

OI = {
    "black": "#000000",
    "orange": "#E69F00",
    "sky": "#56B4E9",
    "green": "#009E73",
    "blue": "#0072B2",
    "vermillion": "#D55E00",
    "purple": "#CC79A7",
    "grey": "#666666",
}
plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 8.4,
    "axes.titlesize": 9.6,
    "axes.titleweight": "bold",
    "axes.spines.top": False,
    "axes.spines.right": False,
    "savefig.dpi": 300,
})


def main() -> None:
    claims = pd.read_csv(OUT / "headline_claims_master_v1.csv").set_index("Claim_ID")
    corr_df = pd.read_csv(OUT / "alas1_heme6_cohort_comparison.csv")
    wf_df = pd.read_csv(OUT / "external_benchmark_workflow_comparison.csv").set_index("Workflow")
    down_df = pd.read_csv(OUT / "external_benchmark_downstream_impact.csv").set_index("Workflow_Comparison")
    c2_df = pd.read_csv(RES / "go_nogo_audit" / "c2_hla_vs_tubb_identifiability.csv")

    fig, axes = plt.subplots(2, 2, figsize=(18.4, 12.2))
    plt.subplots_adjust(hspace=0.40, wspace=0.72)

    # =========================================================================
    # Panel A: Screen-Format Benchmark (Han et al. Nature 2020, PMC7368463)
    # =========================================================================
    ax = axes[0, 0]
    wf_specs = [
        ("Standard Screen QC\n(Core-50 NNMD)", "Standard_Screen_QC"),
        ("W0: Pre-Audit\n(Model.csv Negative Filter)", "W0_Original_PreAudit"),
        ("W1: Original Audit (Raw Names)\n(Unmapped; A549 Only)", "W1_Audit_v1_Unmodified_RawString"),
        ("W1: Original Audit (+ID Map)\n(Manual 10-Line Map)", "W1_Audit_v1_Unmodified_MappedID"),
        ("W2: Revised Classifier\n(Same-Benchmark Refined)", "W2_Refined_ScreenLevel"),
    ]
    sub_wf = wf_df.loc[[k for _, k in wf_specs]]

    ya = np.arange(len(wf_specs))
    h = 0.20
    acc_pct = sub_wf["Raw_21_Format_Accuracy"].fillna(0.0).to_numpy() * 100.0
    der_pct = (sub_wf["Derived_15_Cols_Rejected"].to_numpy() / 15.0) * 100.0
    exp_pct = (sub_wf["Exploratory_Donor_Overlaps_Caught_of_4"].to_numpy() / 4.0) * 100.0
    excl_pct = (sub_wf["Valid_3D_Screens_Falsely_Excluded_of_10"].to_numpy() / 10.0) * 100.0

    ax.barh(ya - 1.5 * h, acc_pct, height=h, color=OI["blue"], label="Raw 21-Screen Format Acc (%/21)")
    ax.barh(ya - 0.5 * h, der_pct, height=h, color=OI["purple"], label="Derived 15 Summary Cols Rejected (%/15)")
    ax.barh(ya + 0.5 * h, exp_pct, height=h, color=OI["green"], label="Exploratory Donor Overlaps Caught (%/4)")
    ax.barh(ya + 1.5 * h, excl_pct, height=h, color=OI["vermillion"], label="Valid 3D Falsely Excluded (%/10)")

    for i, (_, wf_key) in enumerate(wf_specs):
        r = sub_wf.loc[wf_key]
        if pd.isna(r["Raw_21_Format_Accuracy"]):
            ax.text(1.8, ya[i] - 1.5 * h, "N/A (out of NNMD scope)", va="center", fontsize=6.9, color=OI["grey"], fontweight="bold")
        else:
            hits = int(round(float(r["Raw_21_Format_Accuracy"]) * 21))
            ax.text(acc_pct[i] + 1.8, ya[i] - 1.5 * h, f"{hits}/21 ({acc_pct[i]:.1f}%)", va="center", fontsize=6.9, color=OI["blue"], fontweight="bold")
        ax.text(der_pct[i] + 1.8, ya[i] - 0.5 * h, f"{int(r['Derived_15_Cols_Rejected'])}/15", va="center", fontsize=6.9, color=OI["purple"], fontweight="bold")
        ax.text(exp_pct[i] + 1.8, ya[i] + 0.5 * h, f"{int(r['Exploratory_Donor_Overlaps_Caught_of_4'])}/4", va="center", fontsize=6.9, color=OI["green"], fontweight="bold")
        ax.text(excl_pct[i] + 1.8, ya[i] + 1.5 * h, f"{int(r['Valid_3D_Screens_Falsely_Excluded_of_10'])}/10", va="center", fontsize=6.9, color=OI["vermillion"], fontweight="bold")

    ax.set_yticks(ya)
    ax.set_yticklabels([lbl for lbl, _ in wf_specs], fontsize=7.6, fontweight="bold")
    ax.invert_yaxis()
    ax.set_xlim(0, 140)
    ax.set_xlabel("Percentage (%)")
    ax.set_title("A. External Benchmark (Han et al. PMC7368463): Format Failure & Same-Dataset Fix")
    ax.legend(loc="upper right", fontsize=6.9, frameon=True)

    # =========================================================================
    # Panel B: Downstream Impact on MOESM7 2D-vs-3D Contrast Recovery (911 Genes)
    # =========================================================================
    ax = axes[0, 1]
    d_rows = [
        ("W0: Pre-Audit\n(Pools 20 into '2D')", "W0_Original_PreAudit (Pools 20 2D+3D into '2D')"),
        ("W1: Original Audit\n(Excludes 10/10 3D)", "W1_Audit_v1_Unmodified (Model.csv IsTraditional2D Gate)"),
        ("Naive Unpaired\n(Ignores Donor Pairing)", "Naive_Unpaired_2D_vs_3D (Ignores Donor Pairing, n=10 vs n=10)"),
        ("W2: Donor-Paired\n(10 Donors, df=9)", "W2_Refined_DonorPaired_All10 (Screen-Level Format + Paired t-Test)"),
        ("W2: Exp-Disjoint Only\n(6 Donors, Excl. 4 Overlap)", "W2_Refined_ExploratoryDisjointOnly (Excludes 4 Overlapping Donors, df=5)"),
    ]
    yb = np.arange(len(d_rows))
    h2 = 0.27
    n_3d = [int(down_df.loc[k, "Valid_3D_Screens_Available"]) for _, k in d_rows]
    n_fdr = [int(down_df.loc[k, "Diff_2D_vs_3D_FDR_lt_005"]) for _, k in d_rows]
    n_nom = [int(down_df.loc[k, "3D_Selective_Genes_Nominal_p_lt_005"]) for _, k in d_rows]

    ax.barh(yb - h2, n_3d, height=h2, color=OI["sky"], label="Valid 3D Spheroids Retained (of 10)")
    ax.barh(yb, n_nom, height=h2, color=OI["orange"], label="3D-Selective Nominal Hits (p < 0.05)")
    ax.barh(yb + h2, n_fdr, height=h2, color=OI["vermillion"], label="Bidirectional 2D/3D Hits (FDR < 0.05)")

    for i in range(len(yb)):
        ax.text(n_3d[i] + 0.2, yb[i] - h2, str(n_3d[i]), va="center", fontsize=7.4, color=OI["blue"], fontweight="bold")
        ax.text(n_nom[i] + 0.2, yb[i], str(n_nom[i]), va="center", fontsize=7.4, color=OI["orange"], fontweight="bold")
        ax.text(n_fdr[i] + 0.2, yb[i] + h2, str(n_fdr[i]), va="center", fontsize=7.4, color=OI["vermillion"], fontweight="bold")

    ax.set_yticks(yb)
    ax.set_yticklabels([lbl for lbl, _ in d_rows], fontsize=7.6, fontweight="bold")
    ax.invert_yaxis()
    ax.set_xlim(0, 12.8)
    ax.set_xlabel("Count (Screens or Differential Genes across 911 Retested)")
    ax.set_title("B. Downstream Impact on MOESM7 2D-vs-3D Contrast Recovery")
    ax.legend(loc="upper right", fontsize=7.0, frameon=True)

    # =========================================================================
    # Panel C: Worked-Example Reconciled Effect Sizes & Compatible 95% CIs
    # =========================================================================
    ax = axes[1, 0]
    c2_m1 = c2_df[(c2_df["Cohort"] == "Holdout_Broad2D") & (c2_df["Model_Spec"] == "M1_HLA_Alone")].iloc[0]
    rows_c = [
        ("C4 Legacy '3D' (Mislabeled 2DS, N=57)", -0.175507, -0.311661, -0.039354, 0.0127, OI["grey"], "x"),
        ("C4 Reclassified 2DS Disjoint (N=41)", claims.loc["HC-02", "Effect_Estimate"], claims.loc["HC-02", "CI95_Low"], claims.loc["HC-02", "CI95_High"], claims.loc["HC-02", "P_Value"], OI["blue"], "o"),
        ("C4 Authentic Sanger 3D Marg (N=155)", claims.loc["HC-06", "Effect_Estimate"], claims.loc["HC-06", "CI95_Low"], claims.loc["HC-06", "CI95_High"], claims.loc["HC-06", "P_Value"], OI["orange"], "D"),
        ("C3 2D SangerStrict | Heme6 (N=240)", claims.loc["HC-07", "Effect_Estimate"], claims.loc["HC-07", "CI95_Low"], claims.loc["HC-07", "CI95_High"], claims.loc["HC-07", "P_Value"], OI["blue"], "o"),
        ("C3 Unused CMP U1 | Heme6 (N=59)", claims.loc["HC-08", "Effect_Estimate"], claims.loc["HC-08", "CI95_Low"], claims.loc["HC-08", "CI95_High"], claims.loc["HC-08", "P_Value"], OI["vermillion"], "s"),
        ("C3 Authentic 3D U2 | Heme6 (N=155)", claims.loc["HC-09", "Effect_Estimate"], claims.loc["HC-09", "CI95_Low"], claims.loc["HC-09", "CI95_High"], claims.loc["HC-09", "P_Value"], OI["vermillion"], "D"),
        ("C3 Combined U1+U2 RE (N=214)", claims.loc["HC-10", "Effect_Estimate"], claims.loc["HC-10", "CI95_Low"], claims.loc["HC-10", "CI95_High"], claims.loc["HC-10", "P_Value"], OI["purple"], "^"),
        ("C2 Holdout Loss_HLA Alone M1 (N=238)", float(c2_m1["beta_Loss_HLA"]), float(c2_m1["ci95_low_HLA"]), float(c2_m1["ci95_high_HLA"]), float(c2_m1["p_Loss_HLA"]), OI["grey"], "s"),
        ("C2 Holdout Loss_HLA | TUBB+6p M4 (N=238)", claims.loc["HC-13", "Effect_Estimate"], claims.loc["HC-13", "CI95_Low"], claims.loc["HC-13", "CI95_High"], claims.loc["HC-13", "P_Value"], OI["vermillion"], "s"),
    ]
    yc = np.arange(len(rows_c))
    for i, (lbl, est, lo, hi, pv, col, mk) in enumerate(rows_c):
        ax.errorbar(est, i, xerr=[[est - lo], [hi - est]], fmt=mk, color=col, ecolor=col, elinewidth=1.5, capsize=3.2, markersize=5.8)
        ax.text(0.38, i, f"{est:+.3f} [{lo:+.2f}, {hi:+.2f}] (p={pv:.2g})", va="center", ha="left", fontsize=7.1, color=col, fontweight="bold")
    ax.axvline(0.0, color="#222222", lw=0.9, ls="--")
    ax.set_yticks(yc)
    ax.set_yticklabels([r[0] for r in rows_c], fontsize=7.5, fontweight="bold")
    ax.invert_yaxis()
    ax.set_xlim(-0.56, 0.96)
    ax.set_xlabel("Standardized Effect Size (+/- 95% CI)")
    ax.set_title("C. Worked Example: Reconciled Dispositions (C2/C3 Closed; C4 On Hold)")

    # =========================================================================
    # Panel D: Worked Example Between-Cohort ALAS1-Heme6 Correlations
    # =========================================================================
    ax = axes[1, 1]
    keep_d = [
        ("Exploratory_Broad2D (Pan-Cancer)", "Broad Exploratory 2D (N=567)", OI["blue"]),
        ("Confirm_Sanger_StrictDisjoint (Pan-Cancer)", "Sanger Strict 2D (N=240)", OI["blue"]),
        ("U1_Unused_Sanger_CMP_2D (Pan-Cancer)", "Unused CMP 2D (N=59)", OI["sky"]),
        ("All2D_1045 (Matched GI: Bowel Only)", "All2D GI: Bowel (N=55)", OI["grey"]),
        ("All2D_1045 (Matched GI: Esophagus/Stomach Only)", "All2D GI: Esoph/Stom (N=57)", OI["grey"]),
        ("All2D_1045 (Matched GI: Bowel + Esoph/Stom)", "All2D GI Combined (N=112)", OI["black"]),
        ("U2_Sanger_3D_Organoids (Large Intestine N=81)", "Sanger 3D Organoids: Bowel (N=81)", OI["vermillion"]),
        ("U2_Sanger_3D_Organoids (Esophagus/Stomach N=61)", "Sanger 3D Organoids: Esoph/Stom (N=61)", OI["vermillion"]),
        ("U2_Sanger_3D_Organoids (Matched GI N=142)", "Sanger 3D Organoids GI Combined (N=142)", OI["vermillion"]),
        ("U2_Sanger_3D_Organoids (Pan-Tissue N=155)", "Sanger 3D Organoids All (N=155)", OI["orange"]),
    ]
    yd = np.arange(len(keep_d))
    for i, (key, lbl, col) in enumerate(keep_d):
        r = corr_df[corr_df["Cohort_Slice"] == key].iloc[0]
        est, lo, hi = float(r["Pearson_r_LocalHeme6"]), float(r["FisherZ_CI95_Low"]), float(r["FisherZ_CI95_High"])
        ax.errorbar(est, i, xerr=[[est - lo], [hi - est]], fmt="o", color=col, ecolor=col, elinewidth=1.5, capsize=3.2, markersize=5.8)
        ax.text(0.84, i, f"r={est:+.3f} [{lo:+.2f}, {hi:+.2f}]", va="center", ha="left", fontsize=7.1, color=col, fontweight="bold")
    ax.axvline(0.0, color="#222222", lw=0.9, ls="--")
    ax.set_yticks(yd)
    ax.set_yticklabels([x[1] for x in keep_d], fontsize=7.5, fontweight="bold")
    ax.invert_yaxis()
    ax.set_xlim(-0.45, 1.38)
    ax.set_xlabel("Pearson r(ALAS1, Local Heme6 Score) +/- Fisher-z 95% CI")
    ax.set_title("D. Worked Example: Between-Cohort ALAS1-Heme6 (0 Same-Donor 2D/3D)")

    fig.suptitle(
        "Reproducibility Case Study: Screen-Format Failure on Han et al. (PMC7368463) & Reconciled DepMap/Organoid Audit",
        fontsize=11.8, fontweight="bold", y=0.985,
    )
    for ext in (".png", ".pdf"):
        fig.savefig(FIG / f"fig_methods_audit_and_external_benchmark{ext}", dpi=300, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    if ART is not None and ART.exists():
        shutil.copy2(FIG / "fig_methods_audit_and_external_benchmark.png", ART / "fig_methods_audit_and_external_benchmark.png")
        print("[OK] Saved fig_methods_audit_and_external_benchmark.png/.pdf and copied PNG to OGC_ARTIFACT_DIR.")
    else:
        print("[OK] Saved fig_methods_audit_and_external_benchmark.png/.pdf.")


if __name__ == "__main__":
    main()
