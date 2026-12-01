"""Methods Study Step 5: Plot 4-panel figure summarizing worked-example corrections, cohort correlations, and Han et al. external benchmark."""

from __future__ import annotations

import json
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
ART = Path(r"<LOCAL_PATH_REDACTED>")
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
    "font.size": 8.6,
    "axes.titlesize": 9.8,
    "axes.titleweight": "bold",
    "axes.spines.top": False,
    "axes.spines.right": False,
    "savefig.dpi": 300,
})


def main() -> None:
    claims = pd.read_csv(OUT / "headline_claims_master_v1.csv").set_index("Claim_ID")
    corr_df = pd.read_csv(OUT / "alas1_heme6_cohort_comparison.csv")
    wf_df = pd.read_csv(OUT / "external_benchmark_workflow_comparison.csv")
    down_df = pd.read_csv(OUT / "external_benchmark_downstream_impact.csv")
    c2_df = pd.read_csv(RES / "go_nogo_audit" / "c2_hla_vs_tubb_identifiability.csv")

    fig, axes = plt.subplots(2, 2, figsize=(17.6, 11.4))
    plt.subplots_adjust(hspace=0.42, wspace=0.68)

    # =========================================================================
    # Panel A: Worked-Example Reconciled Effect Sizes & Compatible 95% CIs
    # =========================================================================
    ax = axes[0, 0]
    c2_m1 = c2_df[(c2_df["Cohort"] == "Holdout_Broad2D") & (c2_df["Model_Spec"] == "M1_HLA_Alone")].iloc[0]
    rows_a = [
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
    ya = np.arange(len(rows_a))
    for i, (lbl, est, lo, hi, pv, col, mk) in enumerate(rows_a):
        ax.errorbar(est, i, xerr=[[est - lo], [hi - est]], fmt=mk, color=col, ecolor=col, elinewidth=1.5, capsize=3.2, markersize=5.8)
        ax.text(0.38, i, f"{est:+.3f} [{lo:+.2f}, {hi:+.2f}] (p={pv:.2g})", va="center", ha="left", fontsize=7.2, color=col, fontweight="bold")
    ax.axvline(0.0, color="#222222", lw=0.9, ls="--")
    ax.set_yticks(ya)
    ax.set_yticklabels([r[0] for r in rows_a], fontsize=7.6, fontweight="bold")
    ax.invert_yaxis()
    ax.set_xlim(-0.56, 0.96)
    ax.set_xlabel("Standardized Effect Size (+/- 95% CI)")
    ax.set_title("A. Reconciled Claims & Compatible Intervals (Worked Example)")

    # =========================================================================
    # Panel B: Between-Cohort ALAS1-Heme6 Correlation Comparison
    # =========================================================================
    ax = axes[0, 1]
    keep_b = [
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
    yb = np.arange(len(keep_b))
    for i, (key, lbl, col) in enumerate(keep_b):
        r = corr_df[corr_df["Cohort_Slice"] == key].iloc[0]
        est, lo, hi = float(r["Pearson_r_LocalHeme6"]), float(r["FisherZ_CI95_Low"]), float(r["FisherZ_CI95_High"])
        ax.errorbar(est, i, xerr=[[est - lo], [hi - est]], fmt="o", color=col, ecolor=col, elinewidth=1.5, capsize=3.2, markersize=5.8)
        ax.text(0.84, i, f"r={est:+.3f} [{lo:+.2f}, {hi:+.2f}]", va="center", ha="left", fontsize=7.2, color=col, fontweight="bold")
    ax.axvline(0.0, color="#222222", lw=0.9, ls="--")
    ax.set_yticks(yb)
    ax.set_yticklabels([x[1] for x in keep_b], fontsize=7.6, fontweight="bold")
    ax.invert_yaxis()
    ax.set_xlim(-0.45, 1.38)
    ax.set_xlabel("Pearson r(ALAS1, Local Heme6 Score) +/- Fisher-z 95% CI")
    ax.set_title("B. Between-Cohort ALAS1-Heme6 Correlation (0 Same-Donor 2D/3D)")

    # =========================================================================
    # Panel C: External Benchmark (Han et al. PMC7368463) Audit Accuracy & Errors
    # =========================================================================
    ax = axes[1, 0]
    wf_labels = [
        "Standard Screen QC\n(Core-50 NNMD)",
        "W0: Original Pre-Audit\n(Model.csv GrowthPattern)",
        "W1: Audit v1 Unmodified\n(Mapped IDs, Pre-Frozen)",
        "W2: Screen-Level Prototype\n(Post-Benchmark)",
    ]
    wf_keys = ["Standard_Screen_QC", "W0_Original_PreAudit", "W1_Audit_v1_Unmodified_MappedID", "W2_Refined_ScreenLevel"]
    sub_wf = wf_df.set_index("Workflow").loc[wf_keys]

    yc = np.arange(len(wf_keys))
    h = 0.25
    acc_pct = sub_wf["Raw_21_Format_Accuracy"].to_numpy() * 100.0
    exp_ov_pct = (sub_wf["Exploratory_Donor_Overlaps_Caught_of_4"].to_numpy() / 4.0) * 100.0
    excl_pct = (sub_wf["Valid_3D_Screens_Falsely_Excluded_of_10"].to_numpy() / 10.0) * 100.0

    ax.barh(yc - h, acc_pct, height=h, color=OI["blue"], label="Raw 21-Screen Format Acc (%)")
    ax.barh(yc, exp_ov_pct, height=h, color=OI["green"], label="Exploratory Overlaps Caught (%/4)")
    ax.barh(yc + h, excl_pct, height=h, color=OI["vermillion"], label="Valid 3D Falsely Excluded (%/10)")

    for i in range(len(yc)):
        ax.text(acc_pct[i] + 1.5, yc[i] - h, f"{acc_pct[i]:.1f}%", va="center", fontsize=7.2, color=OI["blue"], fontweight="bold")
        ax.text(exp_ov_pct[i] + 1.5, yc[i], f"{int(sub_wf.iloc[i]['Exploratory_Donor_Overlaps_Caught_of_4'])}/4", va="center", fontsize=7.2, color=OI["green"], fontweight="bold")
        ax.text(excl_pct[i] + 1.5, yc[i] + h, f"{int(sub_wf.iloc[i]['Valid_3D_Screens_Falsely_Excluded_of_10'])}/10", va="center", fontsize=7.2, color=OI["vermillion"], fontweight="bold")

    ax.set_yticks(yc)
    ax.set_yticklabels(wf_labels, fontsize=7.8, fontweight="bold")
    ax.invert_yaxis()
    ax.set_xlim(0, 122)
    ax.set_xlabel("Percentage (%)")
    ax.set_title("C. External Benchmark (Han et al. PMC7368463): W1 Fails False-Exclusion Gate")
    ax.legend(loc="upper right", fontsize=7.2, frameon=True)

    # =========================================================================
    # Panel D: Downstream Impact on MOESM7 2D-vs-3D Contrast Recovery (911 Genes)
    # =========================================================================
    ax = axes[1, 1]
    d_rows = [
        ("W0: Pre-Audit\n(Pools 20 into '2D')", "W0_Original_PreAudit (Pools 20 2D+3D into '2D')"),
        ("W1: Audit v1 Unmodified\n(Excludes 10/10 3D)", "W1_Audit_v1_Unmodified (Model.csv IsTraditional2D Gate)"),
        ("Naive Unpaired\n(Ignores Donor Pairing)", "Naive_Unpaired_2D_vs_3D (Ignores Donor Pairing, n=10 vs n=10)"),
        ("W2: Donor-Paired\n(10 Donors, df=9)", "W2_Refined_DonorPaired_All10 (Screen-Level Format + Paired t-Test)"),
        ("W2: Exp-Disjoint Only\n(6 Donors, Excl. 4 Overlap)", "W2_Refined_ExploratoryDisjointOnly (Excludes 4 Overlapping Donors, df=5)"),
    ]
    sub_d = down_df.set_index("Workflow_Comparison")
    yd = np.arange(len(d_rows))
    h2 = 0.27
    n_3d = [int(sub_d.loc[k, "Valid_3D_Screens_Available"]) for _, k in d_rows]
    n_fdr = [int(sub_d.loc[k, "Diff_2D_vs_3D_FDR_lt_005"]) for _, k in d_rows]
    n_nom = [int(sub_d.loc[k, "3D_Selective_Genes_Nominal_p_lt_005"]) for _, k in d_rows]

    ax.barh(yd - h2, n_3d, height=h2, color=OI["sky"], label="Valid 3D Spheroids Retained (of 10)")
    ax.barh(yd, n_nom, height=h2, color=OI["orange"], label="3D-Selective Nominal Hits (p < 0.05)")
    ax.barh(yd + h2, n_fdr, height=h2, color=OI["vermillion"], label="Bidirectional 2D/3D Hits (FDR < 0.05)")

    for i in range(len(yd)):
        ax.text(n_3d[i] + 0.2, yd[i] - h2, str(n_3d[i]), va="center", fontsize=7.4, color=OI["blue"], fontweight="bold")
        ax.text(n_nom[i] + 0.2, yd[i], str(n_nom[i]), va="center", fontsize=7.4, color=OI["orange"], fontweight="bold")
        ax.text(n_fdr[i] + 0.2, yd[i] + h2, str(n_fdr[i]), va="center", fontsize=7.4, color=OI["vermillion"], fontweight="bold")

    ax.set_yticks(yd)
    ax.set_yticklabels([lbl for lbl, _ in d_rows], fontsize=7.8, fontweight="bold")
    ax.invert_yaxis()
    ax.set_xlim(0, 12.5)
    ax.set_xlabel("Count (Screens or Differential Genes across 911 Retested)")
    ax.set_title("D. Downstream Impact on MOESM7 2D-vs-3D Contrast Recovery")
    ax.legend(loc="upper right", fontsize=7.2, frameon=True)

    fig.suptitle(
        "Methods Case Study: Reconciled Pipeline Corrections & External Benchmark on Han et al. (Nature 2020, PMC7368463)",
        fontsize=12.0, fontweight="bold", y=0.995,
    )
    for ext in (".png", ".pdf"):
        fig.savefig(FIG / f"fig_methods_audit_and_external_benchmark{ext}", dpi=300, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    if ART.exists():
        import shutil
        shutil.copy2(FIG / "fig_methods_audit_and_external_benchmark.png", ART / "fig_methods_audit_and_external_benchmark.png")
    print("[OK] Saved fig_methods_audit_and_external_benchmark.png/.pdf and copied PNG to artifact dir.")


if __name__ == "__main__":
    main()
