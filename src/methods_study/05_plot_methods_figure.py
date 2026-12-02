"""Methods Study Step 5: Generate Fig 1 (3-study benchmark), Fig 2 (biological distortions & recovery),
Fig 3 (reconciled DepMap/Sanger 3D worked-example audit), and reconciled S2 Fig (C4 multi-cohort & Sanger 3D audit)."""

from __future__ import annotations

import os
import shutil
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import numpy as np
import pandas as pd
from matplotlib.colors import ListedColormap

ROOT = Path(__file__).resolve().parents[2]
RES = ROOT / "results"
OUT = RES / "methods_study"
FIG = ROOT / "figures"
ART_ENV = os.environ.get("OGC_ARTIFACT_DIR", "").strip()
ART = Path(ART_ENV) if ART_ENV else None
FIG.mkdir(parents=True, exist_ok=True)

OI = {
    "black": "#111111",
    "orange": "#E69F00",
    "sky": "#56B4E9",
    "green": "#009E73",
    "blue": "#0072B2",
    "vermillion": "#D55E00",
    "purple": "#CC79A7",
    "grey": "#7A7A7A",
    "lightgrey": "#D9D9D9",
}

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 8.6,
    "axes.titlesize": 9.8,
    "axes.titleweight": "bold",
    "axes.labelsize": 8.8,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "savefig.dpi": 300,
})


def save_fig_set(fig: plt.Figure, stem: str, copy_legacy_fig1: bool = False) -> None:
    for ext in (".png", ".pdf"):
        fig.savefig(FIG / f"{stem}{ext}", dpi=300, bbox_inches="tight", facecolor="white")
    if copy_legacy_fig1:
        for ext in (".png", ".pdf"):
            shutil.copy2(FIG / f"{stem}{ext}", FIG / f"fig_methods_audit_and_external_benchmark{ext}")
    if ART is not None and ART.exists():
        shutil.copy2(FIG / f"{stem}.png", ART / f"{stem}.png")
        if copy_legacy_fig1:
            shutil.copy2(FIG / f"{stem}.png", ART / "fig_methods_audit_and_external_benchmark.png")
    plt.close(fig)


def plot_fig1_multicohort_benchmark(routing: pd.DataFrame, bench: pd.DataFrame) -> None:
    """Fig 1: Screen/column routing heatmap (A) + same-polarity Wilson-CI benchmark (B)."""
    b1 = routing[routing["Cohort"] == "B1_Han2020_LUAD"].copy()
    # Order B1 cleanly: 10 2D, 10 3D, 1 InVivo, 15 Derived
    fmt_ord_b1 = {"2D": 0, "3D": 1, "InVivo": 2, "Derived_Summary": 3}
    b1 = b1.assign(_o=b1["True_Format"].map(fmt_ord_b1)).sort_values(["_o", "Column_Name"]).drop(columns=["_o"])

    b2 = routing[routing["Cohort"] == "B2_Neiswender2026_2x2"].copy()
    # Order B2 cleanly: Adh Plastic (3), Adh Dome (7), Org Plastic (4), Org Dome (4)
    b2 = b2.assign(
        _is_org=b2["Column_Name"].str.contains("_Org_").astype(int),
        _is_dome=b2["True_Format"].eq("3D").astype(int),
    ).sort_values(["_is_org", "_is_dome", "Column_Name"]).drop(columns=["_is_org", "_is_dome"])

    b3 = routing[routing["Cohort"] == "B3_Zimmerman2025_PDAC"].copy()
    # Order B3 cleanly: 20 InVitro, then 40 Male/Female InVivo
    b3 = b3.assign(_vivo=b3["True_Format"].eq("InVivo").astype(int)).sort_values(["_vivo", "Column_Name"]).drop(columns=["_vivo"])

    combined = pd.concat([b1, b2, b3], ignore_index=True)

    # Color encoding: 0=2D, 1=3D, 2=InVivo, 3=Derived_Summary, 4=Unknown_Or_Rejected
    code_map = {
        "2D": 0,
        "3D": 1,
        "InVivo": 2,
        "Derived_Summary": 3,
        "Unknown_Or_Rejected": 4,
    }
    cmap = ListedColormap([OI["blue"], OI["green"], OI["vermillion"], OI["purple"], OI["lightgrey"]])

    wf_rows_a = [
        ("True_Format", "Reference Ground Truth"),
        ("W0_Format", "W0: Pre-Audit (Model.csv)"),
        ("W1_Mapped_Format", "W1: Audit v1 (+ID Map)"),
        ("W2_Format", "W2: Han-Tuned (v2)"),
        ("W3_HeaderOnly_Format", "W3: Pre-Frozen (Header-Only)"),
        ("W3_SampleMeta_Format", "W3: Pre-Frozen (+Sample Meta)"),
    ]
    mat = np.zeros((len(wf_rows_a), len(combined)), dtype=int)
    for r_i, (col_k, _) in enumerate(wf_rows_a):
        mat[r_i, :] = [code_map.get(v, 4) for v in combined[col_k]]

    fig = plt.figure(figsize=(16.8, 11.8))
    gs = fig.add_gridspec(2, 1, height_ratios=[0.95, 1.55], hspace=0.38)

    # --- Panel A: Column-level Routing Tile Map ---
    ax_a = fig.add_subplot(gs[0])
    # Insert 2 small blank divider columns between studies by plotting 3 contiguous blocks with white gaps
    n1, n2, n3 = len(b1), len(b2), len(b3)
    gap = 2.0
    x_starts = [0.0, n1 + gap, n1 + gap + n2 + gap]
    blocks = [(0, n1, x_starts[0]), (n1, n1 + n2, x_starts[1]), (n1 + n2, n1 + n2 + n3, x_starts[2])]

    for i0, i1, x0 in blocks:
        sub = mat[:, i0:i1]
        for r_i in range(sub.shape[0]):
            for c_j in range(sub.shape[1]):
                val = sub[r_i, c_j]
                rect = mpatches.Rectangle(
                    (x0 + c_j, r_i),
                    1.0,
                    0.82,
                    facecolor=cmap(val),
                    edgecolor="white",
                    linewidth=0.45,
                )
                ax_a.add_patch(rect)

    total_w = x_starts[2] + n3
    ax_a.set_xlim(-0.5, total_w + 0.5)
    ax_a.set_ylim(len(wf_rows_a) + 0.05, -0.85)
    ax_a.set_yticks(np.arange(len(wf_rows_a)) + 0.41)
    ax_a.set_yticklabels([lbl for _, lbl in wf_rows_a], fontsize=8.4, fontweight="bold")
    ax_a.spines["left"].set_visible(False)
    ax_a.spines["bottom"].set_visible(False)
    ax_a.tick_params(axis="x", bottom=False, labelbottom=False)
    ax_a.tick_params(axis="y", length=0)

    # Top study labels & sub-group brackets
    study_headers = [
        (x_starts[0], x_starts[0] + n1, "B1: Han et al. 2020 LUAD (36 cols)\n[10 2D | 10 3D | 1 InVivo | 15 Derived]"),
        (x_starts[1], x_starts[1] + n2, "B2: Neiswender 2026 2x2 (18)\n[3 Adh-P | 7 Adh-D | 4 Org-P | 4 Org-D]"),
        (x_starts[2], x_starts[2] + n3, "B3: Pre-Frozen Zimmerman 2025 PDAC (60 cols)\n[20 InVitro Culture | 40 Male/Female Xenograft Tumours]"),
    ]
    for xs, xe, hdr in study_headers:
        xm = 0.5 * (xs + xe)
        ax_a.text(xm, -0.22, hdr, ha="center", va="bottom", fontsize=8.3, fontweight="bold", color=OI["black"])
        ax_a.plot([xs + 0.1, xe - 0.1], [-0.08, -0.08], color=OI["black"], lw=1.1, clip_on=False)

    ax_a.set_title("A. Per-Column Screen Routing Across Three Multi-Format Benchmarks (114 Screens/Columns)", loc="left", pad=22)

    legend_handles = [
        mpatches.Patch(facecolor=OI["blue"], edgecolor="#444444", lw=0.4, label="2D Culture / Plastic / In Vitro"),
        mpatches.Patch(facecolor=OI["green"], edgecolor="#444444", lw=0.4, label="3D Spheroid / Matrigel Dome / Organoid"),
        mpatches.Patch(facecolor=OI["vermillion"], edgecolor="#444444", lw=0.4, label="In Vivo Xenograft Tumour"),
        mpatches.Patch(facecolor=OI["purple"], edgecolor="#444444", lw=0.4, label="Derived Contrast / Summary Rejected"),
        mpatches.Patch(facecolor=OI["lightgrey"], edgecolor="#444444", lw=0.4, label="Unknown Format / Falsely Excluded"),
    ]
    ax_a.legend(
        handles=legend_handles,
        loc="upper center",
        bbox_to_anchor=(0.5, -0.02),
        ncol=5,
        frameon=True,
        facecolor="#FAFAFA",
        edgecolor="#CCCCCC",
        fontsize=8.0,
    )

    # --- Panel B: Four Aligned Same-Polarity (Higher = Better) Wilson-CI Panels ---
    gs_b = gs[1].subgridspec(1, 4, wspace=0.14)
    panel_specs = [
        ("Raw_Format_Accuracy", "Raw_Format_CI95_Low", "Raw_Format_CI95_High", "Raw_Format_Hits", "N_Raw_Screens", "B1. Assay Format Accuracy\n(Higher = Better)"),
        ("Valid_Non2D_Retention_Rate", "Valid_Non2D_Retention_CI95_Low", "Valid_Non2D_Retention_CI95_High", "Valid_Non2D_Retained", "N_Non2D_Screens", "B2. Valid 3D / In Vivo Retained\n(Higher = Better)"),
        ("Derived_Rejected_Rate", "Derived_Rejected_CI95_Low", "Derived_Rejected_CI95_High", "Derived_Cols_Rejected", "N_Derived_Cols", "B3. Derived Summary Rejected\n(B1 15 Contrast Cols)"),
        ("DepMap_Overlap_Rate", "DepMap_Overlap_CI95_Low", "DepMap_Overlap_CI95_High", "DepMap_Overlaps_Caught", "N_DepMap_Overlaps", "B4. DepMap Donor Overlaps Caught\n(Automated / Mapped)"),
    ]

    study_blocks = [
        ("B1_Han2020_LUAD", "B1: Han 2020"),
        ("B2_Neiswender2026_2x2", "B2: Neiswender 2x2"),
        ("B3_Zimmerman2025_PDAC", "B3: Zimmerman (Prosp.)"),
    ]
    wf_list = [
        ("Standard_Screen_QC", "Standard QC (NNMD)", OI["grey"], "s"),
        ("W0_Original_PreAudit", "W0: Pre-Audit", OI["orange"], "^"),
        ("W1_Audit_v1_Unmodified_RawString", "W1: Audit v1 (Raw)", OI["sky"], "o"),
        ("W1_Audit_v1_Unmodified_MappedID", "W1: Audit v1 (+Map)", OI["blue"], "o"),
        ("W2_Refined_ScreenLevel", "W2: Han-Tuned (v2)", OI["purple"], "D"),
        ("W3_PreFrozen_HeaderOnly", "W3: Pre-Frozen (Hdr)", OI["green"], "P"),
        ("W3_PreFrozen_WithSampleMeta", "W3: Pre-Frozen (+Meta)", OI["vermillion"], "*"),
    ]

    row_y = []
    row_lbls = []
    row_records = []
    sep_y = []
    y_cur = 0.0
    for s_idx, (s_key, s_title) in enumerate(study_blocks):
        if s_idx > 0:
            sep_y.append(y_cur - 0.35)
        for wf_key, wf_lbl, col, mk in wf_list:
            r = bench[(bench["Cohort"] == s_key) & (bench["Workflow"] == wf_key)].iloc[0]
            row_y.append(y_cur)
            prefix = f"{s_title.split(':')[0]} | " if wf_key == "Standard_Screen_QC" else "     "
            row_lbls.append(f"{prefix}{wf_lbl}")
            row_records.append((r, col, mk, wf_key, s_key))
            y_cur += 1.0
        y_cur += 0.65

    bench_indexed = bench.set_index(["Cohort", "Workflow"])
    for p_idx, (m_col, lo_col, hi_col, k_col, n_col, p_title) in enumerate(panel_specs):
        ax = fig.add_subplot(gs_b[0, p_idx])
        # Subtle study bands
        ax.axhspan(-0.5, 6.5, color="#F6F9FC", zorder=0)
        ax.axhspan(7.15, 14.15, color="#FFFDF5", zorder=0)
        ax.axhspan(14.8, 21.8, color="#F6FAF7", zorder=0)
        for sy in sep_y:
            ax.axhline(sy, color="#BBBBBB", lw=0.8, ls="-", zorder=1)

        for yv, (r, col, mk, wf_key, s_key) in zip(row_y, row_records):
            val = r[m_col]
            if pd.isna(val):
                txt = "Out of scope" if m_col != "Derived_Rejected_Rate" else "N/A (0 derived)"
                ax.text(8.0, yv, txt, va="center", ha="left", fontsize=7.1, color=OI["grey"], style="italic")
                continue
            est = float(val) * 100.0
            lo = float(r[lo_col]) * 100.0
            hi = float(r[hi_col]) * 100.0
            k_i = int(round(float(r[k_col])))
            n_i = int(round(float(r[n_col])))
            ms = 7.4 if mk == "*" else 5.6
            ax.errorbar(
                est,
                yv,
                xerr=[[max(0.0, est - lo)], [max(0.0, hi - est)]],
                fmt=mk,
                color=col,
                ecolor=col,
                elinewidth=1.35,
                capsize=2.6,
                markersize=ms,
                zorder=3,
            )
            ax.text(104.0, yv, f"{k_i}/{n_i}", va="center", ha="left", fontsize=7.3, fontweight="bold", color=col)

        ax.axvline(100.0, color="#DDDDDD", lw=0.8, ls="--", zorder=1)
        ax.set_xlim(-6, 134)
        ax.set_xticks([0, 25, 50, 75, 100])
        ax.set_xlabel("% (95% Wilson CI)")
        ax.set_yticks(row_y)
        if p_idx == 0:
            ax.set_yticklabels(row_lbls, fontsize=7.7, fontweight="bold")
        else:
            ax.tick_params(axis="y", labelleft=False, length=0)
        ax.invert_yaxis()
        ax.set_title(p_title, fontsize=9.0, pad=8)

    fig.suptitle(
        "Fig 1. Screen-Level Hygiene Across Han et al. (B1), Neiswender et al. (B2), and Pre-Frozen Zimmerman et al. (B3)",
        fontsize=12.0,
        fontweight="bold",
        y=0.99,
    )
    save_fig_set(fig, "Fig1_multicohort_screen_hygiene_benchmark", copy_legacy_fig1=True)


def plot_fig2_biological_consequences(contrasts: pd.DataFrame, mc_sum: dict) -> None:
    """Fig 2: Downstream biological consequences & signal recovery across B1, B2, and B3."""
    fig, axes = plt.subplots(1, 3, figsize=(17.6, 5.9))
    plt.subplots_adjust(wspace=0.30)

    # --- Panel A: B1 Han et al. (911 genes) paired 3D-2D vs H23 in vivo gain ---
    ax = axes[0]
    b1 = contrasts[contrasts["Cohort"] == "B1_Han2020_LUAD"].dropna(subset=["True_Contrast_B_minus_A", "Misrouted_Or_Unpaired_Contrast"]).copy()
    # In contrasts table for B1, True_Contrast_B_minus_A is 10-line 3D-2D mean diff, Misrouted_Or_Unpaired_Contrast is H23_invivo - H23_2d
    ax.axhline(0.0, color="#999999", lw=0.75, ls="--")
    ax.axvline(0.0, color="#999999", lw=0.75, ls="--")

    other = b1[(b1["True_FDR"] >= 0.05) & ~((b1["True_p"] < 0.05) & (b1["True_Contrast_B_minus_A"] < 0))]
    nom3d = b1[(b1["True_FDR"] >= 0.05) & (b1["True_p"] < 0.05) & (b1["True_Contrast_B_minus_A"] < 0)]
    fdr05 = b1[b1["True_FDR"] < 0.05]

    ax.scatter(other["True_Contrast_B_minus_A"], other["Misrouted_Or_Unpaired_Contrast"], s=10, color="#B8C4CC", alpha=0.55, rasterized=False, label="Other genes (n=900)")
    ax.scatter(nom3d["True_Contrast_B_minus_A"], nom3d["Misrouted_Or_Unpaired_Contrast"], s=32, color=OI["green"], edgecolor="white", lw=0.5, label="3D-selective p<0.05 (n=9)", zorder=4)
    ax.scatter(fdr05["True_Contrast_B_minus_A"], fdr05["Misrouted_Or_Unpaired_Contrast"], s=58, color=OI["vermillion"], edgecolor="black", lw=0.6, label="Paired FDR<0.05 (n=2)", zorder=5)

    # Fit line
    xv = b1["True_Contrast_B_minus_A"].to_numpy(float)
    yv = b1["Misrouted_Or_Unpaired_Contrast"].to_numpy(float)
    m, c = np.polyfit(xv, yv, 1)
    xs = np.linspace(xv.min(), xv.max(), 100)
    ax.plot(xs, m * xs + c, color=OI["blue"], lw=1.4, ls="-", zorder=3)

    b1_labels = {
        "TLN1": (0.25, 0.30),
        "NHEJ1": (0.25, 0.45),
        "GPX4": (-1.3, -4.8),
        "SEPSECS": (0.65, 2.2),
        "TRNAU1AP": (-2.35, 3.2),
    }
    b1_idx = b1.set_index("Gene")
    for g, (dx, dy) in b1_labels.items():
        if g in b1_idx.index:
            px, py = float(b1_idx.loc[g, "True_Contrast_B_minus_A"]), float(b1_idx.loc[g, "Misrouted_Or_Unpaired_Contrast"])
            ax.annotate(g, (px, py), xytext=(px + dx, py + dy), fontsize=7.6, fontweight="bold",
                        color=OI["vermillion"] if g in {"TLN1", "NHEJ1"} else OI["green"],
                        arrowprops=dict(arrowstyle="-", color="#666666", lw=0.7))

    ax.text(0.03, 0.96, f"9-line 3D-2D vs H23 in vivo:\nr = +{mc_sum['B1_Han2020_LUAD']['h23_3d2d_vs_invivo_r']:.3f} (p = {mc_sum['B1_Han2020_LUAD']['h23_3d2d_vs_invivo_p']:.1e})",
            transform=ax.transAxes, va="top", ha="left", fontsize=7.7, fontweight="bold",
            bbox=dict(boxstyle="round,pad=0.3", facecolor="white", edgecolor="#CCCCCC", alpha=0.92))
    ax.legend(loc="lower right", fontsize=7.1, frameon=True)
    ax.set_xlabel("Paired Spheroid - Monolayer Shift (Mean 3D - 2D, T-score)")
    ax.set_ylabel("Held-Out H23 In Vivo Gain (H23_inVivo - H23_2D)")
    ax.set_title("A. B1 (Han 2020): Recovery of 3D & In Vivo Signal")

    # --- Panel B: B2 Neiswender 2026 W0 Org-Adh vs W3 True Paired Dome-Plastic ---
    ax = axes[1]
    b2 = contrasts[contrasts["Cohort"] == "B2_Neiswender2026_2x2"].copy()
    ax.axhline(0.0, color="#999999", lw=0.75, ls="--")
    ax.axvline(0.0, color="#999999", lw=0.75, ls="--")

    spurious = b2[b2["Misrouted_Or_Unpaired_FDR"] < 0.05]
    top_dome = b2[b2["Gene"].isin(["BIRC5", "KDSR", "RHOA", "SLC36A3"])]
    bg_b2 = b2[~b2["Gene"].isin(set(spurious["Gene"]) | set(top_dome["Gene"]))]

    ax.scatter(bg_b2["Misrouted_Or_Unpaired_Contrast"], bg_b2["True_Contrast_B_minus_A"], s=11, color="#B8C4CC", alpha=0.55, label="Other genes (n=992)")
    ax.scatter(top_dome["Misrouted_Or_Unpaired_Contrast"], top_dome["True_Contrast_B_minus_A"], s=42, color=OI["green"], edgecolor="black", lw=0.5, label="True paired shift (p<0.02)", zorder=4)
    ax.scatter(spurious["Misrouted_Or_Unpaired_Contrast"], spurious["True_Contrast_B_minus_A"], s=65, marker="^", color=OI["vermillion"], edgecolor="black", lw=0.6, label="W0 False-Pos FDR<0.05 (n=4)", zorder=5)

    b2_idx = b2.set_index("Gene")
    b2_ann = {
        "RPS4X": (-0.65, 0.25, OI["vermillion"], "RPS4X\n(Donor sex)"),
        "SQLE": (-0.15, -0.26, OI["vermillion"], "SQLE (Serum-free)"),
        "PPP2CA": (0.12, 0.22, OI["vermillion"], "PPP2CA"),
        "NEUROD2": (0.28, -0.18, OI["vermillion"], "NEUROD2"),
        "BIRC5": (0.28, -0.06, OI["green"], "BIRC5"),
        "KDSR": (-0.62, -0.14, OI["green"], "KDSR"),
        "RHOA": (0.22, 0.04, OI["green"], "RHOA"),
    }
    for g, (dx, dy, col, lbl) in b2_ann.items():
        if g in b2_idx.index:
            px, py = float(b2_idx.loc[g, "Misrouted_Or_Unpaired_Contrast"]), float(b2_idx.loc[g, "True_Contrast_B_minus_A"])
            ax.annotate(lbl, (px, py), xytext=(px + dx, py + dy), fontsize=7.3, fontweight="bold", color=col,
                        arrowprops=dict(arrowstyle="-", color="#666666", lw=0.7))

    ax.text(0.03, 0.96, f"W0 (Org-Adh) vs True:\nr = {mc_sum['B2_Neiswender2026_2x2']['W0_vs_true_Dome_Plastic_corr_r']:+.3f} (all p>0.14 paired)",
            transform=ax.transAxes, va="top", ha="left", fontsize=7.3, fontweight="bold",
            bbox=dict(boxstyle="round,pad=0.28", facecolor="white", edgecolor="#CCCCCC", alpha=0.92))
    ax.set_ylim(-0.64, 1.02)
    ax.set_xlim(-1.38, 1.92)
    ax.legend(loc="upper right", fontsize=6.9, frameon=True)
    ax.set_xlabel("Misrouted W0 Contrast: Model Origin (Org - Adh Chronos)")
    ax.set_ylabel("W3 Matched Substrate Contrast (Dome - Plastic)")
    ax.set_title("B. B2 (Neiswender 2026): W0 Model-Origin Artifacts")

    # --- Panel C: B3 Pre-Frozen Zimmerman 2025 InVitro vs InVivo Mean Z ---
    ax = axes[2]
    b3 = contrasts[contrasts["Cohort"] == "B3_Zimmerman2025_PDAC"].copy()
    ax.axhline(0.0, color="#888888", lw=0.8, ls="--")
    ax.axvline(0.0, color="#888888", lw=0.8, ls="--")
    lims = [-3.0, 2.0]
    ax.plot(lims, lims, color="#CCCCCC", lw=1.0, ls=":")

    # Shade Sign-Inversion Quadrant (InVitro < 0, InVivo > 0)
    rect_sw = mpatches.Rectangle((-3.0, 0.0), 3.0, 2.0, facecolor="#FFF4E8", alpha=0.7, zorder=0)
    ax.add_patch(rect_sw)

    ap2_pten = {"AP2S1", "AP2M1", "PTEN", "AP2A1", "AP2B1", "AP2A2"}
    pos_ctrl = b3[b3["Gene"].str.startswith("sgR")]
    nt_ctrl = b3[b3["Gene"].str.startswith("Control_")]
    key_b3 = b3[b3["Gene"].isin(ap2_pten)]
    other_b3 = b3[~b3["Gene"].isin(ap2_pten | set(pos_ctrl["Gene"]) | set(nt_ctrl["Gene"]))]

    ax.scatter(nt_ctrl["Arm_A_Mean"], nt_ctrl["Arm_B_Mean"], s=20, color=OI["grey"], marker="x", label="Non-targeting ctrls (n=10)", zorder=2)
    ax.scatter(other_b3["Arm_A_Mean"], other_b3["Arm_B_Mean"], s=20, color=OI["sky"], alpha=0.8, label="PtdIns targets (n=106)", zorder=2)
    ax.scatter(pos_ctrl["Arm_A_Mean"], pos_ctrl["Arm_B_Mean"], s=34, color=OI["blue"], marker="s", label="Positive ribo ctrls (n=10)", zorder=3)
    ax.scatter(key_b3["Arm_A_Mean"], key_b3["Arm_B_Mean"], s=68, color=OI["vermillion"], edgecolor="black", lw=0.7, label="PTEN / AP-2 switch (n=6)", zorder=5)

    b3_idx = b3.set_index("Gene")
    b3_ann = {
        "AP2S1": (-0.85, 0.55),
        "AP2M1": (0.22, 0.35),
        "PTEN": (-0.60, 0.25),
        "AP2A1": (-0.95, 0.32),
        "AP2B1": (0.35, -0.35),
    }
    for g, (dx, dy) in b3_ann.items():
        if g in b3_idx.index:
            px, py = float(b3_idx.loc[g, "Arm_A_Mean"]), float(b3_idx.loc[g, "Arm_B_Mean"])
            ax.annotate(g, (px, py), xytext=(px + dx, py + dy), fontsize=7.6, fontweight="bold", color=OI["vermillion"],
                        arrowprops=dict(arrowstyle="-", color="#444444", lw=0.75))

    ax.text(-2.95, 1.85, "SIGN-INVERSION QUADRANT\n(Essential In Vitro -> Suppressor In Vivo)", fontsize=6.8, fontweight="bold", color=OI["vermillion"], va="top")
    ax.text(0.98, 0.96, f"W3 (+MOESM4 Meta):\n17 FDR<0.05 genes\nAP2S1/M1 FDR=5.5e-9\n(W0 pool: -0.16/-0.19)",
            transform=ax.transAxes, va="top", ha="right", fontsize=6.9, fontweight="bold",
            bbox=dict(boxstyle="round,pad=0.28", facecolor="white", edgecolor="#CCCCCC", alpha=0.92))
    ax.legend(loc="lower right", fontsize=6.8, frameon=True)
    ax.set_xlim(-3.05, 1.48)
    ax.set_ylim(-2.65, 2.02)
    ax.set_xlabel("In Vitro Mean Z-Score (20 Culture Replicates)")
    ax.set_ylabel("In Vivo Mean Z-Score (40 Male/Female Tumours)")
    ax.set_title("C. B3 (Prospective Zimmerman 2025): AP-2/PTEN Inversion")

    fig.suptitle(
        "Fig 2. Impact of Screen-Format Hygiene on Biological Contrast Recovery Across Three Benchmarks",
        fontsize=12.0,
        fontweight="bold",
        y=1.02,
    )
    save_fig_set(fig, "Fig2_multicohort_biological_consequences")


def plot_fig3_worked_example(claims: pd.DataFrame, corr_df: pd.DataFrame, c2_df: pd.DataFrame) -> None:
    """Fig 3: Worked-example DepMap/Sanger 3D conservation (A), C4/C3/C2 forest (B), and ALAS1-Heme6 comparison (C)."""
    fig = plt.figure(figsize=(17.0, 10.2))
    gs = fig.add_gridspec(2, 2, height_ratios=[0.52, 1.48], width_ratios=[1.12, 1.0], hspace=0.40, wspace=0.48)

    # --- Panel A: Exact 1,103 DepMap 24Q4 & 155 Sanger 3D Model Conservation ---
    ax_a = fig.add_subplot(gs[0, :])
    depmap_segs = [
        ("Exploratory 2D (N=567)", 567, OI["blue"]),
        ("Holdout 2D (N=238)", 238, OI["sky"]),
        ("Sanger Strict 2D (N=240)", 240, OI["green"]),
        ("41", 41, OI["orange"]),
        ("17", 17, OI["grey"]),
    ]
    left = 0
    for lbl, val, col in depmap_segs:
        ax_a.barh(0, val, left=left, height=0.46, color=col, edgecolor="white", lw=1.0)
        if val >= 200:
            ax_a.text(left + val / 2, 0, lbl, ha="center", va="center", color="white", fontsize=7.8, fontweight="bold")
        left += val
    ax_a.annotate("Reclassified 2DS (N=41)", (1065.5, -0.22), xytext=(1135, -0.34),
                  fontsize=7.6, fontweight="bold", color=OI["orange"], va="center",
                  arrowprops=dict(arrowstyle="-", color=OI["orange"], lw=0.9))
    ax_a.annotate("Dropped Duplicates (N=17)", (1094.5, 0.22), xytext=(1135, 0.34),
                  fontsize=7.6, fontweight="bold", color=OI["grey"], va="center",
                  arrowprops=dict(arrowstyle="-", color=OI["grey"], lw=0.9))
    ax_a.text(1122, 0, "Total = 1,103 paired DepMap 24Q4 models (1,086 retained 2D; 0 authentic 3D)", va="center", ha="left", fontsize=7.9, fontweight="bold")

    # Bar 2: True 3D Coverage (Sanger 155 vs NextGen blocked)
    ax_a.barh(1.05, 155, left=0, height=0.46, color=OI["vermillion"], edgecolor="white", lw=1.0)
    ax_a.barh(1.05, 6, left=155, height=0.46, color=OI["lightgrey"], edgecolor="white", lw=1.0)
    ax_a.text(77.5, 1.05, "3D (N=155)", ha="center", va="center", color="white", fontsize=7.6, fontweight="bold")
    ax_a.text(175, 1.05, "Wellcome Sanger 3D Organoids: 161 paired -> 155 donor-dedup (6 duplicates removed)  |  Broad 26Q3 NextGen: portal-blocked (only B2 minipool public)",
              va="center", ha="left", fontsize=7.9, fontweight="bold", color=OI["black"])

    ax_a.set_yticks([0, 1.05])
    ax_a.set_yticklabels(["DepMap 24Q4\nPaired Models", "Authentic 3D\nOrganoids"], fontsize=8.4, fontweight="bold")
    ax_a.set_ylim(1.55, -0.60)
    ax_a.set_xlim(0, 1860)
    ax_a.set_xlabel("Cancer Models / Unique Donors (Count)")
    ax_a.set_title("A. Motivating Case-Study Conservation: DepMap 24Q4 (0 Authentic 3D) vs Wellcome Sanger Organoids (N=155)", loc="left")

    # --- Panel B: Reconciled Dispositions Forest Plot ---
    ax_b = fig.add_subplot(gs[1, 0])
    c2_m1 = c2_df[(c2_df["Cohort"] == "Holdout_Broad2D") & (c2_df["Model_Spec"] == "M1_HLA_Alone")].iloc[0]
    c2_s4 = c2_df[(c2_df["Cohort"] == "Confirm_Sanger_StrictDisjoint") & (c2_df["Model_Spec"] == "M4_HLA_plus_TUBB_CN_Expr_6pFlank_FGA_6q")].iloc[0]
    rows_b = [
        ("C4 Legacy Mislabeled '3D' (2DS, N=57)", -0.175507, -0.311661, -0.039354, 0.0127, OI["grey"], "x"),
        ("C4 Reclassified 2DS Disjoint (N=41)", claims.loc["HC-02", "Effect_Estimate"], claims.loc["HC-02", "CI95_Low"], claims.loc["HC-02", "CI95_High"], claims.loc["HC-02", "P_Value"], OI["blue"], "o"),
        ("C4 Authentic Sanger 3D Marg (N=155)", claims.loc["HC-06", "Effect_Estimate"], claims.loc["HC-06", "CI95_Low"], claims.loc["HC-06", "CI95_High"], claims.loc["HC-06", "P_Value"], OI["orange"], "D"),
        ("C3 2D SangerStrict | Heme6 (N=240)", claims.loc["HC-07", "Effect_Estimate"], claims.loc["HC-07", "CI95_Low"], claims.loc["HC-07", "CI95_High"], claims.loc["HC-07", "P_Value"], OI["blue"], "o"),
        ("C3 Unused CMP U1 | Heme6 (N=59)", claims.loc["HC-08", "Effect_Estimate"], claims.loc["HC-08", "CI95_Low"], claims.loc["HC-08", "CI95_High"], claims.loc["HC-08", "P_Value"], OI["vermillion"], "s"),
        ("C3 Authentic 3D U2 | Heme6 (N=155)", claims.loc["HC-09", "Effect_Estimate"], claims.loc["HC-09", "CI95_Low"], claims.loc["HC-09", "CI95_High"], claims.loc["HC-09", "P_Value"], OI["vermillion"], "D"),
        ("C3 Combined U1+U2 RE (N=214)", claims.loc["HC-10", "Effect_Estimate"], claims.loc["HC-10", "CI95_Low"], claims.loc["HC-10", "CI95_High"], claims.loc["HC-10", "P_Value"], OI["purple"], "^"),
        ("C2 Holdout Loss_HLA M1 (N=238)", float(c2_m1["beta_Loss_HLA"]), float(c2_m1["ci95_low_HLA"]), float(c2_m1["ci95_high_HLA"]), float(c2_m1["p_Loss_HLA"]), OI["grey"], "s"),
        ("C2 Holdout M4 | TUBB+6p (N=238)", claims.loc["HC-13", "Effect_Estimate"], claims.loc["HC-13", "CI95_Low"], claims.loc["HC-13", "CI95_High"], claims.loc["HC-13", "P_Value"], OI["vermillion"], "s"),
        ("C2 Sanger 3D Neg_TUBB -> TUBB4B (N=155)", claims.loc["HC-14", "Effect_Estimate"], claims.loc["HC-14", "CI95_Low"], claims.loc["HC-14", "CI95_High"], claims.loc["HC-14", "P_Value"], OI["green"], "D"),
    ]
    ax_b.axhspan(-0.5, 2.5, color="#F6F9FC", zorder=0)
    ax_b.axhspan(2.5, 6.5, color="#FFF9F3", zorder=0)
    ax_b.axhspan(6.5, 9.5, color="#F7FBF8", zorder=0)
    ax_b.axhline(2.5, color="#CCCCCC", lw=0.8)
    ax_b.axhline(6.5, color="#CCCCCC", lw=0.8)
    ax_b.axvline(0.0, color="#222222", lw=0.9, ls="--")

    for i, (lbl, est, lo, hi, pv, col, mk) in enumerate(rows_b):
        ax_b.errorbar(float(est), i, xerr=[[float(est) - float(lo)], [float(hi) - float(est)]],
                      fmt=mk, color=col, ecolor=col, elinewidth=1.45, capsize=3.0, markersize=5.6, zorder=3)
        ax_b.text(0.41, i, f"{float(est):+.3f} [{float(lo):+.2f}, {float(hi):+.2f}] (p={float(pv):.2g})",
                  va="center", ha="left", fontsize=7.2, fontweight="bold", color=col)
    ax_b.set_yticks(np.arange(len(rows_b)))
    ax_b.set_yticklabels([r[0] for r in rows_b], fontsize=7.6, fontweight="bold")
    ax_b.invert_yaxis()
    ax_b.set_xlim(-0.56, 1.02)
    ax_b.set_xlabel("Standardized Effect Size (+/- 95% CI)")
    ax_b.set_title("B. Lead Dispositions: C4 On Hold; C3 & C2 Closed (No-Go)", loc="left")

    # --- Panel C: Between-Cohort ALAS1-Heme6 Correlations ---
    ax_c = fig.add_subplot(gs[1, 1])
    keep_c = [
        ("Exploratory_Broad2D (Pan-Cancer)", "Broad Exploratory 2D (N=567)", OI["blue"]),
        ("Confirm_Sanger_StrictDisjoint (Pan-Cancer)", "Sanger Strict 2D (N=240)", OI["blue"]),
        ("U1_Unused_Sanger_CMP_2D (Pan-Cancer)", "Unused CMP 2D (N=59)", OI["sky"]),
        ("All2D_1045 (Matched GI: Bowel Only)", "All2D GI: Bowel (N=55)", OI["grey"]),
        ("All2D_1045 (Matched GI: Esophagus/Stomach Only)", "All2D GI: Esoph/Stom (N=57)", OI["grey"]),
        ("All2D_1045 (Matched GI: Bowel + Esoph/Stom)", "All2D GI Combined (N=112)", OI["black"]),
        ("U2_Sanger_3D_Organoids (Large Intestine N=81)", "Sanger 3D: Bowel (N=81)", OI["vermillion"]),
        ("U2_Sanger_3D_Organoids (Esophagus/Stomach N=61)", "Sanger 3D: Esoph/Stom (N=61)", OI["vermillion"]),
        ("U2_Sanger_3D_Organoids (Matched GI N=142)", "Sanger 3D GI Combined (N=142)", OI["vermillion"]),
        ("U2_Sanger_3D_Organoids (Pan-Tissue N=155)", "Sanger 3D Pan-Tissue (N=155)", OI["orange"]),
    ]
    ax_c.axhspan(-0.5, 5.5, color="#F6F9FC", zorder=0)
    ax_c.axhspan(5.5, 9.5, color="#FFF9F3", zorder=0)
    ax_c.axhline(5.5, color="#CCCCCC", lw=0.8)
    ax_c.axvline(0.0, color="#222222", lw=0.9, ls="--")

    for i, (key, lbl, col) in enumerate(keep_c):
        r = corr_df[corr_df["Cohort_Slice"] == key].iloc[0]
        est, lo, hi = float(r["Pearson_r_LocalHeme6"]), float(r["FisherZ_CI95_Low"]), float(r["FisherZ_CI95_High"])
        ax_c.errorbar(est, i, xerr=[[est - lo], [hi - est]], fmt="o", color=col, ecolor=col, elinewidth=1.45, capsize=3.0, markersize=5.6, zorder=3)
        ax_c.text(0.84, i, f"r={est:+.3f} [{lo:+.2f}, {hi:+.2f}]", va="center", ha="left", fontsize=7.2, fontweight="bold", color=col)
    ax_c.set_yticks(np.arange(len(keep_c)))
    ax_c.set_yticklabels([x[1] for x in keep_c], fontsize=7.6, fontweight="bold")
    ax_c.invert_yaxis()
    ax_c.set_xlim(-0.42, 1.38)
    ax_c.set_xlabel("Pearson r(ALAS1, Local Heme6) +/- Fisher-z 95% CI")
    ax_c.set_title("C. Between-Cohort ALAS1-Heme6 (0 Same-Donor 2D/3D Pairs)", loc="left")

    fig.suptitle(
        "Fig 3. Reconciled DepMap 24Q4 & Wellcome Sanger 3D Organoid Audit (Worked Example)",
        fontsize=12.0,
        fontweight="bold",
        y=0.99,
    )
    save_fig_set(fig, "Fig3_worked_example_audit_and_conservation")


def plot_s2_c4_reconciled() -> None:
    """Regenerate S2 Fig with reconciled counts (240, 41) AND Authentic Sanger 3D Organoids (N=155)."""
    rep = pd.read_csv(RES / "confirmatory_functional_replication.csv")
    c4_pro = pd.read_csv(RES / "audit_c4" / "unused_cohorts_prospective_results.csv")
    auth3d = pd.read_csv(RES / "go_nogo_audit" / "authentic_organoid_pipeline_resolution.csv")
    rnai_s = pd.read_csv(RES / "go_nogo_audit" / "rnai_106_vs_96_and_n105_sensitivity.csv")
    oos_df = pd.read_csv(RES / "audit_c4" / "incremental_predictive_value_oos.csv")
    lin_df = pd.read_csv(RES / "audit_c4" / "lineage_slopes_and_lolo.csv")

    fig = plt.figure(figsize=(17.2, 10.6))
    gs = fig.add_gridspec(2, 2, width_ratios=[1.32, 1.0], height_ratios=[1.0, 1.0], hspace=0.40, wspace=0.46)

    # Panel A: Reconciled Cohort-Level Effect Sizes including Sanger 3D N=155
    ax = fig.add_subplot(gs[:, 0])
    r_exp = rep[(rep["Cohort"] == "Exploratory_Broad2D") & (rep["Predictor_X"] == "HMGCS1_Expr") & (rep["Target_Y"] == "FDPS")].iloc[0]
    r_hol = rep[(rep["Cohort"] == "Holdout_Broad2D") & (rep["Predictor_X"] == "HMGCS1_Expr") & (rep["Target_Y"] == "FDPS")].iloc[0]
    r_s240 = rep[(rep["Cohort"] == "Confirm_Sanger_StrictDisjoint") & (rep["Predictor_X"] == "HMGCS1_Expr") & (rep["Target_Y"] == "FDPS")].iloc[0]
    r_m41 = rep[(rep["Cohort"] == "Confirm_MixedUnknown_2DS_Disjoint") & (rep["Predictor_X"] == "HMGCS1_Expr") & (rep["Target_Y"] == "FDPS")].iloc[0]
    u_cmp_m = c4_pro[(c4_pro["Cohort"] == "Unused_Sanger_CMP_CRISPR") & (c4_pro["Model"] == "Marginal_HMGCS1")].iloc[0]
    u_cmp_c = c4_pro[(c4_pro["Cohort"] == "Unused_Sanger_CMP_CRISPR") & (c4_pro["Model"] == "Conditional_HMGCS1_given_MVA20")].iloc[0]
    u_d2_m = rnai_s[(rnai_s["Subset"] == "Primary_N96_With_FDPS_CN") & (rnai_s["Model"] == "Marginal_HMGCS1")].iloc[0]
    u_d2_c = rnai_s[(rnai_s["Subset"] == "Primary_N96_With_FDPS_CN") & (rnai_s["Model"] == "Conditional_HMGCS1_given_MVA20")].iloc[0]
    s3d_m = auth3d[auth3d["Axis"] == "C4_Mevalonate_Marg"].iloc[0]
    s3d_c = auth3d[auth3d["Axis"] == "C4_Mevalonate_Cond_MVA20"].iloc[0]

    entries = [
        ("Exploratory Broad 2D (N=567)", "retro", r_exp["M2_beta"], r_exp["M2_ci_low"], r_exp["M2_ci_high"], r_exp["M2_p"], -0.069888, -0.121950, -0.017826, 0.00861),
        ("Holdout Broad 2D (N=238)", "retro", r_hol["M2_beta"], r_hol["M2_ci_low"], r_hol["M2_ci_high"], r_hol["M2_p"], -0.120726, -0.211651, -0.029802, 0.00950),
        ("Sanger Strict Disjoint 2D (N=240)", "retro", r_s240["M2_beta"], r_s240["M2_ci_low"], r_s240["M2_ci_high"], r_s240["M2_p"], -0.067087, -0.135690, 0.001516, 0.0552),
        ("Reclassified 2DS Disjoint (N=41)", "retro", r_m41["M2_beta"], r_m41["M2_ci_low"], r_m41["M2_ci_high"], r_m41["M2_p"], None, None, None, None),
        ("Sanger CMP Unused 2D (N=59)", "lock", u_cmp_m["beta"], u_cmp_m["ci_low"], u_cmp_m["ci_high"], u_cmp_m["p"], u_cmp_c["beta"], u_cmp_c["ci_low"], u_cmp_c["ci_high"], u_cmp_c["p"]),
        ("DEMETER2 RNAi Unused (N=96/106)", "lock", u_d2_m["beta"], u_d2_m["ci_low"], u_d2_m["ci_high"], u_d2_m["p"], u_d2_c["beta"], u_d2_c["ci_low"], u_d2_c["ci_high"], u_d2_c["p"]),
        ("Authentic Sanger 3D Organoids (N=155)", "org", s3d_m["beta_std"], s3d_m["ci95_low_std"], s3d_m["ci95_high_std"], s3d_m["p_std"], s3d_c["beta_std"], s3d_c["ci95_low_std"], s3d_c["ci95_high_std"], s3d_c["p_std"]),
    ]

    ax.axhspan(-0.4, 3.6, color="#F6F9FC", zorder=0)
    ax.axhspan(3.6, 5.7, color="#FFF9F3", zorder=0)
    ax.axhspan(5.7, 7.1, color="#F6FAF7", zorder=0)
    ax.axhline(3.6, color=OI["vermillion"], ls="--", lw=0.9)
    ax.axhline(5.7, color=OI["green"], ls="--", lw=0.9)
    ax.axvline(0.0, color="#222222", lw=0.9)

    yticks, ylabels = [], []
    y_pos = 0.0
    for lbl, kind, mb, ml, mh, mp, cb, cl, ch, cp in entries:
        col_m = OI["blue"] if kind == "retro" else (OI["vermillion"] if kind == "lock" else OI["green"])
        col_c = OI["sky"] if kind == "retro" else (OI["orange"] if kind == "lock" else OI["purple"])
        ax.errorbar(mb, y_pos, xerr=[[mb - ml], [mh - mb]], fmt="o", color=col_m, ecolor=col_m, elinewidth=1.45, capsize=3.0, markersize=5.8,
                    label="Marginal HMGCS1" if y_pos == 0 else None)
        ax.text(0.16, y_pos, f"Marg: {mb:+.3f} (p={mp:.2g})", va="center", ha="left", fontsize=7.3, fontweight="bold", color=col_m)
        if cb is not None:
            ax.errorbar(cb, y_pos + 0.30, xerr=[[cb - cl], [ch - cb]], fmt="s", color=col_c, ecolor=col_c, elinewidth=1.45, capsize=3.0, markersize=5.2,
                        label="Conditional | MVA20" if y_pos == 0 else None)
            ax.text(0.16, y_pos + 0.30, f"|MVA20: {cb:+.3f} (p={cp:.2g})", va="center", ha="left", fontsize=7.3, fontweight="bold", color=col_c)
        yticks.append(y_pos + 0.15)
        ylabels.append(lbl)
        y_pos += 1.05

    ax.set_yticks(yticks)
    ax.set_yticklabels(ylabels, fontsize=7.9, fontweight="bold")
    ax.invert_yaxis()
    ax.set_xlim(-0.56, 0.49)
    ax.set_xlabel("FDPS Sensitivity Shift per SD HMGCS1 (95% Student-t CI)")
    ax.set_title("A. C4 Reconciled Cohort Effect Sizes Including Sanger 3D (N=155)", loc="left")
    ax.legend(loc="upper center", bbox_to_anchor=(0.48, -0.09), ncol=2, fontsize=7.8, frameon=True)

    # Panel B: OOS Delta-RMSE
    ax_b = fig.add_subplot(gs[0, 1])
    labels_b = [
        ("Holdout 2D (N=238)", "Holdout_Broad2D"),
        ("Sanger 2D Ref (N=244)", "Confirm_Sanger_Disjoint"),
        ("Pooled OOS (N=528)", "Pooled_OOS_Holdout_Sanger_Mix46"),
    ]
    yb = np.arange(len(labels_b))
    comps = [
        ("M1_Base_plus_HMGCS1", "M0_Base_NoTarget", "+HMGCS1 vs Base", OI["blue"]),
        ("M2_Base_plus_MVA20", "M0_Base_NoTarget", "+MVA20 vs Base", OI["grey"]),
        ("M3_Base_plus_MVA20_and_HMGCS1", "M2_Base_plus_MVA20", "+HMGCS1 | MVA20", OI["green"]),
    ]
    for k_i, (mn, mr, cl, col) in enumerate(comps):
        vals, elo, ehi = [], [], []
        for _, ck in labels_b:
            r = oos_df[(oos_df["Cohort"] == ck) & (oos_df["Model_New"] == mn) & (oos_df["Model_Ref"] == mr)].iloc[0]
            vals.append(r["Delta_RMSE"])
            elo.append(r["Delta_RMSE"] - r["Delta_RMSE_CI95_low"])
            ehi.append(r["Delta_RMSE_CI95_high"] - r["Delta_RMSE"])
        ax_b.errorbar(vals, yb + (k_i - 1) * 0.24, xerr=[elo, ehi], fmt="o", color=col, ecolor=col, capsize=2.8, elinewidth=1.4, label=cl)
    ax_b.axvline(0.0, color="#222222", lw=0.9, ls="--")
    ax_b.set_yticks(yb)
    ax_b.set_yticklabels([x[0] for x in labels_b], fontsize=7.9, fontweight="bold")
    ax_b.invert_yaxis()
    ax_b.set_xlabel("Out-of-Sample Delta-RMSE (95% Boot CI)")
    ax_b.set_title("B. Incremental OOS Error Beyond Base & MVA20", loc="left")
    ax_b.legend(loc="upper center", bbox_to_anchor=(0.5, -0.22), ncol=3, fontsize=7.1, frameon=True)

    # Panel C: Per-Lineage Conditional Slopes (top 14 by N for legibility)
    ax_c = fig.add_subplot(gs[1, 1])
    per_lin = lin_df[lin_df["Analysis"] == "Per_Lineage"].sort_values("Cond_MVA20_beta").copy()
    yl = np.arange(len(per_lin))
    ax_c.errorbar(
        per_lin["Cond_MVA20_beta"], yl,
        xerr=[per_lin["Cond_MVA20_beta"] - per_lin["Cond_MVA20_CI_lo"], per_lin["Cond_MVA20_CI_hi"] - per_lin["Cond_MVA20_beta"]],
        fmt="o", color=OI["blue"], ecolor=OI["blue"], elinewidth=1.05, capsize=2.0, markersize=3.8,
    )
    ax_c.axvline(0.0, color="#222222", lw=0.9, ls="--")
    ax_c.set_yticks(yl)
    ax_c.set_yticklabels([f"{r['Lineage']} (n={int(r['N'])})" for _, r in per_lin.iterrows()], fontsize=6.4)
    ax_c.invert_yaxis()
    ax_c.set_xlabel("Conditional Slope HMGCS1 | MVA20 (95% CI)")
    ax_c.set_title("C. Lineage Consistency (RE mu=-0.082, p=5.4e-5, I2=0%)", loc="left")

    fig.suptitle(
        "S2 Fig. Reconciled C4 (HMGCS1 -> FDPS) Multi-Cohort & Authentic Sanger 3D Organoid Audit",
        fontsize=11.8,
        fontweight="bold",
        y=0.99,
    )
    save_fig_set(fig, "audit_c4_cohort_effect_sizes")


def main() -> None:
    claims = pd.read_csv(OUT / "headline_claims_master_v1.csv").set_index("Claim_ID")
    corr_df = pd.read_csv(OUT / "alas1_heme6_cohort_comparison.csv")
    c2_df = pd.read_csv(RES / "go_nogo_audit" / "c2_hla_vs_tubb_identifiability.csv")
    routing = pd.read_csv(OUT / "multicohort_column_routing_matrix.csv")
    bench = pd.read_csv(OUT / "multicohort_benchmark_comparison.csv")
    contrasts = pd.read_csv(OUT / "multicohort_gene_contrasts_b1_b2_b3.csv")
    import json
    mc_sum = json.loads((OUT / "multicohort_benchmark_summary.json").read_text(encoding="utf-8"))

    plot_fig1_multicohort_benchmark(routing, bench)
    plot_fig2_biological_consequences(contrasts, mc_sum)
    plot_fig3_worked_example(claims, corr_df, c2_df)
    plot_s2_c4_reconciled()
    print("[OK] Generated Fig 1, Fig 2, Fig 3, and reconciled S2 Fig (PNG + PDF, 300 DPI).")


if __name__ == "__main__":
    main()
