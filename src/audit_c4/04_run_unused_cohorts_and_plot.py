"""Independent Computational Review — Step 4:
Execute Pre-Frozen Unused-Cohort Validation (Unused_Sanger_CMP_CRISPR N=59 &
Unused_DEMETER2_RNAi N=106) and Generate Publication-Grade Cohort Effect-Size Plot.

Strictly verifies frozen_unused_cohort_protocol.sha256 BEFORE opening any unused outcomes,
records all exclusions & data_source provenance, evaluates the frozen decision rubric,
and plots cohort effect sizes (Marginal vs Conditional | MVA20), OOS Delta-RMSE, and lineage slopes.
"""

from __future__ import annotations

import hashlib
import io
import json
import shutil
import sys
import time
import zipfile
import zlib
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import requests
from scipy import stats

ROOT = Path(__file__).resolve().parents[2]
RAW = ROOT / "data" / "raw"
PROC = ROOT / "data" / "processed"
EXT = ROOT / "data" / "external"
RES = ROOT / "results"
OUT = RES / "audit_c4"
FIG = ROOT / "figures"
_art_env = os.environ.get("OGC_ARTIFACT_DIR", "").strip()
ART = Path(_art_env) if _art_env else None
EXT.mkdir(parents=True, exist_ok=True)
FIG.mkdir(parents=True, exist_ok=True)

sys.path.insert(0, str(ROOT / "src"))
from stats_utils import build_design_matrix, fit_huber_irls, fit_ols_hc3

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
    "font.size": 9,
    "axes.titlesize": 10.5,
    "axes.titleweight": "bold",
    "axes.labelsize": 9.5,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "savefig.dpi": 300,
})


def clean_cols(df: pd.DataFrame) -> pd.DataFrame:
    out = df.copy()
    out.columns = [str(c).split(" (")[0].strip() for c in out.columns]
    return out.loc[:, ~out.columns.duplicated(keep="first")]


def verify_frozen_protocol() -> dict:
    proto_path = OUT / "frozen_unused_cohort_protocol.json"
    sha_path = OUT / "frozen_unused_cohort_protocol.sha256"
    raw_bytes = proto_path.read_bytes()
    actual_sha = hashlib.sha256(raw_bytes).hexdigest()
    recorded_sha = sha_path.read_text(encoding="utf-8").splitlines()[0].split()[0].strip()
    assert actual_sha == recorded_sha, f"Frozen protocol checksum mismatch! {actual_sha} != {recorded_sha}"
    return json.loads(raw_bytes.decode("utf-8"))


def stream_cmp_unused59(sanger_mids: list[str], target_genes: set[str]) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Fetch CMP RNA-seq via fast filtered JSON:API and CNV summary keeping ONLY unused59 + 22 MVA genes."""
    rna_cache = EXT / "cmp_unused59_mevalonate_rnaseq.csv"
    cnv_cache = EXT / "cmp_unused59_fdps_cnv.csv"
    sid_set = set(sanger_mids)

    if not (rna_cache.exists() and rna_cache.stat().st_size > 500):
        print(f"[CMP JSON:API] Resolving {len(target_genes)} MVA genes & querying {len(sanger_mids)} unused Sanger models...")
        t0 = time.time()
        gene_map: dict[str, str] = {}
        r_g = requests.get(
            f"https://api.cellmodelpassports.sanger.ac.uk/genes?filter[symbol]={','.join(sorted(target_genes))}&page[size]=100",
            timeout=30,
        ).json()
        for item in r_g.get("data", []):
            sym = item["attributes"]["symbol"]
            if sym in target_genes and sym not in gene_map:
                gene_map[sym] = item["id"]
        assert len(gene_map) >= 20, f"Only resolved {len(gene_map)} genes: {gene_map}"
        inv_gene = {v: k for k, v in gene_map.items()}

        rows = []
        # Query in chunks of genes against the 59 model IDs
        sid_param = ",".join(sanger_mids)
        for sym, gid in sorted(gene_map.items()):
            url = f"https://api.cellmodelpassports.sanger.ac.uk/datasets/rnaseq?filter[gene_id]={gid}&filter[model_id]={sid_param}&page[size]=500"
            while url:
                res = requests.get(url, timeout=30).json()
                for item in res.get("data", []):
                    a = item["attributes"]
                    rows.append({
                        "model_id": a.get("model_id"),
                        "gene_id": a.get("gene_id"),
                        "gene_symbol": inv_gene.get(a.get("gene_id"), sym),
                        "dataset_id": a.get("dataset_id"),
                        "read_count": a.get("read_count"),
                        "rsem_fpkm": a.get("fpkm"),
                        "rsem_tpm": a.get("tpm"),
                        "htseq_fpkm": a.get("fpkm_htseq"),
                        "tpm_htseq": a.get("tpm_htseq"),
                        "data_source": a.get("data_source"),
                        "duplicate": "f",
                    })
                nxt = res.get("links", {}).get("next")
                url = nxt if nxt and len(res.get("data", [])) > 0 else None
        rna_df = pd.DataFrame(rows)
        rna_df.to_csv(rna_cache, index=False)
        print(f"  Fetched {len(rna_df)} rows across {rna_df['model_id'].nunique()} models in {time.time()-t0:.1f}s.")
    else:
        rna_df = pd.read_csv(rna_cache)

    if not (cnv_cache.exists() and cnv_cache.stat().st_size > 100):
        url_c = "https://cog.sanger.ac.uk/cmp/download/cnv_summary_20260804.zip"
        print(f"[FETCHING CMP CNV] {url_c}...")
        rc = requests.get(url_c, timeout=180)
        rc.raise_for_status()
        zf = zipfile.ZipFile(io.BytesIO(rc.content))
        cnv_rows = []
        with zf.open(zf.namelist()[0]) as fh:
            hdr_c = fh.readline().decode("utf-8", errors="replace").strip().split(",")
            im, isym = hdr_c.index("model_id"), hdr_c.index("symbol")
            for raw_ln in fh:
                parts = raw_ln.decode("utf-8", errors="replace").strip().split(",")
                if len(parts) >= len(hdr_c) and parts[im] in sid_set and parts[isym] == "FDPS":
                    cnv_rows.append(parts[:len(hdr_c)])
        cnv_df = pd.DataFrame(cnv_rows, columns=hdr_c)
        cnv_df.to_csv(cnv_cache, index=False)
        print(f"  Matched {len(cnv_df)} FDPS CNV rows across {cnv_df['model_id'].nunique()} models.")
    else:
        cnv_df = pd.read_csv(cnv_cache)

    return rna_df, cnv_df


def fetch_demeter2_fdps(ccle_ids: list[str]) -> pd.Series:
    """Download D2_combined_gene_dep_scores.csv (160 MB), extract ONLY the FDPS row, cache cleanly."""
    d2_cache = EXT / "demeter2_unused106_fdps.csv"
    if d2_cache.exists() and d2_cache.stat().st_size > 100:
        df = pd.read_csv(d2_cache)
        return df.set_index("CCLE_ID")["FDPS_D2"].astype(float)

    url = "https://ndownloader.figshare.com/files/13515395"
    print(f"[STREAMING DEMETER2 RNAi] {url} (extracting FDPS row)...")
    t0 = time.time()
    with requests.get(url, stream=True, timeout=(20, 300)) as r:
        r.raise_for_status()
        lines_iter = r.iter_lines(decode_unicode=True)
        hdr = next(lines_iter).split(",")
        fdps_vals = None
        for ln in lines_iter:
            if ln.startswith("FDPS ") or ln.startswith('"FDPS ') or ln.startswith("FDPS,"):
                fdps_vals = ln.split(",")
                break
    assert fdps_vals is not None, "FDPS row not found in D2_combined_gene_dep_scores.csv"
    # hdr[0] is blank index column, hdr[1:] are CCLE_IDs
    cols = [c.strip('"') for c in hdr[1:]]
    vals = [np.nan if v.strip('"') in ("", "NA", "NaN") else float(v.strip('"')) for v in fdps_vals[1:]]
    ser = pd.Series(vals, index=cols, name="FDPS_D2")
    sub = ser.loc[ser.index.intersection(ccle_ids)].dropna().reset_index()
    sub.columns = ["CCLE_ID", "FDPS_D2"]
    sub.to_csv(d2_cache, index=False)
    print(f"  Extracted DEMETER2 FDPS in {time.time()-t0:.1f}s -> {len(sub)} / {len(ccle_ids)} models matched.")
    return sub.set_index("CCLE_ID")["FDPS_D2"].astype(float)


def eval_regression(df: pd.DataFrame, cov_cols: list[str], y_col: str = "Y", min_lin: int = 5) -> dict:
    covs_use = [c for c in cov_cols if c in df.columns and df[c].std() > 1e-8]
    X, _, idx = build_design_matrix(df, "HMGCS1_z", covs_use, lineage_col="OncotreeLineage", min_lineage_n=min_lin)
    y = df.loc[idx, y_col].to_numpy(dtype=float)
    m = fit_ols_hc3(y, X, target_col_idx=1)
    mh = fit_huber_irls(y, X, target_col_idx=1)
    t_crit = float(stats.t.ppf(0.975, df=m["df_resid"]))
    return {
        "N": m["n"],
        "df": m["df_resid"],
        "beta": m["beta"],
        "se": m["se_hc3"],
        "ci_low": m["beta"] - t_crit * m["se_hc3"],
        "ci_high": m["beta"] + t_crit * m["se_hc3"],
        "p": m["p_hc3"],
        "huber_beta": mh["beta_huber"],
        "huber_p": mh["p_huber"],
    }


def make_audit_figure(all_effects_df: pd.DataFrame) -> None:
    oos_df = pd.read_csv(OUT / "incremental_predictive_value_oos.csv")
    lin_df = pd.read_csv(OUT / "lineage_slopes_and_lolo.csv")

    fig = plt.figure(figsize=(15.5, 10.6))
    gs = fig.add_gridspec(2, 2, width_ratios=[1.22, 1.0], height_ratios=[1.05, 1.0], hspace=0.38, wspace=0.40)

    # Panel A: Marginal HMGCS1 vs Conditional HMGCS1 | MVA20 across ALL cohorts (Retrospective + Prospective Unused)
    ax = fig.add_subplot(gs[:, 0])
    plot_order = [
        ("Exploratory_Broad2D", "Exploratory Broad 2D\n(Avana, N=567)", "retro"),
        ("Holdout_Broad2D", "Holdout Broad 2D\n(Avana, N=238)", "retro"),
        ("Confirm_Sanger_Disjoint", "Sanger Disjoint [Broad RNA]\n(KY KO, N=244)", "retro"),
        ("Deduplicated_Mixed2D_46", "Deduplicated Mixed/Unk 2D\n(Excl. 11 Sanger; not 3D, N=46)", "retro"),
        ("Unused_Sanger_CMP_CRISPR", "PROSPECTIVE UNUSED: Sanger CMP\n(Indep. Sanger RNA + KY KO)", "prosp"),
        ("Unused_DEMETER2_RNAi", "PROSPECTIVE UNUSED: DEMETER2\n(shRNA Knockdown)", "prosp"),
    ]

    yticks, ylabels = [], []
    y_pos = 0.0
    for ckey, clbl, kind in plot_order:
        sub_m = all_effects_df[(all_effects_df["Cohort"] == ckey) & (all_effects_df["Model"] == "Marginal_HMGCS1")]
        sub_c = all_effects_df[(all_effects_df["Cohort"] == ckey) & (all_effects_df["Model"] == "Conditional_HMGCS1_given_MVA20")]
        if len(sub_m):
            rm = sub_m.iloc[0]
            col_m = OI["vermillion"] if kind == "prosp" else OI["blue"]
            ax.errorbar(rm["beta"], y_pos, xerr=[[rm["beta"] - rm["ci_low"]], [rm["ci_high"] - rm["beta"]]],
                        fmt="o", color=col_m, ecolor=col_m, elinewidth=1.6, capsize=3.5, markersize=6.2,
                        label="Marginal HMGCS1 (per SD)" if y_pos == 0 else None)
            ax.text(0.118, y_pos, f"N={int(rm['N'])}: {rm['beta']:+.3f} (p={rm['p']:.1e})",
                    va="center", ha="left", fontsize=7.6, color=col_m, fontweight="bold")
        if len(sub_c):
            rc = sub_c.iloc[0]
            col_c = OI["orange"] if kind == "prosp" else OI["green"]
            ax.errorbar(rc["beta"], y_pos + 0.30, xerr=[[rc["beta"] - rc["ci_low"]], [rc["ci_high"] - rc["beta"]]],
                        fmt="s", color=col_c, ecolor=col_c, elinewidth=1.6, capsize=3.5, markersize=5.6,
                        label="Conditional HMGCS1 | MVA_Full20" if y_pos == 0 else None)
            ax.text(0.118, y_pos + 0.30, f"|MVA20: {rc['beta']:+.3f} (p={rc['p']:.2g})",
                    va="center", ha="left", fontsize=7.6, color=col_c)
        if kind == "prosp" and ckey == "Unused_Sanger_CMP_CRISPR":
            ax.axhline(y_pos - 0.38, color=OI["vermillion"], linestyle="--", lw=1.0)
            ax.text(-0.46, y_pos - 0.42, "FROZEN PROSPECTIVE TEST BELOW (PROTOCOL SHA-256 LOCKED PRIOR TO UNBLINDING)",
                    fontsize=7.3, fontweight="bold", color=OI["vermillion"], va="bottom")
        yticks.append(y_pos + 0.15)
        ylabels.append(clbl)
        y_pos += 1.05

    ax.axvline(0.0, color="#222222", lw=0.9)
    ax.axvline(-0.05, color=OI["grey"], linestyle=":", lw=0.9)
    ax.set_yticks(yticks)
    ax.set_yticklabels(ylabels, fontsize=8.2, fontweight="bold")
    ax.invert_yaxis()
    ax.set_xlim(-0.48, 0.39)
    ax.set_xlabel("FDPS Sensitivity Change per SD HMGCS1 (Negative = More Sensitive; 95% Student-t CI)")
    ax.set_title("A. Cohort-Level Effect Sizes: Marginal vs Conditional on 20-Gene MVA Score")
    ax.legend(loc="lower left", fontsize=7.8, frameon=True)

    # Panel B: Out-of-Sample Delta-RMSE (Exploratory-Trained -> Holdout, Sanger, Pooled)
    ax = fig.add_subplot(gs[0, 1])
    sub_oos = oos_df[
        (oos_df["Cohort"].isin(["Holdout_Broad2D", "Confirm_Sanger_Disjoint", "Pooled_OOS_Holdout_Sanger_Mix46"]))
        & (oos_df["Model_New"].isin(["M1_Base_plus_HMGCS1", "M2_Base_plus_MVA20", "M3_Base_plus_MVA20_and_HMGCS1"]))
    ].copy()
    labels_b = [
        ("Holdout (N=238)", "Holdout_Broad2D"),
        ("Sanger KY (N=244)", "Confirm_Sanger_Disjoint"),
        ("Pooled OOS (N=528)", "Pooled_OOS_Holdout_Sanger_Mix46"),
    ]
    yb = np.arange(len(labels_b))
    h = 0.25
    comps = [
        ("M1_Base_plus_HMGCS1", "M0_Base_NoTarget", "+HMGCS1 vs Base", OI["blue"]),
        ("M2_Base_plus_MVA20", "M0_Base_NoTarget", "+MVA20 vs Base", OI["grey"]),
        ("M3_Base_plus_MVA20_and_HMGCS1", "M2_Base_plus_MVA20", "+HMGCS1 beyond MVA20", OI["green"]),
    ]
    for k_i, (mn, mr, cl, col) in enumerate(comps):
        vals, err_lo, err_hi = [], [], []
        for _, ck in labels_b:
            r = sub_oos[(sub_oos["Cohort"] == ck) & (sub_oos["Model_New"] == mn) & (sub_oos["Model_Ref"] == mr)].iloc[0]
            vals.append(r["Delta_RMSE"])
            err_lo.append(r["Delta_RMSE"] - r["Delta_RMSE_CI95_low"])
            err_hi.append(r["Delta_RMSE_CI95_high"] - r["Delta_RMSE"])
        yy = yb + (k_i - 1) * h
        ax.errorbar(vals, yy, xerr=[err_lo, err_hi], fmt="o", color=col, ecolor=col, capsize=3, elinewidth=1.4, label=cl)
    ax.axvline(0.0, color="#222222", lw=0.9, linestyle="--")
    ax.set_yticks(yb)
    ax.set_yticklabels([x[0] for x in labels_b], fontsize=8.3, fontweight="bold")
    ax.invert_yaxis()
    ax.set_ylim(len(labels_b) - 0.1, -0.55)
    ax.set_xlabel("Out-of-Sample Delta-RMSE (Negative = Lower Error, 95% Boot CI)")
    ax.set_title("B. Incremental OOS Prediction Error Beyond Culture & MVA20")
    ax.legend(loc="lower right", fontsize=7.4, frameon=True)

    # Panel C: Per-Lineage Conditional Slopes (HMGCS1 | MVA20) + LOLO
    ax = fig.add_subplot(gs[1, 1])
    per_lin = lin_df[lin_df["Analysis"] == "Per_Lineage"].sort_values("Cond_MVA20_beta").copy()
    yl = np.arange(len(per_lin))
    ax.errorbar(per_lin["Cond_MVA20_beta"], yl,
                xerr=[per_lin["Cond_MVA20_beta"] - per_lin["Cond_MVA20_CI_lo"], per_lin["Cond_MVA20_CI_hi"] - per_lin["Cond_MVA20_beta"]],
                fmt="o", color=OI["blue"], ecolor=OI["blue"], elinewidth=1.1, capsize=2.2, markersize=4.0)
    ax.axvline(0.0, color="#222222", lw=0.9, linestyle="--")
    ax.set_yticks(yl)
    ax.set_yticklabels([f"{r['Lineage']} (n={int(r['N'])})" for _, r in per_lin.iterrows()], fontsize=6.6)
    ax.invert_yaxis()
    ax.set_xlabel("Conditional Slope HMGCS1 | MVA20 (95% Student-t CI)")
    ax.set_title("C. Lineage Consistency (RE mu=-0.082, p=5.4e-5, I2=0.0%)")

    fig.suptitle("Independent Computational Review of C4: HMGCS1 Expression vs. FDPS Knockout Sensitivity",
                 fontsize=12.2, fontweight="bold", y=0.995)
    for ext in (".png", ".pdf"):
        fp = FIG / f"audit_c4_cohort_effect_sizes{ext}"
        fig.savefig(fp, dpi=300, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    if ART is not None and ART.exists():
        shutil.copy2(FIG / "audit_c4_cohort_effect_sizes.png", ART / "audit_c4_cohort_effect_sizes.png")
    print("Saved figures/audit_c4_cohort_effect_sizes.png/.pdf and copied PNG to artifact directory.")


def main() -> None:
    proto = verify_frozen_protocol()
    mva20 = proto["exposure_and_pathway_definitions"]["pathway_signature_excl_HMGCS1_FDPS"]
    target_genes = {"HMGCS1", "FDPS"} | set(mva20)

    model_df = pd.read_csv(RAW / "Model.csv", low_memory=False)
    sanger_all = clean_cols(pd.read_parquet(PROC / "sanger_crispr_effect.parquet"))
    expr_broad = clean_cols(pd.read_parquet(PROC / "depmap_expr_tpm_logp1.parquet"))
    cn_broad = clean_cols(pd.read_parquet(PROC / "depmap_cn_gene.parquet"))
    sanger_gr = pd.read_csv(RAW / "sanger_growth_rate.csv")
    sanger_gr = sanger_gr.rename(columns={sanger_gr.columns[0]: "ModelID", "ky": "Sanger_GrowthRate"})

    # 1. Run Primary Unused Sanger CMP CRISPR Cohort (N=59 eligible)
    c1 = proto["cohorts"]["Primary_Unused_Sanger_CMP_CRISPR"]
    rna_cmp, cnv_cmp = stream_cmp_unused59(c1["sanger_model_ids"], target_genes)

    print("\n[EVALUATING PRIMARY UNUSED SANGER CMP COHORT]")
    print("CMP RNA-seq data_source counts:", rna_cmp["data_source"].value_counts(dropna=False).to_dict())
    # Coerce numeric TPM/FPKM columns
    for c in ["rsem_tpm", "htseq_fpkm", "rsem_fpkm"]:
        rna_cmp[c] = pd.to_numeric(rna_cmp[c], errors="coerce")
    # Prefer Sanger over Broad if both exist; prefer non-duplicate & log2(rsem_tpm + 1), fallback to log2(htseq_fpkm + 1)
    rna_cmp["src_prio"] = rna_cmp["data_source"].map({"Sanger": 0, "Broad": 2}).fillna(1)
    rna_cmp["dup_prio"] = (rna_cmp["duplicate"].astype(str) != "f").astype(int)
    rna_cmp["expr_val"] = np.log2(rna_cmp["rsem_tpm"].fillna(rna_cmp["htseq_fpkm"]).clip(lower=0.0) + 1.0)
    rna_cmp["expr_type"] = np.where(rna_cmp["rsem_tpm"].notna(), "rsem_tpm", np.where(rna_cmp["htseq_fpkm"].notna(), "htseq_fpkm", "missing"))
    print("CMP expression metric & source for unused models:")
    print(rna_cmp.groupby(["data_source", "expr_type"]).size().to_string())

    rna_clean = rna_cmp.dropna(subset=["expr_val"]).sort_values(["dup_prio", "src_prio"]).drop_duplicates(subset=["model_id", "gene_symbol"])
    piv_cmp = rna_clean.pivot(index="model_id", columns="gene_symbol", values="expr_val")
    cnv_cmp["total_copy_number"] = pd.to_numeric(cnv_cmp["total_copy_number"], errors="coerce")
    cnv_clean = cnv_cmp.dropna(subset=["total_copy_number"]).drop_duplicates(subset=["model_id"]).set_index("model_id")["total_copy_number"]

    # Map back to ModelID
    sid_to_mid = dict(zip(c1["sanger_model_ids"], c1["model_ids"]))
    piv_cmp.index = [sid_to_mid.get(s, s) for s in piv_cmp.index]
    cnv_mid = pd.Series(cnv_clean.values, index=[sid_to_mid.get(s, s) for s in cnv_clean.index], name="FDPS_CN")

    u_sg = model_df[model_df["ModelID"].isin(set(c1["model_ids"]))].copy()
    u_sg = u_sg.merge(sanger_gr[["ModelID", "Sanger_GrowthRate"]], on="ModelID", how="left")
    u_sg["Y"] = u_sg["ModelID"].map(sanger_all["FDPS"])
    u_sg["HMGCS1"] = u_sg["ModelID"].map(piv_cmp["HMGCS1"]) if "HMGCS1" in piv_cmp.columns else np.nan
    u_sg["FDPS_Expr"] = u_sg["ModelID"].map(piv_cmp["FDPS"]) if "FDPS" in piv_cmp.columns else np.nan
    u_sg["FDPS_CN"] = u_sg["ModelID"].map(cnv_mid)

    # Also test purely Sanger-sequenced RNA subset (excluding any CMP rows flagged data_source=='Broad')
    sanger_only_mids = set(
        rna_clean.loc[rna_clean["data_source"] == "Sanger", "model_id"].map(sid_to_mid)
    )
    mva_present = [g for g in mva20 if g in piv_cmp.columns]
    # Standardize each MVA gene within this independent RNA-seq cohort so no batch leak occurs
    mva_z_mat = (piv_cmp[mva_present] - piv_cmp[mva_present].mean()) / piv_cmp[mva_present].std(ddof=1)
    u_sg["MVA20_raw"] = u_sg["ModelID"].map(mva_z_mat.mean(axis=1))
    u_sg["GR"] = u_sg["Sanger_GrowthRate"].fillna(u_sg["Sanger_GrowthRate"].median())
    u_sg_all = u_sg.dropna(subset=["Y", "HMGCS1", "FDPS_Expr", "MVA20_raw"]).copy()
    u_sg_all["FDPS_CN"] = u_sg_all["FDPS_CN"].fillna(u_sg_all["FDPS_CN"].median())
    u_sg_all["HMGCS1_z"] = (u_sg_all["HMGCS1"] - u_sg_all["HMGCS1"].mean()) / u_sg_all["HMGCS1"].std(ddof=1)
    u_sg_all["MVA20_z"] = (u_sg_all["MVA20_raw"] - u_sg_all["MVA20_raw"].mean()) / u_sg_all["MVA20_raw"].std(ddof=1)

    res_sg_marg = eval_regression(u_sg_all, ["GR", "FDPS_Expr", "FDPS_CN"], min_lin=5)
    res_sg_cond = eval_regression(u_sg_all, ["MVA20_z", "GR", "FDPS_Expr", "FDPS_CN"], min_lin=5)

    # Strictly Sanger-RNA-source subset check
    u_sg_strict = u_sg_all[u_sg_all["ModelID"].isin(sanger_only_mids)].copy()
    res_sg_strict_m = eval_regression(u_sg_strict, ["GR", "FDPS_Expr", "FDPS_CN"], min_lin=5) if len(u_sg_strict) >= 20 else {}
    res_sg_strict_c = eval_regression(u_sg_strict, ["MVA20_z", "GR", "FDPS_Expr", "FDPS_CN"], min_lin=5) if len(u_sg_strict) >= 20 else {}

    # 2. Run Secondary Unused DEMETER2 RNAi Cohort (N=106 eligible)
    c2 = proto["cohorts"]["Secondary_Unused_DEMETER2_RNAi"]
    fdps_d2 = fetch_demeter2_fdps(c2["ccle_ids"])
    u_d2 = model_df[model_df["ModelID"].isin(set(c2["model_ids"]))].copy()
    u_d2["Y"] = u_d2["CCLEName"].map(fdps_d2)
    u_d2["HMGCS1"] = u_d2["ModelID"].map(expr_broad["HMGCS1"])
    u_d2["FDPS_Expr"] = u_d2["ModelID"].map(expr_broad["FDPS"])
    u_d2["FDPS_CN"] = u_d2["ModelID"].map(cn_broad["FDPS"])
    mva_b_mat = (expr_broad[mva20] - expr_broad.loc[u_d2["ModelID"].tolist(), mva20].mean()) / expr_broad.loc[u_d2["ModelID"].tolist(), mva20].std(ddof=1)
    u_d2["MVA20_raw"] = u_d2["ModelID"].map(mva_b_mat.mean(axis=1))
    u_d2_clean = u_d2.dropna(subset=["Y", "HMGCS1", "FDPS_Expr", "FDPS_CN", "MVA20_raw"]).copy()
    u_d2_clean["HMGCS1_z"] = (u_d2_clean["HMGCS1"] - u_d2_clean["HMGCS1"].mean()) / u_d2_clean["HMGCS1"].std(ddof=1)
    u_d2_clean["MVA20_z"] = (u_d2_clean["MVA20_raw"] - u_d2_clean["MVA20_raw"].mean()) / u_d2_clean["MVA20_raw"].std(ddof=1)

    res_d2_marg = eval_regression(u_d2_clean, ["FDPS_Expr", "FDPS_CN"], min_lin=5)
    res_d2_cond = eval_regression(u_d2_clean, ["MVA20_z", "FDPS_Expr", "FDPS_CN"], min_lin=5)

    prosp_rows = [
        {"Cohort": "Unused_Sanger_CMP_CRISPR", "Subset": f"All CMP Matched (excl. {len(c1['model_ids'])-len(u_sg_all)} missing)", "Model": "Marginal_HMGCS1", **res_sg_marg},
        {"Cohort": "Unused_Sanger_CMP_CRISPR", "Subset": f"All CMP Matched (excl. {len(c1['model_ids'])-len(u_sg_all)} missing)", "Model": "Conditional_HMGCS1_given_MVA20", **res_sg_cond},
        {"Cohort": "Unused_Sanger_CMP_SangerRNAOnly", "Subset": "data_source==Sanger only", "Model": "Marginal_HMGCS1", **res_sg_strict_m},
        {"Cohort": "Unused_Sanger_CMP_SangerRNAOnly", "Subset": "data_source==Sanger only", "Model": "Conditional_HMGCS1_given_MVA20", **res_sg_strict_c},
        {"Cohort": "Unused_DEMETER2_RNAi", "Subset": f"Combined shRNA (excl. {len(c2['model_ids'])-len(u_d2_clean)} missing)", "Model": "Marginal_HMGCS1", **res_d2_marg},
        {"Cohort": "Unused_DEMETER2_RNAi", "Subset": f"Combined shRNA (excl. {len(c2['model_ids'])-len(u_d2_clean)} missing)", "Model": "Conditional_HMGCS1_given_MVA20", **res_d2_cond},
    ]
    prosp_df = pd.DataFrame(prosp_rows)
    prosp_df.to_csv(OUT / "unused_cohorts_prospective_results.csv", index=False)

    print("\n=== PROSPECTIVE UNUSED COHORT RESULTS (PER FROZEN PROTOCOL) ===")
    print(prosp_df[["Cohort", "N", "Model", "beta", "ci_low", "ci_high", "p", "huber_beta", "huber_p"]].to_string(index=False))

    # Apply frozen decision rubric objectively!
    marg_pass = (res_sg_marg["beta"] <= -0.050) and (res_sg_marg["p"] < 0.05)
    cond_sg_pass = (res_sg_cond["beta"] <= -0.040) and (res_sg_cond["p"] < 0.05)
    oos_df = pd.read_csv(OUT / "incremental_predictive_value_oos.csv")
    pool_inc = oos_df[(oos_df["Model_New"] == "M3_Base_plus_MVA20_and_HMGCS1") & (oos_df["Cohort"] == "Pooled_OOS_Holdout_Sanger_Mix46")].iloc[0]
    pool_inc_pass = float(pool_inc["Delta_RMSE_CI95_high"]) < 0.0
    d2_pass = (res_d2_cond["beta"] <= -0.040)

    if marg_pass and (cond_sg_pass or (d2_pass and pool_inc_pass)):
        decision = "ADVANCE_TO_INDEPENDENT_CONFIRMATION"
    elif (res_sg_marg["beta"] < 0 and (res_sg_marg["p"] < 0.05 or pool_inc_pass)):
        decision = "RETAIN_AS_EXPLORATORY"
    else:
        decision = "CLOSE_THE_LEAD"

    verdict_meta = {
        "evaluated_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "frozen_protocol_utc": proto["frozen_utc"],
        "marg_pass_Unused_Sanger_CMP": bool(marg_pass),
        "cond_MVA20_pass_Unused_Sanger_CMP": bool(cond_sg_pass),
        "pooled_OOS_Delta_RMSE_M3_minus_M2_pass": bool(pool_inc_pass),
        "demeter2_cond_direction_pass": bool(d2_pass),
        "FINAL_DECISION": decision,
    }
    (OUT / "prospective_verdict_summary.json").write_text(json.dumps(verdict_meta, indent=2), encoding="utf-8")
    print("\n=== FROZEN DECISION RUBRIC OUTCOME ===")
    print(json.dumps(verdict_meta, indent=2))

    # Build combined cohort effect-size table & plot!
    reb = pd.read_csv(OUT / "c4_exact_rebuild_and_attrition.csv")
    jnt = pd.read_csv(OUT / "joint_mva_partial_effects.csv")
    plot_rows = []
    for ck in ["Exploratory_Broad2D", "Holdout_Broad2D", "Confirm_Sanger_Disjoint", "Deduplicated_Mixed2D_NoSanger46"]:
        j_ck = "Deduplicated_Mixed2D_46" if "46" in ck else ck
        r_m = reb[reb["Cohort"] == ck].iloc[0]
        r_c = jnt[(jnt["Cohort"] == j_ck) & (jnt["Model"] == "BaseCulture_HMGCS1_given_MVA20")].iloc[0]
        plot_rows.append({"Cohort": j_ck, "Model": "Marginal_HMGCS1", "N": r_m["N_Analyzed"], "beta": r_m["Beta_CohortSD"], "ci_low": r_m["CI95_t_low_CohortSD"], "ci_high": r_m["CI95_t_high_CohortSD"], "p": r_m["p_CohortSD"]})
        plot_rows.append({"Cohort": j_ck, "Model": "Conditional_HMGCS1_given_MVA20", "N": r_c["N"], "beta": r_c["beta_HMGCS1_ExpSD"], "ci_low": r_c["CI95_low"], "ci_high": r_c["CI95_high"], "p": r_c["p_HMGCS1"]})
    for _, r in prosp_df[prosp_df["Cohort"].isin(["Unused_Sanger_CMP_CRISPR", "Unused_DEMETER2_RNAi"])].iterrows():
        plot_rows.append({"Cohort": r["Cohort"], "Model": r["Model"], "N": r["N"], "beta": r["beta"], "ci_low": r["ci_low"], "ci_high": r["ci_high"], "p": r["p"]})

    make_audit_figure(pd.DataFrame(plot_rows))


if __name__ == "__main__":
    main()
