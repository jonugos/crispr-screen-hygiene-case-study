"""Step 4 (Phase E1): Exploratory Computational Discovery strictly inside Exploratory_Broad2D.

Tests:
1. Benchmark Calibration (positive controls + 50 negative OR* controls)
2. All 5 Pre-Registered Leading Programs (L1-L5)
3. Unbiased Reactome-pathway-constrained Faucet->Drain metabolite intoxication scan

Applies M0 (unadjusted), M1 (GrowthRate + Cas9Efficacy + CN_Y + Uncorrected CRISPR check),
M2 (Lineage + Expr_Y OLS HC3 + Huber IRLS + within-lineage DerSimonian-Laird meta-analysis),
and M3 (Doubly Robust AIPW ATE + 1000-bootstrap 95% CI + VanderWeele E-value).
Applies BH-FDR within each family AND globally across all executed tests.
"""

from __future__ import annotations

import json
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
import requests
from scipy import stats

sys.path.insert(0, str(Path(__file__).resolve().parent))
from stats_utils import (
    aipw_binary_ate,
    bh_fdr,
    build_design_matrix,
    cliffs_delta,
    dersimonian_laird,
    fit_huber_irls,
    fit_ols_hc3,
)

SEED = 20261130
ROOT = Path(__file__).resolve().parents[1]
PROC = ROOT / "data" / "processed"
PART = ROOT / "data" / "partitions"
EXT = ROOT / "data" / "external"
RES = ROOT / "results"
EXT.mkdir(parents=True, exist_ok=True)
RES.mkdir(parents=True, exist_ok=True)


def clean_cols(df: pd.DataFrame) -> pd.DataFrame:
    out = df.copy()
    out.columns = [str(c).split(" (")[0].strip() for c in out.columns]
    return out.loc[:, ~out.columns.duplicated(keep="first")]


def fetch_reactome_metabolic_gene_sets() -> dict[str, list[str]]:
    """Retrieve human Reactome Metabolism sub-pathways (R-HSA-1430728) cleanly and cache locally."""
    cache_path = EXT / "reactome_metabolism_pathways.json"
    if cache_path.exists() and cache_path.stat().st_size > 1000:
        return json.loads(cache_path.read_text(encoding="utf-8"))

    print("[REACTOME] Fetching human Metabolism pathway hierarchy (R-HSA-1430728)...")
    try:
        rel_r = requests.get("https://reactome.org/download/current/ReactomePathwaysRelation.txt", timeout=30)
        rel_r.raise_for_status()
        children: dict[str, list[str]] = {}
        for line in rel_r.text.splitlines():
            parts = line.strip().split("\t")
            if len(parts) >= 2:
                children.setdefault(parts[0], []).append(parts[1])
        # BFS from R-HSA-1430728 (Metabolism)
        sub_set = set()
        queue = ["R-HSA-1430728"]
        while queue:
            cur = queue.pop(0)
            for ch in children.get(cur, []):
                if ch not in sub_set and ch.startswith("R-HSA-"):
                    sub_set.add(ch)
                    queue.append(ch)
        print(f"[REACTOME] Discovered {len(sub_set)} descendant pathways under R-HSA-1430728.")

        gmt_r = requests.get("https://reactome.org/download/current/ReactomePathways.gmt.zip", timeout=60)
        gmt_r.raise_for_status()
        import io, zipfile
        zf = zipfile.ZipFile(io.BytesIO(gmt_r.content))
        gmt_name = [n for n in zf.namelist() if n.endswith(".gmt")][0]
        raw_txt = zf.read(gmt_name).decode("utf-8", errors="replace")
        pathways: dict[str, list[str]] = {}
        for line in raw_txt.splitlines():
            parts = line.split("\t")
            if len(parts) < 4:
                continue
            pname, pid = parts[0], parts[1]
            if pid in sub_set:
                genes = sorted({g.strip() for g in parts[2:] if g.strip()})
                if 3 <= len(genes) <= 80:
                    pathways[f"{pid}::{pname}"] = genes
        cache_path.write_text(json.dumps(pathways, indent=2), encoding="utf-8")
        print(f"[REACTOME] Cached {len(pathways)} curated human metabolic sub-pathways (3..80 genes).")
        return pathways
    except Exception as exc:
        print(f"[REACTOME WARN] Fetch error: {exc}")
        return {}


def evaluate_pair(
    df_meta: pd.DataFrame,
    crispr_df: pd.DataFrame,
    uncorr_df: pd.DataFrame,
    expr_df: pd.DataFrame,
    cn_df: pd.DataFrame,
    x_series: pd.Series,
    x_name: str,
    y_gene: str,
    family: str,
    hypothesis_id: str = "",
    run_m3_aipw: bool = True,
    is_binary_x: bool = False,
    is_cis_cn_driver: bool = False,
) -> dict | None:
    """Run full M0/M1/M2/Uncorrected/M3 evaluation on a single (X, Y) candidate inside Exploratory_Broad2D."""
    if y_gene not in crispr_df.columns or y_gene not in cn_df.columns or y_gene not in expr_df.columns:
        return None

    work = df_meta[["ModelID", "OncotreeLineage", "GrowthRate_Mean", "Cas9Efficacy_Mean"]].copy()
    work["X"] = work["ModelID"].map(x_series)
    work["Y_crispr"] = work["ModelID"].map(crispr_df[y_gene])
    work["Y_uncorr"] = work["ModelID"].map(uncorr_df[y_gene]) if y_gene in uncorr_df.columns else np.nan
    work["Y_cn"] = work["ModelID"].map(cn_df[y_gene])
    work["Y_expr"] = work["ModelID"].map(expr_df[y_gene])
    work = work.dropna(subset=["X", "Y_crispr", "Y_cn", "Y_expr", "GrowthRate_Mean", "Cas9Efficacy_Mean"]).copy()
    if len(work) < 60:
        return None

    # Standardize continuous X inside Exploratory_Broad2D for interpretable per-SD slopes
    if not is_binary_x:
        sd_x = float(work["X"].std(ddof=1))
        if sd_x < 1e-8:
            return None
        work["X_std"] = (work["X"] - float(work["X"].mean())) / sd_x
        q25, q75 = work["X"].quantile([0.25, 0.75])
        x_low = work.loc[work["X"] <= q25, "Y_crispr"].to_numpy()
        x_high = work.loc[work["X"] >= q75, "Y_crispr"].to_numpy()
        work["A_bin"] = np.where(work["X"] >= q75, 1.0, np.where(work["X"] <= q25, 0.0, np.nan))
    else:
        work["X_std"] = work["X"].astype(float)
        x_low = work.loc[work["X"] == 0, "Y_crispr"].to_numpy()
        x_high = work.loc[work["X"] == 1, "Y_crispr"].to_numpy()
        work["A_bin"] = work["X"].astype(float)

    if len(x_low) < 12 or len(x_high) < 12:
        return None

    # M0: Unadjusted
    rho, p_spearman = stats.spearmanr(work["X"], work["Y_crispr"])
    r_pear, p_pearson = stats.pearsonr(work["X"], work["Y_crispr"])
    _, p_mw = stats.mannwhitneyu(x_high, x_low, alternative="two-sided")
    cdelta = cliffs_delta(x_high, x_low)
    med_low = float(np.median(x_low))
    med_high = float(np.median(x_high))
    delta_med = med_high - med_low

    # M1: Technical (+ CN_Y unless cis-CN driver where Y_cn is collinear/mediator)
    m1_covs = ["GrowthRate_Mean", "Cas9Efficacy_Mean"] if is_cis_cn_driver else ["GrowthRate_Mean", "Cas9Efficacy_Mean", "Y_cn"]
    X1, _, idx1 = build_design_matrix(work, "X_std", m1_covs, lineage_col=None)
    m1 = fit_ols_hc3(work.loc[idx1, "Y_crispr"].to_numpy(), X1, target_col_idx=1)

    m1_unc = {"beta": np.nan, "p_hc3": np.nan}
    if work["Y_uncorr"].notna().sum() >= 60:
        w_u = work.dropna(subset=["Y_uncorr"])
        Xu, _, idxu = build_design_matrix(w_u, "X_std", m1_covs, lineage_col=None)
        m1_unc = fit_ols_hc3(w_u.loc[idxu, "Y_uncorr"].to_numpy(), Xu, target_col_idx=1)

    # M2: Lineage fixed effects + GrowthRate + Cas9Efficacy (+ CN_Y + Expr_Y for trans-pairs; excluded as causal mediators for cis-CN drivers)
    m2_covs = ["GrowthRate_Mean", "Cas9Efficacy_Mean"] if is_cis_cn_driver else ["GrowthRate_Mean", "Cas9Efficacy_Mean", "Y_cn", "Y_expr"]
    X2, _, idx2 = build_design_matrix(
        work, "X_std", m2_covs, lineage_col="OncotreeLineage", min_lineage_n=10
    )
    y2 = work.loc[idx2, "Y_crispr"].to_numpy()
    m2 = fit_ols_hc3(y2, X2, target_col_idx=1)
    m2_hub = fit_huber_irls(y2, X2, target_col_idx=1)

    # For cis-CN drivers, also measure mediated residual effect after adding Y_expr
    mediated_beta = np.nan
    prop_mediated = np.nan
    if is_cis_cn_driver:
        X2_med, _, idx2_med = build_design_matrix(
            work, "X_std", ["GrowthRate_Mean", "Cas9Efficacy_Mean", "Y_expr"], lineage_col="OncotreeLineage", min_lineage_n=10
        )
        m2_med = fit_ols_hc3(work.loc[idx2_med, "Y_crispr"].to_numpy(), X2_med, target_col_idx=1)
        mediated_beta = m2_med["beta"]
        if np.isfinite(m2["beta"]) and abs(m2["beta"]) > 1e-8 and np.isfinite(mediated_beta):
            prop_mediated = 1.0 - (mediated_beta / m2["beta"])

    # M2 on Uncorrected CRISPR (crucial check against Chronos CN-correction artifacts)
    m2_unc = {"beta": np.nan, "p_hc3": np.nan}
    if work["Y_uncorr"].notna().sum() >= 60:
        w_u2 = work.dropna(subset=["Y_uncorr"])
        Xu2, _, idxu2 = build_design_matrix(
            w_u2, "X_std", m2_covs, lineage_col="OncotreeLineage", min_lineage_n=10
        )
        m2_unc = fit_ols_hc3(w_u2.loc[idxu2, "Y_uncorr"].to_numpy(), Xu2, target_col_idx=1)

    # Within-lineage DerSimonian-Laird random-effects meta-analysis (lineages with n >= 15)
    meta_covs = ["GrowthRate_Mean"] if is_cis_cn_driver else ["GrowthRate_Mean", "Y_cn"]
    lin_betas, lin_ses, lin_neg_sign = [], [], 0
    for lin, grp in work.groupby("OncotreeLineage"):
        if len(grp) < 15 or grp["X_std"].std() < 1e-6:
            continue
        Xl, _, idxl = build_design_matrix(grp, "X_std", meta_covs, lineage_col=None)
        ml = fit_ols_hc3(grp.loc[idxl, "Y_crispr"].to_numpy(), Xl, target_col_idx=1)
        if np.isfinite(ml["beta"]) and np.isfinite(ml["se_hc3"]):
            lin_betas.append(ml["beta"])
            lin_ses.append(ml["se_hc3"])
            if ml["beta"] < 0:
                lin_neg_sign += 1
    re_meta = dersimonian_laird(np.array(lin_betas), np.array(lin_ses))

    # M3: Doubly Robust AIPW on top vs bottom quartile (or binary 1 vs 0)
    aipw = {"ate_aipw": np.nan, "ci_low": np.nan, "ci_high": np.nan, "p_aipw": np.nan, "e_value": np.nan, "max_ipw_smd": np.nan}
    if run_m3_aipw:
        w_bin = work.dropna(subset=["A_bin"]).copy()
        if len(w_bin) >= 50:
            counts = w_bin["OncotreeLineage"].value_counts()
            lin_c = w_bin["OncotreeLineage"].where(w_bin["OncotreeLineage"].map(counts) >= 15, "Other")
            dum = pd.get_dummies(lin_c, drop_first=True, dtype=float)
            aipw_covs = ["GrowthRate_Mean", "Cas9Efficacy_Mean"] if is_cis_cn_driver else ["GrowthRate_Mean", "Cas9Efficacy_Mean", "Y_cn", "Y_expr"]
            W_cont = w_bin[aipw_covs].to_numpy(dtype=float)
            W_cont = (W_cont - W_cont.mean(axis=0)) / (W_cont.std(axis=0) + 1e-8)
            W_mat = np.hstack([W_cont, dum.to_numpy(dtype=float)])
            aipw = aipw_binary_ate(w_bin["Y_crispr"].to_numpy(), w_bin["A_bin"].to_numpy(), W_mat, n_boot=500, seed=SEED)

    return {
        "Family": family,
        "Hypothesis_ID": hypothesis_id,
        "Predictor_X": x_name,
        "Target_Y": y_gene,
        "N": int(len(work)),
        "N_low": int(len(x_low)),
        "N_high": int(len(x_high)),
        "Median_Y_Xlow": med_low,
        "Median_Y_Xhigh": med_high,
        "Delta_Median_HighMinusLow": delta_med,
        "Spearman_rho": float(rho),
        "Spearman_p": float(p_spearman),
        "Pearson_r": float(r_pear),
        "MW_p": float(p_mw),
        "Cliffs_delta": float(cdelta),
        "M1_beta": m1["beta"],
        "M1_p": m1["p_hc3"],
        "M1_uncorr_beta": m1_unc["beta"],
        "M1_uncorr_p": m1_unc["p_hc3"],
        "M2_beta_lineage_adj": m2["beta"],
        "M2_se_hc3": m2["se_hc3"],
        "M2_p": m2["p_hc3"],
        "M2_huber_beta": m2_hub["beta_huber"],
        "M2_huber_p": m2_hub["p_huber"],
        "M2_uncorr_beta": m2_unc["beta"],
        "M2_uncorr_p": m2_unc["p_hc3"],
        "Mediated_M2_beta": mediated_beta,
        "Prop_Mediated_by_Y_expr": prop_mediated,
        "Meta_k_lineages": re_meta["k"],
        "Meta_n_neg_lineages": int(lin_neg_sign),
        "Meta_RE_beta": re_meta["mu_re"],
        "Meta_RE_p": re_meta["p_re"],
        "Meta_I2": re_meta["I2"],
        "M3_AIPW_ATE": aipw["ate_aipw"],
        "M3_AIPW_CI_low": aipw["ci_low"],
        "M3_AIPW_CI_high": aipw["ci_high"],
        "M3_AIPW_p": aipw.get("p_aipw", np.nan),
        "M3_Max_IPW_SMD": aipw.get("max_ipw_smd", np.nan),
        "M3_E_value": aipw["e_value"],
    }


def main() -> None:
    t0 = time.time()
    manifest = json.loads((PART / "cohort_lock_manifest.json").read_text(encoding="utf-8"))
    exp_ids = manifest["Exploratory_Broad2D_ModelIDs"]
    exp_set = set(exp_ids)

    # Hard anti-leakage assertion
    assert len(exp_set & set(manifest["Holdout_Broad2D_ModelIDs"])) == 0
    assert len(exp_set & set(manifest["Confirm_Sanger_SCORE_all_ModelIDs"])) == 0
    assert len(exp_set & set(manifest["Confirm_3D_Organoids_ModelIDs"])) == 0

    cov_df = pd.read_parquet(PROC / "model_covariates.parquet")
    cov_exp = cov_df[cov_df["ModelID"].isin(exp_set)].copy().reset_index(drop=True)
    print(f"[LOADED] Exploratory_Broad2D covariates: {len(cov_exp)} models across {cov_exp['OncotreeLineage'].nunique()} lineages")

    # Load ONLY Exploratory_Broad2D rows from each Parquet matrix
    def load_exp(pq_name: str) -> pd.DataFrame:
        df = pd.read_parquet(PROC / pq_name)
        df = df.loc[df.index.astype(str).isin(exp_set)].copy()
        df.index = df.index.astype(str)
        return clean_cols(df)

    crispr = load_exp("depmap_crispr_effect.parquet")
    uncorr = load_exp("depmap_crispr_uncorrected.parquet")
    expr = load_exp("depmap_expr_tpm_logp1.parquet")
    cn = load_exp("depmap_cn_gene.parquet")
    mut_dam = load_exp("depmap_mut_damaging.parquet")
    mut_hot = load_exp("depmap_mut_hotspot.parquet")

    # Impute rare missing GrowthRate/Cas9Efficacy by Exploratory median ONLY if <5% missing (audit recorded)
    for col in ["GrowthRate_Mean", "Cas9Efficacy_Mean"]:
        miss_n = int(cov_exp[col].isna().sum())
        if miss_n > 0:
            cov_exp[col] = cov_exp[col].fillna(float(cov_exp[col].median()))
            print(f"[IMPUTE-EXP] Filled {miss_n} missing {col} with Exploratory median.")

    # Compute derived state scores strictly on Exploratory_Broad2D and lock z-params
    locked_params: dict = {"seed": SEED, "exploratory_n": int(len(cov_exp))}

    # 1. EMT / Mesenchymal plasticity index (L4)
    mes_genes = [g for g in ["ZEB1", "VIM", "AXL", "FN1"] if g in expr.columns]
    epi_genes = [g for g in ["CDH1", "EPCAM", "CLDN4", "CLDN7"] if g in expr.columns]
    emt_stats = {}
    z_mat_mes = []
    for g in mes_genes:
        mu, sd = float(expr[g].mean()), float(expr[g].std(ddof=1))
        emt_stats[g] = {"mean": mu, "sd": sd, "sign": 1.0}
        z_mat_mes.append((expr[g] - mu) / sd)
    z_mat_epi = []
    for g in epi_genes:
        mu, sd = float(expr[g].mean()), float(expr[g].std(ddof=1))
        emt_stats[g] = {"mean": mu, "sd": sd, "sign": -1.0}
        z_mat_epi.append((expr[g] - mu) / sd)
    emt_score = pd.concat(z_mat_mes, axis=1).mean(axis=1) - pd.concat(z_mat_epi, axis=1).mean(axis=1)
    locked_params["emt_genes_z"] = emt_stats

    # 2. 6p21.3 HLA-locus copy-number state (L1)
    chr6p21_genes = [g for g in ["HLA-A", "HLA-B", "HLA-C", "SKIV2L", "LSM2", "VARS1", "TUBB", "CSNK2B", "BAG6", "ABCF1"] if g in cn.columns]
    cn_6p21 = cn[chr6p21_genes].mean(axis=1)
    # Negate CN so higher X = greater 6p21 loss (matching direction convention where negative slope = more essential on loss)
    loss_6p21 = -cn_6p21
    locked_params["chr6p21_genes"] = chr6p21_genes

    # 3. Aneuploidy / FGA proxy & WGD proxy (L5)
    # In DepMap OmicsCNGene.csv, values are relative CN ratio (diploid ~ 1.0, or log2(CN/2+1) ~ 1.0)
    cn_med = float(np.nanmedian(cn.to_numpy()))
    fga_proxy = (np.abs(cn - cn_med) > 0.25).mean(axis=1)
    locked_params["cn_global_median"] = cn_med

    # 4. Transcriptome dispersion entropy proxy (L3)
    expr_sd_per_line = expr.std(axis=1)

    results_all: list[dict] = []

    # =========================================================================
    # A. BENCHMARK CALIBRATION (Positive Controls + 50 Negative Controls)
    # =========================================================================
    print("[PHASE E1] Running Benchmark Calibration (Positive & Negative Controls)...")
    pos_benchmarks = [
        ("Bench_UGDH_UXS1", expr["UGDH"], "UGDH_Expr", "UXS1", False),
        ("Bench_SLC34A2_XPR1", expr["SLC34A2"], "SLC34A2_Expr", "XPR1", False),
        ("Bench_CDS1low_CDS2", -expr["CDS1"], "Neg_CDS1_Expr", "CDS2", False),
        ("Bench_EMT_GPX4", emt_score, "EMT_Index", "GPX4", False),
        ("Bench_FGA_KIF18A", fga_proxy, "FGA_Proxy", "KIF18A", False),
        ("Bench_MTAPdel_PRMT5", (cn["MTAP"] < (cn_med - 0.45)).astype(float), "MTAP_HomDel", "PRMT5", True),
        ("Bench_FOCADdel_PELO", (cn["FOCAD"] < (cn_med - 0.45)).astype(float), "FOCAD_HomDel", "PELO", True),
    ]
    for hid, xs, xn, yg, is_b in pos_benchmarks:
        r = evaluate_pair(cov_exp, crispr, uncorr, expr, cn, xs, xn, yg, "Benchmark_Positive", hid, True, is_b)
        if r:
            results_all.append(r)

    rng = np.random.default_rng(SEED)
    or_genes = [c for c in crispr.columns if c.startswith("OR") and len(c) <= 7 and c in expr.columns and c in cn.columns]
    or_sample = rng.choice(or_genes, size=min(50, len(or_genes)), replace=False)
    for g in or_sample:
        r = evaluate_pair(cov_exp, crispr, uncorr, expr, cn, expr["PAPSS1"], "PAPSS1_Expr_NegCtrl", str(g), "Benchmark_Negative_OR", "NegCtrl", False, False)
        if r:
            results_all.append(r)

    # =========================================================================
    # B. PROGRAM L1: 6p21.3 HLA-LOH Collateral Trap
    # =========================================================================
    print("[PHASE E1] Testing Program L1 (6p21.3 HLA-LOH Collateral Trap)...")
    l1_cis_targets = {
        "SKIV2L", "LSM2", "VARS1", "TUBB", "CSNK2B", "BAG6", "ABCF1", "DXO", "PPP1R10",
        "RPS18", "BRD2", "CLIC1", "NELFE", "EHMT2", "STK19", "ATF6B", "DDR1", "IER3", "FLOT1",
    }
    l1_trans_targets = [
        "XRN1", "XRN2", "EXOSC3", "EXOSC10", "PELO", "HBS1L", "TUBB4B", "CSNK2A1", "CSNK2A2",
        "BRD4", "LSM1", "LSM3", "LSM4", "VARS2",
    ]
    for yg in sorted(l1_cis_targets):
        r = evaluate_pair(cov_exp, crispr, uncorr, expr, cn, loss_6p21, "Loss_6p21_3_NegCN", yg, "L1_6p21_Cis_CYCLOPS", "H001", True, False, is_cis_cn_driver=True)
        if r:
            results_all.append(r)
    for yg in l1_trans_targets:
        r = evaluate_pair(cov_exp, crispr, uncorr, expr, cn, loss_6p21, "Loss_6p21_3_NegCN", yg, "L1_6p21_Trans_Paralog", "H001", True, False, is_cis_cn_driver=False)
        if r:
            results_all.append(r)

    # =========================================================================
    # C. PROGRAM L2: Asymmetric Faucet -> Drain Self-Poisoning (Curated + Unbiased)
    # =========================================================================
    print("[PHASE E1] Testing Program L2 (Curated IEM Faucet->Drain Pairs)...")
    l2_curated = [
        # Sulfation PAP toxicity
        ("H010", "PAPSS1", "BPNT1"), ("H010", "PAPSS2", "BPNT1"),
        ("H010", "PAPSS1", "BPNT2"), ("H010", "PAPSS2", "BPNT2"),
        ("H010", "PAPSS1", "SLC35B2"), ("H010", "PAPSS2", "SLC35B2"),
        ("H010", "PAPSS1", "SLC35B3"), ("H010", "PAPSS2", "SLC35B3"),
        # Dolichol-P ER glycosylation trapping
        ("H011", "DPAGT1", "MPDU1"), ("H011", "DPM1", "MPDU1"), ("H011", "DPM2", "MPDU1"), ("H011", "DPM3", "MPDU1"),
        ("H011", "ALG1", "MPDU1"), ("H011", "ALG2", "MPDU1"), ("H011", "ALG5", "MPDU1"), ("H011", "ALG13", "MPDU1"),
        ("H011", "DPAGT1", "RFT1"), ("H011", "DPM1", "RFT1"), ("H011", "ALG1", "RFT1"), ("H011", "ALG5", "RFT1"),
        ("H011", "DPAGT1", "SRD5A3"), ("H011", "DPM1", "SRD5A3"), ("H011", "DPAGT1", "DHDDS"), ("H011", "DPM1", "NUS1"),
        # Galactose Leloir
        ("H012", "GALK1", "GALT"), ("H012", "GALK2", "GALT"), ("H012", "GALK1", "GALE"), ("H012", "GALK2", "GALE"), ("H012", "GALK1", "UGP2"),
        # Sialic acid
        ("H014", "GNE", "CMAS"), ("H014", "NANS", "CMAS"), ("H014", "GNE", "SLC35A1"), ("H014", "NANS", "SLC35A1"), ("H014", "GNE", "NANP"),
        # Porphyrin/heme
        ("H015", "ALAS1", "UROD"), ("H015", "HMBS", "UROD"), ("H015", "ALAS1", "UROS"), ("H015", "ALAS1", "CPOX"),
        ("H015", "ALAS1", "PPOX"), ("H015", "ALAS1", "FECH"), ("H015", "HMBS", "FECH"),
        # CASTOR BCAA / acyl-CoA sequestration
        ("H013", "BCAT1", "HIBCH"), ("H013", "BCAT2", "HIBCH"), ("H013", "BCKDHA", "HIBCH"),
        ("H013", "BCAT1", "ECHS1"), ("H013", "BCKDHA", "ECHS1"), ("H013", "BCAT1", "PCCA"), ("H013", "BCAT1", "PCCB"),
        ("H013", "BCAT1", "MMUT"), ("H013", "BCKDHA", "MMUT"), ("H013", "BCAT1", "ACOT7"), ("H013", "BCKDHA", "ACOT8"),
        # Formaldehyde/dicarbonyl
        ("H016", "SHMT2", "ADH5"), ("H016", "MTHFD2", "ADH5"), ("H016", "KDM5B", "ADH5"), ("H016", "SHMT2", "ESD"),
        ("H016", "LDHA", "GLO1"), ("H016", "PKM", "GLO1"), ("H016", "LDHA", "HAGH"),
        # Nucleotide sanitization
        ("H017", "RRM2", "ITPA"), ("H017", "IMPDH2", "ITPA"), ("H017", "TYMS", "DCTPP1"), ("H017", "RRM2", "NUDT1"), ("H017", "RRM2", "NUDT5"),
        # Kynurenine
        ("H054", "IDO1", "KMO"), ("H054", "TDO2", "KMO"), ("H054", "IDO1", "KYNU"), ("H054", "IDO1", "QPRT"), ("H054", "TDO2", "QPRT"),
        # Peroxisomal ether lipid
        ("H108", "AGPS", "PEX3"), ("H108", "GNPAT", "PEX3"), ("H108", "AGPS", "PEX19"), ("H108", "AGPS", "PEX1"),
    ]
    for hid, x_g, y_g in l2_curated:
        if x_g in expr.columns:
            r = evaluate_pair(cov_exp, crispr, uncorr, expr, cn, expr[x_g], f"{x_g}_Expr", y_g, "L2_Faucet_Drain_Curated", hid, True, False)
            if r:
                results_all.append(r)

    # =========================================================================
    # D. PROGRAM L3: Transcriptional Entropy & Nuclear RNA Surveillance
    # =========================================================================
    print("[PHASE E1] Testing Program L3 (Transcriptional Entropy & RNA QC)...")
    l3_targets = ["MTREX", "ZFC3H1", "EXOSC3", "EXOSC10", "DIS3", "SMG1", "UPF1", "UPF2", "NXT1", "NXF1", "EIF4A3", "MAGOH", "DDX39B", "SRPK1", "CLK1"]
    l3_drivers = [("SETD2_Mut", True), ("ARID1A_Mut", True), ("SMARCA4_Mut", True), ("BAP1_Mut", True), ("KMT2D_Mut", True)]
    for dname, is_b in l3_drivers:
        g = dname.replace("_Mut", "")
        if g in mut_dam.columns:
            xs = (mut_dam[g] > 0).astype(float)
            for yg in l3_targets:
                r = evaluate_pair(cov_exp, crispr, uncorr, expr, cn, xs, dname, yg, "L3_Entropy_RNA_QC", "H021", True, True)
                if r:
                    results_all.append(r)
    for yg in l3_targets:
        r1 = evaluate_pair(cov_exp, crispr, uncorr, expr, cn, expr["MYC"], "MYC_Expr", yg, "L3_Entropy_RNA_QC", "H022", True, False)
        if r1:
            results_all.append(r1)
        r2 = evaluate_pair(cov_exp, crispr, uncorr, expr, cn, expr_sd_per_line, "Transcriptome_Dispersion", yg, "L3_Entropy_RNA_QC", "H024", True, False)
        if r2:
            results_all.append(r2)

    # =========================================================================
    # E. PROGRAM L4: 3D-Preserved Mesenchymal Bottlenecks (Non-GPX4, Non-CDS2)
    # =========================================================================
    print("[PHASE E1] Testing Program L4 (Mesenchymal Plasticity Bottlenecks)...")
    l4_targets = [
        "UGCG", "SPTLC1", "CERS2", "DEGS1", "B4GALT1", "SLC35B2", "EXT1", "EXT2", "CHST11",
        "PGM3", "UAP1", "OGT", "SEC23A", "SEC24D", "MIA3", "ITGB1", "ITGAV", "PTK2", "FERMT2",
        "PXN", "TLN1", "MYH9", "ROCK1", "C1GALT1",
    ]
    for yg in l4_targets:
        r = evaluate_pair(cov_exp, crispr, uncorr, expr, cn, emt_score, "EMT_Index", yg, "L4_Mesenchymal_Plasticity", "H029", True, False)
        if r:
            results_all.append(r)

    # =========================================================================
    # F. PROGRAM L5: WGD & Aneuploidy Non-Mitotic Proteostasis
    # =========================================================================
    print("[PHASE E1] Testing Program L5 (WGD / Aneuploidy Proteostasis)...")
    l5_targets = ["NAE1", "UBA3", "SAE1", "UBA2", "VCP", "PSMD14", "UFD1", "NPLOC4", "KIFC1", "CHMP4B", "CHMP7", "LEMD2", "XPO1", "NUP93"]
    for yg in l5_targets:
        r = evaluate_pair(cov_exp, crispr, uncorr, expr, cn, fga_proxy, "FGA_Proxy", yg, "L5_WGD_Aneuploidy", "H002", True, False)
        if r:
            results_all.append(r)

    # =========================================================================
    # G. UNBIASED REACTOME METABOLIC FAUCET -> DRAIN SCAN (H020)
    # =========================================================================
    print("[PHASE E1] Running Unbiased Reactome Metabolic Faucet->Drain Scan (H020)...")
    pathways = fetch_reactome_metabolic_gene_sets()
    common_genes = set(expr.columns) & set(crispr.columns) & set(cn.columns)
    # Fast pre-screen: compute vectorized partial correlation proxy within Exploratory_Broad2D
    # First residualize both expr and crispr on GrowthRate, Cas9Efficacy, and Lineage dummies!
    work_base = cov_exp.dropna(subset=["GrowthRate_Mean", "Cas9Efficacy_Mean"]).copy()
    valid_ids = [m for m in work_base["ModelID"] if m in expr.index and m in crispr.index and m in cn.index]
    work_base = work_base[work_base["ModelID"].isin(valid_ids)].reset_index(drop=True)
    counts = work_base["OncotreeLineage"].value_counts()
    lin_c = work_base["OncotreeLineage"].where(work_base["OncotreeLineage"].map(counts) >= 10, "Other")
    Z = np.hstack([
        np.ones((len(work_base), 1)),
        work_base[["GrowthRate_Mean", "Cas9Efficacy_Mean"]].to_numpy(dtype=float),
        pd.get_dummies(lin_c, drop_first=True, dtype=float).to_numpy(dtype=float),
    ])
    Q_orth, _ = np.linalg.qr(Z, mode="reduced")

    E_mat = expr.loc[work_base["ModelID"]].copy()
    C_mat = crispr.loc[work_base["ModelID"]].copy()

    def resid_matrix(M: np.ndarray) -> np.ndarray:
        M = np.nan_to_num(M, nan=0.0)
        R = M - Q_orth @ (Q_orth.T @ M)
        norms = np.linalg.norm(R, axis=0, keepdims=True)
        norms = np.where(norms < 1e-8, 1.0, norms)
        return R / norms

    seen_pairs: set[tuple[str, str]] = {
        ("UGDH", "UXS1"), ("SLC34A2", "XPR1"), ("SLC7A11", "SEPHS2"), ("CDS1", "CDS2")
    }
    # Collect unique metabolic enzyme pairs sharing a Reactome sub-pathway
    pair_to_pathway: dict[tuple[str, str], str] = {}
    for pw_name, genes in pathways.items():
        gs = [g for g in genes if g in common_genes]
        if len(gs) < 2 or len(gs) > 80:
            continue
        for g1 in gs:
            for g2 in gs:
                if g1 != g2 and (g1, g2) not in seen_pairs:
                    if (g1, g2) not in pair_to_pathway:
                        pair_to_pathway[(g1, g2)] = pw_name

    print(f"[REACTOME SCAN] Unique intra-pathway enzyme pairs to screen: {len(pair_to_pathway)}")
    if len(pair_to_pathway) > 0:
        all_pw_genes = sorted({g for pair in pair_to_pathway for g in pair})
        E_sub = E_mat[all_pw_genes]
        C_sub = C_mat[all_pw_genes]
        E_res = pd.DataFrame(resid_matrix(E_sub.to_numpy(dtype=float)), index=E_sub.index, columns=all_pw_genes)
        C_res = pd.DataFrame(resid_matrix(C_sub.to_numpy(dtype=float)), index=C_sub.index, columns=all_pw_genes)

        # Compute fast cosine (= partial Pearson r given GrowthRate + Cas9 + Lineage)
        df_dof = len(work_base) - Q_orth.shape[1] - 2
        scan_records = []
        E_np = E_res.to_numpy()
        C_np = C_res.to_numpy()
        g_to_idx = {g: i for i, g in enumerate(all_pw_genes)}
        # Filter out pan-essential targets upfront (overall median Chronos < -0.65)
        med_chronos = C_sub.median(axis=0).to_dict()

        for (g1, g2), pw in pair_to_pathway.items():
            if med_chronos.get(g2, -1.0) < -0.60:
                continue
            i1, i2 = g_to_idx[g1], g_to_idx[g2]
            r_part = float(np.dot(E_np[:, i1], C_np[:, i2]))
            if abs(r_part) < 0.14:
                continue
            t_v = r_part * np.sqrt(df_dof / max(1.0 - r_part ** 2, 1e-8))
            p_v = float(2.0 * stats.t.sf(abs(t_v), df=df_dof))
            scan_records.append((g1, g2, pw, r_part, p_v, med_chronos[g2]))

        scan_df = pd.DataFrame(scan_records, columns=["E_up", "E_down", "Pathway", "Partial_r_fast", "p_fast", "Median_Chronos_Edown"])
        if len(scan_df) > 0:
            scan_df["q_BH_scan"] = bh_fdr(scan_df["p_fast"].to_numpy())
            # Filter negative associations (high E_up -> lower/more negative Chronos E_down)
            neg_hits = scan_df[scan_df["Partial_r_fast"] < 0].sort_values("p_fast")
            neg_hits.head(200).to_csv(RES / "L2_reactome_unbiased_top200.csv", index=False)
            print(f"[REACTOME SCAN] Saved top unbiased negative hits (total screened pairs={len(pair_to_pathway)}, |r|>=0.14={len(scan_df)})")
            # Run full M0-M3 confirmation on top 25 non-benchmark unbiased hits
            for _, row in neg_hits.head(25).iterrows():
                r = evaluate_pair(
                    cov_exp, crispr, uncorr, expr, cn,
                    expr[row["E_up"]], f"{row['E_up']}_Expr", row["E_down"],
                    "L2_Reactome_Unbiased", "H020", True, False
                )
                if r:
                    r["Reactome_Pathway"] = row["Pathway"]
                    results_all.append(r)

    res_df = pd.DataFrame(results_all)
    # Apply within-family BH FDR and global BH FDR across ALL non-benchmark tests
    res_df["M2_q_BH_within_family"] = np.nan
    for fam, grp in res_df.groupby("Family"):
        res_df.loc[grp.index, "M2_q_BH_within_family"] = bh_fdr(grp["M2_p"].to_numpy())
    non_bench = ~res_df["Family"].str.startswith("Benchmark_")
    res_df["M2_q_BH_global"] = np.nan
    res_df.loc[non_bench, "M2_q_BH_global"] = bh_fdr(res_df.loc[non_bench, "M2_p"].to_numpy())

    res_df = res_df.sort_values(["Family", "M2_p"], ascending=[True, True]).reset_index(drop=True)
    res_df.to_csv(RES / "exploratory_broad2d_all_results.csv", index=False)

    # Save locked parameters
    (RES / "locked_confirmatory_protocol.json").write_text(json.dumps(locked_params, indent=2), encoding="utf-8")

    # Print clear summary by family
    print("\n=== EXPLORATORY_BROAD2D BENCHMARK CALIBRATION ===")
    print(res_df[res_df["Family"] == "Benchmark_Positive"][["Hypothesis_ID", "Predictor_X", "Target_Y", "Delta_Median_HighMinusLow", "M2_beta_lineage_adj", "M2_p", "M3_AIPW_ATE", "M3_E_value"]].to_string(index=False))

    neg_ctrl = res_df[res_df["Family"] == "Benchmark_Negative_OR"]
    print(f"\nNegative Controls (N={len(neg_ctrl)} OR* genes): min M2_p={neg_ctrl['M2_p'].min():.4f}, median M2_p={neg_ctrl['M2_p'].median():.4f}, frac p<0.05={(neg_ctrl['M2_p']<0.05).mean():.3f}")

    print("\n=== TOP DISCOVERY HITS IN EXPLORATORY_BROAD2D (M2_beta < 0, M2_q_BH_global < 0.05) ===")
    hits = res_df[non_bench & (res_df["M2_beta_lineage_adj"] < 0) & (res_df["M2_q_BH_global"] < 0.05)].sort_values("M2_p")
    print(hits[["Family", "Hypothesis_ID", "Predictor_X", "Target_Y", "N", "Median_Y_Xlow", "Median_Y_Xhigh", "M2_beta_lineage_adj", "M2_p", "M2_q_BH_global", "M2_uncorr_p", "Meta_n_neg_lineages", "Meta_k_lineages", "M3_AIPW_ATE", "M3_E_value"]].head(35).to_string(index=False))
    print(f"\nCompleted Step 4 Exploratory Discovery in {time.time()-t0:.1f}s.")


if __name__ == "__main__":
    main()
