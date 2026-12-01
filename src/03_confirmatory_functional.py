"""Step 5a (Phase E2): Zero-Tuning Confirmatory Functional & Pharmacological Validation.

1. Locks PKA_Flux_Score z-parameters strictly from Exploratory_Broad2D and records the full
   C1-C5 + B_EMT panel in results/locked_confirmatory_protocol.json (note: C4 HMGCS1/SQLE->FDPS
   was added post-hoc after the Exploratory Reactome scan, as documented in the C4 audit).
2. Evaluates pairs across strictly donor/derivative-disjoint 2D functional cohorts:
   - Holdout_Broad2D (N=238 models, 234 donor-disjoint patients)
   - Confirm_Sanger_StrictDisjoint (N=240; KY v1.1 sgRNA library, 0 donor/derivative overlap with Exploratory or Holdout)
   - Confirm_MixedUnknown_2DS_Disjoint (N=41; reclassified 2DS Mixed/Unknown lines after removing Sanger/Exploratory/Holdout donor overlaps; 0 true 3D organoids in DepMap 24Q4)
   - Confirm_Sanger_All (N=252 non-disjoint reference)
   - Plus NextGen published 3D-vs-2D & serum-artifact summary tables and PRISM 24Q2 drug screens.
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

sys.path.insert(0, str(Path(__file__).resolve().parent))
from pipeline_hygiene import build_attrition_record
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
RAW = ROOT / "data" / "raw"
PROC = ROOT / "data" / "processed"
PART = ROOT / "data" / "partitions"
RES = ROOT / "results"


def clean_cols(df: pd.DataFrame) -> pd.DataFrame:
    out = df.copy()
    out.columns = [str(c).split(" (")[0].strip() for c in out.columns]
    return out.loc[:, ~out.columns.duplicated(keep="first")]


def eval_cohort_pair(
    meta_df: pd.DataFrame,
    crispr_df: pd.DataFrame,
    uncorr_df: pd.DataFrame | None,
    expr_df: pd.DataFrame,
    cn_df: pd.DataFrame,
    x_series: pd.Series,
    cohort_name: str,
    prog_name: str,
    x_name: str,
    y_gene: str,
    is_cis_cn: bool = False,
    min_lineage_n: int = 8,
    exp_sd_x: float | None = None,
    screen_format: str = "2D",
    raw_dep_rows: int = 1178,
) -> tuple[dict | None, dict | None]:
    if y_gene not in crispr_df.columns or y_gene not in cn_df.columns or y_gene not in expr_df.columns:
        return None, None
    n_part = len(meta_df)
    n_imp_gr = int(meta_df["Imputed_GR"].sum()) if "Imputed_GR" in meta_df.columns else 0
    n_imp_eff = int(meta_df["Imputed_Eff"].sum()) if "Imputed_Eff" in meta_df.columns else 0
    work = meta_df[["ModelID", "OncotreeLineage", "GrowthRate_Mean", "Cas9Efficacy_Mean"]].copy()
    work["X"] = work["ModelID"].map(x_series)
    work["Y_crispr"] = work["ModelID"].map(crispr_df[y_gene])
    work["Y_uncorr"] = work["ModelID"].map(uncorr_df[y_gene]) if (uncorr_df is not None and y_gene in uncorr_df.columns) else np.nan
    work["Y_cn"] = work["ModelID"].map(cn_df[y_gene])
    work["Y_expr"] = work["ModelID"].map(expr_df[y_gene])

    n_miss_y = int(work["Y_crispr"].isna().sum())
    rem1 = work.dropna(subset=["Y_crispr"])
    n_miss_x = int(rem1["X"].isna().sum())
    rem2 = rem1.dropna(subset=["X"])
    n_miss_cov = int(rem2[["Y_cn", "Y_expr", "GrowthRate_Mean"]].isna().any(axis=1).sum())
    work = rem2.dropna(subset=["Y_cn", "Y_expr", "GrowthRate_Mean"]).copy()
    attr_rec = build_attrition_record(
        cohort=cohort_name,
        test_name=f"{x_name}->{y_gene}",
        n_raw_matrix=raw_dep_rows,
        n_partition_assigned=n_part,
        n_missing_y=n_miss_y,
        n_missing_x=n_miss_x,
        n_missing_cn_or_cov=n_miss_cov,
        n_analyzed=len(work),
        imputed_covariates={"GrowthRate_Mean": n_imp_gr, "Cas9Efficacy_Mean": n_imp_eff},
        notes=screen_format,
    )
    if len(work) < 20:
        return None, attr_rec

    # Impute Cas9Efficacy if missing (e.g. Sanger standalone) with cohort median
    if work["Cas9Efficacy_Mean"].isna().all():
        work["Cas9Efficacy_Mean"] = 1.0
    else:
        work["Cas9Efficacy_Mean"] = work["Cas9Efficacy_Mean"].fillna(float(work["Cas9Efficacy_Mean"].median()))

    sd_x = float(work["X"].std(ddof=1))
    if sd_x < 1e-8:
        return None, attr_rec
    work["X_std"] = (work["X"] - float(work["X"].mean())) / sd_x
    sd_scale_exp = float(exp_sd_x) if (exp_sd_x is not None and exp_sd_x > 1e-8) else sd_x

    q25, q75 = work["X"].quantile([0.25, 0.75])
    x_low = work.loc[work["X"] <= q25, "Y_crispr"].to_numpy()
    x_high = work.loc[work["X"] >= q75, "Y_crispr"].to_numpy()
    work["A_bin"] = np.where(work["X"] >= q75, 1.0, np.where(work["X"] <= q25, 0.0, np.nan))

    rho, p_sp = stats.spearmanr(work["X"], work["Y_crispr"])
    r_p, p_pe = stats.pearsonr(work["X"], work["Y_crispr"])
    _, p_mw = stats.mannwhitneyu(x_high, x_low, alternative="two-sided") if len(x_low) >= 5 and len(x_high) >= 5 else (np.nan, np.nan)
    cd = cliffs_delta(x_high, x_low) if len(x_low) >= 5 and len(x_high) >= 5 else np.nan

    covs = ["GrowthRate_Mean", "Cas9Efficacy_Mean"] if is_cis_cn else ["GrowthRate_Mean", "Cas9Efficacy_Mean", "Y_cn", "Y_expr"]
    if work["Cas9Efficacy_Mean"].std() < 1e-8:
        covs = [c for c in covs if c != "Cas9Efficacy_Mean"]

    X1, _, idx1 = build_design_matrix(work, "X_std", [c for c in covs if c != "Y_expr"], lineage_col=None)
    m1 = fit_ols_hc3(work.loc[idx1, "Y_crispr"].to_numpy(), X1, target_col_idx=1)

    X2, _, idx2 = build_design_matrix(work, "X_std", covs, lineage_col="OncotreeLineage", min_lineage_n=min_lineage_n)
    y2 = work.loc[idx2, "Y_crispr"].to_numpy()
    m2 = fit_ols_hc3(y2, X2, target_col_idx=1)
    m2_hub = fit_huber_irls(y2, X2, target_col_idx=1)
    t_crit = float(stats.t.ppf(0.975, df=m2["df_resid"]))
    m2_ci_lo = float(m2["beta"] - t_crit * m2["se_hc3"])
    m2_ci_hi = float(m2["beta"] + t_crit * m2["se_hc3"])
    scale_ratio = sd_scale_exp / sd_x

    m2_unc = {"beta": np.nan, "p_hc3": np.nan}
    if work["Y_uncorr"].notna().sum() >= 25:
        wu = work.dropna(subset=["Y_uncorr"])
        Xu, _, idxu = build_design_matrix(wu, "X_std", covs, lineage_col="OncotreeLineage", min_lineage_n=min_lineage_n)
        m2_unc = fit_ols_hc3(wu.loc[idxu, "Y_uncorr"].to_numpy(), Xu, target_col_idx=1)

    # AIPW M3
    w_bin = work.dropna(subset=["A_bin"]).copy()
    aipw = {"ate_aipw": np.nan, "ci_low": np.nan, "ci_high": np.nan, "p_aipw": np.nan, "e_value": np.nan}
    if len(w_bin) >= 35 and w_bin["A_bin"].sum() >= 8 and (1 - w_bin["A_bin"]).sum() >= 8:
        counts = w_bin["OncotreeLineage"].value_counts()
        lin_c = w_bin["OncotreeLineage"].where(w_bin["OncotreeLineage"].map(counts) >= max(10, min_lineage_n), "Other")
        dum = pd.get_dummies(lin_c, drop_first=True, dtype=float)
        W_cont = w_bin[covs].to_numpy(dtype=float)
        W_cont = (W_cont - W_cont.mean(axis=0)) / (W_cont.std(axis=0) + 1e-8)
        W_mat = np.hstack([W_cont, dum.to_numpy(dtype=float)]) if dum.shape[1] > 0 else W_cont
        aipw = aipw_binary_ate(w_bin["Y_crispr"].to_numpy(), w_bin["A_bin"].to_numpy(), W_mat, n_boot=300, seed=SEED)

    return {
        "Cohort": cohort_name,
        "Screen_Format": screen_format,
        "Program": prog_name,
        "Predictor_X": x_name,
        "Target_Y": y_gene,
        "N": int(len(work)),
        "df_resid": int(m2["df_resid"]),
        "Median_Y_Xlow": float(np.median(x_low)) if len(x_low) else np.nan,
        "Median_Y_Xhigh": float(np.median(x_high)) if len(x_high) else np.nan,
        "Delta_Median_HighMinusLow": float(np.median(x_high) - np.median(x_low)) if len(x_low) and len(x_high) else np.nan,
        "Spearman_rho": float(rho),
        "Spearman_p": float(p_sp),
        "Pearson_r": float(r_p),
        "MW_p": float(p_mw),
        "Cliffs_delta": float(cd),
        "M1_beta": m1["beta"],
        "M1_p": m1["p_hc3"],
        "M2_beta": m2["beta"],
        "M2_se": m2["se_hc3"],
        "M2_ci_low": m2_ci_lo,
        "M2_ci_high": m2_ci_hi,
        "M2_beta_ExpSD": float(m2["beta"] * scale_ratio),
        "M2_p": m2["p_hc3"],
        "M2_huber_beta": m2_hub["beta_huber"],
        "M2_huber_p": m2_hub["p_huber"],
        "M2_uncorr_beta": m2_unc["beta"],
        "M2_uncorr_p": m2_unc["p_hc3"],
        "M3_AIPW_ATE": aipw["ate_aipw"],
        "M3_AIPW_CI_low": aipw["ci_low"],
        "M3_AIPW_CI_high": aipw["ci_high"],
        "M3_AIPW_p": aipw.get("p_aipw", np.nan),
        "M3_E_value": aipw["e_value"],
    }, attr_rec


def main() -> None:
    manifest = json.loads((PART / "cohort_lock_manifest.json").read_text(encoding="utf-8"))
    protocol = json.loads((RES / "locked_confirmatory_protocol.json").read_text(encoding="utf-8"))

    cov_all = pd.read_parquet(PROC / "model_covariates.parquet")
    crispr_all = clean_cols(pd.read_parquet(PROC / "depmap_crispr_effect.parquet"))
    uncorr_all = clean_cols(pd.read_parquet(PROC / "depmap_crispr_uncorrected.parquet"))
    expr_all = clean_cols(pd.read_parquet(PROC / "depmap_expr_tpm_logp1.parquet"))
    cn_all = clean_cols(pd.read_parquet(PROC / "depmap_cn_gene.parquet"))
    sanger_all = clean_cols(pd.read_parquet(PROC / "sanger_crispr_effect.parquet"))
    sanger_gr = pd.read_csv(RAW / "sanger_growth_rate.csv")
    sanger_gr = sanger_gr.rename(columns={sanger_gr.columns[0]: "ModelID", "ky": "Sanger_GrowthRate"})

    # 1. Compute & lock PKA_Flux_Score parameters STRICTLY on Exploratory_Broad2D
    exp_ids = set(manifest["Exploratory_Broad2D_ModelIDs"])
    expr_exp = expr_all.loc[expr_all.index.astype(str).isin(exp_ids)]
    pka_genes = ["GNAI2", "PRKACA", "ACSL4"]
    pka_z_params = {g: {"mean": float(expr_exp[g].mean()), "sd": float(expr_exp[g].std(ddof=1))} for g in pka_genes}
    protocol["pka_flux_genes_z"] = pka_z_params
    protocol["pre_registered_panel"] = [
        "C1_PKA_SignalingTrap",
        "C2_6p21_HLA_TUBB4B",
        "C3_Porphyrin_ALAS1_UROD",
        "C4_Mevalonate_SQLE_FDPS",
        "C5_Dolichol_ALG1_MPDU1",
        "B_EMT_CalibrationContrast",
    ]
    (RES / "locked_confirmatory_protocol.json").write_text(json.dumps(protocol, indent=2), encoding="utf-8")

    # Apply locked z-score formulas across ALL models (strictly using Exploratory means/SDs!)
    def z_apply(df_e: pd.DataFrame, stats_dict: dict) -> pd.Series:
        acc = []
        for g, st_d in stats_dict.items():
            if g in df_e.columns:
                acc.append(st_d.get("sign", 1.0) * (df_e[g] - st_d["mean"]) / st_d["sd"])
        return pd.concat(acc, axis=1).mean(axis=1)

    pka_flux_score = z_apply(expr_all, pka_z_params)
    emt_score = z_apply(expr_all, protocol["emt_genes_z"])
    chr6p21_genes = [g for g in protocol["chr6p21_genes"] if g in cn_all.columns]
    loss_6p21 = -cn_all[chr6p21_genes].mean(axis=1)
    hla_cn_loss = -cn_all[[g for g in ["HLA-A", "HLA-B", "HLA-C"] if g in cn_all.columns]].mean(axis=1)
    neg_tubb_expr = -expr_all["TUBB"]

    # Locked exploratory medians for GrowthRate / Cas9Efficacy missing-value imputation
    cov_exp = cov_all[cov_all["ModelID"].isin(exp_ids)]
    gr_med_exp = float(cov_exp["GrowthRate_Mean"].median())
    eff_med_exp = float(cov_exp["Cas9Efficacy_Mean"].median())

    # Build cohort metadata frames
    def prep_meta(id_list: list[str], use_sanger_gr: bool = False) -> pd.DataFrame:
        sub = cov_all[cov_all["ModelID"].isin(set(id_list))].copy()
        if use_sanger_gr:
            sub = sub.merge(sanger_gr[["ModelID", "Sanger_GrowthRate"]], on="ModelID", how="left")
            sub["GrowthRate_Mean"] = sub["Sanger_GrowthRate"].fillna(sub["GrowthRate_Mean"])
        sub["Imputed_GR"] = sub["GrowthRate_Mean"].isna()
        sub["Imputed_Eff"] = sub["Cas9Efficacy_Mean"].isna()
        sub["GrowthRate_Mean"] = sub["GrowthRate_Mean"].fillna(gr_med_exp)
        sub["Cas9Efficacy_Mean"] = sub["Cas9Efficacy_Mean"].fillna(eff_med_exp)
        return sub.reset_index(drop=True)

    cohorts = [
        ("Exploratory_Broad2D", prep_meta(manifest["Exploratory_Broad2D_ModelIDs"]), crispr_all, uncorr_all, 10, "2D_Broad_AdherentSusp", len(crispr_all)),
        ("Holdout_Broad2D", prep_meta(manifest["Holdout_Broad2D_ModelIDs"]), crispr_all, uncorr_all, 8, "2D_Broad_AdherentSusp", len(crispr_all)),
        ("Confirm_Sanger_All", prep_meta(manifest["Confirm_Sanger_SCORE_all_ModelIDs"], True), sanger_all, None, 8, "2D_Sanger_KY_NonDisjointRef", len(sanger_all)),
        ("Confirm_Sanger_StrictDisjoint", prep_meta(manifest["Confirm_Sanger_SCORE_disjoint_ModelIDs"], True), sanger_all, None, 8, "2D_Sanger_KY_StrictDisjoint", len(sanger_all)),
        ("Confirm_MixedUnknown_2DS_Disjoint", prep_meta(manifest["Confirm_MixedUnknown_2DS_disjoint_ModelIDs"]), crispr_all, uncorr_all, 5, "2D_MixedUnknown_2DS_CellLine", len(crispr_all)),
    ]

    candidate_specs = [
        ("C1_PKA_SignalingTrap", expr_all["GNAI2"], "GNAI2_Expr", "PRKAR1A", False),
        ("C1_PKA_SignalingTrap", expr_all["PRKACA"], "PRKACA_Expr", "PRKAR1A", False),
        ("C1_PKA_SignalingTrap", expr_all["ACSL4"], "ACSL4_Expr", "PRKAR1A", False),
        ("C1_PKA_SignalingTrap", pka_flux_score, "PKA_Flux_Composite", "PRKAR1A", False),
        ("C2_6p21_HLA_TUBB4B", loss_6p21, "Loss_6p21_3_NegCN", "TUBB4B", False),
        ("C2_6p21_HLA_TUBB4B", hla_cn_loss, "Loss_HLA_ABC_NegCN", "TUBB4B", False),
        ("C2_6p21_HLA_TUBB4B", neg_tubb_expr, "Neg_TUBB_Expr", "TUBB4B", False),
        ("C3_Porphyrin_ALAS1_UROD", expr_all["ALAS1"], "ALAS1_Expr", "UROD", False),
        ("C3_Porphyrin_ALAS1_UROD", expr_all["ALAS1"], "ALAS1_Expr", "FECH", False),
        ("C4_Mevalonate_SQLE_FDPS", expr_all["SQLE"], "SQLE_Expr", "FDPS", False),
        ("C4_Mevalonate_SQLE_FDPS", expr_all["HMGCS1"], "HMGCS1_Expr", "FDPS", False),
        ("C4_Mevalonate_SQLE_FDPS", expr_all["SQLE"], "SQLE_Expr", "FDFT1", False),
        ("C5_Dolichol_ALG1_MPDU1", expr_all["ALG1"], "ALG1_Expr", "MPDU1", False),
        ("C5_Dolichol_ALG1_MPDU1", expr_all["DPAGT1"], "DPAGT1_Expr", "MPDU1", False),
        ("B_EMT_CalibrationContrast", emt_score, "EMT_Index", "ITGAV", False),
        ("B_EMT_CalibrationContrast", emt_score, "EMT_Index", "FERMT2", False),
        ("B_EMT_CalibrationContrast", emt_score, "EMT_Index", "PTK2", False),
        ("B_EMT_CalibrationContrast", emt_score, "EMT_Index", "SEC23A", False),
        ("B_EMT_CalibrationContrast", emt_score, "EMT_Index", "GPX4", False),
    ]

    rows = []
    attr_rows = []
    for cname, mdf, cdf, ucdf, min_ln, sfmt, n_raw in cohorts:
        for prog, xs, xn, yg, is_cis in candidate_specs:
            exp_vals = xs.reindex(list(exp_ids)).dropna()
            exp_sd_val = float(exp_vals.std(ddof=1)) if len(exp_vals) > 5 else None
            r, att = eval_cohort_pair(
                mdf, cdf, ucdf, expr_all, cn_all, xs, cname, prog, xn, yg,
                is_cis, min_ln, exp_sd_x=exp_sd_val, screen_format=sfmt, raw_dep_rows=n_raw
            )
            if r:
                rows.append(r)
            if att:
                attr_rows.append(att)

    conf_df = pd.DataFrame(rows)
    # BH-FDR within each confirmatory cohort across the pre-registered tests
    conf_df["M2_q_BH_cohort"] = np.nan
    for cname, grp in conf_df.groupby("Cohort"):
        conf_df.loc[grp.index, "M2_q_BH_cohort"] = bh_fdr(grp["M2_p"].to_numpy())
    conf_df.to_csv(RES / "confirmatory_functional_replication.csv", index=False)
    pd.DataFrame(attr_rows).to_csv(RES / "confirmatory_sample_attrition.csv", index=False)

    print("=== MULTI-COHORT FUNCTIONAL REPLICATION SUMMARY ===")
    for prog in protocol["pre_registered_panel"]:
        sub = conf_df[conf_df["Program"] == prog]
        print(f"\n--- {prog} ---")
        print(sub[["Cohort", "Predictor_X", "Target_Y", "N", "Delta_Median_HighMinusLow", "M2_beta", "M2_p", "M2_q_BH_cohort", "M3_AIPW_ATE", "M3_E_value"]].to_string(index=False))

    # =========================================================================
    # 2. Check Neiswender et al. (Nature 2026) 3D vs 2D & Serum-Status Artifact Tables
    # =========================================================================
    org_vs_2d = pd.read_csv(RAW / "ng3d_organoids_vs_2d_tests.csv")
    org_vs_2d["Gene"] = org_vs_2d["Dependency"].astype(str).str.split(" \(").str[0].str.strip()
    serum_df = pd.read_csv(RAW / "ng3d_minipool_serum_tests.csv")
    serum_df["Gene"] = serum_df.iloc[:, 0].astype(str).str.split(" \(").str[0].str.strip()

    target_genes = ["PRKAR1A", "TUBB4B", "UROD", "FECH", "FDPS", "FDFT1", "MPDU1", "ITGAV", "FERMT2", "PTK2", "SEC23A", "GPX4", "MSMO1", "SQLE"]
    ng_org_sub = org_vs_2d[org_vs_2d["Gene"].isin(target_genes)].copy()
    ng_ser_sub = serum_df[serum_df["Gene"].isin(target_genes)].copy()
    ng_org_sub.to_csv(RES / "confirmatory_3d_vs_2d_context.csv", index=False)
    ng_ser_sub.to_csv(RES / "confirmatory_serum_artifact_context.csv", index=False)
    print("\n=== NEXTGEN 3D VS 2D CONTEXT (Organoids vs Adherent) ===")
    print(ng_org_sub[["Gene", "OrganoidsMean", "AdherentMean", "MeanDifference", "MannWhitneyFDR"]].to_string(index=False))
    print("\n=== SERUM / MEDIA ARTIFACT CHECK (minipool_serum_status_tests) ===")
    print(ng_ser_sub.to_string(index=False))

    # =========================================================================
    # 3. PRISM Repurposing Public 24Q2 Orthogonal Chemical Validation
    # =========================================================================
    print("\n[PRISM 24Q2] Running chemical sensitivity validation...")
    compounds = pd.read_csv(RAW / "prism_compounds.csv")
    prism_mat = pd.read_parquet(PROC / "prism_extended_matrix.parquet")
    # prism_mat index = compound ID (BRD:...), columns = ModelID
    # Map compound categories
    def match_compounds(pattern_list: list[str], search_cols: list[str]) -> pd.DataFrame:
        mask = pd.Series(False, index=compounds.index)
        for col in search_cols:
            if col in compounds.columns:
                s = compounds[col].astype(str).str.lower()
                for pat in pattern_list:
                    mask |= s.str.contains(pat, na=False, regex=False)
        return compounds[mask].copy()

    prism_queries = [
        ("C1_PKA_cAMP_PDE", pka_flux_score, "PKA_Flux_Composite",
         ["forskolin", "colforsin", "roflumilast", "rolipram", "cilostazol", "milrinone", "anagrelide", "zardaverine", "ibudilast", "apremilast", "piclamilast", "crisaborole", "trequinsin", "adenosine", "isoproterenol", "dobutamine", "papaverine"],
         ["Drug.Name", "MOA", "repurposing_target"]),
        ("C2_6p21_Microtubule", loss_6p21, "Loss_6p21_3_NegCN",
         ["vincristine", "vinblastine", "vinorelbine", "eribulin", "colchicine", "nocodazole", "podophyllotoxin", "paclitaxel", "docetaxel", "cabazitaxel", "ixabepilone", "tubulin", "microtubule"],
         ["Drug.Name", "MOA", "repurposing_target"]),
        ("C4_Mevalonate_Bisphosph_Statin", expr_all["SQLE"], "SQLE_Expr",
         ["zoledron", "alendron", "risedron", "ibandron", "pamidron", "atorvastatin", "simvastatin", "fluvastatin", "lovastatin", "pitavastatin", "rosuvastatin", "pravastatin"],
         ["Drug.Name", "MOA", "repurposing_target"]),
    ]

    prism_rows = []
    prism_models = set(prism_mat.columns.astype(str))
    cov_prism = cov_all[cov_all["ModelID"].isin(prism_models)].copy()
    cov_prism["GrowthRate_Mean"] = cov_prism["GrowthRate_Mean"].fillna(gr_med_exp)

    # Index matching: check how prism_mat index aligns with compounds['IDs']
    prism_idx_set = set(prism_mat.index.astype(str))
    for grp_name, x_ser, x_lbl, pats, scols in prism_queries:
        sub_c = match_compounds(pats, scols)
        for _, crow in sub_c.iterrows():
            cid = str(crow["IDs"])
            if cid not in prism_idx_set:
                # try stripped BRD prefix match
                matches = [k for k in prism_idx_set if cid in k or k in cid]
                if not matches:
                    continue
                cid = matches[0]
            y_drug = prism_mat.loc[cid]
            if isinstance(y_drug, pd.DataFrame):
                y_drug = y_drug.iloc[0]
            work = cov_prism[["ModelID", "OncotreeLineage", "GrowthRate_Mean"]].copy()
            work["X"] = work["ModelID"].map(x_ser)
            work["Y_drug"] = work["ModelID"].map(y_drug.to_dict())
            work = work.dropna(subset=["X", "Y_drug", "GrowthRate_Mean"]).copy()
            if len(work) < 80 or work["X"].std() < 1e-8:
                continue
            work["X_std"] = (work["X"] - work["X"].mean()) / work["X"].std(ddof=1)
            Xp, _, idxp = build_design_matrix(work, "X_std", ["GrowthRate_Mean"], lineage_col="OncotreeLineage", min_lineage_n=10)
            mp = fit_ols_hc3(work.loc[idxp, "Y_drug"].to_numpy(), Xp, target_col_idx=1)
            rho, p_sp = stats.spearmanr(work["X"], work["Y_drug"])
            q25, q75 = work["X"].quantile([0.25, 0.75])
            d_med = float(work.loc[work["X"] >= q75, "Y_drug"].median() - work.loc[work["X"] <= q25, "Y_drug"].median())
            prism_rows.append({
                "Group": grp_name,
                "Predictor_X": x_lbl,
                "Compound_ID": cid,
                "Drug_Name": crow["Drug.Name"],
                "Dose": crow["dose"],
                "MOA": crow["MOA"],
                "Target": crow["repurposing_target"],
                "N": int(len(work)),
                "Delta_LFC_HighMinusLow": d_med,
                "Spearman_rho": float(rho),
                "M2_beta_lineage_growth": mp["beta"],
                "M2_p": mp["p_hc3"],
            })

    prism_df = pd.DataFrame(prism_rows)
    if len(prism_df) > 0:
        prism_df["M2_q_BH_within_group"] = np.nan
        for g, grp in prism_df.groupby("Group"):
            prism_df.loc[grp.index, "M2_q_BH_within_group"] = bh_fdr(grp["M2_p"].to_numpy())
        prism_df = prism_df.sort_values(["Group", "M2_p"]).reset_index(drop=True)
        prism_df.to_csv(RES / "confirmatory_prism_drugs.csv", index=False)
        print("\n=== TOP PRISM 24Q2 CHEMICAL SENSITIVITY RESULTS ===")
        for g, grp in prism_df.groupby("Group"):
            print(f"\n[{g}] (tested {len(grp)} drug-dose entries; top 8):")
            print(grp[["Drug_Name", "Dose", "MOA", "N", "Delta_LFC_HighMinusLow", "M2_beta_lineage_growth", "M2_p", "M2_q_BH_within_group"]].head(8).to_string(index=False))

    # =========================================================================
    # 4. Write Initial Negative & Rejected Hypotheses Log (Exploratory + Functional)
    # =========================================================================
    exp_df = pd.read_csv(RES / "exploratory_broad2d_all_results.csv")
    non_b = exp_df[~exp_df["Family"].str.startswith("Benchmark_")].copy()
    rej_exp = non_b[(non_b["M2_q_BH_global"] >= 0.05) | (non_b["M2_beta_lineage_adj"] >= 0)].copy()
    rej_exp["Rejection_Stage"] = np.where(rej_exp["M2_beta_lineage_adj"] >= 0, "Wrong_Direction_or_Protective", "Failed_FDR_After_Confounder_Adj")
    rej_exp.to_csv(RES / "negative_findings_and_rejected_hypotheses.csv", index=False)
    print(f"\nLogged {len(rej_exp)} negative/rejected exploratory hypotheses -> results/negative_findings_and_rejected_hypotheses.csv")


if __name__ == "__main__":
    main()
