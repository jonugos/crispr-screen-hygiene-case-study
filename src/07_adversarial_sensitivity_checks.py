"""Step 7b (Phase G): Quantitative Adversarial Falsification & Sensitivity Checks.

Directly tests the hardest critiques from all 7 adversarial reviewers:
1. Leave-one-lineage-out (LOLO) jackknife across all lineages (n >= 15) to rule out single-lineage dominance.
2. Unmeasured-confounder stress test: adjusts M2 simultaneously for master TFs/drivers
   (MYC, NFE2L2, SOX10, PAX8, HNF4A, EMT_Index, TP53_mut, KRAS_mut) AND Top-10 transcriptome
   SVD Principal Components (fit on Exploratory_Broad2D and projected out-of-sample!).
3. Reverse-direction causal asymmetry test (e.g. Chronos_PRKAR1A ~ Expr_PRKACA vs Chronos_PRKACA ~ Expr_PRKAR1A).
4. Paralog / Isoform specificity matrix:
   - PKA_Flux vs PRKAR1A, PRKAR1B, PRKAR2A, PRKAR2B
   - Loss_6p21 vs TUBB4B, TUBB, TUBB2A, TUBB2B, TUBB3, TUBB4A, TUBB6
5. Cross-cohort DerSimonian-Laird random-effects meta-analysis & shrinkage audit.
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

sys.path.insert(0, str(Path(__file__).resolve().parent))
from stats_utils import bh_fdr, build_design_matrix, dersimonian_laird, fit_ols_hc3

ROOT = Path(__file__).resolve().parents[1]
PROC = ROOT / "data" / "processed"
PART = ROOT / "data" / "partitions"
RES = ROOT / "results"
ADV = RES / "adversarial"
ADV.mkdir(parents=True, exist_ok=True)


def clean_cols(df: pd.DataFrame) -> pd.DataFrame:
    out = df.copy()
    out.columns = [str(c).split(" (")[0].strip() for c in out.columns]
    return out.loc[:, ~out.columns.duplicated(keep="first")]


def main() -> None:
    manifest = json.loads((PART / "cohort_lock_manifest.json").read_text(encoding="utf-8"))
    protocol = json.loads((RES / "locked_confirmatory_protocol.json").read_text(encoding="utf-8"))
    cov_all = pd.read_parquet(PROC / "model_covariates.parquet")
    crispr_all = clean_cols(pd.read_parquet(PROC / "depmap_crispr_effect.parquet"))
    expr_all = clean_cols(pd.read_parquet(PROC / "depmap_expr_tpm_logp1.parquet"))
    cn_all = clean_cols(pd.read_parquet(PROC / "depmap_cn_gene.parquet"))
    mut_dam = clean_cols(pd.read_parquet(PROC / "depmap_mut_damaging.parquet"))
    mut_hot = clean_cols(pd.read_parquet(PROC / "depmap_mut_hotspot.parquet"))

    exp_ids = set(manifest["Exploratory_Broad2D_ModelIDs"])
    hold_ids = set(manifest["Holdout_Broad2D_ModelIDs"])
    all_2d_ids = sorted(exp_ids | hold_ids | set(manifest["Confirm_Sanger_SCORE_disjoint_ModelIDs"]))

    cov_exp = cov_all[cov_all["ModelID"].isin(exp_ids)]
    gr_med = float(cov_exp["GrowthRate_Mean"].median())
    eff_med = float(cov_exp["Cas9Efficacy_Mean"].median())

    meta = cov_all[cov_all["ModelID"].isin(set(all_2d_ids))].copy()
    meta["GrowthRate_Mean"] = meta["GrowthRate_Mean"].fillna(gr_med)
    meta["Cas9Efficacy_Mean"] = meta["Cas9Efficacy_Mean"].fillna(eff_med)
    meta = meta.reset_index(drop=True)

    def z_apply(df_e: pd.DataFrame, stats_dict: dict) -> pd.Series:
        acc = []
        for g, sd in stats_dict.items():
            if g in df_e.columns:
                acc.append(sd.get("sign", 1.0) * (df_e[g] - sd["mean"]) / sd["sd"])
        return pd.concat(acc, axis=1).mean(axis=1)

    pka_flux = z_apply(expr_all, protocol["pka_flux_genes_z"])
    emt_score = z_apply(expr_all, protocol["emt_genes_z"])
    chr6p21_genes = [g for g in protocol["chr6p21_genes"] if g in cn_all.columns]
    loss_6p21 = -cn_all[chr6p21_genes].mean(axis=1)

    # Fit Top-10 Expression SVD PCs strictly on Exploratory_Broad2D and project onto all_2d_ids
    exp_order = [m for m in manifest["Exploratory_Broad2D_ModelIDs"] if m in expr_all.index]
    E_exp = expr_all.loc[exp_order].to_numpy(dtype=np.float32)
    e_mean = E_exp.mean(axis=0, keepdims=True)
    e_std = np.maximum(E_exp.std(axis=0, keepdims=True), 1e-4)
    E_exp_z = (E_exp - e_mean) / e_std
    _, _, Vt = np.linalg.svd(E_exp_z, full_matrices=False)
    V10 = Vt[:10].T  # (n_genes, 10)
    E_all_z = ((expr_all.loc[meta["ModelID"]].to_numpy(dtype=np.float32) - e_mean) / e_std)
    pcs = E_all_z @ V10
    for j in range(10):
        meta[f"Expr_PC{j+1}"] = pcs[:, j]

    # Add master TFs and drivers
    for tf in ["MYC", "NFE2L2", "SOX10", "PAX8", "HNF4A"]:
        meta[f"TF_{tf}"] = meta["ModelID"].map(expr_all[tf]) if tf in expr_all.columns else 0.0
    meta["EMT_Index"] = meta["ModelID"].map(emt_score)
    meta["TP53_mut"] = meta["ModelID"].map((mut_dam["TP53"] > 0).astype(float)).fillna(0.0)
    meta["KRAS_hot"] = meta["ModelID"].map((mut_hot["KRAS"] > 0).astype(float)).fillna(0.0)
    meta["PKA_Flux"] = meta["ModelID"].map(pka_flux)
    meta["Loss_6p21"] = meta["ModelID"].map(loss_6p21)
    meta["Neg_TUBB_Expr"] = -meta["ModelID"].map(expr_all["TUBB"])

    # 1. Unmeasured Confounder Stress Test (Master TFs + Drivers + Expr PC1-10 + Lineage + Growth + Cas9 + CN_Y + Expr_Y)
    stress_results = []
    stress_targets = [
        ("C1_PKA_Flux->PRKAR1A", "PKA_Flux", "PRKAR1A"),
        ("C1_PRKACA->PRKAR1A", "PRKACA_raw", "PRKAR1A"),
        ("C2_Loss6p21->TUBB4B", "Loss_6p21", "TUBB4B"),
        ("C2_NegTUBB->TUBB4B", "Neg_TUBB_Expr", "TUBB4B"),
    ]
    meta["PRKACA_raw"] = meta["ModelID"].map(expr_all["PRKACA"])

    extra_covs = [f"Expr_PC{j+1}" for j in range(10)] + ["TF_MYC", "TF_NFE2L2", "TF_SOX10", "TF_PAX8", "TF_HNF4A", "EMT_Index", "TP53_mut", "KRAS_hot"]
    for label, xcol, yg in stress_targets:
        w = meta.copy()
        w["Y_crispr"] = w["ModelID"].map(crispr_all[yg])
        w["Y_cn"] = w["ModelID"].map(cn_all[yg])
        w["Y_expr"] = w["ModelID"].map(expr_all[yg])
        w = w.dropna(subset=[xcol, "Y_crispr", "Y_cn", "Y_expr"]).copy()
        w["X_std"] = (w[xcol] - w[xcol].mean()) / w[xcol].std(ddof=1)

        X_base, _, idx_b = build_design_matrix(w, "X_std", ["GrowthRate_Mean", "Cas9Efficacy_Mean", "Y_cn", "Y_expr"], lineage_col="OncotreeLineage", min_lineage_n=10)
        m_base = fit_ols_hc3(w.loc[idx_b, "Y_crispr"].to_numpy(), X_base, target_col_idx=1)

        X_str, _, idx_s = build_design_matrix(w, "X_std", ["GrowthRate_Mean", "Cas9Efficacy_Mean", "Y_cn", "Y_expr"] + extra_covs, lineage_col="OncotreeLineage", min_lineage_n=10)
        m_str = fit_ols_hc3(w.loc[idx_s, "Y_crispr"].to_numpy(), X_str, target_col_idx=1)

        # Holdout-only stress test
        wh = w[w["ModelID"].isin(hold_ids)].copy()
        Xh, _, idxh = build_design_matrix(wh, "X_std", ["GrowthRate_Mean", "Cas9Efficacy_Mean", "Y_cn", "Y_expr"] + extra_covs, lineage_col="OncotreeLineage", min_lineage_n=8)
        mh_str = fit_ols_hc3(wh.loc[idxh, "Y_crispr"].to_numpy(), Xh, target_col_idx=1)

        stress_results.append({
            "Test": label,
            "All2D_N": m_base["n"],
            "Base_M2_beta": m_base["beta"],
            "Base_M2_p": m_base["p_hc3"],
            "PC10_TF_M2_beta": m_str["beta"],
            "PC10_TF_M2_p": m_str["p_hc3"],
            "Holdout_PC10_TF_N": mh_str["n"],
            "Holdout_PC10_TF_beta": mh_str["beta"],
            "Holdout_PC10_TF_p": mh_str["p_hc3"],
        })

    # 2. Leave-One-Lineage-Out (LOLO) Jackknife across all major lineages
    lolo_rows = []
    major_lins = meta["OncotreeLineage"].value_counts()
    major_lins = major_lins[major_lins >= 15].index.tolist()
    for label, xcol, yg in [("C1_PKA_Flux->PRKAR1A", "PKA_Flux", "PRKAR1A"), ("C2_Loss6p21->TUBB4B", "Loss_6p21", "TUBB4B")]:
        w = meta.copy()
        w["Y_crispr"] = w["ModelID"].map(crispr_all[yg])
        w["Y_cn"] = w["ModelID"].map(cn_all[yg])
        w["Y_expr"] = w["ModelID"].map(expr_all[yg])
        w = w.dropna(subset=[xcol, "Y_crispr", "Y_cn", "Y_expr"]).copy()
        w["X_std"] = (w[xcol] - w[xcol].mean()) / w[xcol].std(ddof=1)
        for omit_lin in major_lins:
            sub = w[w["OncotreeLineage"] != omit_lin].copy()
            X, _, idx = build_design_matrix(sub, "X_std", ["GrowthRate_Mean", "Cas9Efficacy_Mean", "Y_cn", "Y_expr"], lineage_col="OncotreeLineage", min_lineage_n=10)
            m = fit_ols_hc3(sub.loc[idx, "Y_crispr"].to_numpy(), X, target_col_idx=1)
            lolo_rows.append({"Pair": label, "Omitted_Lineage": omit_lin, "N_remaining": m["n"], "M2_beta": m["beta"], "M2_p": m["p_hc3"]})

    # 3. Reverse-Direction Causal Asymmetry Test
    asym_pairs = [
        ("C1_Forward: PRKACA_Expr -> PRKAR1A_Dep", "PRKACA", "PRKAR1A", False),
        ("C1_Reverse: PRKAR1A_Expr -> PRKACA_Dep", "PRKAR1A", "PRKACA", False),
        ("C1_Forward: GNAI2_Expr -> PRKAR1A_Dep", "GNAI2", "PRKAR1A", False),
        ("C1_Reverse: PRKAR1A_Expr -> GNAI2_Dep", "PRKAR1A", "GNAI2", False),
        ("C1_Forward: ACSL4_Expr -> PRKAR1A_Dep", "ACSL4", "PRKAR1A", False),
        ("C1_Reverse: PRKAR1A_Expr -> ACSL4_Dep", "PRKAR1A", "ACSL4", False),
        ("C2_Forward: Neg_TUBB_Expr -> TUBB4B_Dep", "TUBB", "TUBB4B", True),
        ("C2_Reverse: Neg_TUBB4B_Expr -> TUBB_Dep", "TUBB4B", "TUBB", True),
    ]
    asym_rows = []
    for lbl, xg, yg, neg in asym_pairs:
        w = meta.copy()
        w["X"] = (-1.0 if neg else 1.0) * w["ModelID"].map(expr_all[xg])
        w["Y_crispr"] = w["ModelID"].map(crispr_all[yg])
        w["Y_cn"] = w["ModelID"].map(cn_all[yg])
        w["Y_expr"] = w["ModelID"].map(expr_all[yg])
        w = w.dropna(subset=["X", "Y_crispr", "Y_cn", "Y_expr"]).copy()
        w["X_std"] = (w["X"] - w["X"].mean()) / w["X"].std(ddof=1)
        X, _, idx = build_design_matrix(w, "X_std", ["GrowthRate_Mean", "Cas9Efficacy_Mean", "Y_cn", "Y_expr"], lineage_col="OncotreeLineage", min_lineage_n=10)
        m = fit_ols_hc3(w.loc[idx, "Y_crispr"].to_numpy(), X, target_col_idx=1)
        asym_rows.append({"Direction": lbl, "N": m["n"], "M2_beta": m["beta"], "M2_se": m["se_hc3"], "M2_p": m["p_hc3"]})

    # 4. Paralog / Isoform Specificity Matrix
    spec_rows = []
    for yg in ["PRKAR1A", "PRKAR1B", "PRKAR2A", "PRKAR2B"]:
        if yg in crispr_all.columns and yg in cn_all.columns and yg in expr_all.columns:
            w = meta.copy()
            w["Y_crispr"] = w["ModelID"].map(crispr_all[yg])
            w["Y_cn"] = w["ModelID"].map(cn_all[yg])
            w["Y_expr"] = w["ModelID"].map(expr_all[yg])
            w = w.dropna(subset=["PKA_Flux", "Y_crispr", "Y_cn", "Y_expr"]).copy()
            w["X_std"] = (w["PKA_Flux"] - w["PKA_Flux"].mean()) / w["PKA_Flux"].std(ddof=1)
            X, _, idx = build_design_matrix(w, "X_std", ["GrowthRate_Mean", "Cas9Efficacy_Mean", "Y_cn", "Y_expr"], lineage_col="OncotreeLineage", min_lineage_n=10)
            m = fit_ols_hc3(w.loc[idx, "Y_crispr"].to_numpy(), X, target_col_idx=1)
            spec_rows.append({"Family": "PKA_Regulatory_Isoforms", "Predictor": "PKA_Flux", "Target": yg, "Median_Chronos": float(w["Y_crispr"].median()), "M2_beta": m["beta"], "M2_p": m["p_hc3"]})

    for yg in ["TUBB4B", "TUBB", "TUBB2A", "TUBB2B", "TUBB3", "TUBB4A", "TUBB6"]:
        if yg in crispr_all.columns and yg in cn_all.columns and yg in expr_all.columns:
            w = meta.copy()
            w["Y_crispr"] = w["ModelID"].map(crispr_all[yg])
            w["Y_cn"] = w["ModelID"].map(cn_all[yg])
            w["Y_expr"] = w["ModelID"].map(expr_all[yg])
            w = w.dropna(subset=["Loss_6p21", "Y_crispr", "Y_cn", "Y_expr"]).copy()
            w["X_std"] = (w["Loss_6p21"] - w["Loss_6p21"].mean()) / w["Loss_6p21"].std(ddof=1)
            covs = ["GrowthRate_Mean", "Cas9Efficacy_Mean"] if yg == "TUBB" else ["GrowthRate_Mean", "Cas9Efficacy_Mean", "Y_cn", "Y_expr"]
            X, _, idx = build_design_matrix(w, "X_std", covs, lineage_col="OncotreeLineage", min_lineage_n=10)
            m = fit_ols_hc3(w.loc[idx, "Y_crispr"].to_numpy(), X, target_col_idx=1)
            spec_rows.append({"Family": "Beta_Tubulin_Isoforms", "Predictor": "Loss_6p21", "Target": yg, "Median_Chronos": float(w["Y_crispr"].median()), "M2_beta": m["beta"], "M2_p": m["p_hc3"]})

    # 5. Cross-cohort Random-Effects Meta-Analysis across strictly mutually exclusive 2D cohorts
    #    (Exploratory_Broad2D N=567 + Holdout_Broad2D N=238 + Confirm_Sanger_StrictDisjoint N=240 + Confirm_MixedUnknown_2DS_Disjoint N=41)
    conf_df = pd.read_csv(RES / "confirmatory_functional_replication.csv")
    meta_rows = []
    cohs_all4 = ["Exploratory_Broad2D", "Holdout_Broad2D", "Confirm_Sanger_StrictDisjoint", "Confirm_MixedUnknown_2DS_Disjoint"]
    for (prog, pred, tgt), grp in conf_df[conf_df["Cohort"].isin(cohs_all4)].groupby(["Program", "Predictor_X", "Target_Y"]):
        re_all = dersimonian_laird(grp["M2_beta"].to_numpy(), grp["M2_se"].to_numpy())
        grp_val = grp[grp["Cohort"] != "Exploratory_Broad2D"]
        re_val = dersimonian_laird(grp_val["M2_beta"].to_numpy(), grp_val["M2_se"].to_numpy())
        meta_rows.append({
            "Program": prog, "Predictor_X": pred, "Target_Y": tgt,
            "Validation_Cohort_Scope": "Holdout_Broad2D+Confirm_Sanger_StrictDisjoint+Confirm_MixedUnknown_2DS_Disjoint (0_3D_Organoids)",
            "All4_RE_beta": re_all["mu_re"], "All4_RE_se": re_all["se_re"], "All4_RE_p": re_all["p_re"], "All4_I2": re_all["I2"],
            "ValOnly3_RE_beta": re_val["mu_re"], "ValOnly3_RE_se": re_val["se_re"], "ValOnly3_RE_p": re_val["p_re"], "ValOnly3_I2": re_val["I2"],
        })

    pd.DataFrame(stress_results).to_csv(ADV / "unmeasured_confounder_stress_test.csv", index=False)
    pd.DataFrame(lolo_rows).to_csv(ADV / "leave_one_lineage_out_jackknife.csv", index=False)
    pd.DataFrame(asym_rows).to_csv(ADV / "reverse_direction_asymmetry.csv", index=False)
    pd.DataFrame(spec_rows).to_csv(ADV / "paralog_isoform_specificity.csv", index=False)
    pd.DataFrame(meta_rows).to_csv(ADV / "cross_cohort_meta_analysis.csv", index=False)

    print("=== 1. UNMEASURED CONFOUNDER STRESS TEST (Base vs +10 Expr PCs + 8 Master TFs/Drivers) ===")
    print(pd.DataFrame(stress_results).to_string(index=False))
    print("\n=== 2. LEAVE-ONE-LINEAGE-OUT JACKKNIFE WORST-CASE SUMMARY ===")
    lolo_df = pd.DataFrame(lolo_rows)
    print(lolo_df.groupby("Pair").agg(Lineages_Omitted=("Omitted_Lineage", "count"), Max_beta=("M2_beta", "max"), Min_beta=("M2_beta", "min"), Max_p=("M2_p", "max")).to_string())
    print("\n=== 3. REVERSE-DIRECTION CAUSAL ASYMMETRY ===")
    print(pd.DataFrame(asym_rows).to_string(index=False))
    print("\n=== 4. PARALOG / ISOFORM SPECIFICITY ===")
    print(pd.DataFrame(spec_rows).to_string(index=False))
    print("\n=== 5. VALIDATION-ONLY (EXCL. EXPLORATORY) META-ANALYSIS ===")
    print(pd.DataFrame(meta_rows).sort_values("ValOnly3_RE_p").to_string(index=False))


if __name__ == "__main__":
    main()
