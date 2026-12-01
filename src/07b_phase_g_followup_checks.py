"""Step 7b (Phase G Follow-Up): Quantitative Checks Responding to Hostile Reviewer Objections.

1. C2 (Loss_6p21 -> TUBB4B) tested in Exploratory_Broad2D, Holdout_Broad2D, and
   Confirm_Sanger_SCORE_disjoint under:
   - M2_Base (Growth + Cas9 + Y_cn + Y_expr + Lineage)
   - M2_NoMediator (Growth + Cas9 + Y_cn + Lineage; addressing Causal Inference critique)
   - M2_Aneuploidy (M2_NoMediator + FGA + CN_6q_arm)
   - M2_Mediated_TUBB_Expr (M2_Aneuploidy + Neg_TUBB_Expr)
   - M2_Mediated_TUBB_CN (M2_Aneuploidy + Neg_TUBB_CN)
2. C3 (ALAS1 -> UROD) and C4 (HMGCS1 -> FDPS) tested for:
   - Forward vs Reverse causal asymmetry (controlling for Y_cn + Growth + Cas9 + Lineage,
     and also comparing Base vs PC10_TF_M2 stress test in All2D and Holdout_Broad2D).
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from stats_utils import build_design_matrix, fit_ols_hc3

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


def z_std(s: pd.Series) -> pd.Series:
    sd = float(s.std(ddof=1))
    return (s - float(s.mean())) / (sd if sd > 1e-12 else 1.0)


def main() -> None:
    manifest = json.loads((PART / "cohort_lock_manifest.json").read_text(encoding="utf-8"))
    protocol = json.loads((RES / "locked_confirmatory_protocol.json").read_text(encoding="utf-8"))
    cov_all = pd.read_parquet(PROC / "model_covariates.parquet")
    crispr_all = clean_cols(pd.read_parquet(PROC / "depmap_crispr_effect.parquet"))
    sanger_all = clean_cols(pd.read_parquet(PROC / "sanger_crispr_effect.parquet"))
    expr_all = clean_cols(pd.read_parquet(PROC / "depmap_expr_tpm_logp1.parquet"))
    cn_all = clean_cols(pd.read_parquet(PROC / "depmap_cn_gene.parquet"))
    mut_dam = clean_cols(pd.read_parquet(PROC / "depmap_mut_damaging.parquet"))
    mut_hot = clean_cols(pd.read_parquet(PROC / "depmap_mut_hotspot.parquet"))

    exp_ids = list(manifest["Exploratory_Broad2D_ModelIDs"])
    hold_ids = list(manifest["Holdout_Broad2D_ModelIDs"])
    sanger_ids = list(manifest["Confirm_Sanger_SCORE_disjoint_ModelIDs"])
    all_2d_ids = sorted(set(exp_ids) | set(hold_ids) | set(sanger_ids))

    cov_exp = cov_all[cov_all["ModelID"].isin(set(exp_ids))]
    gr_med = float(cov_exp["GrowthRate_Mean"].median())
    eff_med = float(cov_exp["Cas9Efficacy_Mean"].median())

    fga = (np.abs(cn_all - 1.0) > 0.25).mean(axis=1)
    genes_6q = [g for g in ["ESR1", "IGF2R", "ARID1B", "QKI", "MAP3K7"] if g in cn_all.columns]
    cn_6q = cn_all[genes_6q].mean(axis=1)
    chr6p21 = [g for g in protocol["chr6p21_genes"] if g in cn_all.columns]
    loss_6p21 = -cn_all[chr6p21].mean(axis=1)

    # 1. C2 aneuploidy + 6q control + TUBB mediation across cohorts
    c2_rows = []
    for coh_name, id_list, dep_df in [
        ("Exploratory_Broad2D", exp_ids, crispr_all),
        ("Holdout_Broad2D", hold_ids, crispr_all),
        ("Confirm_Sanger_StrictDisjoint", sanger_ids, sanger_all),
    ]:
        w = cov_all[cov_all["ModelID"].isin(set(id_list))].copy()
        w["GrowthRate_Mean"] = w["GrowthRate_Mean"].fillna(gr_med)
        w["Cas9Efficacy_Mean"] = w["Cas9Efficacy_Mean"].fillna(eff_med)
        w["Loss_6p21"] = w["ModelID"].map(loss_6p21)
        w["Y_crispr"] = w["ModelID"].map(dep_df["TUBB4B"])
        w["Y_cn"] = w["ModelID"].map(cn_all["TUBB4B"])
        w["Y_expr"] = w["ModelID"].map(expr_all["TUBB4B"])
        w["FGA"] = w["ModelID"].map(fga)
        w["CN_6q"] = w["ModelID"].map(cn_6q)
        w["Neg_TUBB_Expr"] = -w["ModelID"].map(expr_all["TUBB"])
        w["Neg_TUBB_CN"] = -w["ModelID"].map(cn_all["TUBB"])
        w = w.dropna(subset=["Loss_6p21", "Y_crispr", "Y_cn", "Y_expr", "FGA", "CN_6q", "Neg_TUBB_Expr", "Neg_TUBB_CN"]).copy()
        w["X_std"] = z_std(w["Loss_6p21"])
        for c in ["FGA", "CN_6q", "Neg_TUBB_Expr", "Neg_TUBB_CN"]:
            w[c] = z_std(w[c])

        min_lin = 8 if len(w) < 300 else 10
        specs = [
            ("M2_Base_with_Yexpr", ["GrowthRate_Mean", "Cas9Efficacy_Mean", "Y_cn", "Y_expr"]),
            ("M2_NoMediator_NoYexpr", ["GrowthRate_Mean", "Cas9Efficacy_Mean", "Y_cn"]),
            ("M2_Aneuploidy_FGA_6q", ["GrowthRate_Mean", "Cas9Efficacy_Mean", "Y_cn", "FGA", "CN_6q"]),
            ("M2_Aneuploidy_plus_TUBB_Expr", ["GrowthRate_Mean", "Cas9Efficacy_Mean", "Y_cn", "FGA", "CN_6q", "Neg_TUBB_Expr"]),
            ("M2_Aneuploidy_plus_TUBB_CN", ["GrowthRate_Mean", "Cas9Efficacy_Mean", "Y_cn", "FGA", "CN_6q", "Neg_TUBB_CN"]),
        ]
        aneu_beta = np.nan
        for spec_name, cov_cols in specs:
            X, _, idx = build_design_matrix(w, "X_std", cov_cols, lineage_col="OncotreeLineage", min_lineage_n=min_lin)
            m = fit_ols_hc3(w.loc[idx, "Y_crispr"].to_numpy(), X, target_col_idx=1)
            if spec_name == "M2_Aneuploidy_FGA_6q":
                aneu_beta = m["beta"]
            med_pct = 100.0 * (1.0 - m["beta"] / aneu_beta) if ("plus_TUBB" in spec_name and np.isfinite(aneu_beta) and abs(aneu_beta) > 1e-9) else np.nan
            c2_rows.append({
                "Cohort": coh_name,
                "Model_Spec": spec_name,
                "N": m["n"],
                "M2_beta": m["beta"],
                "M2_se": m["se_hc3"],
                "M2_p": m["p_hc3"],
                "Pct_Attenuated_vs_Aneuploidy": med_pct,
            })

    c2_df = pd.DataFrame(c2_rows)
    c2_df.to_csv(ADV / "c2_aneuploidy_6q_and_mediation.csv", index=False)

    # 2. C3 & C4 directional asymmetry + PC1-10 + 8 TFs stress test
    meta = cov_all[cov_all["ModelID"].isin(set(all_2d_ids))].copy()
    meta["GrowthRate_Mean"] = meta["GrowthRate_Mean"].fillna(gr_med)
    meta["Cas9Efficacy_Mean"] = meta["Cas9Efficacy_Mean"].fillna(eff_med)
    meta = meta.reset_index(drop=True)

    exp_order = [m for m in exp_ids if m in expr_all.index]
    E_exp = expr_all.loc[exp_order].to_numpy(dtype=np.float32)
    e_mean = E_exp.mean(axis=0, keepdims=True)
    e_std = np.maximum(E_exp.std(axis=0, keepdims=True), 1e-4)
    _, _, Vt = np.linalg.svd((E_exp - e_mean) / e_std, full_matrices=False)
    V10 = Vt[:10].T
    pcs = ((expr_all.loc[meta["ModelID"]].to_numpy(dtype=np.float32) - e_mean) / e_std) @ V10
    for j in range(10):
        meta[f"Expr_PC{j+1}"] = pcs[:, j]

    def z_apply(df_e: pd.DataFrame, stats_dict: dict) -> pd.Series:
        acc = []
        for g, sd in stats_dict.items():
            if g in df_e.columns:
                acc.append(sd.get("sign", 1.0) * (df_e[g] - sd["mean"]) / sd["sd"])
        return pd.concat(acc, axis=1).mean(axis=1)

    for tf in ["MYC", "NFE2L2", "SOX10", "PAX8", "HNF4A"]:
        meta[f"TF_{tf}"] = meta["ModelID"].map(expr_all[tf]) if tf in expr_all.columns else 0.0
    meta["EMT_Index"] = meta["ModelID"].map(z_apply(expr_all, protocol["emt_genes_z"]))
    meta["TP53_mut"] = meta["ModelID"].map((mut_dam["TP53"] > 0).astype(float)).fillna(0.0)
    meta["KRAS_hot"] = meta["ModelID"].map((mut_hot["KRAS"] > 0).astype(float)).fillna(0.0)

    extra_covs = [f"Expr_PC{j+1}" for j in range(10)] + ["TF_MYC", "TF_NFE2L2", "TF_SOX10", "TF_PAX8", "TF_HNF4A", "EMT_Index", "TP53_mut", "KRAS_hot"]

    c34_rows = []
    tests = [
        ("C3_Fwd: ALAS1_Expr -> UROD_Dep", "ALAS1", "UROD", "Forward"),
        ("C3_Rev: UROD_Expr -> ALAS1_Dep", "UROD", "ALAS1", "Reverse"),
        ("C4_Fwd: HMGCS1_Expr -> FDPS_Dep", "HMGCS1", "FDPS", "Forward"),
        ("C4_Rev: FDPS_Expr -> HMGCS1_Dep", "FDPS", "HMGCS1", "Reverse"),
        ("C4_Alt_Fwd: SQLE_Expr -> FDPS_Dep", "SQLE", "FDPS", "Forward"),
        ("C4_Alt_Rev: FDPS_Expr -> SQLE_Dep", "FDPS", "SQLE", "Reverse"),
    ]
    for label, xg, yg, direction in tests:
        w = meta.copy()
        w["X"] = w["ModelID"].map(expr_all[xg])
        w["Y_crispr"] = w["ModelID"].map(crispr_all[yg])
        w["Y_cn"] = w["ModelID"].map(cn_all[yg])
        w["Y_expr"] = w["ModelID"].map(expr_all[yg])
        w = w.dropna(subset=["X", "Y_crispr", "Y_cn", "Y_expr"]).copy()
        w["X_std"] = z_std(w["X"])

        X_b, _, idx_b = build_design_matrix(w, "X_std", ["GrowthRate_Mean", "Cas9Efficacy_Mean", "Y_cn", "Y_expr"], lineage_col="OncotreeLineage", min_lineage_n=10)
        mb = fit_ols_hc3(w.loc[idx_b, "Y_crispr"].to_numpy(), X_b, target_col_idx=1)

        X_nomed, _, idx_nm = build_design_matrix(w, "X_std", ["GrowthRate_Mean", "Cas9Efficacy_Mean", "Y_cn"], lineage_col="OncotreeLineage", min_lineage_n=10)
        mnm = fit_ols_hc3(w.loc[idx_nm, "Y_crispr"].to_numpy(), X_nomed, target_col_idx=1)

        X_str, _, idx_s = build_design_matrix(w, "X_std", ["GrowthRate_Mean", "Cas9Efficacy_Mean", "Y_cn", "Y_expr"] + extra_covs, lineage_col="OncotreeLineage", min_lineage_n=10)
        ms = fit_ols_hc3(w.loc[idx_s, "Y_crispr"].to_numpy(), X_str, target_col_idx=1)

        wh = w[w["ModelID"].isin(set(hold_ids))].copy()
        Xh, _, idxh = build_design_matrix(wh, "X_std", ["GrowthRate_Mean", "Cas9Efficacy_Mean", "Y_cn", "Y_expr"] + extra_covs, lineage_col="OncotreeLineage", min_lineage_n=8)
        mh = fit_ols_hc3(wh.loc[idxh, "Y_crispr"].to_numpy(), Xh, target_col_idx=1)

        c34_rows.append({
            "Test": label,
            "Direction": direction,
            "All2D_N": mb["n"],
            "Median_Y_Chronos": float(w["Y_crispr"].median()),
            "Base_M2_beta": mb["beta"],
            "Base_M2_p": mb["p_hc3"],
            "NoYexpr_M2_beta": mnm["beta"],
            "NoYexpr_M2_p": mnm["p_hc3"],
            "PC10_TF_M2_beta": ms["beta"],
            "PC10_TF_M2_p": ms["p_hc3"],
            "Holdout_PC10_TF_N": mh["n"],
            "Holdout_PC10_TF_beta": mh["beta"],
            "Holdout_PC10_TF_p": mh["p_hc3"],
        })

    c34_df = pd.DataFrame(c34_rows)
    c34_df.to_csv(ADV / "c3_c4_asymmetry_and_pc10_stress.csv", index=False)

    print("=== C2 Aneuploidy, 6q & Mediation ===")
    print(c2_df.to_string(index=False))
    print("\n=== C3/C4 Asymmetry & PC10+TF Stress ===")
    print(c34_df.to_string(index=False))


if __name__ == "__main__":
    main()
