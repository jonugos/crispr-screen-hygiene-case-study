"""Independent Computational Review — Step 2:
Incremental Predictive Value of HMGCS1 Beyond Baseline + Culture Variables AND
Predefined Mevalonate-Pathway Signature (Excluding HMGCS1 and FDPS),
Per-Lineage / LOLO Sensitivity, and Full-Denominator Multiplicity Reconstruction.
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

ROOT = Path(__file__).resolve().parents[2]
RAW = ROOT / "data" / "raw"
PROC = ROOT / "data" / "processed"
PART = ROOT / "data" / "partitions"
EXT = ROOT / "data" / "external"
RES = ROOT / "results"
OUT = RES / "audit_c4"
OUT.mkdir(parents=True, exist_ok=True)

sys.path.insert(0, str(ROOT / "src"))
from stats_utils import bh_fdr, build_design_matrix, dersimonian_laird, fit_ols_hc3

SEED = 20261130

# Canonical Reactome Cholesterol Biosynthesis (R-HSA-191273) genes STRICTLY EXCLUDING HMGCS1 and FDPS
MVA_FULL20 = [
    "ACAT2", "HMGCR", "MVK", "PMVK", "MVD", "IDI1", "IDI2", "GGPS1",
    "FDFT1", "SQLE", "LSS", "CYP51A1", "MSMO1", "NSDHL", "HSD17B7", "EBP",
    "SC5D", "DHCR7", "DHCR24", "TM7SF2",
]
MVA_PROX8 = ["ACAT2", "HMGCR", "MVK", "PMVK", "MVD", "IDI1", "IDI2", "GGPS1"]


def clean_cols(df: pd.DataFrame) -> pd.DataFrame:
    out = df.copy()
    out.columns = [str(c).split(" (")[0].strip() for c in out.columns]
    return out.loc[:, ~out.columns.duplicated(keep="first")]


def paired_delta_rmse_boot(y: np.ndarray, p_new: np.ndarray, p_ref: np.ndarray, n_boot: int = 1000, seed: int = SEED) -> dict:
    rng = np.random.default_rng(seed)
    e_new = (y - p_new) ** 2
    e_ref = (y - p_ref) ** 2
    rmse_new = float(np.sqrt(np.mean(e_new)))
    rmse_ref = float(np.sqrt(np.mean(e_ref)))
    delta = rmse_new - rmse_ref  # negative = improvement (lower error)
    n = len(y)
    boots = np.empty(n_boot, dtype=float)
    for b in range(n_boot):
        idx = rng.integers(0, n, size=n)
        boots[b] = np.sqrt(np.mean(e_new[idx])) - np.sqrt(np.mean(e_ref[idx]))
    ci_lo, ci_hi = np.percentile(boots, [2.5, 97.5])
    # Two-sided paired bootstrap p-value
    p_boot = float(2.0 * min(np.mean(boots >= 0.0), np.mean(boots <= 0.0)))
    return {
        "rmse_new": rmse_new,
        "rmse_ref": rmse_ref,
        "delta_rmse": delta,
        "delta_rmse_ci_low": float(ci_lo),
        "delta_rmse_ci_high": float(ci_hi),
        "p_boot_delta_rmse": max(p_boot, 1.0 / (n_boot + 1)),
    }


def main() -> None:
    man = json.loads((PART / "cohort_lock_manifest.json").read_text(encoding="utf-8"))
    model_raw = pd.read_csv(RAW / "Model.csv", low_memory=False)
    cov_all = pd.read_parquet(PROC / "model_covariates.parquet").merge(
        model_raw[["ModelID", "OnboardedMedia", "SerumFreeMedia"]], on="ModelID", how="left"
    )
    crispr_all = clean_cols(pd.read_parquet(PROC / "depmap_crispr_effect.parquet"))
    sanger_all = clean_cols(pd.read_parquet(PROC / "sanger_crispr_effect.parquet"))
    expr_all = clean_cols(pd.read_parquet(PROC / "depmap_expr_tpm_logp1.parquet"))
    cn_all = clean_cols(pd.read_parquet(PROC / "depmap_cn_gene.parquet"))

    exp_ids = man["Exploratory_Broad2D_ModelIDs"]
    hold_ids = man["Holdout_Broad2D_ModelIDs"]
    sang_ids = man["Confirm_Sanger_SCORE_disjoint_ModelIDs"]
    org57_ids = man["Confirm_3D_Organoids_ModelIDs"]
    mixed46_ids = [m for m in org57_ids if m not in set(man["Confirm_Sanger_SCORE_all_ModelIDs"])]

    # Fit z-score parameters strictly on Exploratory_Broad2D
    e_exp = expr_all.loc[exp_ids]
    hm_mu, hm_sd = float(e_exp["HMGCS1"].mean()), float(e_exp["HMGCS1"].std(ddof=1))

    mva20_cols = [g for g in MVA_FULL20 if g in expr_all.columns]
    mva8_cols = [g for g in MVA_PROX8 if g in expr_all.columns]
    mva20_raw = ((expr_all[mva20_cols] - e_exp[mva20_cols].mean()) / e_exp[mva20_cols].std(ddof=1)).mean(axis=1)
    mva8_raw = ((expr_all[mva8_cols] - e_exp[mva8_cols].mean()) / e_exp[mva8_cols].std(ddof=1)).mean(axis=1)
    mva20_mu, mva20_sd = float(mva20_raw.loc[exp_ids].mean()), float(mva20_raw.loc[exp_ids].std(ddof=1))
    mva8_mu, mva8_sd = float(mva8_raw.loc[exp_ids].mean()), float(mva8_raw.loc[exp_ids].std(ddof=1))

    srebf_cols = [g for g in ["SREBF2", "INSIG1", "LDLR"] if g in expr_all.columns]
    srebf_raw = ((expr_all[srebf_cols] - e_exp[srebf_cols].mean()) / e_exp[srebf_cols].std(ddof=1)).mean(axis=1)
    srebf_mu, srebf_sd = float(srebf_raw.loc[exp_ids].mean()), float(srebf_raw.loc[exp_ids].std(ddof=1))

    cov_exp = cov_all[cov_all["ModelID"].isin(set(exp_ids))]
    gr_med = float(cov_exp["GrowthRate_Mean"].median())
    eff_med = float(cov_exp["Cas9Efficacy_Mean"].median())
    lin_keep = set(cov_exp["OncotreeLineage"].value_counts()[lambda s: s >= 10].index)
    med_raw_exp = cov_exp["OnboardedMedia"].fillna("Unknown")
    med_keep = set(med_raw_exp.value_counts()[lambda s: s >= 10].index)

    sanger_gr = pd.read_csv(RAW / "sanger_growth_rate.csv")
    sanger_gr = sanger_gr.rename(columns={sanger_gr.columns[0]: "ModelID", "ky": "Sanger_GrowthRate"})

    def prep_cohort(ids: list[str], dep_df: pd.DataFrame, is_sanger: bool = False) -> pd.DataFrame:
        d = cov_all[cov_all["ModelID"].isin(set(ids))].copy()
        if is_sanger:
            d = d.merge(sanger_gr[["ModelID", "Sanger_GrowthRate"]], on="ModelID", how="left")
            d["GR"] = d["Sanger_GrowthRate"].fillna(d["GrowthRate_Mean"]).fillna(gr_med)
        else:
            d["GR"] = d["GrowthRate_Mean"].fillna(gr_med)
        d["CE"] = d["Cas9Efficacy_Mean"].fillna(eff_med)
        d["Y"] = d["ModelID"].map(dep_df["FDPS"])
        d["HMGCS1_z"] = (d["ModelID"].map(expr_all["HMGCS1"]) - hm_mu) / hm_sd
        d["MVA20_z"] = (d["ModelID"].map(mva20_raw) - mva20_mu) / mva20_sd
        d["MVA8_z"] = (d["ModelID"].map(mva8_raw) - mva8_mu) / mva8_sd
        d["SREBF_z"] = (d["ModelID"].map(srebf_raw) - srebf_mu) / srebf_sd
        d["FDPS_CN"] = d["ModelID"].map(cn_all["FDPS"])
        d["FDPS_Expr"] = d["ModelID"].map(expr_all["FDPS"])
        d["Lin"] = d["OncotreeLineage"].fillna("Other").where(d["OncotreeLineage"].isin(lin_keep), "Other")
        d["GP"] = d["GrowthPattern"].fillna("Unknown").where(d["GrowthPattern"].isin(["Adherent", "Suspension"]), "Mixed_or_Unknown")
        m_s = d["OnboardedMedia"].fillna("Unknown")
        d["Med"] = m_s.where(m_s.isin(med_keep), "Other_Media")
        d["SerumFree"] = (d["SerumFreeMedia"].astype(str).str.upper() == "TRUE").astype(float)
        return d.dropna(subset=["Y", "HMGCS1_z", "MVA20_z", "MVA8_z", "FDPS_CN", "FDPS_Expr", "GR"]).reset_index(drop=True)

    d_exp = prep_cohort(exp_ids, crispr_all, False)
    d_hold = prep_cohort(hold_ids, crispr_all, False)
    d_sang = prep_cohort(sang_ids, sanger_all, True)
    d_mix46 = prep_cohort(mixed46_ids, crispr_all, False)

    all_cat = pd.get_dummies(
        pd.concat([d_exp[["Lin", "GP", "Med"]], d_hold[["Lin", "GP", "Med"]], d_sang[["Lin", "GP", "Med"]], d_mix46[["Lin", "GP", "Med"]]], ignore_index=True),
        drop_first=True, dtype=float,
    )
    n0 = len(d_exp)
    n1 = n0 + len(d_hold)
    n2 = n1 + len(d_sang)
    cat_map = {
        "Exploratory_Broad2D": (d_exp, all_cat.iloc[:n0].reset_index(drop=True)),
        "Holdout_Broad2D": (d_hold, all_cat.iloc[n0:n1].reset_index(drop=True)),
        "Confirm_Sanger_Disjoint": (d_sang, all_cat.iloc[n1:n2].reset_index(drop=True)),
        "Deduplicated_Mixed2D_46": (d_mix46, all_cat.iloc[n2:].reset_index(drop=True)),
    }

    # Drop dummy columns that have zero variance in Exploratory_Broad2D to prevent extrapolation noise
    cat_exp = cat_map["Exploratory_Broad2D"][1]
    keep_cat_cols = [c for c in cat_exp.columns if cat_exp[c].std() > 0]
    for k in cat_map:
        cat_map[k] = (cat_map[k][0], cat_map[k][1][keep_cat_cols])

    # Fit nested models strictly on Exploratory_Broad2D and evaluate OOS on Holdout, Sanger, Mixed46, & Pooled OOS (Holdout+Sanger+Mixed46)
    models = {
        "M0_Base_NoTarget": ["GR", "CE", "SerumFree"],
        "M1_Base_plus_HMGCS1": ["GR", "CE", "SerumFree", "HMGCS1_z"],
        "M2_Base_plus_MVA20": ["GR", "CE", "SerumFree", "MVA20_z"],
        "M3_Base_plus_MVA20_and_HMGCS1": ["GR", "CE", "SerumFree", "MVA20_z", "HMGCS1_z"],
        "M4_Base_plus_MVA8": ["GR", "CE", "SerumFree", "MVA8_z"],
        "M5_Base_plus_MVA8_and_HMGCS1": ["GR", "CE", "SerumFree", "MVA8_z", "HMGCS1_z"],
        "M6_Base_plus_SREBF2_and_HMGCS1": ["GR", "CE", "SerumFree", "SREBF_z", "HMGCS1_z"],
        "M0b_Base_plus_FDPS_CN_Expr": ["GR", "CE", "SerumFree", "FDPS_CN", "FDPS_Expr"],
        "M1b_BaseCNExpr_plus_HMGCS1": ["GR", "CE", "SerumFree", "FDPS_CN", "FDPS_Expr", "HMGCS1_z"],
        "M2b_BaseCNExpr_plus_MVA20": ["GR", "CE", "SerumFree", "FDPS_CN", "FDPS_Expr", "MVA20_z"],
        "M3b_BaseCNExpr_plus_MVA20_HMGCS1": ["GR", "CE", "SerumFree", "FDPS_CN", "FDPS_Expr", "MVA20_z", "HMGCS1_z"],
    }

    preds: dict[str, dict[str, np.ndarray]] = {m: {} for m in models}
    y_exp = d_exp["Y"].to_numpy()
    for mname, num_cols in models.items():
        Xtr = np.hstack([np.ones((len(d_exp), 1)), d_exp[num_cols].to_numpy(dtype=float), cat_map["Exploratory_Broad2D"][1].to_numpy()])
        beta, _, _, _ = np.linalg.lstsq(Xtr, y_exp, rcond=None)
        for cname, (dc, cc) in cat_map.items():
            Xc = np.hstack([np.ones((len(dc), 1)), dc[num_cols].to_numpy(dtype=float), cc.to_numpy()])
            preds[mname][cname] = Xc @ beta

    # Build OOS table comparing each model against M0 and against pathway-only baselines
    oos_rows = []
    # Also construct Pooled_External_OOS = Holdout + Sanger_Disjoint + Mixed46
    pooled_y = np.concatenate([cat_map[k][0]["Y"].to_numpy() for k in ["Holdout_Broad2D", "Confirm_Sanger_Disjoint", "Deduplicated_Mixed2D_46"]])
    pooled_preds = {m: np.concatenate([preds[m][k] for k in ["Holdout_Broad2D", "Confirm_Sanger_Disjoint", "Deduplicated_Mixed2D_46"]]) for m in models}

    eval_cohorts = list(cat_map.keys()) + ["Pooled_OOS_Holdout_Sanger_Mix46"]
    comparisons = [
        ("M1_Base_plus_HMGCS1", "M0_Base_NoTarget", "Add HMGCS1 to Baseline+Culture"),
        ("M2_Base_plus_MVA20", "M0_Base_NoTarget", "Add MVA20(excl.HMGCS1/FDPS) to Baseline+Culture"),
        ("M3_Base_plus_MVA20_and_HMGCS1", "M2_Base_plus_MVA20", "Add HMGCS1 beyond MVA20 + Baseline+Culture"),
        ("M5_Base_plus_MVA8_and_HMGCS1", "M4_Base_plus_MVA8", "Add HMGCS1 beyond MVA8_Proximal + Baseline+Culture"),
        ("M1b_BaseCNExpr_plus_HMGCS1", "M0b_Base_plus_FDPS_CN_Expr", "Add HMGCS1 to Baseline+Culture+FDPS_CN/Expr"),
        ("M2b_BaseCNExpr_plus_MVA20", "M0b_Base_plus_FDPS_CN_Expr", "Add MVA20 to Baseline+Culture+FDPS_CN/Expr"),
        ("M3b_BaseCNExpr_plus_MVA20_HMGCS1", "M2b_BaseCNExpr_plus_MVA20", "Add HMGCS1 beyond MVA20 + Baseline+Culture+FDPS_CN/Expr"),
    ]

    for m_new, m_ref, desc in comparisons:
        for cname in eval_cohorts:
            yc = pooled_y if cname.startswith("Pooled") else cat_map[cname][0]["Y"].to_numpy()
            pn = pooled_preds[m_new] if cname.startswith("Pooled") else preds[m_new][cname]
            pr = pooled_preds[m_ref] if cname.startswith("Pooled") else preds[m_ref][cname]
            res_b = paired_delta_rmse_boot(yc, pn, pr, n_boot=1000, seed=SEED)
            r2_new = float(1.0 - np.sum((yc - pn) ** 2) / np.sum((yc - np.mean(yc)) ** 2))
            r2_ref = float(1.0 - np.sum((yc - pr) ** 2) / np.sum((yc - np.mean(yc)) ** 2))
            mae_new = float(np.mean(np.abs(yc - pn)))
            mae_ref = float(np.mean(np.abs(yc - pr)))
            oos_rows.append({
                "Comparison": desc,
                "Model_New": m_new,
                "Model_Ref": m_ref,
                "Cohort": cname,
                "N": len(yc),
                "RMSE_Ref": res_b["rmse_ref"],
                "RMSE_New": res_b["rmse_new"],
                "Delta_RMSE": res_b["delta_rmse"],
                "Delta_RMSE_CI95_low": res_b["delta_rmse_ci_low"],
                "Delta_RMSE_CI95_high": res_b["delta_rmse_ci_high"],
                "p_boot_Delta_RMSE": res_b["p_boot_delta_rmse"],
                "MAE_Ref": mae_ref,
                "MAE_New": mae_new,
                "R2_Ref": r2_ref,
                "R2_New": r2_new,
            })

    # Also fit within-cohort joint OLS (HC3) on each cohort separately for exact partial beta(HMGCS1 | MVA20) + 95% CI
    joint_rows = []
    for cname in ["Exploratory_Broad2D", "Holdout_Broad2D", "Confirm_Sanger_Disjoint", "Deduplicated_Mixed2D_46"]:
        dc = cat_map[cname][0].copy()
        min_ln = 10 if cname == "Exploratory_Broad2D" else (5 if "46" in cname else 8)
        for spec_lbl, covs in [
            ("BaseCulture_HMGCS1_alone", ["GR", "CE", "SerumFree", "FDPS_CN", "FDPS_Expr"]),
            ("BaseCulture_HMGCS1_given_MVA20", ["MVA20_z", "GR", "CE", "SerumFree", "FDPS_CN", "FDPS_Expr"]),
            ("BaseCulture_HMGCS1_given_MVA8", ["MVA8_z", "GR", "CE", "SerumFree", "FDPS_CN", "FDPS_Expr"]),
            ("BaseCulture_HMGCS1_given_SREBF2", ["SREBF_z", "GR", "CE", "SerumFree", "FDPS_CN", "FDPS_Expr"]),
        ]:
            # Include GrowthPattern dummy if varied
            dc2 = dc.copy()
            covs_use = list(covs)
            for c_chk in ["SerumFree", "CE"]:
                if dc2[c_chk].std() < 1e-8 and c_chk in covs_use:
                    covs_use.remove(c_chk)
            X, _, idx = build_design_matrix(dc2, "HMGCS1_z", covs_use, lineage_col="Lin", min_lineage_n=min_ln)
            fit_h = fit_ols_hc3(dc2.loc[idx, "Y"].to_numpy(), X, target_col_idx=1)
            t_crit = float(stats.t.ppf(0.975, df=fit_h["df_resid"]))
            joint_rows.append({
                "Cohort": cname,
                "Model": spec_lbl,
                "N": fit_h["n"],
                "df": fit_h["df_resid"],
                "beta_HMGCS1_ExpSD": fit_h["beta"],
                "se_hc3": fit_h["se_hc3"],
                "CI95_low": fit_h["beta"] - t_crit * fit_h["se_hc3"],
                "CI95_high": fit_h["beta"] + t_crit * fit_h["se_hc3"],
                "p_HMGCS1": fit_h["p_hc3"],
                "beta_PathwayCov": fit_ols_hc3(dc2.loc[idx, "Y"].to_numpy(), X, target_col_idx=2)["beta"] if "given_" in spec_lbl else np.nan,
                "p_PathwayCov": fit_ols_hc3(dc2.loc[idx, "Y"].to_numpy(), X, target_col_idx=2)["p_hc3"] if "given_" in spec_lbl else np.nan,
            })

    oos_df = pd.DataFrame(oos_rows)
    joint_df = pd.DataFrame(joint_rows)
    oos_df.to_csv(OUT / "incremental_predictive_value_oos.csv", index=False)
    joint_df.to_csv(OUT / "joint_mva_partial_effects.csv", index=False)

    print("=== Joint Conditional OLS (HMGCS1 | MVA20 / MVA8 / SREBF2, Exp-SD) ===")
    print(joint_df[["Cohort", "Model", "N", "beta_HMGCS1_ExpSD", "CI95_low", "CI95_high", "p_HMGCS1", "beta_PathwayCov", "p_PathwayCov"]].to_string(index=False))

    print("\n=== Out-of-Sample Incremental RMSE (Trained Strictly on Exploratory_Broad2D N=567) ===")
    print(oos_df[oos_df["Cohort"].isin(["Holdout_Broad2D", "Confirm_Sanger_Disjoint", "Pooled_OOS_Holdout_Sanger_Mix46"])][["Comparison", "Cohort", "N", "RMSE_Ref", "RMSE_New", "Delta_RMSE", "Delta_RMSE_CI95_low", "Delta_RMSE_CI95_high", "p_boot_Delta_RMSE", "R2_Ref", "R2_New"]].to_string(index=False))

    # =========================================================================
    # 2.2 Per-Lineage Slopes & Leave-One-Lineage-Out (Marginal + Conditional)
    # =========================================================================
    print("\n[STEP 2.2] Computing per-lineage slopes & Leave-One-Lineage-Out jackknife...")
    all_2d = pd.concat([d_exp, d_hold, d_sang.assign(Y=d_sang["ModelID"].map(crispr_all["FDPS"]))], ignore_index=True).dropna(subset=["Y"])
    lin_rows = []
    for lin, grp in all_2d.groupby("OncotreeLineage"):
        if len(grp) < 12 or grp["HMGCS1_z"].std() < 1e-6:
            continue
        Xm, _, idxm = build_design_matrix(grp, "HMGCS1_z", ["GR", "CE", "FDPS_CN", "FDPS_Expr"], None)
        mm = fit_ols_hc3(grp.loc[idxm, "Y"].to_numpy(), Xm, 1)
        tm = float(stats.t.ppf(0.975, df=mm["df_resid"]))
        Xc, _, idxc = build_design_matrix(grp, "HMGCS1_z", ["MVA20_z", "GR", "CE", "FDPS_CN", "FDPS_Expr"], None)
        mc = fit_ols_hc3(grp.loc[idxc, "Y"].to_numpy(), Xc, 1)
        tc = float(stats.t.ppf(0.975, df=mc["df_resid"]))
        lin_rows.append({
            "Analysis": "Per_Lineage",
            "Lineage": lin,
            "N": len(grp),
            "Marg_beta": mm["beta"], "Marg_se": mm["se_hc3"],
            "Marg_CI_lo": mm["beta"] - tm * mm["se_hc3"], "Marg_CI_hi": mm["beta"] + tm * mm["se_hc3"],
            "Marg_p": mm["p_hc3"],
            "Cond_MVA20_beta": mc["beta"], "Cond_MVA20_se": mc["se_hc3"],
            "Cond_MVA20_CI_lo": mc["beta"] - tc * mc["se_hc3"], "Cond_MVA20_CI_hi": mc["beta"] + tc * mc["se_hc3"],
            "Cond_MVA20_p": mc["p_hc3"],
        })

    # Add DerSimonian-Laird summary row + LOLO across lineages with n >= 15
    lin_df = pd.DataFrame(lin_rows)
    re_marg = dersimonian_laird(lin_df["Marg_beta"].to_numpy(), lin_df["Marg_se"].to_numpy())
    re_cond = dersimonian_laird(lin_df["Cond_MVA20_beta"].to_numpy(), lin_df["Cond_MVA20_se"].to_numpy())
    lolo_rows = []
    for omit_lin in lin_df.loc[lin_df["N"] >= 15, "Lineage"]:
        sub = all_2d[all_2d["OncotreeLineage"] != omit_lin].copy()
        Xm, _, idxm = build_design_matrix(sub, "HMGCS1_z", ["GR", "CE", "FDPS_CN", "FDPS_Expr"], "OncotreeLineage", 10)
        mm = fit_ols_hc3(sub.loc[idxm, "Y"].to_numpy(), Xm, 1)
        Xc, _, idxc = build_design_matrix(sub, "HMGCS1_z", ["MVA20_z", "GR", "CE", "FDPS_CN", "FDPS_Expr"], "OncotreeLineage", 10)
        mc = fit_ols_hc3(sub.loc[idxc, "Y"].to_numpy(), Xc, 1)
        lolo_rows.append({
            "Analysis": "LOLO_Omitted",
            "Lineage": omit_lin,
            "N": mm["n"],
            "Marg_beta": mm["beta"], "Marg_se": mm["se_hc3"],
            "Marg_CI_lo": mm["beta"] - 1.96 * mm["se_hc3"], "Marg_CI_hi": mm["beta"] + 1.96 * mm["se_hc3"],
            "Marg_p": mm["p_hc3"],
            "Cond_MVA20_beta": mc["beta"], "Cond_MVA20_se": mc["se_hc3"],
            "Cond_MVA20_CI_lo": mc["beta"] - 1.96 * mc["se_hc3"], "Cond_MVA20_CI_hi": mc["beta"] + 1.96 * mc["se_hc3"],
            "Cond_MVA20_p": mc["p_hc3"],
        })
    lolo_all_df = pd.concat([lin_df, pd.DataFrame(lolo_rows)], ignore_index=True)
    lolo_all_df.to_csv(OUT / "lineage_slopes_and_lolo.csv", index=False)
    print(f"Lineage RE (k={re_marg['k']}): Marginal mu={re_marg['mu_re']:+.4f} (p={re_marg['p_re']:.2e}, I2={re_marg['I2']:.1f}%) | Cond|MVA20 mu={re_cond['mu_re']:+.4f} (p={re_cond['p_re']:.2e}, I2={re_cond['I2']:.1f}%)")
    print(f"LOLO worst p: Marginal max_p={pd.DataFrame(lolo_rows)['Marg_p'].max():.2e} | Cond|MVA20 max_p={pd.DataFrame(lolo_rows)['Cond_MVA20_p'].max():.2e}")

    # =========================================================================
    # 2.3 Full-Denominator Multiplicity Reconstruction (NO |r|>=0.14 truncation)
    # =========================================================================
    print("\n[STEP 2.3] Reconstructing exact Reactome 76,925-pair & Genome-Wide multiplicity...")
    pathways = json.loads((EXT / "reactome_metabolism_pathways.json").read_text(encoding="utf-8"))
    common_genes = set(expr_all.columns) & set(crispr_all.columns) & set(cn_all.columns)
    seen_pairs = {("UGDH", "UXS1"), ("SLC34A2", "XPR1"), ("SLC7A11", "SEPHS2"), ("CDS1", "CDS2")}
    pair_to_pw = {}
    for pw_name, genes in pathways.items():
        gs = [g for g in genes if g in common_genes]
        if len(gs) < 2 or len(gs) > 80:
            continue
        for g1 in gs:
            for g2 in gs:
                if g1 != g2 and (g1, g2) not in seen_pairs and (g1, g2) not in pair_to_pw:
                    pair_to_pw[(g1, g2)] = pw_name

    # Exact Exploratory residualization matrix (matching 02_exploratory_discovery.py line 495)
    counts_exp = d_exp["OncotreeLineage"].value_counts()
    lin_c_exp = d_exp["OncotreeLineage"].where(d_exp["OncotreeLineage"].map(counts_exp) >= 10, "Other")
    Z0 = np.hstack([
        np.ones((len(d_exp), 1)),
        d_exp[["GR", "CE"]].to_numpy(dtype=float),
        pd.get_dummies(lin_c_exp, drop_first=True, dtype=float).to_numpy(dtype=float),
    ])
    Q0, _ = np.linalg.qr(Z0, mode="reduced")
    df_dof0 = len(d_exp) - Q0.shape[1] - 2
    all_pw_genes = sorted({g for pair in pair_to_pw for g in pair})
    E_pw = expr_all.loc[d_exp["ModelID"], all_pw_genes].to_numpy(dtype=float)
    C_pw = crispr_all.loc[d_exp["ModelID"], all_pw_genes].to_numpy(dtype=float)
    med_chronos = dict(zip(all_pw_genes, np.nanmedian(C_pw, axis=0)))

    def norm_res(M: np.ndarray) -> np.ndarray:
        M = np.nan_to_num(M, nan=0.0)
        R = M - Q0 @ (Q0.T @ M)
        nrms = np.linalg.norm(R, axis=0, keepdims=True)
        return R / np.where(nrms < 1e-8, 1.0, nrms)

    E_res = norm_res(E_pw)
    C_res = norm_res(C_pw)
    g2i = {g: i for i, g in enumerate(all_pw_genes)}

    idx1_all = np.array([g2i[g1] for (g1, _) in pair_to_pw], dtype=int)
    idx2_all = np.array([g2i[g2] for (_, g2) in pair_to_pw], dtype=int)
    # Vectorized exact dot product for ALL 76,925 Reactome pairs (unfiltered vs med>=-0.60)
    r_all_pairs = np.sum(E_res[:, idx1_all] * C_res[:, idx2_all], axis=0)
    t_all_pairs = r_all_pairs * np.sqrt(df_dof0 / np.maximum(1.0 - r_all_pairs ** 2, 1e-8))
    p_all_pairs = 2.0 * stats.t.sf(np.abs(t_all_pairs), df=df_dof0)
    keep_nonpan = np.array([med_chronos[g2] >= -0.60 for (_, g2) in pair_to_pw], dtype=bool)
    p_nonpan = p_all_pairs[keep_nonpan]

    q_bh_all_76k = bh_fdr(p_all_pairs)
    q_bh_nonpan = bh_fdr(p_nonpan)

    pair_keys = list(pair_to_pw.keys())
    hm_idx = pair_keys.index(("HMGCS1", "FDPS"))
    hm_nonpan_pos = int(np.sum(keep_nonpan[:hm_idx]))
    n_truncated_014 = int(np.sum(np.abs(r_all_pairs[keep_nonpan]) >= 0.14))

    # Full-genome 19,193-gene rank against FDPS (with & without culture vars)
    Z_gw = np.hstack([
        np.ones((len(d_exp), 1)),
        d_exp[["GR", "CE", "SerumFree", "FDPS_CN", "FDPS_Expr"]].to_numpy(dtype=float),
        cat_map["Exploratory_Broad2D"][1].to_numpy(dtype=float),
    ])
    Q_gw, _ = np.linalg.qr(Z_gw, mode="reduced")
    y_gw = d_exp["Y"].to_numpy(dtype=float)
    y_gw = (y_gw - Q_gw @ (Q_gw.T @ y_gw))
    y_gw = y_gw / np.linalg.norm(y_gw)
    E_gw = expr_all.loc[d_exp["ModelID"]].to_numpy(dtype=float)
    E_gw_res = E_gw - Q_gw @ (Q_gw.T @ E_gw)
    nrms_gw = np.linalg.norm(E_gw_res, axis=0)
    r_gw = np.where(nrms_gw > 1e-8, (E_gw_res.T @ y_gw) / np.maximum(nrms_gw, 1e-8), 0.0)
    df_gw = len(d_exp) - Q_gw.shape[1] - 2
    p_gw = 2.0 * stats.t.sf(np.abs(r_gw * np.sqrt(df_gw / np.maximum(1.0 - r_gw ** 2, 1e-8))), df=df_gw)
    q_gw = bh_fdr(p_gw)
    gw_df = pd.DataFrame({
        "Gene": expr_all.columns,
        "Partial_r_FDPS_CultureAdj": r_gw,
        "p_value": p_gw,
        "q_BH_GenomeWide_19193": q_gw,
        "In_MVA_Full20": [g in set(MVA_FULL20) for g in expr_all.columns],
    }).sort_values("Partial_r_FDPS_CultureAdj").reset_index(drop=True)
    gw_df["Rank_Negative"] = gw_df.index + 1
    gw_df.head(50).to_csv(OUT / "fdps_genomewide_predictors_top50.csv", index=False)

    hm_gw = gw_df[gw_df["Gene"] == "HMGCS1"].iloc[0]
    mult_audit = {
        "original_claimed_exploratory_BH_denominator": 251,
        "original_HMGCS1_FDPS_q_BH_global_saved": 1.463765e-5,
        "reactome_scan_total_unique_pairs": len(pair_to_pw),
        "reactome_scan_pairs_passing_med_gt_neg060": int(keep_nonpan.sum()),
        "reactome_scan_truncated_r_ge_014_count": n_truncated_014,
        "HMGCS1_FDPS_fast_partial_r_scan": float(r_all_pairs[hm_idx]),
        "HMGCS1_FDPS_fast_p_scan": float(p_all_pairs[hm_idx]),
        "HMGCS1_FDPS_Bonferroni_over_nonpan": float(min(1.0, p_all_pairs[hm_idx] * keep_nonpan.sum())),
        "HMGCS1_FDPS_Bonferroni_over_all_76925": float(min(1.0, p_all_pairs[hm_idx] * len(pair_to_pw))),
        "HMGCS1_FDPS_true_BH_q_over_nonpan": float(q_bh_nonpan[hm_nonpan_pos]),
        "HMGCS1_FDPS_true_BH_q_over_all_76925": float(q_bh_all_76k[hm_idx]),
        "genomewide_expr_genes_tested_against_FDPS": int(len(gw_df)),
        "HMGCS1_genomewide_rank_negative_with_culture": int(hm_gw["Rank_Negative"]),
        "HMGCS1_genomewide_partial_r_with_culture": float(hm_gw["Partial_r_FDPS_CultureAdj"]),
        "HMGCS1_genomewide_p_with_culture": float(hm_gw["p_value"]),
        "HMGCS1_genomewide_BH_q_19193": float(hm_gw["q_BH_GenomeWide_19193"]),
        "note_curated_vs_posthoc": "HMGCS1 and FDPS appeared 0 times in results/hypothesis_catalogue_108.csv (10:11:48Z) and l2_curated; surfaced post-hoc from R-HSA-2426168 (SREBP) scan at 10:28:22Z.",
    }
    (OUT / "multiplicity_and_selection_audit.json").write_text(json.dumps(mult_audit, indent=2), encoding="utf-8")
    print("\n=== Full Multiplicity Audit ===")
    print(json.dumps(mult_audit, indent=2))


if __name__ == "__main__":
    main()
