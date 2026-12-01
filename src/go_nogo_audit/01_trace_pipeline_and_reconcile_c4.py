"""Go/No-Go Audit Step 1:
1. Build exact Before-vs-After trace for the shared pipeline fix (57 mislabeled 2DS lines ->
   41 strictly disjoint Mixed/Unknown 2DS; 244 Sanger -> 240 strictly disjoint Sanger;
   corrected ValOnly3_RE meta-analysis with zero donor/derivative/model overlap).
2. Reconcile the 106 planned vs 96 analyzed Unused_DEMETER2_RNAi models in the C4 audit
   and run the N=105 sensitivity check omitting FDPS_CN.
3. Verify AchillesSummary.csv FDPS whole-model Pearson r (0.390-0.433) vs HMGCS1 feature0 rank.
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import requests
from scipy import stats

ROOT = Path(__file__).resolve().parents[2]
RAW = ROOT / "data" / "raw"
PROC = ROOT / "data" / "processed"
EXT = ROOT / "data" / "external"
RES = ROOT / "results"
OUT = RES / "go_nogo_audit"
SNAP = OUT / "legacy_snapshots"
OUT.mkdir(parents=True, exist_ok=True)

sys.path.insert(0, str(ROOT / "src"))
from pipeline_hygiene import build_attrition_record
from stats_utils import build_design_matrix, fit_huber_irls, fit_ols_hc3


def clean_cols(df: pd.DataFrame) -> pd.DataFrame:
    out = df.copy()
    out.columns = [str(c).split(" (")[0].strip() for c in out.columns]
    return out.loc[:, ~out.columns.duplicated(keep="first")]


def trace_shared_pipeline() -> pd.DataFrame:
    leg_rep = pd.read_csv(SNAP / "legacy_confirmatory_functional_replication.csv")
    new_rep = pd.read_csv(RES / "confirmatory_functional_replication.csv")
    leg_meta = pd.read_csv(SNAP / "legacy_cross_cohort_meta_analysis.csv")
    new_meta = pd.read_csv(RES / "adversarial" / "cross_cohort_meta_analysis.csv")

    focus = [
        ("C1_PKA_SignalingTrap", "PRKACA_Expr", "PRKAR1A"),
        ("C1_PKA_SignalingTrap", "PKA_Flux_Composite", "PRKAR1A"),
        ("C2_6p21_HLA_TUBB4B", "Loss_6p21_3_NegCN", "TUBB4B"),
        ("C2_6p21_HLA_TUBB4B", "Loss_HLA_ABC_NegCN", "TUBB4B"),
        ("C2_6p21_HLA_TUBB4B", "Neg_TUBB_Expr", "TUBB4B"),
        ("C3_Porphyrin_ALAS1_UROD", "ALAS1_Expr", "UROD"),
        ("C4_Mevalonate_SQLE_FDPS", "HMGCS1_Expr", "FDPS"),
        ("C4_Mevalonate_SQLE_FDPS", "SQLE_Expr", "FDPS"),
        ("C5_Dolichol_ALG1_MPDU1", "ALG1_Expr", "MPDU1"),
    ]

    rows = []
    for prog, px, py in focus:
        # 1. Sanger Disjoint 244 -> StrictDisjoint 240
        ls = leg_rep[(leg_rep["Cohort"] == "Confirm_Sanger_Disjoint") & (leg_rep["Predictor_X"] == px) & (leg_rep["Target_Y"] == py)].iloc[0]
        ns = new_rep[(new_rep["Cohort"] == "Confirm_Sanger_StrictDisjoint") & (new_rep["Predictor_X"] == px) & (new_rep["Target_Y"] == py)].iloc[0]
        rows.append({
            "Comparison": "Sanger_Disjoint (244 -> 240 Strict Donor/Deriv Disjoint)",
            "Program": prog, "Predictor_X": px, "Target_Y": py,
            "Legacy_Cohort": "Confirm_Sanger_Disjoint", "Legacy_N": int(ls["N"]),
            "Legacy_Beta": float(ls["M2_beta"]), "Legacy_p": float(ls["M2_p"]),
            "Corrected_Cohort": "Confirm_Sanger_StrictDisjoint", "Corrected_N": int(ns["N"]),
            "Corrected_Beta": float(ns["M2_beta"]), "Corrected_p": float(ns["M2_p"]),
            "Corrected_Beta_ExpSD": float(ns["M2_beta_ExpSD"]),
            "Delta_Beta": float(ns["M2_beta"] - ls["M2_beta"]),
        })

        # 2. Misclassified "3D Organoids" 57 -> Reclassified Mixed/Unknown 2DS Disjoint 41
        l3 = leg_rep[(leg_rep["Cohort"] == "Confirm_3D_Organoids") & (leg_rep["Predictor_X"] == px) & (leg_rep["Target_Y"] == py)].iloc[0]
        n3 = new_rep[(new_rep["Cohort"] == "Confirm_MixedUnknown_2DS_Disjoint") & (new_rep["Predictor_X"] == px) & (new_rep["Target_Y"] == py)].iloc[0]
        rows.append({
            "Comparison": "Mislabeled_3D_57 -> Reclassified_MixedUnknown_2DS_41",
            "Program": prog, "Predictor_X": px, "Target_Y": py,
            "Legacy_Cohort": "Confirm_3D_Organoids (mislabeled 2DS)", "Legacy_N": int(l3["N"]),
            "Legacy_Beta": float(l3["M2_beta"]), "Legacy_p": float(l3["M2_p"]),
            "Corrected_Cohort": "Confirm_MixedUnknown_2DS_Disjoint", "Corrected_N": int(n3["N"]),
            "Corrected_Beta": float(n3["M2_beta"]), "Corrected_p": float(n3["M2_p"]),
            "Corrected_Beta_ExpSD": float(n3["M2_beta_ExpSD"]),
            "Delta_Beta": float(n3["M2_beta"] - l3["M2_beta"]),
        })

        # 3. Validation RE meta-analysis
        lm = leg_meta[(leg_meta["Predictor_X"] == px) & (leg_meta["Target_Y"] == py)].iloc[0]
        nm = new_meta[(new_meta["Predictor_X"] == px) & (new_meta["Target_Y"] == py)].iloc[0]
        rows.append({
            "Comparison": "ValOnly3_RE_Meta (Deduplicated Strictly Disjoint 2D)",
            "Program": prog, "Predictor_X": px, "Target_Y": py,
            "Legacy_Cohort": "Holdout+Sanger244+Mislabeled57", "Legacy_N": 238 + 244 + 57,
            "Legacy_Beta": float(lm["ValOnly3_RE_beta"]), "Legacy_p": float(lm["ValOnly3_RE_p"]),
            "Corrected_Cohort": "Holdout238+Sanger240+Mixed2DS_41", "Corrected_N": 238 + 240 + 41,
            "Corrected_Beta": float(nm["ValOnly3_RE_beta"]), "Corrected_p": float(nm["ValOnly3_RE_p"]),
            "Corrected_Beta_ExpSD": np.nan,
            "Delta_Beta": float(nm["ValOnly3_RE_beta"] - lm["ValOnly3_RE_beta"]),
        })

    df_trace = pd.DataFrame(rows)
    df_trace.to_csv(OUT / "shared_pipeline_before_after_trace.csv", index=False)
    print(f"[OK] Saved shared_pipeline_before_after_trace.csv ({len(df_trace)} rows)")
    return df_trace


def reconcile_c4_rnai_106_vs_96() -> tuple[pd.DataFrame, pd.DataFrame]:
    proto = json.loads((RES / "audit_c4" / "frozen_unused_cohort_protocol.json").read_text(encoding="utf-8"))
    d2_sec = proto["cohorts"]["Secondary_Unused_DEMETER2_RNAi"]
    mids = d2_sec["model_ids"]
    ccles = d2_sec["ccle_ids"]
    d2_fdps = pd.read_csv(EXT / "demeter2_unused106_fdps.csv").set_index("CCLE_ID")["FDPS_D2"]

    model_df = pd.read_csv(RAW / "Model.csv", low_memory=False)
    expr_all = clean_cols(pd.read_parquet(PROC / "depmap_expr_tpm_logp1.parquet"))
    cn_all = clean_cols(pd.read_parquet(PROC / "depmap_cn_gene.parquet"))
    cov_all = pd.read_parquet(PROC / "model_covariates.parquet")

    mva20_genes = proto["exposure_and_pathway_definitions"]["pathway_signature_excl_HMGCS1_FDPS"]

    rec = pd.DataFrame({"ModelID": mids, "CCLE_ID": ccles}).merge(
        model_df[["ModelID", "CellLineName", "PatientID", "OncotreeLineage"]], on="ModelID", how="left"
    )
    rec["In_Frozen_Protocol_106"] = True
    rec["Has_FDPS_D2_Dep"] = rec["CCLE_ID"].isin(d2_fdps.index)
    rec["Has_Broad_Expr"] = rec["ModelID"].isin(expr_all.index)
    rec["Has_OmicsCNGene_Row"] = rec["ModelID"].isin(cn_all.index)
    rec["Has_FDPS_CN"] = rec["ModelID"].map(lambda m: (m in cn_all.index) and pd.notna(cn_all.loc[m, "FDPS"]))
    rec["Exclusion_Reason"] = np.where(
        ~rec["Has_FDPS_D2_Dep"],
        "Missing non-null FDPS score in D2_combined_gene_dep_scores.csv (1 model)",
        np.where(
            ~rec["Has_FDPS_CN"],
            "Model absent from OmicsCNGene.csv / FDPS_CN missing (9 models)",
            "Included_N96_Primary",
        ),
    )
    rec.to_csv(OUT / "rnai_106_vs_96_reconciliation.csv", index=False)

    # Check conservation assertion via build_attrition_record
    n_miss_y = int((~rec["Has_FDPS_D2_Dep"]).sum())
    n_miss_cn = int((rec["Has_FDPS_D2_Dep"] & ~rec["Has_FDPS_CN"]).sum())
    n_96 = int((rec["Has_FDPS_D2_Dep"] & rec["Has_FDPS_CN"]).sum())
    attr = build_attrition_record(
        cohort="Unused_DEMETER2_RNAi",
        test_name="C4_HMGCS1->FDPS_shRNA",
        n_raw_matrix=712,
        n_partition_assigned=len(rec),
        n_missing_y=n_miss_y,
        n_missing_x=0,
        n_missing_cn_or_cov=n_miss_cn,
        n_analyzed=n_96,
        notes="1 missing D2 FDPS + 9 missing OmicsCNGene row = 96 analyzed",
    )

    # Run N=105 sensitivity (omitting FDPS_CN) vs N=96 primary
    man = json.loads((ROOT / "data" / "partitions" / "cohort_lock_manifest.json").read_text(encoding="utf-8"))
    exp_ids = man["Exploratory_Broad2D_ModelIDs"]
    mu_mva = expr_all.loc[exp_ids, mva20_genes].mean()
    sd_mva = expr_all.loc[exp_ids, mva20_genes].std(ddof=1)
    mva_z_all = ((expr_all[mva20_genes] - mu_mva) / sd_mva).mean(axis=1)
    exp_gr_med = float(cov_all.loc[cov_all["ModelID"].isin(exp_ids), "GrowthRate_Mean"].median())

    d2_work = rec[rec["Has_FDPS_D2_Dep"]].copy()
    d2_work["Y"] = d2_work["CCLE_ID"].map(d2_fdps)
    d2_work["HMGCS1"] = d2_work["ModelID"].map(expr_all["HMGCS1"])
    d2_work["FDPS_Expr"] = d2_work["ModelID"].map(expr_all["FDPS"])
    d2_work["FDPS_CN"] = d2_work["ModelID"].map(cn_all["FDPS"])
    d2_work["MVA20"] = d2_work["ModelID"].map(mva_z_all)
    d2_work = d2_work.merge(cov_all[["ModelID", "GrowthRate_Mean"]], on="ModelID", how="left")
    d2_work["GrowthRate_Mean"] = d2_work["GrowthRate_Mean"].fillna(exp_gr_med)

    sens_rows = []
    for sub_lbl, sub_df, cov_base in [
        ("Primary_N96_With_FDPS_CN", d2_work.dropna(subset=["FDPS_CN"]).copy(), ["GrowthRate_Mean", "FDPS_Expr", "FDPS_CN"]),
        ("Sensitivity_N105_Omit_FDPS_CN", d2_work.copy(), ["GrowthRate_Mean", "FDPS_Expr"]),
    ]:
        sub_df["HMGCS1_z"] = (sub_df["HMGCS1"] - sub_df["HMGCS1"].mean()) / sub_df["HMGCS1"].std(ddof=1)
        sub_df["MVA20_z"] = (sub_df["MVA20"] - sub_df["MVA20"].mean()) / sub_df["MVA20"].std(ddof=1)
        for m_lbl, covs in [
            ("Marginal_HMGCS1", cov_base),
            ("Conditional_HMGCS1_given_MVA20", cov_base + ["MVA20_z"]),
        ]:
            covs_use = [c for c in covs if sub_df[c].std() > 1e-8]
            X, _, idx = build_design_matrix(sub_df, "HMGCS1_z", covs_use, lineage_col="OncotreeLineage", min_lineage_n=5)
            y = sub_df.loc[idx, "Y"].to_numpy(dtype=float)
            m = fit_ols_hc3(y, X, target_col_idx=1)
            mh = fit_huber_irls(y, X, target_col_idx=1)
            tc = float(stats.t.ppf(0.975, df=m["df_resid"]))
            sens_rows.append({
                "Subset": sub_lbl,
                "Model": m_lbl,
                "N": m["n"],
                "df": m["df_resid"],
                "beta": m["beta"],
                "se": m["se_hc3"],
                "ci_low": m["beta"] - tc * m["se_hc3"],
                "ci_high": m["beta"] + tc * m["se_hc3"],
                "p": m["p_hc3"],
                "huber_beta": mh["beta_huber"],
                "huber_p": mh["p_huber"],
            })

    sens_df = pd.DataFrame(sens_rows)
    sens_df.to_csv(OUT / "rnai_106_vs_96_and_n105_sensitivity.csv", index=False)
    print("\n=== C4 DEMETER2 RNAi 106 -> 96 RECONCILIATION & N=105 SENSITIVITY ===")
    print("Attrition:", attr)
    print("Excluded 10 models:\n", rec[rec["Exclusion_Reason"] != "Included_N96_Primary"][["ModelID", "CCLE_ID", "OncotreeLineage", "Exclusion_Reason"]].to_string(index=False))
    print("\nN=96 vs N=105 regression comparison:\n", sens_df.to_string(index=False))
    return rec, sens_df


def verify_achilles_summary_fdps() -> pd.DataFrame:
    art = requests.get("https://api.figshare.com/v2/articles/25843450", timeout=20).json()
    ach_url = [f["download_url"] for f in art["files"] if "AchillesSummary" in f["name"]][0]
    df = pd.read_csv(ach_url)
    sub = df[df["gene"] == "FDPS (2224)"].copy()
    keep = sub[["model", "gene", "overall_pearson", "feature0", "feature0_importance", "feature1", "feature1_importance"]].copy()
    keep["Note"] = np.where(
        keep["feature0"].astype(str).str.contains("HMGCS1"),
        "HMGCS1_Exp is feature0 (#1), r is whole-model OOF Pearson correlation",
        "HMGCS1 not in model features (no Exp)",
    )
    keep.to_csv(OUT / "achilles_summary_fdps_check.csv", index=False)
    print("\n=== ACHILLES SUMMARY FDPS (whole-model r) ===")
    print(keep.to_string(index=False))
    return keep


def main() -> None:
    trace_shared_pipeline()
    reconcile_c4_rnai_106_vs_96()
    verify_achilles_summary_fdps()


if __name__ == "__main__":
    main()
