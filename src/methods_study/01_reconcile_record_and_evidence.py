"""Methods Study Step 1: Reconcile model counts, forensic protocol timing, C3/C2 evidence bounds, and ALAS1-Heme6 cohort correlations."""

from __future__ import annotations

import datetime
import hashlib
import json
import os
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

ROOT = Path(__file__).resolve().parents[2]
DATA_DIR = Path(os.environ.get("OGC_DATA_DIR", str(ROOT / "data")))
RAW = DATA_DIR / "raw"
PROC = DATA_DIR / "processed"
EXT = DATA_DIR / "external"
EXT_ORG = EXT / "sanger_organoids"
PART = DATA_DIR / "partitions"
RES = ROOT / "results"
AUDIT_C4 = RES / "audit_c4"
AUDIT_GNG = RES / "go_nogo_audit"
OUT = RES / "methods_study"
OUT.mkdir(parents=True, exist_ok=True)

sys.path.insert(0, str(ROOT / "src"))
from pipeline_hygiene import build_donor_derivative_components
from stats_utils import build_design_matrix, dersimonian_laird, fit_huber_irls, fit_ols_hc3


def clean_cols(df: pd.DataFrame) -> pd.DataFrame:
    out = df.copy()
    out.columns = [str(c).split(" (")[0].strip() for c in out.columns]
    return out.loc[:, ~out.columns.duplicated(keep="first")]


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(8 * 1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def iso_mtime(path: Path) -> str:
    return datetime.datetime.fromtimestamp(path.stat().st_mtime, datetime.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def fisher_z_ci(r: float, n: int) -> tuple[float, float]:
    r_clip = float(np.clip(r, -0.999999, 0.999999))
    z = float(np.arctanh(r_clip))
    se = 1.0 / np.sqrt(max(n - 3, 1))
    return float(np.tanh(z - 1.96 * se)), float(np.tanh(z + 1.96 * se))


def two_sample_fisher_z_p(r1: float, n1: int, r2: float, n2: int) -> float:
    z1 = float(np.arctanh(np.clip(r1, -0.999999, 0.999999)))
    z2 = float(np.arctanh(np.clip(r2, -0.999999, 0.999999)))
    se = float(np.sqrt(1.0 / max(n1 - 3, 1) + 1.0 / max(n2 - 3, 1)))
    return float(2.0 * stats.norm.sf(abs(z1 - z2) / se))


def reconcile_model_counts(man: dict, model_df: pd.DataFrame) -> tuple[dict, pd.DataFrame]:
    crispr_idx = set(pd.read_parquet(PROC / "depmap_crispr_effect.parquet", columns=[]).index.astype(str))
    expr_idx = set(pd.read_parquet(PROC / "depmap_expr_tpm_logp1.parquet", columns=[]).index.astype(str))
    cn_idx = set(pd.read_parquet(PROC / "depmap_cn_gene.parquet", columns=[]).index.astype(str))
    sanger_idx = set(pd.read_parquet(PROC / "sanger_crispr_effect.parquet", columns=[]).index.astype(str))

    paired_24q4 = sorted(crispr_idx & expr_idx & cn_idx)
    sanger_paired = sorted(sanger_idx & expr_idx & cn_idx)

    exp = set(man["Exploratory_Broad2D_ModelIDs"])
    hold = set(man["Holdout_Broad2D_ModelIDs"])
    sang240 = set(man["Confirm_Sanger_SCORE_disjoint_ModelIDs"])
    sang252 = set(man["Confirm_Sanger_SCORE_all_ModelIDs"])
    mix41 = set(man["Confirm_MixedUnknown_2DS_disjoint_ModelIDs"])
    mix57 = set(man["Confirm_MixedUnknown_2DS_all_ModelIDs"])

    union_all = set(paired_24q4) | set(sanger_paired)
    retained_1086 = exp | hold | sang240 | mix41
    dropped_ids = sorted(union_all - retained_1086)

    mid_to_comp, _ = build_donor_derivative_components(model_df)
    comp_to_retained: dict[str, list[str]] = {}
    for m in sorted(exp):
        comp_to_retained.setdefault(mid_to_comp.get(m, f"MID:{m}"), []).append(f"Exploratory:{m}")
    for m in sorted(hold):
        comp_to_retained.setdefault(mid_to_comp.get(m, f"MID:{m}"), []).append(f"Holdout:{m}")
    for m in sorted(sang240):
        comp_to_retained.setdefault(mid_to_comp.get(m, f"MID:{m}"), []).append(f"Sanger240:{m}")
    for m in sorted(mix41):
        comp_to_retained.setdefault(mid_to_comp.get(m, f"MID:{m}"), []).append(f"Mixed2DS_41:{m}")

    m_lookup = model_df.set_index("ModelID")
    dropped_rows = []
    for mid in dropped_ids:
        row = m_lookup.loc[mid]
        comp = mid_to_comp.get(mid, f"MID:{mid}")
        dropped_rows.append({
            "ModelID": mid,
            "CellLineName": row.get("CellLineName"),
            "PatientID": row.get("PatientID"),
            "SangerModelID": row.get("SangerModelID"),
            "GrowthPattern": row.get("GrowthPattern"),
            "OncotreeLineage": row.get("OncotreeLineage"),
            "In_Sanger_All252": mid in sang252,
            "In_MixedUnknown_All57": mid in mix57,
            "DonorDerivativeComponent": comp,
            "Colliding_Retained_Cohort_Models": "; ".join(comp_to_retained.get(comp, ["INTRA_COHORT_SECOND_DERIVATIVE"])),
        })
    dropped_df = pd.DataFrame(dropped_rows)
    dropped_df.to_csv(OUT / "dropped_17_duplicate_models_detail.csv", index=False)

    assert len(paired_24q4) == 1103
    assert len(exp) == 567 and len(hold) == 238 and len(sang240) == 240 and len(mix41) == 41
    assert len(exp | hold | sang240) == 1045
    assert len(retained_1086) == 1086
    assert len(dropped_ids) == 17
    assert len(union_all) == 1103
    assert len(exp | hold | sang240) + len(mix41) == len(retained_1086)

    rec = {
        "total_paired_depmap24q4_models": len(paired_24q4),
        "sanger_paired_subset_inside_24q4": len(sanger_paired),
        "broad_only_adherent_suspension_2d": len(exp) + len(hold),
        "Exploratory_Broad2D": len(exp),
        "Holdout_Broad2D": len(hold),
        "Confirm_Sanger_SCORE_all": len(sang252),
        "Confirm_Sanger_StrictDisjoint": len(sang240),
        "Confirm_MixedUnknown_2DS_all": len(mix57),
        "Confirm_MixedUnknown_2DS_Disjoint": len(mix41),
        "overlap_SangerAll252_and_MixedAll57": len(sang252 & mix57),
        "All2D_AdherentSusp_Core_07_07b": len(exp | hold | sang240),
        "All2D_Full_Deduplicated_With_41_Mixed2DS": len(retained_1086),
        "dropped_duplicate_donor_or_derivative_models": len(dropped_ids),
        "sanger_dropped_252_minus_240": len(sang252 - sang240),
        "mixed_dropped_57_minus_41": len(mix57 - mix41),
        "arithmetic_identity_1045_plus_41_plus_17_eq_1103": (1045 + 41 + 17 == 1103),
        "why_41_excluded_from_All2D_1045": (
            "src/07 and src/07b defined All2D prior to format reclassification as Exploratory (567) + Holdout (238) + "
            "Confirm_Sanger_StrictDisjoint (240) = 1,045 models, keeping the 41 reclassified Mixed/Unknown 2DS cell lines "
            "as a separate fourth mutually exclusive cohort so Confirm_MixedUnknown_2DS_Disjoint could be evaluated independently."
        ),
        "platform_note_on_1045": (
            "In src/07 and src/07b, all 1,045 models were evaluated on DepMap depmap_crispr_effect.parquet (which blends Broad Avana and Sanger KY); "
            "all2d_1045_vs_1086_sensitivity.csv verifies both N=1,086 pooled (+41 2DS) and hybrid standalone sanger_crispr_effect.parquet for the 240 Sanger models."
        ),
    }
    (OUT / "model_count_reconciliation.json").write_text(json.dumps(rec, indent=2), encoding="utf-8")
    return rec, dropped_df


def run_1045_vs_1086_sensitivity(man: dict) -> pd.DataFrame:
    cov = pd.read_parquet(PROC / "model_covariates.parquet")
    crispr = clean_cols(pd.read_parquet(PROC / "depmap_crispr_effect.parquet"))
    sanger = clean_cols(pd.read_parquet(PROC / "sanger_crispr_effect.parquet"))
    expr = clean_cols(pd.read_parquet(PROC / "depmap_expr_tpm_logp1.parquet"))
    cn = clean_cols(pd.read_parquet(PROC / "depmap_cn_gene.parquet"))
    proto = json.loads((RES / "locked_confirmatory_protocol.json").read_text(encoding="utf-8"))

    exp_ids = man["Exploratory_Broad2D_ModelIDs"]
    hold_ids = man["Holdout_Broad2D_ModelIDs"]
    sang_ids = man["Confirm_Sanger_SCORE_disjoint_ModelIDs"]
    mix_ids = man["Confirm_MixedUnknown_2DS_disjoint_ModelIDs"]

    cov_exp = cov[cov["ModelID"].isin(set(exp_ids))]
    gr_med = float(cov_exp["GrowthRate_Mean"].median())
    eff_med = float(cov_exp["Cas9Efficacy_Mean"].median())
    chr6p21 = [g for g in proto["chr6p21_genes"] if g in cn.columns]

    def build_matrix(ids: list[str], hybrid_sanger: bool) -> pd.DataFrame:
        w = cov[cov["ModelID"].isin(set(ids))].copy()
        w["GrowthRate_Mean"] = w["GrowthRate_Mean"].fillna(gr_med)
        w["Cas9Efficacy_Mean"] = w["Cas9Efficacy_Mean"].fillna(eff_med)
        w["Loss_6p21"] = -w["ModelID"].map(cn[chr6p21].mean(axis=1))
        w["Neg_TUBB_Expr"] = -w["ModelID"].map(expr["TUBB"])
        w["ALAS1_Expr"] = w["ModelID"].map(expr["ALAS1"])
        w["HMGCS1_Expr"] = w["ModelID"].map(expr["HMGCS1"])
        w["PRKACA_Expr"] = w["ModelID"].map(expr["PRKACA"])
        w["Hybrid_Sanger"] = hybrid_sanger
        return w

    tests = [
        ("C1_PRKACA->PRKAR1A", "PRKACA_Expr", "PRKAR1A", False),
        ("C2_Loss6p21->TUBB4B", "Loss_6p21", "TUBB4B", True),
        ("C2_NegTUBB->TUBB4B", "Neg_TUBB_Expr", "TUBB4B", False),
        ("C3_ALAS1->UROD", "ALAS1_Expr", "UROD", False),
        ("C4_HMGCS1->FDPS", "HMGCS1_Expr", "FDPS", False),
    ]
    rows = []
    for cname, id_list, hyb in [
        ("All2D_1045_BroadIntegrated", exp_ids + hold_ids + sang_ids, False),
        ("All2D_1086_With41Mixed2DS_BroadIntegrated", exp_ids + hold_ids + sang_ids + mix_ids, False),
        ("All2D_1045_HybridStandaloneSangerKY", exp_ids + hold_ids + sang_ids, True),
        ("All2D_1086_HybridStandaloneSangerKY", exp_ids + hold_ids + sang_ids + mix_ids, True),
    ]:
        base = build_matrix(id_list, hyb)
        sang_set = set(sang_ids)
        for label, xcol, yg, is_cn in tests:
            w = base.copy()
            y_b = w["ModelID"].map(crispr[yg])
            if hyb and yg in sanger.columns:
                y_s = w["ModelID"].map(sanger[yg])
                w["Y"] = np.where(w["ModelID"].isin(sang_set) & y_s.notna(), y_s, y_b)
            else:
                w["Y"] = y_b
            w["Y_cn"] = w["ModelID"].map(cn[yg])
            w["Y_expr"] = w["ModelID"].map(expr[yg])
            w = w.dropna(subset=[xcol, "Y", "Y_cn", "Y_expr"]).copy()
            w["X_std"] = (w[xcol] - w[xcol].mean()) / w[xcol].std(ddof=1)
            covs = ["GrowthRate_Mean", "Cas9Efficacy_Mean"] if is_cn else ["GrowthRate_Mean", "Cas9Efficacy_Mean", "Y_cn", "Y_expr"]
            X, _, idx = build_design_matrix(w, "X_std", covs, lineage_col="OncotreeLineage", min_lineage_n=10)
            y_arr = w.loc[idx, "Y"].to_numpy()
            m = fit_ols_hc3(y_arr, X, target_col_idx=1)
            mh = fit_huber_irls(y_arr, X, target_col_idx=1)
            tc = float(stats.t.ppf(0.975, df=m["df_resid"]))
            rows.append({
                "Pooled_Cohort": cname,
                "Test": label,
                "N": m["n"],
                "df_resid": m["df_resid"],
                "beta": m["beta"],
                "se_hc3": m["se_hc3"],
                "ci95_low": m["beta"] - tc * m["se_hc3"],
                "ci95_high": m["beta"] + tc * m["se_hc3"],
                "p_hc3": m["p_hc3"],
                "huber_beta": mh["beta_huber"],
                "huber_p": mh["p_huber"],
            })
    df_sens = pd.DataFrame(rows)
    df_sens.to_csv(OUT / "all2d_1045_vs_1086_sensitivity.csv", index=False)
    return df_sens


def build_protocol_timing_audit() -> pd.DataFrame:
    def git_has_commit(commit_hash: str) -> bool:
        if not (ROOT / ".git").exists():
            return False
        res = subprocess.run(["git", "cat-file", "-e", f"{commit_hash}^{{commit}}"], cwd=str(ROOT), capture_output=True)
        return res.returncode == 0

    def row(
        name: str,
        proto_p: Path | None,
        sha_p: Path | None,
        out_p: Path,
        prereq_desc: str,
        git_commit: str | None,
        note: str,
        wording: str,
    ) -> dict:
        proto_exists = proto_p is not None and proto_p.exists()
        proto_sha = sha256_file(proto_p) if proto_exists else ""
        rec_sha = sha_p.read_text(encoding="utf-8").splitlines()[0].split()[0].strip() if (sha_p and sha_p.exists()) else ""
        git_verified = bool(git_commit and git_has_commit(git_commit))
        return {
            "Analysis_Protocol": name,
            "Protocol_File": str(proto_p.relative_to(ROOT)).replace("\\", "/") if proto_p and proto_p.exists() else "NONE",
            "SHA256_Prefix": proto_sha[:16] if proto_sha else "NA",
            "SHA_Lock_Valid": (proto_sha == rec_sha) if (proto_sha and rec_sha) else False,
            "Outcome_File": str(out_p.relative_to(ROOT)).replace("\\", "/"),
            "Prior_Input_State": prereq_desc,
            "Git_PreDownload_Commit": git_commit or "None (0 git commits prior to methods freeze)",
            "Git_PreDownload_Commit_Verified": git_verified,
            "Outside_Reviewer_Timing_Verifiability": (
                "GIT_VERIFIABLE_PRE_DOWNLOAD"
                if git_verified
                else "HOST_FILESYSTEM_ONLY_UNVERIFIABLE_FROM_FRESH_CLONE"
            ),
            "Required_Timing_Classification": wording,
            "Notes": note,
        }

    p_rows = [
        row(
            "Broad_Holdout_and_Sanger_Confirmatory_Panel",
            RES / "locked_confirmatory_protocol.json",
            None,
            RES / "confirmatory_functional_replication.csv",
            "Exploratory & DepMap matrices already analyzed before Phase E split lock",
            None,
            "src/03 overwrites locked_confirmatory_protocol.json on rerun; C4 (HMGCS1/SQLE->FDPS) was added after Exploratory Reactome scan.",
            "Retrospective / post-exploratory confirmation (not externally preregistered; protocol overwritten on rerun)",
        ),
        row(
            "C4_Unused_Sanger59_and_DEMETER2_RNAi_Audit",
            AUDIT_C4 / "frozen_unused_cohort_protocol.json",
            AUDIT_C4 / "frozen_unused_cohort_protocol.sha256",
            AUDIT_C4 / "unused_cohorts_prospective_results.csv",
            "Sanger KY & CMP/DEMETER2 files already cached on host disk before 11:40:42Z lock",
            None,
            "Original host recorded lock 2026-12-01T11:40:42Z vs output 11:53:51Z, with 0 git commits; timing relies on original host filesystem metadata.",
            "Internal pre-evaluation checksum lock (SHA-256 intact; timing unverifiable from fresh git clone)",
        ),
        row(
            "C4_Sanger_3D_Organoids_Dedup_N155",
            None,
            None,
            AUDIT_GNG / "authentic_organoid_pipeline_resolution.csv",
            "Sanger organoid files downloaded during Go/No-Go audit before 13:01:14Z run",
            None,
            "Evaluated during Go/No-Go audit after C4 audit verdict; not part of the 11:40:42Z C4 frozen protocol.",
            "Retrospective post-verdict supplementary 3D check",
        ),
        row(
            "C3_Unused_Sanger59_and_Sanger3D_N155_Audit",
            AUDIT_GNG / "frozen_c3_protocol.json",
            AUDIT_GNG / "frozen_c3_protocol.sha256",
            AUDIT_GNG / "c3_full_cohort_and_prospective_results.csv",
            "CMP & Sanger organoid matrices cached before 12:56:52Z lock for outcome-blind coverage verification",
            None,
            "Original host recorded lock 12:56:52Z vs output 13:01:08Z with 0 git commits; weights frozen on Exploratory N=567.",
            "Internal pre-evaluation checksum lock (SHA-256 intact; timing unverifiable from fresh git clone)",
        ),
        row(
            "External_Benchmark_Han2020_Freeze",
            ROOT / "manifests" / "frozen_external_benchmark_protocol.json",
            ROOT / "manifests" / "frozen_external_benchmark_protocol.sha256",
            OUT / "external_benchmark_han2020_summary.json",
            "Han et al. (PMC7368463) MOESM4/5/7 files absent from repo (han_files_downloaded_before_freeze=false) at commit 451ac838",
            "451ac83894d0aa63f54d90b061bad422d5db258b",
            "Protocol SHA-256 82c319a45385 committed to git BEFORE downloading Springer Nature MOESM4/5/7 files.",
            "Git-committed pre-download freeze (verifiable from git history on fresh checkout)",
        ),
        row(
            "Prospective_Benchmark_Zimmerman2025_W3_Freeze",
            ROOT / "manifests" / "frozen_prospective_zimmerman2025_protocol.json",
            ROOT / "manifests" / "frozen_prospective_zimmerman2025_protocol.sha256",
            OUT / "multicohort_benchmark_summary.json",
            "Zimmerman et al. (PMC11885535) MOESM3/4/5 files absent from repo (zimmerman_files_downloaded_before_freeze=false) at commit 2daf627b",
            "2daf627b420851bc2cb016acb3501f5cc343e551",
            "Protocol SHA-256 f931ab13273e and untouched screen_hygiene_v3.py (SHA-256 80ed68aed1e7) committed to git BEFORE downloading MOESM3/4/5.",
            "Git-committed pre-download prospective W3 freeze (verifiable from git history on fresh checkout)",
        ),
    ]
    df_t = pd.DataFrame(p_rows)
    df_t.to_csv(OUT / "protocol_timing_audit.csv", index=False)
    return df_t


def build_c3_intervals_and_c2_measurement() -> dict:
    c3 = pd.read_csv(AUDIT_GNG / "c3_full_cohort_and_prospective_results.csv")
    oos = pd.read_csv(AUDIT_GNG / "c3_oos_prediction_error.csv")
    c2 = pd.read_csv(AUDIT_GNG / "c2_hla_vs_tubb_identifiability.csv")
    gng = json.loads((AUDIT_GNG / "go_nogo_decision_summary.json").read_text(encoding="utf-8"))

    u1_c = c3[(c3["Cohort"] == "U1_Unused_Sanger_CMP_CRISPR") & (c3["Model"] == "Conditional_ALAS1_given_Heme6")].iloc[0]
    u2_c = c3[(c3["Cohort"] == "U2_Authentic_Sanger_3D_Organoids_Dedup") & (c3["Model"] == "Conditional_ALAS1_given_Heme6")].iloc[0]
    u1_o = oos[oos["Cohort"] == "U1_Unused_Sanger_CMP_CRISPR"].iloc[0]
    u2_o = oos[(oos["Cohort"] == "U2_Authentic_Sanger_3D_Organoids_Dedup") & (oos["Eval_Type"].str.contains("Frozen"))].iloc[0]

    re_meta = gng["C3_ALAS1_UROD"]["Combined_U1_U2_RE_Meta"]
    re_lo = float(re_meta["mu_re"] - 1.96 * re_meta["se_re"])
    re_hi = float(re_meta["mu_re"] + 1.96 * re_meta["se_re"])

    org_cnv = pd.read_csv(EXT_ORG / "data_CNV-genes_ALL-organoids.csv")
    org_man = pd.read_csv(AUDIT_GNG / "authentic_organoid_manifest.csv")
    ded_cnv = set(org_man.loc[org_man["Selected_Dedup_Patient"], "cnv_col"].dropna().astype(str))
    sub_cnv = org_cnv[org_cnv["sample_ID"].isin(ded_cnv)]

    out = {
        "C3_ALAS1_UROD_compatible_intervals": {
            "U1_Unused_Sanger_CMP_2D_N59": {
                "beta_std": float(u1_c["beta_std"]),
                "beta_std_95ci": [float(u1_c["ci95_low_std"]), float(u1_c["ci95_high_std"])],
                "beta_raw_chronos": float(u1_c["beta_raw"]),
                "beta_raw_95ci": [float(u1_c["ci95_low_raw"]), float(u1_c["ci95_high_raw"])],
                "pct_oos_rmse_change": float(u1_o["Pct_RMSE_Change"]),
                "pct_oos_rmse_95ci": [
                    float(100.0 * u1_o["Delta_RMSE_CI95_low"] / u1_o["RMSE_Base_Heme6"]),
                    float(100.0 * u1_o["Delta_RMSE_CI95_high"] / u1_o["RMSE_Base_Heme6"]),
                ],
                "note": "Point estimates fail MUI (-0.005 Chronos), though wide CI [-0.4854, +0.3554] SD / [-3.17%, +1.18%] RMSE remains compatible with moderate negative or positive effects due to N=59.",
            },
            "U2_Authentic_Sanger_3D_Organoids_N155": {
                "beta_std": float(u2_c["beta_std"]),
                "beta_std_95ci": [float(u2_c["ci95_low_std"]), float(u2_c["ci95_high_std"])],
                "pct_oos_rmse_change": float(u2_o["Pct_RMSE_Change"]),
                "pct_oos_rmse_95ci": [
                    float(100.0 * u2_o["Delta_RMSE_CI95_low"] / u2_o["RMSE_Base_Heme6"]),
                    float(100.0 * u2_o["Delta_RMSE_CI95_high"] / u2_o["RMSE_Base_Heme6"]),
                ],
                "note": "Reverses sign slightly (+0.0597 SD, OOS RMSE +0.48% worse); 95% CI rules out effects stronger than -0.1263 SD or -1.68% OOS RMSE improvement while remaining compatible with effects as negative as -0.126 SD.",
            },
            "Combined_U1_U2_RE_Meta": {
                "mu_re_std": float(re_meta["mu_re"]),
                "se_re_std": float(re_meta["se_re"]),
                "ci95_std": [re_lo, re_hi],
                "p_re": float(re_meta["p_re"]),
                "I2": float(re_meta["I2"]),
                "compatible_negative_bound_note": f"Pooled U1+U2 95% CI [{re_lo:+.4f}, {re_hi:+.4f}] SD excludes any strong effect (<-0.130 SD) while remaining statistically compatible with zero or weak effects up to {re_lo:+.4f} SD.",
            },
        },
        "C2_HLA_measurement_audit": {
            "DepMap_24Q4_Loss_HLA_definition": "-mean(OmicsCNGene['HLA-A','HLA-B','HLA-C']) continuous log2/relative total copy-number ratio; does NOT resolve parental allele ratios or copy-neutral HLA LOH (cf. LOHHLA, McGranahan et al. Cell 2017 PMC5720478).",
            "Sanger_3D_Organoid_HLA_del_definition": "Binary homozygous/deep deletion indicator columns (HLA-A_del + HLA-B_del) in data_CNV-genes_ALL-organoids.csv (no allele-specific FACETS/LOHHLA calls provided).",
            "Sanger_3D_HLA_del_counts_all_256": {
                "HLA_A_del_count": int(org_cnv["HLA-A_del"].sum()),
                "HLA_B_del_count": int(org_cnv["HLA-B_del"].sum()),
            },
            "Sanger_3D_HLA_del_counts_paired_N155": {
                "HLA_A_del_count": int(sub_cnv["HLA-A_del"].sum()),
                "HLA_B_del_count": int(sub_cnv["HLA-B_del"].sum()),
                "exact_interpretation": "0/155 deep/homozygous HLA-A or HLA-B deletions in binary gene-level CNV calls; this CANNOT establish 0 hemizygous or copy-neutral allele-specific HLA LOH (PMC5720478).",
            },
            "MSK_IMPACT_50K_FACETS_definition": "FACETS allele-specific integer copy number (minor copy number mcn == 0 across HLA-A/B/C locus: 25.35% pan-cancer), but MSK-50K lacks paired functional TUBB4B CRISPR dependency.",
        },
    }
    (OUT / "c3_compatible_intervals_and_c2_measurement.json").write_text(json.dumps(out, indent=2), encoding="utf-8")
    return out


def build_alas1_heme6_cohort_comparison(man: dict) -> pd.DataFrame:
    proto = json.loads((AUDIT_GNG / "frozen_c3_protocol.json").read_text(encoding="utf-8"))
    heme6 = proto["heme6_genes_excluding_ALAS1_UROD"]
    scal = proto["exploratory_scaling_parameters"]

    cov = pd.read_parquet(PROC / "model_covariates.parquet")
    expr = clean_cols(pd.read_parquet(PROC / "depmap_expr_tpm_logp1.parquet"))
    cmp59 = pd.read_csv(EXT / "cmp_unused59_heme_rnaseq.csv")
    cmp59["log2_tpm"] = np.log2(cmp59["rsem_tpm"].fillna(cmp59["tpm_htseq"]).astype(float) + 1.0)
    cmp_wide = cmp59.pivot_table(index="model_id", columns="gene_symbol", values="log2_tpm", aggfunc="mean")

    org_man = pd.read_csv(AUDIT_GNG / "authentic_organoid_manifest.csv")
    org_ded = org_man[org_man["Selected_Dedup_Patient"]].copy()
    org_rna = pd.read_csv(
        EXT_ORG / "data_RNAseq_ALL-organoids.csv",
        usecols=["sample_ID", "ALAS1_exp"] + [f"{g}_exp" for g in heme6],
    ).set_index("sample_ID")

    dm_model = pd.read_csv(RAW / "Model.csv", low_memory=False)
    u1_meta = proto["unused_donor_disjoint_cohorts"]["U1_Unused_Sanger_CMP_CRISPR"]

    def make_depmap_sub(mids: list[str], cohort_lbl: str, growth_fmt: str, rna_src: str) -> pd.DataFrame:
        d = cov[cov["ModelID"].isin(set(mids))][["ModelID", "PatientID", "OncotreeLineage"]].copy()
        d["ALAS1"] = d["ModelID"].map(expr["ALAS1"])
        for g in heme6:
            d[g] = d["ModelID"].map(expr[g])
        d = d.dropna(subset=["ALAS1"] + heme6).copy()
        h6_exp = pd.concat([(d[g] - scal["heme6_gene_means"][g]) / scal["heme6_gene_sds"][g] for g in heme6], axis=1).mean(axis=1)
        h6_w = d[heme6].apply(lambda s: (s - s.mean()) / s.std(ddof=1)).mean(axis=1)
        d["Heme6_expSD"] = h6_exp.values
        d["Heme6_within"] = h6_w.values
        d["Cohort_Group"] = cohort_lbl
        d["Growth_Format"] = growth_fmt
        d["RNA_Platform"] = rna_src
        return d

    d_exp = make_depmap_sub(man["Exploratory_Broad2D_ModelIDs"], "Exploratory_Broad2D", "2D Adherent/Susp", "DepMap_24Q4_RNA")
    d_hold = make_depmap_sub(man["Holdout_Broad2D_ModelIDs"], "Holdout_Broad2D", "2D Adherent/Susp", "DepMap_24Q4_RNA")
    d_sang = make_depmap_sub(man["Confirm_Sanger_SCORE_disjoint_ModelIDs"], "Confirm_Sanger_StrictDisjoint", "2D Adherent/Susp", "DepMap_24Q4_RNA")
    d_mix = make_depmap_sub(man["Confirm_MixedUnknown_2DS_disjoint_ModelIDs"], "Confirm_MixedUnknown_2DS_Disjoint", "2DS Mixed/Unknown", "DepMap_24Q4_RNA")
    d_all2d = pd.concat([d_exp, d_hold, d_sang], ignore_index=True)

    # U1 Sanger CMP 2D
    d_u1 = dm_model[dm_model["ModelID"].isin(set(u1_meta["model_ids"]))][["ModelID", "SangerModelID", "PatientID", "OncotreeLineage"]].copy()
    for g in ["ALAS1"] + heme6:
        d_u1[g] = d_u1["SangerModelID"].map(cmp_wide[g])
        if g in expr.columns:
            d_u1[g] = d_u1[g].fillna(d_u1["ModelID"].map(expr[g]))
    d_u1 = d_u1.dropna(subset=["ALAS1"] + heme6).copy()
    d_u1["Heme6_expSD"] = pd.concat([(d_u1[g] - scal["heme6_gene_means"][g]) / scal["heme6_gene_sds"][g] for g in heme6], axis=1).mean(axis=1)
    d_u1["Heme6_within"] = d_u1[heme6].apply(lambda s: (s - s.mean()) / s.std(ddof=1)).mean(axis=1)
    d_u1["Cohort_Group"] = "U1_Unused_Sanger_CMP_2D"
    d_u1["Growth_Format"] = "2D Adherent/Susp (Sanger)"
    d_u1["RNA_Platform"] = "Sanger_CMP_RNAseq (1/59 Broad fallback)"

    # U2 Sanger 3D Organoids
    d_u2 = org_ded.copy()
    d_u2["ALAS1"] = d_u2["rna_col"].map(org_rna["ALAS1_exp"].to_dict())
    for g in heme6:
        d_u2[g] = d_u2["rna_col"].map(org_rna[f"{g}_exp"].to_dict())
    d_u2["OncotreeLineage"] = d_u2["tissue"].map({"Large Intestine": "Bowel", "Esophagus": "Esophagus/Stomach", "Stomach": "Esophagus/Stomach"}).fillna(d_u2["tissue"])
    d_u2 = d_u2.dropna(subset=["ALAS1"] + heme6).copy()
    d_u2["Heme6_expSD"] = pd.concat([(d_u2[g] - scal["heme6_gene_means"][g]) / scal["heme6_gene_sds"][g] for g in heme6], axis=1).mean(axis=1)
    d_u2["Heme6_within"] = d_u2[heme6].apply(lambda s: (s - s.mean()) / s.std(ddof=1)).mean(axis=1)
    d_u2["Cohort_Group"] = "U2_Authentic_Sanger_3D_Organoids"
    d_u2["Growth_Format"] = "3D Tumour Organoid"
    d_u2["RNA_Platform"] = "Sanger_Organoid_RNAseq"

    r_ref, n_ref = float(stats.pearsonr(d_u2["ALAS1"], d_u2["Heme6_expSD"])[0]), len(d_u2)
    same_donor_2d_3d = len(set(d_all2d["PatientID"].dropna().astype(str)) & set(d_u2["patient_id"].dropna().astype(str)))

    specs = [
        ("Exploratory_Broad2D (Pan-Cancer)", d_exp, "2D", "Broad"),
        ("Holdout_Broad2D (Pan-Cancer)", d_hold, "2D", "Broad"),
        ("Confirm_Sanger_StrictDisjoint (Pan-Cancer)", d_sang, "2D", "Broad RNA / KY CRISPR"),
        ("Confirm_MixedUnknown_2DS_Disjoint (Pan-Cancer)", d_mix, "2DS", "Broad"),
        ("U1_Unused_Sanger_CMP_2D (Pan-Cancer)", d_u1, "2D", "Sanger CMP RNA-seq"),
        ("All2D_1045 (Pan-Cancer)", d_all2d, "2D", "Broad"),
        ("All2D_1045 (Matched GI: Bowel Only)", d_all2d[d_all2d["OncotreeLineage"] == "Bowel"], "2D", "Broad"),
        ("All2D_1045 (Matched GI: Esophagus/Stomach Only)", d_all2d[d_all2d["OncotreeLineage"] == "Esophagus/Stomach"], "2D", "Broad"),
        ("All2D_1045 (Matched GI: Bowel + Esoph/Stom)", d_all2d[d_all2d["OncotreeLineage"].isin(["Bowel", "Esophagus/Stomach"])], "2D", "Broad"),
        ("U1_Unused_Sanger_CMP_2D (Matched GI Subset)", d_u1[d_u1["OncotreeLineage"].isin(["Bowel", "Esophagus/Stomach"])], "2D", "Sanger CMP RNA-seq"),
        ("U2_Sanger_3D_Organoids (Pan-Tissue N=155)", d_u2, "3D Organoid", "Sanger Organoid RNA-seq"),
        ("U2_Sanger_3D_Organoids (Large Intestine N=81)", d_u2[d_u2["tissue"] == "Large Intestine"], "3D Organoid", "Sanger Organoid RNA-seq"),
        ("U2_Sanger_3D_Organoids (Esophagus/Stomach N=61)", d_u2[d_u2["tissue"].isin(["Esophagus", "Stomach"])], "3D Organoid", "Sanger Organoid RNA-seq"),
        ("U2_Sanger_3D_Organoids (Matched GI N=142)", d_u2[d_u2["tissue"].isin(["Large Intestine", "Esophagus", "Stomach"])], "3D Organoid", "Sanger Organoid RNA-seq"),
    ]
    rows = []
    for name, df_s, gfmt, rsrc in specs:
        n_s = len(df_s)
        h6_local = df_s[heme6].apply(lambda s: (s - s.mean()) / s.std(ddof=1)).mean(axis=1)
        r_exp, p_exp = stats.pearsonr(df_s["ALAS1"], df_s["Heme6_expSD"])
        r_loc, _ = stats.pearsonr(df_s["ALAS1"], h6_local)
        rho, _ = stats.spearmanr(df_s["ALAS1"], h6_local)
        ci_l, ci_h = fisher_z_ci(float(r_loc), n_s)
        p_diff = two_sample_fisher_z_p(float(r_loc), n_s, r_ref, n_ref) if "Pan-Tissue N=155" not in name else np.nan
        rows.append({
            "Cohort_Slice": name,
            "Growth_Format": gfmt,
            "RNA_Source": rsrc,
            "N": n_s,
            "Pearson_r_ExpLockedHeme6": float(r_exp),
            "Pearson_r_LocalHeme6": float(r_loc),
            "FisherZ_CI95_Low": ci_l,
            "FisherZ_CI95_High": ci_h,
            "Spearman_rho_LocalHeme6": float(rho),
            "p_r_vs_zero": float(p_exp),
            "FisherZ_p_vs_Sanger3D_N155": p_diff,
            "SameDonor_Matched_2D_vs_3D_Pairs": same_donor_2d_3d,
        })
    df_c = pd.DataFrame(rows)
    df_c.to_csv(OUT / "alas1_heme6_cohort_comparison.csv", index=False)
    return df_c


def main() -> None:
    man = json.loads((PART / "cohort_lock_manifest.json").read_text(encoding="utf-8"))
    model_df = pd.read_csv(RAW / "Model.csv", low_memory=False)

    rec, _ = reconcile_model_counts(man, model_df)
    sens = run_1045_vs_1086_sensitivity(man)
    timing = build_protocol_timing_audit()
    c3_c2 = build_c3_intervals_and_c2_measurement()
    corr_df = build_alas1_heme6_cohort_comparison(man)

    print("[OK] Model count reconciliation:", json.dumps({k: v for k, v in rec.items() if isinstance(v, (int, bool))}, indent=2))
    print(f"[OK] Wrote {len(sens)} sensitivity rows -> all2d_1045_vs_1086_sensitivity.csv")
    print(f"[OK] Wrote {len(timing)} protocol timing rows -> protocol_timing_audit.csv")
    print("[OK] Combined C3 U1+U2 95% CI:", c3_c2["C3_ALAS1_UROD_compatible_intervals"]["Combined_U1_U2_RE_Meta"]["ci95_std"])
    print(f"[OK] Wrote {len(corr_df)} ALAS1-Heme6 cohort comparisons -> alas1_heme6_cohort_comparison.csv")


if __name__ == "__main__":
    main()
