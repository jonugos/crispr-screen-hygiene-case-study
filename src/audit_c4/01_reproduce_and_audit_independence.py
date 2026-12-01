"""Independent Computational Review — Step 1:
Provenance, Checksums, Direct Raw-CSV C4 Rebuild, Cohort Overlap/Derivative Audit,
Sanger Screen-Integration Audit, and Direct 2D-vs-3D Uncertainty Checks.

NOTE: Operates strictly on ALREADY-OPENED cohorts (Exploratory, Holdout, Sanger,
and the 57 misclassified "3D" cell lines + published NextGen 2D-vs-3D summary files).
Does NOT touch any unused cohort outcomes (those remain sealed until Step 3 freezes protocol).
"""

from __future__ import annotations

import hashlib
import importlib.metadata
import json
import platform
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

ROOT = Path(__file__).resolve().parents[2]
RAW = ROOT / "data" / "raw"
PART = ROOT / "data" / "partitions"
RES = ROOT / "results"
OUT = RES / "audit_c4"
OUT.mkdir(parents=True, exist_ok=True)

sys.path.insert(0, str(ROOT / "src"))
from stats_utils import bh_fdr, build_design_matrix, fit_huber_irls, fit_ols_hc3

SEED = 20261130


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(4 * 1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def extract_single_gene_from_wide_csv(csv_path: Path, target_gene: str) -> pd.Series:
    """Read ONLY the index column and the single gene column matching `target_gene (ENTREZ)` or `target_gene`."""
    hdr = pd.read_csv(csv_path, nrows=0)
    idx_col = hdr.columns[0]
    matches = [c for c in hdr.columns[1:] if str(c).split(" (")[0].strip() == target_gene]
    if not matches:
        raise KeyError(f"Gene {target_gene} not found in {csv_path.name}")
    col_pick = matches[0]
    df = pd.read_csv(csv_path, usecols=[idx_col, col_pick], low_memory=False)
    s = df.set_index(idx_col)[col_pick].astype(float)
    s.index = s.index.astype(str)
    s.name = target_gene
    return s


def extract_multi_genes_from_wide_csv(csv_path: Path, genes: list[str]) -> pd.DataFrame:
    hdr = pd.read_csv(csv_path, nrows=0)
    idx_col = hdr.columns[0]
    col_map: dict[str, str] = {}
    for c in hdr.columns[1:]:
        g = str(c).split(" (")[0].strip()
        if g in genes and g not in col_map:
            col_map[g] = c
    usecols = [idx_col] + list(col_map.values())
    df = pd.read_csv(csv_path, usecols=usecols, low_memory=False)
    df[idx_col] = df[idx_col].astype(str)
    df = df.set_index(idx_col)
    inv_map = {v: k for k, v in col_map.items()}
    return df.rename(columns=inv_map).astype(float)


def main() -> None:
    print("[STEP 1.1] Collecting software, git, and SHA-256 checksum provenance...")
    git_res = subprocess.run(["git", "rev-parse", "HEAD"], cwd=ROOT, capture_output=True, text=True)
    git_stat = subprocess.run(["git", "status", "--porcelain"], cwd=ROOT, capture_output=True, text=True)
    pkgs = {}
    for pkg in ["numpy", "pandas", "scipy", "pyarrow", "statsmodels", "scikit-learn", "lifelines", "matplotlib", "nbformat", "requests"]:
        try:
            pkgs[pkg] = importlib.metadata.version(pkg)
        except importlib.metadata.PackageNotFoundError:
            pkgs[pkg] = "NOT_INSTALLED"

    prov_saved = {x["file"]: x for x in json.loads((RES / "data_provenance_sha256.json").read_text(encoding="utf-8"))}
    c4_raw_files = [
        "Model.csv",
        "CRISPRGeneEffect.csv",
        "CRISPRGeneEffectUncorrected.csv",
        "OmicsExpressionProteinCodingGenesTPMLogp1.csv",
        "OmicsCNGene.csv",
        "CRISPRInferredModelGrowthRate.csv",
        "CRISPRInferredModelEfficacy.csv",
        "CRISPRScreenMap.csv",
        "AchillesScreenQCReport.csv",
        "sanger_gene_effect.csv",
        "sanger_growth_rate.csv",
        "ng3d_model_metadata.csv",
        "ng3d_organoids_vs_2d_tests.csv",
        "ng3d_minipool_serum_tests.csv",
    ]
    checksum_audit = []
    for fn in c4_raw_files:
        fp = RAW / fn
        actual_sha = sha256_file(fp)
        saved_entry = prov_saved.get(fn, {})
        checksum_audit.append({
            "file": fn,
            "url": saved_entry.get("url", ""),
            "bytes_actual": int(fp.stat().st_size),
            "sha256_actual": actual_sha,
            "sha256_matches_manifest": (actual_sha == saved_entry.get("sha256")),
        })

    sw_prov = {
        "python_version": sys.version.split()[0],
        "platform": f"{platform.system()}-{platform.machine()}",
        "git_head": git_res.stdout.strip() if git_res.returncode == 0 else "NO_COMMITS_ON_MASTER",
        "git_untracked_or_dirty_count": len(git_stat.stdout.splitlines()),
        "packages": pkgs,
        "c4_raw_checksum_audit": checksum_audit,
        "all_c4_checksums_verified": all(x["sha256_matches_manifest"] for x in checksum_audit),
    }
    (OUT / "software_and_git_provenance.json").write_text(json.dumps(sw_prov, indent=2), encoding="utf-8")
    print(f"  Git HEAD={sw_prov['git_head']} | Checksums verified={sw_prov['all_c4_checksums_verified']}")

    # =========================================================================
    # 1.2 Extract C4 variables directly from RAW CSVs (zero Parquet shortcut)
    # =========================================================================
    print("[STEP 1.2] Extracting FDPS/HMGCS1/SQLE directly from raw CSV matrices...")
    fdps_broad = extract_single_gene_from_wide_csv(RAW / "CRISPRGeneEffect.csv", "FDPS")
    fdps_uncorr = extract_single_gene_from_wide_csv(RAW / "CRISPRGeneEffectUncorrected.csv", "FDPS")
    fdps_sanger = extract_single_gene_from_wide_csv(RAW / "sanger_gene_effect.csv", "FDPS")
    expr_sub = extract_multi_genes_from_wide_csv(RAW / "OmicsExpressionProteinCodingGenesTPMLogp1.csv", ["HMGCS1", "FDPS", "SQLE"])
    cn_fdps = extract_single_gene_from_wide_csv(RAW / "OmicsCNGene.csv", "FDPS")

    model_df = pd.read_csv(RAW / "Model.csv", low_memory=False)
    growth_df = pd.read_csv(RAW / "CRISPRInferredModelGrowthRate.csv", low_memory=False)
    eff_df = pd.read_csv(RAW / "CRISPRInferredModelEfficacy.csv", low_memory=False)
    sanger_gr = pd.read_csv(RAW / "sanger_growth_rate.csv")
    sanger_gr = sanger_gr.rename(columns={sanger_gr.columns[0]: "ModelID", "ky": "Sanger_GrowthRate"})
    smap = pd.read_csv(RAW / "CRISPRScreenMap.csv")
    aqc = pd.read_csv(RAW / "AchillesScreenQCReport.csv")
    ng3d_meta = pd.read_csv(RAW / "ng3d_model_metadata.csv", low_memory=False)

    growth_df["GrowthRate_Mean"] = growth_df[["Achilles-Avana-2D", "Achilles-Humagne-CD-2D", "Achilles-KY-2D"]].mean(axis=1)
    eff_cols = [c for c in eff_df.columns if c != "ModelID"]
    eff_df["Cas9Efficacy_Mean"] = eff_df[eff_cols].mean(axis=1)

    cov_raw = model_df.merge(growth_df[["ModelID", "GrowthRate_Mean"]], on="ModelID", how="left")
    cov_raw = cov_raw.merge(eff_df[["ModelID", "Cas9Efficacy_Mean"]], on="ModelID", how="left")
    cov_raw = cov_raw.merge(sanger_gr[["ModelID", "Sanger_GrowthRate"]], on="ModelID", how="left")

    man = json.loads((PART / "cohort_lock_manifest.json").read_text(encoding="utf-8"))
    exp_ids = man["Exploratory_Broad2D_ModelIDs"]
    hold_ids = man["Holdout_Broad2D_ModelIDs"]
    sang_all_ids = man["Confirm_Sanger_SCORE_all_ModelIDs"]
    sang_disj_ids = man["Confirm_Sanger_SCORE_disjoint_ModelIDs"]
    org57_ids = man["Confirm_3D_Organoids_ModelIDs"]
    mixed46_ids = [m for m in org57_ids if m not in set(sang_all_ids)]

    # Locked exploratory stats
    hm_exp_mu = float(expr_sub.loc[exp_ids, "HMGCS1"].mean())
    hm_exp_sd = float(expr_sub.loc[exp_ids, "HMGCS1"].std(ddof=1))
    exp_gr_med = float(cov_raw.loc[cov_raw["ModelID"].isin(set(exp_ids)), "GrowthRate_Mean"].median())
    exp_eff_med = float(cov_raw.loc[cov_raw["ModelID"].isin(set(exp_ids)), "Cas9Efficacy_Mean"].median())

    # Compare against original saved CSV
    orig_rep = pd.read_csv(RES / "confirmatory_functional_replication.csv")
    orig_c4 = orig_rep[(orig_rep["Predictor_X"] == "HMGCS1_Expr") & (orig_rep["Target_Y"] == "FDPS")].set_index("Cohort")

    rebuild_rows = []
    cohort_specs = [
        ("Exploratory_Broad2D", exp_ids, fdps_broad, fdps_uncorr, False, 10, len(fdps_broad)),
        ("Holdout_Broad2D", hold_ids, fdps_broad, fdps_uncorr, False, 8, len(fdps_broad)),
        ("Confirm_Sanger_All", sang_all_ids, fdps_sanger, None, True, 8, len(fdps_sanger)),
        ("Confirm_Sanger_Disjoint", sang_disj_ids, fdps_sanger, None, True, 8, len(fdps_sanger)),
        ("Confirm_3D_Organoids_Misclassified57", org57_ids, fdps_broad, fdps_uncorr, False, 5, len(fdps_broad)),
        ("Deduplicated_Mixed2D_NoSanger46", mixed46_ids, fdps_broad, fdps_uncorr, False, 5, len(fdps_broad)),
    ]

    paired_omics_pool = set(fdps_broad.dropna().index) & set(expr_sub.dropna().index) & set(cn_fdps.dropna().index)
    for cname, id_list, y_ser, y_unc_ser, is_sang, min_ln, n_raw_y in cohort_specs:
        id_set = set(id_list)
        w = cov_raw[cov_raw["ModelID"].isin(id_set)].copy()
        n_partition = len(w)
        w["HMGCS1"] = w["ModelID"].map(expr_sub["HMGCS1"])
        w["FDPS_Expr"] = w["ModelID"].map(expr_sub["FDPS"])
        w["FDPS_CN"] = w["ModelID"].map(cn_fdps)
        w["Y"] = w["ModelID"].map(y_ser)
        w["Y_uncorr"] = w["ModelID"].map(y_unc_ser) if y_unc_ser is not None else np.nan
        if is_sang:
            w["GR_used"] = w["Sanger_GrowthRate"].fillna(w["GrowthRate_Mean"]).fillna(exp_gr_med)
        else:
            w["GR_used"] = w["GrowthRate_Mean"].fillna(exp_gr_med)
        n_miss_gr_raw = int(w["Sanger_GrowthRate"].isna().sum() if is_sang else w["GrowthRate_Mean"].isna().sum())
        n_miss_eff_raw = int(w["Cas9Efficacy_Mean"].isna().sum())
        w["Eff_used"] = w["Cas9Efficacy_Mean"].fillna(exp_eff_med)

        w_clean = w.dropna(subset=["HMGCS1", "Y", "FDPS_CN", "FDPS_Expr", "GR_used"]).copy()
        n_after_dropna = len(w_clean)
        n_excluded_dropna = n_partition - n_after_dropna

        # Standardize X BOTH within-cohort (original 03 script) AND locked-Exploratory SD
        w_clean["X_cohort_sd"] = (w_clean["HMGCS1"] - float(w_clean["HMGCS1"].mean())) / float(w_clean["HMGCS1"].std(ddof=1))
        w_clean["X_exp_sd"] = (w_clean["HMGCS1"] - hm_exp_mu) / hm_exp_sd
        w_clean["GrowthRate_Mean"] = w_clean["GR_used"]
        w_clean["Cas9Efficacy_Mean"] = w_clean["Eff_used"]

        cov_cols = ["GrowthRate_Mean", "Cas9Efficacy_Mean", "FDPS_CN", "FDPS_Expr"]
        if w_clean["Cas9Efficacy_Mean"].std() < 1e-8:
            cov_cols = [c for c in cov_cols if c != "Cas9Efficacy_Mean"]

        # Model matching 03_confirmatory_functional.py (within-cohort SD)
        Xc, _, idxc = build_design_matrix(w_clean, "X_cohort_sd", cov_cols, lineage_col="OncotreeLineage", min_lineage_n=min_ln)
        mc = fit_ols_hc3(w_clean.loc[idxc, "Y"].to_numpy(), Xc, target_col_idx=1)
        mhc = fit_huber_irls(w_clean.loc[idxc, "Y"].to_numpy(), Xc, target_col_idx=1)

        # Model using locked Exploratory SD
        Xe, _, idxe = build_design_matrix(w_clean, "X_exp_sd", cov_cols, lineage_col="OncotreeLineage", min_lineage_n=min_ln)
        me = fit_ols_hc3(w_clean.loc[idxe, "Y"].to_numpy(), Xe, target_col_idx=1)

        # True t-distribution 95% CI vs 1.96 z-interval
        t_crit = float(stats.t.ppf(0.975, df=mc["df_resid"]))
        ci_t_lo = mc["beta"] - t_crit * mc["se_hc3"]
        ci_t_hi = mc["beta"] + t_crit * mc["se_hc3"]
        ci_exp_t_lo = me["beta"] - t_crit * me["se_hc3"]
        ci_exp_t_hi = me["beta"] + t_crit * me["se_hc3"]

        # Uncorrected Broad Chronos check (where available)
        p_unc = np.nan
        b_unc = np.nan
        if w_clean["Y_uncorr"].notna().sum() >= 25:
            wu = w_clean.dropna(subset=["Y_uncorr"])
            Xu, _, idxu = build_design_matrix(wu, "X_cohort_sd", cov_cols, lineage_col="OncotreeLineage", min_lineage_n=min_ln)
            mu = fit_ols_hc3(wu.loc[idxu, "Y_uncorr"].to_numpy(), Xu, target_col_idx=1)
            b_unc, p_unc = mu["beta"], mu["p_hc3"]

        orig_key = "Confirm_3D_Organoids" if "3D_Organoids" in cname else cname
        orig_beta = float(orig_c4.loc[orig_key, "M2_beta"]) if orig_key in orig_c4.index else np.nan
        orig_p = float(orig_c4.loc[orig_key, "M2_p"]) if orig_key in orig_c4.index else np.nan

        rebuild_rows.append({
            "Cohort": cname,
            "Raw_Dep_Matrix_Rows": n_raw_y,
            "Paired_Broad_Omics_Pool": len(paired_omics_pool),
            "N_Partition_Assigned": n_partition,
            "Excluded_Missing_Vars": n_excluded_dropna,
            "Imputed_GrowthRate_N": n_miss_gr_raw,
            "Imputed_Cas9Eff_N": n_miss_eff_raw,
            "N_Analyzed": n_after_dropna,
            "df_resid": mc["df_resid"],
            "Beta_CohortSD": mc["beta"],
            "SE_CohortSD": mc["se_hc3"],
            "CI95_t_low_CohortSD": ci_t_lo,
            "CI95_t_high_CohortSD": ci_t_hi,
            "p_CohortSD": mc["p_hc3"],
            "Huber_Beta": mhc["beta_huber"],
            "Huber_p": mhc["p_huber"],
            "Beta_LockedExpSD": me["beta"],
            "CI95_t_low_ExpSD": ci_exp_t_lo,
            "CI95_t_high_ExpSD": ci_exp_t_hi,
            "Uncorrected_Beta": b_unc,
            "Uncorrected_p": p_unc,
            "Orig_Saved_Beta": orig_beta,
            "Orig_Saved_p": orig_p,
            "Abs_Diff_vs_Saved": abs(mc["beta"] - orig_beta) if np.isfinite(orig_beta) else np.nan,
        })

    reb_df = pd.DataFrame(rebuild_rows)
    reb_df.to_csv(OUT / "c4_exact_rebuild_and_attrition.csv", index=False)
    print("\n=== Exact Raw-CSV Rebuild ===")
    print(reb_df[["Cohort", "N_Partition_Assigned", "Excluded_Missing_Vars", "N_Analyzed", "Beta_CohortSD", "CI95_t_low_CohortSD", "CI95_t_high_CohortSD", "p_CohortSD", "Beta_LockedExpSD", "Abs_Diff_vs_Saved"]].to_string(index=False))

    # =========================================================================
    # 1.3 Complete Independence Overlap Matrix + Derivative / Screen Audit
    # =========================================================================
    print("\n[STEP 1.3] Building donor, cell-line, derivative, and screen overlap tables...")
    sm_qc = smap.merge(aqc.drop(columns=["ModelID"]), on="ScreenID", how="left")
    m_idx = model_df.set_index("ModelID")

    all_sanger_ids = set(fdps_sanger.dropna().index)
    used_any = set(exp_ids) | set(hold_ids) | set(sang_all_ids) | set(org57_ids)
    unused_sanger_59 = sorted([
        m for m in (all_sanger_ids - used_any)
        if str(m_idx.loc[m, "PatientID"]) not in set(m_idx.loc[list(used_any), "PatientID"].dropna().astype(str))
    ]) if len(all_sanger_ids - used_any) else []
    ng3d_true_ids = set(ng3d_meta.loc[ng3d_meta["IsNextGen"] == True, "ModelID"].astype(str))

    cohorts_for_ov = {
        "Exploratory_Broad2D": set(exp_ids),
        "Holdout_Broad2D": set(hold_ids),
        "Confirm_Sanger_All": set(sang_all_ids),
        "Confirm_Sanger_Disjoint": set(sang_disj_ids),
        "Confirm_3D_Organoids_57": set(org57_ids),
        "Unused_Sanger_59": set(unused_sanger_59),
        "Real_NextGen_3D_314": ng3d_true_ids,
    }

    def get_id_sets(mid_set: set[str]) -> dict[str, set[str]]:
        sub = model_df[model_df["ModelID"].isin(mid_set)]
        ng_sub = ng3d_meta[ng3d_meta["ModelID"].isin(mid_set)]
        pats = set(sub["PatientID"].dropna().astype(str))
        stripped = set(sub["StrippedCellLineName"].dropna().astype(str))
        wtsi = set(sub["WTSIMasterCellID"].dropna().astype(str))
        rrid = set(sub["RRID"].dropna().astype(str))
        cosmic = set(sub["COSMICID"].dropna().astype(str))
        return {"ModelID": mid_set, "PatientID": pats, "StrippedCellLineName": stripped, "WTSIMasterCellID": wtsi, "RRID": rrid, "COSMICID": cosmic, "NG_Count": {str(len(ng_sub))}}

    ov_rows = []
    c_names = list(cohorts_for_ov.keys())
    id_cache = {k: get_id_sets(v) for k, v in cohorts_for_ov.items()}
    for i in range(len(c_names)):
        for j in range(i + 1, len(c_names)):
            a, b = c_names[i], c_names[j]
            sa, sb = id_cache[a], id_cache[b]
            ov_rows.append({
                "Cohort_A": a,
                "N_A": len(cohorts_for_ov[a]),
                "Cohort_B": b,
                "N_B": len(cohorts_for_ov[b]),
                "ModelID_Overlap": len(sa["ModelID"] & sb["ModelID"]),
                "PatientID_Overlap": len(sa["PatientID"] & sb["PatientID"]),
                "StrippedCellLineName_Overlap": len(sa["StrippedCellLineName"] & sb["StrippedCellLineName"]),
                "WTSIMasterCellID_Overlap": len(sa["WTSIMasterCellID"] & sb["WTSIMasterCellID"]),
                "RRID_Overlap": len(sa["RRID"] & sb["RRID"]),
                "COSMICID_Overlap": len(sa["COSMICID"] & sb["COSMICID"]),
            })
    ov_df = pd.DataFrame(ov_rows)
    ov_df.to_csv(OUT / "cohort_overlap_matrix.csv", index=False)

    # List exact shared donor/derivative models between partitions!
    deriv_rows = []
    for pair_a, pair_b in [
        ("Exploratory_Broad2D", "Confirm_3D_Organoids_57"),
        ("Exploratory_Broad2D", "Confirm_Sanger_All"),
        ("Holdout_Broad2D", "Confirm_Sanger_Disjoint"),
        ("Confirm_Sanger_Disjoint", "Confirm_3D_Organoids_57"),
        ("Exploratory_Broad2D", "Holdout_Broad2D"),
    ]:
        sa_df = model_df[model_df["ModelID"].isin(cohorts_for_ov[pair_a])]
        sb_df = model_df[model_df["ModelID"].isin(cohorts_for_ov[pair_b])]
        shared_pats = set(sa_df["PatientID"].dropna().astype(str)) & set(sb_df["PatientID"].dropna().astype(str))
        for pid in sorted(shared_pats):
            ma = sa_df.loc[sa_df["PatientID"].astype(str) == pid, ["ModelID", "CellLineName", "GrowthPattern"]].to_dict("records")
            mb = sb_df.loc[sb_df["PatientID"].astype(str) == pid, ["ModelID", "CellLineName", "GrowthPattern"]].to_dict("records")
            deriv_rows.append({
                "Pair": f"{pair_a} vs {pair_b}",
                "PatientID": pid,
                "Models_A": "; ".join(f"{r['ModelID']}({r['CellLineName']})" for r in ma),
                "Models_B": "; ".join(f"{r['ModelID']}({r['CellLineName']})" for r in mb),
            })
    deriv_df = pd.DataFrame(deriv_rows)
    deriv_df.to_csv(OUT / "derivative_and_donor_overlaps.csv", index=False)

    # Sanger KY screens inside Broad CRISPRGeneEffect.csv audit
    broad_smap = sm_qc[sm_qc["ModelID"].isin(set(fdps_broad.dropna().index))]
    print("\nBroad 24Q4 CRISPRGeneEffect.csv total screen composition:", broad_smap["Library"].value_counts(dropna=False).to_dict())

    # =========================================================================
    # 1.4 Misclassified 57 Models Table + Direct 2D vs 3D Uncertainty Checks
    # =========================================================================
    print("[STEP 1.4] Auditing the 57 'Confirm_3D_Organoids' models and testing 2D vs 3D differences...")
    m57 = model_df[model_df["ModelID"].isin(set(org57_ids))].merge(
        ng3d_meta[["ModelID", "IsNextGen", "IsTraditional2D", "IsAdherent2D", "CRISPRScreenType"]], on="ModelID", how="left"
    )
    sc57 = sm_qc[sm_qc["ModelID"].isin(set(org57_ids))].groupby("ModelID").agg(
        ScreenIDs=("ScreenID", lambda x: "|".join(x.astype(str))),
        Libraries=("Library", lambda x: "|".join(sorted(set(x.dropna().astype(str))))),
        ScreenTypes=("ScreenType", lambda x: "|".join(sorted(set(x.dropna().astype(str))))),
    ).reset_index()
    m57 = m57.merge(sc57, on="ModelID", how="left")
    m57["Overlap_Confirm_Sanger_Disjoint"] = m57["ModelID"].isin(set(sang_disj_ids))
    m57["Overlap_Exploratory_Patient"] = m57["PatientID"].astype(str).isin(set(m_idx.loc[exp_ids, "PatientID"].dropna().astype(str)))
    m57_cols = [
        "ModelID", "PatientID", "CellLineName", "OncotreeLineage", "DepmapModelType",
        "GrowthPattern", "ModelType", "IsNextGen", "IsTraditional2D", "IsAdherent2D",
        "ScreenIDs", "Libraries", "ScreenTypes", "OnboardedMedia", "SerumFreeMedia",
        "PlateCoating", "Overlap_Confirm_Sanger_Disjoint", "Overlap_Exploratory_Patient",
    ]
    m57[m57_cols].to_csv(OUT / "misclassified_57_models_audit.csv", index=False)

    # Direct 2D vs "Mixed/Unknown 57" slope comparison in DepMap 24Q4 (no false 3D claim)
    all24 = cov_raw[cov_raw["ModelID"].isin(paired_omics_pool)].copy()
    all24["Y"] = all24["ModelID"].map(fdps_broad)
    all24["HMGCS1"] = all24["ModelID"].map(expr_sub["HMGCS1"])
    all24["FDPS_CN"] = all24["ModelID"].map(cn_fdps)
    all24["FDPS_Expr"] = all24["ModelID"].map(expr_sub["FDPS"])
    all24["GR"] = all24["GrowthRate_Mean"].fillna(exp_gr_med)
    all24["CE"] = all24["Cas9Efficacy_Mean"].fillna(exp_eff_med)
    all24 = all24.dropna(subset=["Y", "HMGCS1", "FDPS_CN", "FDPS_Expr", "GR"]).copy()
    all24["HMGCS1_z"] = (all24["HMGCS1"] - float(all24["HMGCS1"].mean())) / float(all24["HMGCS1"].std(ddof=1))
    all24["Is_Mixed57"] = all24["ModelID"].isin(set(org57_ids)).astype(float)
    all24["GP_simple"] = np.where(all24["Is_Mixed57"] == 1, "Mixed_57", all24["GrowthPattern"].fillna("Other"))
    all24["HMGCS1_x_Mixed57"] = all24["HMGCS1_z"] * all24["Is_Mixed57"]
    lin_cnt = all24["OncotreeLineage"].value_counts()
    all24["Lin_c"] = all24["OncotreeLineage"].where(all24["OncotreeLineage"].map(lin_cnt) >= 10, "Other")
    dums = pd.get_dummies(all24[["Lin_c"]], drop_first=True, dtype=float)
    X_int = pd.concat([
        pd.Series(1.0, index=all24.index, name="const"),
        all24[["HMGCS1_x_Mixed57", "HMGCS1_z", "Is_Mixed57", "GR", "CE", "FDPS_CN", "FDPS_Expr"]],
        dums,
    ], axis=1)
    m_int = fit_ols_hc3(all24["Y"].to_numpy(), X_int.to_numpy(), target_col_idx=1)
    t_crit_int = float(stats.t.ppf(0.975, df=m_int["df_resid"]))

    # Also test genuine NextGen 3D Organoids vs 2D Adherent summary statistics from published tables!
    ng_tests = pd.read_csv(RAW / "ng3d_organoids_vs_2d_tests.csv")
    fdps_ng = ng_tests[ng_tests["Dependency"].str.contains("^FDPS ", regex=True)].iloc[0].to_dict()
    # Direct mean shift uncertainty (standard error approximation if SD not provided, plus exact difference & p)
    ea_df = pd.read_csv("https://ndownloader.figshare.com/files/64494462")
    fdps_ea = ea_df[ea_df["Dependency"].astype(str).str.startswith("FDPS ")].iloc[0].to_dict()
    # Wait - let's check Fisher z comparison for FDPS self-addiction correlation in NextGen (N=146, r=-0.0723) vs Traditional (r=-0.1276)!
    r_ng = float(fdps_ea["NextGenPearsonR"])
    n_ng = int(fdps_ea["NextGenN"])
    r_tr = float(fdps_ea["TraditionalPearsonR"])
    # Number of traditional lines with expr+crispr in ng3d_model_metadata: 880+52+154+4 = 1090
    n_tr_approx = int(((ng3d_meta["IsNextGen"] == False) & ng3d_meta["HasExprData"] & ng3d_meta["HasCRISPRData"]).sum())
    z_diff = np.arctanh(r_ng) - np.arctanh(r_tr)
    se_zdiff = float(np.sqrt(1.0 / (n_ng - 3) + 1.0 / (n_tr_approx - 3)))
    p_zdiff = float(2.0 * stats.norm.sf(abs(z_diff / se_zdiff)))

    direct_2d3d = {
        "audit_note_misclassified_57": "Confirm_3D_Organoids (N=57) contains 0 IsNextGen==True organoids (53 Mixed, 4 Unknown traditional 2DS cell lines).",
        "interaction_Mixed57_vs_True2D_HMGCS1_to_FDPS": {
            "N_total": m_int["n"],
            "N_Mixed57": int(all24["Is_Mixed57"].sum()),
            "delta_beta_interaction": m_int["beta"],
            "se_hc3": m_int["se_hc3"],
            "CI95_low": m_int["beta"] - t_crit_int * m_int["se_hc3"],
            "CI95_high": m_int["beta"] + t_crit_int * m_int["se_hc3"],
            "p_interaction": m_int["p_hc3"],
        },
        "published_NextGen_true_3D_Organoids_vs_2D_Adherent_FDPS": {
            "OrganoidsMean_N94": float(fdps_ng["OrganoidsMean"]),
            "AdherentMean_N433": float(fdps_ng["AdherentMean"]),
            "MeanDifference_3D_minus_2D": float(fdps_ng["MeanDifference"]),
            "MannWhitneyPValue": float(fdps_ng["MannWhitneyPValue"]),
            "MannWhitneyFDR": float(fdps_ng["MannWhitneyFDR"]),
            "FDPS_self_expression_addiction_NextGen_r_N146": r_ng,
            "FDPS_self_expression_addiction_Traditional_r": r_tr,
            "n_traditional_paired_in_ng3d_meta": n_tr_approx,
            "Fisher_z_diff_r_NextGen_vs_Trad": float(z_diff),
            "Fisher_z_diff_CI95_low": float(z_diff - 1.96 * se_zdiff),
            "Fisher_z_diff_CI95_high": float(z_diff + 1.96 * se_zdiff),
            "Fisher_z_diff_p": p_zdiff,
        },
        "missing_artifact_blocking_HMGCS1_in_true_3D": "Individual-model CRISPR dependency & RNA-seq TPM matrices for the 314 IsNextGen==True models (specifically 146 3DO/2DO/3DN/2DN CRISPR+Expr models in Neiswender et al. Nature 2026) are absent from DepMap 24Q4 and Figshare 29472362 (available only behind anti-bot gated depmap.org/portal/data_page/?tab=allData 'NextGen Model Manuscript 2026'), preventing direct regression of FDPS_dep ~ HMGCS1_expr in genuine 3D organoids.",
    }
    (OUT / "direct_2d_vs_3d_comparisons.json").write_text(json.dumps(direct_2d3d, indent=2), encoding="utf-8")
    print("\n=== Direct 2D vs 3D Interaction & Summary Check ===")
    print(json.dumps(direct_2d3d, indent=2))


if __name__ == "__main__":
    main()
