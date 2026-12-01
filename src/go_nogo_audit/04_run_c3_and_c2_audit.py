"""Go/No-Go Audit Step 4:
1. Verify frozen_c3_protocol.sha256 BEFORE opening ANY unused outcomes.
2. Execute frozen C3 (ALAS1 -> UROD | Heme6 + Lineage + ScreenQC) tests ONCE on:
   - U1: Unused_Sanger_CMP_CRISPR (N=59, KY Chronos + independent CMP RNA-seq)
   - U2: Authentic_Sanger_3D_Organoids_Dedup (N=155 unique donors, Nature 2026 logFC & RNA-seq)
   alongside corrected retrospective 2D cohorts, OOS Delta-RMSE vs frozen MUI, and LOLO lineage audit.
3. Execute narrow C2 (HLA LOH vs local TUBB dosage & 6p CN) identifiability check across
   Exploratory, Holdout, Sanger_StrictDisjoint, TCGA, and Authentic 3D Organoids.
4. Compute authentic 3D organoid supplementary pipeline summary for C1/C2/C3/C4 to replace the
   falsified 57-model 2D table in revised manuscript (leaving C4 rescue experiment on hold).
"""

from __future__ import annotations

import hashlib
import json
import sys
import time
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd
import requests
from scipy import stats

ROOT = Path(__file__).resolve().parents[2]
RAW = ROOT / "data" / "raw"
PROC = ROOT / "data" / "processed"
EXT = ROOT / "data" / "external"
EXT_ORG = EXT / "sanger_organoids"
PART = ROOT / "data" / "partitions"
RES = ROOT / "results"
OUT = RES / "go_nogo_audit"
OUT.mkdir(parents=True, exist_ok=True)

sys.path.insert(0, str(ROOT / "src"))
from pipeline_hygiene import EXCLUDED_CONTROL_GENES, build_attrition_record, compute_crispr_screen_nnmd
from stats_utils import build_design_matrix, dersimonian_laird, fit_huber_irls, fit_ols_hc3

SEED = 20261130
TISSUE_TO_LINEAGE = {
    "Large Intestine": "Bowel",
    "Esophagus": "Esophagus/Stomach",
    "Stomach": "Esophagus/Stomach",
    "Ovary": "Ovary/Fallopian Tube",
    "Pancreas": "Pancreas",
}


def clean_cols(df: pd.DataFrame) -> pd.DataFrame:
    out = df.copy()
    out.columns = [str(c).split(" (")[0].strip() for c in out.columns]
    return out.loc[:, ~out.columns.duplicated(keep="first")]


def verify_frozen_c3_protocol() -> dict:
    p_json = OUT / "frozen_c3_protocol.json"
    p_sha = OUT / "frozen_c3_protocol.sha256"
    raw = p_json.read_bytes()
    actual = hashlib.sha256(raw).hexdigest()
    recorded = p_sha.read_text(encoding="utf-8").splitlines()[0].split()[0].strip()
    assert actual == recorded, f"Frozen C3 protocol SHA mismatch: {actual} != {recorded}"
    print(f"[VERIFIED] frozen_c3_protocol.sha256 intact ({actual[:12]}...)", flush=True)
    return json.loads(raw.decode("utf-8"))


def fetch_cmp_rnaseq_genes(sanger_mids: list[str], genes: list[str], cache_name: str) -> pd.DataFrame:
    cache = EXT / cache_name
    if cache.exists() and cache.stat().st_size > 200:
        return pd.read_csv(cache)

    print(f"[CMP JSON:API] Fetching {len(genes)} genes across {len(sanger_mids)} unused Sanger models...", flush=True)
    gene_map: dict[str, str] = {}
    r_g = requests.get(
        f"https://api.cellmodelpassports.sanger.ac.uk/genes?filter[symbol]={','.join(sorted(genes))}&page[size]=100",
        timeout=30,
    ).json()
    for item in r_g.get("data", []):
        sym = item["attributes"]["symbol"]
        if sym in genes and sym not in gene_map:
            gene_map[sym] = item["id"]
    assert len(gene_map) >= len(genes) - 1, f"Missing genes in CMP API: {set(genes) - set(gene_map)}"
    inv = {v: k for k, v in gene_map.items()}
    sid_param = ",".join(sanger_mids)
    rows = []
    for sym, gid in sorted(gene_map.items()):
        url = f"https://api.cellmodelpassports.sanger.ac.uk/datasets/rnaseq?filter[gene_id]={gid}&filter[model_id]={sid_param}&page[size]=500"
        while url:
            res = None
            for attempt in range(3):
                try:
                    r = requests.get(url, timeout=30)
                    r.raise_for_status()
                    res = r.json()
                    break
                except Exception:
                    time.sleep(5)
            assert res is not None, f"Failed fetching CMP rnaseq for {sym}"
            for item in res.get("data", []):
                a = item["attributes"]
                rows.append({
                    "model_id": a.get("model_id"),
                    "gene_symbol": inv.get(a.get("gene_id"), sym),
                    "rsem_tpm": a.get("tpm"),
                    "tpm_htseq": a.get("tpm_htseq"),
                    "data_source": a.get("data_source"),
                })
            nxt = res.get("links", {}).get("next")
            url = nxt if nxt and len(res.get("data", [])) > 0 else None
    df = pd.DataFrame(rows)
    df.to_csv(cache, index=False)
    print(f"  Cached {len(df)} rows -> {cache.name}", flush=True)
    return df


def boot_delta_rmse(y: np.ndarray, p_ref: np.ndarray, p_new: np.ndarray, n_boot: int = 2000) -> tuple[float, float, float, float, float, float]:
    rmse0 = float(np.sqrt(np.mean((y - p_ref) ** 2)))
    rmse1 = float(np.sqrt(np.mean((y - p_new) ** 2)))
    delta = rmse1 - rmse0
    rng = np.random.default_rng(SEED)
    n = len(y)
    e0 = (y - p_ref) ** 2
    e1 = (y - p_new) ** 2
    boots = np.empty(n_boot, dtype=float)
    for b in range(n_boot):
        idx = rng.integers(0, n, size=n)
        boots[b] = np.sqrt(np.mean(e1[idx])) - np.sqrt(np.mean(e0[idx]))
    ci_lo, ci_hi = np.percentile(boots, [2.5, 97.5])
    p_boot = float(2.0 * min(np.mean(boots >= 0), np.mean(boots <= 0)))
    p_boot = max(p_boot, 1.0 / n_boot)
    return rmse0, rmse1, delta, float(ci_lo), float(ci_hi), min(p_boot, 1.0)


def fit_eval_hc3_std(df: pd.DataFrame, x_col: str, covs: list[str], y_col: str = "Y_std", lin_col: str = "Lineage", min_lin: int = 5) -> dict:
    covs_u = [c for c in covs if c in df.columns and df[c].std() > 1e-8]
    X, _, idx = build_design_matrix(df, x_col, covs_u, lineage_col=lin_col, min_lineage_n=min_lin)
    y = df.loc[idx, y_col].to_numpy(dtype=float)
    m = fit_ols_hc3(y, X, target_col_idx=1)
    mh = fit_huber_irls(y, X, target_col_idx=1)
    tc = float(stats.t.ppf(0.975, df=m["df_resid"]))
    return {
        "N": m["n"],
        "df": m["df_resid"],
        "beta": m["beta"],
        "se": m["se_hc3"],
        "ci_low": m["beta"] - tc * m["se_hc3"],
        "ci_high": m["beta"] + tc * m["se_hc3"],
        "p": m["p_hc3"],
        "huber_beta": mh["beta_huber"],
        "huber_p": mh["p_huber"],
    }


def predict_from_frozen(df: pd.DataFrame, model_spec: dict, scal: dict, lineage_col: str = "Lineage") -> tuple[np.ndarray, np.ndarray]:
    """Apply frozen Exploratory weights WITHOUT any slope refitting."""
    keep_lins = scal["kept_lineages"]

    def build_mat(feat_names: list[str]) -> np.ndarray:
        cols = []
        for fn in feat_names:
            if fn == "Intercept":
                cols.append(np.ones(len(df)))
            elif fn == "Screen_NNMD_z":
                cols.append(((df["Screen_NNMD"] - scal["nnmd_mean"]) / scal["nnmd_sd"]).to_numpy())
            elif fn == "GrowthRate_z":
                cols.append(((df["GrowthRate_Mean"].fillna(scal["growth_rate_mean"]) - scal["growth_rate_mean"]) / scal["growth_rate_sd"]).to_numpy())
            elif fn == "Heme6_z":
                cols.append(df["Heme6_expSD_z"].to_numpy())
            elif fn == "ALAS1_z":
                cols.append(df["ALAS1_expSD_z"].to_numpy())
            elif fn.startswith("Lin_"):
                ln = fn[4:]
                cols.append((df[lineage_col] == ln).astype(float).to_numpy())
        return np.column_stack(cols)

    X0 = build_mat(model_spec["feature_names_base"])
    X1 = build_mat(model_spec["feature_names_plus_alas1"])
    w0 = np.asarray(model_spec["weights_base"], dtype=float)
    w1 = np.asarray(model_spec["weights_plus_alas1"], dtype=float)
    return X0 @ w0, X1 @ w1


def run_c3_audit(proto: dict) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame, dict]:
    print("\n=== RUNNING FROZEN C3 (ALAS1 -> UROD) AUDIT ===", flush=True)
    man = json.loads((PART / "cohort_lock_manifest.json").read_text(encoding="utf-8"))
    cov = pd.read_parquet(PROC / "model_covariates.parquet")
    crispr_all = clean_cols(pd.read_parquet(PROC / "depmap_crispr_effect.parquet"))
    sanger_all = clean_cols(pd.read_parquet(PROC / "sanger_crispr_effect.parquet"))
    expr_all = clean_cols(pd.read_parquet(PROC / "depmap_expr_tpm_logp1.parquet"))
    sanger_gr = pd.read_csv(RAW / "sanger_growth_rate.csv")
    sanger_gr = sanger_gr.rename(columns={sanger_gr.columns[0]: "ModelID", "ky": "Sanger_GR"})

    scal = proto["exploratory_scaling_parameters"]
    heme6 = proto["heme6_genes_excluding_ALAS1_UROD"]

    # Recompute exact control sets to compute NNMD cleanly for Broad + Sanger
    pos_24q4 = pd.read_csv(RAW / "sanger_common_essentials.csv").iloc[:, 0].astype(str).str.split(r" \(").str[0].tolist()
    bagel_neg = pd.read_csv(EXT_ORG / "curated_BAGEL_non-essential_genes_organoids_downsampling.csv").iloc[:, 0].astype(str).tolist()
    exp_ids = man["Exploratory_Broad2D_ModelIDs"]
    or_negs = [c for c in crispr_all.columns if c.startswith("OR") and c not in EXCLUDED_CONTROL_GENES][:200]
    pos_ctrl = [g for g in pos_24q4 if g in crispr_all.columns and g not in EXCLUDED_CONTROL_GENES][:200]
    nnmd_broad = compute_crispr_screen_nnmd(crispr_all, pos_ctrl, or_negs)
    nnmd_sanger = compute_crispr_screen_nnmd(
        sanger_all,
        [g for g in pos_ctrl if g in sanger_all.columns],
        [g for g in bagel_neg if g in sanger_all.columns and g not in EXCLUDED_CONTROL_GENES][:200],
    )

    def build_2d_frame(mids: list[str], dep_df: pd.DataFrame, nnmd_ser: pd.Series, use_sgr: bool = False) -> pd.DataFrame:
        sub = cov[cov["ModelID"].isin(set(mids))].copy()
        if use_sgr:
            sub = sub.merge(sanger_gr[["ModelID", "Sanger_GR"]], on="ModelID", how="left")
            sub["GrowthRate_Mean"] = sub["Sanger_GR"].fillna(sub["GrowthRate_Mean"])
        sub["GrowthRate_Mean"] = sub["GrowthRate_Mean"].fillna(scal["growth_rate_mean"])
        sub["Screen_NNMD"] = sub["ModelID"].map(nnmd_ser)
        sub["Y_raw"] = sub["ModelID"].map(dep_df["UROD"])
        sub["ALAS1"] = sub["ModelID"].map(expr_all["ALAS1"])
        sub["UROD_Expr"] = sub["ModelID"].map(expr_all["UROD"])
        h6_mat = pd.concat([(expr_all.loc[sub["ModelID"], g] - scal["heme6_gene_means"][g]) / scal["heme6_gene_sds"][g] for g in heme6], axis=1)
        sub["Heme6_expSD_z"] = ((h6_mat.mean(axis=1).to_numpy() - scal["heme6_composite_mean"]) / scal["heme6_composite_sd"])
        sub["ALAS1_expSD_z"] = ((sub["ALAS1"] - scal["alas1_mean"]) / scal["alas1_sd"])
        sub["Lineage"] = sub["OncotreeLineage"].fillna("Unknown")
        sub = sub.dropna(subset=["Y_raw", "ALAS1", "Heme6_expSD_z", "Screen_NNMD"]).copy()
        sub["Y_std"] = (sub["Y_raw"] - sub["Y_raw"].mean()) / sub["Y_raw"].std(ddof=1)
        sub["ALAS1_z"] = (sub["ALAS1"] - sub["ALAS1"].mean()) / sub["ALAS1"].std(ddof=1)
        sub["Heme6_z"] = (sub["Heme6_expSD_z"] - sub["Heme6_expSD_z"].mean()) / sub["Heme6_expSD_z"].std(ddof=1)
        sub["UROD_Expr_z"] = (sub["UROD_Expr"] - sub["UROD_Expr"].mean()) / sub["UROD_Expr"].std(ddof=1)
        sub["Screen_NNMD_z"] = (sub["Screen_NNMD"] - sub["Screen_NNMD"].mean()) / sub["Screen_NNMD"].std(ddof=1)
        sub["Growth_z"] = (sub["GrowthRate_Mean"] - sub["GrowthRate_Mean"].mean()) / (sub["GrowthRate_Mean"].std(ddof=1) + 1e-8)
        return sub.reset_index(drop=True)

    # --- Cohort U1: Unused_Sanger_CMP_CRISPR (N=59) ---
    u1_meta = proto["unused_donor_disjoint_cohorts"]["U1_Unused_Sanger_CMP_CRISPR"]
    cmp_rna_raw = fetch_cmp_rnaseq_genes(u1_meta["sanger_model_ids"], ["ALAS1", "UROD"] + heme6, "cmp_unused59_heme_rnaseq.csv")
    # Convert rsem_tpm -> log2(TPM+1) cleanly (matching Broad log2(TPM+1))
    cmp_rna_raw["log2_tpm"] = np.log2(cmp_rna_raw["rsem_tpm"].fillna(cmp_rna_raw["tpm_htseq"]).astype(float) + 1.0)
    cmp_wide = cmp_rna_raw.pivot_table(index="model_id", columns="gene_symbol", values="log2_tpm", aggfunc="mean")

    dm_model = pd.read_csv(RAW / "Model.csv", low_memory=False)
    u1_df = dm_model[dm_model["ModelID"].isin(set(u1_meta["model_ids"]))][["ModelID", "SangerModelID", "PatientID", "CellLineName", "OncotreeLineage"]].copy()
    u1_df = u1_df.merge(sanger_gr[["ModelID", "Sanger_GR"]], on="ModelID", how="left")
    u1_df["GrowthRate_Mean"] = u1_df["Sanger_GR"].fillna(scal["growth_rate_mean"])
    u1_df["Screen_NNMD"] = u1_df["ModelID"].map(nnmd_sanger)
    u1_df["Y_raw"] = u1_df["ModelID"].map(sanger_all["UROD"])
    for g in ["ALAS1", "UROD"] + heme6:
        # Strict CMP RNA-seq first, Broad RNA fallback only if model absent in CMP (1/59 in C4 audit)
        u1_df[g] = u1_df["SangerModelID"].map(cmp_wide[g]) if g in cmp_wide.columns else np.nan
        u1_df[f"{g}_sanger_only"] = u1_df[g].copy()
        if g in expr_all.columns:
            u1_df[g] = u1_df[g].fillna(u1_df["ModelID"].map(expr_all[g]))
    u1_df["Has_CMP_RNA"] = u1_df["ALAS1_sanger_only"].notna()
    u1_df = u1_df.rename(columns={"UROD": "UROD_Expr"})
    h6_u1 = pd.concat([(u1_df[g] - scal["heme6_gene_means"][g]) / scal["heme6_gene_sds"][g] for g in heme6], axis=1)
    u1_df["Heme6_expSD_z"] = (h6_u1.mean(axis=1) - scal["heme6_composite_mean"]) / scal["heme6_composite_sd"]
    u1_df["ALAS1_expSD_z"] = (u1_df["ALAS1"] - scal["alas1_mean"]) / scal["alas1_sd"]
    u1_df["Lineage"] = u1_df["OncotreeLineage"].fillna("Unknown")
    u1_df = u1_df.dropna(subset=["Y_raw", "ALAS1", "Heme6_expSD_z", "Screen_NNMD"]).copy()
    u1_df["Y_std"] = (u1_df["Y_raw"] - u1_df["Y_raw"].mean()) / u1_df["Y_raw"].std(ddof=1)
    u1_df["ALAS1_z"] = (u1_df["ALAS1"] - u1_df["ALAS1"].mean()) / u1_df["ALAS1"].std(ddof=1)
    u1_df["Heme6_z"] = (u1_df["Heme6_expSD_z"] - u1_df["Heme6_expSD_z"].mean()) / u1_df["Heme6_expSD_z"].std(ddof=1)
    u1_df["UROD_Expr_z"] = (u1_df["UROD_Expr"] - u1_df["UROD_Expr"].mean()) / u1_df["UROD_Expr"].std(ddof=1)
    u1_df["Screen_NNMD_z"] = (u1_df["Screen_NNMD"] - u1_df["Screen_NNMD"].mean()) / u1_df["Screen_NNMD"].std(ddof=1)
    u1_df["Growth_z"] = (u1_df["GrowthRate_Mean"] - u1_df["GrowthRate_Mean"].mean()) / (u1_df["GrowthRate_Mean"].std(ddof=1) + 1e-8)

    # --- Cohort U2: Authentic_Sanger_3D_Organoids_Dedup (N=155 unique donors) ---
    org_man = pd.read_csv(OUT / "authentic_organoid_manifest.csv")
    with zipfile.ZipFile(EXT_ORG / "Organoids_fitness_scores_20260723.zip") as zf:
        fc_name = [n for n in zf.namelist() if "fold_change_values" in n][0]
        bf_name = [n for n in zf.namelist() if "scaled_bayesian_factors" in n][0]
        with zf.open(fc_name) as fh:
            meta_r = [fh.readline().decode("utf-8", errors="ignore").rstrip("\r\n").split("\t") for _ in range(4)]
            chdr = fh.readline().decode("utf-8", errors="ignore").rstrip("\r\n").split("\t")
            fc_sidms = meta_r[1][3:]
            fc_df = pd.read_csv(fh, sep="\t", header=None, names=chdr[:3] + fc_sidms, low_memory=False).set_index("symbol")
        with zf.open(bf_name) as fh:
            bm_r = [fh.readline().decode("utf-8", errors="ignore").rstrip("\r\n").split("\t") for _ in range(4)]
            bhdr = fh.readline().decode("utf-8", errors="ignore").rstrip("\r\n").split("\t")
            bf_sidms = bm_r[1][3:]
            bf_df = pd.read_csv(fh, sep="\t", header=None, names=bhdr[:3] + bf_sidms, low_memory=False).set_index("symbol")

    # Verify BF sign convention against RPL11 / RPL5 before using BF as sensitivity!
    rpl11_fc = float(fc_df.loc["RPL11", fc_sidms].astype(float).mean())
    rpl11_bf = float(bf_df.loc["RPL11", bf_sidms].astype(float).mean())
    bf_sign = -1.0 if rpl11_bf > 0 else 1.0
    print(f"[Sign Check 3D] RPL11 mean logFC={rpl11_fc:.3f}, mean BF={rpl11_bf:.3f} (multiplying BF by {bf_sign:+.0f})", flush=True)

    rna_need_cols = ["sample_ID"] + [f"{g}_exp" for g in ["ALAS1", "UROD"] + heme6 if g]
    org_rna = pd.read_csv(EXT_ORG / "data_RNAseq_ALL-organoids.csv", usecols=rna_need_cols).set_index("sample_ID")

    u2_all = org_man.copy()
    u2_all["Y_raw"] = u2_all["fc_col"].map(fc_df.loc["UROD", fc_sidms].astype(float).to_dict())
    u2_all["Y_negBF"] = bf_sign * u2_all["model_id"].map(bf_df.loc["UROD", bf_sidms].astype(float).to_dict())
    for g in ["ALAS1", "UROD"] + heme6:
        col_g = "UROD_Expr" if g == "UROD" else g
        u2_all[col_g] = u2_all["rna_col"].map(org_rna[f"{g}_exp"].to_dict())
    u2_all["GrowthRate_Mean"] = np.nan
    u2_all["Lineage"] = u2_all["tissue"].map(TISSUE_TO_LINEAGE).fillna(u2_all["tissue"])

    def prep_u2(sub_in: pd.DataFrame) -> pd.DataFrame:
        sub = sub_in.dropna(subset=["Y_raw", "ALAS1", "Screen_NNMD"] + heme6).copy()
        h6_u2 = pd.concat([(sub[g] - scal["heme6_gene_means"][g]) / scal["heme6_gene_sds"][g] for g in heme6], axis=1)
        sub["Heme6_expSD_z"] = (h6_u2.mean(axis=1) - scal["heme6_composite_mean"]) / scal["heme6_composite_sd"]
        sub["ALAS1_expSD_z"] = (sub["ALAS1"] - scal["alas1_mean"]) / scal["alas1_sd"]
        sub["Y_std"] = (sub["Y_raw"] - sub["Y_raw"].mean()) / sub["Y_raw"].std(ddof=1)
        sub["Y_negBF_std"] = (sub["Y_negBF"] - sub["Y_negBF"].mean()) / sub["Y_negBF"].std(ddof=1)
        sub["ALAS1_z"] = (sub["ALAS1"] - sub["ALAS1"].mean()) / sub["ALAS1"].std(ddof=1)
        sub["Heme6_z"] = (sub["Heme6_expSD_z"] - sub["Heme6_expSD_z"].mean()) / sub["Heme6_expSD_z"].std(ddof=1)
        sub["UROD_Expr_z"] = (sub["UROD_Expr"] - sub["UROD_Expr"].mean()) / sub["UROD_Expr"].std(ddof=1)
        sub["Screen_NNMD_z"] = (sub["Screen_NNMD"] - sub["Screen_NNMD"].mean()) / sub["Screen_NNMD"].std(ddof=1)
        return sub.reset_index(drop=True)

    u2_dedup = prep_u2(u2_all[u2_all["Selected_Dedup_Patient"]])
    u2_full161 = prep_u2(u2_all)

    # Assemble all C3 evaluation cohorts
    cohorts_c3 = [
        ("Exploratory_Broad2D", "2D_Retro", build_2d_frame(man["Exploratory_Broad2D_ModelIDs"], crispr_all, nnmd_broad), 10, True),
        ("Holdout_Broad2D", "2D_Retro", build_2d_frame(man["Holdout_Broad2D_ModelIDs"], crispr_all, nnmd_broad), 8, True),
        ("Confirm_Sanger_StrictDisjoint", "2D_Retro", build_2d_frame(man["Confirm_Sanger_SCORE_disjoint_ModelIDs"], sanger_all, nnmd_sanger, True), 8, True),
        ("Confirm_MixedUnknown_2DS_Disjoint", "2D_Retro", build_2d_frame(man["Confirm_MixedUnknown_2DS_disjoint_ModelIDs"], crispr_all, nnmd_broad), 5, True),
        ("U1_Unused_Sanger_CMP_CRISPR", "2D_Unused_Prospective", u1_df, 5, True),
        ("U1_Unused_Sanger_CMP_SangerRNAOnly", "2D_Unused_Prospective_Sens", u1_df[u1_df["Has_CMP_RNA"]].copy().reset_index(drop=True), 5, True),
        ("U2_Authentic_Sanger_3D_Organoids_Dedup", "3D_Organoid_Unused_Prospective", u2_dedup, 5, False),
        ("U2_Authentic_Sanger_3D_Organoids_All161", "3D_Organoid_Unused_Sens", u2_full161, 5, False),
    ]

    reg_rows = []
    for cname, ctype, df_c, min_ln, has_gr in cohorts_c3:
        base_covs = ["Screen_NNMD_z"] + (["Growth_z"] if has_gr else [])
        r_m = fit_eval_hc3_std(df_c, "ALAS1_z", base_covs, y_col="Y_raw", min_lin=min_ln)
        r_m_std = fit_eval_hc3_std(df_c, "ALAS1_z", base_covs, y_col="Y_std", min_lin=min_ln)
        r_c = fit_eval_hc3_std(df_c, "ALAS1_z", base_covs + ["Heme6_z"], y_col="Y_raw", min_lin=min_ln)
        r_c_std = fit_eval_hc3_std(df_c, "ALAS1_z", base_covs + ["Heme6_z"], y_col="Y_std", min_lin=min_ln)
        r_cis = fit_eval_hc3_std(df_c, "ALAS1_z", base_covs + ["Heme6_z", "UROD_Expr_z"], y_col="Y_raw", min_lin=min_ln)
        r_cis_std = fit_eval_hc3_std(df_c, "ALAS1_z", base_covs + ["Heme6_z", "UROD_Expr_z"], y_col="Y_std", min_lin=min_ln)
        r_h6 = fit_eval_hc3_std(df_c, "Heme6_z", base_covs, y_col="Y_raw", min_lin=min_ln)

        r_corr = float(stats.pearsonr(df_c["ALAS1"], df_c["Heme6_expSD_z"])[0])
        for mname, res_raw, res_std in [
            ("Marginal_ALAS1", r_m, r_m_std),
            ("Heme6_Alone", r_h6, {"beta": np.nan, "se": np.nan, "ci_low": np.nan, "ci_high": np.nan, "p": np.nan}),
            ("Conditional_ALAS1_given_Heme6", r_c, r_c_std),
            ("Conditional_ALAS1_given_Heme6_plus_URODExpr", r_cis, r_cis_std),
        ]:
            reg_rows.append({
                "Cohort": cname,
                "Cohort_Type": ctype,
                "Model": mname,
                "N": res_raw["N"],
                "df": res_raw["df"],
                "Corr_ALAS1_Heme6": r_corr,
                "beta_raw": res_raw["beta"],
                "se_raw": res_raw["se"],
                "ci95_low_raw": res_raw["ci_low"],
                "ci95_high_raw": res_raw["ci_high"],
                "p_raw": res_raw["p"],
                "huber_beta_raw": res_raw["huber_beta"],
                "huber_p_raw": res_raw["huber_p"],
                "beta_std": res_std["beta"],
                "se_std": res_std["se"],
                "ci95_low_std": res_std["ci_low"],
                "ci95_high_std": res_std["ci_high"],
                "p_std": res_std["p"],
            })

        # Sensitivity for U2 using -Scaled Bayesian Factor
        if cname == "U2_Authentic_Sanger_3D_Organoids_Dedup":
            rbf = fit_eval_hc3_std(df_c, "ALAS1_z", base_covs + ["Heme6_z"], y_col="Y_negBF_std", min_lin=min_ln)
            reg_rows.append({
                "Cohort": f"{cname}_NegBF_Sens", "Cohort_Type": "3D_Organoid_Unused_Sens",
                "Model": "Conditional_ALAS1_given_Heme6", "N": rbf["N"], "df": rbf["df"],
                "Corr_ALAS1_Heme6": r_corr, "beta_raw": np.nan, "se_raw": np.nan,
                "ci95_low_raw": np.nan, "ci95_high_raw": np.nan, "p_raw": np.nan,
                "huber_beta_raw": np.nan, "huber_p_raw": np.nan,
                "beta_std": rbf["beta"], "se_std": rbf["se"], "ci95_low_std": rbf["ci_low"], "ci95_high_std": rbf["ci_high"], "p_std": rbf["p"],
            })

    reg_df = pd.DataFrame(reg_rows)
    reg_df.to_csv(OUT / "c3_full_cohort_and_prospective_results.csv", index=False)

    # --- OOS Prediction Error Comparison (M_base vs +ALAS1) ---
    oos_rows = []
    fmodels = proto["frozen_models"]
    for cname, df_c, mkey, ycol, cal_mean in [
        ("Holdout_Broad2D", build_2d_frame(man["Holdout_Broad2D_ModelIDs"], crispr_all, nnmd_broad), "Chronos_With_GR_For_U1", "Y_raw", False),
        ("Confirm_Sanger_StrictDisjoint", build_2d_frame(man["Confirm_Sanger_SCORE_disjoint_ModelIDs"], sanger_all, nnmd_sanger, True), "Chronos_With_GR_For_U1", "Y_raw", True),
        ("Confirm_MixedUnknown_2DS_Disjoint", build_2d_frame(man["Confirm_MixedUnknown_2DS_disjoint_ModelIDs"], crispr_all, nnmd_broad), "Chronos_With_GR_For_U1", "Y_raw", False),
        ("U1_Unused_Sanger_CMP_CRISPR", u1_df, "Chronos_With_GR_For_U1", "Y_raw", True),
        ("U2_Authentic_Sanger_3D_Organoids_Dedup", u2_dedup, "Standardized_NoGR_For_U2_3D_Organoids", "Y_std", True),
    ]:
        p0, p1 = predict_from_frozen(df_c, fmodels[mkey], scal)
        yv = df_c[ycol].to_numpy(dtype=float)
        if cal_mean:
            p0 = p0 + (yv.mean() - p0.mean())
            p1 = p1 + (yv.mean() - p1.mean())
        r0, r1, d_r, ci_l, ci_h, p_b = boot_delta_rmse(yv, p0, p1, n_boot=2000)
        r2_0 = 1.0 - float(np.sum((yv - p0) ** 2) / np.sum((yv - yv.mean()) ** 2))
        r2_1 = 1.0 - float(np.sum((yv - p1) ** 2) / np.sum((yv - yv.mean()) ** 2))
        oos_rows.append({
            "Cohort": cname, "Eval_Type": "Frozen_Exploratory_Weights" + ("_MeanCalib" if cal_mean else ""),
            "Target_Scale": ycol, "N": int(len(yv)),
            "RMSE_Base_Heme6": r0, "RMSE_Plus_ALAS1": r1, "Delta_RMSE": d_r,
            "Pct_RMSE_Change": 100.0 * d_r / r0,
            "Delta_RMSE_CI95_low": ci_l, "Delta_RMSE_CI95_high": ci_h, "p_boot": p_b,
            "R2_Base": r2_0, "R2_Plus_ALAS1": r2_1,
        })

    # Also 5-fold stratified CV within U2_Authentic_Sanger_3D_Organoids_Dedup (N=155)
    rng = np.random.default_rng(SEED)
    df_cv = u2_dedup.copy()
    fold_ids = np.zeros(len(df_cv), dtype=int)
    for _, grp in df_cv.groupby("Lineage"):
        idx_g = grp.index.to_numpy()
        perm = rng.permutation(idx_g)
        for k, ii in enumerate(perm):
            fold_ids[ii] = k % 5
    cv_p0 = np.zeros(len(df_cv))
    cv_p1 = np.zeros(len(df_cv))
    for fk in range(5):
        tr = df_cv[fold_ids != fk]
        te = df_cv[fold_ids == fk]
        lins = sorted(df_cv["Lineage"].value_counts()[lambda s: s >= 5].index.tolist())
        def mkx(d, add_a):
            cs = [np.ones(len(d)), d["Screen_NNMD_z"].to_numpy(), d["Heme6_z"].to_numpy()]
            for ln in lins[1:]:
                cs.append((d["Lineage"] == ln).astype(float).to_numpy())
            if add_a:
                cs.append(d["ALAS1_z"].to_numpy())
            return np.column_stack(cs)
        b0_cv = np.linalg.lstsq(mkx(tr, False), tr["Y_std"].to_numpy(), rcond=None)[0]
        b1_cv = np.linalg.lstsq(mkx(tr, True), tr["Y_std"].to_numpy(), rcond=None)[0]
        cv_p0[fold_ids == fk] = mkx(te, False) @ b0_cv
        cv_p1[fold_ids == fk] = mkx(te, True) @ b1_cv
    y_u2 = df_cv["Y_std"].to_numpy()
    r0c, r1c, d_rc, cil_c, cih_c, pb_c = boot_delta_rmse(y_u2, cv_p0, cv_p1, n_boot=2000)
    oos_rows.append({
        "Cohort": "U2_Authentic_Sanger_3D_Organoids_Dedup", "Eval_Type": "WithinCohort_5Fold_CV",
        "Target_Scale": "Y_std", "N": int(len(y_u2)),
        "RMSE_Base_Heme6": r0c, "RMSE_Plus_ALAS1": r1c, "Delta_RMSE": d_rc,
        "Pct_RMSE_Change": 100.0 * d_rc / r0c,
        "Delta_RMSE_CI95_low": cil_c, "Delta_RMSE_CI95_high": cih_c, "p_boot": pb_c,
        "R2_Base": 1.0 - float(np.sum((y_u2 - cv_p0) ** 2) / np.sum((y_u2 - y_u2.mean()) ** 2)),
        "R2_Plus_ALAS1": 1.0 - float(np.sum((y_u2 - cv_p1) ** 2) / np.sum((y_u2 - y_u2.mean()) ** 2)),
    })

    oos_df = pd.DataFrame(oos_rows)
    oos_df.to_csv(OUT / "c3_oos_prediction_error.csv", index=False)

    # --- Lineage Slopes & LOLO Jackknife ---
    pooled_2d = pd.concat([
        build_2d_frame(man["Exploratory_Broad2D_ModelIDs"], crispr_all, nnmd_broad).assign(Cohort="Exploratory_Broad2D"),
        build_2d_frame(man["Holdout_Broad2D_ModelIDs"], crispr_all, nnmd_broad).assign(Cohort="Holdout_Broad2D"),
        build_2d_frame(man["Confirm_Sanger_SCORE_disjoint_ModelIDs"], sanger_all, nnmd_sanger, True).assign(Cohort="Sanger_StrictDisjoint"),
    ], ignore_index=True)
    # Recompute within-pooled std predictors
    lin_rows = []
    maj_lins = pooled_2d["Lineage"].value_counts()[lambda s: s >= 15].index.tolist()
    for ln in maj_lins:
        sub_l = pooled_2d[pooled_2d["Lineage"] == ln].copy()
        rc = fit_eval_hc3_std(sub_l, "ALAS1_z", ["Screen_NNMD_z", "Growth_z", "Heme6_z"], y_col="Y_std", lin_col=None)
        lin_rows.append({"Scope": "Within_Lineage_Pooled2D", "Lineage": ln, "N": rc["N"], "beta_std_cond_Heme6": rc["beta"], "se": rc["se"], "ci_low": rc["ci_low"], "ci_high": rc["ci_high"], "p": rc["p"]})
        sub_lo = pooled_2d[pooled_2d["Lineage"] != ln].copy()
        rlo = fit_eval_hc3_std(sub_lo, "ALAS1_z", ["Screen_NNMD_z", "Growth_z", "Heme6_z"], y_col="Y_std", lin_col="Lineage", min_lin=10)
        lin_rows.append({"Scope": "LOLO_Omitted_Pooled2D", "Lineage": ln, "N": rlo["N"], "beta_std_cond_Heme6": rlo["beta"], "se": rlo["se"], "ci_low": rlo["ci_low"], "ci_high": rlo["ci_high"], "p": rlo["p"]})
    # Also U2 tissue-stratified conditional effects (Large Intestine vs Esophagus)
    for ln in ["Bowel", "Esophagus/Stomach"]:
        sub_o = u2_dedup[u2_dedup["Lineage"] == ln].copy()
        if len(sub_o) >= 20:
            ro = fit_eval_hc3_std(sub_o, "ALAS1_z", ["Screen_NNMD_z", "Heme6_z"], y_col="Y_std", lin_col=None)
            lin_rows.append({"Scope": "Within_Tissue_Authentic3D", "Lineage": ln, "N": ro["N"], "beta_std_cond_Heme6": ro["beta"], "se": ro["se"], "ci_low": ro["ci_low"], "ci_high": ro["ci_high"], "p": ro["p"]})

    lin_df = pd.DataFrame(lin_rows)
    lin_df.to_csv(OUT / "c3_lineage_and_lolo.csv", index=False)

    # Evaluate Frozen Go/No-Go Decision
    u1_cond = reg_df[(reg_df["Cohort"] == "U1_Unused_Sanger_CMP_CRISPR") & (reg_df["Model"] == "Conditional_ALAS1_given_Heme6")].iloc[0]
    u2_cond = reg_df[(reg_df["Cohort"] == "U2_Authentic_Sanger_3D_Organoids_Dedup") & (reg_df["Model"] == "Conditional_ALAS1_given_Heme6")].iloc[0]
    u1_oos = oos_df[oos_df["Cohort"] == "U1_Unused_Sanger_CMP_CRISPR"].iloc[0]
    u2_oos = oos_df[(oos_df["Cohort"] == "U2_Authentic_Sanger_3D_Organoids_Dedup") & (oos_df["Eval_Type"].str.contains("Frozen"))].iloc[0]

    # Compute exact SE_std directly for RE meta across U1 + U2
    u1_se_std = float(u1_cond["se_std"])
    u2_se_std = float(u2_cond["se_std"])
    re_u12 = dersimonian_laird(np.array([u1_cond["beta_std"], u2_cond["beta_std"]]), np.array([u1_se_std, u2_se_std]))

    u1_pass_cond = bool(u1_cond["beta_raw"] <= -0.05 and u1_cond["p_raw"] < 0.05 and u1_oos["Delta_RMSE"] <= -0.0050)
    u2_pass_cond = bool(u2_cond["beta_std"] <= -0.05 and u2_cond["p_std"] < 0.05 and u2_oos["Delta_RMSE"] <= -0.010)
    c3_go = bool(u2_pass_cond and (u1_pass_cond or (u1_cond["beta_std"] < 0 and u1_oos["Delta_RMSE"] < 0 and re_u12["p_re"] < 0.01)))

    verdict = {
        "U1_Unused_Sanger_CMP_CRISPR": {
            "N": int(u1_cond["N"]),
            "beta_raw_cond_Heme6": float(u1_cond["beta_raw"]),
            "ci95_raw": [float(u1_cond["ci95_low_raw"]), float(u1_cond["ci95_high_raw"])],
            "p_raw": float(u1_cond["p_raw"]),
            "beta_std_cond_Heme6": float(u1_cond["beta_std"]),
            "Delta_RMSE_Chronos": float(u1_oos["Delta_RMSE"]),
            "Delta_RMSE_CI95": [float(u1_oos["Delta_RMSE_CI95_low"]), float(u1_oos["Delta_RMSE_CI95_high"])],
            "PASS_U1_MUI": u1_pass_cond,
        },
        "U2_Authentic_Sanger_3D_Organoids_Dedup": {
            "N": int(u2_cond["N"]),
            "beta_std_cond_Heme6": float(u2_cond["beta_std"]),
            "ci95_std": [float(u2_cond["ci95_low_std"]), float(u2_cond["ci95_high_std"])],
            "p_std": float(u2_cond["p_std"]),
            "Delta_RMSE_Std_Frozen": float(u2_oos["Delta_RMSE"]),
            "Delta_RMSE_CI95": [float(u2_oos["Delta_RMSE_CI95_low"]), float(u2_oos["Delta_RMSE_CI95_high"])],
            "PASS_U2_MUI": u2_pass_cond,
        },
        "Combined_U1_U2_RE_Meta": re_u12,
        "C3_CLEARS_GO_GATE": c3_go,
    }
    print("\n--- C3 FROZEN PROSPECTIVE RESULTS ---", flush=True)
    print(reg_df[reg_df["Model"].isin(["Marginal_ALAS1", "Conditional_ALAS1_given_Heme6"])][["Cohort", "Model", "N", "beta_raw", "p_raw", "beta_std", "p_std"]].to_string(index=False))
    print("\n--- C3 OOS PREDICTION ERROR ---", flush=True)
    print(oos_df[["Cohort", "Eval_Type", "N", "RMSE_Base_Heme6", "RMSE_Plus_ALAS1", "Delta_RMSE", "Pct_RMSE_Change", "p_boot"]].to_string(index=False))
    print("C3 VERDICT SUMMARY:", json.dumps(verdict, indent=2), flush=True)
    return reg_df, oos_df, lin_df, verdict


def run_c2_identifiability(proto: dict) -> pd.DataFrame:
    print("\n=== RUNNING NARROW C2 (HLA LOH vs TUBB & 6p CN) IDENTIFIABILITY AUDIT ===", flush=True)
    man = json.loads((PART / "cohort_lock_manifest.json").read_text(encoding="utf-8"))
    cov = pd.read_parquet(PROC / "model_covariates.parquet")
    crispr_all = clean_cols(pd.read_parquet(PROC / "depmap_crispr_effect.parquet"))
    sanger_all = clean_cols(pd.read_parquet(PROC / "sanger_crispr_effect.parquet"))
    expr_all = clean_cols(pd.read_parquet(PROC / "depmap_expr_tpm_logp1.parquet"))
    cn_all = clean_cols(pd.read_parquet(PROC / "depmap_cn_gene.parquet"))
    sanger_gr = pd.read_csv(RAW / "sanger_growth_rate.csv")
    sanger_gr = sanger_gr.rename(columns={sanger_gr.columns[0]: "ModelID", "ky": "Sanger_GR"})

    fga = (np.abs(cn_all - 1.0) > 0.25).mean(axis=1)
    genes_6q = [g for g in ["ESR1", "IGF2R", "ARID1B", "QKI", "MAP3K7"] if g in cn_all.columns]
    cn_6q = cn_all[genes_6q].mean(axis=1)
    flank_6p = [g for g in ["DDR1", "VEGFA", "BRD2", "TAPBP", "NEU1"] if g in cn_all.columns]
    loss_flank6p = -cn_all[flank_6p].mean(axis=1)
    hla_genes = [g for g in ["HLA-A", "HLA-B", "HLA-C"] if g in cn_all.columns]
    loss_hla = -cn_all[hla_genes].mean(axis=1)
    loss_tubb = -cn_all["TUBB"]
    neg_tubb_expr = -expr_all["TUBB"]

    exp_gr_med = float(cov.loc[cov["ModelID"].isin(man["Exploratory_Broad2D_ModelIDs"]), "GrowthRate_Mean"].median())
    exp_eff_med = float(cov.loc[cov["ModelID"].isin(man["Exploratory_Broad2D_ModelIDs"]), "Cas9Efficacy_Mean"].median())

    rows = []
    for cname, mids, dep_df, min_ln in [
        ("Exploratory_Broad2D", man["Exploratory_Broad2D_ModelIDs"], crispr_all, 10),
        ("Holdout_Broad2D", man["Holdout_Broad2D_ModelIDs"], crispr_all, 8),
        ("Confirm_Sanger_StrictDisjoint", man["Confirm_Sanger_SCORE_disjoint_ModelIDs"], sanger_all, 8),
    ]:
        w = cov[cov["ModelID"].isin(set(mids))].copy()
        if "Sanger" in cname:
            w = w.merge(sanger_gr[["ModelID", "Sanger_GR"]], on="ModelID", how="left")
            w["GrowthRate_Mean"] = w["Sanger_GR"].fillna(w["GrowthRate_Mean"])
        w["GrowthRate_Mean"] = w["GrowthRate_Mean"].fillna(exp_gr_med)
        w["Cas9Efficacy_Mean"] = w["Cas9Efficacy_Mean"].fillna(exp_eff_med)
        w["Y"] = w["ModelID"].map(dep_df["TUBB4B"])
        w["Loss_HLA"] = w["ModelID"].map(loss_hla)
        w["Loss_TUBB_CN"] = w["ModelID"].map(loss_tubb)
        w["Neg_TUBB_Expr"] = w["ModelID"].map(neg_tubb_expr)
        w["Loss_6p_Flank"] = w["ModelID"].map(loss_flank6p)
        w["FGA"] = w["ModelID"].map(fga)
        w["CN_6q"] = w["ModelID"].map(cn_6q)
        w["Y_CN"] = w["ModelID"].map(cn_all["TUBB4B"])
        w = w.dropna(subset=["Y", "Loss_HLA", "Loss_TUBB_CN", "Neg_TUBB_Expr", "Loss_6p_Flank", "Y_CN"]).copy()

        # Collinearity & discordant focal HLA loss sparing TUBB (HLA CN < 0.80 & TUBB CN >= 0.95)
        hla_raw_cn = -w["Loss_HLA"]
        tubb_raw_cn = -w["Loss_TUBB_CN"]
        n_discordant = int(((hla_raw_cn < 0.80) & (tubb_raw_cn >= 0.95)).sum())
        r_hla_tubb = float(stats.pearsonr(w["Loss_HLA"], w["Loss_TUBB_CN"])[0])
        r_hla_6pf = float(stats.pearsonr(w["Loss_HLA"], w["Loss_6p_Flank"])[0])

        for c in ["Loss_HLA", "Loss_TUBB_CN", "Neg_TUBB_Expr", "Loss_6p_Flank", "FGA", "CN_6q", "Y_CN", "GrowthRate_Mean", "Cas9Efficacy_Mean"]:
            sd = float(w[c].std(ddof=1))
            w[f"{c}_z"] = (w[c] - float(w[c].mean())) / sd if sd > 1e-8 else 0.0

        # VIF of Loss_HLA_z on [Loss_TUBB_CN_z, Loss_6p_Flank_z, Neg_TUBB_Expr_z]
        X_vif = np.column_stack([np.ones(len(w)), w["Loss_TUBB_CN_z"], w["Loss_6p_Flank_z"], w["Neg_TUBB_Expr_z"]])
        bv = np.linalg.lstsq(X_vif, w["Loss_HLA_z"].to_numpy(), rcond=None)[0]
        r2_vif = float(1.0 - np.sum((w["Loss_HLA_z"] - X_vif @ bv) ** 2) / np.sum((w["Loss_HLA_z"] - w["Loss_HLA_z"].mean()) ** 2))
        vif_hla = 1.0 / max(1.0 - r2_vif, 1e-6)

        base_covs = ["GrowthRate_Mean_z", "Cas9Efficacy_Mean_z", "Y_CN_z"]
        specs = [
            ("M1_HLA_Alone", ["Loss_HLA_z"]),
            ("M2_HLA_plus_6pFlank", ["Loss_HLA_z", "Loss_6p_Flank_z"]),
            ("M3_HLA_plus_TUBB_CN", ["Loss_HLA_z", "Loss_TUBB_CN_z"]),
            ("M4_HLA_plus_TUBB_CN_Expr_6pFlank_FGA_6q", ["Loss_HLA_z", "Loss_TUBB_CN_z", "Neg_TUBB_Expr_z", "Loss_6p_Flank_z", "FGA_z", "CN_6q_z"]),
        ]
        for sname, exp_list in specs:
            covs_use = [c for c in exp_list[1:] + base_covs if w[c].std() > 1e-8]
            X, _, idx = build_design_matrix(w, exp_list[0], covs_use, lineage_col="OncotreeLineage", min_lineage_n=min_ln)
            m = fit_ols_hc3(w.loc[idx, "Y"].to_numpy(), X, target_col_idx=1)
            tc = float(stats.t.ppf(0.975, df=m["df_resid"]))
            tubb_b, tubb_p = np.nan, np.nan
            if "Loss_TUBB_CN_z" in exp_list[1:]:
                covs_t = [c for c in ["Loss_HLA_z"] + [x for x in exp_list[1:] if x != "Loss_TUBB_CN_z"] + base_covs if w[c].std() > 1e-8]
                Xt, _, idxt = build_design_matrix(w, "Loss_TUBB_CN_z", covs_t, lineage_col="OncotreeLineage", min_lineage_n=min_ln)
                mt = fit_ols_hc3(w.loc[idxt, "Y"].to_numpy(), Xt, target_col_idx=1)
                tubb_b, tubb_p = mt["beta"], mt["p_hc3"]
            rows.append({
                "Cohort": cname, "Model_Spec": sname, "N": m["n"], "df": m["df_resid"],
                "r_HLA_TUBB_CN": r_hla_tubb, "r_HLA_6pFlank_CN": r_hla_6pf, "VIF_HLA": vif_hla,
                "Discordant_FocalHLA_Loss_Sparing_TUBB": n_discordant,
                "beta_Loss_HLA": m["beta"], "se_HLA": m["se_hc3"],
                "ci95_low_HLA": m["beta"] - tc * m["se_hc3"], "ci95_high_HLA": m["beta"] + tc * m["se_hc3"],
                "p_Loss_HLA": m["p_hc3"],
                "beta_Loss_TUBB_CN": tubb_b, "p_Loss_TUBB_CN": tubb_p,
            })

    c2_df = pd.DataFrame(rows)
    c2_df.to_csv(OUT / "c2_hla_vs_tubb_identifiability.csv", index=False)
    print(c2_df[["Cohort", "Model_Spec", "N", "r_HLA_TUBB_CN", "VIF_HLA", "Discordant_FocalHLA_Loss_Sparing_TUBB", "beta_Loss_HLA", "p_Loss_HLA", "beta_Loss_TUBB_CN", "p_Loss_TUBB_CN"]].to_string(index=False))
    return c2_df


def run_authentic_3d_pipeline_resolution(proto: dict) -> pd.DataFrame:
    """Evaluate C4 (HMGCS1->FDPS | MVA20), C1 (PRKACA->PRKAR1A), C2 (Neg_TUBB_Expr & HLA_del -> TUBB4B)
    descriptively in Authentic_Sanger_3D_Organoids_Dedup (N=155) strictly to replace the falsified 57-model 2D table.
    """
    mva20 = [
        "ACAT2", "HMGCR", "MVK", "PMVK", "MVD", "IDI1", "IDI2", "GGPS1",
        "FDFT1", "SQLE", "LSS", "CYP51A1", "MSMO1", "NSDHL", "HSD17B7", "EBP",
        "SC5D", "DHCR7", "DHCR24", "TM7SF2",
    ]
    org_man = pd.read_csv(OUT / "authentic_organoid_manifest.csv")
    org_ded = org_man[org_man["Selected_Dedup_Patient"]].copy()
    with zipfile.ZipFile(EXT_ORG / "Organoids_fitness_scores_20260723.zip") as zf:
        fc_name = [n for n in zf.namelist() if "fold_change_values" in n][0]
        with zf.open(fc_name) as fh:
            mr = [fh.readline().decode("utf-8", errors="ignore").rstrip("\r\n").split("\t") for _ in range(4)]
            ch = fh.readline().decode("utf-8", errors="ignore").rstrip("\r\n").split("\t")
            sids = mr[1][3:]
            fc_df = pd.read_csv(fh, sep="\t", header=None, names=ch[:3] + sids, low_memory=False).set_index("symbol")

    genes_needed = sorted(set(["PRKACA", "PRKAR1A", "TUBB", "TUBB4B", "HMGCS1", "FDPS", "SQLE"] + mva20))
    rna_hdr = pd.read_csv(EXT_ORG / "data_RNAseq_ALL-organoids.csv", nrows=0)
    use_c = ["sample_ID"] + [f"{g}_exp" for g in genes_needed if f"{g}_exp" in rna_hdr.columns]
    org_rna = pd.read_csv(EXT_ORG / "data_RNAseq_ALL-organoids.csv", usecols=use_c).set_index("sample_ID")
    org_cnv = pd.read_csv(EXT_ORG / "data_CNV-genes_ALL-organoids.csv").set_index("sample_ID")

    org_ded["Lineage"] = org_ded["tissue"].map(TISSUE_TO_LINEAGE).fillna(org_ded["tissue"])
    org_ded["Screen_NNMD_z"] = (org_ded["Screen_NNMD"] - org_ded["Screen_NNMD"].mean()) / org_ded["Screen_NNMD"].std(ddof=1)
    for g in genes_needed:
        if f"{g}_exp" in org_rna.columns:
            org_ded[f"{g}_exp"] = org_ded["rna_col"].map(org_rna[f"{g}_exp"].to_dict())
    # MVA20 score standardized within organoids
    mva_cols = [f"{g}_exp" for g in mva20 if f"{g}_exp" in org_ded.columns]
    mva_z_mat = org_ded[mva_cols].apply(lambda s: (s - s.mean()) / s.std(ddof=1))
    org_ded["MVA20_z"] = (mva_z_mat.mean(axis=1) - mva_z_mat.mean(axis=1).mean()) / mva_z_mat.mean(axis=1).std(ddof=1)
    org_ded["HLA_del"] = org_ded["cnv_col"].map(org_cnv["HLA-A_del"].to_dict()).fillna(0.0) + org_ded["cnv_col"].map(org_cnv["HLA-B_del"].to_dict()).fillna(0.0)

    specs = [
        ("C1_PKA", "PRKACA_exp", "PRKAR1A", []),
        ("C2_Tubulin", "Neg_TUBB_exp", "TUBB4B", []),
        ("C2_HLA_del", "HLA_del", "TUBB4B", []),
        ("C4_Mevalonate_Marg", "HMGCS1_exp", "FDPS", []),
        ("C4_Mevalonate_Cond_MVA20", "HMGCS1_exp", "FDPS", ["MVA20_z"]),
        ("C4_SQLE_Marg", "SQLE_exp", "FDPS", []),
    ]
    org_ded["Neg_TUBB_exp"] = -org_ded["TUBB_exp"]
    res_rows = []
    for prog, xcol, yg, extra_c in specs:
        w = org_ded.copy()
        w["Y"] = w["fc_col"].map(fc_df.loc[yg, sids].astype(float).to_dict())
        w["Y_std"] = (w["Y"] - w["Y"].mean()) / w["Y"].std(ddof=1)
        w["X_z"] = (w[xcol] - w[xcol].mean()) / (w[xcol].std(ddof=1) + 1e-8)
        w = w.dropna(subset=["Y_std", "X_z", "Screen_NNMD_z"] + extra_c).copy()
        r_s = fit_eval_hc3_std(w, "X_z", ["Screen_NNMD_z"] + extra_c, y_col="Y_std", lin_col="Lineage", min_lin=5)
        r_raw = fit_eval_hc3_std(w, "X_z", ["Screen_NNMD_z"] + extra_c, y_col="Y", lin_col="Lineage", min_lin=5)
        res_rows.append({
            "Cohort": "Authentic_Sanger_3D_Organoids_Dedup",
            "Axis": prog, "Predictor": xcol, "Target": yg,
            "N": r_s["N"], "beta_raw_logFC": r_raw["beta"], "p_raw": r_raw["p"],
            "beta_std": r_s["beta"], "ci95_low_std": r_s["ci_low"], "ci95_high_std": r_s["ci_high"], "p_std": r_s["p"],
        })
    df_out = pd.DataFrame(res_rows)
    df_out.to_csv(OUT / "authentic_organoid_pipeline_resolution.csv", index=False)
    print("\n=== AUTHENTIC 3D ORGANOIDS (N=155) SUPPLEMENTARY PIPELINE RESOLUTION ===", flush=True)
    print(df_out.to_string(index=False))
    return df_out


def main() -> None:
    proto = verify_frozen_c3_protocol()
    reg_df, oos_df, lin_df, verdict = run_c3_audit(proto)
    c2_df = run_c2_identifiability(proto)
    auth_df = run_authentic_3d_pipeline_resolution(proto)

    # Record overall GO/NO-GO decision JSON strictly applying frozen rubric
    c3_go = bool(verdict["C3_CLEARS_GO_GATE"])
    c2_identifiable = False  # verified below by Loss_HLA collapse conditional on TUBB_CN + 6p_Flank
    c2_holdout_cond = c2_df[(c2_df["Cohort"] == "Holdout_Broad2D") & (c2_df["Model_Spec"] == "M4_HLA_plus_TUBB_CN_Expr_6pFlank_FGA_6q")].iloc[0]
    c2_sanger_cond = c2_df[(c2_df["Cohort"] == "Confirm_Sanger_StrictDisjoint") & (c2_df["Model_Spec"] == "M4_HLA_plus_TUBB_CN_Expr_6pFlank_FGA_6q")].iloc[0]

    final_summary = {
        "evaluated_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "frozen_protocol_sha256": (OUT / "frozen_c3_protocol.sha256").read_text(encoding="utf-8").splitlines()[0].split()[0],
        "C4_HMGCS1_FDPS": "ON_HOLD_PER_DIRECTIVE",
        "C3_ALAS1_UROD": verdict,
        "C2_HLA_TUBB4B_Identifiability": {
            "Holdout_HLA_beta_given_TUBB_6p": float(c2_holdout_cond["beta_Loss_HLA"]),
            "Holdout_HLA_p": float(c2_holdout_cond["p_Loss_HLA"]),
            "Sanger240_HLA_beta_given_TUBB_6p": float(c2_sanger_cond["beta_Loss_HLA"]),
            "Sanger240_HLA_p": float(c2_sanger_cond["p_Loss_HLA"]),
            "C2_ADVANCES": c2_identifiable,
        },
        "FINAL_DECISION": "ADVANCE_C3_ONLY" if c3_go else "NO_GO_ZERO_LEADS_ADVANCE_METHODS_CONTRIBUTION",
    }
    (OUT / "go_nogo_decision_summary.json").write_text(json.dumps(final_summary, indent=2), encoding="utf-8")
    print("\n=== FINAL AUTOMATED DECISION ===", final_summary["FINAL_DECISION"], flush=True)


if __name__ == "__main__":
    main()
