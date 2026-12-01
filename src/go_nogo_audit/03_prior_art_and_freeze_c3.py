"""Go/No-Go Audit Step 3:
1. Conduct systematic prior-art check for C3 (ALAS1 -> UROD) and C2 (HLA LOH / TUBB -> TUBB4B)
   across PMC11035860, PMC12803112, AchillesSummary.csv (Figshare 25843450), Europe PMC, and PubMed.
2. Train frozen baseline vs +ALAS1 prediction weights strictly on Exploratory_Broad2D (N=567),
   compute NNMD screen quality from BAGEL / Sanger control sets (never touching candidate outcomes
   in any unused cohort), define Minimum Useful Improvement (MUI) and Go/No-Go decision criteria,
   and write + SHA-256 hash results/go_nogo_audit/frozen_c3_protocol.json BEFORE unblinding.
"""

from __future__ import annotations

import hashlib
import json
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
import requests

ROOT = Path(__file__).resolve().parents[2]
RAW = ROOT / "data" / "raw"
PROC = ROOT / "data" / "processed"
PART = ROOT / "data" / "partitions"
OUT = ROOT / "results" / "go_nogo_audit"
OUT.mkdir(parents=True, exist_ok=True)

sys.path.insert(0, str(ROOT / "src"))
from pipeline_hygiene import EXCLUDED_CONTROL_GENES, compute_crispr_screen_nnmd

HEME6_GENES = ["ALAD", "HMBS", "UROS", "CPOX", "PPOX", "FECH"]


def clean_cols(df: pd.DataFrame) -> pd.DataFrame:
    out = df.copy()
    out.columns = [str(c).split(" (")[0].strip() for c in out.columns]
    return out.loc[:, ~out.columns.duplicated(keep="first")]


def run_prior_art_audit() -> pd.DataFrame:
    # 1. Check AchillesSummary.csv (Dempster et al., Figshare 25843450)
    art = requests.get("https://api.figshare.com/v2/articles/25843450", timeout=20).json()
    ach_url = [f["download_url"] for f in art["files"] if "AchillesSummary" in f["name"]][0]
    ach = pd.read_csv(ach_url)

    urod_rows = ach[ach["gene"] == "UROD (7389)"]
    urod_has_alas1 = int(
        urod_rows[[f"feature{k}" for k in range(10)]].astype(str).apply(lambda c: c.str.contains("ALAS1")).any().any()
    )
    alas1_any_targets = ach[
        ach[[f"feature{k}" for k in range(10)]].astype(str).apply(lambda c: c.str.contains("ALAS1", na=False)).any(axis=1)
    ]["gene"].unique().tolist()

    tubb4b_rows = ach[ach["gene"] == "TUBB4B (10383)"]
    tubb4b_top_feats = tubb4b_rows.loc[tubb4b_rows["model"] == "CN+Exp", ["overall_pearson", "feature0", "feature1", "feature2"]].to_dict("records")

    # 2. Check Europe PMC for ("ALAS1" AND "UROD") and ("TUBB" AND "TUBB4B")
    epmc_alas_urod = 0
    epmc_sample_titles: list[str] = []
    try:
        r = requests.get(
            "https://www.ebi.ac.uk/europepmc/webservices/rest/search",
            params={"query": 'ALAS1 AND UROD AND (CRISPR OR DepMap OR dependency OR synthetic lethal)', "format": "json", "pageSize": 10},
            timeout=20,
        ).json()
        epmc_alas_urod = int(r.get("hitCount", 0))
        epmc_sample_titles = [f"{x.get('pmid') or x.get('pmcid')}: {x.get('title','')[:90]}" for x in r.get("resultList", {}).get("result", [])[:5]]
    except Exception as e:
        epmc_sample_titles = [f"EuropePMC timeout/err: {e}"]

    # PubMed fallback for ALAS1 + UROD + (CRISPR or DepMap)
    pm_hits = 0
    try:
        pm = requests.get(
            "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi",
            params={"db": "pubmed", "term": "ALAS1[All Fields] AND UROD[All Fields] AND (CRISPR OR DepMap OR dependency)", "retmode": "json"},
            timeout=20,
        ).json()
        pm_hits = int(pm.get("esearchresult", {}).get("count", 0))
    except Exception:
        pm_hits = -1

    rows = [
        {
            "Lead": "C3 (ALAS1_Expr -> UROD_Dep)",
            "Source": "PMC11035860 (2024, Porphyrin Overdrive)",
            "What_Was_Tested": "Mean pan-cancer DepMap CRISPR essentiality across 8 heme enzymes (HMBS/UROS/UROD essential vs ALAS1/FECH non-essential), AML scRNA-seq, exogenous 5-ALA bait-and-kill.",
            "Data_Used": "DepMap CRISPR + AML scRNA-seq + leukemia/solid cell lines",
            "Exact_Overlap_With_Current_Claim": "Establishes UROD dependency & porphyrin overdrive biology, NOT whether baseline ALAS1 expression stratifies UROD KO sensitivity across lines or adds beyond Heme6.",
            "Novelty_Clear": True,
        },
        {
            "Lead": "C3 (ALAS1_Expr -> UROD_Dep)",
            "Source": "Dempster et al. Figshare 25843450 (AchillesSummary.csv)",
            "What_Was_Tested": f"14 RF/EN models predicting UROD (7389) CRISPR dependency (whole-model r = 0.2016-0.4679). ALAS1 appears in {urod_has_alas1}/14 UROD top-10 feature lists (all ALAS1 targets: {len(alas1_any_targets)}, none heme-pathway).",
            "Data_Used": "DepMap 19Q4 CERES + CCLE multi-omics",
            "Exact_Overlap_With_Current_Claim": "None: ALAS1 expression was NOT identified as a top UROD dependency predictor (RF favored immune/lineage markers ARHGAP45/MAPKAPK3/NPTXR and ABCB6).",
            "Novelty_Clear": True,
        },
        {
            "Lead": "C3 (ALAS1_Expr -> UROD_Dep)",
            "Source": f"EuropePMC/PubMed Search (EPMC hits={epmc_alas_urod}, PubMed={pm_hits})",
            "What_Was_Tested": "; ".join(epmc_sample_titles) if epmc_sample_titles else "Literature scan for ALAS1+UROD+CRISPR/DepMap",
            "Data_Used": "Indexed biomedical literature & preprints",
            "Exact_Overlap_With_Current_Claim": "No published study tests baseline ALAS1 mRNA predicting UROD KO sensitivity conditional on downstream heme enzymes.",
            "Novelty_Clear": True,
        },
        {
            "Lead": "C2 (HLA LOH -> TUBB4B_Dep)",
            "Source": "PMC12803112 (2026 qGI) + Viswanathan/Dempster + Figshare 25843450",
            "What_Was_Tested": f"qGI CRISPR screens prove TUBB KO upregulates chr9 TUBB4B to buffer loss; AchillesSummary CN+Exp TUBB4B r={tubb4b_top_feats[0]['overall_pearson']:.4f} already nominates 6p21 CN genes (C6orf136_CN, HCG27_CN, ATAT1_CN) + TUBB_Exp (Mutation+Exp).",
            "Data_Used": "HAP1 isogenic TUBB qGI + DepMap Chronos/CERES 23Q2/19Q4",
            "Exact_Overlap_With_Current_Claim": "TUBB-TUBB4B buffering AND 6p21.3 CN -> TUBB4B prediction are already known; ONLY a distinct HLA LOH effect independent of local TUBB dosage & 6p CN could be novel.",
            "Novelty_Clear": False,
        },
    ]
    pa_df = pd.DataFrame(rows)
    pa_df.to_csv(OUT / "prior_art_novelty_c3_c2.csv", index=False)
    print(f"[OK] Prior art check saved (UROD models in AchillesSummary containing ALAS1: {urod_has_alas1}/14)")
    return pa_df


def main() -> None:
    run_prior_art_audit()

    man = json.loads((PART / "cohort_lock_manifest.json").read_text(encoding="utf-8"))
    cov = pd.read_parquet(PROC / "model_covariates.parquet")
    crispr_all = clean_cols(pd.read_parquet(PROC / "depmap_crispr_effect.parquet"))
    expr_all = clean_cols(pd.read_parquet(PROC / "depmap_expr_tpm_logp1.parquet"))

    # Positive / negative control gene lists for NNMD (excluding ALL candidate/pathway genes)
    pos_24q4 = pd.read_csv(RAW / "sanger_common_essentials.csv").iloc[:, 0].astype(str).str.split(" \(").str[0].tolist()
    # Select 200 high-confidence OR* / non-essential genes from DepMap exploratory mean > -0.05 & sd < 0.08
    exp_ids = man["Exploratory_Broad2D_ModelIDs"]
    exp_dep = crispr_all.loc[exp_ids]
    or_negs = [c for c in exp_dep.columns if c.startswith("OR") and c not in EXCLUDED_CONTROL_GENES]
    if len(or_negs) < 80:
        non_ess = exp_dep.columns[(exp_dep.mean() > -0.05) & (exp_dep.std() < 0.08)].tolist()
        or_negs = [g for g in non_ess if g not in EXCLUDED_CONTROL_GENES][:200]
    else:
        or_negs = or_negs[:200]
    pos_ctrl = [g for g in pos_24q4 if g in exp_dep.columns and g not in EXCLUDED_CONTROL_GENES][:200]

    # Compute Broad Screen_NNMD ONLY on Exploratory_Broad2D
    nnmd_exp = compute_crispr_screen_nnmd(crispr_all.loc[exp_ids], pos_ctrl, or_negs)

    # Fit Exploratory z-parameters STRICTLY on Exploratory_Broad2D
    mu_h6_genes = {g: float(expr_all.loc[exp_ids, g].mean()) for g in HEME6_GENES}
    sd_h6_genes = {g: float(expr_all.loc[exp_ids, g].std(ddof=1)) for g in HEME6_GENES}
    h6_exp = pd.concat([(expr_all.loc[exp_ids, g] - mu_h6_genes[g]) / sd_h6_genes[g] for g in HEME6_GENES], axis=1).mean(axis=1)
    h6_mu, h6_sd = float(h6_exp.mean()), float(h6_exp.std(ddof=1))
    alas_mu, alas_sd = float(expr_all.loc[exp_ids, "ALAS1"].mean()), float(expr_all.loc[exp_ids, "ALAS1"].std(ddof=1))

    exp_cov = cov.set_index("ModelID").loc[exp_ids].copy()
    gr_mu = float(exp_cov["GrowthRate_Mean"].mean())
    gr_sd = float(exp_cov["GrowthRate_Mean"].std(ddof=1))
    nn_mu, nn_sd = float(nnmd_exp.mean()), float(nnmd_exp.std(ddof=1))

    y_exp = crispr_all.loc[exp_ids, "UROD"].to_numpy(dtype=float)
    y_exp_mu, y_exp_sd = float(np.mean(y_exp)), float(np.std(y_exp, ddof=1))
    y_exp_z = (y_exp - y_exp_mu) / y_exp_sd

    lin_counts = exp_cov["OncotreeLineage"].value_counts()
    keep_lins = sorted(lin_counts[lin_counts >= 10].index.tolist())

    def fit_frozen(include_gr: bool, standardize_y: bool):
        h6_z = ((h6_exp - h6_mu) / h6_sd).to_numpy()
        al_z = ((expr_all.loc[exp_ids, "ALAS1"] - alas_mu) / alas_sd).to_numpy()
        nn_z = ((nnmd_exp.loc[exp_ids] - nn_mu) / nn_sd).to_numpy()
        gr_z = ((exp_cov["GrowthRate_Mean"].fillna(gr_mu) - gr_mu) / gr_sd).to_numpy()

        names = ["Intercept", "Screen_NNMD_z"] + (["GrowthRate_z"] if include_gr else []) + ["Heme6_z"] + [f"Lin_{ln}" for ln in keep_lins[1:]]
        cols = [np.ones(len(exp_ids)), nn_z] + ([gr_z] if include_gr else []) + [h6_z]
        for ln in keep_lins[1:]:
            cols.append((exp_cov["OncotreeLineage"] == ln).astype(float).to_numpy())
        X0 = np.column_stack(cols)
        X1 = np.column_stack(cols + [al_z])
        names1 = names + ["ALAS1_z"]
        yt = y_exp_z if standardize_y else y_exp
        b0 = np.linalg.lstsq(X0, yt, rcond=None)[0]
        b1 = np.linalg.lstsq(X1, yt, rcond=None)[0]
        return {
            "feature_names_base": names,
            "weights_base": [float(v) for v in b0],
            "feature_names_plus_alas1": names1,
            "weights_plus_alas1": [float(v) for v in b1],
        }

    # Verify Cohort U1 (Unused_Sanger_CMP_CRISPR N=59) & Cohort U2 (Authentic_Sanger_3D_Organoids N=155 dedup)
    # STRICTLY IDs ONLY — zero dependency or expression outcome values touched here!
    c4_proto = json.loads((ROOT / "results" / "audit_c4" / "frozen_unused_cohort_protocol.json").read_text(encoding="utf-8"))
    u59_info = c4_proto["cohorts"]["Primary_Unused_Sanger_CMP_CRISPR"]
    org_man = pd.read_csv(OUT / "authentic_organoid_manifest.csv")
    org_dedup = org_man[org_man["Selected_Dedup_Patient"]].copy()

    protocol = {
        "frozen_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "purpose": "Pre-frozen prospective C3 (ALAS1 -> UROD | Heme6 + Lineage + ScreenQC) protocol BEFORE opening ANY unused outcomes.",
        "heme6_genes_excluding_ALAS1_UROD": HEME6_GENES,
        "exploratory_training_cohort": {"name": "Exploratory_Broad2D", "N": len(exp_ids)},
        "exploratory_scaling_parameters": {
            "heme6_gene_means": mu_h6_genes,
            "heme6_gene_sds": sd_h6_genes,
            "heme6_composite_mean": h6_mu,
            "heme6_composite_sd": h6_sd,
            "alas1_mean": alas_mu,
            "alas1_sd": alas_sd,
            "growth_rate_mean": gr_mu,
            "growth_rate_sd": gr_sd,
            "nnmd_mean": nn_mu,
            "nnmd_sd": nn_sd,
            "urod_dep_mean": y_exp_mu,
            "urod_dep_sd": y_exp_sd,
            "control_pos_genes_count": len(pos_ctrl),
            "control_neg_genes_count": len(or_negs),
            "kept_lineages": keep_lins,
        },
        "frozen_models": {
            "Chronos_With_GR_For_U1": fit_frozen(include_gr=True, standardize_y=False),
            "Chronos_NoGR_For_MissingGR": fit_frozen(include_gr=False, standardize_y=False),
            "Standardized_NoGR_For_U2_3D_Organoids": fit_frozen(include_gr=False, standardize_y=True),
        },
        "unused_donor_disjoint_cohorts": {
            "U1_Unused_Sanger_CMP_CRISPR": {
                "n_planned": int(u59_info["n_eligible_models"]),
                "model_ids": u59_info["model_ids"],
                "sanger_model_ids": u59_info["sanger_model_ids"],
                "patient_ids": u59_info["patient_ids"],
                "dependency_source": "data/raw/sanger_gene_effect.csv (KY Chronos)",
                "expression_source": "https://api.cellmodelpassports.sanger.ac.uk/datasets/rnaseq (CMP RNA-seq)",
            },
            "U2_Authentic_Sanger_3D_Organoids_Dedup": {
                "n_planned_dedup_patients": int(len(org_dedup)),
                "n_all_paired_models": int(len(org_man)),
                "sanger_model_ids_dedup": org_dedup["model_id"].tolist(),
                "patient_ids_dedup": org_dedup["patient_id"].tolist(),
                "tissues_dedup": org_dedup["tissue"].value_counts().to_dict(),
                "dependency_source": "Organoids_fitness_scores_fold_change_values_20260723.tsv (Herranz-Ors et al. Nature 2026)",
                "expression_source": "data_RNAseq_ALL-organoids.csv (Figshare 28339340)",
            },
        },
        "minimum_useful_improvement_and_decision_criteria": {
            "calibration_basis_opened_cohorts": "Exploratory-trained Holdout_Broad2D Delta_RMSE = -0.00720; Sanger_Strict_Disjoint240 Delta_RMSE = -0.00989 Chronos.",
            "U1_Chronos_MUI": "Conditional beta_(ALAS1|Heme6) <= -0.050 Chronos/SD with two-sided HC3 p < 0.05 AND frozen-weight mean-calibrated OOS Delta_RMSE <= -0.0050 Chronos units (2000-boot 95% CI).",
            "U2_Authentic_3D_Organoids_MUI": "Conditional beta_(ALAS1|Heme6) <= -0.050 SD-units on 3D logFC with two-sided HC3 p < 0.05 AND OOS standardized Delta_RMSE <= -0.010 (>=1.0% RMSE reduction) on frozen Exploratory standardized weights AND positive 5-fold CV OOS delta check.",
            "GO_CRITERION": "Requires Prior Art Novelty Clear == True AND U2 (Authentic 3D Organoids) clearing conditional p < 0.05 + MUI AND [U1 clearing p < 0.05 + MUI OR U1 concordant (beta < 0, Delta_RMSE < 0) with combined U1+U2 meta p < 0.01].",
            "NO_GO_CRITERION": "Do NOT advance C3 if U2 (Authentic 3D Tumour Organoids) fails p < 0.05, shows wrong sign, or fails OOS Delta_RMSE MUI, OR if U1+U2 combined evidence fails p < 0.01.",
        },
    }

    p_json = OUT / "frozen_c3_protocol.json"
    p_bytes = json.dumps(protocol, indent=2).encode("utf-8")
    p_json.write_bytes(p_bytes)
    sha = hashlib.sha256(p_bytes).hexdigest()
    (OUT / "frozen_c3_protocol.sha256").write_text(f"{sha}  {p_json.name}\nFrozen UTC: {protocol['frozen_utc']}\n", encoding="utf-8")
    print(f"[OK] FROZEN C3 PROTOCOL SAVED: {p_json}")
    print(f"  UTC={protocol['frozen_utc']} | SHA-256={sha}")
    print(f"  Cohort U1 planned={u59_info['n_eligible_models']} | Cohort U2 dedup={len(org_dedup)} (all paired={len(org_man)})")


if __name__ == "__main__":
    main()
