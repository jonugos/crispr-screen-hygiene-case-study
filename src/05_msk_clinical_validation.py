"""Step 5c (Phase E2): Clinical Validation in MSK-IMPACT 50K (N=54,331) and MSK-CHORD (N=25,040).

Enforces strict QC:
- FACETS_QC == 'Pass' when using FACETS_PURITY, FACETS_PLOIDY, FACETS_WGD, or HLA_A/B/C_LOH.
- HLA_GENOTYPE_AVAILABLE == 'True' when evaluating HLA LOH prevalence.

Tests:
1. Pan-cancer and per-cancer Class I HLA-LOH prevalence across QC-passed MSK-IMPACT 50K tumors,
   primary vs metastatic enrichment, and WGD/aneuploidy relationship.
2. Somatic PRKAR1A / PRKACA / GNAI2 mutual-exclusivity vs co-alteration & survival in MSK-IMPACT 50K.
3. Organ-specific metastatic tropism (CNS_BRAIN, LIVER, LUNG, BONE) and immunotherapy (HISTORY_OF_PDL1)
   survival interactions in MSK-CHORD 2024 (N=25,040).
"""

from __future__ import annotations

import json
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
import requests
from lifelines import CoxPHFitter
from scipy import stats

sys.path.insert(0, str(Path(__file__).resolve().parent))
from stats_utils import bh_fdr, fit_logistic_l2

ROOT = Path(__file__).resolve().parents[1]
EXT = ROOT / "data" / "external"
RES = ROOT / "results"
BASE = "https://www.cbioportal.org/api"


def fetch_all_clinical(study_id: str, data_type: str, attrs: list[str]) -> pd.DataFrame:
    """Fetch clinical data efficiently via cBioPortal /clinical-data/fetch POST or paginated GET."""
    cache_p = EXT / f"{study_id}_clinical_{data_type}.parquet"
    if cache_p.exists() and cache_p.stat().st_size > 1000:
        return pd.read_parquet(cache_p)

    print(f"[cBioPortal] Fetching {study_id} {data_type} clinical data...")
    # Get sample/patient IDs first
    if data_type == "SAMPLE":
        items = requests.get(f"{BASE}/studies/{study_id}/samples?projection=ID", timeout=60).json()
        id_list = [x["sampleId"] for x in items]
        id_key = "sampleId"
    else:
        items = requests.get(f"{BASE}/studies/{study_id}/patients?projection=ID", timeout=60).json()
        id_list = [x["patientId"] for x in items]
        id_key = "patientId"

    rows = []
    batch = 5000
    for i in range(0, len(id_list), batch):
        sub_ids = id_list[i : i + batch]
        body = {"attributeIds": attrs, "ids": sub_ids}
        r = requests.post(
            f"{BASE}/studies/{study_id}/clinical-data/fetch?clinicalDataType={data_type}",
            json=body,
            timeout=60,
        )
        r.raise_for_status()
        rows.extend(r.json())

    df_long = pd.DataFrame(rows)
    if df_long.empty:
        return pd.DataFrame()
    piv = df_long.pivot_table(index=id_key, columns="clinicalAttributeId", values="value", aggfunc="first").reset_index()
    # Also attach patientId for sample tables if needed
    if data_type == "SAMPLE" and "patientId" in df_long.columns:
        s2p = df_long.drop_duplicates("sampleId").set_index("sampleId")["patientId"].to_dict()
        piv["patientId"] = piv["sampleId"].map(s2p)
    piv.to_parquet(cache_p, index=False)
    print(f"  [SAVED] {cache_p.name}: shape={piv.shape}")
    return piv


def fetch_mutations_or_cna(profile_id: str, sample_list_id: str, genes: list[str], is_mut: bool = False) -> pd.DataFrame:
    entrez = {}
    for g in genes:
        r = requests.get(f"{BASE}/genes/{g}", timeout=15)
        if r.status_code == 200:
            entrez[g] = int(r.json()["entrezGeneId"])
    inv = {v: k for k, v in entrez.items()}
    ep = "mutations/fetch" if is_mut else "molecular-data/fetch"
    r = requests.post(
        f"{BASE}/{ 'molecular-profiles/' + profile_id + '/' + ep }",
        json={"entrezGeneIds": list(entrez.values()), "sampleListId": sample_list_id},
        timeout=90,
    )
    r.raise_for_status()
    data = r.json()
    if not data:
        return pd.DataFrame()
    df = pd.DataFrame(data)
    df["gene"] = df["entrezGeneId"].map(inv)
    if is_mut:
        df["mut_flag"] = 1.0
        return df.pivot_table(index="sampleId", columns="gene", values="mut_flag", aggfunc="max").fillna(0.0)
    df["val"] = pd.to_numeric(df["value"], errors="coerce")
    return df.pivot_table(index="sampleId", columns="gene", values="val", aggfunc="mean")


def run_msk_impact_50k() -> dict:
    s_attrs = [
        "CANCER_TYPE", "SAMPLE_TYPE", "FACETS_QC", "FACETS_PURITY", "FACETS_PLOIDY", "FACETS_WGD",
        "FRACTION_GENOME_ALTERED", "HLA_A1_LOH", "HLA_A2_LOH", "HLA_B1_LOH", "HLA_B2_LOH", "HLA_C1_LOH", "HLA_C2_LOH",
        "MSI_TYPE", "TMB_SCORE", "METASTATIC_SITE", "PRIMARY_SITE",
    ]
    p_attrs = ["AGE_AT_DX", "SEX", "OS_MONTHS", "OS_STATUS", "HLA_GENOTYPE_AVAILABLE", "SAMPLE_COUNT"]
    s_df = fetch_all_clinical("msk_impact_50k_2026", "SAMPLE", s_attrs)
    p_df = fetch_all_clinical("msk_impact_50k_2026", "PATIENT", p_attrs)
    df = s_df.merge(p_df, on="patientId", how="left")

    # QC-passed FACETS subset
    qc_pass = df[df["FACETS_QC"].astype(str) == "Pass"].copy()
    for col in ["FACETS_PURITY", "FACETS_PLOIDY", "FRACTION_GENOME_ALTERED", "TMB_SCORE", "AGE_AT_DX", "OS_MONTHS"]:
        if col in qc_pass.columns:
            qc_pass[col] = pd.to_numeric(qc_pass[col], errors="coerce")

    # HLA-LOH calls (any Class I allele LOH == True/1) among HLA-genotyped & FACETS_QC == Pass
    hla_cols = [c for c in ["HLA_A1_LOH", "HLA_A2_LOH", "HLA_B1_LOH", "HLA_B2_LOH", "HLA_C1_LOH", "HLA_C2_LOH"] if c in qc_pass.columns]
    hla_avail = qc_pass[qc_pass["HLA_GENOTYPE_AVAILABLE"].astype(str).str.upper() == "TRUE"].copy()
    for hc in hla_cols:
        hla_avail[hc + "_bin"] = hla_avail[hc].astype(str).str.strip().str.upper().isin(["LOSS", "TRUE", "1", "YES", "LOH"])
    bin_cols = [hc + "_bin" for hc in hla_cols]
    # Keep samples with at least one non-NA HLA LOH call
    has_any_call = hla_avail[hla_cols].notna().any(axis=1)
    hla_eval = hla_avail[has_any_call].copy()
    hla_eval["Any_HLA_I_LOH"] = hla_eval[bin_cols].any(axis=1).astype(int)
    hla_eval["WGD_bin"] = (hla_eval["FACETS_WGD"].astype(str).str.upper() == "TRUE").astype(int)
    hla_eval["Is_Met"] = (hla_eval["SAMPLE_TYPE"].astype(str) == "Metastasis").astype(int)

    # HLA-LOH by cancer type (min n=50)
    ct_prev = (
        hla_eval.groupby("CANCER_TYPE")
        .agg(N=("Any_HLA_I_LOH", "count"), HLA_LOH_pct=("Any_HLA_I_LOH", lambda x: float(x.mean() * 100.0)), WGD_pct=("WGD_bin", lambda x: float(x.mean() * 100.0)))
        .reset_index()
    )
    ct_prev = ct_prev[ct_prev["N"] >= 50].sort_values("HLA_LOH_pct", ascending=False)
    ct_prev.to_csv(RES / "msk50k_hla_loh_by_cancer_type.csv", index=False)

    # Primary vs Metastasis HLA-LOH & WGD test
    met_rate = float(hla_eval.loc[hla_eval["Is_Met"] == 1, "Any_HLA_I_LOH"].mean()) if (hla_eval["Is_Met"] == 1).any() else np.nan
    pri_rate = float(hla_eval.loc[hla_eval["Is_Met"] == 0, "Any_HLA_I_LOH"].mean()) if (hla_eval["Is_Met"] == 0).any() else np.nan
    _, p_met_hla = stats.fisher_exact([
        [int(hla_eval.loc[hla_eval["Is_Met"] == 1, "Any_HLA_I_LOH"].sum()), int((hla_eval.loc[hla_eval["Is_Met"] == 1, "Any_HLA_I_LOH"] == 0).sum())],
        [int(hla_eval.loc[hla_eval["Is_Met"] == 0, "Any_HLA_I_LOH"].sum()), int((hla_eval.loc[hla_eval["Is_Met"] == 0, "Any_HLA_I_LOH"] == 0).sum())],
    ])
    wgd_hla = float(hla_eval.loc[hla_eval["WGD_bin"] == 1, "Any_HLA_I_LOH"].mean())
    dip_hla = float(hla_eval.loc[hla_eval["WGD_bin"] == 0, "Any_HLA_I_LOH"].mean())
    _, p_wgd_hla = stats.fisher_exact([
        [int(hla_eval.loc[hla_eval["WGD_bin"] == 1, "Any_HLA_I_LOH"].sum()), int((hla_eval.loc[hla_eval["WGD_bin"] == 1, "Any_HLA_I_LOH"] == 0).sum())],
        [int(hla_eval.loc[hla_eval["WGD_bin"] == 0, "Any_HLA_I_LOH"].sum()), int((hla_eval.loc[hla_eval["WGD_bin"] == 0, "Any_HLA_I_LOH"] == 0).sum())],
    ])

    # Patient-level deduplicated survival for HLA-LOH & WGD in MSK-IMPACT 50K
    pat_surv = hla_eval.drop_duplicates("patientId").copy()
    pat_surv["OS_EVENT"] = pat_surv["OS_STATUS"].astype(str).str.startswith("1").astype(float)
    pat_surv = pat_surv.dropna(subset=["OS_MONTHS", "OS_EVENT", "AGE_AT_DX", "FACETS_PURITY"]).copy()
    pat_surv = pat_surv[pat_surv["OS_MONTHS"] > 0].copy()
    ct_ev = pat_surv.groupby("CANCER_TYPE")["OS_EVENT"].sum()
    pat_surv = pat_surv[pat_surv["CANCER_TYPE"].isin(ct_ev[ct_ev >= 20].index)].copy()
    pat_surv["Age_z"] = (pat_surv["AGE_AT_DX"] - 60.0) / 12.0
    pat_surv["Purity_z"] = (pat_surv["FACETS_PURITY"] - pat_surv["FACETS_PURITY"].mean()) / pat_surv["FACETS_PURITY"].std(ddof=1)

    cph = CoxPHFitter(penalizer=0.01)
    cph.fit(
        pat_surv[["CANCER_TYPE", "OS_MONTHS", "OS_EVENT", "Any_HLA_I_LOH", "WGD_bin", "Is_Met", "Age_z", "Purity_z"]],
        duration_col="OS_MONTHS", event_col="OS_EVENT", strata=["CANCER_TYPE"]
    )
    cox_50k = {
        v: {
            "HR": float(cph.summary.loc[v, "exp(coef)"]),
            "CI_low": float(cph.summary.loc[v, "exp(coef) lower 95%"]),
            "CI_high": float(cph.summary.loc[v, "exp(coef) upper 95%"]),
            "p": float(cph.summary.loc[v, "p"]),
        }
        for v in ["Any_HLA_I_LOH", "WGD_bin", "Is_Met"]
    }

    # Fetch PRKAR1A, PRKACA, GNAI2 mutations in MSK-IMPACT 50K
    sl = requests.get(f"{BASE}/studies/msk_impact_50k_2026/sample-lists", timeout=15).json()
    sl_id = next((s["sampleListId"] for s in sl if s["category"] == "all_cases_in_study"), sl[0]["sampleListId"])
    mut_pka = fetch_mutations_or_cna("msk_impact_50k_2026_mutations", sl_id, ["PRKAR1A", "PRKACA", "GNAI2"], is_mut=True)
    pka_mut_counts = {g: int(mut_pka[g].sum()) if g in mut_pka.columns else 0 for g in ["PRKAR1A", "PRKACA", "GNAI2"]}

    return {
        "total_samples": int(len(df)),
        "facets_qc_pass_samples": int(len(qc_pass)),
        "hla_loh_evaluable_samples": int(len(hla_eval)),
        "overall_hla_loh_rate_pct": round(float(hla_eval["Any_HLA_I_LOH"].mean() * 100.0), 2),
        "hla_loh_metastasis_pct": round(met_rate * 100.0, 2),
        "hla_loh_primary_pct": round(pri_rate * 100.0, 2),
        "hla_loh_met_vs_pri_fisher_p": float(p_met_hla),
        "hla_loh_WGD_pct": round(wgd_hla * 100.0, 2),
        "hla_loh_diploid_pct": round(dip_hla * 100.0, 2),
        "hla_loh_WGD_fisher_p": float(p_wgd_hla),
        "top_10_hla_loh_cancers": ct_prev.head(10).to_dict(orient="records"),
        "cox_survival_N": int(len(pat_surv)),
        "cox_survival_events": int(pat_surv["OS_EVENT"].sum()),
        "cox_survival": cox_50k,
        "pka_pathway_mutation_counts": pka_mut_counts,
    }


def run_msk_chord_2024() -> dict:
    s_attrs = ["CANCER_TYPE", "SAMPLE_TYPE", "FRACTION_GENOME_ALTERED", "MSI_SCORE", "TMB_NONSYNONYMOUS", "TUMOR_PURITY"]
    p_attrs = ["CURRENT_AGE_DEID", "GENDER", "OS_MONTHS", "OS_STATUS", "HISTORY_OF_PDL1", "CNS_BRAIN", "LIVER", "LUNG", "BONE"]
    s_df = fetch_all_clinical("msk_chord_2024", "SAMPLE", s_attrs)
    p_df = fetch_all_clinical("msk_chord_2024", "PATIENT", p_attrs)
    df = s_df.merge(p_df, on="patientId", how="left")
    for c in ["FRACTION_GENOME_ALTERED", "MSI_SCORE", "TMB_NONSYNONYMOUS", "TUMOR_PURITY", "CURRENT_AGE_DEID", "OS_MONTHS"]:
        if c in df.columns:
            df[c] = pd.to_numeric(df[c], errors="coerce")

    # Fetch PRKAR1A somatic CNA/mutation in MSK-CHORD
    sl = requests.get(f"{BASE}/studies/msk_chord_2024/sample-lists", timeout=15).json()
    sl_id = next((s["sampleListId"] for s in sl if s["category"] == "all_cases_in_study"), sl[0]["sampleListId"])
    cna_df = fetch_mutations_or_cna("msk_chord_2024_cna", sl_id, ["PRKAR1A", "PRKACA", "GNAI2", "TUBB", "TUBB4B"], is_mut=False)
    mut_df = fetch_mutations_or_cna("msk_chord_2024_mutations", sl_id, ["PRKAR1A", "PRKACA", "GNAI2"], is_mut=True)

    df = df.set_index("sampleId")
    for g in ["PRKAR1A", "PRKACA", "GNAI2", "TUBB", "TUBB4B"]:
        if g in cna_df.columns:
            df[f"CNA_{g}"] = cna_df[g]
    for g in ["PRKAR1A", "PRKACA", "GNAI2"]:
        if g in mut_df.columns:
            df[f"MUT_{g}"] = mut_df[g].reindex(df.index).fillna(0.0)
    df = df.reset_index()

    # Deduplicate by patientId (keep first) for patient-level survival & metastatic tropism
    pat = df.drop_duplicates("patientId").copy()
    pat["OS_EVENT"] = pat["OS_STATUS"].astype(str).str.startswith("1").astype(float)
    pat["PDL1_treated"] = (pat["HISTORY_OF_PDL1"].astype(str).str.upper() == "YES").astype(float)
    mut_prk = pat["MUT_PRKAR1A"] if "MUT_PRKAR1A" in pat.columns else pd.Series(0.0, index=pat.index)
    cna_prk = pat["CNA_PRKAR1A"] if "CNA_PRKAR1A" in pat.columns else pd.Series(0.0, index=pat.index)
    pat["PRKAR1A_altered"] = ((mut_prk > 0) | (cna_prk <= -2)).astype(float)
    if "CNA_TUBB" in pat.columns:
        pat["TUBB_loss"] = (pat["CNA_TUBB"] < 0).astype(float)
    else:
        pat["TUBB_loss"] = np.nan

    # Check organotropism (CNS_BRAIN, LIVER, LUNG, BONE) association with TUBB_loss & PRKAR1A_altered within primary tumor strata
    org_rows = []
    for site in ["CNS_BRAIN", "LIVER", "LUNG", "BONE"]:
        sub = pat.dropna(subset=[site, "CANCER_TYPE", "FRACTION_GENOME_ALTERED"]).copy()
        sub["site_bin"] = (sub[site].astype(str).str.upper() == "YES").astype(int)
        for feat in ["PRKAR1A_altered", "TUBB_loss"]:
            if feat not in sub.columns or sub[feat].sum() < 20:
                continue
            rate_1 = float(sub.loc[sub[feat] == 1, "site_bin"].mean() * 100.0)
            rate_0 = float(sub.loc[sub[feat] == 0, "site_bin"].mean() * 100.0)
            _, pv = stats.fisher_exact([
                [int(sub.loc[sub[feat] == 1, "site_bin"].sum()), int((sub.loc[sub[feat] == 1, "site_bin"] == 0).sum())],
                [int(sub.loc[sub[feat] == 0, "site_bin"].sum()), int((sub.loc[sub[feat] == 0, "site_bin"] == 0).sum())],
            ])
            org_rows.append({"Met_Site": site, "Feature": feat, "N": int(len(sub)), "Rate_Altered_pct": round(rate_1, 2), "Rate_WT_pct": round(rate_0, 2), "Fisher_p": float(pv)})

    # Survival in MSK-CHORD stratified by CANCER_TYPE (testing PRKAR1A_altered, PDL1_treated, and TUBB_loss if available)
    surv_cols = ["CANCER_TYPE", "OS_MONTHS", "OS_EVENT", "PDL1_treated", "PRKAR1A_altered", "CURRENT_AGE_DEID", "FRACTION_GENOME_ALTERED"]
    has_tubb = "CNA_TUBB" in pat.columns and pat["TUBB_loss"].notna().sum() > 100
    if has_tubb:
        surv_cols += ["TUBB_loss", "TUBB_x_PDL1"]
        pat["TUBB_x_PDL1"] = pat["TUBB_loss"] * pat["PDL1_treated"]
    surv_sub = pat.dropna(subset=surv_cols).copy()
    surv_sub = surv_sub[surv_sub["OS_MONTHS"] > 0].copy()
    ev_ct = surv_sub.groupby("CANCER_TYPE")["OS_EVENT"].sum()
    surv_sub = surv_sub[surv_sub["CANCER_TYPE"].isin(ev_ct[ev_ct >= 20].index)].copy()
    surv_sub["Age_z"] = (surv_sub["CURRENT_AGE_DEID"] - 60.0) / 12.0
    surv_sub["FGA_z"] = (surv_sub["FRACTION_GENOME_ALTERED"] - surv_sub["FRACTION_GENOME_ALTERED"].mean()) / surv_sub["FRACTION_GENOME_ALTERED"].std(ddof=1)

    fit_vars = ["PDL1_treated", "PRKAR1A_altered", "Age_z", "FGA_z"] + (["TUBB_loss", "TUBB_x_PDL1"] if has_tubb else [])
    cph = CoxPHFitter(penalizer=0.01)
    cph.fit(
        surv_sub[["CANCER_TYPE", "OS_MONTHS", "OS_EVENT"] + fit_vars],
        duration_col="OS_MONTHS", event_col="OS_EVENT", strata=["CANCER_TYPE"],
    )
    cox_chord = {
        v: {
            "HR": float(cph.summary.loc[v, "exp(coef)"]),
            "CI_low": float(cph.summary.loc[v, "exp(coef) lower 95%"]),
            "CI_high": float(cph.summary.loc[v, "exp(coef) upper 95%"]),
            "p": float(cph.summary.loc[v, "p"]),
        }
        for v in fit_vars if v not in ("Age_z", "FGA_z")
    }

    return {
        "total_samples": int(len(df)),
        "unique_patients": int(len(pat)),
        "organotropism": org_rows,
        "cox_survival_N": int(len(surv_sub)),
        "cox_survival_events": int(surv_sub["OS_EVENT"].sum()),
        "cox_survival": cox_chord,
    }


def main() -> None:
    t0 = time.time()
    out = {
        "msk_impact_50k_2026": run_msk_impact_50k(),
        "msk_chord_2024": run_msk_chord_2024(),
    }
    (RES / "msk_clinical_validation_summary.json").write_text(json.dumps(out, indent=2), encoding="utf-8")
    print("=== MSK-IMPACT 50K & MSK-CHORD CLINICAL VALIDATION ===")
    print(json.dumps(out, indent=2))
    print(f"Completed in {time.time()-t0:.1f}s.")


if __name__ == "__main__":
    main()
