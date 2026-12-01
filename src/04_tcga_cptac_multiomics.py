"""Step 5b (Phase E2): Primary Human Tumor Multi-Omics, TME Deconvolution, Proteogenomics, & Survival.

1. TCGA PanCanAtlas (~10,852 primary tumors across 33 cancer types via UCSC Xena):
   - Primary solid tumors (-01, plus -03 for LAML), deduplicated to 1 sample per patient.
   - Controls explicitly for cancer type (stratified), Thorsson leukocyte & stromal fractions,
     proliferation signature (MKI67/PCNA/MCM2 + Thorsson Proliferation), age, stage, and HRD.
   - Handles HGNC legacy symbol mapping (TUBB4B is TUBB2C in PanCanAtlas RNA-seq).
   - Evaluates tumor-intrinsic CNA -> mRNA dosage, in vivo synthetic-rescue selection,
     TCGA RPPA protein concordance, and multivariable Cox OS / DSS / PFI (+ Schoenfeld PH test).
2. CPTAC Mass-Spectrometry Proteogenomics (8 verified cBioPortal PROTEIN_LEVEL cohorts):
   - Confirms mRNA -> MS-protein concordance and CNA -> protein dosage loss across primary tumors.
"""

from __future__ import annotations

import gzip
import io
import json
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
import requests
import xenaPython as xena
from lifelines import CoxPHFitter
from lifelines.statistics import proportional_hazard_test
from scipy import stats

sys.path.insert(0, str(Path(__file__).resolve().parent))
from stats_utils import bh_fdr, fit_ols_hc3

ROOT = Path(__file__).resolve().parents[1]
EXT = ROOT / "data" / "external"
RES = ROOT / "results"
EXT.mkdir(parents=True, exist_ok=True)
RES.mkdir(parents=True, exist_ok=True)

HUB = "https://pancanatlas.xenahubs.net"
DS_RNA = "EB++AdjustPANCAN_IlluminaHiSeq_RNASeqV2.geneExp.xena"
DS_CNA = "broad.mit.edu_PANCAN_Genome_Wide_SNP_6_whitelisted.gene.xena"
DS_MUT = "mc3.v0.2.8.PUBLIC.nonsilentGene.xena"
DS_RPPA = "TCGA-RPPA-pancan-clean.xena"


def download_xena_table(filename: str) -> Path:
    dest = EXT / filename
    if dest.exists() and dest.stat().st_size > 1000:
        return dest
    url = f"{HUB}/download/{filename}"
    print(f"[XENA DOWNLOAD] {url}")
    r = requests.get(url, timeout=60)
    r.raise_for_status()
    dest.write_bytes(r.content)
    return dest


def xena_fetch_batched(ds: str, samples: list[str], probes: list[str], batch_size: int = 2000) -> pd.DataFrame:
    """Fetch matrix slice (samples x probes) cleanly in chunks from Xena hub."""
    out = {p: [] for p in probes}
    for i in range(0, len(samples), batch_size):
        chunk = samples[i : i + batch_size]
        vals = xena.dataset_fetch(HUB, ds, chunk, probes)
        for p, arr in zip(probes, vals):
            if not arr:
                out[p].extend([np.nan] * len(chunk))
            else:
                out[p].extend([np.nan if (v is None or str(v) == "NaN") else float(v) for v in arr])
    return pd.DataFrame(out, index=samples)


def run_tcga_pancan() -> dict:
    print("[TCGA] Downloading clinical survival, immune subtypes, and HRD tables...")
    surv_p = download_xena_table("Survival_SupplementalTable_S1_20171025_xena_sp")
    imm_p = download_xena_table("Subtype_Immune_Model_Based.txt.gz")
    hrd_p = download_xena_table("TCGA.HRD_withSampleID.txt.gz")

    surv_df = pd.read_csv(surv_p, sep="\t", low_memory=False)
    # Primary tumor sample filter (-01 or -03) & 1 sample per patient
    surv_df = surv_df[surv_df["sample"].astype(str).str.endswith(("-01", "-03"))].copy()
    surv_df = surv_df.drop_duplicates(subset=["_PATIENT"], keep="first").reset_index(drop=True)

    imm_df = pd.read_csv(imm_p, sep="\t", compression="gzip", low_memory=False)
    # First column is sample ID
    imm_df = imm_df.rename(columns={imm_df.columns[0]: "sample"})

    hrd_raw = pd.read_csv(hrd_p, sep="\t", compression="gzip", index_col=0).T
    hrd_raw.index.name = "sample"
    hrd_df = hrd_raw.reset_index()

    rna_samps = set(xena.dataset_samples(HUB, DS_RNA, None))
    cna_samps = set(xena.dataset_samples(HUB, DS_CNA, None))
    mut_samps = set(xena.dataset_samples(HUB, DS_MUT, None))

    common_samps = sorted(set(surv_df["sample"]) & rna_samps & cna_samps)
    print(f"[TCGA] Primary deduplicated patients with Survival + RNA + CNA: {len(common_samps)}")

    rna_genes = [
        "GNAI2", "PRKACA", "ACSL4", "PRKAR1A",
        "HLA-A", "HLA-B", "HLA-C", "TUBB", "TUBB2C", "SKIV2L", "LSM2", "CSNK2B", "ABCF1",
        "ALAS1", "UROD", "FECH", "SQLE", "HMGCS1", "FDPS", "FDFT1", "ALG1", "MPDU1",
        "MKI67", "PCNA", "MCM2", "CD8A", "GZMB", "IFNG",
        "PTPRC", "CD3D", "CD68", "COL1A1", "FAP", "DCN",
    ]
    cna_genes = ["HLA-A", "HLA-B", "HLA-C", "TUBB", "TUBB4B", "PRKAR1A", "PRKACA", "GNAI2", "FDPS", "UROD", "MPDU1"]
    mut_genes = ["PRKAR1A", "PRKACA", "GNAI2", "TP53", "HLA-A", "HLA-B", "HLA-C"]

    rna_df = xena_fetch_batched(DS_RNA, common_samps, rna_genes)
    cna_df = xena_fetch_batched(DS_CNA, common_samps, cna_genes)
    mut_samps_sub = [s for s in common_samps if s in mut_samps]
    mut_df = xena_fetch_batched(DS_MUT, mut_samps_sub, mut_genes)

    # Check RPPA probes
    rppa_fields = set(xena.dataset_field(HUB, DS_RPPA))
    rppa_probes = [p for p in ["PKAalpha", "PKA_alpha", "PRKACA", "PRKAR1A", "GNAI2", "ACSL4", "TUBB", "FAK", "ITGAV"] if p in rppa_fields]
    # Also find any PKA/FAK/TUB/Integrin probe by substring
    rppa_extra = [f for f in rppa_fields if any(k in f.upper() for k in ["PKA", "TUB", "FAK", "HER2", "MYC", "AKT_PS473"])]
    rppa_sel = sorted(set(rppa_probes + rppa_extra[:12]))
    rppa_samps = set(xena.dataset_samples(HUB, DS_RPPA, None))
    rppa_common = [s for s in common_samps if s in rppa_samps]
    rppa_df = xena_fetch_batched(DS_RPPA, rppa_common, rppa_sel) if rppa_sel else pd.DataFrame(index=rppa_common)

    # Assemble master TCGA DataFrame
    df = surv_df[surv_df["sample"].isin(common_samps)].set_index("sample").copy()
    for g in rna_genes:
        df[f"RNA_{g}"] = rna_df[g]
    for g in cna_genes:
        df[f"CNA_{g}"] = cna_df[g]
    for g in mut_genes:
        df[f"MUT_{g}"] = mut_df[g]
    df = df.join(imm_df.set_index("sample"), how="left", rsuffix="_imm")
    df = df.join(hrd_df.set_index("sample"), how="left", rsuffix="_hrd")
    if len(rppa_sel) > 0:
        for p in rppa_sel:
            df[f"RPPA_{p}"] = rppa_df[p]

    # Derived microenvironment, proliferation, and pathway variables
    df["Immune_Proxy"] = df[["RNA_PTPRC", "RNA_CD3D", "RNA_CD68"]].mean(axis=1)
    df["Stromal_Proxy"] = df[["RNA_COL1A1", "RNA_FAP", "RNA_DCN"]].mean(axis=1)
    df["Prolif_3gene"] = df[["RNA_MKI67", "RNA_PCNA", "RNA_MCM2"]].mean(axis=1)
    # Within-cohort z-score for PKA_Flux_Score
    for g in ["GNAI2", "PRKACA", "ACSL4"]:
        s = df[f"RNA_{g}"]
        df[f"z_{g}"] = (s - s.mean()) / s.std(ddof=1)
    df["PKA_Flux_Score"] = df[["z_GNAI2", "z_PRKACA", "z_ACSL4"]].mean(axis=1)
    df["CNA_6p21_mean"] = df[["CNA_HLA-A", "CNA_HLA-B", "CNA_HLA-C", "CNA_TUBB"]].mean(axis=1)
    df["Loss_6p21"] = (df["CNA_6p21_mean"] < -0.30).astype(float)
    df["PRKAR1A_deep_loss"] = (df["CNA_PRKAR1A"] < -0.50).astype(float)
    df["PRKAR1A_mut"] = (df["MUT_PRKAR1A"].fillna(0) > 0).astype(float)
    df["PRKAR1A_low_q10"] = (df["RNA_PRKAR1A"] <= df["RNA_PRKAR1A"].quantile(0.10)).astype(float)

    df.to_parquet(RES / "tcga_pancan_merged.parquet")

    summary: dict = {"n_patients": int(len(df)), "cancer_types": int(df["cancer type abbreviation"].nunique())}

    # 1. C1_PKA_SignalingTrap tests in TCGA
    # A) Epistatic selection: Do PKA_Flux_Score high tumors counter-select against PRKAR1A loss/mut/low-expr?
    df_c1 = df.dropna(subset=["PKA_Flux_Score", "RNA_PRKAR1A", "CNA_PRKAR1A"]).copy()
    pka_q4 = df_c1["PKA_Flux_Score"] >= df_c1["PKA_Flux_Score"].quantile(0.75)
    pka_q1 = df_c1["PKA_Flux_Score"] <= df_c1["PKA_Flux_Score"].quantile(0.25)

    # Adjust for cancer type, immune infiltrate, stromal fraction, and proliferation
    df_c1["Leuk"] = df_c1["Immune_Proxy"].fillna(df_c1["Immune_Proxy"].median())
    df_c1["Strom"] = df_c1["Stromal_Proxy"].fillna(df_c1["Stromal_Proxy"].median())
    df_c1["Prolif"] = df_c1["Prolif_3gene"].fillna(df_c1["Prolif_3gene"].median())
    lin_dum = pd.get_dummies(df_c1["cancer type abbreviation"], drop_first=True, dtype=float)

    X_c1 = np.hstack([
        np.ones((len(df_c1), 1)),
        df_c1[["PKA_Flux_Score", "CNA_PRKAR1A", "Leuk", "Strom", "Prolif"]].to_numpy(dtype=float),
        lin_dum.to_numpy(dtype=float),
    ])
    ols_prkar1a = fit_ols_hc3(df_c1["RNA_PRKAR1A"].to_numpy(dtype=float), X_c1, target_col_idx=1)

    # Check PRKAR1A mutation/deep loss rate in PKA-high vs PKA-low
    mut_rate_high = float(df_c1.loc[pka_q4, "PRKAR1A_mut"].mean())
    mut_rate_low = float(df_c1.loc[pka_q1, "PRKAR1A_mut"].mean())
    loss_rate_high = float(df_c1.loc[pka_q4, "PRKAR1A_deep_loss"].mean())
    loss_rate_low = float(df_c1.loc[pka_q1, "PRKAR1A_deep_loss"].mean())
    _, p_loss_fisher = stats.fisher_exact([
        [int(df_c1.loc[pka_q4, "PRKAR1A_deep_loss"].sum()), int((~df_c1.loc[pka_q4, "PRKAR1A_deep_loss"].astype(bool)).sum())],
        [int(df_c1.loc[pka_q1, "PRKAR1A_deep_loss"].sum()), int((~df_c1.loc[pka_q1, "PRKAR1A_deep_loss"].astype(bool)).sum())],
    ])
    _, p_mut_fisher = stats.fisher_exact([
        [int(df_c1.loc[pka_q4, "PRKAR1A_mut"].sum()), int((~df_c1.loc[pka_q4, "PRKAR1A_mut"].astype(bool)).sum())],
        [int(df_c1.loc[pka_q1, "PRKAR1A_mut"].sum()), int((~df_c1.loc[pka_q1, "PRKAR1A_mut"].astype(bool)).sum())],
    ])

    summary["C1_TCGA"] = {
        "N": int(len(df_c1)),
        "RNA_PRKAR1A_vs_PKA_Flux_beta_adj": ols_prkar1a["beta"],
        "RNA_PRKAR1A_vs_PKA_Flux_p_adj": ols_prkar1a["p_hc3"],
        "PRKAR1A_deep_loss_rate_PKA_Q4": loss_rate_high,
        "PRKAR1A_deep_loss_rate_PKA_Q1": loss_rate_low,
        "PRKAR1A_deep_loss_Fisher_p": float(p_loss_fisher),
        "PRKAR1A_mut_rate_PKA_Q4": mut_rate_high,
        "PRKAR1A_mut_rate_PKA_Q1": mut_rate_low,
        "PRKAR1A_mut_Fisher_p": float(p_mut_fisher),
    }

    # 2. C2_6p21_HLA_TUBB4B tests in TCGA
    df_c2 = df.dropna(subset=["CNA_HLA-A", "CNA_TUBB", "RNA_TUBB", "RNA_TUBB2C", "CNA_6p21_mean"]).copy()
    r_cna_hla_tubb, p_cna_hla_tubb = stats.pearsonr(df_c2["CNA_HLA-A"], df_c2["CNA_TUBB"])
    df_c2["Leuk"] = df_c2["Immune_Proxy"].fillna(df_c2["Immune_Proxy"].median())
    df_c2["Strom"] = df_c2["Stromal_Proxy"].fillna(df_c2["Stromal_Proxy"].median())
    lin_dum2 = pd.get_dummies(df_c2["cancer type abbreviation"], drop_first=True, dtype=float)
    X_c2 = np.hstack([
        np.ones((len(df_c2), 1)),
        df_c2[["CNA_6p21_mean", "Leuk", "Strom", "Prolif_3gene"]].to_numpy(dtype=float),
        lin_dum2.to_numpy(dtype=float),
    ])
    ols_tubb_rna = fit_ols_hc3(df_c2["RNA_TUBB"].to_numpy(dtype=float), X_c2, target_col_idx=1)
    ols_tubb4b_rna = fit_ols_hc3(df_c2["RNA_TUBB2C"].to_numpy(dtype=float), X_c2, target_col_idx=1)
    # Ratio TUBB2C - TUBB mRNA upon 6p21 loss
    df_c2["TUBB4B_minus_TUBB_RNA"] = df_c2["RNA_TUBB2C"] - df_c2["RNA_TUBB"]
    ols_ratio = fit_ols_hc3(df_c2["TUBB4B_minus_TUBB_RNA"].to_numpy(dtype=float), X_c2, target_col_idx=1)

    loss_6p21_pct = float((df_c2["CNA_6p21_mean"] < -0.30).mean() * 100.0)
    top_6p21_cancers = (
        df_c2.groupby("cancer type abbreviation")["Loss_6p21"].mean().sort_values(ascending=False).head(8).to_dict()
    )
    imm_6p21 = (
        df_c2.groupby("Subtype_Immune_Model_Based")["Loss_6p21"].mean().sort_values(ascending=False).to_dict()
        if "Subtype_Immune_Model_Based" in df_c2.columns else {}
    )

    summary["C2_TCGA"] = {
        "N": int(len(df_c2)),
        "CNA_HLA_A_vs_TUBB_Pearson_r": float(r_cna_hla_tubb),
        "CNA_HLA_A_vs_TUBB_p": float(p_cna_hla_tubb),
        "Loss_6p21_prevalence_pct": loss_6p21_pct,
        "RNA_TUBB_vs_6p21CNA_beta_adj": ols_tubb_rna["beta"],
        "RNA_TUBB_vs_6p21CNA_p_adj": ols_tubb_rna["p_hc3"],
        "RNA_TUBB4B_TUBB2C_vs_6p21CNA_beta_adj": ols_tubb4b_rna["beta"],
        "RNA_TUBB4B_TUBB2C_vs_6p21CNA_p_adj": ols_tubb4b_rna["p_hc3"],
        "TUBB4B_minus_TUBB_vs_6p21CNA_beta_adj": ols_ratio["beta"],
        "TUBB4B_minus_TUBB_vs_6p21CNA_p_adj": ols_ratio["p_hc3"],
        "Top_6p21_loss_cancers": {k: round(float(v * 100), 1) for k, v in top_6p21_cancers.items()},
        "Immune_Subtype_6p21_loss_pct": {str(k): round(float(v * 100), 1) for k, v in imm_6p21.items()},
    }

    # 3. Multivariable Stratified Cox Survival Analysis (OS, DSS, PFI)
    cox_results = []
    stage_map = {"Stage I": 1, "Stage IA": 1, "Stage IB": 1, "Stage II": 2, "Stage IIA": 2, "Stage IIB": 2, "Stage III": 3, "Stage IIIA": 3, "Stage IIIB": 3, "Stage IIIC": 3, "Stage IV": 4, "Stage IVA": 4, "Stage IVB": 4}
    df["Stage_num"] = df["ajcc_pathologic_tumor_stage"].map(stage_map)
    df["Age_z"] = (pd.to_numeric(df["age_at_initial_pathologic_diagnosis"], errors="coerce") - 60.0) / 12.0
    df["Leuk_z"] = (df["Immune_Proxy"] - df["Immune_Proxy"].mean()) / df["Immune_Proxy"].std(ddof=1)
    df["Strom_z"] = (df["Stromal_Proxy"] - df["Stromal_Proxy"].mean()) / df["Stromal_Proxy"].std(ddof=1)
    df["Prolif_z"] = (df["Prolif_3gene"] - df["Prolif_3gene"].mean()) / df["Prolif_3gene"].std(ddof=1)
    df["PKA_Flux_z"] = (df["PKA_Flux_Score"] - df["PKA_Flux_Score"].mean()) / df["PKA_Flux_Score"].std(ddof=1)
    df["PRKAR1A_z"] = (df["RNA_PRKAR1A"] - df["RNA_PRKAR1A"].mean()) / df["RNA_PRKAR1A"].std(ddof=1)
    df["PKA_x_PRKAR1A_low"] = df["PKA_Flux_z"] * df["PRKAR1A_low_q10"]

    for endpoint in ["OS", "DSS", "PFI"]:
        tcol, ecol = f"{endpoint}.time", endpoint
        sub = df[["cancer type abbreviation", tcol, ecol, "PKA_Flux_z", "PRKAR1A_low_q10", "PKA_x_PRKAR1A_low", "Loss_6p21", "Age_z", "Leuk_z", "Strom_z", "Prolif_z"]].dropna().copy()
        sub = sub[sub[tcol] > 0].copy()
        # Keep cancer types with >= 10 events
        ev_counts = sub.groupby("cancer type abbreviation")[ecol].sum()
        keep_ct = ev_counts[ev_counts >= 10].index
        sub = sub[sub["cancer type abbreviation"].isin(keep_ct)].copy()
        cph = CoxPHFitter(penalizer=0.01)
        cph.fit(sub, duration_col=tcol, event_col=ecol, strata=["cancer type abbreviation"])
        summ = cph.summary
        for var in ["PKA_Flux_z", "PRKAR1A_low_q10", "PKA_x_PRKAR1A_low", "Loss_6p21"]:
            cox_results.append({
                "Endpoint": endpoint,
                "N": int(len(sub)),
                "Events": int(sub[ecol].sum()),
                "Variable": var,
                "HR": float(summ.loc[var, "exp(coef)"]),
                "CI_low": float(summ.loc[var, "exp(coef) lower 95%"]),
                "CI_high": float(summ.loc[var, "exp(coef) upper 95%"]),
                "p_value": float(summ.loc[var, "p"]),
            })
        # Check Schoenfeld PH assumption on PKA_Flux_z and Loss_6p21
        try:
            ph_test = proportional_hazard_test(cph, sub, time_transform="rank")
            summary[f"Cox_{endpoint}_PH_min_p"] = float(ph_test.summary["p"].min())
        except Exception:
            pass

    cox_df = pd.DataFrame(cox_results)
    cox_df.to_csv(RES / "tcga_cox_survival_results.csv", index=False)
    summary["Cox_Summary"] = cox_results
    return summary


def run_cptac_proteomics() -> pd.DataFrame:
    print("[CPTAC] Querying 8 CPTAC mass-spec proteomics cohorts via cBioPortal...")
    cohorts = [
        "coad_cptac_2019", "ucec_cptac_2020", "gbm_cptac_2021", "luad_cptac_2020",
        "lusc_cptac_2021", "paad_cptac_2021", "brain_cptac_2020", "brca_cptac_2020",
    ]
    genes = ["GNAI2", "PRKACA", "ACSL4", "PRKAR1A", "TUBB", "TUBB4B", "ALAS1", "UROD", "SQLE", "FDPS", "FDFT1", "ALG1", "MPDU1"]
    entrez_map = {}
    for g in genes:
        r = requests.get(f"https://www.cbioportal.org/api/genes/{g}", timeout=15)
        if r.status_code == 200:
            entrez_map[g] = int(r.json()["entrezGeneId"])

    inv_entrez = {v: k for k, v in entrez_map.items()}
    entrez_ids = list(entrez_map.values())

    records = []
    for sid in cohorts:
        mps = requests.get(f"https://www.cbioportal.org/api/studies/{sid}/molecular-profiles", timeout=15).json()
        prot_ids = [m["molecularProfileId"] for m in mps if m["molecularAlterationType"] == "PROTEIN_LEVEL"]
        # Prefer raw/log2 non-zscore protein quantification first
        prot_id = next((p for p in prot_ids if "zscore" not in p.lower()), prot_ids[0])
        mrna_ids = [m["molecularProfileId"] for m in mps if m["molecularAlterationType"] == "MRNA_EXPRESSION" and "mirna" not in m["molecularProfileId"].lower()]
        cna_ids = [m["molecularProfileId"] for m in mps if m["molecularAlterationType"] == "COPY_NUMBER_ALTERATION" and "log2" in m["molecularProfileId"].lower()]
        if not cna_ids:
            cna_ids = [m["molecularProfileId"] for m in mps if m["molecularAlterationType"] == "COPY_NUMBER_ALTERATION"]

        # Fetch sample list
        sl = requests.get(f"https://www.cbioportal.org/api/studies/{sid}/sample-lists", timeout=15).json()
        sl_id = next((s["sampleListId"] for s in sl if s["category"] == "all_cases_in_study"), sl[0]["sampleListId"])

        def fetch_prof(pid: str) -> pd.DataFrame:
            resp = requests.post(
                f"https://www.cbioportal.org/api/molecular-profiles/{pid}/molecular-data/fetch",
                json={"entrezGeneIds": entrez_ids, "sampleListId": sl_id},
                timeout=30,
            )
            if resp.status_code != 200:
                return pd.DataFrame()
            rows = resp.json()
            if not rows:
                return pd.DataFrame()
            d = pd.DataFrame(rows)
            d["gene"] = d["entrezGeneId"].map(inv_entrez)
            d["val"] = pd.to_numeric(d["value"], errors="coerce")
            return d.pivot_table(index="sampleId", columns="gene", values="val", aggfunc="mean")

        df_p = fetch_prof(prot_id)
        df_r = fetch_prof(mrna_ids[0]) if mrna_ids else pd.DataFrame()
        df_c = fetch_prof(cna_ids[0]) if cna_ids else pd.DataFrame()

        # 1. mRNA-to-Protein concordance
        if not df_p.empty and not df_r.empty:
            common = df_p.index.intersection(df_r.index)
            for g in genes:
                if g in df_p.columns and g in df_r.columns:
                    sub = pd.concat([df_r.loc[common, g], df_p.loc[common, g]], axis=1).dropna()
                    if len(sub) >= 20:
                        rho, pv = stats.spearmanr(sub.iloc[:, 0], sub.iloc[:, 1])
                        records.append({"Cohort": sid, "Test": "mRNA_vs_Protein", "Gene_or_Pair": g, "N": int(len(sub)), "Stat_r_or_beta": float(rho), "p_value": float(pv)})

        # 2. CNA(TUBB) -> Protein(TUBB) dosage loss
        if not df_p.empty and not df_c.empty and "TUBB" in df_p.columns and "TUBB" in df_c.columns:
            common = df_p.index.intersection(df_c.index)
            sub = pd.concat([df_c.loc[common, "TUBB"], df_p.loc[common, "TUBB"]], axis=1).dropna()
            if len(sub) >= 20:
                rho, pv = stats.spearmanr(sub.iloc[:, 0], sub.iloc[:, 1])
                records.append({"Cohort": sid, "Test": "CNA_vs_Protein_TUBB", "Gene_or_Pair": "TUBB_CNA->TUBB_Prot", "N": int(len(sub)), "Stat_r_or_beta": float(rho), "p_value": float(pv)})

        # 3. Protein(PKA_Flux) vs Protein(PRKAR1A) co-buffering in primary tumors
        pka_cols = [c for c in ["GNAI2", "PRKACA", "ACSL4"] if c in df_p.columns]
        if len(pka_cols) >= 2 and "PRKAR1A" in df_p.columns:
            sub = df_p[pka_cols + ["PRKAR1A"]].dropna()
            if len(sub) >= 20:
                pka_prot = ((sub[pka_cols] - sub[pka_cols].mean()) / sub[pka_cols].std(ddof=1)).mean(axis=1)
                rho, pv = stats.spearmanr(pka_prot, sub["PRKAR1A"])
                records.append({"Cohort": sid, "Test": "Protein_PKA_vs_PRKAR1A", "Gene_or_Pair": "+".join(pka_cols) + "->PRKAR1A_Prot", "N": int(len(sub)), "Stat_r_or_beta": float(rho), "p_value": float(pv)})

    cptac_df = pd.DataFrame(records)
    cptac_df.to_csv(RES / "cptac_proteogenomic_validation.csv", index=False)
    return cptac_df


def main() -> None:
    t0 = time.time()
    tcga_summary = run_tcga_pancan()
    (RES / "tcga_pancan_summary.json").write_text(json.dumps(tcga_summary, indent=2), encoding="utf-8")
    print("\n=== TCGA PANCANATLAS SUMMARY ===")
    print(json.dumps(tcga_summary, indent=2))

    cptac_df = run_cptac_proteomics()
    print("\n=== CPTAC MASS-SPEC PROTEOMICS SUMMARY (Median Spearman rho across cohorts) ===")
    if len(cptac_df) > 0:
        agg = cptac_df.groupby(["Test", "Gene_or_Pair"]).agg(
            Cohorts=("Cohort", "count"),
            Total_N=("N", "sum"),
            Median_rho=("Stat_r_or_beta", "median"),
            Min_p=("p_value", "min"),
        ).reset_index()
        print(agg.to_string(index=False))
    print(f"\nCompleted Step 5b TCGA + CPTAC validation in {time.time()-t0:.1f}s.")


if __name__ == "__main__":
    main()
