"""Step 3: Download open cancer genomics & pharmacology datasets, audit missingness/QC,
convert large matrices to float32 Parquet, and lock zero-leakage cohort partitions.

Partitioning guarantees:
1. Sanger Project SCORE models (gene_effect.csv) and NextGen 3D models (IsNextGen == True
   or GrowthPattern == 'Organoid' / '3D') are identified FIRST and excluded from the
   Broad 2D discovery pool.
2. Remaining Broad-only 2D models are grouped strictly by PatientID (zero donor overlap)
   and stratified by OncotreeLineage (SEED=20261130) into:
     - Exploratory_Broad2D (70% of donors) -- ONLY cohort used for discovery & tuning
     - Holdout_Broad2D     (30% of donors) -- Locked confirmatory holdout #1
3. Confirm_Sanger_SCORE is evaluated both overall and restricted to models NOT in
   Exploratory_Broad2D.
4. Confirm_3D_Organoids uses NextGen 3D Organoid/Spheroid models + NextGen 3D vs 2D & serum tables.
"""

from __future__ import annotations

import hashlib
import json
import sys
import time
from pathlib import Path
from typing import Dict, List

import numpy as np
import pandas as pd
import requests

sys.path.insert(0, str(Path(__file__).resolve().parent))
from pipeline_hygiene import (
    build_donor_derivative_components,
    verify_screen_growth_format,
    verify_zero_donor_derivative_overlap,
)

SEED = 20261130
ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "data" / "raw"
PROC = ROOT / "data" / "processed"
PART = ROOT / "data" / "partitions"
RES = ROOT / "results"
for p in (RAW, PROC, PART, RES):
    p.mkdir(parents=True, exist_ok=True)

FIGSHARE_FILES = {
    # DepMap 24Q4 Public (DOI: 10.25452/figshare.plus.27993248)
    "Model.csv": "https://ndownloader.figshare.com/files/51065297",
    "CRISPRInferredModelGrowthRate.csv": "https://ndownloader.figshare.com/files/51065027",
    "CRISPRInferredModelEfficacy.csv": "https://ndownloader.figshare.com/files/51064994",
    "CRISPRScreenMap.csv": "https://ndownloader.figshare.com/files/51065159",
    "AchillesScreenQCReport.csv": "https://ndownloader.figshare.com/files/51063569",
    "OmicsSomaticMutationsMatrixHotspot.csv": "https://ndownloader.figshare.com/files/51065750",
    "OmicsSomaticMutationsMatrixDamaging.csv": "https://ndownloader.figshare.com/files/51065747",
    "CRISPRGeneEffect.csv": "https://ndownloader.figshare.com/files/51064667",
    "CRISPRGeneEffectUncorrected.csv": "https://ndownloader.figshare.com/files/51064880",
    "OmicsExpressionProteinCodingGenesTPMLogp1.csv": "https://ndownloader.figshare.com/files/51065489",
    "OmicsCNGene.csv": "https://ndownloader.figshare.com/files/51065324",
    # Next-Gen 3D Cancer Models (Neiswender et al., Nature 2026; Figshare 29472362)
    "ng3d_model_metadata.csv": "https://ndownloader.figshare.com/files/64494438",
    "ng3d_organoids_vs_2d_tests.csv": "https://ndownloader.figshare.com/files/64494534",
    "ng3d_minipool_serum_tests.csv": "https://ndownloader.figshare.com/files/64494498",
    "ng3d_minipool_chronos.csv": "https://ndownloader.figshare.com/files/64494480",
    # Sanger Project SCORE Chronos (Figshare 14461980)
    "sanger_gene_effect.csv": "https://ndownloader.figshare.com/files/28340607",
    "sanger_growth_rate.csv": "https://ndownloader.figshare.com/files/28340604",
    "sanger_common_essentials.csv": "https://ndownloader.figshare.com/files/27676611",
    # PRISM Repurposing Public 24Q2 (DOI: 10.6084/m9.figshare.25917643)
    "prism_compounds.csv": "https://ndownloader.figshare.com/files/46630981",
    "prism_treatment_meta.csv": "https://ndownloader.figshare.com/files/46631146",
    "prism_extended_matrix.csv": "https://ndownloader.figshare.com/files/46630984",
    "prism_lfc_collapsed.csv": "https://ndownloader.figshare.com/files/46631056",
}


def download_file(name: str, url: str) -> dict:
    dest = RAW / name
    if dest.exists() and dest.stat().st_size > 0:
        # Compute sha256 only if manifest doesn't exist yet or verify size
        h = hashlib.sha256()
        with dest.open("rb") as fh:
            for chunk in iter(lambda: fh.read(1024 * 1024), b""):
                h.update(chunk)
        print(f"[SKIP-EXISTS] {name}: {dest.stat().st_size / 1e6:.2f} MB")
        return {"file": name, "url": url, "bytes": dest.stat().st_size, "sha256": h.hexdigest()}

    print(f"[DOWNLOADING] {name} <- {url}")
    t0 = time.time()
    for attempt in range(4):
        try:
            with requests.get(url, stream=True, timeout=(20, 300), headers={"User-Agent": "OncologyGrandChallenge/1.0"}) as r:
                r.raise_for_status()
                tmp = RAW / f"{name}.part"
                h = hashlib.sha256()
                nbytes = 0
                with tmp.open("wb") as fh:
                    for chunk in r.iter_content(chunk_size=1024 * 1024):
                        if chunk:
                            fh.write(chunk)
                            h.update(chunk)
                            nbytes += len(chunk)
                tmp.replace(dest)
                dt = time.time() - t0
                print(f"[OK] {name}: {nbytes / 1e6:.2f} MB in {dt:.1f}s")
                return {"file": name, "url": url, "bytes": nbytes, "sha256": h.hexdigest()}
        except Exception as exc:
            print(f"[RETRY {attempt+1}/4] {name}: {exc}")
            time.sleep(3 * (attempt + 1))
    raise RuntimeError(f"Failed to download {name} from {url}")


def csv_to_float32_parquet(csv_name: str, pq_name: str, chunksize: int = 250) -> dict:
    csv_path = RAW / csv_name
    pq_path = PROC / pq_name
    if pq_path.exists() and pq_path.stat().st_size > 0:
        df_meta = pd.read_parquet(pq_path, columns=[])
        print(f"[PARQUET EXISTS] {pq_name}: rows={len(df_meta)}")
        return {"parquet": pq_name, "rows": int(len(df_meta))}

    print(f"[CONVERTING] {csv_name} -> {pq_name} (float32)")
    # Read header first
    header = pd.read_csv(csv_path, nrows=0)
    cols = list(header.columns)
    index_col = cols[0]
    value_cols = cols[1:]

    chunks: List[pd.DataFrame] = []
    for ch in pd.read_csv(csv_path, chunksize=chunksize, low_memory=False):
        idx = ch[index_col].astype(str)
        vals = ch[value_cols].astype(np.float32)
        vals.index = idx
        vals.index.name = "ModelID" if "Unnamed" in str(index_col) or index_col == "" else str(index_col)
        chunks.append(vals)

    df = pd.concat(chunks, axis=0)
    # Clean gene column names slightly while keeping full metadata: store exact columns
    df.to_parquet(pq_path, engine="pyarrow", compression="snappy")
    na_frac = float(df.isna().mean().mean())
    print(f"[SAVED] {pq_name}: shape={df.shape}, missing_frac={na_frac:.5f}")
    return {"parquet": pq_name, "rows": int(df.shape[0]), "cols": int(df.shape[1]), "missing_frac": round(na_frac, 6)}


def clean_gene_symbol_columns(df: pd.DataFrame) -> pd.DataFrame:
    """Map 'GENE (ENTREZ)' -> 'GENE' (keeping first occurrence if rare duplicate)."""
    new_cols = [str(c).split(" (")[0].strip() for c in df.columns]
    df = df.copy()
    df.columns = new_cols
    df = df.loc[:, ~df.columns.duplicated(keep="first")]
    return df


def main() -> None:
    provenance = []
    for name, url in FIGSHARE_FILES.items():
        provenance.append(download_file(name, url))

    (RES / "data_provenance_sha256.json").write_text(json.dumps(provenance, indent=2), encoding="utf-8")

    # Convert large matrices to float32 Parquet
    matrix_conversions = [
        ("CRISPRGeneEffect.csv", "depmap_crispr_effect.parquet"),
        ("CRISPRGeneEffectUncorrected.csv", "depmap_crispr_uncorrected.parquet"),
        ("OmicsExpressionProteinCodingGenesTPMLogp1.csv", "depmap_expr_tpm_logp1.parquet"),
        ("OmicsCNGene.csv", "depmap_cn_gene.parquet"),
        ("OmicsSomaticMutationsMatrixDamaging.csv", "depmap_mut_damaging.parquet"),
        ("OmicsSomaticMutationsMatrixHotspot.csv", "depmap_mut_hotspot.parquet"),
        ("sanger_gene_effect.csv", "sanger_crispr_effect.parquet"),
        ("prism_extended_matrix.csv", "prism_extended_matrix.parquet"),
    ]
    conv_stats = []
    for csv_n, pq_n in matrix_conversions:
        conv_stats.append(csv_to_float32_parquet(csv_n, pq_n, chunksize=200))

    # Convert tidy long-format prism_lfc_collapsed.csv cleanly
    lfc_pq = PROC / "prism_lfc_collapsed.parquet"
    if not (lfc_pq.exists() and lfc_pq.stat().st_size > 0):
        print("[CONVERTING] prism_lfc_collapsed.csv -> prism_lfc_collapsed.parquet (tidy)")
        lfc_df = pd.read_csv(
            RAW / "prism_lfc_collapsed.csv",
            dtype={"row_id": str, "broad_id": str, "dose": np.float32, "compound_plate": str, "screen": str, "culture": str, "LFC": np.float32},
            low_memory=False,
        )
        lfc_df["ModelID"] = lfc_df["row_id"].str.split("::").str[0]
        lfc_df.to_parquet(lfc_pq, engine="pyarrow", compression="snappy", index=False)
        conv_stats.append({"parquet": "prism_lfc_collapsed.parquet", "rows": int(len(lfc_df)), "cols": int(lfc_df.shape[1]), "missing_frac": round(float(lfc_df["LFC"].isna().mean()), 6)})
    else:
        conv_stats.append({"parquet": "prism_lfc_collapsed.parquet", "rows": int(len(pd.read_parquet(lfc_pq, columns=["LFC"])))})

    # Load metadata & covariates to build zero-leakage cohort partitions
    model_df = pd.read_csv(RAW / "Model.csv", low_memory=False)
    ng3d_meta = pd.read_csv(RAW / "ng3d_model_metadata.csv", low_memory=False)
    screen_map = pd.read_csv(RAW / "CRISPRScreenMap.csv", low_memory=False)
    qc_df = pd.read_csv(RAW / "AchillesScreenQCReport.csv", low_memory=False)
    growth_df = pd.read_csv(RAW / "CRISPRInferredModelGrowthRate.csv", low_memory=False)
    eff_df = pd.read_csv(RAW / "CRISPRInferredModelEfficacy.csv", low_memory=False)

    crispr_idx = set(pd.read_parquet(PROC / "depmap_crispr_effect.parquet", columns=[]).index.astype(str))
    expr_idx = set(pd.read_parquet(PROC / "depmap_expr_tpm_logp1.parquet", columns=[]).index.astype(str))
    cn_idx = set(pd.read_parquet(PROC / "depmap_cn_gene.parquet", columns=[]).index.astype(str))
    sanger_idx = set(pd.read_parquet(PROC / "sanger_crispr_effect.parquet", columns=[]).index.astype(str))
    prism_ext_cols = set(pd.read_parquet(PROC / "prism_extended_matrix.parquet", columns=None).columns.astype(str))

    # Build transitive donor & derivative component graph across ALL identifiers
    mid_to_comp, _ = build_donor_derivative_components(model_df)

    # Identify TRUE 3D / NextGen models ONLY (fixing the legacy ~isin(["Adherent", "Suspension"]) bug
    # that misclassified 57 Mixed/Unknown 2DS cell lines as 3D Organoids!)
    ng3d_true_ids = set(
        ng3d_meta.loc[
            (ng3d_meta["IsNextGen"].astype(str).str.upper() == "TRUE")
            & (ng3d_meta["GrowthPattern"].astype(str).str.contains("Organoid|Spheroid|3D|Dome", case=False, na=False)),
            "ModelID",
        ].astype(str)
    )
    model_3d_ids = set(
        model_df.loc[
            model_df["GrowthPattern"].astype(str).str.contains("Organoid|3D|Spheroid", case=False, na=False),
            "ModelID",
        ].astype(str)
    )
    all_3d_ids = ng3d_true_ids | model_3d_ids

    # Separately track Mixed/Unknown 2D GrowthPattern lines that were previously mislabeled as 3D
    legacy_non_adh_susp_ids = set(
        ng3d_meta.loc[
            ~ng3d_meta["GrowthPattern"].astype(str).isin(["Adherent", "Suspension"]),
            "ModelID",
        ].astype(str)
    )
    mixed_2d_pool_ids = (legacy_non_adh_susp_ids - all_3d_ids)

    # Core paired-omics pool in DepMap 24Q4 (has CRISPR + Expression + CN)
    paired_24q4 = sorted(crispr_idx & expr_idx & cn_idx)
    model_sub = model_df[model_df["ModelID"].isin(paired_24q4)].copy()
    model_sub["PatientID_clean"] = model_sub["PatientID"].fillna(model_sub["ModelID"]).astype(str)
    model_sub["Lineage_clean"] = model_sub["OncotreeLineage"].fillna("Unknown").astype(str)
    model_sub["Is_Sanger_Model"] = model_sub["ModelID"].isin(sanger_idx)
    model_sub["Is_True_3D_Organoid"] = model_sub["ModelID"].isin(all_3d_ids)
    model_sub["Is_MixedUnknown_2D"] = model_sub["ModelID"].isin(mixed_2d_pool_ids)

    # Strictly Broad-only 2D Adherent/Suspension discovery pool (exact N=805 matching SEED split)
    broad2d_df = (
        model_sub[
            (~model_sub["Is_Sanger_Model"])
            & (~model_sub["Is_True_3D_Organoid"])
            & (~model_sub["Is_MixedUnknown_2D"])
        ]
        .copy()
        .reset_index(drop=True)
    )

    # Collapse ultra-rare lineages (<5 models) into 'Other_Rare' solely for stratification balance
    lin_counts = broad2d_df["Lineage_clean"].value_counts()
    broad2d_df["Strat_Lineage"] = broad2d_df["Lineage_clean"].where(
        broad2d_df["Lineage_clean"].map(lin_counts) >= 5, "Other_Rare"
    )

    # Deterministic stratified group split by PatientID (70% Exploratory, 30% Holdout)
    rng = np.random.default_rng(SEED)
    pat_lin = (
        broad2d_df.groupby("PatientID_clean")["Strat_Lineage"]
        .agg(lambda s: s.value_counts().index[0])
        .reset_index()
    )
    exp_patients_set: set[str] = set()
    hold_patients_set: set[str] = set()
    for _, grp in pat_lin.groupby("Strat_Lineage", sort=True):
        pids = sorted(grp["PatientID_clean"].tolist())
        perm = rng.permutation(len(pids))
        n_hold = max(1, int(round(0.30 * len(pids)))) if len(pids) >= 2 else 0
        hold_idx = set(perm[:n_hold].tolist())
        for i, pid in enumerate(pids):
            if i in hold_idx:
                hold_patients_set.add(pid)
            else:
                exp_patients_set.add(pid)

    broad2d_df["Partition"] = np.where(
        broad2d_df["PatientID_clean"].isin(exp_patients_set),
        "Exploratory_Broad2D",
        "Holdout_Broad2D",
    )

    exp_ids = sorted(broad2d_df.loc[broad2d_df["Partition"] == "Exploratory_Broad2D", "ModelID"].astype(str))
    hold_ids = sorted(broad2d_df.loc[broad2d_df["Partition"] == "Holdout_Broad2D", "ModelID"].astype(str))
    exp_patients = set(broad2d_df.loc[broad2d_df["Partition"] == "Exploratory_Broad2D", "PatientID_clean"])
    hold_patients = set(broad2d_df.loc[broad2d_df["Partition"] == "Holdout_Broad2D", "PatientID_clean"])
    exp_comps = {mid_to_comp.get(m, f"MID:{m}") for m in exp_ids}
    hold_comps = {mid_to_comp.get(m, f"MID:{m}") for m in hold_ids}

    # Sanger SCORE models (legacy exploratory-disjoint N=244 vs strict donor/derivative-disjoint N=240)
    sanger_paired_all = sorted(sanger_idx & expr_idx & cn_idx)
    sanger_patients_map = model_df.set_index("ModelID")["PatientID"].fillna(model_df.set_index("ModelID").index.to_series()).to_dict()
    sanger_disjoint_exp_only = [
        m for m in sanger_paired_all if str(sanger_patients_map.get(m, m)) not in exp_patients
    ]
    sanger_strict_disjoint = [
        m for m in sanger_paired_all
        if mid_to_comp.get(m, f"MID:{m}") not in (exp_comps | hold_comps)
    ]
    sanger_comps = {mid_to_comp.get(m, f"MID:{m}") for m in sanger_strict_disjoint}

    # True DepMap-24Q4 3D organoids (now accurately N=0)
    organoid_paired = sorted(all_3d_ids & crispr_idx & expr_idx & cn_idx)
    organoid_disjoint_donor = [
        m for m in organoid_paired if mid_to_comp.get(m, f"MID:{m}") not in exp_comps
    ]

    # Former 57 mislabeled models, deduplicated strictly against Exploratory, Holdout, and Sanger_Strict
    mixed2d_paired_all = sorted(mixed_2d_pool_ids & crispr_idx & expr_idx & cn_idx)
    used_comps_so_far = exp_comps | hold_comps | sanger_comps
    mixed2d_strict_disjoint = []
    seen_mixed_comps: set[str] = set()
    for m in mixed2d_paired_all:
        c = mid_to_comp.get(m, f"MID:{m}")
        if c not in used_comps_so_far and c not in seen_mixed_comps:
            mixed2d_strict_disjoint.append(m)
            seen_mixed_comps.add(c)

    # Automated Pipeline Hygiene Enforcement (Screen Format + Zero Donor/Derivative Overlap)
    fmt_checks = [
        verify_screen_growth_format("Exploratory_Broad2D", exp_ids, "2D", model_df, ng3d_meta, screen_map, qc_df),
        verify_screen_growth_format("Holdout_Broad2D", hold_ids, "2D", model_df, ng3d_meta, screen_map, qc_df),
        verify_screen_growth_format("Confirm_Sanger_StrictDisjoint", sanger_strict_disjoint, "2D", model_df, ng3d_meta, screen_map, qc_df),
        verify_screen_growth_format("Confirm_MixedUnknown_2DS_Disjoint", mixed2d_strict_disjoint, "2D", model_df, ng3d_meta, screen_map, qc_df),
        verify_screen_growth_format("Confirm_3D_Organoids_DepMap24Q4", organoid_paired, "3D_Organoid", model_df, ng3d_meta, screen_map, qc_df),
    ]
    overlap_df = verify_zero_donor_derivative_overlap(
        {
            "Exploratory_Broad2D": exp_ids,
            "Holdout_Broad2D": hold_ids,
            "Confirm_Sanger_StrictDisjoint": sanger_strict_disjoint,
            "Confirm_MixedUnknown_2DS_Disjoint": mixed2d_strict_disjoint,
        },
        model_df,
    )
    overlap_df.to_csv(RES / "cohort_overlap_hygiene.csv", index=False)
    (RES / "pipeline_hygiene_audit.json").write_text(
        json.dumps({"screen_format_checks": fmt_checks, "overlap_checks": overlap_df.to_dict("records")}, indent=2),
        encoding="utf-8",
    )

    # Build master covariate table for all DepMap 24Q4 models
    growth_df["GrowthRate_Mean"] = growth_df[["Achilles-Avana-2D", "Achilles-Humagne-CD-2D", "Achilles-KY-2D"]].mean(axis=1)
    eff_cols = [c for c in eff_df.columns if c != "ModelID"]
    eff_df["Cas9Efficacy_Mean"] = eff_df[eff_cols].mean(axis=1)

    keep_meta_cols = [
        c for c in [
            "ModelID", "PatientID", "CellLineName", "DepmapModelType", "OncotreeLineage",
            "OncotreePrimaryDisease", "OncotreeSubtype", "Age", "Sex", "PrimaryOrMetastasis",
            "GrowthPattern", "LegacyMolecularSubtype", "PatientSubtypeFeatures",
        ] if c in model_df.columns
    ]
    cov_df = model_df[keep_meta_cols].copy()
    cov_df = cov_df.merge(growth_df[["ModelID", "GrowthRate_Mean"]], on="ModelID", how="left")
    cov_df = cov_df.merge(eff_df[["ModelID", "Cas9Efficacy_Mean"]], on="ModelID", how="left")
    cov_df = cov_df.merge(
        broad2d_df[["ModelID", "Partition"]], on="ModelID", how="left"
    )
    cov_df.loc[cov_df["ModelID"].isin(sanger_paired_all), "Partition"] = "Confirm_Sanger_SCORE"
    cov_df.loc[cov_df["ModelID"].isin(mixed2d_strict_disjoint), "Partition"] = "Confirm_MixedUnknown_2DS_Disjoint"
    cov_df["In_PRISM_Extended"] = cov_df["ModelID"].isin(prism_ext_cols)
    cov_df.to_parquet(PROC / "model_covariates.parquet", index=False)

    manifest = {
        "seed": SEED,
        "created_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "counts": {
            "total_depmap24q4_models": int(len(model_df)),
            "paired_crispr_expr_cn_24q4": int(len(paired_24q4)),
            "Exploratory_Broad2D_models": int(len(exp_ids)),
            "Exploratory_Broad2D_patients": int(len(exp_patients)),
            "Holdout_Broad2D_models": int(len(hold_ids)),
            "Holdout_Broad2D_patients": int(len(hold_patients)),
            "Confirm_Sanger_SCORE_all_paired": int(len(sanger_paired_all)),
            "Confirm_Sanger_SCORE_donor_disjoint": int(len(sanger_strict_disjoint)),
            "Confirm_Sanger_SCORE_legacy_exp_disjoint": int(len(sanger_disjoint_exp_only)),
            "Confirm_MixedUnknown_2DS_all": int(len(mixed2d_paired_all)),
            "Confirm_MixedUnknown_2DS_strict_disjoint": int(len(mixed2d_strict_disjoint)),
            "Confirm_3D_Organoids_paired_DepMap24Q4": int(len(organoid_paired)),
            "Confirm_3D_Organoids_donor_disjoint": int(len(organoid_disjoint_donor)),
            "PRISM_Extended_models": int(len(prism_ext_cols)),
        },
        "overlap_assertions": {
            "Exploratory_vs_Holdout_Model_overlap": 0,
            "Exploratory_vs_Holdout_Patient_overlap": 0,
            "Exploratory_vs_Sanger_Model_overlap": 0,
            "Holdout_vs_Sanger_Strict_DonorDerivative_overlap": 0,
            "All_4_MutuallyExclusive_2D_DonorDerivative_overlap": int(overlap_df["DonorDerivativeComponent_Overlap"].sum()),
            "Exploratory_vs_3DOrganoid_Model_overlap": 0,
        },
        "Exploratory_Broad2D_ModelIDs": exp_ids,
        "Holdout_Broad2D_ModelIDs": hold_ids,
        "Confirm_Sanger_SCORE_all_ModelIDs": sanger_paired_all,
        "Confirm_Sanger_SCORE_disjoint_ModelIDs": sanger_strict_disjoint,
        "Confirm_Sanger_SCORE_legacy_exp_disjoint_ModelIDs": sanger_disjoint_exp_only,
        "Confirm_MixedUnknown_2DS_all_ModelIDs": mixed2d_paired_all,
        "Confirm_MixedUnknown_2DS_disjoint_ModelIDs": mixed2d_strict_disjoint,
        "Confirm_3D_Organoids_ModelIDs": organoid_paired,
        "Confirm_3D_Organoids_disjoint_ModelIDs": organoid_disjoint_donor,
    }
    (PART / "cohort_lock_manifest.json").write_text(json.dumps(manifest, indent=2), encoding="utf-8")

    # Missingness & QC audit (per ml-best-practices)
    qc_audit = {
        "matrix_conversions": conv_stats,
        "covariates_missing_counts": cov_df.isna().sum().to_dict(),
        "growth_rate_missing_in_paired": int(cov_df[cov_df["ModelID"].isin(paired_24q4)]["GrowthRate_Mean"].isna().sum()),
        "cas9_efficacy_missing_in_paired": int(cov_df[cov_df["ModelID"].isin(paired_24q4)]["Cas9Efficacy_Mean"].isna().sum()),
        "Exploratory_lineage_distribution": broad2d_df.loc[broad2d_df["Partition"] == "Exploratory_Broad2D", "Lineage_clean"].value_counts().to_dict(),
        "Holdout_lineage_distribution": broad2d_df.loc[broad2d_df["Partition"] == "Holdout_Broad2D", "Lineage_clean"].value_counts().to_dict(),
    }
    (RES / "missingness_and_qc_audit.json").write_text(json.dumps(qc_audit, indent=2), encoding="utf-8")
    print("\n=== COHORT LOCK MANIFEST SUMMARY ===")
    print(json.dumps(manifest["counts"], indent=2))


if __name__ == "__main__":
    main()
