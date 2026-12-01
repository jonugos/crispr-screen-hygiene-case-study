"""Independent Computational Review — Step 3:
Freeze Prospective Analysis Protocol, Sample Eligibility, Minimum Meaningful Effects,
and Decision Criteria BEFORE Opening Any Unused Cohort Outcomes or CMP Expression.
"""

from __future__ import annotations

import hashlib
import json
import time
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
RAW = ROOT / "data" / "raw"
PART = ROOT / "data" / "partitions"
OUT = ROOT / "results" / "audit_c4"
OUT.mkdir(parents=True, exist_ok=True)


def main() -> None:
    man = json.loads((PART / "cohort_lock_manifest.json").read_text(encoding="utf-8"))
    model = pd.read_csv(RAW / "Model.csv", low_memory=False)
    sanger_hdr = pd.read_csv(RAW / "sanger_gene_effect.csv", usecols=[0])
    sanger_all_ids = set(sanger_hdr.iloc[:, 0].astype(str))

    used_models = (
        set(man["Exploratory_Broad2D_ModelIDs"])
        | set(man["Holdout_Broad2D_ModelIDs"])
        | set(man["Confirm_Sanger_SCORE_all_ModelIDs"])
        | set(man["Confirm_3D_Organoids_ModelIDs"])
    )
    used_patients = set(model.loc[model["ModelID"].isin(used_models), "PatientID"].dropna().astype(str))

    # 1. Unused Sanger Project SCORE CRISPR-Cas9 (KY) cohort (N=59 donor-disjoint)
    #    Uses completely external Wellcome Sanger Cell Model Passports RNA-seq (rnaseq_latest.csv.gz)
    #    & CNV (WES_pureCN_CNV_genes_latest / cnv_summary_20260804.zip) NOT in Broad DepMap 24Q4.
    cand_sanger = model[model["ModelID"].isin(sanger_all_ids - used_models)].copy()
    cand_sanger["PatientID_str"] = cand_sanger["PatientID"].fillna(cand_sanger["ModelID"]).astype(str)
    unused_sanger_df = cand_sanger[~cand_sanger["PatientID_str"].isin(used_patients)].sort_values("ModelID")

    # 2. Unused DEMETER2 Combined RNAi (shRNA) cohort (N=107 donor-disjoint from all 1,103 CRISPR models)
    expr_ids = set(pd.read_parquet(ROOT / "data" / "processed" / "depmap_expr_tpm_logp1.parquet", columns=[]).index.astype(str))
    d2_meta = pd.read_csv("https://ndownloader.figshare.com/files/11489717")
    d2_m = d2_meta.merge(model[["CCLEName", "ModelID", "PatientID", "OncotreeLineage"]], left_on="CCLE_ID", right_on="CCLEName", how="inner")
    d2_m["PatientID_str"] = d2_m["PatientID"].fillna(d2_m["ModelID"]).astype(str)
    unused_d2_df = d2_m[
        d2_m["ModelID"].isin(expr_ids)
        & (~d2_m["ModelID"].isin(used_models))
        & (~d2_m["PatientID_str"].isin(used_patients))
    ].drop_duplicates(subset=["PatientID_str"]).sort_values("ModelID")

    assert len(set(unused_sanger_df["ModelID"]) & used_models) == 0
    assert len(set(unused_sanger_df["PatientID_str"]) & used_patients) == 0
    assert len(set(unused_d2_df["ModelID"]) & used_models) == 0
    assert len(set(unused_d2_df["PatientID_str"]) & used_patients) == 0

    protocol = {
        "frozen_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "purpose": "Pre-frozen prospective replication & incremental MVA_Full20 test on genuinely unused donor-disjoint cohorts BEFORE opening outcome matrices.",
        "exposure_and_pathway_definitions": {
            "primary_exposure": "HMGCS1 RNA expression (z-scored to unit SD within cohort, and cross-checked with log2(TPM+1) Exploratory-SD scale)",
            "pathway_signature_excl_HMGCS1_FDPS": [
                "ACAT2", "HMGCR", "MVK", "PMVK", "MVD", "IDI1", "IDI2", "GGPS1",
                "FDFT1", "SQLE", "LSS", "CYP51A1", "MSMO1", "NSDHL", "HSD17B7", "EBP",
                "SC5D", "DHCR7", "DHCR24", "TM7SF2"
            ],
            "formula_marginal": "FDPS_dep ~ 1 + HMGCS1_z + Growth_z + FDPS_Expr_z [+ FDPS_CN_z] + Lineage_FE(min_n=5)",
            "formula_conditional": "FDPS_dep ~ 1 + HMGCS1_z + MVA20_z + Growth_z + FDPS_Expr_z [+ FDPS_CN_z] + Lineage_FE(min_n=5)",
            "standard_errors": "OLS with HC3 heteroskedasticity-consistent SEs and Student-t(df_resid) two-sided p-values & 95% CIs",
        },
        "cohorts": {
            "Primary_Unused_Sanger_CMP_CRISPR": {
                "dependency_source": "data/raw/sanger_gene_effect.csv (KY CRISPR-Cas9 Chronos, unused 59 models)",
                "expression_source": "https://cog.sanger.ac.uk/cmp/download/rnaseq_latest.csv.gz (Wellcome Sanger CMP independent RNA-seq; log2(TPM+1))",
                "cn_source": "https://cog.sanger.ac.uk/cmp/download/cnv_summary_20260804.zip",
                "n_eligible_models": int(len(unused_sanger_df)),
                "model_ids": unused_sanger_df["ModelID"].tolist(),
                "sanger_model_ids": unused_sanger_df["SangerModelID"].tolist(),
                "patient_ids": unused_sanger_df["PatientID_str"].tolist(),
            },
            "Secondary_Unused_DEMETER2_RNAi": {
                "dependency_source": "https://ndownloader.figshare.com/files/13515395 (D2_combined_gene_dep_scores.csv shRNA knockdown)",
                "expression_source": "DepMap 24Q4 OmicsExpressionProteinCodingGenesTPMLogp1.csv (models never used in DepMap CRISPR cohorts)",
                "n_eligible_models": int(len(unused_d2_df)),
                "model_ids": unused_d2_df["ModelID"].tolist(),
                "ccle_ids": unused_d2_df["CCLE_ID"].tolist(),
                "patient_ids": unused_d2_df["PatientID_str"].tolist(),
            },
        },
        "minimum_meaningful_effect_and_thresholds": {
            "marginal_replication_criterion": "beta_HMGCS1 <= -0.050 Chronos units per SD AND two-sided p < 0.05 in Primary Unused Sanger CMP CRISPR",
            "pathway_increment_criterion": "Conditional beta_(HMGCS1 | MVA20) <= -0.040 Chronos units per SD AND two-sided p < 0.05 in Unused Sanger CMP CRISPR, OR consistent direction (beta <= -0.04) across Sanger CMP + DEMETER2 with pooled OOS Delta_RMSE(M3-M2) 95% CI < 0",
        },
        "decision_rubric": {
            "ADVANCE_TO_INDEPENDENT_CONFIRMATION": "Requires BOTH (a) Primary Unused Sanger CMP marginal criterion met (beta <= -0.05, p < 0.05) AND (b) pathway-increment criterion met (conditional beta | MVA20 <= -0.04, p < 0.05 in Unused Sanger OR joint confirmation in DEMETER2 RNAi + pooled OOS Delta_RMSE < 0). Specifically advances to 3D organoid / isogenic causal confirmation because genuine 3D individual-model data remain missing.",
            "RETAIN_AS_EXPLORATORY": "Primary Unused Sanger CMP shows consistent negative slope (beta < 0) OR replicates marginally (p < 0.05) WITHOUT clearing the conditional increment over MVA20 (p >= 0.05 or |beta| < 0.04), OR RNA-seq/covariate coverage leaves ambiguity.",
            "CLOSE_THE_LEAD": "Primary Unused Sanger CMP marginal beta >= -0.02 or p >= 0.05 (null/opposite sign) AND secondary DEMETER2 RNAi fails to show negative association.",
        },
    }

    proto_path = OUT / "frozen_unused_cohort_protocol.json"
    proto_bytes = json.dumps(protocol, indent=2).encode("utf-8")
    proto_path.write_bytes(proto_bytes)
    proto_sha = hashlib.sha256(proto_bytes).hexdigest()
    (OUT / "frozen_unused_cohort_protocol.sha256").write_text(
        f"{proto_sha}  {proto_path.name}\nFrozen UTC: {protocol['frozen_utc']}\n", encoding="utf-8"
    )
    print(f"FROZEN PROTOCOL WRITTEN: {proto_path}")
    print(f"Timestamp (UTC): {protocol['frozen_utc']} | SHA-256: {proto_sha}")
    print(f"Eligible Unused Sanger CMP CRISPR models: {len(unused_sanger_df)}")
    print(f"Eligible Unused DEMETER2 RNAi models:     {len(unused_d2_df)}")


if __name__ == "__main__":
    main()
