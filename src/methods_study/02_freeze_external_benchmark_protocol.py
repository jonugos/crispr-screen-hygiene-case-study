"""Methods Study Step 2: Freeze external benchmark protocol (Han et al. PMC7368463) BEFORE data download."""

from __future__ import annotations

import hashlib
import json
import os
import time
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
DATA_DIR = Path(os.environ.get("OGC_DATA_DIR", str(ROOT / "data")))
RAW = DATA_DIR / "raw"
PART = DATA_DIR / "partitions"
MAN_DIR = ROOT / "manifests"
MAN_DIR.mkdir(parents=True, exist_ok=True)


def main() -> None:
    ext_han = DATA_DIR / "external" / "han_2020_pmc7368463"
    assert not ext_han.exists(), (
        f"Protocol violation: {ext_han} already exists before protocol freeze!"
    )

    # 1. Check zero prior usage of Han et al. PMC7368463 in original/audit code
    checked_dirs = [ROOT / "src" / "audit_c4", ROOT / "src" / "go_nogo_audit"]
    checked_files = sorted((ROOT / "src").glob("*.py"))
    for d in checked_dirs:
        if d.exists():
            checked_files.extend(sorted(d.glob("*.py")))
    hits = []
    for p in checked_files:
        txt = p.read_text(encoding="utf-8", errors="ignore")
        for pat in ["PMC7368463", "32238925", "s41586-020-2099-x", "Han et al"]:
            if pat in txt:
                hits.append(f"{p.name}:{pat}")
    assert len(hits) == 0, f"Han et al. already referenced in pipeline scripts: {hits}"

    # 2. Pre-benchmark overlap check purely from local Model.csv + cohort_lock_manifest.json
    model_df = pd.read_csv(RAW / "Model.csv", low_memory=False)
    man = json.loads((PART / "cohort_lock_manifest.json").read_text(encoding="utf-8"))

    # The 10 LUAD lines reported in Han et al. Nature 2020 Summary metadata (h1437..a549)
    han_short_to_depmap = {
        "h1437": "ACH-000589",
        "h1568": "ACH-000869",
        "h1650": "ACH-000035",
        "h1792": "ACH-000496",
        "h1975": "ACH-000587",
        "h2009": "ACH-000886",
        "h23": "ACH-000900",
        "h322": "ACH-000837",
        "h358": "ACH-000860",
        "a549": "ACH-000681",
    }
    han_mids = set(han_short_to_depmap.values())
    m_sub = model_df[model_df["ModelID"].isin(han_mids)][
        ["ModelID", "CellLineName", "StrippedCellLineName", "PatientID", "SangerModelID", "GrowthPattern", "DepmapModelType"]
    ]
    exp_pids = set(model_df.loc[model_df["ModelID"].isin(set(man["Exploratory_Broad2D_ModelIDs"])), "PatientID"].dropna().astype(str))
    hold_pids = set(model_df.loc[model_df["ModelID"].isin(set(man["Holdout_Broad2D_ModelIDs"])), "PatientID"].dropna().astype(str))
    sang_pids = set(model_df.loc[model_df["ModelID"].isin(set(man["Confirm_Sanger_SCORE_disjoint_ModelIDs"])), "PatientID"].dropna().astype(str))

    a549_pid = str(model_df.loc[model_df["ModelID"] == "ACH-000681", "PatientID"].iloc[0])
    a549_siblings = model_df[model_df["PatientID"] == a549_pid][["ModelID", "CellLineName", "GrowthPattern"]].to_dict("records")

    exp_model_ov = sorted(han_mids & set(man["Exploratory_Broad2D_ModelIDs"]))
    exp_donor_ov = sorted(m_sub.loc[m_sub["PatientID"].astype(str).isin(exp_pids), "ModelID"].tolist())
    hold_donor_ov = sorted(m_sub.loc[m_sub["PatientID"].astype(str).isin(hold_pids), "ModelID"].tolist())
    sang_donor_ov = sorted(m_sub.loc[m_sub["PatientID"].astype(str).isin(sang_pids), "ModelID"].tolist())

    # All 10/10 lines in Model.csv are annotated as GrowthPattern == 'Adherent'
    growth_patterns_in_model_csv = m_sub["GrowthPattern"].value_counts(dropna=False).to_dict()

    # Exact column schema of MOESM7 Sheet 2 (inspected pre-download from sheet header XML only)
    moesm7_reference_labels = {
        "derived_summary_or_contrast_columns": [
            "all_2d_avg", "all_3d_avg", "all_3d/2d_avg",
            "h1437_3dto2d", "h1568_3dto2d", "h1650_3dto2d", "h1792_3dto2d", "h1975_3dto2d",
            "h2009_3dto2d", "h23_3dto2d", "h322_3dto2d", "h358_3dto2d", "a549_3dto2d",
            "h23_2d_to_invivo", "h23_3d_to_invivo",
        ],
        "raw_2d_monolayer_screens": [
            "h1437_2d", "h1568_2d", "h1650_2d", "h1792_2d", "h1975_2d",
            "h2009_2d", "h23_2d", "h322_2d", "h358_2d", "a549_2d",
        ],
        "raw_3d_spheroid_screens": [
            "h1437_3d", "h1568_3d", "h1650_3d", "h1792_3d", "h1975_3d",
            "h2009_3d", "h23_3d", "h322_3d", "h358_3d", "a549_3d",
        ],
        "raw_invivo_xenograft_screens": ["h23_invivo"],
    }

    protocol = {
        "protocol_version": "v1.0.0",
        "frozen_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "external_study": {
            "citation": "Han et al., Nature 2020 (CRISPR screens in cancer spheroids identify 3D growth-specific vulnerabilities)",
            "pmcid": "PMC7368463",
            "pmid": "32238925",
            "doi": "10.1038/s41586-020-2099-x",
            "source_urls": {
                "MOESM4_50_core_essentials": "https://static-content.springer.com/esm/art%3A10.1038%2Fs41586-020-2099-x/MediaObjects/41586_2020_2099_MOESM4_ESM.xlsx",
                "MOESM5_H23_genomewide": "https://static-content.springer.com/esm/art%3A10.1038%2Fs41586-020-2099-x/MediaObjects/41586_2020_2099_MOESM5_ESM.xlsx",
                "MOESM7_10_LUAD_2D_3D_batch_retest": "https://static-content.springer.com/esm/art%3A10.1038%2Fs41586-020-2099-x/MediaObjects/41586_2020_2099_MOESM7_ESM.xlsx",
            },
            "prior_usage_in_pipeline_count": 0,
            "han_files_downloaded_before_freeze": False,
        },
        "pre_benchmark_overlap_with_worked_example": {
            "n_han_cell_lines": 10,
            "han_short_to_depmap_id": han_short_to_depmap,
            "growth_patterns_in_depmap_model_csv": growth_patterns_in_model_csv,
            "exploratory_direct_modelid_overlap": exp_model_ov,
            "exploratory_donor_patientid_overlap": exp_donor_ov,
            "holdout_donor_overlap": hold_donor_ov,
            "sanger_strict_donor_overlap": sang_donor_ov,
            "a549_patient_id": a549_pid,
            "a549_same_patient_entries_in_depmap": a549_siblings,
            "disqualified_as_donor_disjoint_depmap_biomarker_cohort": True,
            "eligible_as_external_screen_format_and_overlap_benchmark": True,
        },
        "reference_ground_truth": moesm7_reference_labels,
        "workflows_compared": {
            "Standard_Screen_QC": "Compute SSMD/NNMD using MOESM4 core essential controls (50 genes) vs remaining genes plus missingness check; tests whether standard QC detects format mixing or donor duplication.",
            "W0_Original_PreAudit": "Infer 3D only if Model.csv GrowthPattern not in {Adherent, Suspension}; check cross-study leakage by exact raw label string match only; perform zero within-study donor deduplication.",
            "W1_Audit_v1_Unmodified": "Apply src/pipeline_hygiene.py (verify_screen_growth_format and build_donor_derivative_components) WITHOUT modifying original v1 code; model-level IsNextGen/IsTraditional2D gates and exact-ID dictionary lookup.",
            "W2_Refined_ScreenLevel": "POST-BENCHMARK PROTOTYPE (src/methods_study/screen_hygiene_v2.py): separate screen culture format from model derivation metadata, reject derived contrast columns, normalize ATCC/NCI prefixes (H#### <-> NCIH####), and build PatientID/CellLine component graph.",
        },
        "prespecified_evaluation_metrics": [
            "raw_screen_format_classification_accuracy_across_21_raw_screens",
            "derived_summary_columns_rejected_out_of_15",
            "false_exclusion_rate_of_valid_3D_spheroid_screens",
            "within_study_repeated_donor_screens_detected_out_of_11",
            "exploratory_broad2d_donor_overlaps_detected_out_of_4",
            "all_depmap24q4_donor_overlaps_detected_out_of_10",
            "downstream_3d_selective_fdr05_hits_and_invivo_concordance",
        ],
        "prespecified_submission_decision_rule": {
            "criterion_methods_manuscript": "Recommend 'Methods Manuscript Supported by External Benchmark' IF AND ONLY IF W1_Audit_v1_Unmodified achieves >= 0.90 accuracy across 21 raw screens, <= 0.05 false exclusion of valid 2D/3D screens, and 1.00 cross-study donor-overlap detection (4/4 Exploratory overlaps, 10/10 DepMap overlaps).",
            "fallback_criterion": "Otherwise recommend 'Narrower Reproducibility Case Study' and report W1 failure modes plus W2 post-benchmark prototype separately.",
        },
    }

    p_json = MAN_DIR / "frozen_external_benchmark_protocol.json"
    p_sha = MAN_DIR / "frozen_external_benchmark_protocol.sha256"
    raw_bytes = (json.dumps(protocol, indent=2) + "\n").encode("utf-8")
    p_json.write_bytes(raw_bytes)
    digest = hashlib.sha256(raw_bytes).hexdigest()
    p_sha.write_text(f"{digest}  frozen_external_benchmark_protocol.json\n", encoding="utf-8")
    print(f"[OK] Froze external benchmark protocol BEFORE Han et al. download -> {p_json.name} (SHA-256: {digest[:16]}...)")
    print("[INFO] Pre-benchmark Exploratory donor overlaps:", exp_donor_ov, "| A549 siblings:", [s["CellLineName"] for s in a549_siblings])


if __name__ == "__main__":
    main()
