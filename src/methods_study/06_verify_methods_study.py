"""Methods Study Step 6: Automated integrity verifier for reconciled counts, claims, timing, external benchmark, portability, and submission docs."""

from __future__ import annotations

import hashlib
import json
import os
import re
import subprocess
from pathlib import Path

import pandas as pd
from PIL import Image

ROOT = Path(__file__).resolve().parents[2]
DATA_DIR = Path(os.environ.get("OGC_DATA_DIR", str(ROOT / "data")))
RES = ROOT / "results" / "methods_study"
MAN = ROOT / "manifests"
FIG = ROOT / "figures"
SUB = ROOT / "submission"
ART_ENV = os.environ.get("OGC_ARTIFACT_DIR", "").strip()
ART = Path(ART_ENV) if ART_ENV else None

EXPECTED_FROZEN_SHA = "82c319a45385beae1731c508329256eb7af57500b5e177a9cae21babd781df3d"
EXPECTED_FREEZE_COMMIT = "451ac83894d0aa63f54d90b061bad422d5db258b"


def main() -> None:
    # 1. Required deliverables check (no dependence on original host artifact dir unless OGC_ARTIFACT_DIR set)
    PLOS = SUB / "plos_one"
    required = [
        RES / "model_count_reconciliation.json",
        RES / "dropped_17_duplicate_models_detail.csv",
        RES / "all2d_1045_vs_1086_sensitivity.csv",
        RES / "protocol_timing_audit.csv",
        RES / "c3_compatible_intervals_and_c2_measurement.json",
        RES / "alas1_heme6_cohort_comparison.csv",
        RES / "external_benchmark_workflow_comparison.csv",
        RES / "external_benchmark_screen_audit.csv",
        RES / "external_benchmark_downstream_impact.csv",
        RES / "external_benchmark_han2020_summary.json",
        RES / "headline_claims_master_v1.csv",
        MAN / "data_manifest_sha256.json",
        MAN / "data_manifest_sha256.csv",
        MAN / "environment_lock.json",
        MAN / "environment_pip_freeze.txt",
        MAN / "frozen_external_benchmark_protocol.json",
        MAN / "frozen_external_benchmark_protocol.sha256",
        FIG / "fig_methods_audit_and_external_benchmark.png",
        FIG / "fig_methods_audit_and_external_benchmark.pdf",
        ROOT / "reproduce_methods_study.py",
        ROOT / "scripts" / "fetch_public_inputs.py",
        ROOT / "src" / "methods_study" / "07_package_plos_one_submission.py",
        ROOT / "README.md",
        SUB / "MANUSCRIPT_REPRODUCIBILITY_CASE_STUDY.md",
        SUB / "COVER_LETTER.md",
        SUB / "DATA_AND_CODE_AVAILABILITY.md",
        SUB / "REVIEWER_REPRODUCTION_INSTRUCTIONS.md",
        PLOS / "Manuscript_PLOS_One.md",
        PLOS / "Cover_Letter_PLOS_One.md",
        PLOS / "Author_Approval_Checklist_and_Declarations.md",
        PLOS / "Fig1.tif",
        PLOS / "Fig1.png",
        PLOS / "Fig1.pdf",
        PLOS / "S1_Fig_C3_C2_GoNoGo_Audit.tif",
        PLOS / "S1_Fig_C3_C2_GoNoGo_Audit.png",
        PLOS / "S2_Fig_C4_Cohort_Effect_Sizes.tif",
        PLOS / "S2_Fig_C4_Cohort_Effect_Sizes.png",
        PLOS / "S1_Table_Headline_Claims_Master_v1_2.csv",
        PLOS / "S2_Table_External_Benchmark_Workflow_Comparison.csv",
        PLOS / "S3_Table_External_Benchmark_Screen_Audit.csv",
        PLOS / "S4_Table_External_Benchmark_Downstream_Impact.csv",
        PLOS / "S5_Table_Protocol_Timing_Audit.csv",
        PLOS / "S6_Table_All2D_1045_vs_1086_Sensitivity.csv",
        PLOS / "S7_Table_ALAS1_Heme6_Cohort_Comparison.csv",
        PLOS / "S1_File_Frozen_External_Benchmark_Protocol.json",
        PLOS / "S2_File_Data_Manifest_SHA256.csv",
        ROOT / "docs" / "12_scientific_manuscript_draft.md",
        ROOT / "docs" / "methods_reproducibility_manuscript_v1.md",
        ROOT / "docs" / "go_nogo_final_audit.md",
        ROOT / "docs" / "independent_review_c4_one_page_verdict.md",
        ROOT / "docs" / "independent_review_c4_full_audit.md",
    ]
    for p in required:
        assert p.exists() and p.stat().st_size > 20, f"Missing or empty deliverable: {p}"
    print(f"[OK] All {len(required)} required case-study & submission deliverables exist and are non-empty.")

    # 2. Model count conservation: 1,103 = 567 + 238 + 240 + 41 + 17; 1,045 + 41 = 1,086
    rec = json.loads((RES / "model_count_reconciliation.json").read_text(encoding="utf-8"))
    n_sum = (
        int(rec["Exploratory_Broad2D"])
        + int(rec["Holdout_Broad2D"])
        + int(rec["Confirm_Sanger_StrictDisjoint"])
        + int(rec["Confirm_MixedUnknown_2DS_Disjoint"])
        + int(rec["dropped_duplicate_donor_or_derivative_models"])
    )
    assert int(rec["total_paired_depmap24q4_models"]) == 1103
    assert n_sum == 1103, f"Model count conservation failed: {n_sum} != 1103"
    assert int(rec["All2D_AdherentSusp_Core_07_07b"]) == 1045
    assert int(rec["All2D_Full_Deduplicated_With_41_Mixed2DS"]) == 1086
    assert rec["arithmetic_identity_1045_plus_41_plus_17_eq_1103"] is True
    print("[OK] Exact DepMap 24Q4 model conservation verified (567+238+240+41+17 == 1,103; 1,045+41 == 1,086).")

    # 3. Master claims table: 19 rows (v1.2.0), 0 nulls/NAs
    claims = pd.read_csv(RES / "headline_claims_master_v1.csv")
    assert len(claims) == 19, f"Expected 19 headline claims, got {len(claims)}"
    assert (claims["Table_Version"].astype(str) == "v1.2.0").all(), "Expected Table_Version == v1.2.0 for all rows"
    for col in [
        "Claim_ID", "Cohort", "Input_Files_and_SHA256", "Supporting_Script",
        "Effect_Estimate", "CI95_Low", "CI95_High", "Reproduction_Status_From_Fresh_Checkout",
    ]:
        assert claims[col].notna().all(), f"Null entry in claims col {col}"
        assert not (claims[col].astype(str) == "NA").any(), f"NA entry in claims col {col}"
    assert not claims["Input_Files_and_SHA256"].astype(str).str.contains("sha256:NA", regex=False).any()
    print("[OK] headline_claims_master_v1.csv (v1.2.0) verified (19 rows, 0 nulls/NAs).")

    # 4. Pre-benchmark freeze SHA256 & git history check + protocol timing portability
    actual_sha = hashlib.sha256((MAN / "frozen_external_benchmark_protocol.json").read_bytes()).hexdigest()
    recorded_sha = (MAN / "frozen_external_benchmark_protocol.sha256").read_text(encoding="utf-8").splitlines()[0].split()[0].strip()
    assert actual_sha == recorded_sha == EXPECTED_FROZEN_SHA, f"Protocol SHA mismatch: {actual_sha} != {EXPECTED_FROZEN_SHA}"
    timing = pd.read_csv(RES / "protocol_timing_audit.csv")
    assert len(timing) == 5
    if (ROOT / ".git").exists():
        g = subprocess.run(["git", "log", "--format=%H"], cwd=str(ROOT), capture_output=True, text=True, check=True)
        commits = g.stdout.splitlines()
        assert EXPECTED_FREEZE_COMMIT in commits, f"Pre-benchmark freeze commit {EXPECTED_FREEZE_COMMIT} missing from git history"
        han_row = timing.loc[timing["Analysis_Protocol"] == "External_Benchmark_Han2020_Freeze"].iloc[0]
        assert bool(han_row["Git_PreDownload_Commit_Verified"]) is True
    print(f"[OK] Frozen external benchmark SHA-256 ({actual_sha[:12]}) & pre-download commit verified.")

    # 5. Reconciled external benchmark checks (0/15, 1/4 vs 4/4, out-of-scope NNMD, same-benchmark W2)
    eb = json.loads((RES / "external_benchmark_han2020_summary.json").read_text(encoding="utf-8"))
    wf = pd.read_csv(RES / "external_benchmark_workflow_comparison.csv").set_index("Workflow")
    sqc = wf.loc["Standard_Screen_QC"]
    w0 = wf.loc["W0_Original_PreAudit"]
    w1r = wf.loc["W1_Audit_v1_Unmodified_RawString"]
    w1m = wf.loc["W1_Audit_v1_Unmodified_MappedID"]
    w2 = wf.loc["W2_Refined_ScreenLevel"]

    assert sqc["Format_Classification_Scope"] == "OUT_OF_SCOPE_REAGENT_QC"
    assert pd.isna(sqc["Raw_21_Format_Accuracy"])
    assert int(w0["Derived_15_Cols_Rejected"]) == 0
    assert int(w1r["Derived_15_Cols_Rejected"]) == 0
    assert int(w1r["Exploratory_Donor_Overlaps_Caught_of_4"]) == 1
    assert int(w1r["Valid_3D_Screens_Falsely_Excluded_of_10"]) == 10
    assert int(w1m["Derived_15_Cols_Rejected"]) == 0
    assert int(w1m["Exploratory_Donor_Overlaps_Caught_of_4"]) == 4
    assert int(w1m["Valid_3D_Screens_Falsely_Excluded_of_10"]) == 10
    assert float(w2["Raw_21_Format_Accuracy"]) == 1.0
    assert int(w2["Derived_15_Cols_Rejected"]) == 15
    assert int(w2["Valid_3D_Screens_Falsely_Excluded_of_10"]) == 0
    assert w2["Eval_Status"] == "SAME_BENCHMARK_REFINEMENT_IN_SAMPLE"
    assert eb["SUBMISSION_VERDICT"] == "RECOMMEND_NARROWER_REPRODUCIBILITY_CASE_STUDY"
    assert eb["w1_manual_mapped_id_evaluation"]["w1_clears_prespecified_methods_manuscript_gate"] is False
    assert eb["w2_same_benchmark_refinement_metrics"]["same_benchmark_refinement_only"] is True
    assert eb["w2_same_benchmark_refinement_metrics"]["independent_out_of_sample_validation"] is False
    print("[OK] External benchmark metrics reconciled: Standard QC out-of-scope, W1 raw 1/4 & mapped 4/4 with 0/15 derived & 10/10 3D excluded, W2 same-benchmark 21/21 & 15/15.")

    # 6. Updated older C4 verdicts verification
    c4_docs = [
        ROOT / "docs" / "independent_review_c4_one_page_verdict.md",
        ROOT / "docs" / "independent_review_c4_full_audit.md",
    ]
    if ART is not None and (ART / "independent_c4_review_verdict.md").exists():
        c4_docs.append(ART / "independent_c4_review_verdict.md")
    for p in c4_docs:
        txt = p.read_text(encoding="utf-8")
        for token in ["155", "-0.1075", "-0.2140", "26Q3"]:
            assert token in txt, f"Updated C4 verdict {p} missing token '{token}'"
    print(f"[OK] Updated C4 verdicts verified ({len(c4_docs)} files).")

    # 7. Check manuscript, README, submission docs for required reconciliations, PLOS One framing, verified GitHub URLs, and zero banned slogans
    check_docs = [
        ROOT / "docs" / "12_scientific_manuscript_draft.md",
        ROOT / "docs" / "methods_reproducibility_manuscript_v1.md",
        SUB / "MANUSCRIPT_REPRODUCIBILITY_CASE_STUDY.md",
        SUB / "COVER_LETTER.md",
        SUB / "DATA_AND_CODE_AVAILABILITY.md",
        SUB / "REVIEWER_REPRODUCTION_INSTRUCTIONS.md",
        PLOS / "Manuscript_PLOS_One.md",
        PLOS / "Cover_Letter_PLOS_One.md",
        PLOS / "Author_Approval_Checklist_and_Declarations.md",
        ROOT / "docs" / "go_nogo_final_audit.md",
        ROOT / "README.md",
    ]
    for p in check_docs:
        low = p.read_text(encoding="utf-8").lower()
        for phrase in [
            "zero-leakage",
            "zero leakage",
            "synchronizes alas1",
            "culture synchronizes",
            "doubles alas1",
            "registered benchmark post-mortem",
            "<repo_url_or_path>",
        ]:
            assert phrase not in low, f"Found disallowed phrase '{phrase}' in {p}"
    ms_low = (SUB / "MANUSCRIPT_REPRODUCIBILITY_CASE_STUDY.md").read_text(encoding="utf-8").lower()
    for req_tok in ["0/15", "15/15", "1/4", "4/4", "outside", "same benchmark", "reproducibility case study with a prespecified benchmark", "plos one"]:
        assert req_tok in ms_low, f"Manuscript missing required token '{req_tok}'"
    cl_low = (SUB / "COVER_LETTER.md").read_text(encoding="utf-8").lower()
    for req_tok in ["reproducibility case study with a prespecified benchmark", "plos one"]:
        assert req_tok in cl_low, f"Cover letter missing required token '{req_tok}'"

    repo_url = "https://github.com/jonugos/crispr-screen-hygiene-case-study"
    rel_tag = "v1.2.0-plos-one-submission"
    for p in [
        ROOT / "README.md",
        SUB / "MANUSCRIPT_REPRODUCIBILITY_CASE_STUDY.md",
        SUB / "COVER_LETTER.md",
        SUB / "DATA_AND_CODE_AVAILABILITY.md",
        SUB / "REVIEWER_REPRODUCTION_INSTRUCTIONS.md",
        PLOS / "Manuscript_PLOS_One.md",
        PLOS / "Cover_Letter_PLOS_One.md",
    ]:
        txt = p.read_text(encoding="utf-8")
        assert repo_url in txt and rel_tag in txt, f"Missing verified GitHub URL or {rel_tag} in {p}"

    for tif_p in (
        PLOS / "Fig1.tif",
        PLOS / "S1_Fig_C3_C2_GoNoGo_Audit.tif",
        PLOS / "S2_Fig_C4_Cohort_Effect_Sizes.tif",
    ):
        with Image.open(tif_p) as im:
            assert im.format == "TIFF" and im.mode == "RGB", f"Unexpected TIFF format/mode in {tif_p}: {im.format}/{im.mode}"
            dpi = im.info.get("dpi", (0, 0))
            assert round(dpi[0]) == 300 and round(dpi[1]) == 300, f"Unexpected DPI in {tif_p}: {dpi}"
    print("[OK] PLOS One manuscript framing, verified GitHub URLs, and 300-DPI RGB TIFF figures verified.")

    # 8. Assert ZERO local host paths, secondary email, or file-URI links across tracked text/TOML & submission files
    local_pat = re.compile(
        r"([a-z]:" + r"\\" + r"users" + r"\\" + r"[a-z0-9._-]+|(?<![a-z0-9./:])/users/[a-z0-9._-]+|(?<![a-z0-9./:])/home/[a-z0-9._-]+|" + "file:" + r"///)",
        re.I,
    )
    secondary_email = "jonugos" + "@" + "hotmail.com"
    scan_paths: list[Path] = []
    if (ROOT / ".git").exists():
        ls = subprocess.run(["git", "ls-files"], cwd=str(ROOT), capture_output=True, text=True, check=True)
        scan_paths.extend(ROOT / line for line in ls.stdout.splitlines() if line.strip())
    scan_paths.extend(p for p in SUB.rglob("*.md"))
    scan_paths.extend([ROOT / "pyproject.toml", ROOT / "scripts" / "fetch_public_inputs.py", ROOT / "README.md"])
    seen = set()
    offenders = []
    email_offenders = []
    for p in scan_paths:
        rp = p.resolve()
        if rp in seen or not rp.exists() or rp.suffix.lower() in {".png", ".pdf", ".tif", ".tiff", ".parquet", ".zip", ".xlsx", ".csv"}:
            continue
        seen.add(rp)
        txt = rp.read_text(encoding="utf-8", errors="ignore")
        if local_pat.search(txt):
            offenders.append(str(p.relative_to(ROOT)))
        if secondary_email in txt.lower():
            email_offenders.append(str(p.relative_to(ROOT)))
    assert not offenders, f"Found local machine paths or file-URI links in repo files: {offenders}"
    assert not email_offenders, f"Found secondary personal email in repo files: {email_offenders}"
    print(f"[OK] Zero local machine paths, secondary email, or file-URI links across {len(seen)} scanned repository files.")


if __name__ == "__main__":
    main()
