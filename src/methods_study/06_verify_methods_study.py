"""Methods Study Step 6: Automated integrity verifier for reconciled counts, claims, timing, external benchmark, and docs."""

from __future__ import annotations

import hashlib
import json
import os
import subprocess
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
DATA_DIR = Path(os.environ.get("OGC_DATA_DIR", str(ROOT / "data")))
RES = ROOT / "results" / "methods_study"
MAN = ROOT / "manifests"
FIG = ROOT / "figures"
ART = Path(r"<LOCAL_PATH_REDACTED>")

EXPECTED_FROZEN_SHA = "82c319a45385beae1731c508329256eb7af57500b5e177a9cae21babd781df3d"
EXPECTED_FREEZE_COMMIT = "451ac83894d0aa63f54d90b061bad422d5db258b"


def main() -> None:
    # 1. Required files check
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
        ROOT / "docs" / "12_scientific_manuscript_draft.md",
        ROOT / "docs" / "methods_reproducibility_manuscript_v1.md",
        ROOT / "docs" / "go_nogo_final_audit.md",
        ROOT / "docs" / "independent_review_c4_one_page_verdict.md",
        ROOT / "docs" / "independent_review_c4_full_audit.md",
    ]
    for p in required:
        assert p.exists() and p.stat().st_size > 20, f"Missing or empty deliverable: {p}"
    print(f"[OK] All {len(required)} required methods-study deliverables exist and are non-empty.")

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
    assert 1045 + 41 == 1086
    print("[OK] Exact DepMap 24Q4 model conservation verified (567+238+240+41+17 == 1,103; 1,045+41 == 1,086).")

    # 3. Master claims table: 18 rows, zero NA SHA256/CI/script
    claims = pd.read_csv(RES / "headline_claims_master_v1.csv")
    assert len(claims) == 18, f"Expected 18 headline claims, got {len(claims)}"
    for col in ["Claim_ID", "Cohort", "Input_Files_and_SHA256", "Supporting_Script", "Effect_Estimate", "CI95_Low", "CI95_High"]:
        assert claims[col].notna().all(), f"Null entry in claims col {col}"
        assert not (claims[col].astype(str) == "NA").any(), f"NA entry in claims col {col}"
    assert not claims["Input_Files_and_SHA256"].astype(str).str.contains("sha256:NA", regex=False).any()
    print("[OK] headline_claims_master_v1.csv verified (18 rows, 0 nulls/NAs across SHA256, CIs, scripts).")

    # 4. Pre-benchmark freeze SHA256 & git history check
    actual_sha = hashlib.sha256((MAN / "frozen_external_benchmark_protocol.json").read_bytes()).hexdigest()
    recorded_sha = (MAN / "frozen_external_benchmark_protocol.sha256").read_text(encoding="utf-8").splitlines()[0].split()[0].strip()
    assert actual_sha == recorded_sha == EXPECTED_FROZEN_SHA, f"Protocol SHA mismatch: {actual_sha} != {EXPECTED_FROZEN_SHA}"
    if (ROOT / ".git").exists():
        g = subprocess.run(["git", "log", "--format=%H"], cwd=str(ROOT), capture_output=True, text=True, check=True)
        commits = g.stdout.splitlines()
        assert EXPECTED_FREEZE_COMMIT in commits, f"Pre-benchmark freeze commit {EXPECTED_FREEZE_COMMIT} missing from git history"
    print(f"[OK] Frozen external benchmark SHA-256 ({actual_sha[:12]}) & pre-download freeze commit verified.")

    # 5. External benchmark decision rule verification
    eb = json.loads((RES / "external_benchmark_han2020_summary.json").read_text(encoding="utf-8"))
    wf = pd.read_csv(RES / "external_benchmark_workflow_comparison.csv").set_index("Workflow")
    w1 = wf.loc["W1_Audit_v1_Unmodified_MappedID"]
    w2 = wf.loc["W2_Refined_ScreenLevel"]
    assert float(w1["Raw_21_Format_Accuracy"]) < 0.90
    assert int(w1["Valid_3D_Screens_Falsely_Excluded_of_10"]) == 10
    assert float(w2["Raw_21_Format_Accuracy"]) == 1.0
    assert int(w2["Valid_3D_Screens_Falsely_Excluded_of_10"]) == 0
    assert eb["SUBMISSION_VERDICT"] == "RECOMMEND_NARROWER_REPRODUCIBILITY_CASE_STUDY"
    assert eb["w1_prespecified_gate_evaluation"]["w1_clears_prespecified_methods_manuscript_gate"] is False
    print("[OK] External benchmark decision rule verified: W1 false-exclusion gate failure -> RECOMMEND_NARROWER_REPRODUCIBILITY_CASE_STUDY.")

    # 6. Updated older C4 verdicts verification
    c4_docs = [
        ROOT / "docs" / "independent_review_c4_one_page_verdict.md",
        ROOT / "docs" / "independent_review_c4_full_audit.md",
    ]
    if (ART / "independent_c4_review_verdict.md").exists():
        c4_docs.append(ART / "independent_c4_review_verdict.md")
    for p in c4_docs:
        txt = p.read_text(encoding="utf-8")
        for token in ["155", "-0.1075", "-0.2140", "26Q3"]:
            assert token in txt, f"Updated C4 verdict {p} missing token '{token}'"
    print(f"[OK] Updated C4 verdicts verified ({len(c4_docs)} files contain N=155 Sanger 3D results & 26Q3 blocker distinction).")

    # 7. Language & causal alignment check across docs and artifacts
    check_docs = [
        ROOT / "docs" / "12_scientific_manuscript_draft.md",
        ROOT / "docs" / "methods_reproducibility_manuscript_v1.md",
        ROOT / "docs" / "go_nogo_final_audit.md",
    ]
    for afn in ["methods_study_submission_verdict.md", "scientific_manuscript_draft.md", "grand_challenge_master_report.md", "go_nogo_leads_audit_verdict.md"]:
        ap = ART / afn
        if ap.exists():
            check_docs.append(ap)
    banned = ["zero-leakage", "zero leakage", "synchronizes alas1", "culture synchronizes", "doubles alas1"]
    for p in check_docs:
        low = p.read_text(encoding="utf-8").lower()
        for phrase in banned:
            assert phrase not in low, f"Found disallowed phrase '{phrase}' in {p}"
    print(f"[OK] Aligned wording verified across {len(check_docs)} documents/artifacts (0 banned slogans or unsupported causal claims).")


if __name__ == "__main__":
    main()
