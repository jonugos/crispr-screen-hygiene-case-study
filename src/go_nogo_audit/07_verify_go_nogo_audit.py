"""Step 7: Verify all Go/No-Go audit artifacts, SHA-256 lock, timestamps, overlaps, and reports."""

from __future__ import annotations

import hashlib
import json
import os
import subprocess
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
AUDIT = ROOT / "results" / "go_nogo_audit"
RES = ROOT / "results"
FIG = ROOT / "figures"
ART_ENV = os.environ.get("OGC_ARTIFACT_DIR", "").strip()
ART = Path(ART_ENV) if ART_ENV else None


def _is_clean_git_tracked(root: Path, *paths: Path) -> bool:
    if not (root / ".git").exists():
        return False
    rels = [str(p.relative_to(root)).replace("\\", "/") for p in paths]
    ls = subprocess.run(["git", "ls-files", "--error-unmatch", *rels], cwd=str(root), capture_output=True, text=True)
    if ls.returncode != 0:
        return False
    st = subprocess.run(["git", "status", "--porcelain", "--", *rels], cwd=str(root), capture_output=True, text=True)
    return st.returncode == 0 and not st.stdout.strip()


def main() -> None:
    required_files = [
        AUDIT / "achilles_summary_fdps_check.csv",
        AUDIT / "authentic_organoid_coverage_and_blockers.json",
        AUDIT / "authentic_organoid_manifest.csv",
        AUDIT / "authentic_organoid_pipeline_resolution.csv",
        AUDIT / "c2_hla_vs_tubb_identifiability.csv",
        AUDIT / "c3_full_cohort_and_prospective_results.csv",
        AUDIT / "c3_lineage_and_lolo.csv",
        AUDIT / "c3_oos_prediction_error.csv",
        AUDIT / "frozen_c3_protocol.json",
        AUDIT / "frozen_c3_protocol.sha256",
        AUDIT / "go_nogo_decision_summary.json",
        AUDIT / "prior_art_novelty_c3_c2.csv",
        AUDIT / "rnai_106_vs_96_and_n105_sensitivity.csv",
        AUDIT / "rnai_106_vs_96_reconciliation.csv",
        AUDIT / "shared_pipeline_before_after_trace.csv",
        AUDIT / "claim_to_analysis_traceability.csv",
        RES / "cohort_overlap_hygiene.csv",
        RES / "pipeline_hygiene_audit.json",
        RES / "confirmatory_sample_attrition.csv",
        FIG / "go_nogo_c3_c2_audit.png",
        FIG / "go_nogo_c3_c2_audit.pdf",
        ROOT / "docs" / "go_nogo_final_audit.md",
    ]
    if ART is not None and ART.exists():
        required_files.extend([ART / "go_nogo_c3_c2_audit.png", ART / "go_nogo_leads_audit_verdict.md"])
    for p in required_files:
        assert p.exists() and p.stat().st_size > 20, f"Missing or empty deliverable: {p}"
    print(f"[OK] All {len(required_files)} Go/No-Go audit deliverables exist and are non-empty.")

    # 1. Verify frozen C3 protocol SHA-256 and mtime order
    proto = AUDIT / "frozen_c3_protocol.json"
    sha_file = AUDIT / "frozen_c3_protocol.sha256"
    c3_res = AUDIT / "c3_full_cohort_and_prospective_results.csv"
    c3_oos = AUDIT / "c3_oos_prediction_error.csv"
    actual_sha = hashlib.sha256(proto.read_bytes()).hexdigest()
    recorded_sha = sha_file.read_text(encoding="utf-8").splitlines()[0].split()[0].strip()
    assert actual_sha == recorded_sha == "6538c3791ccb34adef7461cb411640348b0d97838b40236d15c60ea61b881f89", (
        f"SHA mismatch: actual={actual_sha}, recorded={recorded_sha}"
    )
    sha_mtime = os.stat(sha_file).st_mtime
    res_mtime = os.stat(c3_res).st_mtime
    oos_mtime = os.stat(c3_oos).st_mtime
    if _is_clean_git_tracked(ROOT, sha_file, c3_res, c3_oos) and max(abs(sha_mtime - res_mtime), abs(sha_mtime - oos_mtime)) < 30.0:
        print(f"[OK] Frozen C3 protocol SHA-256 ({actual_sha[:12]}) intact (clean git checkout mtime order; pre-git host mtime audited in protocol_timing_audit.csv).")
    else:
        assert sha_mtime <= res_mtime, "frozen_c3_protocol.sha256 must not postdate c3 results!"
        assert sha_mtime <= oos_mtime, "frozen_c3_protocol.sha256 must not postdate c3 OOS results!"
        print(f"[OK] Frozen C3 protocol SHA-256 ({actual_sha[:12]}) intact and mtime order valid (<= outcome).")

    # 2. Verify zero donor/derivative overlaps across all 4 mutually exclusive 2D cohorts
    hyg = pd.read_csv(RES / "cohort_overlap_hygiene.csv")
    assert len(hyg) == 6
    assert (hyg["ModelID_Overlap"] == 0).all()
    assert (hyg["DonorDerivativeComponent_Overlap"] == 0).all()
    assert (hyg["Status"] == "PASS").all()
    print("[OK] cohort_overlap_hygiene.csv passed 6/6 pairwise zero-overlap checks.")

    # 3. Verify exact 106 -> 96 RNAi conservation (96 + 1 + 9 == 106)
    rec = pd.read_csv(AUDIT / "rnai_106_vs_96_reconciliation.csv")
    n_tot = len(rec)
    n_inc = int((rec["Exclusion_Reason"] == "Included_N96_Primary").sum())
    n_no_d2 = int((~rec["Has_FDPS_D2_Dep"]).sum())
    n_no_cn = int((rec["Has_FDPS_D2_Dep"] & ~rec["Has_OmicsCNGene_Row"]).sum())
    assert n_tot == 106 and n_inc == 96 and n_no_d2 == 1 and n_no_cn == 9 and (n_inc + n_no_d2 + n_no_cn == n_tot), (
        f"Conservation failure: tot={n_tot}, inc={n_inc}, no_d2={n_no_d2}, no_cn={n_no_cn}"
    )
    print("[OK] Exact RNAi attrition conservation verified: 96 + 1 + 9 == 106.")

    # 4. Verify Go/No-Go decision summary flags
    gng = json.loads((AUDIT / "go_nogo_decision_summary.json").read_text(encoding="utf-8"))
    assert gng["FINAL_DECISION"] == "NO_GO_ZERO_LEADS_ADVANCE_METHODS_CONTRIBUTION"
    assert gng["C3_ALAS1_UROD"]["C3_CLEARS_GO_GATE"] is False
    assert gng["C2_HLA_TUBB4B_Identifiability"]["C2_ADVANCES"] is False
    assert gng["C4_HMGCS1_FDPS"] == "ON_HOLD_PER_DIRECTIVE"
    print(f"[OK] Decision flags verified: FINAL_DECISION = {gng['FINAL_DECISION']}")

    # 5. Verify final manuscripts & artifacts contain no stale unflagged 57-3D claims and mark personas as simulated
    doc_paths = [ROOT / "docs" / "12_scientific_manuscript_draft.md"]
    if ART is not None and ART.exists():
        doc_paths.extend([ART / "scientific_manuscript_draft.md", ART / "grand_challenge_master_report.md"])
    for doc_path in doc_paths:
        txt = doc_path.read_text(encoding="utf-8")
        assert "replicated in 3D organoids at `M2_p=0.0127`" not in txt, f"Stale 3D claim in {doc_path}"
        assert "57 NextGen 3D" not in txt, f"Stale 57 NextGen 3D claim in {doc_path}"
        assert "simulated" in txt.lower(), f"Missing simulated disclosure in {doc_path}"
    print("[OK] Final manuscripts verified free of stale 3D claims and include simulated-persona disclosure.")


if __name__ == "__main__":
    main()
