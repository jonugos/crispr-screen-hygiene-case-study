"""Step 9: End-to-End Verification of Partitions, Figures, Notebook, Licenses, and Manuscript Numbers."""

from __future__ import annotations

import json
import os
from pathlib import Path

import nbformat
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
ART_ENV = os.environ.get("OGC_ARTIFACT_DIR", "").strip()
ART = Path(ART_ENV) if ART_ENV else None


def main() -> None:
    # 1. Verify partition manifest & zero leakage
    manifest = json.loads((ROOT / "data" / "partitions" / "cohort_lock_manifest.json").read_text(encoding="utf-8"))
    for k, v in manifest["overlap_assertions"].items():
        assert v == 0, f"Leakage violation in {k}: {v}"
    print("[OK] Zero-leakage partition overlap assertions verified == 0")

    # 2. Verify all 13 docs (00 + 01..12)
    docs_expected = [
        "00_research_operating_log.md",
        "01_unresolved_questions_landscape.md",
        "02_candidate_hypotheses_catalogue_108.md",
        "03_leading_five_novelty_and_evidence.md",
        "04_computational_pipeline_documentation.md",
        "05_empirical_discovery_results.md",
        "06_independent_validation_and_adversarial_review.md",
        "07_mechanistic_models_and_structural_analysis.md",
        "08_clinical_and_translational_significance.md",
        "09_experimental_validation_roadmap.md",
        "10_negative_findings_and_rejected_hypotheses.md",
        "11_publication_strategy.md",
        "12_scientific_manuscript_draft.md",
    ]
    for fn in docs_expected:
        p = ROOT / "docs" / fn
        assert p.exists() and p.stat().st_size > 200, f"Missing or too small: {p}"
    print(f"[OK] All {len(docs_expected)} markdown deliverables + log verified")

    # 3. Verify 10 license files
    lic_files = sorted((ROOT / ".licenses").glob("*_LICENSE.txt"))
    assert len(lic_files) == 10, f"Expected 10 license files, got {len(lic_files)}"
    print(f"[OK] All {len(lic_files)} database license files verified")

    # 4. Verify 4 figures (PNG + PDF) and artifact PNG copies + artifacts
    figs = [
        "fig1_discovery_architecture_and_exploratory_screen",
        "fig2_multi_cohort_functional_replication",
        "fig3_human_tumors_multiomics_and_proteomics",
        "fig4_mechanistic_causal_model_and_adversarial_robustness",
    ]
    for stem in figs:
        for ext in [".png", ".pdf"]:
            fp = ROOT / "figures" / f"{stem}{ext}"
            assert fp.exists() and fp.stat().st_size > 10000, f"Missing figure: {fp}"
        if ART is not None and ART.exists():
            ap = ART / f"{stem}.png"
            assert ap.exists() and ap.stat().st_size > 10000, f"Missing artifact PNG: {ap}"
    if ART is not None and ART.exists():
        for afn in ["grand_challenge_master_report.md", "scientific_manuscript_draft.md", "structures/pdb_00005kjz.cif"]:
            ap = ART / afn
            assert ap.exists() and ap.stat().st_size > 200, f"Missing artifact file: {ap}"
    print("[OK] All 4 figures (PNG+PDF) verified" + (" (+ artifact copies)." if (ART is not None and ART.exists()) else "."))

    # 5. Verify executed Jupyter notebook
    nb = nbformat.read(ROOT / "notebooks" / "cancer_discovery_walkthrough.ipynb", as_version=4)
    code_cells = [c for c in nb.cells if c.cell_type == "code"]
    md_cells = [c for c in nb.cells if c.cell_type == "markdown"]
    assert len(code_cells) == 5 and len(md_cells) == 6
    for idx, c in enumerate(code_cells):
        outs = c.get("outputs", [])
        assert len(outs) > 0, f"Code cell {idx} has no executed outputs"
        for o in outs:
            assert o.get("output_type") != "error", f"Execution error in code cell {idx}: {o}"
    print(f"[OK] Executed Jupyter notebook verified ({len(code_cells)} code cells, {len(md_cells)} analytical markdown cells, 0 errors)")

    # 6. Cross-check manuscript & result numbers
    ms_text = (ROOT / "docs" / "12_scientific_manuscript_draft.md").read_text(encoding="utf-8")
    tcga = json.loads((ROOT / "results" / "tcga_pancan_summary.json").read_text(encoding="utf-8"))
    msk = json.loads((ROOT / "results" / "msk_clinical_validation_summary.json").read_text(encoding="utf-8"))
    meta_df = pd.read_csv(ROOT / "results" / "adversarial" / "cross_cohort_meta_analysis.csv")
    neg_df = pd.read_csv(ROOT / "results" / "negative_findings_and_rejected_hypotheses.csv")

    assert str(manifest["counts"]["Exploratory_Broad2D_models"]) in ms_text
    assert str(manifest["counts"]["Holdout_Broad2D_models"]) in ms_text
    assert str(manifest["counts"]["Confirm_Sanger_SCORE_donor_disjoint"]) in ms_text
    assert f"{tcga['C2_TCGA']['CNA_HLA_A_vs_TUBB_Pearson_r']:.4f}" in ms_text
    assert f"{msk['msk_impact_50k_2026']['overall_hla_loh_rate_pct']}%" in ms_text
    assert str(len(neg_df)) in ms_text
    c2_re = float(meta_df.loc[meta_df["Predictor_X"] == "Loss_6p21_3_NegCN", "ValOnly3_RE_p"].iloc[0])
    c4_re = float(meta_df.loc[meta_df["Predictor_X"] == "HMGCS1_Expr", "ValOnly3_RE_p"].iloc[0])
    c2_s = f"{c2_re:.2e}"
    c4_s = f"{c4_re:.2e}"
    assert (c2_s in ms_text or c2_s.replace("e-0", "e-") in ms_text)
    assert (c4_s in ms_text or c4_s.replace("e-0", "e-") in ms_text)
    print("[OK] Manuscript key statistics match underlying results/ JSON/CSV outputs exactly")


if __name__ == "__main__":
    main()
