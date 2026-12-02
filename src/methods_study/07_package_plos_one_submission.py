"""Methods Study Step 7: Package PLOS One Research Article submission assets, 300-DPI LZW RGB TIFF figures, and Supporting Information files (v2.0.0)."""

from __future__ import annotations

import os
import shutil
from pathlib import Path

from PIL import Image

ROOT = Path(__file__).resolve().parents[2]
RES = ROOT / "results"
OUT = RES / "methods_study"
MAN = ROOT / "manifests"
FIG = ROOT / "figures"
SUB = ROOT / "submission"
PLOS = SUB / "plos_one"
DOCS = ROOT / "docs"
ART_ENV = os.environ.get("OGC_ARTIFACT_DIR", "").strip()
ART = Path(ART_ENV) if ART_ENV else None


def to_plos_rgb_tiff(src_png: Path, dst_tif: Path) -> None:
    """Convert a 300-DPI PNG to PLOS One-compliant RGB TIFF with LZW compression and 300x300 DPI metadata."""
    with Image.open(src_png) as img:
        rgb = img.convert("RGB")
        rgb.save(dst_tif, format="TIFF", compression="tiff_lzw", dpi=(300, 300))


def main() -> None:
    PLOS.mkdir(parents=True, exist_ok=True)

    # Remove stale v1.2 files whose names changed in v2.0.0
    for stale in (
        PLOS / "S1_Table_Headline_Claims_Master_v1_2.csv",
        PLOS / "S2_File_Data_Manifest_SHA256.csv",
    ):
        if stale.exists():
            stale.unlink()

    # 1. Sync authoritative manuscript and cover letter across canonical submission, docs, and PLOS One package
    ms_src = SUB / "MANUSCRIPT_REPRODUCIBILITY_CASE_STUDY.md"
    cl_src = SUB / "COVER_LETTER.md"
    assert ms_src.exists(), f"Missing manuscript source: {ms_src}"
    assert cl_src.exists(), f"Missing cover letter source: {cl_src}"

    ms_bytes = ms_src.read_bytes()
    cl_bytes = cl_src.read_bytes()

    for dst in (
        PLOS / "Manuscript_PLOS_One.md",
        DOCS / "methods_reproducibility_manuscript_v1.md",
        DOCS / "12_scientific_manuscript_draft.md",
    ):
        dst.write_bytes(ms_bytes)

    (PLOS / "Cover_Letter_PLOS_One.md").write_bytes(cl_bytes)

    if ART is not None and ART.exists():
        (ART / "scientific_manuscript_draft.md").write_bytes(ms_bytes)

    # 2. Export 300-DPI LZW RGB TIFF figures + PNG/PDF copies for Fig1-Fig3, S1_Fig, S2_Fig
    fig_stems = [
        ("Fig1_multicohort_screen_hygiene_benchmark", "Fig1", True),
        ("Fig2_multicohort_biological_consequences", "Fig2", True),
        ("Fig3_worked_example_audit_and_conservation", "Fig3", True),
        ("go_nogo_c3_c2_audit", "S1_Fig_C3_C2_GoNoGo_Audit", False),
        ("audit_c4_cohort_effect_sizes", "S2_Fig_C4_Cohort_Effect_Sizes", False),
    ]
    for src_stem, dst_stem, has_pdf in fig_stems:
        src_png = FIG / f"{src_stem}.png"
        assert src_png.exists(), f"Missing figure PNG: {src_png}"
        to_plos_rgb_tiff(src_png, PLOS / f"{dst_stem}.tif")
        shutil.copy2(src_png, PLOS / f"{dst_stem}.png")
        if has_pdf:
            shutil.copy2(FIG / f"{src_stem}.pdf", PLOS / f"{dst_stem}.pdf")

    # 3. Copy Supporting Information tables and files (S1-S9 Tables, S1-S3 Files)
    copies = [
        (OUT / "headline_claims_master_v1.csv", PLOS / "S1_Table_Headline_Claims_Master_v2_0.csv"),
        (OUT / "external_benchmark_workflow_comparison.csv", PLOS / "S2_Table_External_Benchmark_Workflow_Comparison.csv"),
        (OUT / "external_benchmark_screen_audit.csv", PLOS / "S3_Table_External_Benchmark_Screen_Audit.csv"),
        (OUT / "external_benchmark_downstream_impact.csv", PLOS / "S4_Table_External_Benchmark_Downstream_Impact.csv"),
        (OUT / "protocol_timing_audit.csv", PLOS / "S5_Table_Protocol_Timing_Audit.csv"),
        (OUT / "all2d_1045_vs_1086_sensitivity.csv", PLOS / "S6_Table_All2D_1045_vs_1086_Sensitivity.csv"),
        (OUT / "alas1_heme6_cohort_comparison.csv", PLOS / "S7_Table_ALAS1_Heme6_Cohort_Comparison.csv"),
        (OUT / "multicohort_benchmark_comparison.csv", PLOS / "S8_Table_Multicohort_Benchmark_Comparison.csv"),
        (OUT / "multicohort_biological_impact.csv", PLOS / "S9_Table_Multicohort_Biological_Impact.csv"),
        (MAN / "frozen_external_benchmark_protocol.json", PLOS / "S1_File_Frozen_External_Benchmark_Protocol.json"),
        (MAN / "frozen_prospective_zimmerman2025_protocol.json", PLOS / "S2_File_Frozen_Prospective_Zimmerman2025_Protocol.json"),
        (MAN / "data_manifest_sha256.csv", PLOS / "S3_File_Data_Manifest_SHA256.csv"),
    ]
    for src, dst in copies:
        assert src.exists(), f"Missing Supporting Information source: {src}"
        shutil.copy2(src, dst)

    print(f"[OK] Packaged PLOS One manuscript, cover letter, 300-DPI RGB LZW TIFF Fig1-Fig3/S1-S2, and S1-S9 Tables / S1-S3 Files -> {PLOS}")


if __name__ == "__main__":
    main()
