"""Methods Study Step 7: Package PLOS One Research Article submission assets, 300-DPI LZW RGB TIFF figures, and Supporting Information files."""

from __future__ import annotations

import os
import shutil
from pathlib import Path

from PIL import Image

ROOT = Path(__file__).resolve().parents[2]
RES = ROOT / "results" / "methods_study"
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

    # 2. Export 300-DPI LZW RGB TIFF figures + PNG/PDF copies for Fig1, S1_Fig, S2_Fig
    to_plos_rgb_tiff(FIG / "fig_methods_audit_and_external_benchmark.png", PLOS / "Fig1.tif")
    shutil.copy2(FIG / "fig_methods_audit_and_external_benchmark.png", PLOS / "Fig1.png")
    shutil.copy2(FIG / "fig_methods_audit_and_external_benchmark.pdf", PLOS / "Fig1.pdf")

    to_plos_rgb_tiff(FIG / "go_nogo_c3_c2_audit.png", PLOS / "S1_Fig_C3_C2_GoNoGo_Audit.tif")
    shutil.copy2(FIG / "go_nogo_c3_c2_audit.png", PLOS / "S1_Fig_C3_C2_GoNoGo_Audit.png")

    to_plos_rgb_tiff(FIG / "audit_c4_cohort_effect_sizes.png", PLOS / "S2_Fig_C4_Cohort_Effect_Sizes.tif")
    shutil.copy2(FIG / "audit_c4_cohort_effect_sizes.png", PLOS / "S2_Fig_C4_Cohort_Effect_Sizes.png")

    # 3. Copy Supporting Information tables and files (S1_Table - S7_Table, S1_File, S2_File)
    copies = [
        (RES / "headline_claims_master_v1.csv", PLOS / "S1_Table_Headline_Claims_Master_v1_2.csv"),
        (RES / "external_benchmark_workflow_comparison.csv", PLOS / "S2_Table_External_Benchmark_Workflow_Comparison.csv"),
        (RES / "external_benchmark_screen_audit.csv", PLOS / "S3_Table_External_Benchmark_Screen_Audit.csv"),
        (RES / "external_benchmark_downstream_impact.csv", PLOS / "S4_Table_External_Benchmark_Downstream_Impact.csv"),
        (RES / "protocol_timing_audit.csv", PLOS / "S5_Table_Protocol_Timing_Audit.csv"),
        (RES / "all2d_1045_vs_1086_sensitivity.csv", PLOS / "S6_Table_All2D_1045_vs_1086_Sensitivity.csv"),
        (RES / "alas1_heme6_cohort_comparison.csv", PLOS / "S7_Table_ALAS1_Heme6_Cohort_Comparison.csv"),
        (MAN / "frozen_external_benchmark_protocol.json", PLOS / "S1_File_Frozen_External_Benchmark_Protocol.json"),
        (MAN / "data_manifest_sha256.csv", PLOS / "S2_File_Data_Manifest_SHA256.csv"),
    ]
    for src, dst in copies:
        assert src.exists(), f"Missing Supporting Information source: {src}"
        shutil.copy2(src, dst)

    print(f"[OK] Packaged PLOS One manuscript, cover letter, 300-DPI RGB LZW TIFF figures, and S1-S7 Tables / S1-S2 Files -> {PLOS}")


if __name__ == "__main__":
    main()
