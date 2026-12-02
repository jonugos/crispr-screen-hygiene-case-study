# Corresponding-Author Approval Checklist & *PLOS One* Upload Manifest

**Repository & Target Release:** `https://github.com/jonugos/crispr-screen-hygiene-case-study` · Tag **`v2.0.0-plos-one-submission`** (`https://github.com/jonugos/crispr-screen-hygiene-case-study/releases/tag/v2.0.0-plos-one-submission`)  
**Target Journal & Article Type:** *PLOS One* — Research Article (Reproducibility case study with a prespecified benchmark, extended with `B2` `2x2` crossover and Git-frozen prospective `B3` validation)

---

## 1. `[AUTHOR CONFIRMATION REQUIRED]` Declarations Before Portal Submission

1. **Corresponding Author Metadata & Additional Co-Authors:** Insert exact institutional affiliation(s), postal address, and ORCID iD; confirm correspondence email `jonugos@gmail.com` and whether any co-authors should be added.
2. **Funding Statement:** Confirm `"The author(s) received no specific funding for this work."` or provide grant numbers/funder URLs.
3. **Competing Interests Statement:** Confirm `"The author(s) have declared that no competing interests exist."` or disclose conflicts.
4. **CRediT Author Contributions:** Confirm exact CRediT roles and sole-author vs multi-author responsibility.
5. **AI-Use Disclosure Sign-Off:** Confirm the AI disclosure covering Google Antigravity, Google DeepMind Gemini models, `7` simulated AI critiques, `B1`/`B2`/`B3` verification, and human clean-clone reproduction.
6. **Code License / Zenodo DOI:** Confirm open-source license (`MIT`) and optional Zenodo DOI linked to `v2.0.0-plos-one-submission`.

---

## 2. File-by-File *PLOS One* Editorial Manager Upload Inventory (`submission/plos_one/`)

| Editorial Manager Slot | File in `submission/plos_one/` | Source / Format Notes |
|---|---|---|
| **Manuscript** | `Manuscript_PLOS_One.md` | Identical to `submission/MANUSCRIPT_REPRODUCIBILITY_CASE_STUDY.md` |
| **Cover Letter** | `Cover_Letter_PLOS_One.md` | Identical to `submission/COVER_LETTER.md` |
| **Fig 1** | `Fig1.tif` (`Fig1.png`, `Fig1.pdf`) | `300 DPI`, RGB LZW TIFF (`B1`–`B3` routing tile matrix + Wilson-CI metrics) |
| **Fig 2** | `Fig2.tif` (`Fig2.png`, `Fig2.pdf`) | `300 DPI`, RGB LZW TIFF (Biological impact: `Han` `3D-2D`, `Neiswender` `W0` artifacts, `Zimmerman` `AP2`/`PTEN` inversion) |
| **Fig 3** | `Fig3.tif` (`Fig3.png`, `Fig3.pdf`) | `300 DPI`, RGB LZW TIFF (`1,103`-model DepMap `24Q4` + `155`-donor Sanger `3D` worked example) |
| **S1 Fig** | `S1_Fig_C3_C2_GoNoGo_Audit.tif` (`+ .png`) | `300 DPI`, RGB LZW TIFF (Cleaned `C3`/`C2` Go/No-Go audit) |
| **S2 Fig** | `S2_Fig_C4_Cohort_Effect_Sizes.tif` (`+ .png`) | `300 DPI`, RGB LZW TIFF (Reconciled `C4` cohorts including Sanger `3D` `N = 155`) |
| **S1 Table** | `S1_Table_Headline_Claims_Master_v2_0.csv` | `21`-row master claims ledger (`v2.0.0`, `HC-01`–`HC-21`) |
| **S2 Table** | `S2_Table_External_Benchmark_Workflow_Comparison.csv` | `B1` (`Han 2020`) workflow comparison |
| **S3 Table** | `S3_Table_External_Benchmark_Screen_Audit.csv` | `B1` `36`-column per-screen audit |
| **S4 Table** | `S4_Table_External_Benchmark_Downstream_Impact.csv` | `B1` `911`-gene downstream contrast recovery |
| **S5 Table** | `S5_Table_Protocol_Timing_Audit.csv` | `6`-row forensic protocol-timing audit |
| **S6 Table** | `S6_Table_All2D_1045_vs_1086_Sensitivity.csv` | `All2D` `1,045` vs `1,086` sensitivity |
| **S7 Table** | `S7_Table_ALAS1_Heme6_Cohort_Comparison.csv` | `ALAS1–Heme6` `2D` vs `3D` correlations |
| **S8 Table** | `S8_Table_Multicohort_Benchmark_Comparison.csv` | Unified `B1` + `B2` + `B3` benchmark comparison (`21` rows) |
| **S9 Table** | `S9_Table_Multicohort_Biological_Impact.csv` | Unified `B1` + `B2` + `B3` downstream biological impact |
| **S1 File** | `S1_File_Frozen_External_Benchmark_Protocol.json` | Git `451ac838` `B1` protocol freeze (`SHA-256: 82c319a4...`) |
| **S2 File** | `S2_File_Frozen_Prospective_Zimmerman2025_Protocol.json` | Git `2daf627b` `B3` prospective `W3` freeze (`SHA-256: f931ab13...`) |
| **S3 File** | `S3_File_Data_Manifest_SHA256.csv` | `50`-entry public data provenance manifest |
