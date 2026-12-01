# Corresponding-Author Approval Checklist & *PLOS One* Upload Manifest

**Repository & Target Release:** `https://github.com/jonugos/crispr-screen-hygiene-case-study` · Tag **`v1.2.0-plos-one-submission`** (`https://github.com/jonugos/crispr-screen-hygiene-case-study/releases/tag/v1.2.0-plos-one-submission`)  
**Target Journal & Article Type:** *PLOS One* — Research Article (Reproducibility case study with a prespecified benchmark)

---

## 1. `[AUTHOR CONFIRMATION REQUIRED]` Declarations Before Portal Submission

Please review and finalize every bracketed item below before uploading to *PLOS One* Editorial Manager:

1. **Corresponding Author Metadata & Additional Co-Authors:**
   - Current manuscript author block lists `João Rocha-Gomes` with email `jonugos@gmail.com`.
   - **Action needed:** Insert exact institutional affiliation string (Department, Institution, City, Postal Code, Country), full institutional postal address for correspondence, and verified ORCID iD; confirm whether any additional human co-authors should be added before submission.
2. **Funding Statement:**
   - **Action needed:** Confirm `"The author(s) received no specific funding for this work."` or supply exact grant/fellowship numbers and funder URLs.
3. **Competing Interests Statement:**
   - **Action needed:** Confirm `"The author(s) have declared that no competing interests exist."` or disclose relevant conflicts.
4. **CRediT Author Contributions:**
   - **Action needed:** Confirm CRediT roles and explicitly confirm sole-author vs multi-author responsibility for the manuscript.
5. **AI-Use Disclosure Sign-Off (*PLOS One* Ethical Publishing Practice):**
   - Section **Use of artificial intelligence tools, simulated adversarial review, and human verification** names Google Antigravity + Google DeepMind Gemini models + `7` simulated AI reviewer personas + Python/`uv` tooling, details all human author checks (`AchillesSummary.csv` `Figshare 25843450`, `PMC11035860` / `PMC12803112` prior art, `0/15` vs `15/15`, `1/4` vs `4/4`, stale `C4` 3D catch, NNMD scope, overclaimed registration wording removal), and states that the human author independently reproduced the **Han et al.** benchmark (`--fetch-scope benchmark-only`) from a fresh `v1.1.0` clone while `headline-all` (`HC-01`, `HC-11`) is documented in the automated log and `HC-02`–`HC-10` / `HC-12`–`HC-16` read committed upstream audit tables.
   - **Action needed:** Verify that this accurately reflects everything you personally reviewed and ran.
6. **Code License / Zenodo Snapshot:**
   - **Action needed:** *PLOS One* strongly encourages an archival DOI (e.g., Zenodo minting from the `v1.2.0-plos-one-submission` GitHub release) and an explicit open-source `LICENSE` file (e.g., MIT) alongside the verified GitHub URL.

---

## 2. File-by-File *PLOS One* Editorial Manager Upload Inventory (`submission/plos_one/`)

| Editorial Manager Slot | File in `submission/plos_one/` | Source / Format Notes |
|---|---|---|
| **Manuscript** | `Manuscript_PLOS_One.md` | Identical to `submission/MANUSCRIPT_REPRODUCIBILITY_CASE_STUDY.md`; convert `.md` $\to$ `.docx` or `.pdf` at upload if portal requires Word/LaTeX |
| **Cover Letter** | `Cover_Letter_PLOS_One.md` | Identical to `submission/COVER_LETTER.md` |
| **Figure 1** | `Fig1.tif` (`Fig1.png`, `Fig1.pdf` also staged) | `300 DPI`, RGB, LZW-compressed TIFF formatted per *PLOS One* figure guidelines |
| **S1 Fig** | `S1_Fig_C3_C2_GoNoGo_Audit.tif` (`+ .png`) | `300 DPI`, RGB LZW TIFF (`C3`/`C2` Go/No-Go audit) |
| **S2 Fig** | `S2_Fig_C4_Cohort_Effect_Sizes.tif` (`+ .png`) | `300 DPI`, RGB LZW TIFF (`C4` cohort effect sizes) |
| **S1 Table** | `S1_Table_Headline_Claims_Master_v1_2.csv` | `19`-row master claims ledger (`v1.2.0`) |
| **S2 Table** | `S2_Table_External_Benchmark_Workflow_Comparison.csv` | **Han et al.** `Standard_Screen_QC` / `W0` / `W1` raw & mapped / `W2` |
| **S3 Table** | `S3_Table_External_Benchmark_Screen_Audit.csv` | Per-column audit of all `36` `MOESM7` columns |
| **S4 Table** | `S4_Table_External_Benchmark_Downstream_Impact.csv` | `911`-gene `2D`-vs-`3D` contrast recovery & *in vivo* correlation |
| **S5 Table** | `S5_Table_Protocol_Timing_Audit.csv` | Forensic protocol timing audit (`5` protocols) |
| **S6 Table** | `S6_Table_All2D_1045_vs_1086_Sensitivity.csv` | `All2D` `N = 1,045` vs `N = 1,086` sensitivity regressions |
| **S7 Table** | `S7_Table_ALAS1_Heme6_Cohort_Comparison.csv` | Between-cohort `ALAS1–Heme6` correlations (`0` same-donor pairs) |
| **S1 File** | `S1_File_Frozen_External_Benchmark_Protocol.json` | Git commit `451ac838` protocol freeze (`SHA-256: 82c319a4...`) |
| **S2 File** | `S2_File_Data_Manifest_SHA256.csv` | `47`-entry public data provenance manifest |
