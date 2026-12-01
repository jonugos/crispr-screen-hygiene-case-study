# Deliverable 5: Original Empirical Results Across Multi-Omics Datasets (Phase E)

## 1. Benchmark Calibration (`Exploratory_Broad2D`, N = 567)
Before interpreting novel candidates, the M0–M3 pipeline was calibrated against 7 established synthetic-lethal benchmarks and 50 negative olfactory-receptor (`OR*`) controls (`results/exploratory_broad2d_all_results.csv`):
- **Positive Controls Recovered:**
  - *CDS1*-low $\to$ *CDS2*: `M2_beta = -0.1544`, `M2_p = 1.96e-49`, `AIPW ATE = -0.464`, `E-value = 12.64`
  - *UGDH* $\to$ *UXS1*: `M2_beta = -0.1292`, `M2_p = 1.34e-11`, `E-value = 5.42`
  - *SLC34A2* $\to$ *XPR1*: `M2_beta = -0.0929`, `M2_p = 2.25e-7`, `E-value = 3.22`
  - *MTAP* homdel $\to$ *PRMT5*: `M2_beta = -0.1419`, `M2_p = 4.66e-7`, `E-value = 5.56`
  - *EMT Index* $\to$ *GPX4*: `M2_beta = -0.0910`, `M2_p = 9.13e-5`, `E-value = 2.79`
  - *FOCAD* homdel $\to$ *PELO*: `M2_beta = -0.2121`, `M2_p = 1.73e-4`, `E-value = 4.30`
  - *FGA Proxy* $\to$ *KIF18A*: `M2_p = 0.875` (confirming discrete WGD status, not continuous aneuploidy, drives *KIF18A* sensitivity).
- **Negative `OR*` Controls (N = 50):** Null median effect (`M2_beta = +0.0029`, median `M2_p = 0.6066`), though 7/50 (`14.0%`, including 3 non-olfactory `OR*` prefix genes `ORC4`, `ORC6`, `ORAI3`; `5/47 = 10.6%` among true ORs) reached nominal `p < 0.05`.

## 2. Exploratory Screen Yield (`N = 567` Models)
Across **251 curated + top-scan pairs** (derived after screening **76,925 Reactome intra-pathway metabolic pairs** across 267 sub-pathways in `H020`), **39 non-benchmark tests** reached `M2_q_BH_global < 0.05` with `M2_beta < 0`, while **212 pairs failed** and were logged to `results/negative_findings_and_rejected_hypotheses.csv`. Four primary empirical axes emerged for locked confirmatory testing (plus negative `C5`):

| Program | Predictor $\to$ Target | Exploratory `M2_beta` (`p`) | Holdout 2D (`N=238`) `beta` (`p`, `q`) | Sanger Strict Disjoint (`N=240`) `beta` (`p`, `q`) | Mixed/Unknown `2DS` (`N=41`, not 3D) `beta` (`p`, Huber `p`) | Validation 2D RE `ValOnly3` `beta` (`p`, $I^2$) |
|---|---|---:|---:|---:|---:|---:|
| **C2** | `Loss_6p21` $\to$ `TUBB4B` | `-0.0859` (`8.50e-8`) | `-0.0958` (`2.64e-3`, `5.57e-3`) | `-0.0795` (`5.32e-7`, `7.59e-6`) | `-0.0338` (`0.712`, `0.534`) | `-0.0815` (`2.46e-9`, `0.0%`) |
| **C2** | `Neg_TUBB_Expr` $\to$ `TUBB4B` | `-0.1532` (`3.05e-10`) | `-0.1344` (`3.28e-5`, `1.25e-4`) | `-0.1049` (`1.20e-6`, `7.59e-6`) | `-0.2117` (`0.0447`, `0.538`) | `-0.1167` (`1.33e-11`, `0.0%`) |
| **C1 (rev)** | `PRKACA_Expr` $\to$ `PRKAR1A` | `-0.0951` (`1.51e-7`) | `-0.0880` (`3.80e-4`, `9.03e-4`) | `-0.0692` (`2.79e-6`, `1.33e-5`) | `+0.0331` (`0.455`, `0.143`) | `-0.0550` (`2.93e-2`, `66.7%`) |
| **C1 (abandoned)** | `PKA_Flux_Composite` $\to$ `PRKAR1A` | `-0.1287` (`6.62e-12`) | `-0.0869` (`1.49e-4`, `4.05e-4`) | `-0.0642` (`4.61e-5`, `1.46e-4`) | `-0.0760` (`0.0598`, `0.0698`) | `-0.0719` (`2.85e-9`, `0.0%`) |
| **C4 (on hold)** | `HMGCS1_Expr` $\to$ `FDPS` | `-0.1055` (`1.16e-6`) | `-0.1488` (`1.48e-4`, `4.05e-4`) | `-0.1002` (`3.69e-5`, `1.40e-4`) | `-0.1223` (`0.276`, `0.00461`) | `-0.1139` (`1.07e-8`, `0.0%`) |
| **C3** | `ALAS1_Expr` $\to$ `UROD` | `-0.0798` (`5.93e-6`) | `-0.1077` (`5.78e-6`, `3.66e-5`) | `-0.0979` (`6.28e-3`, `0.0133`) | `-0.0901` (`0.356`, `0.371`) | `-0.1042` (`4.25e-8`, `0.0%`) |
| **C5 (rejected)** | `ALG1_Expr` $\to$ `MPDU1` | `-0.0352` (`2.06e-5`) | `-0.0305` (`6.52e-3`, `0.0103`) | `+0.0010` (`0.924`, `0.924`) | `-0.0073` (`0.716`, `0.554`) | `-0.0128` (`0.251`, `55.2%`) |

> **Correction & Authentic 3D Note:** DepMap 24Q4 contains **0 authentic 3D organoids** (the legacy 57-model cohort was 53 `Mixed` + 4 `Unknown` `2DS` cell lines, reducing to `N=41` strict disjoint 2DS lines). In **authentic Sanger 3D tumour-derived organoids (`N=155` unique donors)**, `C3` (`ALAS1 -> UROD | Heme6`) collapses (`beta_std = +0.0597, p = 0.527`), `C1` (`PRKACA -> PRKAR1A`) is null (`beta_std = -0.0505, p = 0.515`), `C4` (`HMGCS1 -> FDPS`, on hold) is non-significant (`beta_std = -0.1075, p = 0.189`), while known `Neg_TUBB_Expr -> TUBB4B` buffering replicates (`beta_std = -0.2198, p = 0.0118`; `HLA-A/B` deep deletions = 0 in the 155 paired subset). See [`docs/go_nogo_final_audit.md`](go_nogo_final_audit.md).

## 3. Patient Multi-Omics: TCGA PanCanAtlas, CPTAC Proteomics, & MSK Clinical Cohorts
- **TCGA PanCanAtlas (`N = 9,573` unique primary tumors, 33 cancer types):**
  - *C2 (`6p21.3`)*: `HLA-A` and `TUBB` CNA correlate at `r = 0.9258` (`p < 1e-300`); `Loss_6p21` (4.79% pan-cancer, concentrated in `KICH` `76.9%`, `ACC` `25.0%`, `SARC` `13.6%`, `OV` `11.2%`) reduces `TUBB` mRNA (`beta = +1.188, p < 1e-300`) and induces compensatory `TUBB4B` mRNA (`beta = -0.535, p = 8.15e-46`), peaking in Immune C4 Lymphocyte-Depleted (`7.1%`) and C6 TGF-$\beta$-Dominant (`6.2%`). `Loss_6p21` has no unstratified prognostic effect (`OS HR = 1.049, p = 0.587`).
  - *C1 (`PRKACA/PRKAR1A`)*: `PKA_Flux_Score` correlates positively with `PRKAR1A` mRNA (`beta = +0.1159, p = 4.06e-18`), but high-PKA tumors show zero negative selection against `PRKAR1A` deep loss (`1.96%` Q4 vs `1.29%` Q1, `p = 0.086`) or mutations (`0.543%` vs `0.543%`, `p = 1.0`) and null Cox interaction (`PKA x PRKAR1A_low` OS `HR = 0.978, p = 0.697`). Note Cox DSS and PFI models violate proportional hazards (`min_p = 0.00116` and `0.00050`).
- **CPTAC Mass-Spectrometry Proteomics (8 cohorts, `N = 989`):**
  - *C1 Protein*: Protein-level `GNAI2+PRKACA+ACSL4 -> PRKAR1A_Prot` correlates positively in 7/8 cohorts (`r = +0.215` to `+0.565, p <= 0.017`, `median = +0.424`; inverting in PAAD `r = -0.164, p = 0.0526`), but `PRKACA` mRNA-protein is non-significant in 4/8 cohorts (Brain `0.009`, PAAD `-0.134`, GBM `0.149`, COAD `0.151`).
  - *C2 Protein*: `TUBB_CNA -> TUBB_Prot` reaches `r = +0.21`–`+0.33` in `UCEC`, `GBM`, and `BRCA`, but is non-significant in `COAD` (`r = +0.153, p = 0.140`) and pediatric `Brain` (`r = +0.084, p = 0.249`), consistent with post-transcriptional tubulin autoregulation.
  - *C3/C4 Protein*: `FDPS` (`r = 0.42–0.82`) and `UROD` (`r = 0.25–0.55` except PAAD `-0.08`) show strong mRNA–protein fidelity.
- **MSK-IMPACT 50K (`N = 29,799` HLA-LOH evaluable of 47,806 FACETS-QC pass / 54,331 total) & MSK-CHORD (`N = 24,950` patients):**
  - Class I HLA-LOH occurs in **25.35%** of real-world tumors, strongly enriched in **metastases** (`28.60%` vs `23.74%` primary, `p = 1.73e-19`) and **WGD+ tumors** (`39.19%` vs `19.91%` diploid, `p = 4.47e-247`), and modestly worsens OS (`HR = 1.049, 95% CI 1.003–1.098, p = 0.038`). In MSK-CHORD, `PRKAR1A_altered` predicts *improved* OS (`HR = 0.737, p = 0.029`) and lower lung metastasis (`46.22%` vs `58.52%, p = 0.0087`).
