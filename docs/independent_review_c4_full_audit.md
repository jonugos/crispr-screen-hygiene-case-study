# Independent Computational Review: Full Forensic Audit of `HMGCS1` Expression Predicting `FDPS` Knockout Sensitivity (`C4`)

**Verdict under Frozen Rubric:** **`RETAIN AS EXPLORATORY`** (`results/audit_c4/prospective_verdict_summary.json`).  
**Scope:** Independent audit and reproduction of the `C4` (`HMGCS1_Expr -> FDPS`) claim across the repository (`oncology-grand-challenge`), manuscripts (`docs/05`–`12`, `submission/`), scripts (`src/00`–`09`), executed notebook (`notebooks/cancer_discovery_walkthrough.ipynb`), raw source CSVs (`data/raw/`), and two newly locked prospective unused cohorts (`Unused_Sanger_CMP_CRISPR`, `N=59`; `Unused_DEMETER2_RNAi`, `N=96`).

---

## 1. Repository, Environment, Provenance, & Checksum Verification

- **Git Commit State:** On branch `master` with **zero commits** (`No commits yet`; all files untracked). Therefore, no commit hash existed to timestamp or freeze splits, formulas, or hypotheses prior to execution.
- **Software Environment:** Python `3.13.14` on `Windows-AMD64`; `numpy 2.4.2`/`2.5.5` (installed: checked via `importlib.metadata` in [`software_and_git_provenance.json`](../results/audit_c4/software_and_git_provenance.json)), `pandas`, `scipy`, `pyarrow`, `matplotlib`, `nbformat`, `requests`. Because Windows Application Control (`WinError 4551`) blocks `statsmodels` and `scikit-learn` C-extension `.pyd` files in this environment, the repository's OLS HC3 (`stats.t.sf` Student-$t$), Huber IRLS, and DerSimonian–Laird meta-analysis implementations in `src/stats_utils.py` use pure `numpy` + `scipy`.
- **Raw Data Releases & SHA-256 Verification:** All 14 `C4`-relevant files in `data/raw/` (DepMap `24Q4` Figshare `27993248`; Sanger Project SCORE Chronos Figshare `14461980`; NextGen 3D Models Figshare `29472362`) matched `results/data_provenance_sha256.json` bit-for-bit (`all_c4_checksums_verified = True`). Full table in [`software_and_git_provenance.json`](../results/audit_c4/software_and_git_provenance.json).

---

## 2. Direct Rebuild of `C4` (`HMGCS1_Expr -> FDPS`), Exclusions, & Discrepancies

Rebuilding directly from raw matrices (`CRISPRGeneEffect.csv` `1,150` rows; `sanger_gene_effect.csv` `318` rows; `OmicsExpressionProteinCodingGenesTPMLogp1.csv` `1,673` rows; `OmicsCNGene.csv` `1,929` rows -> `1,103` paired models in DepMap 24Q4, `0` excluded after partition assignment for missing `HMGCS1`/`FDPS`/`CN`/`Expr`/`GrowthRate`):

$$\text{FDPS\_Chronos}_i = \beta_0 + \beta_{\text{HMGCS1}} \cdot z(\text{HMGCS1}_i) + \beta_{\text{GR}}\text{GrowthRate}_i + \beta_{\text{CE}}\text{Cas9Efficacy}_i + \beta_{\text{CN}}\text{FDPS\_CN}_i + \beta_{\text{Expr}}\text{FDPS\_Expr}_i + \sum_k \gamma_k \mathbb{I}(\text{Lineage}_{ik}) + \varepsilon_i$$

| Cohort | Raw Pool $\to$ Partition | Missing Excl. | Imputed `GR` / `Cas9Eff` | $N$ Analyzed | Signed $\beta$ per Cohort SD (`95% Student-t CI`) | $p$ (OLS HC3) | Signed $\beta$ per Locked Exp-SD (`95% t-CI`) | Original Saved $\beta$ (`|\Delta|`) |
|---|---|---:|---:|---:|---|---:|---|---|
| **Exploratory Broad 2D** (`Avana/Humagne`) | `1,150 -> 567` | 0 | `0 / 0` | **567** | **`-0.1055`** (`[-0.1476, -0.0633]`) | `1.16e-6` | `-0.1055` (`[-0.1476, -0.0633]`) | `-0.1055` (`4.1e-9`) |
| **Holdout Broad 2D** (`Avana/Humagne`) | `1,150 -> 238` | 0 | `0 / 0` | **238** | **`-0.1488`** (`[-0.2247, -0.0729]`) | `1.48e-4` | `-0.1506` (`[-0.2275, -0.0737]`) | `-0.1488` (`6.2e-9`) |
| **Confirm Sanger All** (`KY` Chronos) | `318 -> 252` | 0 (66 no Broad RNA/CN) | `0 / 16` | **252** | **`-0.0924`** (`[-0.1373, -0.0476]`) | `6.74e-5` | `-0.1005` (`[-0.1493, -0.0517]`) | `-0.0924` (`1.1e-8`) |
| **Confirm Sanger Disjoint** (`KY` Chronos) | `318 -> 244` | 0 (8 donor-overlap) | `0 / 15` | **244** | **`-0.0975`** (`[-0.1446, -0.0504]`) | `6.21e-5` | `-0.1059` (`[-0.1570, -0.0548]`) | `-0.0975` (`9.4e-9`) |
| **Misclassified "3D Organoids"** (`57` 2D lines) | `1,150 -> 57` | 0 | `0 / 0` | **57** | **`-0.1755`** (`[-0.3117, -0.0394]`) | `0.0127` | `-0.2026` (`[-0.3598, -0.0454]`) | `-0.1755` (`2.0e-9`) |
| **Deduplicated Mixed-2D (`Excl. 11 Sanger`)** | `57 -> 46` | 11 Sanger dups | `0 / 0` | **46** | **`-0.1130`** (`[-0.2790, +0.0530]`) | **`0.1760`** | `-0.1344` (`[-0.3319, +0.0631]`) | *Not previously reported* |

### Material Discrepancies Identified
1. **Fatal `"3D Organoids"` Misclassification & Sanger Double-Counting:** Removing the 11 Sanger-overlapping lines from the 57 `"3D"` models drops the signal from `beta = -0.1755 (p = 0.0127)` to **non-significant `beta = -0.1130 (p = 0.1760, 95% CI [-0.2790, +0.0530])`**. The prior `ValOnly3_RE p = 6.39e-9` meta-analysis double-counted those 11 models.
2. **Scale Re-Standardization (`cohort SD` vs `locked Exploratory SD`):** `src/03` claimed zero-tuning locked parameters, yet line 82 re-standardized `HMGCS1` to each cohort's own SD (`beta = -0.0975` vs locked Exploratory-SD `-0.1059` in Sanger Disjoint; `-0.1755` vs `-0.2026` in the 57 models).
3. **Interval Width (`1.96 * SE` vs `t * SE`):** Downstream plotting (`src/08`) used $\pm 1.96 \cdot \text{SE}$ rather than $\pm t_{0.975, \text{df}} \cdot \text{SE}$ (noticeable in `N=46`/`57`, where $t_{0.975,38} = 2.024$).
4. **Sanger Missing QC Checks & Broad RNA Reuse:** `Confirm_Sanger_Disjoint` used `uncorr_df=None`, imputed `Cas9Efficacy_Mean` from Broad for `15/244` lines, substituted `Sanger_GrowthRate` (`ky`), and reused **Broad** RNA-seq (`OmicsExpressionProteinCodingGenesTPMLogp1.csv`) and CN (`OmicsCNGene.csv`). Meanwhile `All2D (N=1,049)` in `src/07` & `07b` regressed on Broad's `CRISPRGeneEffect.csv` (which already blends `KY` screens!), NOT `sanger_gene_effect.csv`.
5. **Conflated `FDPS` Baseline Essentiality Summary Numbers:** `docs/08` and `docs/12` quote `2D median -0.55` (the `All2D` median `-0.546` from `src/07b`) alongside `3D mean -1.07` (from `ng3d_organoids_vs_2d_tests.csv`, whose matched `AdherentMean` across `433` lines is actually **`-0.760`**, as printed in `confirmatory_3d_vs_2d_context.csv`).
6. **Dated Preregistration Audit:** `results/hypothesis_catalogue_108.csv` (`10:11:48Z`) and `l2_curated` (`src/02`) contain **zero occurrences of `HMGCS1` or `FDPS`**. `HMGCS1 -> FDPS` was mined post-hoc from the `H020` Reactome scan at `10:28:22Z`, and `src/03_confirmatory_functional.py` (`10:37:25Z`) retroactively appended `"C4_Mevalonate_SQLE_FDPS"` to `locked_confirmatory_protocol.json` (`10:37:34Z`) **9 minutes after exploratory results were written**. Hence the original analysis must be classified as **retrospective/post-hoc**, not preregistered.
7. **Phase G Reviewer Labeling:** All 7 peer-review personas in `results/adversarial/reviewer_critiques.json` are **simulated AI reviewer perspectives**, not independent human referees.

---

## 3. Independence Audit, Sanger Integration, & Missing NextGen 3D Artifact

- **Do Sanger Screens Contribute to Broad `CRISPRGeneEffect.csv`?** **YES.** Merging `CRISPRScreenMap.csv` (`1,401` screens) with `AchillesScreenQCReport.csv` (`1,475` screens) shows Broad 24Q4 `CRISPRGeneEffect.csv` combines `1,046 Avana`, `315 KY` (Sanger), and `40 Humagne-CD` screens (`ScreenType == "2DS"` for all `1,401`). Because `src/01` excluded `sanger_gene_effect.csv` models first, `Exploratory_Broad2D` (`559 Avana + 18 Humagne-CD`) and `Holdout_Broad2D` (`236 Avana + 10 Humagne-CD`) contain **`0 KY` screens**. However, the `57` `"3D"` models include **`11 KY01` screens (`11` identical models overlapping `Confirm_Sanger_Disjoint`, plus sister pair `AU565`/`SK-BR-3` = `12` patients)**, and `Holdout` vs `Sanger_Disjoint` shares **4 donor-derivative pairs** (`HHUA`/`SNG-M`, `PA-TU-8988S`/`PA-TU-8988T`, `SH-SY5Y`/`SK-N-SH`, `KPL-1`/`MCF7`). Full pairwise matrix in [`cohort_overlap_matrix.csv`](../results/audit_c4/cohort_overlap_matrix.csv) and [`derivative_and_donor_overlaps.csv`](../results/audit_c4/derivative_and_donor_overlaps.csv).
- **Exact Composition of the `57` `"Confirm_3D_Organoids"` Models (`misclassified_57_models_audit.csv`):** All `57/57` have **`IsNextGen == False`**, **`IsTraditional2D == True`**, **`ModelType == "Cell Line"`**, **`PlateCoating == NaN`**, **`SerumFreeMedia == False` (`56/57`, `1` NaN)**, growth pattern **`53 Mixed`, `4 Unknown`** (swept in by bug `~GrowthPattern.isin(["Adherent","Suspension"])`), and `69/69` `ScreenType == "2DS"` screens (`50 AV01, 3 AV02, 11 KY01, 5 CD01`). Top lineages: `Esophagus/Stomach` (8), `Bowel` (7), `Lymphoid` (7), `Lung` (6), `CNS/Brain` (6). Top media: `MF-001-001` (24), `MF-001-003` (5), `MF-002-001` (4), `MF-005-005` (4).
- **Separate Broad NextGen `26Q3` Access Blocker vs Authentic Sanger 3D Organoids (`N = 155`):**
  1. *Broad NextGen `26Q3` Access Blocker:* Zero of the **`314 IsNextGen == True`** organoid/spheroid models (`N = 146` paired `3DO`/`2DO`/`3DN`/`2DN` in `ng3d_model_metadata.csv`) exist in DepMap `24Q4` or Figshare `29472362` (individual-model NextGen `26Q3` portal download endpoints returned an HTTP 403 / 4,844-byte nginx verification page, never bypassed; `ng3d_minipool_chronos.csv` lacks `FDPS` and `HMGCS1`).
  2. *Retrospective Post-Verdict Authentic Sanger 3D Organoid Check (`13:01Z`, `s41586-026-10830-y`):* During the subsequent Go/No-Go audit, open Wellcome Sanger Tumour-Derived Organoid Biobank CRISPR+RNA-seq matrices (`161` paired lines $\to$ **`155` unique donors**, `0` overlap with Broad/Sanger 2D) were evaluated retrospectively for `C4` (`results/go_nogo_audit/authentic_organoid_pipeline_resolution.csv`, outside the `11:40:42Z` internal C4 protocol). Neither marginal `HMGCS1 -> FDPS` (`beta_std = -0.1075 [-0.2684, +0.0535], p = 0.1891`) nor conditional `| MVA20` (`beta_std = -0.2140 [-0.5092, +0.0811], p = 0.1539`) reached statistical significance in authentic 3D organoids. `C4` remains **on hold**.
- **Direct 2D vs. 3D Statistical Comparisons with 95% CIs:**
  1. Slope interaction comparing the `57` `Mixed/Unknown` 2D lines vs `Adherent/Suspension` 2D lines (`N = 1,103`): **$\Delta\beta = -0.0440$, `95% CI [-0.1667, +0.0786]`, `p = 0.481`** (no difference).
  2. Genuine NextGen 3D Dome Organoids (`N = 94`, mean `-1.0739`) vs 2D Adherent (`N = 433`, mean `-0.7598`) from `ng3d_organoids_vs_2d_tests.csv`: `MeanDiff = -0.3141, Mann-Whitney p = 2.43e-10, FDR = 5.32e-9` (higher pan-dependency in 3D, per `README.txt` per-gene SD unavailable here to form mean-diff parametric CI).
  3. NextGen (`N = 146`) vs Traditional (`N = 1,090`) `FDPS` self-expression correlation (`expression_addiction_tests_full.csv`): `r_NextGen = -0.0723` vs `r_Trad = -0.1276`, Fisher-$z$ difference `z_diff = +0.0558`, **`95% CI [-0.1185, +0.2302]`, `p = 0.530`** (null difference; classified `Pan-dependency`).

---

## 4. Incremental Predictive Value Beyond `Baseline + Culture` and `MVA_Full20`, Lineage Check, & Multiplicity

Using 20 Reactome cholesterol/mevalonate genes **strictly excluding `HMGCS1` and `FDPS`** (`MVA_Full20`, Exploratory `r(HMGCS1, MVA20) = 0.813`) and an 8-gene proximal signature (`MVA_Prox8`: `ACAT2..GGPS1`), plus `GrowthRate_Mean`, `Cas9Efficacy_Mean`, `GrowthPattern`, `OnboardedMedia`, `SerumFreeMedia`, and `OncotreeLineage`:

1. **Out-of-Sample Prediction Error (`incremental_predictive_value_oos.csv`, Exploratory-trained):**
   - Adding `HMGCS1` to `Baseline + Culture` (`M1` vs `M0`): Holdout (`N=238`) `RMSE 0.3731 -> 0.3548` ($\Delta\text{RMSE} = -0.0182$, paired boot `95% CI [-0.0309, -0.0062], p = 0.006`; `R2_OOS 0.081 -> 0.169`); Pooled OOS (`N=528`) $\Delta = -0.0141$ (`[-0.0230, -0.0049], p = 0.010`); Sanger (`N=244`) $\Delta = -0.0107$ (`[-0.0267, +0.0058], p = 0.172`, negative raw `R2 = -0.493 -> -0.400` from cross-platform mean/scale offset).
   - **Adding `HMGCS1` ON TOP OF `MVA_Full20` (`M3` vs `M2`):**
     - **Holdout (`N=238`):** `RMSE 0.3616 -> 0.3559` ($\Delta\text{RMSE} = -0.0057$, `95% CI [-0.0105, -0.0002], p_boot = 0.038`; `R2_OOS 0.1370 -> 0.1639`). Joint HC3 OLS inside Holdout: `beta_(HMGCS1|MVA20) = -0.1207` (`95% CI [-0.2117, -0.0298], p = 0.00950`), while `MVA20` is null (`beta = -0.0531, p = 0.253`).
     - **Sanger Disjoint (`N=244`):** $\Delta\text{RMSE} = -0.0066$ (`[-0.0126, -0.0012], p_boot = 0.006`), **yet within-cohort joint OLS is borderline null (`beta_(HMGCS1|MVA20) = -0.0671, 95% CI [-0.1357, +0.0015], p = 0.0552`)**, whereas vs `MVA_Prox8` or `SREBF2` control `HMGCS1` remains significant (`p = 0.00383` and `p = 1.13e-4`).
     - **Pooled OOS (`N=528`):** $\Delta\text{RMSE} = -0.0058$ (`[-0.0095, -0.0021], p_boot = 0.002`; or `-0.0063 [-0.0101, -0.0026]` with `FDPS_CN/Expr`).
2. **Lineage & LOLO Stability (`lineage_slopes_and_lolo.csv`):** Across `k = 22` lineages (`n >= 12`), DerSimonian–Laird RE meta-analysis shows **zero heterogeneity** for `HMGCS1 | MVA20` (`mu_RE = -0.0820, p = 5.41e-5, I^2 = 0.0%`), and LOLO across every omitted lineage (`n >= 15`) maintains `max p = 5.57e-4`. No single lineage drives the signal.
3. **Full-Denominator Multiplicity (`multiplicity_and_selection_audit.json`):** Recomputing across all `76,925` Reactome pairs without `|r_part| >= 0.14` truncation (`HMGCS1->FDPS` fast `r = -0.2807, p = 2.84e-11`) yields `Bonferroni p = 2.18e-6` and full-family `BH q = 1.08e-7`. Genome-wide across **19,193 genes** adjusted for `Lineage + Growth + Cas9 + Culture + FDPS CN/Expr`, `HMGCS1` ranks **#10 (`r = -0.2224, p = 2.38e-7, BH q_19193 = 1.11e-4`)**, trailing `RIMBP2`, `DPP6`, `SHD`, `SQLE`, `NELL1`, `FRMPD1`, `SEMA6A`, `RBFOX1` (#1-#8; mostly neuroendocrine/neuronal markers alongside `#4 SQLE`).

---

## 5. Internal Checksum-Locked Unused-Cohort Test (`11:40Z` Before Outcome CSV `11:53Z`)

Note on timing: [`frozen_unused_cohort_protocol.json`](../results/audit_c4/frozen_unused_cohort_protocol.json) was written and SHA-256 hashed (`726a898e8eef3aa972e90abb79bc96b4e940acbc98f423042f736d785932f454`, **`2026-12-01T11:40:42Z`**) locally before writing [`unused_cohorts_prospective_results.csv`](../results/audit_c4/unused_cohorts_prospective_results.csv) (`2026-12-01T11:53:51Z`), identifying **59 Unused Sanger CRISPR models** (paired with independent Wellcome Sanger CMP RNA-seq) and **106 Unused DEMETER2 RNAi lines** (`0` donor overlap with all `1,103` DepMap 24Q4 models). Because raw files were already cached on local disk and `0` git commits existed then, this constitutes an **internal pre-evaluation checksum lock** rather than an externally timestamped preregistration. Results:

| Prospective Cohort | $N$ Analyzed (Excl.) | Model | $\beta_{\text{HMGCS1}}$ (`95% Student-t CI`) | $p$ (OLS HC3) | Huber $\beta$ (`p`) | Protocol Gate |
|---|---:|---|---|---:|---|---|
| **`Unused_Sanger_CMP_CRISPR`** | **59** (`0` excl.; `0` matched in `cnv_summary`, `FDPS_CN` omitted) | **Marginal `HMGCS1`** | **`-0.0934`** (`[-0.1775, -0.0093]`) | **`0.0302`** | `-0.0692` (`0.0138`) | **PASS** ($\le -0.05, p < 0.05$) |
| **`Unused_Sanger_CMP_CRISPR`** | **59** | **Conditional `| MVA20`** | **`-0.0453`** (`[-0.1557, +0.0651]`) | **`0.4133`** | `-0.0340` (`0.2941`) | **FAIL** ($p = 0.413$) |
| `Unused_Sanger_CMP_SangerRNAOnly` | **58** (`1` Broad RNA excl.) | Marginal / `| MVA20` | `-0.0903` / `-0.0444` | `0.0342` / `0.4158` | `-0.0664` / `-0.0343` | Marginal PASS / Cond FAIL |
| **`Unused_DEMETER2_RNAi`** (`shRNA`) | **96** (`1` no D2 `FDPS`; `9` no `OmicsCNGene`) | **Marginal `HMGCS1`** | **`-0.0257`** (`[-0.1039, +0.0526]`) | **`0.5159`** | `-0.0291` (`0.3180`) | **FAIL** |
| **`Unused_DEMETER2_RNAi`** (`shRNA`) | **96** | **Conditional `| MVA20`** | **`+0.0063`** (`[-0.0910, +0.1036]`) | **`0.8973`** | `+0.0002` (`0.9959`) | **FAIL** |
| `Unused_DEMETER2_RNAi` (`No FDPS_CN Sens.`) | **105** (`1` no D2 `FDPS`) | Marginal / `| MVA20` | `-0.0576` / `-0.0143` | `0.0884` / `0.7528` | `-0.0705` (`0.0072`) / `-0.0366` (`0.3090`) | Marginal Trend / Cond FAIL |

- **Exact `106 -> 96` RNAi Sample Reconciliation ([rnai_106_vs_96_reconciliation.csv](../results/go_nogo_audit/rnai_106_vs_96_reconciliation.csv)):** Of `106` planned donor-disjoint DEMETER2 models in `frozen_unused_cohort_protocol.json`, `1` (`ACH-000409` / `OVSAHO_OVARY`) lacked a non-null `FDPS` score in `D2_combined_gene_dep_scores.csv`, and `9` (`ACH-000016` `SLR21_KIDNEY`, `ACH-000049` `HEKTE_KIDNEY`, `ACH-000170` `PRECLH_PROSTATE`, `ACH-000300` `SLR25_KIDNEY`, `ACH-000575` `HCC364_LUNG`, `ACH-000600` `SLR26_KIDNEY`, `ACH-000629` `IOMMLEE_CENTRAL_NERVOUS_SYSTEM`, `ACH-000690` `HCC2814_LUNG`, `ACH-000710` `NCIH854_LUNG`) had `FDPS` D2 scores and RNA-seq (`N=105`) but lacked rows in DepMap `24Q4` `OmicsCNGene.csv` (`FDPS_CN`). Omitting `FDPS_CN` (`N=105`) yields a null OLS marginal (`p=0.0884`, Huber `p=0.0072`) and null conditional `| MVA20` (`beta=-0.0143, p=0.7528`).
- **Interpretation of Prospective Outcome:** In truly independent unused Sanger CRISPR models using independent Sanger RNA-seq, `HMGCS1` **marginally predicts `FDPS` KO sensitivity** (`-0.0934/SD, p=0.0302`), refuting purely platform-specific Broad RNA overfitting; **however, `HMGCS1` fails to add significant signal beyond `MVA20` (`p=0.413`) in this cohort AND fails conditional increment in `DEMETER2` shRNA knockdown (`p=0.897` at `N=96`, `p=0.753` at `N=105`)**—triggering **`RETAIN AS EXPLORATORY`** under our frozen decision rubric.

---

## 6. Novelty Audit (`HMGCS1` Expression $\to$ `FDPS` Dependency)

| Closest Source | What It Tested | Dataset(s) Used | Exact Gap / What Would Be New Here |
|---|---|---|---|
| **Dempster *et al.*, bioRxiv `10.1101/2020.02.21.959627` / Figshare `25843450` (`AchillesSummary.csv`)** | Genome-wide random-forest/EN prediction of CRISPR gene dependencies | DepMap 19Q4 CERES (`Achilles`) | **ALREADY REPORTS** `HMGCS1 (3157)_Exp` as **`feature0` (#1-ranked feature across all 6 expression-based models, where `overall_pearson = 0.390–0.433` reflects whole-model out-of-fold Pearson performance)** for `FDPS (2224)` dependency ahead of `FDFT1`/`IDI1`/`SQLE`! Thus, `HMGCS1_Expr -> FDPS_Dep` as a predictive biomarker is **NOT novel** in public DepMap resources. What Dempster did *not* isolate is unconfounded marginal/OOS incremental slope or mechanistic causal testing vs pathway marker. |
| **Neiswender *et al.*, *Nature* 2026 (`PMID:42557315`, Figshare `29472362`)** | 3D organoids vs 2D adherent dependency & self-expression addiction | NextGen 3D (`N=94/146`) vs Traditional 2D (`N=433`) | Shows `FDPS` dependency deepens in 3D (`-1.074` vs `-0.760`, `FDR=5.3e-9`) and classifies `FDPS` as `Pan-dependency` (`r=-0.072, p=0.386` self-expression). Did not test cross-gene `HMGCS1 -> FDPS` in 3D. |
| **Mitrofan *et al.*, *Bone* 2009 (`PMID:19699819`)** | Zoledronate (`FDPS` inhibitor) cytotoxicity via `IPP`/`ApppI` ATP-analog accumulation | *In vitro* cancer cells +/- statins | Proved pharmacologically that upstream `HMGCR` blockade (statin) rescues `FDPS`-inhibition (`IPP/ApppI`) apoptosis. Did *not* test endogenous `HMGCS1` expression stratification of genetic `FDPS` KO in DepMap/SCORE. |
| **Yi *et al.*, *J Biol Chem* 2025 (`PMID:40912656`) & Zhou *et al.*, *Cancer Cell* 2023 (`PMID:36963401`)** | Covalent `HMGCS1` probes (hymeglusin) & `ARID1A`-mutant MVA dependency | Chemical proteomics / ovarian cancer | Established direct `HMGCS1` target engagement and MVA vulnerability in `ARID1A`-deficient cells; neither linked `HMGCS1` baseline expression to genetic `FDPS` KO vulnerability. |
| **Abate *et al.*, *Sci Rep* 2025 (`PMID:41068272`)** | `FDPS` upregulation and role in glioblastoma | Glioma models & TCGA | Single-lineage `FDPS` biology; no pan-cancer `HMGCS1` flux-overload vs `MVA20` dissection. |

*Note on Reverse Regression:* In `src/07b`, `HMGCS1 -> FDPS_Dep` (`beta=-0.1177, p=1.26e-13`) vs reverse `FDPS -> HMGCS1_Dep` (`beta=+0.0204, p=0.314`) is treated strictly as **descriptive** (unsymmetrical baseline variance/essentiality of `HMGCS1` `-1.756` vs `FDPS` `-0.546` can induce directional p-value asymmetry without proving causality).

---

## 7. Decisive Experimental Test: Pathway Marker vs. Causal `HMGCS1` Driver of `FDPS` Sensitivity

**2×2 Isogenic Rescue Experiment in 3D Matrigel Tumoroids (`HMGCS1`-low vs `HMGCS1`-high, with `FDPS`-dTAG degron):**
- **Arms:** Compare isogenic `HMGCS1-WT` overexpression vs **catalytically dead `HMGCS1-C129A`** (and reciprocal **sub-lethal `hymeglusin`** [`HMGCS1` covalent inhibitor] titrated *before* acute `FDPS-dTAG` degradation) **with vs. without exogenous `GGOH` (`geranylgeraniol`, restoring protein prenylation downstream of `FDPS`)** and quantified by LC-MS (`HMG-CoA`, **`IPP`**, **`ApppI`**) + viability.
- **Distinguishing Predictions & Falsification:**
  - *Causal Faucet $\to$ Drain Intoxication Prediction:* `HMGCS1-WT` (not `C129A`) sensitizes `FDPS-dTAG` cells with massive `IPP`/`ApppI` buildup, **`GGOH` fails to fully rescue** viability, and **upstream `hymeglusin` rescues** `FDPS-dTAG` death by draining `IPP` accumulation.
  - *Falsification of Causal Driver Model:* If `HMGCS1-WT` and catalytically dead `C129A` produce identical sensitivity (or `HMGCS1-WT` fails to sensitize beyond baseline when prenylation is restored by `GGOH` and **`hymeglusin` exacerbates** rather than rescues `FDPS-dTAG` killing), **the causal `HMGCS1`-flux intoxication hypothesis is falsified**, proving `HMGCS1` is merely a co-regulated SREBP2/mevalonate pathway marker (`GGOH`-rescuable isoprenoid starvation).
