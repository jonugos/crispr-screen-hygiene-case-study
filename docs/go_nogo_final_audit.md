# Independent Go/No-Go Audit of Remaining Cancer-Dependency Leads (`C3` & `C2`) and Shared Pipeline Correction

> [!IMPORTANT]
> **Single Decision (`NO-GO`):** **Recommend ZERO remaining leads (`C3`, `C2`) for independent wet-lab experimentation, while leaving `C4` (`HMGCS1 -> FDPS`) on hold per directive.**
> Neither `C3` (`ALAS1 -> UROD`) nor `C2` (`HLA-LOH -> TUBB4B`) clears prespecified novelty and incremental-prediction thresholds. Coupled with an external pre-frozen benchmark on **Han et al. (*Nature* 2020, `PMC7368463`)** ([methods_study_submission_verdict.md](../submission/COVER_LETTER.md)), the work supports a **narrower reproducibility case study** exposing growth-format mislabeling, hidden donor/derivative overlaps, between-cohort `ALAS1–Heme6` co-regulation, and whole-model vs marginal attribution traps.

---

## 1. Decision & Falsification Summary

| Candidate Axis | Pre-Specified Narrow Question | Result in Corrected 2D / Novelty Audit | Result in Unused & Authentic 3D Cohorts | Decision & Exact Falsification Criterion Failed |
|---|---|---|---|---|
| **`C3`: `ALAS1_Expr -> UROD_Dep`** | Does baseline `ALAS1` add predictive value beyond lineage, screen QC, and downstream **`Heme6`** (`ALAD`, `HMBS`, `UROS`, `CPOX`, `PPOX`, `FECH`)? (`PMC11035860` already describes porphyrin overdrive; `0/14` `AchillesSummary` UROD models use `ALAS1`.) | Retrospective `Conditional ALAS1 \| Heme6` appears negative in Broad `Holdout` (`beta_std = -0.2791, p = 2.50e-5`, OOS $\Delta\text{RMSE} = -2.09\%, p = 0.140$) and `Sanger240` (`-0.1411, p = 0.0370`, $\Delta\text{RMSE} = -1.68\%, p = 0.032$) with `r(ALAS1, Heme6) = 0.34–0.39`. | **FAILS prespecified incremental-prediction criteria (`SHA-256: 6538c379`):** `U1` (`Sanger CMP N=59`): `beta_std = -0.0650 [-0.4854, +0.3554], p = 0.7573`, $\Delta\text{RMSE} = -1.01\% [-3.17\%, +1.18\%], p_{\text{boot}} = 0.347$; **`U2` (`Authentic Sanger 3D Organoids N=155`, between-cohort `r(ALAS1,Heme6)=0.6801 [0.5852, 0.7566]`): `beta_std = +0.0597 [-0.1263, +0.2457], p = 0.5270`, OOS $\Delta\text{RMSE}_{\text{std}} = +0.48\% [-1.68\%, +2.86\%]$ (`p_boot = 0.629`)**, Combined `U1+U2 RE = +0.0387 [-0.1295, +0.2069] (p = 0.6521)`. | **`NO-GO` / CLOSED.** Failed prespecified co-primary MUI gates ($\ge 1\%$ OOS RMSE reduction in 3D or `U1` significant conditional improvement `|beta_std| >= 0.05`; compatible true effects span only modest intervals). Because `Heme6_Alone` carries the heme association in `U2` (`p = 0.0164`) and conditional `ALAS1` is indistinguishable from null, no `ALAS1`-specific experiment is justified. |
| **`C2`: `HLA LOH -> TUBB4B_Dep`** | Given published `TUBB–TUBB4B` buffering (`PMC12803112`), does `HLA` LOH add predictive value beyond local `TUBB` dosage and `6p` flank CN? | **Non-identifiable in 2D (`Loss_HLA` measured as `-mean(OmicsCNGene['HLA-A','HLA-B','HLA-C'])` total CN, NOT allele-specific LOH):** `r(HLA, TUBB_CN) = 0.682–0.825` (`VIF = 2.29–3.37`, only `2–22` discordant models). Adjusting `Loss_HLA` for `TUBB_CN + 6p_Flank_CN + FGA + 6q` (`M4`) collapses `Loss_HLA` from `M1` (`p <= 0.0101`) to **null**: Exploratory `+0.0240 (p=0.277)`, Holdout `+0.0825 [-0.0478, +0.2129] (p=0.213)`, Sanger240 `+0.0064 [-0.0284, +0.0412] (p=0.717)`. | **`Neg_TUBB_Expr -> TUBB4B` buffering replicates in 3D (`N=155, beta_std = -0.2198, p = 0.0118`)**; `0/155` paired organoids carry homozygous `HLA_del = HLA-A_del + HLA-B_del` calls (`2/256` total organoids), which cannot establish zero allele-specific or copy-neutral HLA LOH (`PMC5720478`), and `MSK-50K` (`25.35%`) lacks `TUBB4B` dependency screens. | **`NO-GO` / CLOSED.** Failed narrow novelty & statistical identifiability gate. Only rare isogenic engineering separating focal `HLA-A/B/C` KO (sparing `TUBB`) from heterozygous `TUBB` loss could ever test an HLA-specific hypothesis, and current total-CN data show no `Loss_HLA` signal independent of `TUBB`. |
| **`C4`: `HMGCS1_Expr -> FDPS_Dep`** | Left **on hold** per directive (`AchillesSummary` already ranks `HMGCS1` #1 across 6 `FDPS` models, whole-model `r = 0.3897–0.4335`). | Reclassifying mislabeled `57` `"3D"` models (`2DS N=41`) turns `C4` null (`beta = -0.1223, p = 0.276`); `106 -> 96` `DEMETER2` RNAi (`N=105` no-CN `|MVA20 beta = -0.0143, p = 0.753`). | Authentic 3D `N=155`: Marginal `beta_std = -0.1075 (p = 0.1891)`, `|MVA20 -0.2140 (p = 0.1539)`. | **ON HOLD PER DIRECTIVE.** |

---

## 2. Shared Pipeline Correction, Hygiene Checks, & `C4` Reconciliation

Automated checks were implemented in [pipeline_hygiene.py](../src/pipeline_hygiene.py) and enforced in [01_fetch_and_partition.py](../src/01_fetch_and_partition.py), [03_confirmatory_functional.py](../src/03_confirmatory_functional.py), [07_adversarial_sensitivity_checks.py](../src/07_adversarial_sensitivity_checks.py), and [07b_phase_g_followup_checks.py](../src/07b_phase_g_followup_checks.py):

1. **Mislabeled 57 `"Confirm_3D_Organoids"` Cohort Eliminated (`0` True 3D Organoids in DepMap 24Q4):**
   - `Model.csv` filtering (`IsNextGen == True` + `GrowthPattern` in `Organoid|Spheroid|3D|Dome`) proves **0 models** in paired DepMap 24Q4 are 3D organoids. All 57 legacy models were `2DS` cell lines (`53 Mixed, 4 Unknown`), and 16 shared donor/derivative components with `Exploratory`/`Holdout`/`Sanger`.
   - Reclassified as `Confirm_MixedUnknown_2DS_Disjoint` (`N = 41` strict donor/derivative-disjoint `2DS` lines): `C4 HMGCS1 -> FDPS` drops from `beta = -0.1755 (p = 0.0127)` to **null `beta = -0.1223 (p = 0.276)`**.
2. **Sanger Project SCORE Strict Disjointness (`244 -> 240`, `All2D = 1,045`, `+ 41 2DS = 1,086`):**
   - Of `1,103` paired DepMap 24Q4 models, union-find graph partitioning (`build_donor_derivative_components`) drops `17` donor/derivative duplicates (`1,103 = 567 + 238 + 240 + 41 + 17`), removing 4 Holdout-Sanger derivative overlaps (`ACH-001023`, `ACH-001024`, `ACH-001039`, `ACH-002047`) and passing **6/6 pairwise overlap assertions (`0` ModelID and `0` component overlap)** in [cohort_overlap_hygiene.csv](../results/cohort_overlap_hygiene.csv). `All2D_1045` omits the `41` `2DS` lines (`567 + 238 + 240`), whereas including them yields `1,086` with virtually identical effects ([all2d_1045_vs_1086_sensitivity.csv](../results/methods_study/all2d_1045_vs_1086_sensitivity.csv)).
   - Updated Disjoint 2D `ValOnly3_RE`: `C2 Loss_6p21 -> TUBB4B` `-0.0815 (p = 2.46e-9, I^2 = 0.0%)`, `C4 HMGCS1 -> FDPS` `-0.1139 (p = 1.07e-8)`, `C3 ALAS1 -> UROD` `-0.1042 (p = 4.25e-8)`.
3. **`106 Planned -> 96 Analyzed` `DEMETER2` RNAi Reconciliation (`C4` Audit):**
   - `106` planned Broad-unused RNAi models (`rnai_106_vs_96_reconciliation.csv`) = **`96` analyzed** + **`1` missing `FDPS` dependency in `D2_combined_gene_dep_scores.csv`** (`ACH-000409`/`OVSAHO_OVARY`) + **`9` lacking rows in `OmicsCNGene.csv`** (`ACH-000016`, `000049`, `000170`, `000300`, `000575`, `000600`, `000629`, `000690`, `000710`).
   - Sensitivity omitting `FDPS_CN` (`N = 105` in `rnai_106_vs_96_and_n105_sensitivity.csv`): `Marginal HMGCS1 beta = -0.0576 (p = 0.0884)` and `Conditional | MVA20 beta = -0.0143 [-0.1040, +0.0754], p = 0.7528` (confirming zero selection-bias impact on the RNAi null).
4. **Simulated Phase G Panel & Whole-Model `AchillesSummary` Attribution:**
   - All 7 personas in `results/adversarial/reviewer_critiques.json` are explicitly relabeled across docs and notebooks as **simulated AI critiques** (not external peer review).
   - Public `AchillesSummary.csv` (`FDPS (2224)`) `r = 0.3897–0.4335` reflects **whole-model ensemble correlation** across random-forest features with `HMGCS1 (3157)_Exp` ranked `feature0` (#1) in 6/6 expression models.

---

## 3. Authentic 3D Organoid Verification & DepMap 26Q3 Blocker Audit

Before inspecting any outcome, [02_verify_authentic_organoids.py](../src/go_nogo_audit/02_verify_authentic_organoids.py) checked:
- **DepMap `26Q3` / NextGen `29472362`:** `depmap.org` download APIs (`portal/download/api/downloads`, `portal/api/download/files`, `portal/data_page/?tab=allData`) returned HTTP 403 / 4,844-byte nginx verification HTML in automated sessions (`blocked: true`, documented without bypassing), and Figshare `29472362` hosts only 18-gene minipool and summary tables without genome-wide `ALAS1`/`UROD`/`FDPS`/`HMGCS1` 3D matrices.
- **Wellcome Sanger Tumour-Derived Organoid Biobank (`s41586-026-10830-y`):** Retrieved Figshare `28339340` (`data_covariates_ALL-organoids.csv`, `data_CNV-genes_ALL-organoids.csv`) + Sanger Cell Model Passports (`Organoids_fitness_scores_20260723.zip` + CMP JSON:API RNA-seq), verifying **`161` paired CRISPR+RNA-seq organoids = `155` unique donors** (`Large Intestine: 81`, `Esophagus: 58`, `Ovary: 9`, `Pancreas: 4`, `Stomach: 3`; `0` donor/model overlap with DepMap 24Q4, Sanger 2D, or `Unused59`; median screen NNMD `4.39`; 100% coverage of `ALAS1`, `UROD`, `Heme6`, `HMGCS1`, `FDPS`, `TUBB`, `TUBB4B`).

---

## 4. Prospective `C3` (`ALAS1 -> UROD`), Narrow `C2` (`HLA -> TUBB4B`), & Methodological Contribution

### 4.1 Frozen Protocol `C3` Outcomes (`SHA-256: 6538c3791ccb34adef7461cb411640348b0d97838b40236d15c60ea61b881f89`)
- **Between-Cohort `ALAS1–Heme6` Comparison (`0` Same-Donor 2D/3D Pairs):** In 2D cohorts, between-cohort `r(ALAS1, Heme6)` is moderate (`0.3444` Exploratory, `0.388` Holdout, `0.3554` Sanger240; matched GI `All2D N=112 r=+0.1409 [-0.0458, +0.3182]`), where retrospective conditional `ALAS1 | Heme6` was negative (`beta_std = -0.1900` to `-0.2791` in Broad; `-0.1411, p = 0.0370` in Sanger240). In **authentic Sanger 3D organoids (`U2`, `N = 155`)**, between-cohort `r(ALAS1, Heme6)` is higher (`0.6801 [0.5852, 0.7566]`; matched GI `N=142 r=+0.7090 [0.6162, 0.7823]`, Fisher-$z$ `p = 2.20e-8`), where `Heme6_Alone` carries the dependency association (`beta_raw = -0.0773, p = 0.0164`) and conditional `ALAS1 | Heme6` fails prespecified criteria (`beta_std = +0.0597 [-0.1263, +0.2457], p = 0.5270`, OOS RMSE `+0.48% [-1.68%, +2.86%]`, within `Bowel N=81`: `+0.1956 SD, p=0.120`, within `Esophagus/Stomach N=61`: `-0.0308 SD, p=0.832`). Because `U2` shares `0` donors with 2D cohorts and uses distinct organoid media, this is strictly a between-cohort comparison rather than a causal proof of 3D growth format.
- In unused Sanger CMP 2D (`U1`, `N = 59`, `r = 0.4364 [0.2031, 0.6229]`), conditional `ALAS1 | Heme6` is also inconclusive (`beta_std = -0.0650 [-0.4854, +0.3554], p = 0.7573`, OOS $\Delta\text{RMSE} = -1.01\% [-3.17\%, +1.18\%], p_{\text{boot}} = 0.347$). Combined `U1+U2 RE` is `+0.0387 [-0.1295, +0.2069] SD (p = 0.6521, I^2 = 0.0%)`.

### 4.2 Assessment of Methodological Contribution (Updated by External Benchmark)
After external benchmarking on **Han et al. (*Nature* 2020, `PMC7368463`)** under [frozen_external_benchmark_protocol.json](../manifests/frozen_external_benchmark_protocol.json), the study supports a **reproducibility case study + same-benchmark screen-level prototype** (`RECOMMEND_NARROWER_REPRODUCIBILITY_CASE_STUDY`, rather than a generalizable standalone methods paper because unmodified `W1` rejected `0/15` derived summary columns and falsely excluded `10/10` valid 3D spheroid screens whose host lines had `IsTraditional2D == True`):
1. **Growth-Format Gate (`verify_screen_growth_format` $\to$ `screen_hygiene_v2.py`):** Prevents negative-exclusion bugs (`~GrowthPattern.isin(["Adherent","Suspension"])`) from turning `Mixed/Unknown` `2DS` lines (`N=57`) into spurious `"3D"` discoveries (`C4 p=0.0127 -> 0.276`), while same-benchmark `W2` avoids falsely excluding valid 3D replicates of 2D lines (`21/21` format, `15/15` derived rejected on `Han et al.`, awaiting out-of-sample testing).
2. **Graph-Based Donor/Derivative Deduplication (`build_donor_derivative_components`):** Eliminates cross-consortium derivative overlaps (`244 -> 240`, `57 -> 41`, `161 -> 155`, and on `Han et al.` catches `1/4` `Exploratory` overlaps from unmapped raw tokens vs `4/4` once supplied with a manual `han_short_to_depmap_id` map including `A549 <-> PT-cqv92I <-> JHU-028`).
3. **Between-Cohort Pathway Co-Expression Sensitivity:** Documents higher between-cohort `ALAS1–Heme6` collinearity in `Sanger 3D` (`r = 0.6801`) than 2D cohorts (`r = 0.34–0.44`), alongside null conditional `ALAS1` incremental prediction in both `U1` and `U2`.
4. **Ensemble Attribution & Attrition Ledgers (`build_attrition_record`):** Distinguishes whole-model ensemble correlations (`AchillesSummary r = 0.39–0.43`) from causal incremental variance and tracks every lost model during multi-omics joins (`106 -> 96` and `1,103 -> 567+238+240+41+17`).

---

## 5. Claim-to-Analysis Traceability Table & Runnable Code

| Claim ID | Topic / Lead | Original Claim | Audit Finding & Exact Numbers | Revised Status | Script & Output |
|---|---|---|---|---|---|
| **CLM-01** | `24Q4` `"3D"` (`N=57`) | `HMGCS1 -> FDPS` replicated in `57` 3D organoids (`p=0.0127`) | `0` real 3D; `53 Mixed + 4 Unknown 2DS` -> `N=41` strict disjoint `beta=-0.1223 (p=0.276)` | `RETRACTED_AS_3D` | `01_fetch_and_partition.py` / `confirmatory_functional_replication.csv` |
| **CLM-02** | Sanger Disjoint (`244->240`) | `N=244` disjoint Sanger, `All2D=1,049` | `4` Holdout-Sanger derivs removed -> `N=240` (`All2D=1,045`), `6/6` zero-overlap `PASS`; `ValOnly3 C2 p=2.46e-9, C3 4.25e-8, C4 1.07e-8` | `CORRECTED_240` | `pipeline_hygiene.py` / `cohort_overlap_hygiene.csv` |
| **CLM-03** | 7 Adversarial Reviewers | `7` independent peer reviews | All `7` in `reviewer_critiques.json` are simulated LLM personas | `LABELED_SIMULATED` | `07_adversarial_sensitivity_checks.py` / `docs/06`, `docs/12` |
| **CLM-04** | `C4` RNAi `106 -> 96` | `106` planned vs `96` analyzed | `106 = 96 + 1 no-D2 (ACH-000409) + 9 no-CN`; `N=105` no-CN `|MVA20 beta=-0.0143 (p=0.7528)` | `RECONCILED_ON_HOLD` | `01_trace_pipeline_and_reconcile_c4.py` / `rnai_106_vs_96_reconciliation.csv` |
| **CLM-05** | `AchillesSummary` (`C4`) | Marginal vs whole-model `r` | `HMGCS1_Exp` is `feature0` in `6/6` `FDPS` Exp models (`r=0.3897–0.4335` whole-model) | `CLARIFIED_ON_HOLD` | `01_trace_pipeline_and_reconcile_c4.py` / `achilles_summary_fdps_check.csv` |
| **CLM-06** | Authentic 3D Access | Check `26Q3` & Sanger 3D organoids | `26Q3` nginx HTTP 403 gate (`blocked`); Sanger 3D (`s41586-026-10830-y`): `161 paired = 155 unique donors`, `0` overlap | `SANGER_3D_VERIFIED` | `02_verify_authentic_organoids.py` / `authentic_organoid_coverage_and_blockers.json` |
| **CLM-07** | `C3` Prior Art & Freeze | Is `ALAS1 \| Heme6` novel? | `PMC11035860` / OpenAlex (13 works) did not test `ALAS1 \| Heme6`; `0/14` UROD RF models pick `ALAS1` | `FROZEN_2026-12-01` | `03_prior_art_and_freeze_c3.py` / `frozen_c3_protocol.json` |
| **CLM-08** | `C3` Retro 2D `| Heme6` | Negative `ALAS1 \| Heme6` in 2D | Exp `-0.1900 SD (4.12e-5)`, Holdout `-0.2791 (2.50e-5)`, Sanger240 `-0.1411 (0.0370)`, LOLO `max p=1.12e-7` | `RETRO_2D_ONLY` | `04_run_c3_and_c2_audit.py` / `c3_full_cohort_and_prospective_results.csv` |
| **CLM-09** | `C3` Unused `U1` (`N=59`) | Frozen `U1` CMP 2D test | Marginal `-0.1565 SD (0.340)`; `|Heme6 beta_std=-0.0650 (p=0.7573)`, OOS `-1.01% (p=0.347)` | `FAILED_U1` | `04_run_c3_and_c2_audit.py` / `c3_oos_prediction_error.csv` |
| **CLM-10** | `C3` Authentic 3D `U2` (`N=155`) | Frozen `U2` 3D organoid test | `r(ALAS1,Heme6)=0.688`; `|Heme6 +0.0597 SD (p=0.527)`, OOS `+0.48%` worse (`p=0.629`), Combined `RE p=0.652` | **`NO-GO_CLOSED`** | `04_run_c3_and_c2_audit.py` / `go_nogo_decision_summary.json` |
| **CLM-11** | `C2` `HLA` vs `TUBB` CN | `HLA LOH -> TUBB4B` beyond `TUBB`/`6p` | `PMC12803112` 3D `Neg_TUBB_Expr` confirms (`-0.2198 SD, p=0.0118`); `Loss_HLA \| M4` null (`Exp p=0.277, Hold p=0.213, Sang p=0.717`) | **`NO-GO_CLOSED`** | `04_run_c3_and_c2_audit.py` / `c2_hla_vs_tubb_identifiability.csv` |
| **CLM-12** | `C1` & `C5` Authentic 3D | `PRKACA -> PRKAR1A`; `C5` | Authentic 3D `N=155` `C1 p=0.5145`; `C5` Sanger240 `p=0.924`; `C4` 3D `p=0.189` (held) | `CONFIRMED_ARTIFACTS` | `04_run_c3_and_c2_audit.py` / `authentic_organoid_pipeline_resolution.csv` |

**Runnable Reproduction Sequence (`.venv\Scripts\python.exe`):**
```powershell
.venv\Scripts\python.exe src\01_fetch_and_partition.py
.venv\Scripts\python.exe src\03_confirmatory_functional.py
.venv\Scripts\python.exe src\07_adversarial_sensitivity_checks.py
.venv\Scripts\python.exe src\07b_phase_g_followup_checks.py
.venv\Scripts\python.exe src\08_generate_figures.py
.venv\Scripts\python.exe src\_build_notebook.py
.venv\Scripts\python.exe -m nbconvert --to notebook --execute --inplace notebooks\cancer_discovery_walkthrough.ipynb
.venv\Scripts\python.exe src\go_nogo_audit\01_trace_pipeline_and_reconcile_c4.py
.venv\Scripts\python.exe src\go_nogo_audit\02_verify_authentic_organoids.py
.venv\Scripts\python.exe src\go_nogo_audit\03_prior_art_and_freeze_c3.py
.venv\Scripts\python.exe src\go_nogo_audit\04_run_c3_and_c2_audit.py
.venv\Scripts\python.exe src\go_nogo_audit\05_plot_c3_c2_figure.py
.venv\Scripts\python.exe src\go_nogo_audit\06_build_traceability.py
.venv\Scripts\python.exe src\go_nogo_audit\07_verify_go_nogo_audit.py
```
