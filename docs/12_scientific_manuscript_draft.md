# Title Page

**Full Title:** Screen-level format verification prevents false exclusion of valid 3D spheroid CRISPR screens missed by cell-line metadata and essentiality quality control: A reproducibility case study with a prespecified benchmark

**Short Title:** Screen-level format verification in multi-format CRISPR reproducibility audits

**Article Type:** Research Article (*PLOS One* — Reproducibility case study with a prespecified benchmark; prespecified stopping verdict: `RECOMMEND_NARROWER_REPRODUCIBILITY_CASE_STUDY`)

**Worked-Example Lead Dispositions:** `C2` (`HLA-LOH` / `6p21.3` $\to$ `TUBB4B`) and `C3` (`ALAS1` $\to$ `UROD`) remain **CLOSED (`NO-GO`)**; `C4` (`HMGCS1` $\to$ `FDPS`) remains **ON HOLD**.

**Author:**
João Rocha-Gomes<sup>1,*</sup>

**Affiliations:**
<sup>1</sup> [AUTHOR CONFIRMATION REQUIRED: Confirm exact institutional affiliation(s), department, institution, city, postal code, and country — as well as whether any additional human co-authors should be added]

**Corresponding Author:**
\* E-mail: `jonugos@gmail.com` [AUTHOR CONFIRMATION REQUIRED: Confirm preferred correspondence email, full institutional mailing address, and ORCID iD]

**Public Code & Release Repository:**
`https://github.com/jonugos/crispr-screen-hygiene-case-study` (Submission Release: `https://github.com/jonugos/crispr-screen-hygiene-case-study/releases/tag/v1.2.0-plos-one-submission`; Human-Verified Benchmark Tag: `v1.1.0-case-study-submission`; Audit Baseline Tag: `v1.0.0-methods-audit`)

---

## Abstract

Automated sample-hygiene audits are increasingly used to prevent donor leakage and culture-format confounding in functional genomics, yet cell-line catalog annotations can fail when applied to multi-format screens. Under a Git-documented protocol freeze committed prior to external data download (`451ac838`, `SHA-256: 82c319a4`), we evaluated an unmodified repository-hygiene module (`W1`, `src/pipeline_hygiene.py`)—originally developed inside a DepMap `24Q4` audit to isolate a mislabeled `57`-model `"3D"` cohort—on an untouched dual-format lung adenocarcinoma benchmark (Han et al., *Nature* 2020, `PMC7368463`; `911` retested genes across `10` `2D` monolayer screens, `10` `3D` spheroid screens, `1` *in vivo* xenograft screen, and `15` derived summary columns). Standard core-50 NNMD quality control (`MOESM5` `H23` 2D `+1.12`, 3D `+0.85`; `MOESM7` mean `+0.53`) evaluates reagent essentiality separation, placing culture-format classification outside NNMD scope (`0/15` derived columns and `0/4` donor overlaps flagged). Unmodified `W1` rejected `0/15` derived summary columns across both unmapped and manually mapped runs; without a manual crosswalk, `W1` resolved only `A549`, catching `1/4` DepMap `Exploratory` donor overlaps (`A549` $\leftrightarrow$ `JHU-028`), matching `1/21` formats, and falsely excluding `10/10` (`100%`) valid `3D` spheroid screens. Adding a `10`-line cell-line map lifted overlap detection to `4/4` `Exploratory` donors (`10/21` `2D` matches), yet `W1` still excluded `10/10` valid `3D` spheroid screens because host lines carry `IsTraditional2D == True` in `Model.csv`. Revising the classifier to parse assay-level labels (`W2`, `src/methods_study/screen_hygiene_v2.py`) achieved `21/21` format accuracy, `15/15` derived-column rejection, `0/10` false exclusions, and recovered paired `TLN1` (`q = 0.0376`) and `NHEJ1` (`q = 0.0486`) shifts (`r = +0.2648, p = 4.41e-16` with *in vivo* gain) on the same benchmark used to refine `W2`. Alongside reconciled DepMap `24Q4` (`1,103` models) and Sanger `3D` organoid (`N = 155`) audits keeping `C2`/`C3` closed and `C4` held, these results show why format checks must interrogate screen-level assay metadata rather than cell-line derivation history.

---

## Introduction

Large-scale pooled CRISPR-Cas9 functional genomics repositories now aggregate screens spanning traditional two-dimensional (`2D`) plastic monolayers, three-dimensional (`3D`) spheroids or tumour-derived organoids, and *in vivo* xenografts, often derived from the same patients or parental cell lines [1–3]. Without programmatic hygiene gates checking donor identity and assay growth format, multi-cohort validation studies risk evaluating non-independent derivative cell lines across ostensibly separate cohorts or pooling biologically distinct `2D` and `3D` screening contexts [4–7].

During an internal cancer-dependency discovery audit across DepMap `24Q4` [4] and Wellcome Sanger Project SCORE [5], our original metadata-hygiene module (`W1`, [`src/pipeline_hygiene.py`](../src/pipeline_hygiene.py)) detected two hidden failure modes inside our own discovery pipeline: (i) a `57`-model `"3D"` confirmatory cohort actually contained `0` genuine 3D organoids (`53` `Mixed` and `4` `Unknown` two-dimensional-suspension [`2DS`] lines), and (ii) `4` Sanger cell lines shared donor origins with Broad cohorts (`252 -> 240` strictly disjoint models after deduplication alongside `16` dropped `2DS` models). However, an internal post-hoc fix risks overfitting the schema conventions of its training project. Before treating any hygiene workflow as reliable beyond that codebase, we asked two questions under an external evaluation rule: first, whether standard screen essentiality quality control (null-normalized mean difference, `NNMD`) already detects format mixing and donor overlaps; and second, whether unmodified `W1` transfers accurately to an untouched external multi-format CRISPR screen study where identical parental cell lines were screened across both `2D` and `3D` formats.

Because unmodified `W1` failed our prespecified `<= 5%` false-exclusion criterion on the external benchmark—rejecting `10/10` (`100%`) genuine `3D` spheroid screens—and because our revised screen-level prototype (`W2`) has been tuned and evaluated only on that same benchmark, we report this work explicitly as a **reproducibility case study with a prespecified benchmark** rather than an out-of-sample software validation paper. To ensure full auditability, we preserve the complete worked-example record for three internal synthetic-lethality candidates (`C2`, `C3`, `C4`) [8–10], mark all claims that remain closed (`NO-GO`) or held, and distinguish results recomputed directly from public raw downloads from results assembled from git-committed upstream audit tables.

---

## Materials and Methods

### Study design and Git-documented pre-download protocol freeze

No clinical trial, prospective animal work, or human subject recruitment was conducted; all analyses use publicly accessible de-identified functional genomics, transcriptomics, and clinical-genomic datasets. Prior to downloading any supplementary file from the external evaluation study (`han_files_downloaded_before_freeze = false`), commit `451ac83894d0aa63f54d90b061bad422d5db258b` froze [`manifests/frozen_external_benchmark_protocol.json`](../manifests/frozen_external_benchmark_protocol.json) (`SHA-256: 82c319a45385beae1731c508329256eb7af57500b5e177a9cae21babd781df3d`; verified in git history by [`reproduce_methods_study.py`](../reproduce_methods_study.py)) as `S1 File`. Under the prespecified decision rule in `S1 File`, unmodified `W1` (`src/pipeline_hygiene.py`) could support a general methods claim only if it achieved `>= 0.90` format classification accuracy across `21` raw screens, `<= 0.05` false exclusion of valid `2D`/`3D` screens, and `100%` (`4/4`) `Exploratory_Broad2D` donor-overlap detection; otherwise the prespecified fallback mandated a narrower **reproducibility case study with a prespecified benchmark** (`RECOMMEND_NARROWER_REPRODUCIBILITY_CASE_STUDY`).

We also audited timing provenance across all five historical and benchmark protocols in [`results/methods_study/protocol_timing_audit.csv`](../results/methods_study/protocol_timing_audit.csv) (`S5 Table`). Archived Phase B–G operational logs ([`docs/00_research_operating_log.md`](../docs/00_research_operating_log.md), [`docs/02_candidate_hypotheses_catalogue_108.md`](../docs/02_candidate_hypotheses_catalogue_108.md), [`docs/03_leading_five_novelty_and_evidence.md`](../docs/03_leading_five_novelty_and_evidence.md), and [`docs/10_negative_findings_and_rejected_hypotheses.md`](../docs/10_negative_findings_and_rejected_hypotheses.md)) used informal internal `"pre-registered"` phrasing without external registry entries or pre-data git commits; we reclassify those historical analyses accurately here as retrospective post-exploratory confirmations or internal pre-evaluation filesystem-checksum locks (`C4` unused cohort lock `726a898e`, `C3` lock `6538c379`), reserving Git-verifiable pre-download freeze status strictly for commit `451ac838`.

### Prespecified external benchmark (`Han et al., Nature 2020, PMC7368463`)

The external evaluation target is Han et al. (*Nature* 2020; `PMC7368463`, DOI `10.1038/s41586-020-2099-x`) [1], using three publicly downloadable Springer Nature Electronic Supplementary Material files verified automatically by [`scripts/fetch_public_inputs.py`](../scripts/fetch_public_inputs.py): `MOESM4` (`50` curated core-essential reference genes, `9,795` bytes), `MOESM5` (genome-wide `H23` `2D` and `3D` screens for reagent QC reference, `910,548` bytes), and `MOESM7` (`41586_2020_2099_MOESM7_ESM.xlsx`, sheet `batch-retest result`, `473,047` bytes). Sheet `batch-retest result` contains `911` batch-retested genes across `36` numeric columns:
- **`21` individual raw screens:** `10` `2D` monolayer screens (`*_2d`), `10` `3D` spheroid screens (`*_3d`), and `1` *in vivo* xenograft screen (`h23_invivo`) across `10` lung adenocarcinoma (LUAD) donor cell lines (`h1437`, `h1568`, `h1650`, `h1792`, `h1975`, `h2009`, `h23`, `h322`, `h358`, `a549`), generating `11` within-study repeated-donor screens (`21 - 10 = 11`).
- **`15` derived summary or contrast columns:** `all_2d_avg`, `all_3d_avg`, `all_3d/2d_avg`, `10` per-line `*_3dto2d` columns, `h23_2d_to_invivo`, and `h23_3d_to_invivo`.
- **Cross-study donor overlaps with DepMap `24Q4`:** Crosswalk inspection in `S1 File` prior to download confirmed that all `10` parental lines map to `Model.csv` entries annotated `GrowthPattern == "Adherent"` (`IsTraditional2D == True`), including `4` donors overlapping DepMap `Exploratory_Broad2D` (`ACH-000496`/`NCIH1792`, `ACH-000589`/`NCIH1437`, `ACH-000886`/`NCIH2009`, and `ACH-000681`/`A549` sharing `PatientID == PT-cqv92I` with `ACH-002337`/`JHU-028` and `ACH-003012`/`A549_CRAF_KD`), `1` `Holdout_Broad2D` donor (`ACH-000837`/`NCIH322`), and `5` `Confirm_Sanger_StrictDisjoint` donors.

### Evaluated workflows and statistical methods

Five workflows were evaluated in [`src/methods_study/03_run_external_benchmark_han2020.py`](../src/methods_study/03_run_external_benchmark_han2020.py):
1. **`Standard_Screen_QC` (`Core-50 NNMD`):** Computes null-normalized mean difference contrasting the `50` `MOESM4` core-essential genes against the remaining tested genes across `MOESM5` (`H23` 2D/3D) and `MOESM7` (`21` raw screens) without inspecting sample provenance or format fields. Because NNMD quantifies reagent separation rather than assay metadata, growth-format classification is categorized as **outside the scope of NNMD QC** (`N/A`).
2. **`W0_Original_PreAudit`:** Negative-filter heuristic inferring `"3D"` only when `Model.csv` `GrowthPattern` is neither `Adherent` nor `Suspension`, without cross-study alias harmonization or derived-column filtering.
3. **`W1_Audit_v1_Unmodified_RawString`:** Exact unmodified `src/pipeline_hygiene.py` (`verify_screen_growth_format` and `build_donor_derivative_components`) run directly on raw `MOESM7` column identifiers without manual cell-line crosswalks.
4. **`W1_Audit_v1_Unmodified_MappedID`:** Identical unmodified `W1` (`src/pipeline_hygiene.py`) supplied with the pre-specified `10`-line `han_short_to_depmap_id` dictionary linking `h1437`..`a549` to DepMap `ACH-*` identifiers.
5. **`W2_Refined_ScreenLevel` (`src/methods_study/screen_hygiene_v2.py`):** Post-benchmark prototype separating screen-level assay suffix parsing (`_2d`, `_3d`, `_invivo`, regex `DERIVED_TOKEN_RE` for summary/contrast columns) from cell-line origin (`Model.csv`), adding `H#### <-> NCIH####` token normalization and connected-component donor deduplication. Performance on **Han et al.** reflects **same-benchmark in-sample refinement** and does not constitute out-of-sample validation.

Proportions receive Wilson 95% confidence intervals (`HC-17`, `HC-18`), correlations receive Fisher-$z$ 95% confidence intervals (`HC-11`, `HC-19`), downstream `2D`-vs-`3D` dependency shifts across `911` genes use donor-paired two-sided *t*-tests (`df = 9` across all `10` donors; `df = 5` excluding `4` `Exploratory` donors) with Benjamini–Hochberg false discovery rate (`FDR < 0.05`) versus naive unpaired *t*-tests (`n = 10 vs 10`), and out-of-line biological relevance correlates the `9`-line `3D - 2D` difference (excluding `h23`) against held-out `h23_invivo - h23_2d` essentiality gain. Worked-example models in `src/methods_study/01_reconcile_record_and_evidence.py`, `src/03_confirmatory_functional.py`, and `src/go_nogo_audit/04_run_c3_and_c2_audit.py` use HC3 heteroskedasticity-consistent ordinary least squares (`stats_utils.py`), Huber iteratively reweighted least squares (IRLS), DerSimonian–Laird random-effects meta-analysis, and `2,000`-iteration donor-cluster bootstraps (`All2D` sensitivity comparing `N = 1,045` vs `N = 1,086`, `S6 Table`).

### Internal worked-example cohorts, measurement definitions, and access audit

The worked example reconciles `1,103` paired DepMap `24Q4` cancer models (`Broad` Avana and `Sanger` KY [4,5]), Wellcome Sanger Cell Model Passports (CMP) `U1` (`59` unused `2D` lines queried via live JSON:API), Wellcome Sanger authentic `3D` tumour-derived organoids (`U2`: `161` paired CRISPR/RNA-seq/CNV models collapsing to `155` unique donors across Large Intestine `N = 81`, Esophagus `N = 58`, Ovary `N = 9`, Pancreas `N = 4`, Stomach `N = 3`, median NNMD `4.39` IQR `[3.16, 5.20]` [6]), unused `DEMETER2` RNAi (`106` planned models reconciling as `96` primary + `1` missing `FDPS` dependency + `9` missing `OmicsCNGene` row, plus `105`-model sensitivity [11]), `TCGA` PanCanAtlas, and `MSK-IMPACT 50K` [12]. For `C2` (`HLA-LOH` / `6p21.3` $\to$ `TUBB4B`), DepMap `Loss_HLA` is explicitly defined as continuous total copy-number loss `-mean(OmicsCNGene['HLA-A','HLA-B','HLA-C'])` (which cannot distinguish copy-neutral or allele-specific HLA loss of heterozygosity [13]), `Sanger 3D` CNV calls (`data_CNV-genes_ALL-organoids.csv`) record binary homozygous deep deletions (`HLA-A_del`, `HLA-B_del`), and `MSK-IMPACT 50K` uses `FACETS` allele-specific minor copy number (`mcn == 0`, `25.35%`) without paired `TUBB4B` CRISPR screens. Automated non-browser HTTPS requests to `DepMap 26Q3` portal download endpoints returned an nginx HTTP `403` / browser verification wall (`authentic_organoid_coverage_and_blockers.json`) and were documented as blocked without bypass. All `47` dataset entries, byte sizes, `SHA-256` checksums, public URLs, and licenses are indexed in [`manifests/data_manifest_sha256.csv`](../manifests/data_manifest_sha256.csv) (`S2 File`).

### Use of artificial intelligence tools, simulated adversarial review, and human verification

In accordance with *PLOS One* policies on artificial intelligence tools and editorial transparency [14,15], no AI system is listed as an author, and all AI contributions and human verification steps are disclosed below:

1. **AI tools and execution environment:** Google Antigravity (an agentic research and software engineering environment) powered by Google DeepMind Gemini language models (including multi-agent `run_workflow` critiques) operated alongside deterministic Python `3.13.11` (`uv 0.10.2`, `125` locked packages in `uv.lock`) analytical scripts.
2. **AI-assisted roles across the project lifecycle:**
   - *Exploratory hypothesis triage and literature search:* Screening `108` candidate dependency hypotheses across DepMap `24Q4` (`212` exploratory pair-cohort tests rejected) and querying Europe PMC, ClinicalTrials.gov, Open Targets, and Reactome APIs.
   - *Simulated 7-persona adversarial review (Phase G):* [`results/adversarial/reviewer_critiques.json`](../results/adversarial/reviewer_critiques.json) generated structured adversarial critiques from **7 simulated AI reviewer personas** (Molecular Oncologist, Computational Biologist, Cancer Immunologist, Biostatistician, Causal Inference Specialist, Translational Medicine Researcher, and Sceptical High-Impact Journal Editor). Throughout the repository and this manuscript, these critiques are explicitly labeled as **simulated** internal stress-tests and not human peer review.
   - *Code implementation and packaging:* Drafting pipeline, Go/No-Go audit, **Han et al.** benchmark, public data fetcher (`scripts/fetch_public_inputs.py`), visualization (`05_plot_methods_figure.py`), *PLOS One* packaging (`07_package_plos_one_submission.py`), and integrity verification scripts.
   - *Manuscript and documentation drafting:* Generating and formatting initial text, tables, cover letter, and reproduction guides under human supervision.
3. **Human author oversight, error catches, and independent reproduction:**
   - *Independent verification of public baseline models and prior art (`C4`, `C3`, `C2`):* The human author queried the public `AchillesSummary.csv` benchmark (`Figshare 25843450`) to confirm that `HMGCS1` already ranked first across `6/6` `FDPS` prediction models and that reported `r = 0.390–0.433` values reflect whole-model performance rather than univariable novelty; retrieved published prior art documenting `UROD` porphyrin overdrive (`PMC11035860` [8]) and `TUBB–TUBB4B` paralog buffering (`PMC12803112` [9]); and directed keeping `C4` on hold while closing `C2` and `C3` (`NO-GO`).
   - *Cross-report auditing and methodological corrections:* The human author audited earlier AI-generated drafts against underlying outputs to catch and require correction of four critical discrepancies prior to submission: (i) removing a stale `C4` statement claiming authentic 3D data were absent once `N = 155` Sanger organoid results were available while separating that cohort from the `DepMap 26Q3` portal blocker; (ii) checking `v1.0.0-methods-audit` prose against `external_benchmark_workflow_comparison.csv` to correct a false `15/15` credit into **`0/15`** derived-column rejection for unmodified `W1` and separate **`1/4`** raw-name from **`4/4`** manually mapped `Exploratory` donor-overlap counts; (iii) demarcating `NNMD` essentiality QC as out-of-scope for format classification and scoping `W2`'s `21/21` accuracy strictly as same-benchmark refinement; and (iv) replacing placeholder repository URLs and overclaimed registration phrasing with a verified public GitHub release link and accurate protocol-freeze terminology.
   - *Independent clean-clone benchmark reproduction by the human author:* On a fresh checkout of `v1.1.0-case-study-submission` with zero local cache, the human author independently downloaded all `7` documented **Han et al.** benchmark inputs (`MOESM4`, `MOESM5`, `MOESM7`, `Model.csv`, `ng3d_model_metadata.csv`, `CRISPRScreenMap.csv`, `AchillesScreenQCReport.csv`), executed `reproduce_methods_study.py --fetch-inputs --fetch-scope benchmark-only --clean-output`, and verified line-for-line reproduction of `external_benchmark_workflow_comparison.csv`. Full `~2.53 GB` `--fetch-scope headline-all` reproduction (`HC-01`, `HC-11`) is documented in the automated project log, whereas `HC-02`–`HC-10` and `HC-12`–`HC-16` read git-committed upstream result tables audited by automated verification scripts.

---

## Results

### Prespecified external benchmark exposes format-classification failure and NNMD scope limits (`Han et al., PMC7368463`)

Evaluating `MOESM4`, `MOESM5`, and `MOESM7` against [`src/methods_study/03_run_external_benchmark_han2020.py`](../src/methods_study/03_run_external_benchmark_han2020.py) establishes five sharp operational distinctions ([`external_benchmark_workflow_comparison.csv`](../results/methods_study/external_benchmark_workflow_comparison.csv), `Table 1`, `Fig 1A`):

| Workflow Tested | Format Classification Scope | Raw `21` Format Match | Derived `15` Cols Rejected | Valid `3D` Falsely Excluded | `11` Repeat Donor Screens Caught | `4` `Exploratory` Overlaps Caught | Benchmark Status |
|---|---|---:|---:|---:|---:|---:|---|
| `Standard_Screen_QC` (`Core-50 NNMD`) | **N/A (outside NNMD QC scope)** | **N/A** | `0/15` | `0/10` | `0/11` | `0/4` | Reagent QC only (`MOESM5` 2D `+1.12`, 3D `+0.85`; `MOESM7` mean `+0.53`) |
| `W0_Original_PreAudit` (`Model.csv` negative filter) | In scope (model history) | `10/21` (`47.6%`) | `0/15` | `0/10` (mislabeled `2D`) | `0/11` | `0/4` | Pools `10` `2D` + `10` `3D` into `"2D"`, erasing `2D`-vs-`3D` contrast |
| `W1_Audit_v1_Unmodified_RawString` (`src/pipeline_hygiene.py`, unmapped) | In scope (model history, raw) | **`1/21` (`4.8%`, `a549_2d`)** | **`0/15`** | **`10/10` (`100%`)** | **`1/11`** | **`1/4`** (`A549<->JHU-028`) | Pre-frozen (`451ac838`); fails format (`1/21`) & overlap (`1/4`) gates |
| `W1_Audit_v1_Unmodified_MappedID` (`src/pipeline_hygiene.py` + 10-line map) | In scope (model history, mapped) | **`10/21` (`47.6%`)** | **`0/15`** | **`10/10` (`100%`)** | **`11/11`** | **`4/4`** | Pre-frozen (`451ac838`); catches overlaps **but fails `<= 5%` 3D gate** |
| `W2_Refined_ScreenLevel` (`src/methods_study/screen_hygiene_v2.py`) | In scope (screen suffixes) | `21/21` (`100.0%`) | `15/15` | `0/10` (`0%`) | `11/11` | `4/4` | **Same-benchmark refinement** (not out-of-sample validated) |

Three reconciled benchmark findings stand out (`S2 Table`, `S3 Table`):
1. **Standard essentiality QC sits outside format and overlap classification (`Standard_Screen_QC`):** Across `MOESM5` (`H23` 2D NNMD `+1.12`, 3D NNMD `+0.85`) and `MOESM7` (`21` raw screens mean NNMD `+0.53`), core-50 NNMD confirms clean positive/negative guide separation regardless of culture format or duplicate donor sampling. Treating high reagent NNMD as proxy validation leaves `0/15` derived summary columns and `0/4` donor overlaps flagged.
2. **`0/15` (not `15/15`) derived-column rejection for unmodified `W1`:** Because `src/pipeline_hygiene.py` operates strictly on row-level `ModelID` tables without inspecting numeric column headers, neither unmapped (`W1_RawString`) nor manually mapped (`W1_MappedID`) `W1` rejects any of the `15` pre-computed contrast columns (`0/15`). All `15/15` summary-column rejections come from `W2`'s post-benchmark `DERIVED_TOKEN_RE` rule.
3. **Unmapped `1/4` vs manually mapped `4/4` donor-overlap detection and `10/10` false 3D exclusion (`HC-17`, `HC-18`):** Because `MOESM7` names lines as `h1437`, `h1792`, `h2009`, etc., whereas DepMap uses `NCIH1437`, `NCIH1792`, `NCIH2009`, raw-string `W1` resolves only `"A549"`, detecting `1/4` `Exploratory` overlaps (`A549` $\leftrightarrow$ `PT-cqv92I` $\leftrightarrow$ `JHU-028`), matching `1/21` screens (`a549_2d`; `0/21` if strict `ACH-*` IDs are required), and falsely excluding `10/10` valid `3D` spheroids (Wilson 95% CI `[0.7225, 1.0000]`). Supplying the `10`-line manual ID map recovers `4/4` `Exploratory` overlaps (`10/10` DepMap, `11/11` repeats), yet `W1` **still falsely excludes `10/10` (`100%`) valid `3D` spheroid screens** solely because all `10` host lines carry `IsTraditional2D == True` in `Model.csv`.

![Fig 1: Screen-format failure on Han et al. (PMC7368463), downstream 2D-vs-3D recovery, and reconciled worked-example audit](../figures/fig_methods_audit_and_external_benchmark.png)

### Downstream impact on 2D-vs-3D biological contrast recovery (`MOESM7`, `911` genes)

Misclassifying screen format directly alters downstream biological discovery (`Table 2`, `Fig 1B`, [`external_benchmark_downstream_impact.csv`](../results/methods_study/external_benchmark_downstream_impact.csv), `S4 Table`):

| Analytical / Hygiene Strategy | Valid `3D` Screens Retained | Bidirectional `FDR < 0.05` Hits (`911` Genes) | `3D`-Selective Nominal Hits (`p < 0.05`) | Mechanistic / Biological Effect |
|---|---:|---:|---:|---|
| `W0_Original_PreAudit` (`Model.csv` filter) | `0` | `0` | `0` | Pools `20` `2D`+`3D` screens into `"2D"`, erasing `3D` biology |
| `W1_Audit_v1_Unmodified` (`IsTraditional2D` gate) | `0` | `0` | `0` | Excludes all `10/10` valid `3D` spheroid screens |
| `Naive_Unpaired_2D_vs_3D` (`n = 10` vs `n = 10`) | `10` | `0` | `2` | Ignores donor pairing; misses both genome-wide FDR hits |
| `W2_Refined_DonorPaired_All10` (`df = 9`, same-benchmark) | `10` | **`2`** (`TLN1`, `NHEJ1`) | **`9`** | `9`-line `3D-2D` shift predicts `h23_invivo` gain (`r = +0.2648`, `p = 4.41e-16`) |
| `W2_Refined_ExploratoryDisjointOnly` (`df = 5`) | `6` | `0` | `8` | Removes `4` `Exploratory`-overlapping donors (`10 -> 6`), preventing leakage |

Under `W2`'s screen-level suffix parsing paired with donor-matched modeling (`df = 9`), `MOESM7` recovers both bidirectional `FDR < 0.05` `2D`-vs-`3D` shifts—`TLN1` (`Delta = +4.61`, `p = 4.13e-5`, `q = 0.0376`) and `NHEJ1` (`Delta = +2.38`, `p = 1.07e-4`, `q = 0.0486`)—along with `9` nominal `3D`-selective hits, and the `9`-line mean `3D - 2D` difference predicts held-out `h23_invivo - h23_2d` dependency gain across `911` genes (`r = +0.2648`, Fisher-$z$ 95% CI `[+0.2033, +0.3242]`, `p = 4.41e-16`, `HC-19`). Restricting `W2` strictly to the `6` `Exploratory`-disjoint LUAD donors (`df = 5`) preserves `8` nominal `3D`-selective hits (`0` at `FDR < 0.05`), illustrating why donor overlap checks must remain explicit without deleting legitimate assay formats. Again, `W2`'s `21/21` accuracy and `15/15` derived-column rejection reflect **same-benchmark refinement on Han et al.** and require fresh multi-format evaluation out of sample.

### Reconciled DepMap `24Q4` and Sanger `3D` worked example (`C2`/`C3` closed, `C4` on hold)

Applying exact deduplication and protocol-timing classification to our motivating DepMap `24Q4` and Wellcome Sanger discovery audit reconciles every previously discordant count (`HC-01`–`HC-16`, `Table 3`, `Fig 1C–D`):

| Cohort / Protocol Scope | Reconciled Accounting & Timing Classification | Key Quantitative Findings (`N`, Estimate, 95% CI, *p*) | Audited Disposition |
|---|---|---|---|
| **DepMap `24Q4` Partition (`HC-01`)** | `1,103 = 567` `Exploratory` + `238` `Holdout` + `240` `Sanger_StrictDisjoint` + `41` `Mixed/Unknown 2DS` + `17` duplicate drops (`1,045 + 41 = 1,086`); `6/6` zero-overlap checks pass (`0` authentic 3D lines in `24Q4`) | `All2D` `1,045` vs `1,086` yield near-identical `20`-model sensitivity estimates (`C3`: `-0.0987`, `p = 1.89e-11` vs `-0.0960`, `p = 3.48e-11`; `C4`: `-0.1181`, `p = 9.99e-14` vs `-0.1149`, `p = 1.27e-13`; `S6 Table`) | Exact count conservation verified (`0` leakage) |
| **Mislabeled `57` `"3D"` Cohort (`HC-02`, `HC-03`)** | Retrospective / post-exploratory (`S5 Table`; `212` exploratory pairs rejected; `C1` `PRKAR1A` 3D `p = 0.5145`; `C5` `ALG1->MPDU1` `Sanger240 p = 0.924`; `7 simulated AI personas` in Phase G) | Legacy `57`-line `"3D"` (`p = 0.0127`) contained `0` organoids; reclassified disjoint `2DS` (`N = 41`) is null for `C4` (`M2 = -0.1223 [-0.3469, +0.1023], p = 0.2757`). Disjoint `2D ValOnly3 RE p = 1.07e-8` (`AchillesSummary` `HMGCS1` #1 in `6/6`, whole-model `r = 0.390–0.433`) | `57` `"3D"` retracted; `C4` held; `C1`/`C5` rejected |
| **`C4` Unused `U1` / `DEMETER2` / Sanger `3D` (`HC-04`–`HC-06`)** | Internal host checksum (`726a898e`, unverifiable on fresh clone) for `U1`/`DEMETER2`; retrospective check for Sanger `3D` (`N = 155`, separate from blocked `DepMap 26Q3` HTTP `403`) | `U1` (`N = 59`): marginal `-0.0934` (`p = 0.0302`), `|MVA20 -0.0453 [-0.1557, +0.0651], p = 0.4133`. `DEMETER2` (`106 -> 96`, `+1 + 9`): `|MVA20 +0.0063, p = 0.897` (`N = 105 -0.0143, p = 0.753`). Sanger `3D` (`N = 155`): marginal `-0.1075 [-0.2684, +0.0535], p = 0.1891`; `|MVA20 -0.2140 [-0.5092, +0.0811], p = 0.1539` | **`C4` ON HOLD** (`S2 Fig`) |
| **`C3`: `ALAS1 -> UROD` (`HC-07`–`HC-11`)** | Internal host checksum (`6538c379`, unverifiable on fresh clone) in `U1`/`U2`; observational comparison for `ALAS1–Heme6` | Retro `2D` (`Sanger240 beta = -0.1411, p = 0.0370`). Fails prespecified `|Heme6` gate in `U1` (`N = 59, -0.0650 [-0.4854, +0.3554], p = 0.7573`, OOS `RMSE -1.01% [-3.17%, +1.18%], p = 0.347`) and `U2` (`N = 155, +0.0597 [-0.1263, +0.2457], p = 0.5270`, OOS `RMSE +0.48% [-1.68%, +2.86%], p = 0.629`; combined RE `+0.0387 [-0.1295, +0.2069] SD, p = 0.6521`). Sanger `3D` GI `r(ALAS1, Heme6) = 0.7090` vs `All2D` GI `0.1409` (`p = 2.20e-8`, `0` same-donor pairs, `S7 Table`) | **`C3` CLOSED (`NO-GO`)** (`S1 Fig`) |
| **`C2`: `HLA-LOH / 6p21.3 -> TUBB4B` (`HC-12`–`HC-14`)** | Retrospective multi-cohort genetic and clinical identifiability audit | Disjoint `2D ValOnly3 RE p = 2.46e-9`; `TCGA HLA-A/TUBB r = 0.9258`; `MSK-50K 25.35%` FACETS LOH (no `TUBB4B` CRISPR). Conditional on `TUBB_CN + 6p_Flank_CN`, continuous total-CN `Loss_HLA` collapses (`Holdout M4 +0.0825 [-0.0478, +0.2129], p = 0.2134`; `Sanger240 +0.0064, p = 0.7165`). Sanger `3D` (`N = 155`) replicates known `Neg_TUBB_Expr` buffering (`-0.2198, p = 0.0118`) with `0/155` homozygous `HLA-A/B` deep deletions | **`C2` CLOSED (`NO-GO`)** (`S1 Fig`) |

Crucially, `C3`'s `95%` confidence intervals in `U1` (`[-0.4854, +0.3554] SD`), `U2` (`[-0.1263, +0.2457] SD`), and pooled `U1 + U2` (`[-0.1295, +0.2069] SD`) exclude large incremental effects (`< -0.130 SD`) while remaining compatible with zero or weak residual effects; similarly, `0/155` binary deep deletions in Sanger `3D` organoids cannot evaluate copy-neutral or allele-specific `HLA` LOH [13]. Both biological leads stay closed for independent experimental follow-up.

### Reproducibility boundary: public raw recomputation vs git-committed upstream outputs

A core editorial principle of this case study is distinguishing claims recomputed directly from fresh public downloads against claims read from pre-computed git-committed upstream tables (`Table 4`, complete `19`-claim ledger in `S1 Table`, public SHA-256 index in `S2 File`):

| Verification Tier | Claims Covered (`HC-01`–`HC-19`) | Provenance & Execution Record on Fresh Clean Checkout |
|---|---|---|
| **Tier 1A — Human & Automated Zero-Cache Public Recomputation** | `HC-17`, `HC-18`, `HC-19` (**Han et al.** `W0`, `W1` raw/mapped, `W2`, `Standard_Screen_QC`, `TLN1`/`NHEJ1` recovery) | Independently verified by human author on a clean clone of `v1.1.0-case-study-submission` fetching the `7` documented benchmark files (`--fetch-scope benchmark-only`) and confirmed line-for-line against `external_benchmark_workflow_comparison.csv`, and re-verified on `v1.2.0-plos-one-submission`. |
| **Tier 1B — Automated Zero-Cache Public Recomputation (`~2.53 GB`)** | `HC-01` (`DepMap 24Q4` `1,103` model partition, `1,045` vs `1,086` sensitivity) and `HC-11` (`ALAS1–Heme6` correlations across `14` slices) | Recomputed end-to-end from `16` fresh public downloads via `reproduce_methods_study.py --fetch-inputs --clean-output` in the automated project log (plus `cohort_lock_manifest.json` tracked in git); not separately re-run manually by the human author in `--fetch-scope benchmark-only` mode. |
| **Tier 2 — Git-Committed Upstream Audit Tables** | `HC-02`–`HC-10`, `HC-12`–`HC-16` (`C4`, `C3`, `C2`, `C1`, `C5` worked-example regressions, OOS bootstraps, `TCGA`, `MSK-50K`, `Sanger 3D`) | Assembled from committed CSV/JSON outputs in `results/`, `results/audit_c4/`, and `results/go_nogo_audit/` verified by the `09`, `05`, `07`, and `06` verifier suite; original host file `mtime` order for internal `C3`/`C4` SHA locks (`6538c379`, `726a898e`) is unverifiable from git history alone (`S5 Table`). |
| **Tier 3 — Explicitly Unverified / Blocked** | `W2` out-of-sample generalization; `DepMap 26Q3` NextGen `3D` matrices; allele-specific `HLA` LOH in `3D` organoids | `W2` tested in-sample only on **Han et al.**; `DepMap 26Q3` download endpoints return HTTP `403` verification wall; Sanger `3D` CNV calls omit allele-specific/copy-neutral `LOH`. |

---

## Discussion

This reproducibility case study demonstrates a subtle failure mode in automated computational pipelines: replacing naive workflows with strict rule-based audits does not guarantee correctness when audit predicates query the wrong metadata level. Specifically, cell-line origin descriptors such as `Model.csv` `GrowthPattern == "Adherent"` or `IsTraditional2D == True` track how a parental line was historically propagated in catalog databases, whereas whether a given CRISPR dataset was screened in `2D` monolayer, `3D` spheroid/organoid, or *in vivo* xenograft format is a **screen-level assay property**. Across **Han et al.** [1], conflating those two levels caused our original audit script (`W1`) to discard `100%` (`10/10`) of valid `3D` spheroid screens—completely blinding downstream analysis to biologically validated `TLN1` integrin/focal-adhesion and `NHEJ1` repair dependencies that selectively shifted between `2D` and `3D` culture and predicted held-out *in vivo* sensitivity (`r = +0.2648`).

Our findings also clarify three safeguards for functional genomics consortia and computational reproducibility reports:
1. **Treat reagent essentiality QC and sample/format hygiene as orthogonal checks:** High `NNMD` (`+0.53` to `+1.12` in `Han et al.`, `4.39` in Sanger `3D` organoids) measures sgRNA phenotype separation, not culture-format purity or donor independence. Repositories hosting dual-format datasets should publish screen-level `AssayCultureFormat` (`2D_Adherent`, `2D_Suspension`, `3D_Spheroid`, `3D_Organoid`, `InVivo_Xenograft`, `Derived_Summary`) alongside `ParentModelID` and `DonorPatientID`.
2. **Harmonize cell-line synonyms while preserving derived-column exclusion:** Exact identifier matching fails across common prefixes (`h1437` vs `NCIH1437`) and cryptic same-donor aliases (`A549` vs `JHU-028` via `PT-cqv92I`), dropping overlap recall from `4/4` to `1/4`, while numeric contrast matrices must be stripped by column-level inspection before statistical modeling.
3. **Separate in-sample pipeline fixes from external validation and disclose AI verification boundaries:** When an external pre-frozen benchmark falsifies an audit rule (`W1`), fixing the rule on that benchmark (`W2`) converts the study into a **same-benchmark refinement** unless and until evaluated on an independent multi-format test corpus. Similarly, reporting all simulated AI critiques clearly as internal checks and documenting exact human verification steps—both code/literature error catches and clean-clone re-execution—prevents misrepresenting automated pipelines as independent peer validation.

---

## Conclusions

Cell-line catalog annotations and reagent essentiality QC (`NNMD`) cannot substitute for screen-level assay-format verification and canonical donor deduplication in multi-format CRISPR screens. Because unmodified `W1` failed our prespecified external false-exclusion gate (`10/10` valid `3D` spheroid screens rejected in **Han et al.**) and `W2` remains refined in sample on that same dataset, we publish this work as a fully reproducible case study (`v1.2.0-plos-one-submission`), maintain `NO-GO` closure on worked-example leads `C2` and `C3`, keep `C4` on hold, and defer multi-dataset out-of-sample benchmarking of `W2` to dedicated future work.

---

## Declarations

### Data Availability Statement

All `47` public input files, exact byte sizes, `SHA-256` checksums, public acquisition URLs (`Figshare`, Springer Nature Open Access ESM, Wellcome Sanger Cell Model Passports), and license/redistribution terms are indexed in `S2 File` ([`manifests/data_manifest_sha256.csv`](../manifests/data_manifest_sha256.csv)) and [`submission/DATA_AND_CODE_AVAILABILITY.md`](DATA_AND_CODE_AVAILABILITY.md). Large third-party functional matrices (`~2.53 GB` for full headline reproduction) are fetched automatically on demand from authoritative public URLs via `scripts/fetch_public_inputs.py` rather than mirrored in git. Broad `DepMap 26Q3` NextGen matrices are inaccessible to non-browser automated HTTPS requests due to an HTTP `403` portal verification gate (`results/go_nogo_audit/authentic_organoid_coverage_and_blockers.json`). [AUTHOR CONFIRMATION REQUIRED: Confirm no proprietary or controlled-access data require repository/dbGaP registration beyond the public sources listed in S2 File.]

### Code Availability Statement

All analysis, benchmark, plotting, packaging, public data fetching (`scripts/fetch_public_inputs.py`), and automated verification scripts (`reproduce_methods_study.py`, `06_verify_methods_study.py`, `09_verify_all_deliverables.py`, `05_verify_audit.py`, `07_verify_go_nogo_audit.py`), plus `pyproject.toml` and `uv.lock`, are publicly available under open-source code at `https://github.com/jonugos/crispr-screen-hygiene-case-study` (Submission Release: `https://github.com/jonugos/crispr-screen-hygiene-case-study/releases/tag/v1.2.0-plos-one-submission`; Human-Verified Benchmark Tag: `https://github.com/jonugos/crispr-screen-hygiene-case-study/tree/v1.1.0-case-study-submission`; Audit Baseline Tag: `https://github.com/jonugos/crispr-screen-hygiene-case-study/tree/v1.0.0-methods-audit`). [AUTHOR CONFIRMATION REQUIRED: Confirm license choice in repository, e.g. MIT, if adding a top-level `LICENSE` file or Zenodo DOI archive snapshot before editorial production.]

### Funding Statement

[AUTHOR CONFIRMATION REQUIRED: Explicitly state all funding sources, grant numbers, or "The author(s) received no specific funding for this work."]

### Competing Interests Statement

[AUTHOR CONFIRMATION REQUIRED: Explicitly declare any financial/non-financial competing interests or "The author(s) have declared that no competing interests exist."]

### Author Contributions (CRediT)

[AUTHOR CONFIRMATION REQUIRED: Confirm exact CRediT roles (e.g., Conceptualization, Methodology, Validation, Formal Analysis, Investigation, Data Curation, Writing – Original Draft, Writing – Review & Editing) and whether any additional human contributors qualify for authorship.]

### Ethics Statement

Not applicable. This study analyzes exclusively publicly available, de-identified cancer cell-line, tumour-organoid, and clinical-genomic cohort summary/matrix datasets (`DepMap`, `Sanger CMP`, `Han et al. PMC7368463`, `TCGA`, `MSK-IMPACT 50K`) and involves no new human participants or animal experiments.

---

## References

1. Han K, Pierce SE, Li A, Spees K, Anderson GR, Seoane JA, et al. CRISPR screens in cancer spheroids identify 3D growth-specific vulnerabilities. Nature. 2020;580: 136–141. doi:10.1038/s41586-020-2099-x (`PMC7368463`, `PMID:32238925`).
2. Hart T, Tong AHY, Chan K, Van Leeuwen J, Seetharaman A, Aregger M, et al. Evaluation and design of genome-wide CRISPR/SpCas9 knockout screens. G3 (Bethesda). 2017;7: 2719–2727.
3. Pacini C, Dempster JM, Boyle I, Gonçalves E, Najgebauer H, Karakoc E, et al. Integrated cross-study datasets of genetic dependencies in cancer. Nat Commun. 2021;12: 1661.
4. Broad Institute DepMap Consortium. DepMap 24Q4 Public Release. Figshare Plus. 2024. doi:10.25452/figshare.plus.27993248.
5. Behan FM, Iorio F, Picco G, Gonçalves E, Beaver CM, Migliardi G, et al. Prioritization of cancer therapeutic targets using CRISPR-Cas9 screens. Nature. 2019;568: 511–516 (Project SCORE Chronos Figshare Article `14461980`).
6. Herranz-Ors C, et al. Tumour-derived 3D organoid CRISPR fitness biobank (`s41586-026-10830-y`). Nature / Wellcome Sanger Cell Model Passports (`Figshare 28339340` & `Organoids_fitness_scores_20260723.zip`). 2026.
7. Broad Institute NextGen 3D Pilot Metadata and Minipool Datasets. Figshare Article `29472362`.
8. Porphyrin overdrive and `UROD` dependency in cancer. `PMC11035860`. National Library of Medicine PMC.
9. `TUBB`–`TUBB4B` paralog buffering and microtubule dependency. `PMC12803112`. National Library of Medicine PMC.
10. Broad Institute DepMap Predictive Modeling Benchmark (`AchillesSummary.csv`: Expression vs genomics for predicting dependencies). Figshare Dataset `25843450`.
11. McFarland JM, Ho ZV, Kugener G, Dempster JM, Montgomery PG, Bryan JG, et al. Improved estimation of cancer dependencies from large-scale RNAi screens using model-based normalization and data integration (`DEMETER2`). Nat Commun. 2018;9: 4610 (`Figshare 13515395`).
12. Gao J, et al. / Memorial Sloan Kettering Cancer Center. `MSK-IMPACT 50K` (`msk_impact_50k_2026`) and `MSK-CHORD` (`msk_chord_2024`) via cBioPortal.
13. McGranahan N, Rosenthal R, Hiley CT, Rowan AJ, Watkins TBK, Wilson GA, et al. Allele-specific HLA loss and immune escape in lung cancer evolution. Cell. 2017;171: 1259–1271 (`PMC5720478`).
14. PLOS ONE. Ethical Publishing Practice: Artificial Intelligence Tools and Technologies. Available: `https://journals.plos.org/plosone/s/ethical-publishing-practice`.
15. PLOS ONE. Criteria for Publication. Available: `https://journals.plos.org/plosone/s/criteria-for-publication`.
16. Korsunsky I, Millard N, Fan J, Slowikowski K, Zhang F, Wei K, et al.; Broad Institute PRISM 24Q2 Repurposing (`Figshare DOI 10.6084/m9.figshare.25917643`).

---

## Supporting Information Captions

- **S1 Fig.** Worked-example Go/No-Go audit summary for `C3` (`ALAS1 -> UROD`) and `C2` (`HLA-LOH / 6p21.3 -> TUBB4B`) across `All2D`, `U1` (`N = 59` unused Sanger CMP), `U2` (`N = 155` authentic Sanger `3D` organoids), and `Holdout`/`Sanger240` conditional identifiability models (`submission/plos_one/S1_Fig_C3_C2_GoNoGo_Audit.tif`).
- **S2 Fig.** Worked-example cohort effect sizes for `C4` (`HMGCS1 -> FDPS`) across `Exploratory`, `Holdout`, `Sanger240`, legacy `57` vs reclassified `41` `2DS`, `U1` (`N = 59`), `DEMETER2` (`N = 96/105`), and authentic Sanger `3D` organoids (`N = 155`, `submission/plos_one/S2_Fig_C4_Cohort_Effect_Sizes.tif`).
- **S1 Table.** Complete `19`-row versioned headline claims ledger (`v1.2.0`) linking every claim (`HC-01`–`HC-19`) to its cohort, sample size, input file `SHA-256` digests, script, effect estimate, 95% confidence interval, prespecification category, and fresh-checkout reproduction status (`submission/plos_one/S1_Table_Headline_Claims_Master_v1_2.csv`).
- **S2 Table.** External **Han et al.** (`PMC7368463`) workflow comparison (`Standard_Screen_QC`, `W0`, `W1` raw-name, `W1` manually mapped, and same-benchmark `W2`; `submission/plos_one/S2_Table_External_Benchmark_Workflow_Comparison.csv`).
- **S3 Table.** Per-screen audit across all `36` numeric columns (`21` raw screens and `15` derived summary/contrast columns) in `MOESM7` (`submission/plos_one/S3_Table_External_Benchmark_Screen_Audit.csv`).
- **S4 Table.** Downstream differential recovery (`911` retested genes) and *in vivo* concordance under `W0`, `W1`, naive unpaired, donor-paired `W2` (`df = 9`), and `Exploratory`-disjoint `W2` (`df = 5`; `submission/plos_one/S4_Table_External_Benchmark_Downstream_Impact.csv`).
- **S5 Table.** Forensic protocol-timing and pre-evaluation verification audit across all five project protocols (`submission/plos_one/S5_Table_Protocol_Timing_Audit.csv`).
- **S6 Table.** Pooled `All2D` sensitivity regressions comparing `N = 1,045` vs `N = 1,086` (`+ 41` reclassified `2DS` models) across Broad-integrated and hybrid standalone Sanger matrices (`submission/plos_one/S6_Table_All2D_1045_vs_1086_Sensitivity.csv`).
- **S7 Table.** Between-cohort `ALAS1`–`Heme6` correlation comparison (`All2D` GI `N = 112` vs Sanger `3D` GI organoids `N = 142`, `0` same-donor pairs; `submission/plos_one/S7_Table_ALAS1_Heme6_Cohort_Comparison.csv`).
- **S1 File.** Git-committed pre-download external benchmark protocol freeze (`manifests/frozen_external_benchmark_protocol.json`, commit `451ac838`, `SHA-256: 82c319a4...`; `submission/plos_one/S1_File_Frozen_External_Benchmark_Protocol.json`).
- **S2 File.** Complete `47`-entry data provenance manifest indexing public acquisition URLs, exact byte sizes, `SHA-256` checksums, and license terms (`submission/plos_one/S2_File_Data_Manifest_SHA256.csv`).
