# Title Page

**Full Title:** Screen-level assay ontology and sample-linked metadata prevent bidirectional format confounding in multi-format CRISPR screens: A reproducibility case study with two prespecified benchmarks

**Short Title:** Screen-level assay hygiene across multi-format CRISPR benchmarks

**Article Type:** Research Article (*PLOS One* — Reproducibility case study with a prespecified benchmark; `B1` stopping verdict: `RECOMMEND_NARROWER_REPRODUCIBILITY_CASE_STUDY`, extended with `B2` and pre-download prospective `B3` validation)

**Worked-Example Lead Dispositions:** `C2` (`HLA-LOH` / `6p21.3` $\to$ `TUBB4B`) and `C3` (`ALAS1` $\to$ `UROD`) remain **CLOSED (`NO-GO`)**; `C4` (`HMGCS1` $\to$ `FDPS`) remains **ON HOLD**.

**Author:**  
João Rocha-Gomes<sup>1,*</sup>

**Affiliations:**  
<sup>1</sup> [AUTHOR CONFIRMATION REQUIRED: Confirm exact institutional affiliation(s), department, institution, city, postal code, and country — as well as whether any additional human co-authors should be added]

**Corresponding Author:**  
\* E-mail: `jonugos@gmail.com` [AUTHOR CONFIRMATION REQUIRED: Confirm preferred correspondence email, full institutional mailing address, and ORCID iD]

**Public Code & Release Repository:**  
`https://github.com/jonugos/crispr-screen-hygiene-case-study` (Submission Release: `https://github.com/jonugos/crispr-screen-hygiene-case-study/releases/tag/v2.0.0-plos-one-submission`; Prior *PLOS One* v1.2 Tag: `v1.2.0-plos-one-submission`; Human-Verified `B1` Tag: `v1.1.0-case-study-submission`; Baseline Tag: `v1.0.0-methods-audit`)

---

## Abstract

Pooled CRISPR-Cas9 repositories increasingly pair two-dimensional (`2D`) monolayers, three-dimensional (`3D`) spheroids/organoids, and *in vivo* xenografts from identical donors, creating dual hazards of non-independent validation and growth-format confounding. We evaluate screen-hygiene workflows across three multi-format studies (`114` screens/columns) alongside a reconciled DepMap `24Q4` (`1,103` models) and Wellcome Sanger `3D` organoid (`N = 155`) audit keeping `C2`/`C3` closed and `C4` held. On our first pre-download Git-frozen benchmark (`B1`: Han et al., `PMC7368463`, `911` genes), core-50 `NNMD` quality control sat outside format and overlap classification (`0/15` derived summary columns, `0/4` donor overlaps), while our unmodified audit classifier (`W1`, `src/pipeline_hygiene.py`) rejected `0/15` derived columns, caught `1/4` (`a549`) raw vs `4/4` manually mapped `Exploratory` donor overlaps, and falsely excluded `10/10` (`100%`) valid `3D` spheroid screens due to cell-line `IsTraditional2D == True` history. Revising suffix rules (`W2`, `screen_hygiene_v2.py`) achieved `21/21` accuracy and `15/15` derived rejection on that same benchmark, yet collapsed to `0/18` (`0.0%`) on a `2x2` `Plastic`-versus-`Dome` crossover (`B2`: Neiswender et al., `1,000` genes) and `0/60` (`0.0%`) out of sample. In `B2`, model-origin classification (`W0`) committed bidirectional errors (`7/18 = 38.9%`), inverting matched substrate shifts (`r = -0.115`) and fabricating `4` `FDR < 0.05` artifacts (`RPS4X`, serum-free `SQLE`). A dataset-agnostic ontology (`W3`, `screen_hygiene_v3.py`, `18/18` on `B2`) was then frozen in Git (`2daf627b`) strictly prior to downloading `B3` (Zimmerman et al., `PMC11885535`, `60` PDAC screens). Prospective untouched `W3` automatically resolved `5/5` DepMap donors and made `0/40` false-`2D` calls, yet abstained `60/60` on headers alone (blank `A1`, `InVitro1`, mouse host-sex `Male`/`Female`), recovering `60/60` (`100%`) and `17` `FDR < 0.05` genes (`AP2S1`, `AP2M1` `FDR = 5.46e-9`; `PTEN` `FDR = 9.76e-5`) only when linked via `W3`'s `sample_meta_map` to `MOESM4` metadata. Screening pipelines require explicit assay-format metadata alongside model IDs.

---

## Introduction

Large-scale pooled CRISPR-Cas9 functional genomics repositories now aggregate screens spanning traditional two-dimensional (`2D`) plastic monolayers, three-dimensional (`3D`) spheroids or tumour-derived organoids, and *in vivo* xenografts, often derived from the exact same human donors or parental cell lines [1–4]. Without automated metadata hygiene gates separating biological donor identity from assay culture environment, multi-cohort studies risk evaluating derivative lines from identical patients across supposedly independent cohorts or pooling incompatible screening substrates [5–8].

During an internal synthetic-lethality audit across DepMap `24Q4` [5] and Wellcome Sanger Project SCORE [6], our original metadata-hygiene module (`W1`, [`src/pipeline_hygiene.py`](../src/pipeline_hygiene.py)) caught two hidden pipeline flaws: (i) a `57`-model `"3D"` cohort actually comprised `53` `Mixed` and `4` `Unknown` two-dimensional-suspension (`2DS`) cell lines (`0` organoids), and (ii) `4` Sanger lines shared donors with Broad cohorts (`252 -> 240` strictly disjoint models alongside `16` dropped `2DS` lines). However, internal audit scripts risk encoding idiosyncrasies of a single repository (`Model.csv` `GrowthPattern`/`IsTraditional2D`). When we tested `W1` under a Git-frozen external benchmark protocol (`451ac838`, `B1`: Han et al., *Nature* 2020, `PMC7368463` [1]), `W1` falsely excluded `10/10` (`100%`) valid `3D` spheroid screens solely because their parental lung adenocarcinoma (LUAD) lines carry `IsTraditional2D == True`. Fixing that rule (`W2`, `screen_hygiene_v2.py`) solved `B1` (`21/21` format, `15/15` derived rejection) **on the same benchmark used to refine it**—leaving open whether rule-based screen parsers actually generalize out of sample (`v1.2.0` stopping boundary: `RECOMMEND_NARROWER_REPRODUCIBILITY_CASE_STUDY`).

Here, we retain all **reproducibility case study with a prespecified benchmark** governance boundaries from `v1.2.0`—including `NO-GO` closure on worked-example leads `C2` (`HLA-LOH`/`6p21.3 -> TUBB4B`) and `C3` (`ALAS1 -> UROD`) and holding `C4` (`HMGCS1 -> FDPS`)—and directly test out-of-sample generalization across **two additional multi-format CRISPR studies** totaling **`114` screens/columns**:
1. **`B2` (`Neiswender et al. / Broad NextGen 3D`, *Nature* 2026 [9]):** An `18`-screen `2 x 2` crossover plating both adherent (`Adh`) and organoid (`Org`) cell lines in `2D Plastic` versus `3D Matrigel Dome` and serum versus serum-free media (`1,000` genes), showing that `Han`-tuned `W2` collapses to **`0/18` (`0.0%`)** out of sample while model-origin classification (`W0`/`W1`) commits **bidirectional** `2D <-> 3D` errors that fabricate false-positive `3D` hits (`RPS4X`, serum-free `SQLE`).
2. **Pre-download Git-frozen prospective `B3` (`Zimmerman, DeGraw & Counter`, *Nat Commun* 2025, `PMC11885535` [10]):** After developing a general assay-ontology classifier (`W3`, [`src/methods_study/screen_hygiene_v3.py`](../src/methods_study/screen_hygiene_v3.py)) on `B1`+`B2` and freezing `W3` plus its prospective evaluation protocol in Git (`2daf627b`) **before downloading any `B3` data file**, we test untouched `W3` on `60` pancreatic ductal adenocarcinoma (PDAC) screens (`BXPC-3`, `PANC-1`, `MIAPACA-2`, `CFPAC-1`, `HPAF-II`) across *in vitro* culture and *in vivo* mouse xenografts. Leaving `W3` unmodified exposes exact real-world header-only limits (`60/60` abstention when headers use `InVitro1` and host sex `Male1..4`/`Female1..4`) alongside complete (`60/60`, `100%`) recovery of tumour-suppressor sign inversions (`AP2S1`, `AP2M1`, `PTEN`) when sample-level `MOESM4` metadata is supplied via `W3`'s pre-frozen `sample_meta_map` parameter.

---

## Materials and Methods

### Study design and dual Git-documented pre-download protocol freezes

No human recruitment, clinical intervention, or animal experiments were performed; all analyses use publicly accessible de-identified functional genomics, transcriptomics, and clinical-genomic datasets. Two sequential pre-download freezes are cryptographically verified in repository Git history (`S5 Table`):
1. **Freeze 1 (`451ac83894d0aa63f54d90b061bad422d5db258b`, `B1`):** Committed [`manifests/frozen_external_benchmark_protocol.json`](../manifests/frozen_external_benchmark_protocol.json) (`SHA-256: 82c319a45385beae1731c508329256eb7af57500b5e177a9cae21babd781df3d`, `S1 File`) strictly prior to downloading `Han et al.` `MOESM4`, `MOESM5`, and `MOESM7` (`han_files_downloaded_before_freeze = false`). Under `S1 File`'s decision rule, `W1` (`src/pipeline_hygiene.py`) failed the `<= 5%` false-exclusion gate (`10/10` valid `3D` excluded), triggering `RECOMMEND_NARROWER_REPRODUCIBILITY_CASE_STUDY`.
2. **Freeze 2 (`2daf627b420851bc2cb016acb3501f5cc343e551`, Prospective `B3`):** After observing `W2` collapse to `0/18` on `B2`, we authored [`src/methods_study/screen_hygiene_v3.py`](../src/methods_study/screen_hygiene_v3.py) (`W3`, verified `SHA-256: 80ed68aed1e7c534bec1bb96f7cb8a5e47234fbd21a8a367b15bfc31eda9137e`) and [`manifests/frozen_prospective_zimmerman2025_protocol.json`](../manifests/frozen_prospective_zimmerman2025_protocol.json) (`SHA-256: f931ab13273eaeefba05baf97217caa9e849a39f1299159719fa138e23679ea7`, `S2 File`) and committed both to Git strictly prior to downloading `Zimmerman et al.` `MOESM3`–`MOESM5` (`zimmerman_files_downloaded_before_freeze = false`). `W1`, `W2`, and `W3` remain **100% unmodified** in all evaluations (`06_verify_methods_study.py` asserts exact `W3` byte `SHA-256` immutability).

Historical worked-example audits (`C2`, `C3`, `C4`, `C1`, `C5`) retain retrospective/internal-checksum timing classifications in [`results/methods_study/protocol_timing_audit.csv`](../results/methods_study/protocol_timing_audit.csv) (`S5 Table`), reserving Git-verifiable pre-download freeze status strictly for commits `451ac838` and `2daf627b`.

### Three multi-format CRISPR screen benchmarks (`114` screens/columns)

1. **`B1`: Han et al. (*Nature* 2020, `PMC7368463` [1], `36` columns, `911` genes):** `MOESM4` (`50` core essentials), `MOESM5` (`H23` genome-wide 2D/3D QC reference), and `MOESM7` (`batch-retest result`): `10` `2D` (`*_2d`), `10` `3D` spheroid (`*_3d`), and `1` *in vivo* (`h23_invivo`) screens across `10` LUAD lines (`4` overlapping DepMap `Exploratory_Broad2D`, `1` `Holdout`, `5` `Sanger`; `A549 <-> PT-cqv92I <-> JHU-028`/`A549_CRAF_KD`; all `GrowthPattern == "Adherent"`, `IsTraditional2D == True`), plus `15` derived summary/contrast columns (`all_2d_avg`, `all_3d_avg`, `all_3d/2d_avg`, `10` `*_3dto2d`, `h23_2d_to_invivo`, `h23_3d_to_invivo`).
2. **`B2`: Neiswender et al. (*Nature* 2026 / NextGen 3D [9], `ng3d_minipool_chronos.csv`, `18` screens, `1,000` genes):** A `2 x 2` crossover screening `4` traditional `Adh` lines (`0048`/`TOV-112D`, `0108`/`KP-3`, `0178`/`Hs 766T` in `Exploratory`, `1418`/`UWB1.289`; `10` screens: `3` `Plastic` + `7` `Dome`) and `3` `Org` organoid lines (`2958`, `3040`, `3052`; `8` screens: `4` `Plastic` + `4` `Dome`) across serum-containing (`Serum`) and serum-free (`SF`) media (`7` donor+media-matched `Plastic`/`Dome` pairs; serum summary `ng3d_minipool_serum_tests.csv`).
3. **`B3`: Prospective Zimmerman, DeGraw & Counter (*Nat Commun* 2025, `PMC11885535` [10], `60` screens, `132` rows):** `MOESM3` (`112` PtdIns targets + `50` `+` / `50` `-` sgRNA controls), `MOESM4` (`TimePt/tumor` primer/sample metadata contrasting `Init`/`Fin` *in vitro* vs `Male`/`Female` xenograft tumours), and `MOESM5` (`ScaledGeneTargetAvg`: `20` *in vitro* replicates `<LINE> InVitro1..4` and `40` mouse xenograft tumours `<LINE> Male1..4`/`Female1..4`) across `5` PDAC DepMap `Adherent` lines (`CFPAC-1`=`ACH-000138` and `PANC-1`=`ACH-000164` in `Holdout`; `HPAF-II`=`ACH-000094`, `BxPC-3`=`ACH-000535`, `MIA PaCa-2`=`ACH-000601` in `Sanger_Strict`; `10` non-targeting `Control` rows disambiguated alongside `10` ribosomal positive-control genes `sgRPL/sgRPS` and `112` targets).

### Workflows, statistical methods, and worked-example reconciliation

Six workflows are compared in [`03_run_external_benchmark_han2020.py`](../src/methods_study/03_run_external_benchmark_han2020.py) and [`08_run_multicohort_benchmark.py`](../src/methods_study/08_run_multicohort_benchmark.py):
- `Standard_Screen_QC`: Core essential vs background `NNMD`/`SSMD` reagent QC (growth-format classification outside scope).
- `W0_Original_PreAudit`: Model-level negative filter (`Model.csv` `GrowthPattern` non-`Adherent/Suspension`, raw label overlap).
- `W1_Audit_v1_Unmodified_RawString` & `W1_Audit_v1_Unmodified_MappedID`: Unmodified [`src/pipeline_hygiene.py`](../src/pipeline_hygiene.py) (`IsTraditional2D`/`IsNextGen` gates + connected components) with raw strings vs manual ID maps.
- `W2_Refined_ScreenLevel` ([`screen_hygiene_v2.py`](../src/methods_study/screen_hygiene_v2.py)): `Han`-tuned suffix/contrast prototype (`_2d`/`_3d`/`_invivo`, `H#### <-> NCIH####`).
- `W3_PreFrozen_HeaderOnly` & `W3_PreFrozen_WithSampleMeta` ([`screen_hygiene_v3.py`](../src/methods_study/screen_hygiene_v3.py)): Dataset-agnostic ontology prioritizing physical substrate (`InVivo_Tumour > 3D_Culture > 2D_Culture`) over `Adh`/`Org` model origin, separating derived/baseline/statistical columns, harmonizing `ACH`/`SIDM`/`NG4`/stripped aliases/`H####`, and supporting study sample metadata (`sample_meta_map`) without post-download edits.

Proportions use 95% Wilson intervals; correlations use Fisher-$z$ 95% CIs; `B1` paired (`df = 9` / `df = 5`) vs Welch `t`-tests test `911` genes; `B2` donor+media-matched `Dome - Plastic` paired `t`-tests (`7` pairs, `df = 6`) compare against `W0` `Org - Adh` Welch tests across `1,000` genes; `B3` cell-line-blocked OLS (`Y ~ IsInVivo + C(CellLine)`, `df = 54`) tests *in vivo* vs *in vitro* shifts across `132` library rows (`FDR < 0.05` Benjamini–Hochberg). Reconciled worked-example analyses across `1,103` DepMap `24Q4` models, `U1` (`N = 59` CMP `2D`), `U2` (`N = 155` authentic Sanger `3D` organoids [11]), `DEMETER2` (`106 -> 96`, `+1 + 9` exclusions [12]), `TCGA`, and `MSK-50K` [13] use HC3 OLS, Huber IRLS, DerSimonian–Laird meta-analysis, and `2,000`-iteration bootstraps (`S6`–`S7 Tables`, exact `Loss_HLA` total-CN vs `FACETS` [14] / binary deep-deletion definitions preserved alongside the `DepMap 26Q3` HTTP `403` portal blocker).

### Use of artificial intelligence tools, simulated adversarial review, and human verification

Per *PLOS One* AI transparency policies [15,16], no AI tool is an author:
1. **AI tools used:** Google Antigravity powered by Google DeepMind Gemini models (`run_workflow` critiques) alongside deterministic Python `uv` scripts (`126` locked packages).
2. **AI-assisted tasks:** Hypothesis triage (`108` pairs, `212` rejected tests), literature API querying (Europe PMC, Reactome, cBioPortal), `7` **simulated** AI reviewer personas in Phase G (`reviewer_critiques.json`, explicitly labeled as non-human internal critiques), benchmark/figure/verifier coding, and initial drafting.
3. **Human author oversight, error catches, and reproduction:** The human author audited `AchillesSummary.csv` (`Figshare 25843450` [17], `HMGCS1` #1 in `6/6`, whole-model `r = 0.390–0.433`) and `PMC11035860` [18] / `PMC12803112` [19] prior art to close `C2`/`C3` (`NO-GO`) and hold `C4`; caught stale `C4` 3D text, `0/15` vs `15/15` `W1` derived-rejection errors, `1/4` vs `4/4` raw/mapped overlap conflation, `NNMD` out-of-scope labeling, overclaimed registration wording, and `v1.2` `N = 1` benchmark overfitting + figure legend/polarity defects; independently reproduced `B1` (`v1.1.0` clean clone, `--fetch-scope benchmark-only`) line-for-line; and directed multi-study out-of-sample testing (`B2` + pre-frozen `B3`). Public recomputation boundaries (`Tier 1`–`Tier 3`) are logged explicitly in `Table 4` and `S1 Table`.

---

## Results

### Multi-cohort benchmark proves `W2` overfits `B1`, `W0` fails bidirectionally on `B2`, and pre-frozen `W3` needs sample metadata on `B3`

Evaluating all six workflows across `114` multi-format screens/columns establishes sharp out-of-sample contrasts (`Table 1`, `Fig 1`, [`multicohort_benchmark_comparison.csv`](../results/methods_study/multicohort_benchmark_comparison.csv), `S2` & `S8 Tables`):

| Cohort (`N`) | Workflow Tested | Format Scope | Format Accuracy (`95%` Wilson CI) | Valid Non-2D Retained | DepMap Overlaps Caught | Key Failure or Recovery Mode |
|---|---|---|---:|---:|---:|---|
| **`B1` (`Han 2020`, `21` + `15`)** | `Standard_Screen_QC` | **Outside NNMD scope** | `N/A` | `N/A` (`0/15` der.) | `0/10` (`0/4` `Exp`) | `MOESM5` `H23` 2D `+1.12`/3D `+0.85`; `MOESM7` `+0.53` |
| `B1` | `W0_Original_PreAudit` | Model `GrowthPattern` | `10/21` (`47.6%`) | `0/11` (`0/15` der.) | `1/10` (`0/4` `Exp`) | Pools `10` 2D + `10` 3D into `"2D"` |
| `B1` | `W1` (`Raw` / `+Map`) | `IsTraditional2D` | **`1/21` / `10/21`** | **`0/11` (`0/15` der.)** | **`1/10` (`1/4`) / `10/10` (`4/4`)** | Fails `<= 5%` gate: excludes `10/10` 3D spheroids |
| `B1` | `W2` / `W3` | Assay suffixes / ontology | **`21/21` (`100%`)** | **`11/11` (`15/15` der.)** | **`10/10` (`4/4` `Exp`)** | `W2` is **same benchmark** only; `W3` automatic |
| **`B2` (`Neiswender 2026`, `18`)** | `W0` / `W1 (+Map)` | Model `Adh`/`Org` | `7/18` (`38.9%`) / `6/18` | `4/11` / `3/11` | `0/4` / `4/4` | **Bidirectional errors** (`7/7` `Adh_Dome`, `4/4` `Org_Plastic`) |
| `B2` | `W2` (`Han`-tuned) | `Han` suffixes | **`0/18` (`0.0%`)** | **`0/11`** | **`0/4`** | **Complete out-of-sample collapse (`Unknown`)** |
| `B2` | `W3` (Pre-frozen) | Physical substrate | **`18/18` (`82.4–100%`)** | **`11/11` (`100%`)** | **`4/4` (`7/7` donors)** | Separates `Plastic` vs `Dome` + `Serum` vs `SF` |
| **`B3` (`Zimmerman 2025`, `60`, Prosp.)** | `W0` / `W1 (+Map)` | `Model.csv` `Adherent` | `20/60` (`33.3%`) | **`0/40` (`0%`)** | `2/5` / `5/5` | `W0` forces `40/40` tumours into `2D`; `W1` deletes `40/40` |
| `B3` | `W2` (`Han`-tuned) | `Han` suffixes | **`0/60` (`0.0%`)** | **`0/40`** | **`0/5`** | Out-of-sample failure |
| `B3` | **`W3` (`Header-Only`, `2daf627b`)** | Pre-frozen headers | **`0/60` (abstains)** | **`0/40` (`0/40` false-2D)** | **`5/5` (`100%`)** | Resolves all `5` donors & avoids `40/40` false-`2D`; misses blank-`A1`, `InVitro1`, `Male`/`Female` |
| `B3` | **`W3` (`+MOESM4 Meta`, `2daf627b`)** | Pre-frozen `sample_meta_map` | **`60/60` (`94–100%`)** | **`40/40` (`91.2–100%`)** | **`5/5` (`100%`)** | Cleanly separates `20` *in vitro* vs `40` xenografts |

![Fig 1: Screen-level routing tile map and same-polarity benchmark across B1, B2, and pre-frozen B3](../figures/Fig1_multicohort_screen_hygiene_benchmark.png)

Three generalizable methodological results emerge:
1. **`W1` fails format/derived gates on `B1`, while `W2` overfits `B1` (`0%` on `B2` and `B3`):** Across `MOESM7` (`S3 Table`), `Standard_Screen_QC` sits **outside** format/overlap scope; `W1` rejects `0/15` derived columns (`1/4` raw vs `4/4` mapped overlaps, `10/10` 3D excluded, `HC-17`, `HC-18`); and `W2`'s `21/21` / `15/15` recovery reflects **same benchmark** tuning—because when evaluated unmodified on `B2` and `B3`, `W2` produces `0/18` and `0/60` (`100%` `Unknown_Format`).
2. **Model-origin rules commit bidirectional errors on `B2` (`HC-20`):** In `B2`, parental lines cross both substrates: traditional `Adh` lines screened in `3D Matrigel Domes` (`7/7`) and `3D` organoid lines plated on `2D Plastic` (`4/4`). Model-history classifiers (`W0`: `7/18 = 38.9%`; `W1_Mapped`: `6/18 = 33.3%`, excluding `8/11` Domes and `2/2` mapped `Org_Plastic`) fail in both directions, whereas `W3` routes `18/18` (`100%`, Wilson 95% CI `[0.8241, 1.0000]`) and resolves `7/7` donors (`4/4` DepMap `24Q4`, `6/6` cataloged IDs).
3. **Prospective pre-frozen `W3` (`2daf627b`) proves why header regexes need structured sample metadata (`HC-21`):** Tested strictly untouched post-download on `B3` (`MOESM5` mean positive-control `NNMD = +1.35`), header-only `W3` resolved **`5/5` (`100%`) DepMap PDAC donors** across all `60` screens (`BXPC3`, `CFPAC1`, `HPAF-II`, `MIAPACA2`, `PANC-1`) and committed **`0/40` false-`2D` xenograft calls**, yet autonomously parsed `0/1` Excel table (`col_0` header cell `A1` is blank) and abstained `60/60` as `Unknown_Format` because `InVitro1` joins a replicate digit to `InVitro` and `Male1..4`/`Female1..4` label host mouse sex rather than `"xenograft"`. Crucially, `Male`/`Female` cannot be hard-coded to *in vivo* because in human cohorts they denote donor sex; passing `MOESM4` `TimePt/tumor` metadata through `W3`'s pre-frozen `sample_meta_map` parameter achieves **`60/60` (`100%`) format accuracy** and **`40/40` (`100%`, CI `[0.9124, 1.0000]`) *in vivo* retention**.

### Downstream biological consequences across all three studies

Format errors directly invert or manufacture biological discoveries (`Table 2`, `Fig 2`, [`multicohort_biological_impact.csv`](../results/methods_study/multicohort_biological_impact.csv), `S4`, `S9 Tables`):

| Study | Workflow Strategy | Non-2D Retained | Significant `FDR < 0.05` Hits | Downstream Biological Outcome |
|---|---|---:|---:|---|
| **`B1` (`Han 2020`)** | `W0` / `W1` vs Unpaired vs Paired `W3` | `0` / `10` / `11` | `0` / `0` / **`2`** (`9` nom.) | `W0`/`W1` miss `TLN1` (`+4.61`, `q = 0.0376`), `NHEJ1` (`+2.38`, `q = 0.0486`) & `h23_invivo` gain (`r = +0.2648`, `p = 4.41e-16`) |
| **`B2` (`Neiswender 2026`)** | `W0` (`Org - Adh`) vs `W3` (`Dome - Plastic`) | `4` (mixed) vs **`11`** | **`4` spurious** vs `0` (`5` nom.) | `W0` yields `r = -0.115` vs matched substrate shift; fabricates **`RPS4X`** (`+1.43`, `FDR = 0.014` -> paired `p = 0.631`) & **`SQLE`** (`-1.01`, `FDR = 0.032` -> serum-free artifact `FDR = 0.039`, `Dome-Plastic` `p = 0.142`) |
| **`B3` (`Zimmerman 2025`)** | `W0` (pooled) / `W1` vs `W3 (+Meta)` | `0` vs **`40`** | `0` vs **`17`** (`df = 54`) | `W0` cancels `AP2S1` (`-0.160`) & `AP2M1` (`-0.191`); `W3 (+Meta)` recovers tumour-suppressor inversions in **`AP2S1`** (`-1.48 -> +0.50`, `FDR = 5.46e-9`), **`AP2M1`** (`FDR = 5.46e-9`), **`PTEN`** (`-0.49 -> +1.16`, `FDR = 9.76e-5`), `AP2A1`, `AP2B1` |

![Fig 2: Downstream biological distortions under model-origin pooling vs matched recovery across B1, B2, and B3](../figures/Fig2_multicohort_biological_consequences.png)

### Reconciled DepMap `24Q4` and Sanger `3D` worked example (`C2`/`C3` closed, `C4` on hold)

Exact reconciliation accounts for all `1,103` DepMap `24Q4` paired models and `155` distinct Sanger `3D` organoid donors (`HC-01`–`HC-16`, `Table 3`, `Fig 3`, `S1 Table`, `S1`–`S2 Figs`):

| Worked-Example Domain | Reconciled Accounting & Timing | Quantitative Summary (`N`, Effect, 95% CI, *p*) | Disposition |
|---|---|---|---|
| **DepMap `24Q4` Partition (`HC-01`)** | `1,103 = 567` `Exploratory` + `238` `Holdout` + `240` `Sanger_Strict` + `41` `Mixed/Unk 2DS` + `17` duplicate drops (`1,045 + 41 = 1,086`, `6/6` checks) | `All2D` `1,045` vs `1,086` sensitivity (`S6 Table`): `C3` `-0.0987` (`p = 1.89e-11`) vs `-0.0960` (`p = 3.48e-11`); `C4` `-0.1181` (`p = 9.99e-14`) vs `-0.1149` (`p = 1.27e-13`) | Verified count conservation |
| **`C4`: `HMGCS1 -> FDPS` (`HC-02`–`06`)** | Legacy `57` `"3D"` retracted (`0` organoids); `U1`/`DEMETER2` internal SHA (`726a898e`); `N = 155` Sanger `3D` retrospective (`26Q3` `403` blocked) | Reclassified `2DS` (`N = 41`): `-0.1223 [-0.3469, +0.1023], p = 0.2757`. Disjoint `2D ValOnly3 RE p = 1.07e-8` (`AchillesSummary` `HMGCS1` #1 in `6/6`, `r = 0.390–0.433`). `U1` `|MVA20` `-0.0453` (`p = 0.413`); `DEMETER2` (`106->96`, `+1+9`) `+0.0063` (`p = 0.897`, `N = 105 -0.0143`); Sanger `3D` (`N = 155`) `-0.1075 [-0.2684, +0.0535], p = 0.189` (`|MVA20 -0.2140, p = 0.154`) | **`C4` ON HOLD** (`S2 Fig`) |
| **`C3`: `ALAS1 -> UROD` (`HC-07`–`11`)** | Internal SHA (`6538c379`) in `U1`/`U2`; observational `ALAS1–Heme6` comparison (`0` same-donor pairs) | Fails prespecified `|Heme6` gate in `U1` (`N = 59`, `-0.0650 [-0.4854, +0.3554], p = 0.757`, OOS `-1.01% [-3.17%, +1.18%], p = 0.347`) & `U2` (`N = 155`, `+0.0597 [-0.1263, +0.2457], p = 0.527`, OOS `+0.48% [-1.68%, +2.86%], p = 0.629`; combined RE `+0.0387 [-0.1295, +0.2069]`, excluding `<-0.130 SD`). Sanger `3D` GI `r = 0.7090` vs `All2D` GI `0.1409` (`p = 2.20e-8`, `S7 Table`) | **`C3` CLOSED (`NO-GO`)** (`S1 Fig`) |
| **`C2`: `HLA-LOH / 6p21.3 -> TUBB4B` (`HC-12`–`14`)** | Retrospective genetic & clinical identifiability (`212` pairs rejected; `C1` 3D `p = 0.5145`; `C5` `p = 0.924`; `7 simulated AI personas`) | Disjoint `2D ValOnly3 RE p = 2.46e-9`; `TCGA r = 0.9258`; `MSK-50K 25.35%` LOH. Given `TUBB_CN + 6p_Flank_CN`, continuous total-CN `Loss_HLA` collapses (`Holdout M4 +0.0825 [-0.0478, +0.2129], p = 0.2134`; `Sanger240 +0.0064, p = 0.7165`). Sanger `3D` reproduces known `Neg_TUBB_Expr` buffering (`-0.2198, p = 0.0118`) with `0/155` binary homozygous `HLA-A/B` deep deletions (cannot test allele-specific/copy-neutral LOH [14]) | **`C2` CLOSED (`NO-GO`)** (`S1 Fig`) |

![Fig 3: Worked-example model conservation, reconciled lead dispositions, and ALAS1-Heme6 comparisons](../figures/Fig3_worked_example_audit_and_conservation.png)

### Reproducibility boundary: public raw recomputation vs git-committed upstream outputs

| Verification Tier | Claims Covered (`HC-01`–`HC-21`) | Provenance & Execution Boundary on Clean Checkout |
|---|---|---|
| **Tier 1A — Benchmark-Only Zero-Cache Public Recomputation (`~3.4 MB`)** | `HC-17`–`HC-21` (`B1` **Han et al.**, `B2` **Neiswender et al.**, and pre-frozen prospective `B3` **Zimmerman et al.**) | Recomputed deterministically from `12` public files via `reproduce_methods_study.py --fetch-inputs --fetch-scope benchmark-only --clean-output` (`B1` independently verified line-for-line by the human author on `v1.1.0`; expanded to `B1`–`B3` on `v2.0.0`). |
| **Tier 1B — Full Zero-Cache Public Recomputation (`~2.53 GB`)** | `HC-01` (`1,103` partition + `1,045`/`1,086` sensitivity) & `HC-11` (`ALAS1–Heme6` `14` slices) | Recomputed from `21` public downloads + git-tracked `cohort_lock_manifest.json` via `reproduce_methods_study.py --fetch-inputs --clean-output`. |
| **Tier 2 — Git-Committed Upstream Audit Tables** | `HC-02`–`HC-10`, `HC-12`–`HC-16` (`C4`, `C3`, `C2`, `C1`, `C5` worked-example regressions & bootstraps) | Assembled from committed `results/` tables verified by automated scripts (`09`, `05`, `07`, `06`); original host `mtime` order for `6538c379`/`726a898e` is unverifiable from fresh clones (`S5 Table`). |
| **Tier 3 — Explicitly Unverified / Blocked** | Broad `DepMap 26Q3` genome-wide NextGen `3D` matrices; allele-specific `HLA` LOH in functional `3D` screens | Portal endpoints return HTTP `403` verification gate; Sanger organoid CNV calls contain binary homozygous deletions only (`0/155`), not `LOHHLA`/`FACETS` allele ratios. |

---

## Discussion & Conclusions

Across `114` multi-format CRISPR screens from three independent studies (`B1`, `B2`, and prospective pre-frozen `B3`), naive model-history heuristics (`W0`), strict `Model.csv` gates (`W1`), reagent `NNMD` QC, and single-study suffix patches (`W2`) all failed catastrophically out of sample. Model-origin labels cannot even serve as approximate proxies: in `B2`, plating traditional `2D` lines in `3D` domes and organoid lines on `2D` plastic caused model-origin classification to fail bidirectionally (`r = -0.115`) and fabricate `SQLE` lipid-dependency artifacts actually driven by serum-free culture media. Meanwhile, evaluating unmodified pre-frozen `W3` (`2daf627b`) on unseen `B3` proved that even carefully engineered header ontologies fail when columns encode subgroup variables like host mouse sex (`Male`/`Female`) or omit index cell headers—yet recover `100%` of biological truth (`AP2S1`, `AP2M1`, `PTEN`) when linked to structured sample-level arm metadata (`MOESM4`).

Together with keeping `C2` and `C3` closed (`NO-GO`) and `C4` on hold, these results support three actionable standards for functional genomics repositories and computational audits: (1) publish mandatory machine-readable sample-level `AssayCultureFormat` and `MediaFormulation` fields alongside donor/parent `ModelID`s; (2) never infer *in vitro* vs *in vivo* or `2D` vs `3D` geometry from cell-line derivation history or host-sex strings; and (3) separate same-benchmark refinements (`W2`) from Git-frozen pre-download prospective validations (`B1`, `B3`), disclosing simulated critiques and human verification boundaries transparently (`v2.0.0-plos-one-submission`).

---

## Declarations

### Data Availability Statement

All `50` public input files, exact byte sizes, `SHA-256` checksums, public acquisition URLs (`Figshare`, Springer Nature Open Access ESM, Wellcome Sanger Cell Model Passports), and license terms are indexed in `S3 File` ([`manifests/data_manifest_sha256.csv`](../manifests/data_manifest_sha256.csv)) and [`submission/DATA_AND_CODE_AVAILABILITY.md`](DATA_AND_CODE_AVAILABILITY.md). Broad `DepMap 26Q3` portal download endpoints returned an HTTP `403` browser verification wall (`authentic_organoid_coverage_and_blockers.json`) and were logged without bypass. [AUTHOR CONFIRMATION REQUIRED: Confirm no proprietary or controlled-access data require repository/dbGaP registration beyond the public sources listed in S3 File.]

### Code Availability Statement

All analysis, benchmark (`03_run_external_benchmark_han2020.py`, `08_run_multicohort_benchmark.py`, `screen_hygiene_v2.py`, `screen_hygiene_v3.py`), plotting, fetcher (`scripts/fetch_public_inputs.py`), and verification scripts (`06`, `09`, `05`, `07`), plus `pyproject.toml` and `uv.lock`, are publicly available at `https://github.com/jonugos/crispr-screen-hygiene-case-study` (Release: `https://github.com/jonugos/crispr-screen-hygiene-case-study/releases/tag/v2.0.0-plos-one-submission`). [AUTHOR CONFIRMATION REQUIRED: Confirm license choice in repository, e.g. MIT, and optional Zenodo archival DOI.]

### Funding, Competing Interests, Author Contributions & Ethics Statements

- **Funding:** [AUTHOR CONFIRMATION REQUIRED: Explicitly state funding sources or "The author(s) received no specific funding for this work."]
- **Competing Interests:** [AUTHOR CONFIRMATION REQUIRED: Explicitly declare competing interests or "The author(s) have declared that no competing interests exist."]
- **Author Contributions (CRediT):** [AUTHOR CONFIRMATION REQUIRED: Confirm exact CRediT roles and sole-author vs multi-author responsibility.]
- **Ethics Statement:** Not applicable; analyzes publicly available, de-identified cancer cell-line, organoid, and tumour datasets only.

---

## References

1. Han K, Pierce SE, Li A, Spees K, Anderson GR, Seoane JA, et al. CRISPR screens in cancer spheroids identify 3D growth-specific vulnerabilities. Nature. 2020;580: 136–141 (`https://europepmc.org/article/PMC/PMC7368463`).
2. Hart T, Tong AHY, Chan K, Van Leeuwen J, Seetharaman A, Aregger M, et al. G3 (Bethesda). 2017;7: 2719–2727.
3. Pacini C, Dempster JM, Boyle I, Gonçalves E, Najgebauer H, Karakoc E, et al. Nat Commun. 2021;12: 1661.
4. Broad Institute DepMap Consortium. DepMap 24Q4 Public Release. Figshare Plus. 2024; doi:10.25452/figshare.plus.27993248.
5. Behan FM, Iorio F, Picco G, Gonçalves E, Beaver CM, Migliardi G, et al. Nature. 2019;568: 511–516 (`Figshare 14461980`).
6. Dempster JM, et al. Chronos / Project SCORE harmonization. Broad DepMap.
7. Broad Institute DepMap Pipeline & Sanger Cell Model Passports Overlap Documentation.
8. Broad Institute PRISM 24Q2 Repurposing (`Figshare DOI 10.6084/m9.figshare.25917643`).
9. Neiswender JV, et al. Broad Institute NextGen 3D Pilot Metadata & Minipool (`ng3d_minipool_chronos.csv`, Figshare `29472362`; Nature 2026 `PMID:42557315`).
10. Zimmerman MW, DeGraw AJ, Counter CM. Loss of the clathrin adaptor AP-2 mediates a context-dependent switch from in vitro essentiality to in vivo tumor suppression. Nat Commun. 2025;16: 2299 (`https://europepmc.org/article/PMC/PMC11885535`).
11. Herranz-Ors C, et al. Tumour-derived 3D organoid CRISPR fitness biobank (`s41586-026-10830-y`). Figshare `28339340` & Sanger CMP. 2026.
12. McFarland JM, et al. `DEMETER2`. Nat Commun. 2018;9: 4610 (`Figshare 13515395`).
13. Gao J, et al. / Memorial Sloan Kettering Cancer Center. `MSK-IMPACT 50K` (`msk_impact_50k_2026`) & `MSK-CHORD`.
14. McGranahan N, Rosenthal R, Hiley CT, et al. Allele-specific HLA loss and immune escape. Cell. 2017;171: 1259–1271 (`https://europepmc.org/article/PMC/PMC5720478`).
15. PLOS ONE. Ethical Publishing Practice: AI Tools. `https://journals.plos.org/plosone/s/ethical-publishing-practice`.
16. PLOS ONE. Criteria for Publication. `https://journals.plos.org/plosone/s/criteria-for-publication`.
17. Broad Institute DepMap Predictive Modeling Benchmark (`AchillesSummary.csv`, Figshare `25843450`).
18. Porphyrin overdrive and `UROD` dependency in cancer (`https://europepmc.org/article/PMC/PMC11035860`).
19. `TUBB`–`TUBB4B` paralog buffering and microtubule dependency (`https://europepmc.org/article/PMC/PMC12803112`).

---

## Supporting Information Captions

- **S1 Fig.** Worked-example Go/No-Go audit for `C3` (`ALAS1 -> UROD`) and `C2` (`HLA-LOH / 6p21.3 -> TUBB4B`) (`submission/plos_one/S1_Fig_C3_C2_GoNoGo_Audit.tif`).
- **S2 Fig.** Reconciled `C4` (`HMGCS1 -> FDPS`) effect sizes including authentic Sanger `3D` organoids (`N = 155`), OOS error, and lineage slopes (`submission/plos_one/S2_Fig_C4_Cohort_Effect_Sizes.tif`).
- **S1 Table.** Complete `21`-row versioned headline claims ledger (`v2.0.0`, `HC-01`–`HC-21`) (`submission/plos_one/S1_Table_Headline_Claims_Master_v2_0.csv`).
- **S2 Table.** `B1` (**Han et al.** `PMC7368463`) workflow comparison (`submission/plos_one/S2_Table_External_Benchmark_Workflow_Comparison.csv`).
- **S3 Table.** Per-screen audit across all `36` `MOESM7` columns (`submission/plos_one/S3_Table_External_Benchmark_Screen_Audit.csv`).
- **S4 Table.** `B1` (`911`-gene) downstream differential recovery (`submission/plos_one/S4_Table_External_Benchmark_Downstream_Impact.csv`).
- **S5 Table.** Forensic protocol-timing audit across all `6` project & freeze protocols (`submission/plos_one/S5_Table_Protocol_Timing_Audit.csv`).
- **S6 Table.** Pooled `All2D` `N = 1,045` vs `N = 1,086` sensitivity regressions (`submission/plos_one/S6_Table_All2D_1045_vs_1086_Sensitivity.csv`).
- **S7 Table.** Between-cohort `ALAS1–Heme6` correlation comparison (`submission/plos_one/S7_Table_ALAS1_Heme6_Cohort_Comparison.csv`).
- **S8 Table.** Unified `3`-cohort multi-format benchmark comparison (`B1` + `B2` + prospective `B3`) (`submission/plos_one/S8_Table_Multicohort_Benchmark_Comparison.csv`).
- **S9 Table.** Unified biological impact comparison across `B1`, `B2`, and `B3` (`submission/plos_one/S9_Table_Multicohort_Biological_Impact.csv`).
- **S1 File.** Git commit `451ac838` `B1` protocol freeze (`submission/plos_one/S1_File_Frozen_External_Benchmark_Protocol.json`).
- **S2 File.** Git commit `2daf627b` `B3` prospective `W3` protocol freeze (`submission/plos_one/S2_File_Frozen_Prospective_Zimmerman2025_Protocol.json`).
- **S3 File.** Complete `50`-entry public data provenance manifest (`submission/plos_one/S3_File_Data_Manifest_SHA256.csv`).
