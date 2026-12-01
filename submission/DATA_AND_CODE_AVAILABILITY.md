# Data and Code Availability Statement

## Code Availability & Versioned GitHub Releases

All analysis, benchmark, packaging, figure-generation, verification, and public-input acquisition code is publicly hosted at `https://github.com/jonugos/crispr-screen-hygiene-case-study` (`git clone https://github.com/jonugos/crispr-screen-hygiene-case-study.git`), with three permanent tagged milestones:
- ***PLOS One* Submission Release:** **`v1.2.0-plos-one-submission`** (`https://github.com/jonugos/crispr-screen-hygiene-case-study/releases/tag/v1.2.0-plos-one-submission`)
- **Human-Verified Benchmark Reproduction Tag:** **`v1.1.0-case-study-submission`** (`https://github.com/jonugos/crispr-screen-hygiene-case-study/tree/v1.1.0-case-study-submission`)
- **Original Baseline Audit Tag:** **`v1.0.0-methods-audit`** (`https://github.com/jonugos/crispr-screen-hygiene-case-study/tree/v1.0.0-methods-audit`)

Key repository artifacts:
- **Environment Locks:** `pyproject.toml`, `uv.lock`, `manifests/environment_pip_freeze.txt`, and `manifests/environment_lock.json` (`v1.2.0`).
- **Single Entry-Point Reproduction:** `reproduce_methods_study.py` (with automated public download support via `scripts/fetch_public_inputs.py --scope {benchmark-only,headline-all}`).
- **Original Audited Workflow (`W1`, Left Unmodified):** `src/pipeline_hygiene.py`.
- **Same-Benchmark Revised Prototype (`W2`):** `src/methods_study/screen_hygiene_v2.py`.
- **Pre-Download External Benchmark Protocol Freeze (`S1 File`):** `manifests/frozen_external_benchmark_protocol.json` (`SHA-256: 82c319a45385beae1731c508329256eb7af57500b5e177a9cae21babd781df3d`, committed to git at `451ac83894d0aa63f54d90b061bad422d5db258b` prior to downloading external files).

---

## Data Availability, Public Acquisition Routes, & Redistribution Restrictions

Large third-party matrices (`~2.53 GB` for full headline raw inputs) are not mirrored inside git to respect third-party redistribution boundaries and repository size constraints; only small locked cohort partitions (`data/partitions/cohort_lock_manifest.json`) and pre-computed upstream intermediate summary tables (`results/*.csv`, `results/audit_c4/*`, `results/go_nogo_audit/*`) are committed. Every external input file (`47` tracked entries total) is indexed with exact byte size, `SHA-256` digest, stage dependency, public URL, and license in [`manifests/data_manifest_sha256.csv`](../manifests/data_manifest_sha256.csv) (`S2 File`) and [`manifests/data_manifest_sha256.json`](../manifests/data_manifest_sha256.json):

| Dataset / Resource | Stage Used | Public Acquisition Route | License / Access Restriction |
|---|---|---|---|
| **Han et al. (*Nature* 2020, `PMC7368463`) `MOESM4`, `MOESM5`, `MOESM7` (`1.39 MB`)** | External Benchmark (`HC-17`, `HC-18`, `HC-19`) | Springer Nature Open Access ESM HTTPS URLs (auto-fetched by `scripts/fetch_public_inputs.py --scope benchmark-only`) | CC BY 4.0 Open Access (no authentication) |
| **DepMap `24Q4` Public Metadata, Expression, CN, & CRISPR (`2.44 GB`)** | External Benchmark metadata + Worked-Example Reconciliation (`HC-01`, `HC-11`) | Figshare Plus DOI `10.25452/figshare.plus.27993248` (`Model.csv`, `CRISPRScreenMap.csv`, `AchillesScreenQCReport.csv`, `CRISPRInferredModel*`, `CRISPRGeneEffect.csv`, `OmicsExpression*.csv`, `OmicsCNGene.csv`) | CC BY 4.0 (Broad Institute; auto-fetched via Figshare `ndownloader`) |
| **NextGen 3D Pilot Metadata & Minipool Tables (`ng3d_*.csv`)** | Benchmark metadata + Legacy 57-line check (`HC-01`, `HC-02`) | Figshare Article `29472362` (`https://ndownloader.figshare.com/files/64494438`, `64494480`, `64494498`, `64494534`) | CC BY 4.0 (Open Access; genome-wide 3D matrix NOT mirrored here) |
| **Sanger Project SCORE Chronos (`sanger_gene_effect.csv`, `113.8 MB`)** | Worked-Example Reconciliation (`HC-01`, `HC-03`, `HC-16`) | Figshare Article `14461980` (`https://ndownloader.figshare.com/files/28340607`) | CC BY 4.0 (Wellcome Sanger Institute) |
| **Sanger Tumour-Derived 3D Organoids (`s41586-026-10830-y`, `87.0 MB`)** | Authentic 3D `U2` & `ALAS1–Heme6` (`HC-06`, `HC-09`, `HC-10`, `HC-11`, `HC-14`, `HC-15`) | Figshare Article `28339340` (`data_CNV-genes`, `data_RNAseq`, covariates, BAGEL sets) + Sanger CMP HTTP (`Organoids_fitness_scores_20260723.zip`, `model_list_20261013.csv`) | CC BY 4.0 / CMP Open Download (no redistribution in git; auto-fetched) |
| **Unused Sanger CMP RNA-seq (`U1`, `30.6 KB` / `165.5 KB`)** | `ALAS1–Heme6` (`HC-11`) & Upstream `C3`/`C4` `U1` | Live Wellcome Sanger Cell Model Passports JSON:API (`https://api.cellmodelpassports.sanger.ac.uk/datasets/rnaseq`) | Live API query; note pagination row order can vary byte `SHA-256` while gene/model `log2(TPM+1)` values are verified identical |
| **Broad DepMap `26Q3` Portal Matrices (`~150` NextGen 3D models)** | Access Blocker Audit | Official `depmap.org` portal download APIs (`portal/download/api/downloads`, `portal/api/download/files`) | **ACCESS BLOCKER:** Automated non-browser HTTPS requests returned HTTP `403` / nginx verification page (`blocked: true`); documented in `authentic_organoid_coverage_and_blockers.json` without bypassing |
| **Upstream Clinical & Pharmacology Caches (`PRISM`, `DEMETER2`, `TCGA`, `CPTAC`, `MSK-50K`, `MSK-CHORD`, `Reactome`)** | Historical Phases A–G & Upstream Audit Only | Figshare (`25917643`, `13515395`), UCSC Xena PanCanAtlas (`pancanatlas.xenahubs.net`), cBioPortal REST API (`cbioportal.org/api`) | Open Access / MSK Terms; not required to regenerate headline methods tables in `results/methods_study/` unless re-running upstream `src/01`–`07b` or `src/go_nogo_audit/` scripts |

---

## Exact Accounting of What Was Reproduced vs Upstream Cache vs Unverified

1. **Reproduced Directly From Fresh Zero-Cache Public Downloads (`reproduce_methods_study.py --fetch-inputs`):**
   - **Verified independently by the human author (`--fetch-scope benchmark-only` on `v1.1.0-case-study-submission`) & re-verified on `v1.2.0-plos-one-submission`:** Full `Han et al. (PMC7368463)` external benchmark (`W0`, `W1` raw-name, `W1` manually mapped, `W2`, `Standard_Screen_QC`, `external_benchmark_workflow_comparison.csv`, `external_benchmark_screen_audit.csv`, `external_benchmark_downstream_impact.csv`, `external_benchmark_han2020_summary.json`; claims `HC-17`, `HC-18`, `HC-19`).
   - **Verified in the automated `--fetch-scope headline-all` project log (`~2.53 GB`):** Exact DepMap `24Q4` `1,103` model-count conservation (`1,103 = 567 + 238 + 240 + 41 + 17`; `1,045 + 41 = 1,086`), `20` `All2D` sensitivity regressions (`all2d_1045_vs_1086_sensitivity.csv`), `14` between-cohort `ALAS1–Heme6` correlations (`alas1_heme6_cohort_comparison.csv`, `0` same-donor 2D/3D pairs; claims `HC-01`, `HC-11`), `Fig1`, and `submission/plos_one/` files.
2. **Assembled From Git-Committed Upstream Outputs (Original Cache Provenance):**
   - Claims `HC-02`..`HC-10` and `HC-12`..`HC-16` read pre-computed CSV/JSON tables under `results/`, `results/audit_c4/`, and `results/go_nogo_audit/` generated during earlier Phases A–G and Go/No-Go runs on the original host. Notice also that `model_count_reconciliation.json` uses the committed `data/partitions/cohort_lock_manifest.json` (`1,103`-model split definition) and cross-checks its `ModelID` sets against freshly downloaded raw/parquet indices.
   - Pre-evaluation timestamps (`11:40:42Z`, `12:56:52Z`) of internal `C4` and `C3` SHA-256 locks rely on the original host's file `mtime` records before the git repository was initialized (`0` git commits then); only `External_Benchmark_Han2020_Freeze` (`451ac838`, `82c319a4`) is cryptographically verifiable from git history on a fresh clone.
3. **What Remains Unverified:**
   - **Out-of-sample generalizability of revised `W2` (`screen_hygiene_v2.py`):** `W2`'s `21/21` format accuracy and `15/15` derived-column rejection reflect **same-benchmark refinement on `Han et al.`** and have not yet been evaluated on a second independent multi-format (`2D`/`3D`/summary) CRISPR dataset.
   - **Broad `26Q3` NextGen 3D matrices:** Uninspected due to the HTTP `403` portal verification gate.
   - **Allele-specific HLA LOH in functional 3D organoids:** DepMap `Loss_HLA` uses continuous total copy number (`-mean(HLA-A/B/C)`), and Sanger 3D organoid calls provide binary homozygous deletions (`0/155` deep deletions), so allele-specific or copy-neutral HLA LOH remains unmeasured in paired 3D functional screens.
   - **Upstream historical pipelines (`src/01`–`08`, `src/audit_c4/01`–`04`, `src/go_nogo_audit/01`–`06`):** Verified via their `09`, `05`, `07` deliverable verifiers on committed result tables, not re-executed end-to-end inside fresh reviewer clones.
