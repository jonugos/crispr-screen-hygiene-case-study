# Data and Code Availability Statement

## Code Availability & Versioned GitHub Releases

All analysis, benchmark, packaging, figure-generation, verification, and public-input acquisition code is publicly hosted at `https://github.com/jonugos/crispr-screen-hygiene-case-study` (`git clone https://github.com/jonugos/crispr-screen-hygiene-case-study.git`), with four permanent tagged milestones:
- ***PLOS One* Revised Submission Release (`v2.0.0`):** **`v2.0.0-plos-one-submission`** (`https://github.com/jonugos/crispr-screen-hygiene-case-study/releases/tag/v2.0.0-plos-one-submission`)
- **Initial *PLOS One* Submission Release:** `v1.2.0-plos-one-submission`
- **Human-Verified `B1` Benchmark Reproduction Tag:** `v1.1.0-case-study-submission`
- **Original Baseline Audit Tag:** `v1.0.0-methods-audit`

Key repository artifacts:
- **Environment Locks:** `pyproject.toml`, `uv.lock`, `manifests/environment_pip_freeze.txt`, and `manifests/environment_lock.json` (`v2.0.0`).
- **Single Entry-Point Reproduction:** `reproduce_methods_study.py` (with automated public download support via `scripts/fetch_public_inputs.py --scope {benchmark-only,headline-all}`).
- **Original Audited Workflow (`W1`, Left Unmodified):** `src/pipeline_hygiene.py`.
- **Same-Benchmark Prototype (`W2`, Left Unmodified):** `src/methods_study/screen_hygiene_v2.py`.
- **Pre-Frozen Prospective Ontology (`W3`, Left Unmodified Post-Freeze):** `src/methods_study/screen_hygiene_v3.py` (`SHA-256: 80ed68aed1e7c534bec1bb96f7cb8a5e47234fbd21a8a367b15bfc31eda9137e`, committed at `2daf627b420851bc2cb016acb3501f5cc343e551`).
- **Pre-Download Protocol Freezes:** `manifests/frozen_external_benchmark_protocol.json` (`S1 File`, `451ac838`, `SHA-256: 82c319a4...`) and `manifests/frozen_prospective_zimmerman2025_protocol.json` (`S2 File`, `2daf627b`, `SHA-256: f931ab13...`).

---

## Data Availability, Public Acquisition Routes, & Redistribution Restrictions

Large third-party matrices (`~2.53 GB` for full headline raw inputs) are not mirrored inside git to respect third-party redistribution boundaries and repository size constraints; only small locked cohort partitions (`data/partitions/cohort_lock_manifest.json`) and pre-computed upstream intermediate summary tables (`results/*.csv`, `results/audit_c4/*`, `results/go_nogo_audit/*`) are committed. Every external input file (`50` tracked entries total) is indexed with exact byte size, `SHA-256` digest, stage dependency, public URL, and license in [`manifests/data_manifest_sha256.csv`](../manifests/data_manifest_sha256.csv) (`S3 File`) and [`manifests/data_manifest_sha256.json`](../manifests/data_manifest_sha256.json):

| Dataset / Resource | Stage Used | Public Acquisition Route | License / Access Restriction |
|---|---|---|---|
| **Han et al. (*Nature* 2020, `PMC7368463`, `B1`) `MOESM4`, `MOESM5`, `MOESM7` (`1.39 MB`)** | External Benchmark `B1` (`HC-17`–`HC-19`) | Springer Nature Open Access ESM HTTPS URLs (auto-fetched by `scripts/fetch_public_inputs.py --scope benchmark-only`) | CC BY 4.0 Open Access (no authentication) |
| **Neiswender et al. (*Nature* 2026, `B2`) Minipool Matrices (`251.6 KB`)** | Multi-Cohort Benchmark `B2` (`HC-20`) & Metadata | Figshare Article `29472362` (`https://ndownloader.figshare.com/files/64494438`, `64494480`, `64494498`) | CC BY 4.0 Open Access (`ng3d_minipool_chronos.csv`, `ng3d_minipool_serum_tests.csv`, `ng3d_model_metadata.csv`) |
| **Zimmerman et al. (*Nat Commun* 2025, `PMC11885535`, `B3`) `MOESM3`–`MOESM5` (`160.0 KB`)** | Prospective Pre-Frozen Benchmark `B3` (`HC-21`) | Springer Nature Open Access ESM HTTPS URLs (auto-fetched by `scripts/fetch_public_inputs.py --scope benchmark-only`) | CC BY 4.0 Open Access (no authentication) |
| **DepMap `24Q4` Public Metadata, Expression, CN, & CRISPR (`2.44 GB`)** | Benchmark Metadata + Worked-Example Reconciliation (`HC-01`, `HC-11`) | Figshare Plus DOI `10.25452/figshare.plus.27993248` (`Model.csv`, `CRISPRScreenMap.csv`, `AchillesScreenQCReport.csv`, `CRISPRInferredModel*`, `CRISPRGeneEffect.csv`, `OmicsExpression*.csv`, `OmicsCNGene.csv`) | CC BY 4.0 (Broad Institute; auto-fetched via Figshare `ndownloader`) |
| **Sanger Project SCORE Chronos (`sanger_gene_effect.csv`, `113.8 MB`)** | Worked-Example Reconciliation (`HC-01`, `HC-03`, `HC-16`) | Figshare Article `14461980` (`https://ndownloader.figshare.com/files/28340607`) | CC BY 4.0 (Wellcome Sanger Institute) |
| **Sanger Tumour-Derived 3D Organoids (`s41586-026-10830-y`, `87.0 MB`)** | Authentic 3D `U2` & `ALAS1–Heme6` (`HC-06`, `HC-09`, `HC-10`, `HC-11`, `HC-14`, `HC-15`) | Figshare Article `28339340` + Sanger CMP HTTP (`Organoids_fitness_scores_20260723.zip`) | CC BY 4.0 / CMP Open Download (no redistribution in git; auto-fetched) |
| **Unused Sanger CMP RNA-seq (`U1`)** | `ALAS1–Heme6` (`HC-11`) & Upstream `C3`/`C4` `U1` | Live Wellcome Sanger Cell Model Passports JSON:API (`https://api.cellmodelpassports.sanger.ac.uk/datasets/rnaseq`) | Live API query; pagination order may vary SHA while gene/model `log2(TPM+1)` values match |
| **Broad DepMap `26Q3` Portal Matrices (`~150` NextGen 3D models)** | Access Blocker Audit | Official `depmap.org` portal download APIs | **ACCESS BLOCKER:** Automated non-browser HTTPS requests returned HTTP `403` verification page (`authentic_organoid_coverage_and_blockers.json`) |

---

## Exact Accounting of What Was Reproduced vs Upstream Cache vs Unverified

1. **Reproduced Directly From Fresh Zero-Cache Public Downloads (`reproduce_methods_study.py --fetch-inputs`):**
   - **`--fetch-scope benchmark-only` (`12` public files, `~3.4 MB`):** Full `B1` (`Han et al.`), `B2` (`Neiswender et al.` `2x2` crossover), and pre-frozen prospective `B3` (`Zimmerman et al.`) benchmarks (`HC-17`–`HC-21`, `multicohort_benchmark_comparison.csv`, `multicohort_column_routing_matrix.csv`, `multicohort_biological_impact.csv`).
   - **`--fetch-scope headline-all` (`21` public files, `~2.53 GB`):** Full DepMap `24Q4` `1,103` model conservation, `20` `All2D` sensitivity regressions, `14` `ALAS1–Heme6` correlations (`HC-01`, `HC-11`), `Fig 1`–`Fig 3`, `S1`–`S2 Figs`, and all `4` verifiers.
2. **Assembled From Git-Committed Upstream Outputs:** Claims `HC-02`–`HC-10` and `HC-12`–`HC-16` read committed CSV/JSON tables verified by `09`, `05`, `07`, and `06`; pre-git host `mtime` order for `6538c379` / `726a898e` is marked unverifiable from fresh clones (`S5 Table`).
3. **Explicitly Blocked / Unmeasured:** Genome-wide `DepMap 26Q3` `3D` matrices (`403` verification wall); allele-specific or copy-neutral `HLA` LOH in functional `3D` organoid CNV calls (`0/155` binary homozygous deletions only).
