# Deliverable 4: Documented, Reproducible Computational Research Pipeline

## 1. Environment, Determinism, & Security Constraints
- **Python Runtime:** Signed WindowsApps Python 3.13.12 (`uv`-managed virtual environment `.venv/`), pinned in `.python-version` to prevent unsigned-binary blocks (`WinError 4551`) under Windows Application Control.
- **Blocked Binary Mitigation:** Two compiled C-extension `.pyd` modules (`statsmodels.tsa._innovations` and `sklearn.metrics._dist_metrics`) and `jupyter-nbconvert.exe` triggered OS App Control policy blocks. Every statistical estimator (HC3 OLS, Huber IRLS, DerSimonian–Laird random-effects meta-analysis, logistic propensity score, AIPW ATE, 1,000-replicate stratified bootstrap, VanderWeele E-values) was implemented cleanly in pure `numpy` + `scipy` inside [src/stats_utils.py](../src/stats_utils.py) with exact unit verification, and Jupyter execution ran via `python -m nbconvert`.
- **Random Seed:** Fixed global `SEED = 20261130` for patient-grouped train/holdout splits and AIPW bootstraps.

## 2. Data Provenance & Zero-Leakage Cohort Partitioning (`src/01_fetch_and_partition.py`)
All 22 functional/pharmacological input files were downloaded programmatically from official Figshare archives (`results/data_provenance_sha256.json`) and converted to columnar Parquet matrices (`data/processed/`):
- **DepMap 24Q4** (Figshare article `27993248`): `CRISPRGeneEffect.csv`, `CRISPRGeneEffectUncorrected.csv`, `OmicsExpressionProteinCodingGenesTPMLogp1.csv`, `OmicsCNGene.csv`, `OmicsSomaticMutationsMatrixDamaging.csv`, `OmicsSomaticMutationsMatrixHotspot.csv`, `Model.csv`, `ScreenSequenceMap.csv`, `Screen.csv`.
- **Sanger Project SCORE** (`14461980`): `CRISPRGeneEffect.csv` (orthogonal KY v1.1 sgRNA library).
- **NextGen 3D Models** (`29472362`, Neiswender et al. 2026): summary 3D-vs-2D and serum-media context tables (individual genome-wide 3D CRISPR matrices are not in `29472362`, and DepMap `26Q3` portal download endpoints returned verification HTML gates).
- **Authentic Wellcome Sanger 3D Tumour-Derived Organoids** (`s41586-026-10830-y`, Figshare `28339340` + Sanger CMP JSON:API): **`161` paired CRISPR+RNA-seq models = `155` unique donors** (`0` overlap with DepMap 24Q4/Sanger 2D), verified true 3D organoid growth format (`data/external/sanger_organoids/`).
- **PRISM Repurposing Public 24Q2** (`25917643`): `Repurposing_Public_24Q2_Extended_Primary_Data_Matrix.csv`, `Repurposing_Public_24Q2_LFC_COLLAPSED.csv`, compound metadata.

Donor- and derivative-grouped splitting (`src/pipeline_hygiene.py`) in `data/partitions/cohort_lock_manifest.json` guarantees zero patient- or derivative-level leakage and enforces automated screen growth-format verification (`Confirm_3D_Organoids_paired_DepMap24Q4 = 0`):
| Cohort | Models (N) | Unique Donors | Exploratory/Holdout Overlap | Role |
|---|---:|---:|---:|---|
| `Exploratory_Broad2D` | 567 | 547 | — | Hypothesis triage, Reactome scan, composite z-parameter lock |
| `Holdout_Broad2D` | 238 | 234 | **0** | Locked internal Broad 2D confirmation |
| `Confirm_Sanger_StrictDisjoint` | 240 (252 total) | 240 | **0** | Orthogonal KY library strict donor/derivative-disjoint 2D replication |
| `Confirm_MixedUnknown_2DS_Disjoint` | 41 (57 total) | 41 | **0** | Reclassified `53 Mixed + 4 Unknown` `2DS` cell lines (formerly mislabeled `"3D"`) |
| `Authentic_Sanger_3D_Organoids_Dedup` | 155 (161 paired) | 155 | **0** | Authentic tumour-derived 3D organoid CRISPR+RNA-seq prospective validation |
| `Unused_Sanger_CMP_CRISPR` (`U1`) | 59 | 59 | **0** | Unused donor-disjoint Sanger 2D CRISPR+CMP RNA-seq cohort |
| `PRISM_Extended` | 919 | — | 346 model overlap (disclosed) | Secondary pharmacological sensitivity check |

## 3. Multi-Tier Statistical & Causal Inference Framework (`src/stats_utils.py`, `src/02`–`07b`)
For every Exposure $X$ (standardized to unit variance within cohort; composites locked to `Exploratory_Broad2D` means/SDs in `results/locked_confirmatory_protocol.json`) and Target Dependency $Y_{\text{dep}}$ (Chronos gene effect, negative = more essential):
1. **M0 (Unadjusted Non-Parametric):** Spearman $\rho$, Pearson $r$, extreme-quartile (Q4 vs Q1) $\Delta_{\text{Med}}$, two-sided Mann–Whitney $U$, and Cliff's $\delta$.
2. **M1 (Technical + Cis-Dosage Adjusted OLS):** HC3 heteroskedasticity-consistent SEs adjusting for `GrowthRate_Mean` (imputed strictly using Exploratory medians), `Cas9Efficacy_Mean`, and target `CN`.
3. **M2 (Lineage + Growth + Intrinsic Expression Adjusted OLS & Huber IRLS):** Adds one-hot `OncotreeLineage` dummies (filtering lineages $n < 8\text{–}10$ into `Other`) and target `Expr`, alongside Huber-T IRLS sensitivity and DerSimonian–Laird random-effects (`RE`) within-lineage meta-analysis ($I^2$).
4. **M3 (Doubly Robust AIPW ATE):** Contrasts Q4 vs Q1 with logistic propensity overlap trimming $[0.05, 0.95]$, covariate SMD balance checks, 1,000-replicate bootstrap 95% CIs, and VanderWeele E-values.
5. **Confounder & Causal Sensitivity (`src/07`, `src/07b`):** Out-of-sample projection of Top-10 Exploratory RNA SVD PCs + 8 master TFs/drivers (`MYC`, `NFE2L2`, `SOX10`, `PAX8`, `HNF4A`, `EMT_Index`, `TP53_mut`, `KRAS_hot`), global `FGA` + `6q` chromosomal arm control, reverse-direction asymmetry ($X \to Y_{\text{dep}}$ vs $Y \to X_{\text{dep}}$), isoform specificity, and 21-lineage LOLO jackknife.

## 4. Pipeline Execution Order
| Script | Purpose | Key Outputs |
|---|---|---|
| `src/00_hypothesis_catalogue_and_scoring.py` | 108 hypotheses (`H001`–`H108`) & `[Low, Point, High]` scoring | `results/hypothesis_catalogue_108.csv`, `docs/02` |
| `src/_run_novelty_queries.py` | Europe PMC & ClinicalTrials.gov Phase A/C + E1 novelty gates | `results/novelty/*.json` |
| `src/01_fetch_and_partition.py` | Download 22 Figshare archives, Parquet conversion, SHA-256 & partition lock | `data/processed/*.parquet`, `cohort_lock_manifest.json` |
| `src/02_exploratory_discovery.py` | 251 curated + 76,925 Reactome pairs + benchmarks in `Exploratory_Broad2D` | `exploratory_broad2d_all_results.csv`, `L2_reactome_unbiased_top200.csv` |
| `src/03_confirmatory_functional.py` | Locked Holdout, Sanger, 3D Organoids, 3D/2D & Serum context, PRISM 24Q2 | `confirmatory_functional_replication.csv`, `confirmatory_prism_drugs.csv` |
| `src/04_tcga_cptac_multiomics.py` | `N=9,573` TCGA PanCanAtlas (Xena) + 8 CPTAC cohorts (`N=989`) via cBioPortal | `tcga_cox_survival_results.csv`, `cptac_proteogenomic_validation.csv` |
| `src/05_msk_clinical_validation.py` | `N=29,799` HLA-LOH in MSK-IMPACT 50K + `N=24,950` MSK-CHORD | `msk_clinical_validation_summary.json`, `msk50k_hla_loh_by_cancer_type.csv` |
| `src/06_selectivity_pharmacology_structure.py` | GTEx v10 (54 tissues), HPA, Open Targets, ChEMBL, Reactome, UniProt, PDB `5KJZ`/`5KJX` | `selectivity_pharmacology_summary.json`, `structures/pdb_00005kjz.cif` |
| `src/07_adversarial_sensitivity_checks.py` & `src/07b_phase_g_followup_checks.py` | `PC10+TF`, `FGA+6q` + `TUBB` mediation, reverse asymmetry, LOLO, isoform, RE meta | `results/adversarial/*.csv` |
| `src/08_generate_figures.py` | Generate 4 300-DPI Okabe-Ito PNG/PDF figures | `figures/fig1`–`fig4` |
| `src/_build_notebook.py` | Build & execute narrated walkthrough notebook | `notebooks/cancer_discovery_walkthrough.ipynb` |
| `src/09_verify_all_deliverables.py` | Cross-file numeric & partition integrity verifier | Verification pass report |
