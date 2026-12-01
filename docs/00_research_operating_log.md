# Structured Research Operating Log

**Project:** Grand Challenge — Discovering Novel Mechanisms and Therapeutic Vulnerabilities in Cancer  
**Workspace:** Repository root (`oncology-grand-challenge`)  
**Figures Directory:** `figures/` (optional mirror via `OGC_ARTIFACT_DIR`)  
**Random Seed (Partitioning & Bootstrap):** `20261130`

---

## Chronological Log

### 2026-12-01T10:07Z — Phase 0: Environment & Licensing Setup
- Created directory hierarchy (`data/`, `src/`, `notebooks/`, `results/`, `figures/`, `docs/`, `.licenses/`).
- Initialized `uv` project and installed scientific stack (`numpy`, `pandas`, `pyarrow`, `scipy`, `statsmodels`, `lifelines`, `scikit-learn`, `matplotlib`, `seaborn`, `requests`, `xenapython`, `nbformat`, `jupyter`, `ipykernel`).
- Recorded license notifications in `.licenses/` for Europe PMC, bioRxiv, ClinicalTrials.gov, Open Targets, ChEMBL, GTEx, HPA, Reactome, UniProt, and RCSB PDB.
- Verified open programmatic access to Figshare DepMap 24Q4 (`27993248`), NextGen 3D Models (`29472362`), Sanger Project SCORE (`14461980`), PRISM 24Q2 (`25917643`), UCSC Xena PanCanAtlas (`pancanatlas.xenahubs.net`), and cBioPortal (`ccle_broad_2025`, `msk_impact_50k_2026`, `msk_chord_2024`, CPTAC cohorts).
- Noted `depmap.org/portal/api` anti-bot verification page; explicitly avoided and replaced with official Broad DepMap Figshare archives.

### 2026-12-01T10:08Z — Phases A–D: Unknown Landscape, 108-Hypothesis Catalogue, & Novelty Audit
- Launched systematic Phase A/C literature and clinical trial grounding via `clinical_trials_api.py` and `europepmc_api.py`.
- Constructed 108 falsifiable hypotheses (`H001`–`H108`) across 13 cross-disciplinary domains with `[Low, Point, High]` uncertainty-aware scoring on 10 dimensions.
- Pre-registered 5 orthogonal Leading Programs (`L1`–`L5`) prior to unlocking confirmatory cohorts.

### 2026-12-01T10:14Z — Phase E0/E1: Data Download, Provenance, & Strict Zero-Leakage Locking (`src/01_fetch_and_partition.py`)
- Retrieved 22 open-access Figshare files (`DepMap 24Q4` `27993248`, `NextGen 3D Models` `29472362`, `Sanger Project SCORE` `14461980`, `PRISM 24Q2` `25917643`) with full SHA-256 checksums (`results/data_provenance_sha256.json`).
- Locked `SEED=20261130` donor/derivative-grouped split in `data/partitions/cohort_lock_manifest.json`: `Exploratory_Broad2D` (`N=567`, 547 patients), `Holdout_Broad2D` (`N=238`, 234 patients, 0 overlap), `Confirm_Sanger_StrictDisjoint` (`N=240`, excluding 4 Holdout donor derivatives from legacy 244), `Confirm_MixedUnknown_2DS_Disjoint` (`N=41` strict donor-disjoint `2DS` cell lines reclassified from the legacy `57`-model `"3D"` bug; `0` authentic 3D organoids in DepMap 24Q4), and `PRISM_Extended` (`N=919`).
- Failure/Workaround logged: Windows App Control (`WinError 4551`) blocked unsigned `statsmodels`/`sklearn` `.pyd` DLLs and `jupyter-nbconvert.exe`; implemented exact pure `numpy`/`scipy` HC3 OLS, Huber IRLS, DerSimonian-Laird RE meta-analysis, and AIPW (`src/stats_utils.py`), and executed `python -m nbconvert`.

### 2026-12-01T10:20Z — Exploratory Discovery & Calibration (`src/02_exploratory_discovery.py`)
- Screened 251 curated L1–L5 tests + 76,925 Reactome intra-pathway metabolic pairs (`results/exploratory_broad2d_all_results.csv`, `results/L2_reactome_unbiased_top200.csv`).
- Positive benchmarks calibrated cleanly (*CDS1*-low→*CDS2* `p=1.96e-49`, *UGDH*→*UXS1* `p=1.34e-11`, *SLC34A2*→*XPR1* `p=2.25e-7`, *MTAP*→*PRMT5* `p=4.66e-7`, *EMT*→*GPX4* `p=9.13e-5`, *FOCAD*→*PELO* `p=1.73e-4`); 50 `OR*` negative controls yielded null median (`M2_p=0.6066`), though 7/50 (`14.0%`, including 3 `OR*` non-olfactory matches `ORC4`, `ORC6`, `ORAI3`) were `<0.05`.
- Logged 212 exploratory rejections (`results/negative_findings_and_rejected_hypotheses.csv`), including `PAPSS1/2→BPNT1/SLC35B2`, `BCAT1→HIBCH/ECHS1`, `GALK1→GALT/GALE`, `SETD2/ARID1A→MTREX/UPF1`, `FGA→NAE1/SAE1/VCP`, and 18/19 cis-6p21 genes (`TUBB` shifted protective `+0.132`).

### 2026-12-01T10:28Z — Confirmatory Functional, PRISM, TCGA, CPTAC & MSK Validation (`src/03`–`05`)
- Locked predictors from Exploratory stats before evaluating Holdout/Sanger/3D (`results/locked_confirmatory_protocol.json`).
- Rejected `C5_Dolichol_ALG1_MPDU1` after Sanger failure (`p=0.901`, `ValOnly3_RE p=0.200`).
- Validated PRISM polarity (`NUTLIN-3` `TP53-WT` `-0.530` vs MUT `+0.051`), but observed zero FDR-significant synthetic-lethal sensitization across C1/C2/C4—instead observing **adenosine-antagonist resistance in C1 (`CGS-15943 +0.582`, `MRS-1220 +0.465`)** and **microtubule-inhibitor resistance in C2 (`plinabulin +0.573`, `cevipabulin +0.745`)**, plus **statin resistance in high-`SQLE` (`simvastatin +1.721`)**.
- Integrated `N=9,573` primary TCGA PanCanAtlas tumors, 8 CPTAC MS proteomics cohorts (`N=989`), `N=29,799` MSK-IMPACT 50K Class I HLA-LOH calls, and `N=24,950` MSK-CHORD patients.

### 2026-12-01T10:45Z — Phases F–H: Selectivity, 3D Structure, & Adversarial Review (`src/06`–`08`)
- Loaded human `PRKAR1A` CNB-B domain (`structures/pdb_00005kjz.cif`, 1.35 Å, bound `PCG A:401`) in Mol* and annotated 16 binding-pocket residues (`A 283, 302, 304, 315–316, 323–328, 335–337, 339, 373`).
- Consolidated GTEx v10 (54 tissues), HPA, Open Targets, ChEMBL, Reactome, and UniProt (`results/selectivity_pharmacology/selectivity_pharmacology_summary.json`), uncovering pervasive normal-tissue expression (`PRKAR1A` `59.62 TPM`, `PRKACA` `41.69 TPM` + cardiac arrhythmia flag, `TUBB4B` `216.33 TPM`).
- Executed quantitative sensitivity checks (`src/07` & `src/07b`) and a simulated 7-persona adversarial review (`run_workflow`, `results/adversarial/reviewer_critiques.json`): **5/7 REJECTED `PKA_Flux_Composite` (`C1`) and 5/7 DOWNGRADED / 2 REJECTED `C2_6p21_HLA_TUBB4B`**.
- **Final Scientific & Go/No-Go Audit Calibration Decision:** Corrected mislabeled `57` `"3D"` models (`53 Mixed, 4 Unknown` `2DS` cell lines $\to$ `Confirm_MixedUnknown_2DS_Disjoint N=41`, `C4 p=0.276`) and donor/derivative overlaps (`244 -> 240`), left `C4` rescue on hold per directive, and executed a pre-registered prospective Go/No-Go audit (`SHA-256: 6538c379`) across unused Sanger CMP CRISPR (`U1`, `N=59`) and authentic Wellcome Sanger 3D tumour-derived organoids (`U2`, `s41586-026-10830-y`, `N=155` unique donors from `161` paired lines). **`FINAL_DECISION = NO-GO` (zero leads advance):** `C3` (`ALAS1 -> UROD | Heme6`) collapses in both `U1` (`p=0.757`) and `U2` 3D (`+0.0597 SD, p=0.527, OOS RMSE +0.48%`), while `C2` (`Loss_HLA -> TUBB4B`) is statistically non-identifiable from local `TUBB` dosage (`Holdout p=0.213`, `Sanger240 p=0.717`) despite authentic 3D `Neg_TUBB_Expr` buffering (`p=0.0118`). Generated 5 publication figures (`fig1`–`fig4` + `fig5 go_nogo_c3_c2_audit`), executed `notebooks/cancer_discovery_walkthrough.ipynb`, and verified Deliverables 1–12 + Go/No-Go audit suites.
