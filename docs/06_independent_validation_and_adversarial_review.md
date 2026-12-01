# Deliverable 6: Independent Validation, Robustness Analyses, & Phase G Adversarial Audit

This document integrates our quantitative sensitivity analyses (`src/07`, `src/07b`) with the **7 simulated adversarial AI reviewer critiques** executed in Phase G (`results/adversarial/reviewer_critiques.json`; simulated personas, not external human peer review) and the corrected pipeline + Go/No-Go lead audit (`src/go_nogo_audit/`).

## 1. Quantitative Sensitivity & Confounder Stress Tests

### 1.1 Unmeasured Transcriptional Confounder Stress Test (`Expr_PC1-10` + 8 Master TFs, Corrected `N=1,045` All2D)
Projecting the top-10 transcriptome SVD principal components (fit solely on `Exploratory_Broad2D`) plus 8 master regulators/drivers (`MYC`, `NFE2L2`, `SOX10`, `PAX8`, `HNF4A`, `EMT_Index`, `TP53_mut`, `KRAS_hot`) onto held-out data (`results/adversarial/unmeasured_confounder_stress_test.csv`, `c3_c4_asymmetry_and_pc10_stress.csv`):
- **`PKA_Flux_Composite -> PRKAR1A` FAILS Holdout:** Shrinks 61.2% in All2D (`-0.1053 -> -0.0409`) and **loses significance in Holdout (`N=238`, `beta = -0.0430, p = 0.1728`)**. Combined with Sanger failures of `GNAI2` (`p=0.0458` / Huber `0.0568`) and `ACSL4` (`p=0.0567` / Huber `0.950`), the 3-gene composite is **abandoned**.
- **Single-Gene & Locus Survivors in Holdout `PC10+TF` (`N=238`):**
  - `PRKACA_Expr -> PRKAR1A`: `beta = -0.0897, p = 1.39e-3` (All2D `p = 5.52e-9`).
  - `Loss_6p21 -> TUBB4B`: `beta = -0.0947, p = 6.20e-3` (All2D `p = 1.73e-12`).
  - `ALAS1_Expr -> UROD` (`C3`): `beta = -0.1191, p = 1.35e-3` (All2D `p = 1.36e-6`).
  - `HMGCS1_Expr -> FDPS` (`C4`): `beta = -0.1331, p = 1.31e-3` (All2D `p = 2.55e-12`).

### 1.2 Global Aneuploidy (`FGA`), Chromosome `6q` Control, & `TUBB` Mediation (`C2`, Sanger `N=240`)
Responding directly to the Cancer Immunologist & Causal Inference critiques (`results/adversarial/c2_aneuploidy_6q_and_mediation.csv`):
- Removing the potential post-treatment mediator `Y_expr` (`TUBB4B` mRNA) strengthens `Loss_6p21 -> TUBB4B` (`Holdout beta = -0.0994, p = 1.90e-3`; `Sanger240 beta = -0.0794, p = 2.46e-6`).
- Controlling simultaneously for **global Fraction Genome Altered (`FGA`) and chromosome `6q` arm copy number** leaves `Loss_6p21 -> TUBB4B` virtually unchanged (`Exploratory beta = -0.0847, p = 1.89e-7`; `Holdout beta = -0.0958, p = 2.38e-3`; `Sanger240 beta = -0.0779, p = 7.00e-6`), ruling out global aneuploidy confounding in 2D models.
- Controlling for local `TUBB_CN` attenuates `Loss_6p21` by `69.6%` (Exploratory) and `59.8%` (Sanger240), and under the narrow `C2` identifiability audit (`c2_hla_vs_tubb_identifiability.csv`), `Loss_HLA` **collapses completely** (`Holdout p=0.213`, `Sanger240 p=0.717`), confirming non-identifiability from `TUBB` dosage.

### 1.3 Directional Causal Asymmetry & Lineage Jackknife (`All2D N=1,045`)
- **Unidirectional (`Forward << Reverse`):** `PRKACA->PRKAR1A` (`Fwd -0.0885, p=1.60e-13` vs `Rev +0.0337, p=0.183`), `ALAS1->UROD` (`Fwd -0.0987, p=1.89e-11` vs `Rev +0.0179, p=0.0174`), and `HMGCS1->FDPS` (`Fwd -0.1181, p=9.99e-14` vs `Rev +0.0198, p=0.327`).
- **Symmetric Bidirectional (`C2`):** `Neg_TUBB4B_Expr -> TUBB_Dep` (`beta = -0.2194, p = 1.39e-17`) is *larger* in magnitude than forward `Neg_TUBB_Expr -> TUBB4B_Dep` (`beta = -0.1684, p = 1.90e-23`), confirming reciprocal paralog buffering rather than a unidirectional 6p21 trap.

### 1.4 Corrected Growth-Format Audit (`0` DepMap 3D) & Authentic Sanger 3D Organoids (`N=155`)
- **Reclassification of Legacy `57`-Model `"3D"` Cohort:** All 57 DepMap 24Q4 models were `53 Mixed + 4 Unknown` `2DS` cell lines (`0` true 3D). Restricting to `41` strict donor-disjoint `2DS` models yields **null `C4` (`p=0.276`)** and null `C3` (`p=0.356`). Published Neiswender *et al.* 3D summary tables (`confirmatory_3d_vs_2d_context.csv`) confirm `PRKAR1A` dependency disappears in 3D (`-0.0187` vs `-0.1399`, `FDR = 2.53e-4`) and `SQLE` suffers a 2D serum artifact (`FDR = 0.0394`).
- **Authentic Sanger 3D Tumour Organoids (`N=155` unique donors, `161` paired CRISPR+RNA-seq):** `PRKACA -> PRKAR1A` is null (`beta_std = -0.0505, p = 0.5145`); `C3 ALAS1 -> UROD | Heme6` is **null (`beta_std = +0.0597, p = 0.527`, OOS RMSE +0.48% worse)**; `C4 HMGCS1 -> FDPS` (held per directive) is non-significant (`beta_std = -0.1075, p = 0.189`); and only known `Neg_TUBB_Expr -> TUBB4B` buffering replicates (`beta_std = -0.2198, p = 0.0118`).
- **PRISM 24Q2 (`confirmatory_prism_drugs.csv`):** Positive benchmark `NUTLIN-3` kills `TP53-WT` cells (`Delta = -0.530, q = 5.4e-13`). Conversely, **no investigational or approved drug reproduces synthetic-lethal sensitivity**: `C1` PDE/cAMP activators (`forskolin`, `colforsin`, `roflumilast`) fail FDR while adenosine antagonists (`CGS-15943 +0.582`, `MRS-1220 +0.465`) protect; `C2` `6p21`-loss cells **resist** microtubule agents (`plinabulin +0.573, q = 0.052`; `cevipabulin +0.745, q = 0.061`; `paclitaxel +0.523, q = 0.169`); and `SQLE`-high lines strongly resist statins (`simvastatin +1.721, p = 5.05e-9`).

## 2. Phase G Seven-Perspective Simulated AI Reviewer Verdicts

| Simulated AI Reviewer Persona | Verdict: `C1 (PKA_Flux -> PRKAR1A)` | Verdict: `C2 (6p21/HLA -> TUBB4B)` | Primary Falsification Grounds |
|---|---|---|---|
| **Molecular Oncologist** | `REJECT` | `DOWNGRADE_TO_HYPOTHESIS` | `GNAI2` inhibits cAMP; `ACSL4` is PUFA/ferroptosis; `PRKAR1A` is Carney TSG (`oe=0.058`); `C2` symmetric tubulin buffering + PRISM drug resistance. |
| **Computational Biologist** | `REJECT` | `DOWNGRADE_TO_HYPOTHESIS` | Post-selection FDR double-dipping (76,925 scan -> 251 BH pool); Sanger `M2_uncorr` missing; `C1` 3D collapse & Holdout `PC10+TF` failure (`p=0.173`). |
| **Cancer Immunologist** | `DOWNGRADE_TO_HYPOTHESIS` | `REJECT` | `C2` HLA-LOH in TCGA/MSK tracks WGD (`p=4.47e-247`) & Immune-C4 (`7.1%`) rather than CD8+ T-cell selection; 3D `Loss_6p21 p=0.310`; 0/53 PRISM hits. |
| **Biostatistician** | `REJECT` | `DOWNGRADE_TO_HYPOTHESIS` | High `C1` heterogeneity ($I^2 = 68.1\%$); `OR*` 14.0% Type-I tail; `Confirm_3D` small `N=57`; 45.2% MSK-50K attrition (`HR=1.049`); PRISM 36.4% Exp overlap. |
| **Causal Inference Specialist** | `DOWNGRADE_TO_HYPOTHESIS` | `REJECT` | Post-treatment `Y_expr` collider adjustment (TCGA `p=4.1e-18`); `C2` symmetric reverse buffering (`-0.220` vs `-0.168`); `C2` KICH/ACC positivity skew. |
| **Translational Medicine Researcher** | `REJECT` | `DOWNGRADE_TO_HYPOTHESIS` | Zero pocket (`known_drugs=0`); GTEx ubiquitous vital-organ expression (`PRKAR1A 59.6`, `TUBB4B 216.3 TPM`); PRISM resistance to tubulin drugs & statins. |
| **Sceptical Chief Editor** | `REJECT` | `DOWNGRADE_TO_HYPOTHESIS` | Strips all causal claims; rejects composite `C1`; recognizes `C2` as clean 2D genetic lead requiring 3D isogenic rescue + selective `TUBB4B` degrader. |

## 3. Final Hypothesis Disposition After Phase G & Prospective Go/No-Go Audit (`NO-GO`)
1. **`PKA_Flux_Composite -> PRKAR1A` (`C1`):** **ABANDONED / REJECTED.** Narrow `PRKACA_Expr -> PRKAR1A_Dep` is confirmed as a 2D-plastic artifact (collapsing in authentic Sanger 3D organoids `N=155, beta_std=-0.0505, p=0.5145`).
2. **`C2` (`HLA-LOH / 6p21.3 -> TUBB4B`):** **NO-GO (Fails Narrow Novelty & Identifiability Gate).** `TUBB–TUBB4B` buffering is published (`PMC12803112`) and replicates in authentic 3D organoids (`beta_std=-0.2198, p=0.0118`), whereas `Loss_HLA` collapses completely when adjusted for `TUBB_CN` and `6p_Flank_CN` (`Holdout p=0.213`, `Sanger240 p=0.717`).
3. **`C3` (`ALAS1 -> UROD`):** **NO-GO (Fails Pre-Frozen Prospective Unused & 3D Gates).** Fails beyond `Heme6` in both `U1` (`N=59, p=0.757`) and `U2` authentic 3D organoids (`N=155, beta_std=+0.0597, p=0.527`, OOS RMSE `+0.48%`).
4. **`C4` (`HMGCS1 -> FDPS`):** **ON HOLD PER DIRECTIVE** (note retrospective `2DS` cohort `N=41` is `p=0.276`, authentic 3D `N=155` `beta_std=-0.1075, p=0.189`, and `AchillesSummary` whole-model `r=0.390–0.433` already ranked `HMGCS1` #1). See [`docs/go_nogo_final_audit.md`](go_nogo_final_audit.md).
