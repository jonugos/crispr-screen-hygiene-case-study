# Deliverable 7: Mechanistic Models & 3D Structural Analysis (Phase F, Revised Post-Phase G)

> **Evidence Classification Notice:** All mechanisms below distinguish strictly between **computationally observed multi-cohort associations**, **3D structural pocket geometry** (experimentally determined X-ray crystallography), and **unproven experimental causal predictions** awaiting wet-lab rescue.

---

## 1. Revised Model A: `C2` (`6p21.3 HLA-A/B/C–TUBB` Co-Deletion $\to$ `TUBB4B` Paralog Buffering Lead)

- **Molecular Components:**
  - *6p21.3 MHC Class I & Class III Locus:* `HLA-A`, `HLA-B`, `HLA-C` co-localize tightly with `TUBB` ($\beta$-tubulin Class I, `ENSG00000196230`, UniProt `P07437`). In TCGA PanCanAtlas (`N = 9,573`), `HLA-A` and `TUBB` CNA correlate at `r = 0.9258` (`p < 1e-300`), and `Loss_6p21` drives cis-mRNA reduction of `TUBB` (`beta = +1.188, p < 1e-300`).
  - *Compensatory Paralog:* `TUBB4B` (chromosome 9q34.3, $\beta$IVb-tubulin, `ENSG00000188229`, UniProt `P68371`, `445 aa`), which shares near-identical microtubule, mitotic spindle, and cytokinetic bridge localization in HPA.
- **Proposed Mechanism & Competing Alternatives:**
  1. *Collateral Paralog Buffering:* Hemizygous or focal `6p21.3` copy-number loss (observed alongside Class I HLA-LOH in `25.35%` of `29,799` MSK-IMPACT 50K tumors, enriched in metastases `28.60%` vs `23.74%`) lowers `TUBB` gene dosage, prompting transcriptional compensation via `TUBB4B` mRNA (`TCGA beta = -0.535, p = 8.15e-46`) and heightened 2D genetic reliance on `TUBB4B` (`ValOnly3_RE p = 2.46e-9`, surviving `FGA + 6q` control in Holdout `p = 2.38e-3` and Sanger240 `p = 7.00e-6`), while `Neg_TUBB_Expr -> TUBB4B` also replicates in authentic Sanger 3D organoids (`N = 155, beta_std = -0.2198, p = 0.0118`).
  2. *Competing Mechanisms Supported by Phase G & Narrow C2 Audit:*
     - **Non-Identifiability vs Known `TUBB–TUBB4B` Buffering (`PMC12803112`):** Controlling for `TUBB_CN` and `6p_Flank_CN` drives `Loss_HLA` to null (`Holdout p=0.213, Sanger240 p=0.717`), and authentic 3D organoid `Neg_TUBB_Expr -> TUBB4B` buffering aligns with published `TUBB–TUBB4B` paralog buffering without novel HLA-LOH specificity.
     - **Symmetric Paralog Switching:** Reverse asymmetry (`Neg_TUBB4B_Expr -> TUBB_Dep beta = -0.2194` vs forward `-0.1684`) indicates reciprocal $\beta$-tubulin redundancy rather than a unidirectional 6p21 trap.
     - **Post-Transcriptional Tubulin Autoregulation (TTC5):** CPTAC MS proteomics reveals weak or absent `TUBB_CNA -> TUBB_Prot` correlation in `COAD` (`r = 0.153, p = 0.140`) and `Brain` (`r = 0.084, p = 0.249`), showing protein homeostasis frequently buffers single-copy `TUBB` DNA loss.
     - **Linked `6p21.3` Passenger Pleiotropy:** Controlling for `TUBB_Expr` only mediates `7.3%–12.1%` of `Loss_6p21 -> TUBB4B`, whereas `TUBB_CN` absorbs `59.8%–69.6%`.
- **Falsification Status:** Fails Go/No-Go novelty and identifiability gate (`NO-GO`); no `HLA`-specific `TUBB4B` experiment is justified without separating `HLA` from `TUBB` CN.

---

## 2. Revised Model B: `C4` (`HMGCS1 -> FDPS`, On Hold) & `C3` (`ALAS1 -> UROD`, Rejected Beyond `Heme6`)

Rather than starvation by blocking upstream supply, blocking a downstream intermediate-processing enzyme ($E_{\text{down}}$) in cells driving high upstream flux ($E_{\text{up}}$) forces accumulation of chemically reactive or detergent intermediates:
- **`C4` Mevalonate Bottleneck (`HMGCS1 -> FDPS`, On Hold):**
  - *Mechanism:* High `HMGCS1` expression correlates with `FDPS` sensitivity across 2D cohorts (`Holdout p=1.48e-4`, `Sanger240 p=3.69e-5`, `ValOnly3_RE p=1.07e-8`), surviving `Holdout PC10+TF` (`p=1.31e-3`) and exhibiting unidirectional asymmetry (`Fwd beta=-0.1181, p=9.99e-14` vs `Rev beta=+0.0198, p=0.327`).
  - *Correction & Caveat:* After reclassifying the mislabeled `57` `"3D"` cohort as `41` strict-disjoint `2DS` lines, `C4` is non-significant (`beta=-0.1223, p=0.276`), in authentic Sanger 3D organoids (`N=155`) it is non-significant (`beta_std=-0.1075, p=0.189`), `AchillesSummary` whole-model `r=0.390–0.433` already ranked `HMGCS1` #1, and `C4` remains on hold per directive.
- **`C3` Porphyrin/Heme Bottleneck (`ALAS1 -> UROD`, Rejected in Prospective Audit):**
  - *2D Retro Association vs 3D & Pathway Collapse:* Although `ALAS1_Expr -> UROD` replicated in retrospective 2D cohorts (`Holdout p=5.78e-6`, `Sanger240 p=6.28e-3`, `ValOnly3_RE p=4.25e-8`, `Holdout PC10+TF p=1.35e-3`), **it fails pre-frozen prospective validation beyond `Heme6`**: in unused Sanger CMP CRISPR (`N=59, p=0.757`) and authentic Sanger 3D organoids (`N=155, r(ALAS1, Heme6)=0.688`), `ALAS1 | Heme6` collapses to `+0.0597 SD (p=0.527, OOS RMSE +0.48% worse)` while `Heme6` carries the heme-pathway signal (`p=0.0164`).

---

## 3. Revised Model C: `C1` Narrowed to 2D-Restricted `PRKACA -> PRKAR1A` Stoichiometric Brake (Post-Hoc `PKA_Flux_Composite` Abandoned) & 3D Structural Analysis (`5KJZ`)

- **Why `PKA_Flux_Composite` Was Abandoned:** Averaging `GNAI2` (which encodes Gi$\alpha$2, *inhibiting* adenylyl cyclase), `ACSL4` (ferroptosis/PUFA acyl-CoA synthetase), and `PRKACA` lacked causal coherence, failed Holdout `PC10+TF` (`p=0.1728`), and failed Sanger replication for `GNAI2` (`p=0.0658`) and `ACSL4` (`p=0.0524`).
- **Narrow Surviving Phenomenon (`PRKACA_Expr -> PRKAR1A_Dep` in 2D Adherent Plastic):** Unidirectional (`Fwd p=2.07e-13` vs `Rev p=0.202`), isoform-specific to regulatory subunit `PRKAR1A` ($RI\alpha$, UniProt `P10644`, `381 aa`, `p=1.15e-17` vs `PRKAR1B p=0.155`, `PRKAR2B p=0.729`), and survives Holdout `PC10+TF` (`p=1.40e-3`) and Sanger (`p=2.86e-6`). Stoichiometrically, excess PKA catalytic subunit $C\alpha$ (`PRKACA`) in 2D adherent cells requires $RI\alpha$ regulatory clamping; loss of $RI\alpha$ releases unrestrained $C\alpha$ kinase activity.
- **3D Experimental Crystallography Inspection (`structures/pdb_00005kjz.cif` in Mol*):**
  - Human `PRKAR1A` CNB-B regulatory domain (`1.35 Å`, chain `A`, residues `233–381`) bound to cyclic nucleotide analog `PCG` (`A:401`) was loaded in `structural-biology_structure_viewer_mcp` and annotated across **16 ligand-contact residues (`<4.5 Å`)**: `A 283, 302, 304, 315–316, 323–328, 335–337, 339, 373` (phosphate-binding cassette harboring canonical `Gly325`–`Arg335`–`Ala336`–`Glu324` cAMP-latch motif).
  - Structural & translational caveat: Open Targets confirms `PRKAR1A` has `0` approved/clinical inhibitors (`High-Quality Pocket = false` for selective tumor inhibition, because cAMP pockets in $RI\alpha$/$RII\alpha$ trigger systemic PKA release across normal tissues). Furthermore, `PRKAR1A` CRISPR dependency **vanishes in Neiswender 3D organoids** (`-0.0187` vs `-0.1399` in 2D, `FDR = 2.53e-4`), `PRKACA -> PRKAR1A` is null in **authentic Sanger 3D tumour organoids (`N = 155, beta_std = -0.0505, p = 0.5145`)**, and PRISM 24Q2 cAMP activators (`forskolin`, `colforsin`) fail FDR `< 0.05`.
