# Deliverable 3: Detailed Evidence and Novelty Assessment of the 5 Leading Hypotheses (Phase C & D)

All literature and clinical trial checks below were executed programmatically via `europepmc_api.py` and `clinical_trials_api.py` (saved in `results/novelty/`). Positive calibration benchmarks (*UGDH–UXS1*, *SLC34A2–XPR1*, *CDS1–CDS2*, *MTAP–PRMT5*, *WGD–KIF18A*, *GPX4–EMT*, *FOCAD–PELO*) were explicitly classified as **Category 1 (Already Established)** (`epmc_pos_controls.json`, 391 hits, e.g. `https://europepmc.org/article/MED/42928170`, `https://europepmc.org/article/MED/42107063`) and excluded from novel claims.

---

## Summary Table of the 5 Pre-Registered Leading Programs

| Program | Hypothesis IDs | Cross-Disciplinary Bridge | EPMC Hits | Novelty Class (1–5) | Uncertainty-Adjusted Score | Primary Falsification Gate |
|---|---|---|---:|---:|---:|---|
| **L1** | `H001` | Immunogenomics × Evolutionary Biology | 50 (0 specific to 6p21 Class III collateral trap) | **4** | 8.515 | `M2_q_BH_global < 0.01`, ≥4 lineages, uncorrected CRISPR & cis-dosage mediation |
| **L2** | `H010`–`H017`, `H020`, `H054` | Intoxication IEMs / CDG / CASTOR × Systems Oncology | 32–99 across sub-queries (0 linking PAP/MPDU1/CASTOR Faucet→Drain to pan-cancer DepMap) | **5** | 8.727–8.737 | `M2_q_BH_global < 0.01`, non-pan-essential (`Median_Y_Xlow > -0.50`), `M2_uncorr_p < 0.05`, ≥4 lineages |
| **L3** | `H021`–`H022` | Information Theory × Epigenetics | 14 (0 linking SETD2/ARID1A to PAXT/MTREX/NXT1) | **4** | 8.139 | Survives lineage + growth-rate adjustment (`M2_q_BH_global < 0.01`) |
| **L4** | `H029`–`H030`, `H044` | Developmental Plasticity × Membrane Biophysics | 68 (isolated single-lineage studies; 0 pan-cancer 3D+serum-controlled) | **4** | 8.319 | Survives lineage adjustment AND persists in 3D organoids independent of serum |
| **L5** | `H002`, `H046`–`H047`, `H049` | Complex Adaptive Systems × Chromosomal Evolution | 21 (`NCT03268954` unstratified pevonedistat; 0 WGD-stratified NAE1/SAE1) | **3–4** | 8.05–8.12 | Selective WGD/FGA dependency after proliferation & lineage adjustment |

---

## Detailed Program Assessments

### L1 (`H001`): The MHC Class III 6p21.3 Collateral Trap of HLA-LOH Immune Escape
- **Biological Rationale**: Somatic LOH/deletion of 6p21.3 (`HLA-A/B/C`) allows tumors to escape CD8+ T-cell recognition, but simultaneously co-deletes embedded MHC Class III housekeeping genes (`SKIV2L`, `LSM2`, `VARS1`, `CSNK2B`, `BAG6`, `TUBB`, `ABCF1`, `DXO`, `PPP1R10`, `RPS18`, `BRD2`, `CLIC1`).
- **Novelty Verification (`epmc_L1_6p21.json`)**: Query returned 50 open-access articles (e.g., `https://europepmc.org/article/MED/42384257`, `https://europepmc.org/article/MED/42776262`, `https://europepmc.org/article/MED/40392315`), none of which test systematic pan-cancer CYCLOPS haploinsufficiency or paralog synthetic lethality across 6p21.3 MHC Class III genes in HLA-loss tumors.
- **Classification**: **Category 4** (isolated immunogenomics and CYCLOPS concepts not yet integrated).

### L2 (`H010`–`H017`, `H020`, `H054`): Intoxication IEM / CDG / CASTOR "Faucet → Drain" Self-Poisoning Traps
- **Biological Rationale**: Unlike nutrient-starvation "faucet" inhibitors that fail in trials (`NCT04265534` telaglenastat, `NCT02752074` epacadostat, `NCT02882321` IACS-010759), blocking a downstream detoxifier/flippase/phosphatase ($E_{\text{down}}$) in tumors overexpressing its upstream flux generator ($E_{\text{up}}$) forces accumulation of cell-impermeant toxic intermediates (e.g., PAP inhibiting XRN1/2 upon `BPNT1` loss in `PAPSS1/2`-high tumors; dolichol-P trapping upon `MPDU1`/`RFT1` loss in `DPAGT1`/`DPM1`-high tumors; CoA sequestration upon `HIBCH`/`ECHS1`/`MMUT` loss in `BCAT1`-high tumors).
- **Novelty Verification (`epmc_L2_sulfation.json`, `epmc_L2_dolichol.json`, `epmc_L2_castor.json`)**:
  - *Sulfation (`PAPSS1/2` + `BPNT1/SLC35B2`)*: 32 hits (`https://europepmc.org/article/MED/42882838`, `https://europepmc.org/article/MED/43027342`, `https://europepmc.org/article/MED/35854076`); zero investigate PAP self-poisoning synthetic lethality via `BPNT1` or `SLC35B2` in cancer.
  - *Dolichol/CDG (`DPAGT1/DPM1` + `MPDU1/RFT1`)*: 56 hits; PMID `36166480` (`https://europepmc.org/article/MED/36166480`, 2022) identified `DPM1` as an ER-stress modifier of `DPAGT1` deficiency in a model screen, whereas `MPDU1`/`RFT1` flippase trapping in `DPAGT1/DPM`-high human tumors is uncharacterized.
  - *CASTOR (`HIBCH/ECHS1/MMUT` + `BCAT1/BCKDHA`)*: 99 hits (`https://europepmc.org/article/MED/39025852` targeting valine catabolism in prostate cancer; zero testing pan-cancer `BCAT1→HIBCH/ECHS1` CoA sequestration synthetic lethality).
- **Classification**: **Category 5** (potentially genuinely novel cross-disciplinary translation from pediatric intoxication IEMs, plus unbiased Reactome scan `H020`).

### L3 (`H021`–`H022`): Transcriptional Entropy & Nuclear RNA Quality-Control Bottlenecks
- **Biological Rationale**: Loss of `SETD2`, `ARID1A`, `SMARCA4`, or `BAP1`, or `MYC` amplification elevates cryptic intragenic transcription and intron retention, potentially saturating `MTREX/ZFC3H1/EXOSC` nuclear exosome or `SMG1/UPF1` NMD.
- **Novelty Verification (`epmc_L3_entropy.json`)**: 14 hits (`https://europepmc.org/article/MED/40682778` retained introns in RCC; `https://europepmc.org/article/MED/36335095` `SMG6` in `LATS2`-inactivated mesothelioma). No study establishes pan-cancer `SETD2/ARID1A` → `MTREX/ZFC3H1` dependency.
- **Classification**: **Category 4**.

### L4 (`H029`–`H030`, `H044`): 3D-Preserved, Non-GPX4, Non-CDS2 Mesenchymal Vulnerabilities
- **Biological Rationale**: Dedifferentiated mesenchymal cells undergo glycosphingolipid (`UGCG`), proteoglycan (`EXT1`, `SLC35B2`, `CHST11`), and integrin/focal-adhesion rewiring that may remain essential in 3D organoids even when lipid-media artifacts (*MSMO1*) are controlled.
- **Novelty Verification (`epmc_L4_mesenchymal.json`)**: 68 hits (`https://europepmc.org/article/MED/42835134`, `https://europepmc.org/article/MED/41438585`, `https://europepmc.org/article/MED/39674092` on `UGCG` in breast cancer). Pan-cancer 3D-preserved + serum-controlled mesenchymal selectivity outside `GPX4` and `CDS2` remains unresolved.
- **Classification**: **Category 4**.

### L5 (`H002`, `H046`–`H047`, `H049`): WGD / High-Aneuploidy Non-Mitotic Proteostasis
- **Biological Rationale**: WGD+ tumors generate stoichiometric protein-complex imbalance requiring neddylation (`NAE1/UBA3`), SUMOylation (`SAE1/UBA2`), `VCP`, or ESCRT-III (`CHMP4B/7`).
- **Novelty Verification (`epmc_L5_wgd.json`, `ct_pevonedistat.json`)**: 21 hits (`https://europepmc.org/article/MED/43028227`, `https://europepmc.org/article/MED/38781347`); clinical trials (`NCT03268954`, `NCT04090736`) tested pevonedistat without WGD stratification.
## Post-Discovery Literature Gate (`gate_*.json`) & Phase G Novelty Recalibration

After exploratory screening (`src/02`), targeted Europe PMC queries (`gate_*.json`) audited specific emerging pairs:
- **C1 (`gate_L2_PRKAR1A_GNAI2.json`, 8 hits)**: Retrieved [PMID:36692000](https://europepmc.org/article/MED/36692000) (*Oncogenic PKA signaling increases c-MYC protein expression through multiple targetable mechanisms*, eLife 2023) and [PMID:41669566](https://europepmc.org/article/MED/41669566). Combined with Carney complex tumor-suppressor literature, Phase G reviewers concluded that grouping inhibitory `GNAI2`, lipid enzyme `ACSL4`, and `PRKACA` post-hoc from `R-HSA-422356` / `R-HSA-163359` misrepresents canonical PKA holoenzyme stoichiometry (`PRKACA -> PRKAR1A`). Consequently, `PKA_Flux_Composite` was **abandoned**, and `PRKACA -> PRKAR1A` was reclassified to **Category 3 (Partially supported stoichiometry, 2D-restricted)**.
- **C2 (`gate_L1_TUBB4B_6p21.json`, 399 hits; [PMID:37350942](https://europepmc.org/article/MED/37350942))**: Paralog synthetic lethality and 6p21 HLA-LOH are individually established; symmetric `TUBB <-> TUBB4B` buffering places `C2` in **Category 3–4 (2D genetic collateral-buffering lead lacking 3D and isoform-selective drug proof)**.
- **C3 (`ALAS1 -> UROD`, `gate_L2_ALAS1_UROD.json`, 126 hits, e.g. [PMID:42213346](https://europepmc.org/article/MED/42213346), [PMID:42705539](https://europepmc.org/article/MED/42705539)) & C4 (`HMGCS1 -> FDPS`)**: Retain **Category 4** cross-disciplinary status (unidirectional metabolic intermediate overload / "Faucet → Drain" hypotheses translated from porphyria / mevalonate biochemistry to pan-cancer genetic stratification).
- **C5 (`ALG1 -> MPDU1`, `gate_L2_ALG1_MPDU1.json`, 9 hits)**: **Rejected** upon Sanger Project SCORE falsification (`M2_p = 0.901`).
