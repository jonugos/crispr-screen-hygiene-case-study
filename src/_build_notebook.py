"""Build a fully narrated, reproducible Jupyter notebook following ml-best-practices.

Strictly pairs every executable code cell with an analytical markdown cell,
avoids blocked DLL imports (uses numpy/pandas/scipy/matplotlib/stats_utils),
and executes cleanly end-to-end against locked partitions and computed results.
"""

from __future__ import annotations

from pathlib import Path
import nbformat as nbf

ROOT = Path(__file__).resolve().parents[1]
NB_DIR = ROOT / "notebooks"
NB_DIR.mkdir(parents=True, exist_ok=True)
NB_PATH = NB_DIR / "cancer_discovery_walkthrough.ipynb"


def build_notebook() -> None:
    nb = nbf.v4.new_notebook()
    cells = []

    def md(txt: str) -> None:
        cells.append(nbf.v4.new_markdown_cell(txt.strip()))

    def code(src: str) -> None:
        cells.append(nbf.v4.new_code_cell(src.strip()))

    # Title
    md("""
# Pan-Cancer Computational Discovery, Adversarial Falsification & Go/No-Go Lead Audit

**Scope:** Reproducible walkthrough across DepMap 24Q4 (with `Mixed/Unknown` 2DS reclassified out of `"3D"`), Sanger Project SCORE (`N=240` strictly donor/derivative-disjoint), authentic Wellcome Sanger 3D Tumour-Derived Organoids (`N=155` unique donors), unused Sanger CMP CRISPR (`N=59`), PRISM Repurposing 24Q2, TCGA PanCanAtlas, CPTAC Proteomics, MSK-IMPACT 50K, GTEx v10, simulated 7-perspective critique, and the pre-registered prospective Go/No-Go audit (`C3`, `C2`; `C4` on hold).

**Core Operating Principle:** Every code cell below is immediately followed by an analytical interpretation cell enforcing strict zero-leakage separation (`SEED = 20261130`), automated growth-format/donor-derivative checks, calibration against positive/negative controls, and conservative scientific reporting.
""")

    # Section 1: Provenance, Missingness & Partition Lock
    code("""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path("..").resolve()
sys.path.insert(0, str(ROOT / "src"))

manifest = json.loads((ROOT / "data" / "partitions" / "cohort_lock_manifest.json").read_text(encoding="utf-8"))
qc_audit = json.loads((ROOT / "results" / "missingness_and_qc_audit.json").read_text(encoding="utf-8"))

print("=== Cohort Partition Counts ===")
for k, v in manifest["counts"].items():
    print(f"  {k}: {v}")

print("\\n=== Zero-Leakage Overlap Assertions ===")
for k, v in manifest["overlap_assertions"].items():
    print(f"  {k}: {v}")

assert manifest["overlap_assertions"]["Exploratory_vs_Holdout_Model_overlap"] == 0
assert manifest["overlap_assertions"]["Exploratory_vs_Holdout_Patient_overlap"] == 0
assert manifest["overlap_assertions"]["Exploratory_vs_Sanger_Model_overlap"] == 0
assert manifest["overlap_assertions"]["Holdout_vs_Sanger_Strict_DonorDerivative_overlap"] == 0
assert manifest["overlap_assertions"]["All_4_MutuallyExclusive_2D_DonorDerivative_overlap"] == 0
assert manifest["overlap_assertions"]["Exploratory_vs_3DOrganoid_Model_overlap"] == 0

cov = pd.read_parquet(ROOT / "data" / "processed" / "model_covariates.parquet")
print(f"\\nCovariate matrix shape: {cov.shape}")
print("Covariate missingness (%):")
print((cov.isna().mean() * 100.0).round(2).to_string())
""")

    md("""
### Analytical Interpretation — Section 1 (Data Governance & Partition Lock)
- **Strict Zero-Leakage Separation Verified:** Donor- and derivative-grouped splitting (`SEED = 20261130`) locks **567 models (547 unique patients)** in `Exploratory_Broad2D`, **238 models (234 unique patients)** in `Holdout_Broad2D`, **240 strictly donor/derivative-disjoint models** in `Confirm_Sanger_StrictDisjoint` (excluding 4 Holdout derivatives from the legacy 244 count and all Broad overlaps), and **41 strictly disjoint models** in `Confirm_MixedUnknown_2DS_Disjoint` (`1,086` unique 2D models across the 4 mutually exclusive partitions; `1,045` pooled across Exploratory + Holdout + Sanger Strict Disjoint) with **zero donor or derivative overlap** across all 4 cohorts.
- **Growth-Format Pipeline Correction (0 Authentic 3D in DepMap 24Q4):** Automated growth-format verification proves that the legacy `57`-model `"Confirm_3D_Organoids"` cohort in DepMap 24Q4 consisted entirely of **`53` `Mixed` and `4` `Unknown` `2DS` suspension/adherent cell lines** (`0` true 3D organoids in DepMap 24Q4 paired CRISPR/RNA-seq/CN matrices). Authentic 3D validation is therefore supplied independently by the **Wellcome Sanger Tumour-Derived Organoid Biobank** (`s41586-026-10830-y`, `161` paired CRISPR+RNA-seq lines = **`155` unique donors**, zero overlap with Broad/Sanger 2D), supplemented by **59 donor-disjoint unused Sanger CMP 2D CRISPR+RNA-seq models**.
- **Imputation Hygiene:** Technical covariates (`GrowthRate_Mean` and `Cas9Efficacy_Mean`) are imputed strictly using `Exploratory_Broad2D` medians during confirmatory regression, avoiding holdout distribution leakage. Note that missing `Cas9Efficacy_Mean` in Sanger-only models is disclosed as a methodological limitation.
""")

    # Section 2: Exploratory Discovery & Benchmark Calibration
    code("""
exp_df = pd.read_csv(ROOT / "results" / "exploratory_broad2d_all_results.csv")
pos_b = exp_df[exp_df["Family"] == "Benchmark_Positive"].copy()
neg_or = exp_df[exp_df["Family"] == "Benchmark_Negative_OR"].copy()
cand = exp_df[~exp_df["Family"].isin(["Benchmark_Positive", "Benchmark_Negative_OR"])].copy()

print(f"Exploratory tests total: {len(exp_df)} (Curated/Scan candidates: {len(cand)}, Pos benchmarks: {len(pos_b)}, OR* neg controls: {len(neg_or)})")
print(f"Non-benchmark FDR < 0.05 hits (M2_beta < 0): {((cand['M2_q_BH_global'] < 0.05) & (cand['M2_beta_lineage_adj'] < 0)).sum()}")

print("\\n=== Positive Synthetic-Lethality Benchmark Calibration ===")
cols = ["Predictor_X", "Target_Y", "N", "M2_beta_lineage_adj", "M2_p", "M3_AIPW_ATE", "M3_E_value"]
print(pos_b[cols].sort_values("M2_p").to_string(index=False))

print("\\n=== Olfactory Receptor Negative Control Calibration (N=50) ===")
print(f"  Median M2_beta = {neg_or['M2_beta_lineage_adj'].median():.5f}")
print(f"  Median M2_p    = {neg_or['M2_p'].median():.4f}")
print(f"  False positives at p < 0.05: {(neg_or['M2_p'] < 0.05).sum()}/{len(neg_or)} ({(neg_or['M2_p'] < 0.05).mean()*100:.1f}%)")
""")

    md("""
### Analytical Interpretation — Section 2 (Benchmark Calibration & Screen Yield)
- **Positive Controls Recovered:** Six of seven known synthetic-lethal benchmarks (*CDS1*-low→*CDS2* `p=1.96e-49`, *UGDH*→*UXS1* `p=1.34e-11`, *SLC34A2*→*XPR1* `p=2.25e-7`, *MTAP*→*PRMT5* `p=4.66e-7`, *EMT*→*GPX4* `p=9.13e-5`, and *FOCAD*→*PELO* `p=1.73e-4`) calibrate cleanly with strong negative `M2_beta` and `M3_E_value` (`2.79`–`12.64`). Continuous FGA proxy vs *KIF18A* is null (`p=0.875`), confirming WGD-specific status rather than continuous chromosomal instability drives *KIF18A* sensitivity.
- **Biostatistical Caveat on Negative Controls:** Median `OR*` negative control `M2_p = 0.6066` (`beta = 0.0029`), confirming zero systematic negative bias, though **7/50 (14.0%)** reached nominal `p < 0.05` (with 3 non-olfactory `OR*` prefix matches: `ORC4`, `ORC6`, `ORAI3`; `5/47 = 10.6%` among true OR genes). Global BH-FDR within the exploratory table covers the **251 curated + top-scan pairs**, whereas the unbiased Reactome intra-pathway metabolic screen evaluated **76,925 pairs**.
""")

    # Section 3: Multi-Cohort Functional Replication & 3D/Serum Context
    code("""
rep_df = pd.read_csv(ROOT / "results" / "confirmatory_functional_replication.csv")
meta_df = pd.read_csv(ROOT / "results" / "adversarial" / "cross_cohort_meta_analysis.csv")
ctx3d = pd.read_csv(ROOT / "results" / "confirmatory_3d_vs_2d_context.csv")
serum_df = pd.read_csv(ROOT / "results" / "confirmatory_serum_artifact_context.csv")

focus = [
    ("C1_PKA_SignalingTrap", "PKA_Flux_Composite", "PRKAR1A"),
    ("C1_PKA_SignalingTrap", "PRKACA_Expr", "PRKAR1A"),
    ("C2_6p21_HLA_TUBB4B", "Loss_6p21_3_NegCN", "TUBB4B"),
    ("C2_6p21_HLA_TUBB4B", "Neg_TUBB_Expr", "TUBB4B"),
    ("C3_Porphyrin_ALAS1_UROD", "ALAS1_Expr", "UROD"),
    ("C4_Mevalonate_SQLE_FDPS", "HMGCS1_Expr", "FDPS"),
    ("C4_Mevalonate_SQLE_FDPS", "SQLE_Expr", "FDPS"),
    ("C5_Dolichol_ALG1_MPDU1", "ALG1_Expr", "MPDU1"),
]

print("=== Confirmatory Multi-Cohort Replication Summary ===")
for prog, px, py in focus:
    sub = rep_df[(rep_df["Program"] == prog) & (rep_df["Predictor_X"] == px) & (rep_df["Target_Y"] == py)]
    m_row = meta_df[(meta_df["Predictor_X"] == px) & (meta_df["Target_Y"] == py)]
    val_p = float(m_row.iloc[0]["ValOnly3_RE_p"]) if len(m_row) else np.nan
    val_i2 = float(m_row.iloc[0]["ValOnly3_I2"]) if len(m_row) else np.nan
    print(f"\\n{prog} | {px} -> {py}  (ValOnly3 RE p={val_p:.2e}, I2={val_i2:.1f}%)")
    for _, r in sub[sub["Cohort"].isin(["Exploratory_Broad2D", "Holdout_Broad2D", "Confirm_Sanger_StrictDisjoint", "Confirm_MixedUnknown_2DS_Disjoint"])].iterrows():
        print(f"  {r['Cohort']:33s} N={int(r['N']):3d} | M2_beta={r['M2_beta']:+.4f} (p={r['M2_p']:.2e}, q={r['M2_q_BH_cohort']:.2e}) | Huber p={r['M2_huber_p']:.2e}")

print("\\n=== Authentic Sanger 3D Tumour Organoids (N=155 Unique Donors) Supplementary Check ===")
auth3d = pd.read_csv(ROOT / "results" / "go_nogo_audit" / "authentic_organoid_pipeline_resolution.csv")
print(auth3d.to_string(index=False))

print("\\n=== NextGen '3D Label' (Actually Mixed/Unknown 2DS in 24Q4) vs 2D Adherent Essentiality Shift ===")
print(ctx3d[ctx3d["Gene"].isin(["PRKAR1A", "TUBB4B", "UROD", "FDPS", "SQLE", "MSMO1", "GPX4", "PTK2"])][["Gene", "OrganoidsMean", "AdherentMean", "MeanDifference", "MannWhitneyFDR"]].to_string(index=False))

print("\\n=== Serum Media Artifact Check (Neiswender et al. 2026) ===")
print(serum_df[["Gene", "coefficient", "pvalue", "FDR", "true_serum_mean", "true_serum_free_mean"]].to_string(index=False))
""")

    md("""
### Analytical Interpretation — Section 3 (Functional Replication, Authentic 3D Organoids, and Media Context)
- **`C2` (`Loss_6p21_3_NegCN -> TUBB4B`)** replicates across Holdout 2D (`beta=-0.0958, p=2.64e-3`) and strictly disjoint Sanger 2D (`N=240`, `beta=-0.0795, p=5.32e-7`; combined `ValOnly3_RE = -0.0815, p = 2.46e-9, I^2 = 0.0%`), with zero serum-lipid artifact (`p = 0.298, FDR = 0.654`), and its known `Neg_TUBB_Expr -> TUBB4B` buffering link holds in authentic Sanger 3D organoids (`N=155, beta_std = -0.2198, p = 0.0118`; note `HLA-A/B` deep deletions are virtually absent in `N=155` CMP organoid calls).
- **`C1` Divergence Between Composite and Core `PRKACA`:** While `PKA_Flux_Composite` replicates in Holdout (`p=1.49e-4`) and Sanger Strictly Disjoint 2D (`p=4.61e-5`), it fails `PC10+TF` confounding in Holdout (`p=0.1728`). Only `PRKACA -> PRKAR1A` survives 2D confounding (`Holdout p=1.39e-3`), and **collapses in authentic 3D organoids (`N=155, beta_std = -0.0505, p = 0.5145`)**, confirming a 2D-plastic PKA stoichiometric artifact.
- **Corrected 2DS Context (`C4` & `C3`):** Once reclassified as `Confirm_MixedUnknown_2DS_Disjoint` (`N=41`), `C4` (`HMGCS1 -> FDPS`) is non-significant (`beta=-0.1223, p=0.276`), while in authentic 3D organoids (`N=155`) `HMGCS1 -> FDPS` shows `beta_std = -0.1075 (p = 0.189)` marginally and `-0.2140 (p = 0.154)` given `MVA20` (`C4` remains on hold per directive). Disjoint 2D `ValOnly3_RE` for `C4` is `-0.1139 (p=1.07e-8)` and for `C3` (`ALAS1 -> UROD`) is `-0.1042 (p=4.25e-8)`. `C5` (`ALG1 -> MPDU1`) failed Sanger (`p=0.924`) and is rejected.
""")

    # Section 4: Pharmacology (PRISM), Human Tumors (TCGA/CPTAC/MSK), & Selectivity (GTEx)
    code("""
prism = pd.read_csv(ROOT / "results" / "confirmatory_prism_drugs.csv")
tcga_sum = json.loads((ROOT / "results" / "tcga_pancan_summary.json").read_text(encoding="utf-8"))
msk_sum = json.loads((ROOT / "results" / "msk_clinical_validation_summary.json").read_text(encoding="utf-8"))
cptac = pd.read_csv(ROOT / "results" / "cptac_proteogenomic_validation.csv")
sel = json.loads((ROOT / "results" / "selectivity_pharmacology" / "selectivity_pharmacology_summary.json").read_text(encoding="utf-8"))

print("=== PRISM 24Q2 Pharmacological Reality Check (Top Hits per Group) ===")
for grp in ["NegCtrl_MDM2_TP53WT", "C1_PKA_cAMP_PDE", "C2_6p21_Microtubule", "C4_Mevalonate_Bisphosph_Statin"]:
    sub = prism[prism["Group"] == grp].sort_values("M2_p").head(4)
    print(f"\\n[{grp}]")
    print(sub[["Drug_Name", "MOA", "N", "Delta_LFC_HighMinusLow", "M2_beta_lineage_growth", "M2_p", "M2_q_BH_within_group"]].to_string(index=False))

print("\\n=== TCGA PanCanAtlas (N=9,573) & MSK-IMPACT 50K Summary ===")
print("  TCGA C2 HLA-A vs TUBB CNA r:", round(tcga_sum["C2_TCGA"]["CNA_HLA_A_vs_TUBB_Pearson_r"], 4))
print("  TCGA C2 Loss_6p21 prevalence (%):", round(tcga_sum["C2_TCGA"]["Loss_6p21_prevalence_pct"], 2))
print("  TCGA C1 PKA_Flux vs PRKAR1A RNA beta:", round(tcga_sum["C1_TCGA"]["RNA_PRKAR1A_vs_PKA_Flux_beta_adj"], 4), "p=", tcga_sum["C1_TCGA"]["RNA_PRKAR1A_vs_PKA_Flux_p_adj"])
print("  TCGA C1 PRKAR1A mut Q4 vs Q1 Fisher p:", tcga_sum["C1_TCGA"]["PRKAR1A_mut_Fisher_p"])
m50 = msk_sum["msk_impact_50k_2026"]
print(f"  MSK-50K Evaluable HLA-LOH: {m50['hla_loh_evaluable_samples']:,} | Rate={m50['overall_hla_loh_rate_pct']}% | WGD={m50['hla_loh_WGD_pct']}% vs Diploid={m50['hla_loh_diploid_pct']}% (p={m50['hla_loh_WGD_fisher_p']:.2e})")

print("\\n=== GTEx v10 Normal Tissue Expression Summary (54 Tissues) ===")
for g, d in sel["gtex_54_tissues"].items():
    print(f"  {g:8s} median={d['median_across_tissues']:6.2f} TPM (range {d['min']:.2f} - {d['max']:.2f}; top={d['top5'][0][0]})")
""")

    md("""
### Analytical Interpretation — Section 4 (Pharmacology, Patient Multi-Omics, & Therapeutic Window)
- **PRISM Pharmacological Reality Check Refutes Direct Chemical Mimicry Today:** Positive benchmark `NUTLIN-3` (`TP53-WT` sensitivity `Delta=-0.530, q=5.4e-13`) confirms assay integrity, but in `C1`, direct adenylyl cyclase activators (`forskolin`, `colforsin`) and PDE4 inhibitors (`roflumilast`) fail FDR `q < 0.05`, while adenosine antagonists (`CGS-15943`, `MRS-1220`) confer *resistance*. In `C2`, 0/53 tubulin drugs sensitize `6p21`-loss cells at FDR `< 0.05`—instead, **plinabulin (`+0.573, q=0.052`), cevipabulin (`+0.745, q=0.061`), and paclitaxel (`+0.523, q=0.169`) exhibit resistance**.
- **Human Tumor Genomics:** TCGA (`N=9,573`) confirms tight `HLA-A`/`TUBB` co-deletion (`r=0.9258`) and compensatory `TUBB4B` mRNA elevation (`beta=-0.535, p=8.15e-46`), while MSK-IMPACT 50K (`N=29,799`) documents `25.35%` Class I HLA-LOH enriched in metastases (`28.60%` vs `23.74%`) and WGD+ tumors (`39.19%` vs `19.91%`, `p=4.47e-247`). Conversely, `C1` lacks somatic counter-selection against `PRKAR1A` loss in TCGA (`p=0.086` / `1.0`), and GTEx v10 demonstrates broad normal-tissue expression (`PRKAR1A` median `59.62 TPM`; `TUBB4B` `216.33 TPM`), requiring conditional tumor-state selectivity rather than systemic inhibition.
""")

    # Section 5: Quantitative Adversarial Sensitivity & Phase G Verdicts
    code("""
asym1 = pd.read_csv(ROOT / "results" / "adversarial" / "reverse_direction_asymmetry.csv")
stress = pd.read_csv(ROOT / "results" / "adversarial" / "unmeasured_confounder_stress_test.csv")
c2_aneu = pd.read_csv(ROOT / "results" / "adversarial" / "c2_aneuploidy_6q_and_mediation.csv")
c34 = pd.read_csv(ROOT / "results" / "adversarial" / "c3_c4_asymmetry_and_pc10_stress.csv")
reviews = json.loads((ROOT / "results" / "adversarial" / "reviewer_critiques.json").read_text(encoding="utf-8"))

print("=== 1. Latent Transcriptional Confounding Stress Test (Expr_PC1-10 + 8 TFs) ===")
print(stress.to_string(index=False))

print("\\n=== 2. C2 Aneuploidy (FGA + CN_6q) & TUBB Mediation Test ===")
print(c2_aneu.to_string(index=False))

print("\\n=== 3. Directional Asymmetry: C1/C3/C4 vs C2 ===")
print(asym1.to_string(index=False))
print(c34[["Test", "Direction", "Base_M2_beta", "Base_M2_p", "Holdout_PC10_TF_beta", "Holdout_PC10_TF_p"]].to_string(index=False))

print("\\n=== 4. Phase G 7-Reviewer Simulated Perspectives ===")
for r in reviews:
    print(f"  [SIMULATED] {r['reviewer_persona'].split(' (')[0]:35s} -> C1={r['verdict_C1_PKA_SignalingTrap']:23s} | C2={r['verdict_C2_6p21_HLA_TUBB4B']}")

print("\\n=== 5. Frozen Go/No-Go Lead Audit (C3 & C2; C4 On Hold) ===")
gng = json.loads((ROOT / "results" / "go_nogo_audit" / "go_nogo_decision_summary.json").read_text(encoding="utf-8"))
print("  FINAL_DECISION:", gng["FINAL_DECISION"])
print("  C3 U1 (Unused Sanger CMP, N=59):", gng["C3_ALAS1_UROD"]["U1_Unused_Sanger_CMP_CRISPR"])
print("  C3 U2 (Authentic 3D Organoids, N=155):", gng["C3_ALAS1_UROD"]["U2_Authentic_Sanger_3D_Organoids_Dedup"])
print("  C2 Identifiability | TUBB_CN + 6p:", gng["C2_HLA_TUBB4B_Identifiability"])
""")

    md("""
### Analytical Interpretation & Concluding Summary — Section 5 (Phase G & Go/No-Go Final Decision)
1. **Strict Abandonment of `PKA_Flux_Composite` (`C1`) and 2D Artifact Confirmation:** Under `Expr_PC1-10 + 8 TFs`, `PKA_Flux_Composite` fails Holdout (`p = 0.1728`). Even `PRKACA_Expr -> PRKAR1A_Dep` (`Sanger N=240 p = 2.79e-6`) collapses in authentic Sanger 3D tumour organoids (`N = 155, beta_std = -0.0505, p = 0.5145`), confirming `C1` as a 2D-plastic artifact. (Note: the 7-reviewer panel in `reviewer_critiques.json` represents **simulated** AI critiques, not external human peer review.)
2. **Rejection of `C2` (`HLA LOH -> TUBB4B`) Under Narrow Identifiability Check:** `Loss_HLA` is statistically non-identifiable from `TUBB` dosage (`r = 0.682–0.825`; only `2–22` discordant events across cohorts). Adding `TUBB_CN` + `TUBB_Expr` + `6p_Flank_CN` + `FGA` + `CN_6q` drives `beta_Loss_HLA` to `+0.0240 (p=0.277)` in Exploratory, `+0.0825 (p=0.213)` in Holdout, and `+0.0064 (p=0.717)` in Sanger Strict Disjoint (`N=240`), while known `TUBB–TUBB4B` expression buffering replicates in authentic 3D organoids (`beta_std = -0.2198, p = 0.0118`).
3. **Prospective Rejection of `C3` (`ALAS1 -> UROD`) Beyond `Heme6`:** In pre-frozen prospective testing (`SHA-256: 6538c379`), adding `ALAS1` to `M_Base + Heme6` fails both `U1` (`Sanger CMP N=59`: `|Heme6 beta_std = -0.0650, p = 0.757`, $\\Delta\\text{RMSE} = -1.01\\%, p_{\\text{boot}} = 0.347$) and `U2` (`Authentic Sanger 3D Organoids N=155`: `|Heme6 beta_std = +0.0597, p = 0.527`, $\\Delta\\text{RMSE} = +0.48\\%$ worse, `p_boot = 0.629`), yielding `Combined U1+U2 RE = +0.0387 (p = 0.652)`. Because physiological 3D culture synchronizes `ALAS1` with `Heme6` (`r = 0.688`), `ALAS1` adds zero independent predictive value beyond core heme-pathway activity.
4. **Single Go/No-Go Decision (`NO-GO`):** With `C4` held per directive, **neither `C3` nor `C2` clears the pre-registered novelty and evidence gates; zero leads advance to independent experimentation.** Instead, the corrected pipeline audit delivers a generalizable methodological warning against mislabeled screen growth-format tags (`57` 2DS labeled `"3D"`), donor/derivative leakage (`244 -> 240`, `161 -> 155`), model attrition bookkeeping (`106 -> 96` RNAi), and whole-model vs marginal feature attribution (`AchillesSummary` `r = 0.390–0.433`).
""")

    nb["cells"] = cells
    with open(NB_PATH, "w", encoding="utf-8") as f:
        nbf.write(nb, f)
    print(f"Wrote notebook with {len(cells)} cells to {NB_PATH}")


if __name__ == "__main__":
    build_notebook()
