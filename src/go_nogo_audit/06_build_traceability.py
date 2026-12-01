"""Build the comprehensive Claim-to-Analysis Traceability Table from audited outputs."""

from __future__ import annotations

import json
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
RES = ROOT / "results"
AUDIT = RES / "go_nogo_audit"


def main() -> None:
    rep = pd.read_csv(RES / "confirmatory_functional_replication.csv")
    meta_cur = pd.read_csv(RES / "adversarial" / "cross_cohort_meta_analysis.csv")
    meta_leg = pd.read_csv(AUDIT / "legacy_snapshots" / "legacy_cross_cohort_meta_analysis.csv")
    rnai_sum = pd.read_csv(AUDIT / "rnai_106_vs_96_and_n105_sensitivity.csv")
    rnai_rec = pd.read_csv(AUDIT / "rnai_106_vs_96_reconciliation.csv")
    ach = pd.read_csv(AUDIT / "achilles_summary_fdps_check.csv")
    org_cov = json.loads((AUDIT / "authentic_organoid_coverage_and_blockers.json").read_text(encoding="utf-8"))
    novelty = pd.read_csv(AUDIT / "prior_art_novelty_c3_c2.csv")
    c3 = pd.read_csv(AUDIT / "c3_full_cohort_and_prospective_results.csv")
    oos = pd.read_csv(AUDIT / "c3_oos_prediction_error.csv")
    lolo = pd.read_csv(AUDIT / "c3_lineage_and_lolo.csv")
    c2 = pd.read_csv(AUDIT / "c2_hla_vs_tubb_identifiability.csv")
    auth_res = pd.read_csv(AUDIT / "authentic_organoid_pipeline_resolution.csv")
    hygiene = pd.read_csv(RES / "cohort_overlap_hygiene.csv")
    gng = json.loads((AUDIT / "go_nogo_decision_summary.json").read_text(encoding="utf-8"))

    def get_rep(coh: str, px: str, py: str):
        return rep[(rep["Cohort"] == coh) & (rep["Predictor_X"] == px) & (rep["Target_Y"] == py)].iloc[0]

    def get_meta(df: pd.DataFrame, px: str, py: str):
        return df[(df["Predictor_X"] == px) & (df["Target_Y"] == py)].iloc[0]

    def get_c3(coh: str, mod: str):
        return c3[(c3["Cohort"] == coh) & (c3["Model"] == mod)].iloc[0]

    def get_c2(coh: str, spec: str):
        return c2[(c2["Cohort"] == coh) & (c2["Model_Spec"] == spec)].iloc[0]

    # Exact values
    r_c4_2ds = get_rep("Confirm_MixedUnknown_2DS_Disjoint", "HMGCS1_Expr", "FDPS")
    r_c2_s240 = get_rep("Confirm_Sanger_StrictDisjoint", "Loss_6p21_3_NegCN", "TUBB4B")
    r_c3_s240 = get_rep("Confirm_Sanger_StrictDisjoint", "ALAS1_Expr", "UROD")
    r_c4_s240 = get_rep("Confirm_Sanger_StrictDisjoint", "HMGCS1_Expr", "FDPS")
    r_c1_s240 = get_rep("Confirm_Sanger_StrictDisjoint", "PRKACA_Expr", "PRKAR1A")
    r_c5_s240 = get_rep("Confirm_Sanger_StrictDisjoint", "ALG1_Expr", "MPDU1")

    m_c4_cur = get_meta(meta_cur, "HMGCS1_Expr", "FDPS")
    m_c4_leg = get_meta(meta_leg, "HMGCS1_Expr", "FDPS")
    m_c2_cur = get_meta(meta_cur, "Loss_6p21_3_NegCN", "TUBB4B")
    m_c3_cur = get_meta(meta_cur, "ALAS1_Expr", "UROD")

    n96_cond = rnai_sum[(rnai_sum["Subset"] == "Primary_N96_With_FDPS_CN") & (rnai_sum["Model"] == "Conditional_HMGCS1_given_MVA20")].iloc[0]
    n105_marg = rnai_sum[(rnai_sum["Subset"] == "Sensitivity_N105_Omit_FDPS_CN") & (rnai_sum["Model"] == "Marginal_HMGCS1")].iloc[0]
    n105_cond = rnai_sum[(rnai_sum["Subset"] == "Sensitivity_N105_Omit_FDPS_CN") & (rnai_sum["Model"] == "Conditional_HMGCS1_given_MVA20")].iloc[0]
    n_miss_d2 = int((~rnai_rec["Has_FDPS_D2_Dep"]).sum())
    n_miss_cn = int((rnai_rec["Has_FDPS_D2_Dep"] & ~rnai_rec["Has_OmicsCNGene_Row"]).sum())

    ach_exp = ach[ach["feature0"] == "HMGCS1 (3157)_Exp"]
    r_min, r_max = float(ach_exp["overall_pearson"].min()), float(ach_exp["overall_pearson"].max())

    u1_marg = get_c3("U1_Unused_Sanger_CMP_CRISPR", "Marginal_ALAS1")
    u1_cond = get_c3("U1_Unused_Sanger_CMP_CRISPR", "Conditional_ALAS1_given_Heme6")
    u1_oos = oos[oos["Cohort"] == "U1_Unused_Sanger_CMP_CRISPR"].iloc[0]

    u2_marg = get_c3("U2_Authentic_Sanger_3D_Organoids_Dedup", "Marginal_ALAS1")
    u2_heme = get_c3("U2_Authentic_Sanger_3D_Organoids_Dedup", "Heme6_Alone")
    u2_cond = get_c3("U2_Authentic_Sanger_3D_Organoids_Dedup", "Conditional_ALAS1_given_Heme6")
    u2_oos = oos[(oos["Cohort"] == "U2_Authentic_Sanger_3D_Organoids_Dedup") & (oos["Eval_Type"].str.contains("Frozen"))].iloc[0]
    u2_cv = oos[(oos["Cohort"] == "U2_Authentic_Sanger_3D_Organoids_Dedup") & (oos["Eval_Type"].str.contains("5Fold"))].iloc[0]

    c3_exp_c = get_c3("Exploratory_Broad2D", "Conditional_ALAS1_given_Heme6")
    c3_hold_c = get_c3("Holdout_Broad2D", "Conditional_ALAS1_given_Heme6")
    c3_s240_c = get_c3("Confirm_Sanger_StrictDisjoint", "Conditional_ALAS1_given_Heme6")
    lolo_pool = lolo[lolo["Scope"] == "LOLO_Omitted_Pooled2D"]

    c2_h_m1 = get_c2("Holdout_Broad2D", "M1_HLA_Alone")
    c2_h_m4 = get_c2("Holdout_Broad2D", "M4_HLA_plus_TUBB_CN_Expr_6pFlank_FGA_6q")
    c2_s_m1 = get_c2("Confirm_Sanger_StrictDisjoint", "M1_HLA_Alone")
    c2_s_m4 = get_c2("Confirm_Sanger_StrictDisjoint", "M4_HLA_plus_TUBB_CN_Expr_6pFlank_FGA_6q")
    c2_e_m4 = get_c2("Exploratory_Broad2D", "M4_HLA_plus_TUBB_CN_Expr_6pFlank_FGA_6q")

    a_c1 = auth_res[auth_res["Axis"] == "C1_PKA"].iloc[0]
    a_c2 = auth_res[auth_res["Axis"] == "C2_Tubulin"].iloc[0]
    a_c4m = auth_res[auth_res["Axis"] == "C4_Mevalonate_Marg"].iloc[0]
    a_c4c = auth_res[auth_res["Axis"] == "C4_Mevalonate_Cond_MVA20"].iloc[0]

    urod_ach_models = 14  # verified in 03_prior_art_and_freeze_c3.py across 14 AchillesSummary models
    c3_urod_nov = novelty[novelty["Lead"].str.contains("C3")].iloc[0]
    c2_tubb_nov = novelty[novelty["Lead"].str.contains("C2")].iloc[0]
    n_hygiene_pass = int((hygiene["Status"] == "PASS").sum())
    n_3d_dedup = int(org_cov["sanger_organoid_biobank_s41586_026_10830_y"]["unique_patients_dedup"])
    n_3d_paired = int(org_cov["sanger_organoid_biobank_s41586_026_10830_y"]["paired_crispr_and_rnaseq_models"])

    rows = [
        {
            "Claim_ID": "CLM-01",
            "Topic_Lead": "Shared Pipeline: DepMap 24Q4 'Confirm_3D_Organoids' (N=57)",
            "Original_Claim": "HMGCS1 -> FDPS replicated in 57 NextGen 3D organoid models (M2_beta=-0.1755, p=0.0127, Huber p=0.00183).",
            "Audit_Finding_and_Exact_Numbers": (
                f"All 57 models had IsNextGen=False, ScreenType=2DS (53 Mixed, 4 Unknown growth pattern) and 0 authentic 3D organoids. "
                f"Reclassified to Confirm_MixedUnknown_2DS_Disjoint (N={int(r_c4_2ds['N'])} after donor/derivative deduplication): "
                f"HMGCS1->FDPS M2_beta={r_c4_2ds['M2_beta']:+.4f} (p={r_c4_2ds['M2_p']:.3f})."
            ),
            "Revised_Claim_Status": "RETRACTED_AS_3D_RECLASSIFIED_TO_2DS_NULL",
            "Supporting_Script": "src/01_fetch_and_partition.py; src/pipeline_hygiene.py; src/03_confirmatory_functional.py",
            "Supporting_Output_File": "results/pipeline_hygiene_audit.json; results/confirmatory_functional_replication.csv",
        },
        {
            "Claim_ID": "CLM-02",
            "Topic_Lead": "Shared Pipeline: Sanger SCORE Disjointness (244 -> 240)",
            "Original_Claim": "Confirm_Sanger_SCORE_disjoint held N=244 independent donor-disjoint models (All2D pooled N=1,049).",
            "Audit_Finding_and_Exact_Numbers": (
                f"Union-find donor/derivative graph identified 4 Holdout-Sanger derivative pairs (ACH-001023/001024/001039/002047). "
                f"Strict partition locks Sanger at N={int(r_c2_s240['N'])} (All2D=1,045) with {n_hygiene_pass}/{len(hygiene)} cohort pairs at 0 ModelID & 0 component overlap. "
                f"Updated ValOnly3_RE: C2 Loss_6p21 p={m_c2_cur['ValOnly3_RE_p']:.2e}, C3 ALAS1 p={m_c3_cur['ValOnly3_RE_p']:.2e}, C4 HMGCS1 p={m_c4_cur['ValOnly3_RE_p']:.2e} (vs legacy {m_c4_leg['ValOnly3_RE_p']:.2e})."
            ),
            "Revised_Claim_Status": "CORRECTED_STRICT_DISJOINT_240_AND_AUTOMATED",
            "Supporting_Script": "src/pipeline_hygiene.py; src/01_fetch_and_partition.py; src/07_adversarial_sensitivity_checks.py",
            "Supporting_Output_File": "results/cohort_overlap_hygiene.csv; results/adversarial/cross_cohort_meta_analysis.csv",
        },
        {
            "Claim_ID": "CLM-03",
            "Topic_Lead": "Shared Pipeline: 7 Adversarial Reviewer Personas",
            "Original_Claim": "Seven independent adversarial peer reviews audited C1 and C2.",
            "Audit_Finding_and_Exact_Numbers": "All 7 reviewer critiques in results/adversarial/reviewer_critiques.json were LLM-generated simulated personas within Phase G, not independent human peer reviewers.",
            "Revised_Claim_Status": "RELABELED_AS_SIMULATED_AI_PERSONAS",
            "Supporting_Script": "src/07_adversarial_sensitivity_checks.py",
            "Supporting_Output_File": "docs/06_independent_validation_and_adversarial_review.md; docs/12_scientific_manuscript_draft.md",
        },
        {
            "Claim_ID": "CLM-04",
            "Topic_Lead": "C4 Reconciliation: DEMETER2 RNAi (106 Planned -> 96 Analyzed)",
            "Original_Claim": "C4 audit planned N=106 Broad-unused DEMETER2 RNAi models but reported N=96.",
            "Audit_Finding_and_Exact_Numbers": (
                f"106 = 96 included + {n_miss_d2} missing FDPS in D2 (ACH-000409/OVSAHO_OVARY) + {n_miss_cn} lacking OmicsCNGene.csv rows. "
                f"Primary N=96 Cond | MVA20 beta={n96_cond['beta']:+.4f} (p={n96_cond['p']:.4f}); "
                f"No-CN sensitivity N=105 Marginal beta={n105_marg['beta']:+.4f} (p={n105_marg['p']:.4f}), "
                f"Cond | MVA20 beta={n105_cond['beta']:+.4f} [{n105_cond['ci_low']:+.4f}, {n105_cond['ci_high']:+.4f}], p={n105_cond['p']:.4f}."
            ),
            "Revised_Claim_Status": "EXACT_106_MINUS_1_MINUS_9_EQ_96_RECONCILED_C4_ON_HOLD",
            "Supporting_Script": "src/go_nogo_audit/01_trace_pipeline_and_reconcile_c4.py",
            "Supporting_Output_File": "results/go_nogo_audit/rnai_106_vs_96_reconciliation.csv; results/go_nogo_audit/rnai_106_vs_96_and_n105_sensitivity.csv",
        },
        {
            "Claim_ID": "CLM-05",
            "Topic_Lead": "C4 Prior Art: Public AchillesSummary.csv (HMGCS1 -> FDPS)",
            "Original_Claim": "Evaluated marginal HMGCS1->FDPS signal against published DepMap RF models.",
            "Audit_Finding_and_Exact_Numbers": (
                f"In public AchillesSummary.csv (Figshare 25843450), HMGCS1 (3157)_Exp is feature0 (#1 predictor) in {len(ach_exp)}/6 FDPS (2224) expression-containing models, "
                f"where reported r={r_min:.4f}-{r_max:.4f} reflects whole-model OOF ensemble Pearson correlation across top RF features rather than marginal single-feature incremental R2."
            ),
            "Revised_Claim_Status": "CONFIRMED_PRIOR_ART_WHOLE_MODEL_METRIC_CLARIFIED_C4_ON_HOLD",
            "Supporting_Script": "src/go_nogo_audit/01_trace_pipeline_and_reconcile_c4.py",
            "Supporting_Output_File": "results/go_nogo_audit/achilles_summary_fdps_check.csv",
        },
        {
            "Claim_ID": "CLM-06",
            "Topic_Lead": "Authentic 3D Organoids: DepMap 26Q3 vs Sanger Organoid Biobank",
            "Original_Claim": "Attempted to confirm NextGen/DepMap 26Q3 and Sanger tumour-derived 3D organoid matrices.",
            "Audit_Finding_and_Exact_Numbers": (
                f"DepMap 26Q3 portal download APIs returned HTTP 403/4844B nginx verification gate (not bypassed); Figshare 29472362 has no genome-wide 3D CRISPR/RNA matrix. "
                f"Instead downloaded Sanger Tumour-Derived Organoids (s41586-026-10830-y, Figshare 28339340 + CMP): verified true 3D format, {n_3d_paired} paired CRISPR+RNA-seq models = "
                f"{n_3d_dedup} unique donors, 0 overlap with DepMap 24Q4/Sanger 2D/Unused59, 100% gene presence (ALAS1, UROD, Heme6, HMGCS1, FDPS, TUBB, TUBB4B)."
            ),
            "Revised_Claim_Status": "26Q3_BLOCKER_DOCUMENTED_SANGER_3D_N155_VERIFIED",
            "Supporting_Script": "src/go_nogo_audit/02_verify_authentic_organoids.py",
            "Supporting_Output_File": "results/go_nogo_audit/authentic_organoid_coverage_and_blockers.json; results/go_nogo_audit/authentic_organoid_manifest.csv",
        },
        {
            "Claim_ID": "CLM-07",
            "Topic_Lead": "C3 Novelty: ALAS1 Expression -> UROD Sensitivity Beyond Porphyrin Overdrive",
            "Original_Claim": "Prior art describes UROD dependency & porphyrin overdrive (PMC11035860); test narrower ALAS1 incremental claim.",
            "Audit_Finding_and_Exact_Numbers": (
                f"PMC11035860 + OpenAlex (13 works, PMID:31086989, PMID:28213091) established UROD/ALAS1-driven heme/porphyrin biology in leukemia/glioma, "
                f"and 0/{urod_ach_models} AchillesSummary UROD models selected ALAS1 as a top biomarker. Thus residual ALAS1 | Heme6 biomarker prediction was genuinely untested."
            ),
            "Revised_Claim_Status": "NARROW_ALAS1_RESIDUAL_QUESTION_NOVEL_AND_FROZEN",
            "Supporting_Script": "src/go_nogo_audit/03_prior_art_and_freeze_c3.py",
            "Supporting_Output_File": "results/go_nogo_audit/prior_art_novelty_c3_c2.csv; results/go_nogo_audit/frozen_c3_protocol.json",
        },
        {
            "Claim_ID": "CLM-08",
            "Topic_Lead": "C3 Retrospective 2D: Conditional ALAS1 | Heme6 & Multi-Lineage Consistency",
            "Original_Claim": "ALAS1 expression predicts UROD KO sensitivity across Exploratory, Holdout, and Sanger 2D.",
            "Audit_Finding_and_Exact_Numbers": (
                f"In retrospective 2D, Conditional ALAS1 | Heme6 stays negative: Exploratory (N=567, r={c3_exp_c['Corr_ALAS1_Heme6']:.3f}) beta_std={c3_exp_c['beta_std']:+.4f} (p={c3_exp_c['p_std']:.2e}); "
                f"Holdout (N=238, r={c3_hold_c['Corr_ALAS1_Heme6']:.3f}) beta_std={c3_hold_c['beta_std']:+.4f} (p={c3_hold_c['p_std']:.2e}); "
                f"Sanger240 (r={c3_s240_c['Corr_ALAS1_Heme6']:.3f}) beta_std={c3_s240_c['beta_std']:+.4f} (p={c3_s240_c['p_std']:.4f}). "
                f"LOLO pooled max_p={lolo_pool['p'].max():.2e} (not 1-lineage in 2D)."
            ),
            "Revised_Claim_Status": "RETROSPECTIVE_2D_ONLY_HYPOTHESIS_GENERATING",
            "Supporting_Script": "src/go_nogo_audit/04_run_c3_and_c2_audit.py",
            "Supporting_Output_File": "results/go_nogo_audit/c3_full_cohort_and_prospective_results.csv; results/go_nogo_audit/c3_lineage_and_lolo.csv",
        },
        {
            "Claim_ID": "CLM-09",
            "Topic_Lead": "C3 Frozen Prospective U1: Unused Sanger CMP 2D (N=59)",
            "Original_Claim": "Test pre-frozen ALAS1 | Heme6 model once in genuinely unused donor-disjoint Sanger CMP 2D models.",
            "Audit_Finding_and_Exact_Numbers": (
                f"Marginal ALAS1 beta_std={u1_marg['beta_std']:+.4f} (p={u1_marg['p_std']:.3f}); Conditional | Heme6 beta_raw={u1_cond['beta_raw']:+.4f} "
                f"[{u1_cond['ci95_low_raw']:+.4f}, {u1_cond['ci95_high_raw']:+.4f}] (beta_std={u1_cond['beta_std']:+.4f}, p={u1_cond['p_std']:.4f}). "
                f"OOS Delta_RMSE={u1_oos['Delta_RMSE']:+.5f} ({u1_oos['Pct_RMSE_Change']:+.2f}%, 95% CI [{u1_oos['Delta_RMSE_CI95_low']:+.5f}, {u1_oos['Delta_RMSE_CI95_high']:+.5f}], p_boot={u1_oos['p_boot']:.3f}). PASS_U1_MUI=False."
            ),
            "Revised_Claim_Status": "FAILED_PRE_FROZEN_U1_GATE",
            "Supporting_Script": "src/go_nogo_audit/04_run_c3_and_c2_audit.py",
            "Supporting_Output_File": "results/go_nogo_audit/c3_full_cohort_and_prospective_results.csv; results/go_nogo_audit/c3_oos_prediction_error.csv",
        },
        {
            "Claim_ID": "CLM-10",
            "Topic_Lead": "C3 Frozen Prospective U2: Authentic Sanger 3D Organoids (N=155)",
            "Original_Claim": "Test pre-frozen ALAS1 | Heme6 model once in donor-disjoint authentic 3D tumour organoids.",
            "Audit_Finding_and_Exact_Numbers": (
                f"Because 3D culture raises r(ALAS1,Heme6) to {u2_cond['Corr_ALAS1_Heme6']:.3f}, Heme6_Alone carries UROD signal (beta_raw={u2_heme['beta_raw']:+.4f}, p={u2_heme['p_raw']:.4f}) while Marginal ALAS1 is {u2_marg['beta_std']:+.4f} (p={u2_marg['p_std']:.4f}). "
                f"Conditional | Heme6 reverses sign to beta_std={u2_cond['beta_std']:+.4f} [{u2_cond['ci95_low_std']:+.4f}, {u2_cond['ci95_high_std']:+.4f}], p={u2_cond['p_std']:.4f}. "
                f"OOS Delta_RMSE_std={u2_oos['Delta_RMSE']:+.5f} ({u2_oos['Pct_RMSE_Change']:+.2f}% WORSE, p_boot={u2_oos['p_boot']:.3f}; 5-fold CV {u2_cv['Pct_RMSE_Change']:+.2f}%, p={u2_cv['p_boot']:.3f}). "
                f"Combined U1+U2 RE={gng['C3_ALAS1_UROD']['Combined_U1_U2_RE_Meta']['mu_re']:+.4f} (p={gng['C3_ALAS1_UROD']['Combined_U1_U2_RE_Meta']['p_re']:.4f}, I2=0%). PASS_U2_MUI=False."
            ),
            "Revised_Claim_Status": "NO_GO_CLOSED_ZERO_INCREMENTAL_3D_SIGNAL",
            "Supporting_Script": "src/go_nogo_audit/04_run_c3_and_c2_audit.py",
            "Supporting_Output_File": "results/go_nogo_audit/c3_full_cohort_and_prospective_results.csv; results/go_nogo_audit/go_nogo_decision_summary.json",
        },
        {
            "Claim_ID": "CLM-11",
            "Topic_Lead": "C2 Narrow Novelty & Identifiability: HLA LOH vs TUBB Dosage & 6p CN",
            "Original_Claim": "6p21.3 HLA-LOH predicts TUBB4B KO sensitivity beyond FGA and chr6q.",
            "Audit_Finding_and_Exact_Numbers": (
                f"TUBB-TUBB4B buffering is published (PMC12803112) and replicates in authentic 3D (Neg_TUBB_Expr beta_std={a_c2['beta_std']:+.4f}, p={a_c2['p_std']:.4f}). "
                f"Loss_HLA strongly tracks TUBB_CN (r={c2_e_m4['r_HLA_TUBB_CN']:.3f}-{c2_h_m4['r_HLA_TUBB_CN']:.3f}, only 2-22 discordant models). "
                f"In M1 (HLA alone): Holdout beta={c2_h_m1['beta_Loss_HLA']:+.4f} (p={c2_h_m1['p_Loss_HLA']:.4f}), Sanger240 beta={c2_s_m1['beta_Loss_HLA']:+.4f} (p={c2_s_m1['p_Loss_HLA']:.2e}); "
                f"In M4 (+TUBB_CN+TUBB_Expr+6pFlank+FGA+6q): Exploratory beta={c2_e_m4['beta_Loss_HLA']:+.4f} (p={c2_e_m4['p_Loss_HLA']:.3f}), "
                f"Holdout beta={c2_h_m4['beta_Loss_HLA']:+.4f} (p={c2_h_m4['p_Loss_HLA']:.3f}), Sanger240 beta={c2_s_m4['beta_Loss_HLA']:+.4f} (p={c2_s_m4['p_Loss_HLA']:.3f}); "
                f"Authentic 3D organoids contain 0 paired HLA-A/B deletion calls."
            ),
            "Revised_Claim_Status": "NO_GO_CLOSED_NON_IDENTIFIABLE_FROM_KNOWN_TUBB_DOSAGE",
            "Supporting_Script": "src/go_nogo_audit/04_run_c3_and_c2_audit.py",
            "Supporting_Output_File": "results/go_nogo_audit/c2_hla_vs_tubb_identifiability.csv; results/go_nogo_audit/authentic_organoid_pipeline_resolution.csv",
        },
        {
            "Claim_ID": "CLM-12",
            "Topic_Lead": "C1 & C5 Resolution in Corrected 2D & Authentic 3D Organoids",
            "Original_Claim": "C1 PRKACA -> PRKAR1A 2D stoichiometry; C5 ALG1 -> MPDU1 rejected in Sanger.",
            "Audit_Finding_and_Exact_Numbers": (
                f"In authentic 3D (N=155), C1 PRKACA->PRKAR1A is null (beta_std={a_c1['beta_std']:+.4f}, p={a_c1['p_std']:.4f}); "
                f"in Sanger240, C1 PRKACA beta={r_c1_s240['M2_beta']:+.4f} (p={r_c1_s240['M2_p']:.2e}) and C5 ALG1->MPDU1 beta={r_c5_s240['M2_beta']:+.4f} (p={r_c5_s240['M2_p']:.3f}). "
                f"For reference, C4 HMGCS1->FDPS in authentic 3D N=155 has Marginal beta_std={a_c4m['beta_std']:+.4f} (p={a_c4m['p_std']:.3f}) and Cond|MVA20 {a_c4c['beta_std']:+.4f} (p={a_c4c['p_std']:.3f}), kept on hold."
            ),
            "Revised_Claim_Status": "C1_CONFIRMED_2D_ARTIFACT_C5_REJECTED_C4_HELD",
            "Supporting_Script": "src/03_confirmatory_functional.py; src/go_nogo_audit/04_run_c3_and_c2_audit.py",
            "Supporting_Output_File": "results/confirmatory_functional_replication.csv; results/go_nogo_audit/authentic_organoid_pipeline_resolution.csv",
        },
    ]

    out_df = pd.DataFrame(rows)
    out_df.to_csv(AUDIT / "claim_to_analysis_traceability.csv", index=False)
    print(f"[OK] Wrote {len(out_df)} rows to {AUDIT / 'claim_to_analysis_traceability.csv'}")


if __name__ == "__main__":
    main()
