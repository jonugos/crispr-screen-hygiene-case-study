"""Phase B & D: Generate 108 Cross-Disciplinary Cancer Hypotheses and Uncertainty-Aware Prioritisation.

Every hypothesis has:
- Unique ID (H001-H108)
- Cross-disciplinary bridge (13 mandated disciplines)
- Upstream driver / cellular state
- Target vulnerability / endpoint
- Mechanistic rationale
- Testable public datasets
- Explicit falsification criterion
- Novelty category (1=Established, 2=Hypothesized/Untested, 3=Partial/Unresolved, 4=Isolated/Unintegrated, 5=Potentially Novel)
- Uncertainty-aware 0-10 scores [low, point, high] on all 10 Phase D dimensions.
"""

from __future__ import annotations

import json
from pathlib import Path
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
RESULTS_DIR = ROOT / "results"
DOCS_DIR = ROOT / "docs"
RESULTS_DIR.mkdir(parents=True, exist_ok=True)
DOCS_DIR.mkdir(parents=True, exist_ok=True)

DIMENSIONS = [
    "Novelty",
    "Plausibility",
    "Clinical_Impact",
    "Preliminary_Evidence",
    "Dataset_Availability",
    "Causal_Interpretability",
    "Reproducibility",
    "Falsifiability",
    "Therapeutic_Selectivity",
    "Validation_Feasibility",
]

# Weights reflect scientific rigour: reproducibility, falsifiability, selectivity, and novelty weighted carefully
WEIGHTS = np.array([0.13, 0.11, 0.11, 0.08, 0.10, 0.10, 0.11, 0.09, 0.10, 0.07], dtype=float)
assert np.isclose(WEIGHTS.sum(), 1.0)


def build_catalogue() -> list[dict]:
    """Construct 108 distinct, mechanistically grounded, falsifiable cancer hypotheses across 13 disciplines."""
    # Format: (id, bridge, title, upstream, target, mechanism, datasets, falsification, novelty_cat, scores_dict)
    # Scores dict maps dimension -> (low, point, high)
    rows: list[dict] = []

    def add(
        hid: str,
        bridge: str,
        title: str,
        upstream: str,
        target: str,
        mechanism: str,
        datasets: str,
        falsification: str,
        novelty_cat: int,
        pts: list[float],
        spread: list[float] | None = None,
        lead_group: str = "",
    ) -> None:
        if spread is None:
            spread = [1.0] * 10
        rec = {
            "Hypothesis_ID": hid,
            "Cross_Disciplinary_Bridge": bridge,
            "Title": title,
            "Upstream_Driver_or_State": upstream,
            "Target_Vulnerability": target,
            "Proposed_Causal_Mechanism": mechanism,
            "Testable_Datasets": datasets,
            "Falsification_Criterion": falsification,
            "Novelty_Category_1_to_5": novelty_cat,
            "Lead_Program": lead_group,
        }
        lows, points, highs = [], [], []
        for d, p, s in zip(DIMENSIONS, pts, spread):
            lo = round(max(0.0, p - s), 2)
            hi = round(min(10.0, p + s), 2)
            rec[f"{d}_Low"] = lo
            rec[f"{d}_Point"] = round(p, 2)
            rec[f"{d}_High"] = hi
            lows.append(lo)
            points.append(p)
            highs.append(hi)
        pt_score = float(np.dot(points, WEIGHTS))
        lo_score = float(np.dot(lows, WEIGHTS))
        hi_score = float(np.dot(highs, WEIGHTS))
        # Uncertainty-adjusted conservative score: point - 0.25 * half-width
        unc_pen = 0.25 * (hi_score - lo_score) / 2.0
        rec["Composite_Point_Score"] = round(pt_score, 4)
        rec["Composite_Low_Score"] = round(lo_score, 4)
        rec["Composite_High_Score"] = round(hi_score, 4)
        rec["Composite_Uncertainty_Adjusted_Score"] = round(pt_score - unc_pen, 4)
        rows.append(rec)

    # 1. EVOLUTIONARY BIOLOGY (H001 - H009)
    add("H001", "Evolutionary Biology",
        "6p21.3 HLA-LOH collateral haploinsufficiency of MHC Class III RNA/proteostasis genes (SKIV2L, LSM2, VARS1, CSNK2B, BAG6, TUBB)",
        "6p21.3 copy-number loss / HLA-A/B/C LOH",
        "SKIV2L/XRN1, LSM2, TUBB4B, CSNK2A1, PELO/HBS1L",
        "Immune-evasive 6p21.3 deletions spanning MHC-I co-delete embedded Class III housekeeping genes, creating CYCLOPS dosage bottlenecks or paralog/surveillance dependencies.",
        "DepMap 24Q4 CN+CRISPR, Sanger SCORE, MSK-IMPACT 50K FACETS HLA-LOH, TCGA",
        "No lineage- and target-CN-adjusted difference in Chronos dependency between 6p21-deleted and diploid lines (q_BH >= 0.05).",
        4, [8.5, 9.0, 9.0, 7.5, 9.5, 8.5, 8.5, 9.5, 8.5, 8.5], [1.0, 0.8, 0.8, 1.2, 0.5, 0.8, 0.8, 0.5, 1.0, 0.8], "L1")
    add("H002", "Evolutionary Biology",
        "Whole-genome doubling (WGD) selective reliance on Cullin-RING neddylation (NAE1/UBA3) and SUMOylation (SAE1/UBA2)",
        "Tetraploidization / WGD+ (FACETS_WGD / ploidy >= 2.7)",
        "NAE1, UBA3, SAE1, UBA2, VCP, KIF18A (benchmark)",
        "WGD buffers deleterious mutations but expands proteome dosage imbalances across multimeric complexes, saturating ubiquitin-like modifier turnover beyond mitotic kinesins.",
        "DepMap 24Q4 CN/ploidy+CRISPR, Sanger SCORE, PRISM pevonedistat, MSK-IMPACT 50K",
        "WGD+ vs diploid dependency difference disappears after adjusting for proliferation rate and lineage.",
        3, [7.5, 8.5, 8.5, 7.5, 9.5, 8.0, 8.5, 9.0, 7.5, 8.5], [1.2, 0.8, 1.0, 1.2, 0.5, 1.0, 0.8, 0.5, 1.0, 0.8], "L5")
    add("H003", "Evolutionary Biology",
        "9p21.3 immune-desert co-deletion (IFNB1/MTAP/CDKN2A) creates non-PRMT5 nucleoside/polyamine salvage dependency via AMD1/SRM",
        "9p21.3 homozygous deletion (MTAP + IFNB1)",
        "AMD1, SRM, MAT2A (benchmark), PRMT5 (benchmark)",
        "MTAP loss blocks MTA cleavage, elevating decarboxylated SAM demand and polyamine feedback asymmetry in 9p21-deleted tumors.",
        "DepMap 24Q4, TCGA PanCanAtlas, MSK-CHORD",
        "MTAP-deleted lines show no selective dependency on AMD1/SRM relative to MTAP-WT after lineage adjustment.",
        2, [6.5, 8.0, 7.5, 6.0, 9.5, 8.0, 8.0, 9.0, 7.5, 8.0])
    add("H004", "Evolutionary Biology",
        "Chromosome 8p loss-of-heterozygosity induces mevalonate-lipid-peroxidation bottleneck at FDFT1/SQLE",
        "Chr 8p arm-level loss (spanning DLC1/TNFRSF10A-D)",
        "FDFT1, SQLE, SCD, ACSL4",
        "8p harbors lipid-remodeling and TRAIL receptors; hemizygous loss shifts membrane fatty-acid desaturation balance.",
        "DepMap 24Q4, 3D Organoids (serum control), TCGA",
        "Effect vanishes in serum-replete media or fails to replicate in 8p-loss TCGA tumors.",
        3, [6.5, 7.0, 7.0, 6.0, 9.0, 7.0, 7.5, 8.5, 6.5, 7.5])
    add("H005", "Evolutionary Biology",
        "Mutational-signature APOBEC3A/B hypermutation forces dependence on uracil-DNA glycosylase UNG and HMCES abasic-site shielding",
        "APOBEC3A/B high expression / SBS2+SBS13 signature",
        "UNG, HMCES, APEX1, POLQ",
        "Episodic cytosine deamination generates clustered ssDNA uracils; HMCES crosslinks abasic sites to prevent replication fork collapse.",
        "DepMap 24Q4 Expression+CRISPR, Sanger SCORE, TCGA MC3",
        "APOBEC-high cells show no selective UNG or HMCES Chronos sensitivity over APOBEC-low cells.",
        3, [7.0, 8.5, 7.5, 7.0, 9.0, 8.5, 8.0, 9.0, 7.5, 8.0])
    add("H006", "Evolutionary Biology",
        "3p21.31 tumor-suppressor cluster deletion (BAP1/SETD2/PBRM1) triggers collateral haploinsufficiency of neighboring RBM5/RBM6 splicing factors",
        "3p21.31 somatic loss",
        "RBM5, RBM10,SF3B1, PRPF8",
        "3p LOH in ccRCC/mesothelioma/cholangiocarcinoma halves RBM5/6 dosage, sensitizing exon-definition machinery.",
        "DepMap 24Q4, TCGA KIRC/MESO",
        "No selective dependency in 3p-loss lines after controlling for tissue lineage.",
        4, [7.5, 7.5, 7.0, 5.5, 9.0, 7.5, 7.5, 8.5, 7.0, 7.5])
    add("H007", "Evolutionary Biology",
        "17p13.1 TP53-flanking deletion co-deletes POLR2A and EIF5A, creating POLR2A/EIF5A hypusine-axis collateral vulnerability",
        "17p13.1 hemizygous loss beyond TP53 point mutation",
        "POLR2A, DHPS, DOHH, EIF5A",
        "17p loss differs from TP53 missense alone by halving EIF5A/POLR2A gene copy number (partially explored for POLR2A).",
        "DepMap 24Q4 CN+Mut+CRISPR",
        "17p-del shows identical DHPS/DOHH Chronos scores to TP53-missense diploid lines.",
        2, [5.5, 7.5, 7.5, 6.5, 9.0, 7.5, 8.0, 9.0, 7.0, 8.0])
    add("H008", "Evolutionary Biology",
        "Loss of Y chromosome (LOY) in male cancers creates selective dependency on X-linked escape homologs (KDM6A, DDX3X, EIF1AX, ZFX)",
        "Somatic Y loss in male XY models/tumors",
        "DDX3X, KDM6A, EIF1AX, USP9X",
        "LOY removes Y-paralog buffering (DDX3Y, UTY, EIF1AY), converting X-linked escapers into functional hemizygotes.",
        "DepMap 24Q4 Sex+CN+CRISPR, TCGA male tumors",
        "Male LOY models do not exceed female or male XY-intact models in X-paralog sensitivity.",
        1, [4.0, 9.0, 8.0, 8.5, 9.0, 9.0, 8.5, 9.0, 7.5, 8.0])
    add("H009", "Evolutionary Biology",
        "Extrachromosomal DNA (ecDNA) amplification hub burden sensitizes tumors to transcription-replication conflict helicases (WRN, RECQL5, FANCM)",
        "High-level focal amplicon burden (>8 copies)",
        "FANCM, RECQL5, TOP2A, CHK1",
        "Uncapped circular ecDNA undergoes continuous transcription during S-phase, generating R-loop collisions.",
        "DepMap 24Q4 CN+CRISPR (using Uncorrected CRISPR check!)",
        "Apparent focal-amplicon sensitivity disappears when evaluated on Chronos CN-corrected vs uncorrected scores.",
        3, [6.5, 8.0, 8.0, 6.0, 8.5, 7.0, 7.0, 8.5, 7.0, 7.5])

    # 2. METABOLISM & INBORN ERRORS OF METABOLISM (H010 - H020) -> includes L2
    add("H010", "Metabolism & Inborn Errors of Metabolism",
        "Sulfation-pathway PAP self-poisoning: PAPSS1/PAPSS2 high flux induces selective vulnerability to BPNT1 (3'-phosphoadenosine 5'-phosphate phosphatase) loss",
        "High PAPSS1 or PAPSS2 expression ('Sulfation Faucet')",
        "BPNT1 (and Golgi antiporter SLC35B2)",
        "PAPSS1/2 synthesize PAPS; sulfotransferases release 3'-phosphoadenosine 5'-phosphate (PAP), a toxic competitive inhibitor of 5'->3' exoribonucleases (XRN1/XRN2) and RNA processing unless hydrolyzed by BPNT1 (classic yeast/mouse MET22/BPNT1 toxicity).",
        "DepMap 24Q4, Sanger SCORE, 3D Organoids, TCGA, GTEx, HPA",
        "Partial correlation between PAPSS1/2 mRNA and BPNT1 Chronos fails after lineage, growth, and BPNT1-CN adjustment (q_BH >= 0.01).",
        5, [9.2, 9.2, 8.5, 7.5, 9.5, 9.5, 8.5, 9.5, 8.8, 8.5], [0.8, 0.6, 0.8, 1.2, 0.5, 0.5, 0.8, 0.5, 0.8, 0.8], "L2")
    add("H011", "Metabolism & Inborn Errors of Metabolism",
        "Dolichol-phosphate glycosylation intermediate trapping: DPAGT1/DPM1-3/ALG flux induces dependency on ER oligosaccharide flippases/regulators MPDU1 and RFT1",
        "High DPAGT1/DPM1/DPM2/DPM3/ALG expression",
        "MPDU1, RFT1, SRD5A3",
        "Analogous to human CDG-If (MPDU1) and CDG-In (RFT1), high upstream lipid-linked oligosaccharide (LLO) synthesis without efficient flipping/utilization traps cellular dolichol-phosphate, halting ER N-glycosylation.",
        "DepMap 24Q4, Sanger SCORE, 3D Organoids, TCGA, CPTAC",
        "MPDU1 or RFT1 Chronos shows no significant negative partial correlation with DPAGT1/DPM1-3 flux after controlling for lineage and growth rate.",
        5, [9.0, 8.8, 8.2, 7.0, 9.5, 9.0, 8.5, 9.5, 8.0, 8.2], [0.8, 0.7, 0.9, 1.2, 0.5, 0.7, 0.8, 0.5, 0.9, 0.8], "L2")
    add("H012", "Metabolism & Inborn Errors of Metabolism",
        "Galactose/UDP-hexose Leloir intoxication: GALK1/GALK2 overexpression sensitizes tumors to GALT or GALE depletion via Gal-1-P / UDP-Gal accumulation",
        "High GALK1 / GALK2 expression",
        "GALT, GALE, UGP2",
        "Classic galactosemia (GALT deficiency) causes lethal Gal-1-P toxicity only when upstream GALK1 phosphorylates galactose; tumors with high GALK1 should self-poison upon GALT/GALE loss.",
        "DepMap 24Q4, Sanger SCORE, PRISM, TCGA",
        "GALT/GALE Chronos is independent of GALK1 expression across cell lines.",
        4, [8.5, 9.0, 8.0, 6.5, 9.5, 9.5, 8.0, 9.5, 8.0, 8.0], [0.8, 0.7, 0.8, 1.3, 0.5, 0.5, 0.8, 0.5, 0.8, 0.8], "L2")
    add("H013", "Metabolism & Inborn Errors of Metabolism",
        "CASTOR branched-chain acyl-CoA sequestration: BCAT1/BCKDHA flux creates synthetic dependency on mitochondrial HIBCH, ECHS1, PCCA/PCCB, or MMUT",
        "High BCAT1 / BCKDHA / SLC7A5 expression",
        "HIBCH, ECHS1, PCCA, PCCB, MMUT, ACOT7",
        "Inborn organic acidemias (HIBCH/ECHS1/MMUT) trap free CoASH as toxic methacrylyl-CoA / propionyl-CoA esters ('CASTOR'), poisoning PDH and respiratory complexes only when upstream BCAA catabolic flux is active.",
        "DepMap 24Q4, Sanger SCORE, 3D Organoids, TCGA",
        "BCAT1/BCKDHA expression shows no negative partial correlation with HIBCH/ECHS1/MMUT Chronos.",
        5, [9.2, 9.0, 8.3, 6.5, 9.5, 9.0, 8.0, 9.5, 8.5, 8.0], [0.8, 0.8, 0.8, 1.3, 0.5, 0.7, 0.9, 0.5, 0.8, 0.8], "L2")
    add("H014", "Metabolism & Inborn Errors of Metabolism",
        "Sialic-acid CMP-Neu5Ac / ManNAc-6-P overload: GNE/NANS overexpression induces dependency on CMAS, SLC35A1, or NANP",
        "High GNE / NANS expression",
        "CMAS, SLC35A1, NANP",
        "Blockade downstream of ManNAc/Neu5Ac synthesis traps hexosamine UDP-GlcNAc pools or accumulates phosphorylated sialic intermediates.",
        "DepMap 24Q4, Sanger SCORE, TCGA",
        "CMAS/SLC35A1 dependency does not correlate with GNE/NANS after lineage adjustment.",
        4, [8.5, 8.2, 7.5, 6.0, 9.5, 8.5, 8.0, 9.5, 7.8, 8.0], [0.9, 0.8, 0.9, 1.3, 0.5, 0.8, 0.8, 0.5, 0.9, 0.8], "L2")
    add("H015", "Metabolism & Inborn Errors of Metabolism",
        "Porphyrin/heme phototoxic intermediate accumulation: ALAS1/HMBS overexpression sensitizes tumors to UROD, CPOX, PPOX, or FECH loss",
        "High ALAS1 / HMBS expression",
        "UROD, UROS, CPOX, PPOX, FECH",
        "Acute hepatic porphyrias demonstrate extreme toxicity of ALA/porphobilinogen/uroporphyrinogen buildup when ALAS1 is induced while downstream heme enzymes are blocked.",
        "DepMap 24Q4, Sanger SCORE, TCGA",
        "UROD/FECH Chronos shows no association with ALAS1/HMBS expression.",
        4, [8.2, 8.8, 7.8, 6.5, 9.5, 9.0, 8.0, 9.5, 7.5, 8.0], [0.9, 0.7, 0.8, 1.2, 0.5, 0.6, 0.8, 0.5, 0.9, 0.8], "L2")
    add("H016", "Metabolism & Inborn Errors of Metabolism",
        "Formaldehyde/dicarbonyl detoxification trap: high serine/one-carbon/demethylase flux (KDM/JmjC/SHMT2) sensitizes tumors to ADH5, ESD, or GLO1/HAGH loss",
        "High SHMT2 / MTHFD2 / KDM5B or glycolytic flux",
        "ADH5, ESD, GLO1, HAGH",
        "Histone/DNA demethylation and glycolysis generate endogenous formaldehyde and methylglyoxal; blocking ADH5/GLO1 causes DNA-protein crosslinks and protein glycation.",
        "DepMap 24Q4, Sanger SCORE, PRISM, TCGA",
        "ADH5/GLO1 dependency is independent of one-carbon/glycolytic enzyme expression.",
        3, [7.2, 8.8, 8.0, 7.0, 9.5, 8.8, 8.2, 9.5, 7.8, 8.2], [1.0, 0.7, 0.8, 1.1, 0.5, 0.7, 0.8, 0.5, 0.8, 0.8], "L2")
    add("H017", "Metabolism & Inborn Errors of Metabolism",
        "Non-canonical nucleotide triphosphate sanitization trap: high RRM2/TYMS/SAMHD1 imbalance sensitizes tumors to ITPA, NUDT1 (MTH1), NUDT5, or DCTPP1",
        "High oxidative/nucleotide synthesis flux (RRM2, TYMS, IMPDH2)",
        "ITPA, DCTPP1, NUDT1, NUDT5",
        "Elevated dNTP flux increases ITP/dITP and oxidized dNTP incorporation into DNA/RNA unless sanitized by ITPA/DCTPP1.",
        "DepMap 24Q4, Sanger SCORE, PRISM",
        "No significant partial correlation between nucleotide-flux genes and ITPA/DCTPP1 Chronos.",
        3, [7.5, 8.3, 7.8, 6.8, 9.5, 8.5, 8.0, 9.5, 7.8, 8.0], [1.0, 0.7, 0.8, 1.1, 0.5, 0.8, 0.8, 0.5, 0.8, 0.8], "L2")
    add("H018", "Metabolism & Inborn Errors of Metabolism",
        "UGDH-UXS1 Golgi UDP-glucuronic acid 'kitchen sink' axis (Positive Calibration Benchmark)",
        "High UGDH expression",
        "UXS1",
        "Known Nature 2023 benchmark: UGDH generates UDPGA; UXS1 clears UDPGA to UDP-xylose; UXS1 loss causes toxic Golgi swelling.",
        "DepMap 24Q4, Sanger SCORE",
        "Benchmark calibration check (must replicate strongly; excluded as novel claim).",
        1, [1.0, 9.8, 8.5, 9.8, 9.8, 9.5, 9.5, 9.5, 8.5, 9.0], [0.5]*10)
    add("H019", "Metabolism & Inborn Errors of Metabolism",
        "SLC34A2-XPR1 phosphate overload axis (Positive Calibration Benchmark)",
        "High SLC34A2 expression",
        "XPR1",
        "Known Nature Cancer 2022/2024 benchmark: PAX8-driven SLC34A2 imports phosphate; XPR1 exports it.",
        "DepMap 24Q4, Sanger SCORE",
        "Benchmark calibration check (excluded as novel claim).",
        1, [1.0, 9.8, 8.5, 9.8, 9.8, 9.5, 9.5, 9.5, 8.5, 9.0], [0.5]*10)
    add("H020", "Metabolism & Inborn Errors of Metabolism",
        "Unbiased Reactome-constrained Faucet->Drain metabolite intoxication scan across all human enzymatic pairs",
        "Upstream enzyme E_up expression within shared Reactome reaction/pathway",
        "Downstream enzyme E_down Chronos dependency",
        "Systematic unbiased search for any human E_up -> E_down pair where E_down is non-essential in E_up-low cells but strongly essential in E_up-high cells.",
        "Reactome pathways, DepMap 24Q4, Sanger SCORE, 3D Organoids, TCGA, CPTAC",
        "No non-benchmark E_up -> E_down pair achieves q_BH < 0.01 across lineage-adjusted models and replicates in holdout + Sanger.",
        5, [9.5, 8.8, 9.0, 7.0, 9.5, 9.0, 9.0, 9.5, 8.8, 8.5], [0.7, 0.8, 0.8, 1.4, 0.5, 0.7, 0.7, 0.5, 0.8, 0.8], "L2")

    # 3. INFORMATION THEORY (H021 - H028) -> includes L3
    add("H021", "Information Theory",
        "Transcriptional entropy overload in SETD2/ARID1A/SMARCA4-deficient tumors creates dependency on nuclear RNA exosome / PAXT (MTREX, ZFC3H1, EXOSC3/10)",
        "Damaging SETD2, ARID1A, SMARCA4, or BAP1 mutation",
        "MTREX (MTR4), ZFC3H1, EXOSC3, EXOSC10, SMG1, UPF1",
        "Loss of chromatin-templated transcriptional fidelity elevates cryptic intragenic transcription and intron-retaining transcripts, saturating nuclear surveillance and NMD.",
        "DepMap 24Q4 Mut+CRISPR, Sanger SCORE, TCGA, MSK-IMPACT",
        "Chromatin-mutant models show no excess MTREX/SMG1/UPF1 dependency after lineage and growth adjustment.",
        4, [8.5, 8.5, 8.2, 6.5, 9.5, 8.5, 8.0, 9.5, 7.8, 8.0], [0.8, 0.8, 0.8, 1.3, 0.5, 0.8, 0.8, 0.5, 0.9, 0.8], "L3")
    add("H022", "Information Theory",
        "MYC-driven transcriptional amplification creates selective mRNP export/EJC-recycling dependency (NXT1, NXF1, EIF4A3, DDX39B)",
        "MYC focal amplification or high MYC expression",
        "NXT1, EIF4A3, MAGOH, DDX39B, SRPK1",
        "Global amplifier MYC increases nascent pre-mRNA flux per unit time, bottlenecking exon-junction complex and nuclear-pore mRNA export.",
        "DepMap 24Q4 CN+Expr+CRISPR, Sanger SCORE, PRISM",
        "MYC-high dependency vanishes once proliferation rate is included as a covariate.",
        4, [8.0, 8.5, 8.5, 6.5, 9.5, 8.0, 8.0, 9.5, 7.5, 8.0], [0.9, 0.8, 0.8, 1.3, 0.5, 0.8, 0.8, 0.5, 0.9, 0.8], "L3")
    add("H023", "Information Theory",
        "Spliceosome-mutant (SF3B1/U2AF1/SRSF2) aberrant-3'SS burden induces selective vulnerability to minor-spliceosome / NMD kinase SMG1",
        "SF3B1, U2AF1, or SRSF2 hotspot mutation",
        "SMG1, UPF1, PRMT5, CLK1, SRPK1",
        "Neomorphic splicing generates PTC-containing mRNAs whose toxic truncated polypeptides must be cleared by SMG1-mediated NMD.",
        "DepMap 24Q4 Hotspot+CRISPR, TCGA",
        "Splice-mutant lines show no selective SMG1/CLK1 Chronos dependency.",
        3, [7.0, 8.8, 8.0, 7.5, 8.5, 8.5, 8.0, 9.0, 8.0, 8.0])
    add("H024", "Information Theory",
        "Transcriptome Shannon entropy as a lineage-independent predictor of chaperone HSP90 / CCT chaperonin reliance",
        "High gene-expression dispersion / transcriptional entropy",
        "HSP90AA1, CCT2, CCT5, PFDN2",
        "High transcriptional noise yields imbalanced stoichiometric subunits requiring ATP-dependent folding buffers.",
        "DepMap 24Q4 Expr+CRISPR",
        "Transcriptome entropy fails to predict chaperonin dependency beyond proliferation rate.",
        4, [8.0, 7.5, 7.0, 5.0, 9.5, 7.0, 7.5, 8.5, 6.5, 7.5])
    add("H025", "Information Theory",
        "Ribosome-stalling / RQC overload in codon-biased proliferative states creates PELO-HBS1L and ZNF598 dependency",
        "High translation initiation / ribosome biogenesis signature",
        "PELO, HBS1L, ZNF598, LTN1 (excluding FOCAD-del benchmark)",
        "High translation throughput increases mRNA collisions unless rescued by PELO/HBS1L ribosome-quality control.",
        "DepMap 24Q4 Expr+CRISPR (excluding FOCAD/9p21 co-deleted lines)",
        "Effect is entirely explained by 9p21 FOCAD co-deletion (known benchmark).",
        3, [7.0, 8.0, 7.5, 6.5, 9.5, 8.0, 8.0, 9.0, 7.0, 8.0])
    add("H026", "Information Theory",
        "tRNA wobble-uridine modification (ELP1-6 / CTU1-2) bottleneck in BRAF/RAS-driven codon-biased translation",
        "BRAF V600E or KRAS G12/G13 mutation + high translational demand",
        "ELP1, ELP3, CTU1, CTU2, URM1",
        "Oncogenic translation relies on mcm5s2U34 wobble modification to decode AAA/GAA/CAA-enriched signaling proteins.",
        "DepMap 24Q4, TCGA",
        "No selective ELP/CTU dependency in RAS/RAF-mutant lines over wild-type.",
        3, [6.5, 8.2, 7.5, 7.0, 9.0, 8.0, 7.8, 9.0, 7.2, 7.5])
    add("H027", "Information Theory",
        "Retrotransposon / LINE-1 derepression in DNA-hypomethylated tumors induces TREX1 / ADAR1 / HUSH-complex dependency",
        "SETDB1 / DNMT1 low or endogenous retrovirus signature",
        "ADAR, MPP8 (MPHOSPH8), TASOR, TREX1",
        "Uncapped dsRNA/cDNA from derepressed repeats triggers lethal innate immune signaling unless suppressed by ADAR1/HUSH.",
        "DepMap 24Q4, TCGA",
        "Known ADAR1/ISG dependency dominates; non-ISG component vanishes.",
        2, [5.5, 8.8, 8.0, 8.0, 9.0, 8.5, 8.5, 9.0, 7.8, 8.0])
    add("H028", "Information Theory",
        "Poly(A) tail-length homeostasis (PABPN1/CNOT1/TENT4A) vulnerability in 3'-UTR-shortened proliferative cancers",
        "3'-UTR shortening / high NUDT21-low signature",
        "PABPN1, CNOT1, TENT4A, CPSF73",
        "Alternative polyadenylation shifts mRNA stability control onto nuclear PABPN1 and CCR4-NOT deadenylase.",
        "DepMap 24Q4",
        "No selective CNOT/PABPN1 dependency beyond common essentiality.",
        4, [7.8, 7.2, 6.8, 5.0, 8.5, 7.0, 7.0, 8.5, 6.5, 7.0])

    # 4. DEVELOPMENTAL BIOLOGY & CELLULAR PLASTICITY (H029 - H044) -> includes L4
    add("H029", "Cellular Differentiation & Plasticity",
        "3D-preserved non-GPX4 secretory/sulfation/glycosaminoglycan bottleneck in dedifferentiated mesenchymal cancer states",
        "High EMT / mesenchymal plasticity index (ZEB1, VIM, AXL, FN1 vs CDH1, EPCAM, CLDN4, CLDN7)",
        "UGCG, B4GALT1, SLC35B2, EXT1, CHST11, ITGB1, PTK2 (excluding GPX4 & CDS2 benchmarks)",
        "Mesenchymal transition remodels glycocalyx proteoglycans and integrin-ECM signaling; unlike sterol biosynthesis (MSMO1, serum-dependent), proteoglycan/glycosphingolipid dependencies persist in 3D organoids.",
        "DepMap 24Q4, Sanger SCORE, 3D Organoids + Serum tests, PRISM, TCGA, CPTAC",
        "Candidate mesenchymal dependencies vanish after lineage adjustment or fail in 3D organoids / serum-replete media.",
        4, [8.5, 8.5, 8.8, 7.2, 9.5, 8.2, 8.5, 9.5, 8.0, 8.2], [0.9, 0.8, 0.8, 1.2, 0.5, 0.8, 0.8, 0.5, 0.9, 0.8], "L4")
    add("H030", "Cellular Differentiation & Plasticity",
        "Neural-crest / SOX10-MITF-low persister state dependency on ER-Golgi sphingolipid synthesis (SPTLC1/UGCG/CERS2)",
        "Mesenchymal / SOX10-low / AXL-high state",
        "UGCG, SPTLC1, CERS2, DEGS1",
        "Dedifferentiated therapy-persister states require glycosphingolipids for receptor-tyrosine-kinase lipid-raft organization.",
        "DepMap 24Q4, 3D Organoids, PRISM eliglustat",
        "UGCG dependency disappears after controlling for melanoma/sarcoma lineage.",
        4, [8.0, 8.2, 8.2, 6.5, 9.5, 8.0, 8.0, 9.0, 8.2, 8.2], [0.9, 0.8, 0.8, 1.2, 0.5, 0.8, 0.8, 0.5, 0.8, 0.8], "L4")
    add("H031", "Cellular Differentiation & Plasticity",
        "CDS1-CDS2 paralog phospholipid synthetic lethality in mesenchymal cancers (Positive Calibration Benchmark)",
        "Low CDS1 expression / mesenchymal state",
        "CDS2",
        "Published Nature Genetics 2024/2025 benchmark: CDS1 epigenetic silencing in mesenchymal tumors creates strict CDS2 reliance.",
        "DepMap 24Q4, Sanger SCORE",
        "Benchmark calibration check (excluded as novel claim).",
        1, [1.0, 9.8, 8.5, 9.8, 9.8, 9.5, 9.5, 9.5, 8.5, 9.0], [0.5]*10)
    add("H032", "Cellular Differentiation & Plasticity",
        "GPX4 ferroptosis vulnerability in therapy-resistant mesenchymal states (Positive Calibration Benchmark)",
        "Mesenchymal / ZEB1-high state",
        "GPX4",
        "Published Viswanathan/Hangauer Nature 2017 benchmark.",
        "DepMap 24Q4, PRISM RSL3/ML210",
        "Benchmark calibration check (excluded as novel claim).",
        1, [1.0, 9.8, 8.5, 9.8, 9.8, 9.5, 9.5, 9.5, 6.5, 9.0], [0.5]*10)
    add("H033", "Developmental Biology",
        "Embryonic diapause-like mTOR-paused chemo-tolerant persister dependency on lysosomal autophagy TFEB/V-ATPase (ATP6V1A/ATP6V0C)",
        "Low mTOR / high diapause-like signature",
        "ATP6V1A, ATP6V0C, PIKFYVE, LAMP1",
        "Diapause-like drug-tolerant persisters survive via bulk macromolecular scavenging in acidic lysosomes.",
        "DepMap 24Q4, 3D Organoids, PRISM apilimod/bafilomycin",
        "Diapause signature does not predict V-ATPase sensitivity after growth-rate adjustment.",
        3, [7.2, 8.5, 8.2, 6.8, 9.0, 8.0, 7.8, 9.0, 7.0, 7.8])
    add("H034", "Developmental Biology",
        "HOX-cluster posteriorization (HOXA9/MEIS1) induces selective MEN1/DOT1L-independent dependency on RNA helicase DDX41 or KMT2A cofactor LEDGF",
        "HOXA9/MEIS1 high expression",
        "PSIP1 (LEDGF), DDX41, MEN1 (benchmark)",
        "Developmental HOX programs hijack transcriptional co-activators across AML and solid neuroendocrine lineages.",
        "DepMap 24Q4, TCGA LAML",
        "No selective PSIP1 dependency outside MLL-rearranged leukemia.",
        3, [6.8, 7.8, 7.5, 6.0, 9.0, 7.5, 7.5, 9.0, 7.5, 7.5])
    add("H035", "Developmental Biology",
        "Lineage-fidelity transcription factor addiction vs pioneer factor FOXA1/GRHL2 epithelial lock-in creates synthetic vulnerability to SWI/SNF SMARCA2/4",
        "High epithelial identity (CDH1/EPCAM/GRHL2)",
        "GRHL2, OVOL2, SMARCA4, EP300",
        "Epithelial carcinomas depend on pioneer factors to keep enhancers open against Polycomb silencing.",
        "DepMap 24Q4, 3D Organoids",
        "Lineage-specific confounding accounts for apparent pan-epithelial dependency.",
        3, [6.0, 8.5, 7.8, 7.5, 9.5, 8.0, 8.0, 9.0, 7.0, 7.8])
    add("H036", "Developmental Biology",
        "Neural-tube planar cell polarity (VANGL1/CELSR1/PRICKLE1) reactivation drives 3D spheroid polarity survival",
        "High PCP gene signature",
        "VANGL1, FZD6, DVL2, ROR2",
        "PCP polarity modules govern collective invasion and 3D lumen architecture missed in 2D monolayers.",
        "DepMap 24Q4 vs 3D Organoids",
        "No enrichment of PCP dependency in 3D organoids vs 2D.",
        4, [8.2, 7.5, 7.2, 5.0, 8.5, 7.2, 7.0, 8.5, 7.5, 7.2])
    add("H037", "Developmental Biology",
        "Trophoblast/placental reactivation (syncytin ERVW-1 / GCM1 / PGF) fosters tumor cell-fusion aneuploidy and syncytial drug resistance",
        "Placental gene reactivation in somatic tumors",
        "SLC1A5, MFSD2A, GCM1",
        "Ectopic syncytin receptors mediate fusogenic polyploidy and immunosuppressive syncytium formation.",
        "TCGA RNA-seq, DepMap",
        "Placental gene expression is merely stromal/germline artifact without dependency.",
        4, [8.5, 7.0, 7.0, 4.5, 8.0, 6.8, 6.5, 8.5, 7.0, 6.5])
    add("H038", "Developmental Biology",
        "YAP/TAZ-TEAD mechano-developmental activation forces selective reliance on cholesterol-esterification SOAT1/ACAT1",
        "High YAP1/WWTR1 target signature (CTGF, CYR61, ANKRD1)",
        "SOAT1, HMGCR, TEAD1/4 (benchmark)",
        "YAP-driven membrane biogenesis requires dynamic sterol esterification buffering.",
        "DepMap 24Q4, 3D Organoids, PRISM avasimibe",
        "Effect vanishes in serum-replete 2D or 3D cultures.",
        3, [7.0, 7.8, 7.5, 6.0, 9.0, 7.5, 7.5, 9.0, 7.2, 7.5])
    add("H039", "Cellular Differentiation & Plasticity",
        "Neuroendocrine transdifferentiation (ASCL1/NEUROD1/INSM1) in prostate/lung cancers creates selective vulnerability to LSD1 (KDM1A) + BCL2",
        "High ASCL1/SYP/CHGA neuroendocrine score",
        "KDM1A, BCL2, DLL3, EZH2",
        "Lineage plasticity away from AR/EGFR toward NE states rewires chromatin around KDM1A.",
        "DepMap 24Q4, TCGA, MSK-IMPACT",
        "Known SCLC lineage effect; does not generalize to NE-transdifferentiated non-SCLC.",
        2, [5.0, 9.0, 8.5, 8.5, 9.0, 8.5, 8.5, 9.0, 8.0, 8.0])
    add("H040", "Cellular Differentiation & Plasticity",
        "Epithelial-hybrid (E/M) partial-EMT state shows peak dependency on ER-Golgi COPII secretion (SEC23A/SEC24D/TANGO1)",
        "Intermediate E/M score (both CDH1 & VIM positive)",
        "SEC23A, SEC24D, MIA3 (TANGO1)",
        "Hybrid E/M cells actively secrete both basement-membrane collagens and EMT matrix metalloproteinases simultaneously.",
        "DepMap 24Q4, 3D Organoids",
        "No U-shaped/quadratic peak dependency in hybrid E/M vs pure E or pure M.",
        4, [8.2, 7.8, 7.5, 5.0, 9.0, 7.5, 7.5, 9.0, 7.0, 7.5])
    add("H041", "Developmental Biology",
        "Left-right asymmetry Nodal/Lefty pathway reactivation creates TGF-beta receptor ALK4/7 (ACVR1B/C) dependency in mucinous tumors",
        "High NODAL / TDGF1 expression",
        "ACVR1B, ACVR1C, SMAD2",
        "Embryonic Nodal signaling sustains stemness without canonical TGFBR1.",
        "DepMap 24Q4, TCGA",
        "No ACVR1B/C dependency in NODAL-high models.",
        4, [7.8, 7.2, 6.8, 5.0, 8.5, 7.2, 7.0, 8.5, 7.2, 7.0])
    add("H042", "Cellular Differentiation & Plasticity",
        "Loss of primary cilia / IFT88 in mesenchymal tumors uncouples Hedgehog/PDGFRA feedback, sensitizing to Aurora-A / HDAC6",
        "Low ciliary gene signature / mesenchymal transition",
        "AURKA, HDAC6, NEK2",
        "Primary cilium disassembly during cell-cycle re-entry couples Aurora-A activation to HDAC6 tubulin deacetylation.",
        "DepMap 24Q4, PRISM alisertib",
        "No selective AURKA/HDAC6 sensitivity beyond proliferation rate.",
        3, [6.5, 7.8, 7.5, 6.0, 9.0, 7.2, 7.5, 8.5, 7.0, 7.5])
    add("H043", "Cellular Differentiation & Plasticity",
        "Alveolar/basal stem-cell plasticity (KRT5/TP63/SOX2) depends on NRF2/SLC7A11 cystine buffering during squamous dedifferentiation",
        "TP63/SOX2 high squamous program",
        "GCLC, GCLM, TXNRD1, KEAP1-axis",
        "Squamous differentiation elevates keratin crosslinking disulfide demand, sensitizing cells to glutathione synthesis blockade.",
        "DepMap 24Q4, TCGA LUSC/HNSC",
        "Lineage-only effect driven entirely by KEAP1/NFE2L2 mutations.",
        3, [6.0, 8.5, 7.8, 7.0, 9.0, 8.0, 8.0, 9.0, 7.2, 7.8])
    add("H044", "Cellular Differentiation & Plasticity",
        "Altered glycosylation branching (MGAT5 / ST6GAL1) in mesenchymal cells induces dependency on UDP-GlcNAc salvage UAP1/PGM3",
        "Mesenchymal EMT index + high GFPT1/MGAT5",
        "PGM3, UAP1, OGT",
        "EMT expands N-glycan branching on RTKs and integrins, exhausting hexosamine biosynthetic capacity.",
        "DepMap 24Q4, 3D Organoids",
        "PGM3/UAP1 Chronos shows no EMT correlation after lineage adjustment.",
        4, [8.0, 8.2, 7.8, 6.0, 9.5, 8.2, 8.0, 9.0, 7.8, 8.0], [0.9, 0.8, 0.8, 1.2, 0.5, 0.8, 0.8, 0.5, 0.8, 0.8], "L4")

    # 5. COMPLEX ADAPTIVE SYSTEMS (H045 - H052) -> includes L5
    add("H045", "Complex Adaptive Systems",
        "Whole-genome doubling (WGD+) creates selective vulnerability to mitotic spindle kinesin KIF18A (Positive Calibration Benchmark)",
        "WGD+ / high ploidy",
        "KIF18A",
        "Published Quinton et al. Nature 2021 / Marquis et al. Dev Cell 2021 benchmark.",
        "DepMap 24Q4, Sanger SCORE",
        "Benchmark calibration check (excluded as novel claim).",
        1, [1.0, 9.8, 9.0, 9.8, 9.8, 9.5, 9.5, 9.5, 9.0, 9.0], [0.5]*10)
    add("H046", "Complex Adaptive Systems",
        "Aneuploidy-driven proteasome-subunit stoichiometry imbalance sensitizes high-FGA tumors to PSMD14 deubiquitinase / VCP unfoldase",
        "High Fraction Genome Altered (FGA) / aneuploidy",
        "VCP, PSMD14, UFD1, NPLOC4",
        "Extra chromosome copies produce uncomplexed orphan subunits that require VCP/p97 extraction and 19S proteasomal degradation.",
        "DepMap 24Q4 CN+CRISPR, PRISM CB-5083, TCGA",
        "VCP dependency is pan-essential with zero slope across FGA/WGD quartiles.",
        3, [7.0, 8.5, 8.2, 6.5, 9.5, 8.2, 8.0, 9.0, 6.5, 8.0], [1.0, 0.7, 0.8, 1.2, 0.5, 0.8, 0.8, 0.5, 1.0, 0.8], "L5")
    add("H047", "Complex Adaptive Systems",
        "Centrosome-amplification / WGD survival via clustering motor HSET (KIFC1) vs Golgi-ribbon dispersion (GORASP1/USO1)",
        "WGD+ / high centrosome gene signature",
        "KIFC1, CEP192, GOLGA2, USO1",
        "Supernumerary centrosomes require KIFC1 clustering and coordinated Golgi unlinking to avoid multipolar catastrophe.",
        "DepMap 24Q4, Sanger SCORE, MSK-IMPACT WGD",
        "KIFC1 shows negligible dependency in 2D/3D WGD+ lines due to redundant clustering pathways.",
        3, [7.2, 8.2, 8.0, 6.5, 9.5, 8.0, 8.0, 9.0, 8.0, 7.8], [1.0, 0.8, 0.8, 1.2, 0.5, 0.8, 0.8, 0.5, 0.8, 0.8], "L5")
    add("H048", "Complex Adaptive Systems",
        "Phase-transition criticality in MAPK/PI3K feedback loops predicts paradoxical RAF/MEK resistance via SHP2 (PTPN11) / SOS1",
        "KRAS/NF1/BRAF Class III network state",
        "PTPN11, SOS1, GRB2",
        "Bifurcation in Ras-GTP feedback shifts dependence from downstream kinases to upstream RTK-SHP2-SOS1 coupling.",
        "DepMap 24Q4, PRISM SHP099/trametinib",
        "PTPN11 dependency is predictable purely by RTK expression rather than feedback criticality.",
        2, [5.5, 8.5, 8.2, 7.5, 9.0, 8.0, 8.0, 8.5, 7.8, 8.0])
    add("H049", "Complex Adaptive Systems",
        "Nuclear-envelope rupture & micronuclei fragility in chromosomally unstable (CIN-high) tumors requires ESCRT-III CHMP4B/CHMP7/LEM2 repair",
        "High chromosomal instability (CIN70 / FGA)",
        "CHMP4B, CHMP7, LEMD2, BANF1",
        "CIN+ cells undergo frequent interphase nuclear envelope ruptures requiring ESCRT-III resealing to survive cGAS/DNA damage.",
        "DepMap 24Q4, TCGA",
        "CHMP4B/CHMP7 dependency does not correlate with FGA/WGD after lineage adjustment.",
        4, [8.2, 8.3, 7.8, 6.0, 9.5, 8.2, 8.0, 9.0, 7.2, 7.8], [0.9, 0.8, 0.8, 1.2, 0.5, 0.8, 0.8, 0.5, 0.9, 0.8], "L5")
    add("H050", "Complex Adaptive Systems",
        "Mitochondrial network fission-fusion criticality: DRP1 (DNM1L) hyperactivity in MYC/RAS tumors creates cardiolipin/OPA1 vulnerability",
        "High MYC/RAS + OXPHOS gene signature",
        "DNM1L, OPA1, PGS1, TAZ",
        "Rapidly dividing cells require mitochondrial fission for equal organelle partitioning and cristae bioenergetics.",
        "DepMap 24Q4, PRISM",
        "No selective DNM1L/OPA1 dependency after growth-rate adjustment.",
        3, [7.0, 7.8, 7.5, 6.0, 9.0, 7.5, 7.5, 8.8, 7.0, 7.5])
    add("H051", "Complex Adaptive Systems",
        "Oscillatory circadian clock rewiring (BMAL1/CLOCK vs CRY1/2) buffers replication stress in MYC-amplified tumors",
        "MYC amplification + intact ARNTL/CLOCK",
        "CRY1, CRY2, CSNK1D, CSNK1E",
        "MYC hijacks E-box circadian oscillators to gate nucleotide synthesis and mitosis out of phase with ROS peaks.",
        "DepMap 24Q4, TCGA",
        "CRY1/CSNK1D Chronos does not correlate with MYC amplification.",
        3, [7.2, 7.2, 7.0, 5.5, 9.0, 7.0, 7.2, 8.5, 7.2, 7.2])
    add("H052", "Complex Adaptive Systems",
        "Autophagy-lysosome metabolic hysteresis makes KRAS-mutant pancreatic/colorectal tumors vulnerable to PIKFYVE inhibition",
        "KRAS G12D/V + high basal macropinocytosis",
        "PIKFYVE, TRPML1 (MCOLN1)",
        "Macropinocytic flux traps membrane in endolysosomes when PIKFYVE phosphatidylinositol-3,5-bisphosphate synthesis is blocked.",
        "DepMap 24Q4, PRISM apilimod",
        "Apilimod sensitivity does not associate with KRAS status after lineage adjustment.",
        3, [6.5, 8.2, 7.8, 6.5, 9.0, 8.0, 7.8, 9.0, 7.5, 7.8])

    # 6. IMMUNOLOGY (H053 - H060)
    add("H053", "Immunology",
        "Tumor-intrinsic cGAS-STING epigenetic silencing via ENPP1/TREX1 vs chronic STING non-canonical NF-kB addiction in CIN-high tumors",
        "High CIN / chromosomal instability",
        "RELB, NFKB2, ENPP1, TBK1",
        "CIN-high tumors survive chronic cGAS activation by rewiring STING toward non-canonical NF-kB (RELB/NFKB2) survival.",
        "DepMap 24Q4, TCGA immune/CIN, MSK-CHORD PD-L1",
        "RELB/NFKB2 show no dependency correlation with FGA/CIN in cell-autonomous CRISPR screens.",
        3, [7.5, 8.0, 8.2, 6.5, 9.0, 7.8, 7.8, 9.0, 7.5, 7.8])
    add("H054", "Immunology",
        "IDO1/TDO2 kynurenine-pathway NAD+ diversion: high IDO1/TDO2/KMO creates tumor-intrinsic dependency on QPRT or NADSYN1 rather than TME tryptophan depletion",
        "High IDO1 or TDO2 expression",
        "KMO, KYNU, QPRT, NAMPT",
        "Explains ECHO-301 epacadostat failure: IDO1 tumors that fail to couple kynurenine to QPRT accumulate toxic 3-HK/quinolinic acid or switch to NAMPT salvage.",
        "DepMap 24Q4, TCGA, PRISM epacadostat/daporinad",
        "IDO1/TDO2-high models show no QPRT/NAMPT dependency in DepMap.",
        4, [8.2, 7.8, 8.0, 5.5, 9.0, 8.0, 7.5, 9.0, 7.8, 7.8], [1.0, 0.8, 0.9, 1.3, 0.6, 0.8, 0.8, 0.5, 0.9, 0.8], "L2")
    add("H055", "Immunology",
        "CD274 (PD-L1) / JAK2 9p24.1 co-amplification creates intrinsic STAT1-driven proteotoxic/immunoproteasome (PSMB8/9/10) reliance",
        "9p24.1 amplification (CD274/PDCD1LG2/JAK2)",
        "PSMB8, PSMB9, ERAP1, STAT1",
        "Chronic intrinsic IFN-gamma/JAK2 tone shifts proteasomal assembly to immunoproteasome subunits.",
        "TCGA, MSK-IMPACT 50K, DepMap 24Q4",
        "Immunoproteasome genes show zero essentiality in 9p24.1-amplified cell lines.",
        4, [7.8, 7.5, 7.5, 5.5, 8.5, 7.5, 7.5, 8.8, 7.8, 7.5])
    add("H056", "Immunology",
        "Sialic-acid Siglec-E/7/9 glyco-immune shield (ST6GAL1/CMAS) simultaneously shields metastatic cells from NK killing and mechanical shear",
        "High ST6GAL1/GNE/CMAS in primary vs metastatic tumors",
        "CMAS, SLC35A1, ST3GAL1, SIGLEC ligands",
        "Hypersialylation creates dual immune-evasion + electrostatic anti-adhesion advantage.",
        "TCGA, MSK-CHORD metastatic site, DepMap",
        "No enrichment in metastatic vs primary tumors after site adjustment.",
        3, [7.0, 8.0, 8.0, 6.5, 8.5, 7.5, 7.5, 8.5, 7.5, 7.2])
    add("H057", "Immunology",
        "B2M/TAP1 loss-of-function immune-escape mutations sensitize tumors to NK-activating stress ligands / ER-quality control calreticulin",
        "B2M / TAP1 / TAP2 damaging mutations",
        "CALR, CANX, PDIA3, ULBP1/2",
        "Defective peptide loading traps misfolded MHC-I heavy chains in the ER, creating unfolded protein stress.",
        "DepMap 24Q4, MSK-CHORD",
        "B2M-mutant lines show no excess ER-chaperone dependency.",
        4, [7.8, 7.5, 7.8, 5.0, 9.0, 7.5, 7.5, 9.0, 7.5, 7.5])
    add("H058", "Immunology",
        "Tumor-secreted lactic acid/MCT4 (SLC16A3) acidifies TME while forcing tumor-intrinsic dependency on bicarbonate importer SLC4A4/CA9",
        "High SLC16A3 + HIF1A/glycolysis",
        "SLC4A4, SLC9A1, CA9, CA12",
        "High lactate extrusion requires intracellular pH neutralization via Na+/HCO3- cotransport.",
        "DepMap 24Q4, 3D Organoids (spheroid core acidosis), TCGA",
        "No SLC4A4/CA9 dependency in 3D organoids vs 2D.",
        3, [7.0, 8.5, 8.0, 6.5, 9.0, 8.2, 7.8, 8.8, 7.5, 7.5])
    add("H059", "Immunology",
        "Complement-regulatory CD55/CD59 overexpression protects against MAC lysis while sequestering GPI-anchor biosynthesis (PIGA/PIGT)",
        "High CD55/CD59/CD46",
        "PIGA, PIGM, DPM1, GPAA1",
        "Massive GPI-anchored protein output drains dolichol-phosphate-mannose and ER GPI transamidase capacity.",
        "DepMap 24Q4, TCGA",
        "CD55/CD59 levels do not correlate with PIGA/DPM1 dependency.",
        4, [8.0, 7.5, 7.2, 5.0, 9.0, 7.8, 7.5, 9.0, 7.2, 7.5])
    add("H060", "Immunology",
        "Immune-excluded TGFB1/CAF-rich stroma induces epigenetic hypermethylation of tumor MHC-I and sensitizes to DNMT1/EZH2",
        "Thorsson C6 TGF-beta dominant subtype",
        "EZH2, EED, DNMT1",
        "Exogenous TGF-beta locks PRC2 silencing on antigen presentation loci.",
        "TCGA Immune Subtypes, MSK-CHORD PD-L1",
        "Known EZH2/MHC-I repression; cell-intrinsic link absent.",
        2, [5.0, 8.2, 8.0, 7.0, 8.5, 7.5, 7.5, 8.5, 7.2, 7.5])

    # 7. EPIGENETICS (H061 - H068)
    add("H061", "Epigenetics",
        "KMT2C/KMT2D enhancer-loss tumors depend on H3K4me1 demethylase KDM1A or opposing acetyltransferase CBP/p300 (CREBBP/EP300)",
        "Damaging KMT2C or KMT2D mutation",
        "EP300, CREBBP, KDM5A, KDM6A",
        "Enhancer H3K4me1 depletion makes residual H3K27ac maintenance by p300/CBP rate-limiting.",
        "DepMap 24Q4, Sanger SCORE, PRISM inobrodib",
        "KMT2C/D mutant lines show no selective EP300/CREBBP sensitivity.",
        3, [7.2, 8.2, 8.0, 6.5, 9.5, 8.0, 7.8, 9.0, 7.5, 7.8])
    add("H062", "Epigenetics",
        "NSD2/WHSC1 t(4;14) or E1099K H3K36me2 expansion creates metabolic SAM-sink dependency on MAT2A and nicotinamide N-methyltransferase NNMT",
        "High NSD2 / H3K36me2 writer expression or mutation",
        "MAT2A, NNMT, AHCY",
        "Hyperactive histone methylation acts as a methylation sink depleting SAM and accumulating SAH.",
        "DepMap 24Q4, TCGA, PRISM",
        "No MAT2A/AHCY correlation with NSD2 after MTAP adjustment.",
        3, [7.5, 8.0, 7.5, 6.0, 9.5, 8.0, 7.8, 9.0, 7.5, 7.8])
    add("H063", "Epigenetics",
        "H3K27M / EZHIP PRC2-inhibition mimicry creates selective dependency on H3K27ac readers BRD2/BRD4 and DNA replication helicase",
        "EZHIP overexpression or H3F3A K27M",
        "BRD4, BRD2, HDAC2, TOP2A",
        "Loss of H3K27me3 spreads H3K27ac across chromatin, rendering cells hypersensitive to BET/HDAC disruption.",
        "DepMap 24Q4, TCGA, Brain CPTAC",
        "EZHIP expression outside DMG shows no BRD4 dependency.",
        2, [5.5, 8.8, 8.0, 8.0, 8.5, 8.2, 8.0, 9.0, 7.2, 7.8])
    add("H064", "Epigenetics",
        "DNA methylation reader MBD2/MECP2 dependency in CpG-island methylator phenotype (CIMP+) colorectal/glioma tumors",
        "IDH1/2 mutant or CIMP+ hypermethylation",
        "MBD2, MBD4, DNMT1, UHRF1",
        "CIMP+ tumors rely on methylated-DNA readers to keep silenced tumor suppressors and repeats repressed.",
        "DepMap 24Q4, TCGA COAD/LGG",
        "No differential MBD2/UHRF1 sensitivity in IDH-mutant models.",
        3, [7.2, 7.8, 7.5, 5.5, 8.5, 7.5, 7.2, 8.8, 7.5, 7.5])
    add("H065", "Epigenetics",
        "SWI/SNF ARID1A loss rewires enhancer-promoter looping onto Cohesin/STAG2, creating STAG2/SMC1A partial synthetic lethality",
        "ARID1A damaging mutation",
        "STAG2, RAD21, NIPBL, SMARCA2 (benchmark)",
        "Loss of BAF complex shifts architectural enhancer-promoter bridging onto cohesin.",
        "DepMap 24Q4, Sanger SCORE",
        "ARID1A-mutant lines show no STAG2 sensitivity compared to ARID1A-WT.",
        4, [8.0, 7.8, 8.0, 5.5, 9.5, 7.8, 7.8, 9.0, 7.0, 7.8])
    add("H066", "Epigenetics",
        "TET2/IDH-mutant 5hmC deficiency creates synthetic vulnerability to base-excision repair TDG or PARP/APEX1",
        "IDH1/2 or TET2 mutation",
        "TDG, APEX1, PARP1",
        "Accumulation of 5mC/5caC intermediates and oncometabolite 2-HG impairs HR and BER repair.",
        "DepMap 24Q4, TCGA, MSK-IMPACT",
        "No TDG/APEX1 selectivity in TET2/IDH mutants.",
        3, [7.0, 8.0, 7.8, 6.5, 9.0, 7.8, 7.8, 9.0, 7.5, 7.8])
    add("H067", "Epigenetics",
        "RNA m6A writer METTL3/METTL14 overload in MYC/FLT3-driven cancers forces dependency on m6A readers YTHDF1/2 or nuclear IGF2BP1",
        "High METTL3/METTL14 expression",
        "YTHDF2, IGF2BP1, IGF2BP3, WTAP",
        "Hyper-m6A tagging requires reader-mediated turnover to prevent stalled mRNP aggregates.",
        "DepMap 24Q4, TCGA",
        "METTL3-high lines show no selective YTHDF2/IGF2BP1 dependency.",
        3, [6.8, 7.8, 7.5, 6.5, 9.0, 7.5, 7.5, 9.0, 7.2, 7.5])
    add("H068", "Epigenetics",
        "BAF-complex PBRM1 loss in renal/cholangiocarcinoma sensitizes to cholesterol/mevalonate or hypoxia-inducible HIF2A (EPAS1)",
        "PBRM1 damaging mutation",
        "EPAS1, ARNT, SQLE, MSMO1",
        "PBRM1 buffers HIF1A/HIF2A transcriptional programs; loss amplifies EPAS1 addiction.",
        "DepMap 24Q4, TCGA KIRC",
        "Effect is strictly restricted to VHL-mutant ccRCC lineage.",
        2, [5.0, 8.5, 8.0, 7.5, 9.0, 8.0, 8.0, 9.0, 8.0, 7.8])

    # 8. NEUROSCIENCE (H069 - H076)
    add("H069", "Neuroscience",
        "Brain-metastatic (CNS_BRAIN) tropism selects for GABA-shunt (ABAT/ALDH5A1) and synaptic-vesicle glutamate uptake (SLC1A2/GRIN2B)",
        "CNS_BRAIN metastasis vs non-brain metastasis (MSK-CHORD)",
        "ABAT, ALDH5A1, GAD1, GRIN2B, NLGN3",
        "Neuronal-mimetic brain metastases metabolize ambient synaptic GABA/glutamate via ABAT to fuel the TCA cycle and co-opt NMDAR/NLGN3 signaling.",
        "MSK-CHORD 2024 (CNS_BRAIN), Brain CPTAC, DepMap CNS/metastatic lines",
        "CNS metastasis status shows no genomic or expression enrichment in GABA/glutamate genes after primary-tumor adjustment.",
        4, [8.2, 8.5, 8.5, 7.0, 8.5, 8.0, 7.8, 8.8, 7.8, 7.5])
    add("H070", "Neuroscience",
        "Tumor-innervation acetylcholine/muscarinic signaling (CHRM1/CHRM3) drives phospholipase-C/calcium ER store dependency (ITPR1/STIM1)",
        "High CHRM1/CHRM3/SLC18A3 cholinergic signature",
        "STIM1, ORAI1, ITPR1, CAMK2D",
        "Autocrine/paracrine cholinergic signaling requires continuous store-operated calcium entry (SOCE) via STIM1/ORAI1.",
        "DepMap 24Q4, TCGA, PRISM",
        "Cholinergic signature does not predict STIM1/ORAI1 dependency.",
        4, [8.0, 7.5, 7.5, 5.5, 9.0, 7.5, 7.2, 8.8, 7.2, 7.2])
    add("H071", "Neuroscience",
        "Axon-guidance Semaphorin/Plexin/Neuropilin reactivation (SEMA3A/PLXNA1/NRP1) creates cytoskeletal CRMP2/DPYSL2 & CDK5 vulnerability",
        "High PLXNA1/NRP1/DPYSL2 expression",
        "CDK5, DPYSL2, ROCK1, RAC1",
        "Cancer cells repurpose neuronal growth-cone guidance machinery for collective invasion.",
        "DepMap 24Q4, 3D Organoids, TCGA",
        "No selective CDK5 dependency in PLXNA1-high lines.",
        4, [7.8, 7.5, 7.2, 5.5, 9.0, 7.2, 7.0, 8.5, 7.2, 7.2])
    add("H072", "Neuroscience",
        "Beta-adrenergic / cAMP-PKA stress-axis activation in solid tumors creates phosphodiesterase PDE4D/PDE3A toxicity (velcrin-like SLFN12 sensitivity)",
        "High PDE3A + SLFN12 co-expression",
        "PDE3A, SLFN12, PRKACA",
        "Small-molecule PDE3A modulators act as molecular glues stabilizing the PDE3A-SLFN12 complex to cleave tRNA-Leu.",
        "DepMap 24Q4, PRISM anagrelide/zardaverine, TCGA",
        "Known SLFN12-PDE3A molecular glue benchmark; non-SLFN12 PDE4D lacks signal.",
        2, [5.5, 9.0, 8.2, 8.0, 9.0, 8.8, 8.5, 9.0, 8.2, 8.2])
    add("H073", "Neuroscience",
        "Neurotransmitter-transporter SLC6A1/SLC6A14/SLC38A1 hijacking creates selective membrane Na+-gradient reliance on Na+/K+-ATPase ATP1A1",
        "High Na+-coupled amino-acid/neurotransmitter transporter load",
        "ATP1A1, ATP1B1, SLC9A1",
        "Electrochemical Na+ symport overloads intracellular Na+, sensitizing cells to cardiac glycoside ATP1A1 blockade.",
        "DepMap 24Q4, PRISM digoxin/ouabain",
        "Ouabain sensitivity reflects only ATP1A1/ATP1B3 expression, not transporter load.",
        4, [7.8, 7.5, 7.2, 5.5, 9.0, 7.5, 7.5, 8.8, 6.0, 7.5])
    add("H074", "Neuroscience",
        "Myelin/oligodendrocyte-like lipid synthesis (UGT8/FA2H/GAL3ST1) in neural-crest & brain-tropic tumors sensitizes to sulfatide/ceramide balance",
        "High UGT8 / GAL3ST1 expression",
        "UGT8, GAL3ST1, ARSA, BPNT1",
        "Galactosylceramide/sulfatide biosynthesis protects against ER/oxidative stress in CNS-adapted tumors.",
        "DepMap 24Q4, TCGA, Brain CPTAC",
        "UGT8/GAL3ST1 dependency is absent across cell lines.",
        4, [8.2, 7.5, 7.2, 5.0, 9.0, 7.5, 7.2, 8.8, 7.5, 7.2])
    add("H075", "Neuroscience",
        "Gap-junction connexin (GJA1/GJB2) syncytial coupling buffers metabolic stress in 3D organoids but is invisible in 2D single-cell screens",
        "3D Organoid growth vs 2D + high GJA1/GJB2",
        "GJA1, GJB2, PANX1",
        "Direct cytoplasmic sharing of cGAMP, ATP, and glutathione across 3D spheroids creates emergent gap-junction vulnerability.",
        "3D Organoids vs 2D DepMap, TCGA",
        "No excess GJA1/GJB2 dependency in 3D organoids vs 2D.",
        4, [8.2, 8.0, 7.5, 5.5, 8.5, 7.5, 7.2, 8.8, 7.0, 7.2])
    add("H076", "Neuroscience",
        "Potassium channel EAG2/KCNH2/KCNN4 hyperpolarization drives G2/M volume condensation in brain/epithelial tumors",
        "High KCNN4 / KCNH2 expression",
        "KCNN4, KCNH2, LRRC8A",
        "Pre-mitotic cell rounding requires regulated K+/Cl- efflux via KCNN4 and VRAC (LRRC8A).",
        "DepMap 24Q4, PRISM senicapoc",
        "No selective KCNN4/LRRC8A CRISPR or chemical dependency.",
        3, [7.0, 7.5, 7.0, 5.5, 8.5, 7.2, 7.0, 8.5, 6.8, 7.2])

    # 9. MECHANOBIOLOGY (H077 - H084)
    add("H077", "Mechanobiology",
        "3D extracellular-matrix disengagement / suspension growth induces specific FAK (PTK2) and integrin-alphaV/beta1 (ITGAV/ITGB1) shift vs 2D plastic",
        "3D Organoid / suspension state vs 2D adherent plastic",
        "PTK2, ITGB1, ITGAV, TLN1, PXN",
        "Focal-adhesion signaling reverses or shifts between stiff polystyrene 2D plastic and soft Matrigel 3D organoids.",
        "NextGen 3D Organoids vs 2D DepMap, minipool format tests",
        "No differential PTK2/ITGB1 dependency between 3D and 2D.",
        2, [5.5, 9.0, 8.0, 8.0, 9.5, 8.5, 8.5, 9.0, 7.5, 8.0])
    add("H078", "Mechanobiology",
        "Piezo1/TRPV4 mechanosensitive Ca2+ channel overexpression in stiff desmoplastic tumors creates calcineurin/NFAT vulnerability",
        "High PIEZO1 / TRPV4 + CAF/ECM stiffness signature",
        "PIEZO1, PPP3CA, NFATC1",
        "Persistent mechano-calcium influx drives calcineurin-dependent survival signaling.",
        "DepMap 24Q4, TCGA, PRISM cyclosporin/tacrolimus",
        "PIEZO1 levels do not predict calcineurin sensitivity.",
        4, [7.8, 7.5, 7.5, 5.5, 9.0, 7.2, 7.2, 8.8, 7.0, 7.2])
    add("H079", "Mechanobiology",
        "Nuclear-lamina LMNA-low / high-nuclear-deformability states depend on ATR/CHK1 to survive confined-migration DNA breaks",
        "Low LMNA:LMNB1 ratio + mesenchymal motility",
        "ATR, CHEK1, TREX1, TOPBP1",
        "Low Lamin-A/C softens the nucleus, increasing mechanically induced envelope blebbing and replication-fork collapse.",
        "DepMap 24Q4, TCGA, PRISM berzosertib/prexasertib",
        "LMNA:LMNB1 ratio fails to predict ATR/CHK1 sensitivity after lineage/proliferation adjustment.",
        4, [8.0, 8.2, 8.0, 6.0, 9.0, 7.8, 7.5, 9.0, 7.5, 7.8])
    add("H080", "Mechanobiology",
        "Keratin/vimentin intermediate-filament switching (VIM-high / KRT-low) creates plectin (PLEC) and actin-myosin ROCK/MYH9 lethality",
        "High VIM / low pan-keratin ratio",
        "MYH9, ROCK1, ROCK2, PLEC, ARHGAP29",
        "Replacing rigid keratin cages with vimentin shifts tensile load onto actomyosin contractility.",
        "DepMap 24Q4, 3D Organoids, PRISM",
        "No selective MYH9/ROCK sensitivity in VIM-high lines after lineage adjustment.",
        4, [7.8, 7.8, 7.5, 5.5, 9.5, 7.5, 7.5, 9.0, 7.0, 7.5])
    add("H081", "Mechanobiology",
        "Glycocalyx bulky mucin overexpression (MUC1/MUC16/PODXL) drives mechanical membrane curvature stress and BAR-domain/endocytic reliance",
        "High MUC1/MUC16/MUC5AC mucinous expression",
        "C1GALT1, COSMC (C1GALT1C1), DNM2, CLTC",
        "Dense O-glycosylated mucin brushes require C1GALT1 O-glycan extension and clathrin/dynamin turnover.",
        "DepMap 24Q4, 3D Organoids, TCGA",
        "Mucinous signature shows no C1GALT1 dependency after lineage adjustment.",
        4, [8.0, 8.0, 7.8, 6.0, 9.0, 7.8, 7.5, 9.0, 7.5, 7.5])
    add("H082", "Mechanobiology",
        "Osmotic swelling & regulatory volume decrease via VRAC (LRRC8A/C) is required in hyper-anabolic PI3K/AKT-active cancers",
        "PIK3CA hotspot mutation / PTEN loss",
        "LRRC8A, WNK1, OXSR1, STK39",
        "mTOR-driven macromolecular crowding raises intracellular osmolarity, requiring WNK1-SPAK-VRAC ion efflux.",
        "DepMap 24Q4, TCGA",
        "PIK3CA/PTEN mutants show no WNK1/LRRC8A selectivity.",
        4, [8.2, 7.8, 7.8, 5.5, 9.5, 7.5, 7.5, 9.0, 7.5, 7.5])
    add("H083", "Mechanobiology",
        "Focal-adhesion microtubule-stabilization capture (KANK1/2-CLASP1/2) creates selective vulnerability in 2D-adherent vs suspension tumors",
        "Adherent vs Suspension growth pattern",
        "KANK2, CLASP1, CLASP2, FERMT2",
        "Cortical microtubule stabilizing complexes anchor focal adhesions specifically under substrate traction.",
        "DepMap 24Q4 GrowthPattern, 3D Organoids",
        "No difference between adherent and suspension/3D organoid dependencies.",
        4, [7.8, 7.5, 6.5, 5.5, 9.0, 7.5, 7.5, 8.8, 6.5, 7.2])
    add("H084", "Mechanobiology",
        "Hyaluronan-CD44 pericellular coat synthesis (HAS2/HAS3) exhausts cytosolic UDP-GlcA/UDP-GlcNAc pools unless buffered by UXS1/UGP2",
        "High HAS2/HAS3/CD44 expression",
        "UGP2, UXS1, GFPT1, PGM3",
        "Hyaluronan export consumes massive UDP-sugar equivalents, coupling ECM mechanics directly to sugar-nucleotide pools.",
        "DepMap 24Q4, TCGA, 3D Organoids",
        "HAS2/3 shows no independent contribution to UGP2/UXS1 beyond UGDH.",
        4, [8.0, 8.0, 7.5, 5.5, 9.5, 8.0, 7.8, 9.0, 7.5, 7.8])

    # 10. NETWORK SCIENCE (H085 - H092)
    add("H085", "Network Science",
        "Paralog synthetic-lethality buffering collapse in co-deleted chromosomal neighbors vs transcriptional silencing across cancer types",
        "Hemizygous or homozygous loss / silencing of Paralog A",
        "Paralog B (e.g., ENO1->ENO2, SMARCA4->SMARCA2, STAG2->STAG1, VPS4A->VPS4B, NXT1->NXT2)",
        "Systematic pan-cancer quantification of how many paralog pairs are true genetic vs expression-driven synthetic lethalities in 2D and 3D.",
        "DepMap 24Q4, 3D Organoids paralog tests, Sanger SCORE",
        "Already heavily charted in DepMap (mostly Category 1/2 benchmarks).",
        1, [2.5, 9.5, 8.8, 9.5, 9.8, 9.2, 9.2, 9.5, 8.5, 8.8])
    add("H086", "Network Science",
        "Protein-complex subunit 'orphan degradation' bottleneck: amplification of one complex subunit induces dependency on E3 ligases HUWE1/UBE2O/RNF126",
        "Focal CN gain of obligate multimeric complex subunits (ribosome/proteasome/CCT)",
        "HUWE1, UBE2O, RNF126, BAG6",
        "Orphan subunits lacking binding partners expose hydrophobic patches requiring quality-control E3 ubiquitination.",
        "DepMap 24Q4 CN+CRISPR, CPTAC protein-vs-RNA residual buffering",
        "Complex-stoichiometry imbalance shows no HUWE1/UBE2O dependency.",
        4, [8.2, 8.2, 7.5, 6.0, 9.0, 7.8, 7.5, 8.8, 7.0, 7.5])
    add("H087", "Network Science",
        "Co-dependency graph spectral bottlenecks: non-oncogenic metabolic hubs bridging glycolysis-lipid-glycosylation modules exhibit context-specific lethality",
        "High pathway-bridge expression flux",
        "Module-bridging enzymes (e.g., BPNT1, UGP2, PCYT1A, MPDU1)",
        "Graph-theoretic betweenness in metabolic networks identifies non-redundant bottleneck enzymes lacking parallel bypass routes.",
        "Reactome metabolic network, DepMap 24Q4, Sanger SCORE",
        "Betweenness centrality fails to enrich for selective context-specific dependencies.",
        4, [8.0, 8.0, 7.8, 6.0, 9.5, 8.0, 8.0, 8.8, 7.5, 7.8])
    add("H088", "Network Science",
        "Synthetic-rescue epistasis in human tumors: tumors exhibiting lethal Faucet-high/Drain-low mismatches undergo negative selection in TCGA/MSK",
        "High E_up + deletion/low expression of E_down in human tumors",
        "Tumor prevalence & Overall Survival (TCGA + MSK-IMPACT)",
        "If Faucet->Drain intoxication operates in vivo, tumors with high E_up should selectively avoid deep deletion/silencing of E_down (mutual exclusivity / positive selection of E_down).",
        "TCGA PanCanAtlas (N~10,852), MSK-IMPACT 50K (N=54,331)",
        "E_down deep deletions or lowest-decile expression occur at equal or higher frequency in E_up-high vs E_up-low tumors.",
        5, [9.0, 8.8, 8.5, 6.5, 9.5, 8.8, 8.5, 9.2, 8.5, 8.0])
    add("H089", "Network Science",
        "Signaling-hub isoform switching (PKM1/PKM2, FGFR2-IIIb/IIIc, CD44v/s) alters PPI edge topology more strongly than total gene expression",
        "Isoform switch ratio",
        "ESRP1, ESRP2, PTBP1, RBFOX2",
        "Splicing master-regulators rewire entire protein-protein interaction subnetworks simultaneously.",
        "DepMap 24Q4, TCGA",
        "ESRP1/2 dependency is purely lineage-confounded by epithelial identity.",
        3, [6.8, 8.0, 7.5, 6.5, 8.5, 7.5, 7.5, 8.8, 7.2, 7.2])
    add("H090", "Network Science",
        "Transcriptional co-dependency sign-inversion between primary tumors and metastatic/3D organoid states reveals microenvironmentally masked targets",
        "Primary 2D vs 3D Organoids",
        "Sign-inverted CRISPR dependencies",
        "Targets buffered by 2D nutrient excess (e.g. lipids, serine, oxygen) flip sign in 3D/in vivo contexts.",
        "DepMap 24Q4 vs NextGen 3D Organoids + Serum tests",
        "All 3D-specific dependencies are explained by serum/media composition.",
        4, [8.2, 8.5, 8.2, 7.0, 9.5, 8.0, 8.2, 9.0, 7.8, 8.0])
    add("H091", "Network Science",
        "Redundant RTK feedback rewiring (EGFR/ERBB2/MET/IGF1R) induces universal dependency on endosomal recycling RAB11A/VPS35/retromer",
        "Multi-RTK co-expression",
        "VPS35, VPS26A, RAB11A, SHOC2",
        "Blocking single RTKs fails due to receptor recycling; disabling retromer degrades all surface RTKs simultaneously.",
        "DepMap 24Q4, PRISM",
        "VPS35 is pan-essential with no selectivity for RTK-high lines.",
        4, [7.5, 7.8, 7.8, 5.5, 9.0, 7.5, 7.5, 9.0, 6.5, 7.5])
    add("H092", "Network Science",
        "Gene-regulatory mutual-exclusivity modules in MSK-IMPACT 50K pinpoint functional epistatic equivalence across rare drivers",
        "Somatic mutual exclusivity across 54,331 tumors",
        "Pathway-convergent druggable partners",
        "Large sample size (N=54,331) resolves within-tumor-type mutual exclusivity missed in smaller cohorts.",
        "MSK-IMPACT 50K, DepMap 24Q4",
        "Mutual exclusivity disappears after cancer-type stratification (Simpson's paradox).",
        3, [6.5, 8.5, 8.0, 7.0, 9.5, 8.0, 8.5, 9.0, 7.5, 8.0])

    # 11. CELLULAR SENESCENCE (H093 - H100)
    add("H093", "Cellular Senescence",
        "Therapy-induced senescence (TIS) SASP-secretion overload creates ER-folding/UPR IRE1alpha-XBP1 and BCL-XL (BCL2L1) survival dependency",
        "High senescence/SASP signature (CDKN1A, CDKN2A, IL6, SERPINE1)",
        "BCL2L1, ERN1 (IRE1), XBP1, MCL1",
        "Senescent tumor cells produce massive SASP secretomes, straining ER proteostasis and apoptotic thresholds.",
        "DepMap 24Q4, PRISM navitoclax, TCGA",
        "SASP signature fails to predict BCL2L1 or ERN1 sensitivity after lineage adjustment.",
        3, [6.5, 8.5, 8.2, 7.0, 9.0, 8.0, 8.0, 9.0, 7.2, 7.8])
    add("H094", "Cellular Senescence",
        "Mitochondrial dysfunction-associated senescence (MiDAS) forces reliance on NAD+/malate-aspartate shuttle MDH1/GOT1",
        "Low NAD+/NADH / high CDKN1A + OXPHOS-low",
        "GOT1, MDH1, NAMPT, SLC25A11",
        "Complex-I-impaired senescent-like cells require cytosolic pyruvate/aspartate oxidation to regenerate NAD+.",
        "DepMap 24Q4, TCGA",
        "No selective GOT1/MDH1 sensitivity in OXPHOS-low/CDKN1A-high lines.",
        3, [7.2, 8.0, 7.5, 6.0, 9.0, 7.8, 7.5, 8.8, 7.2, 7.5])
    add("H095", "Cellular Senescence",
        "Senolytic-resistant polyploid giant cancer cells (PGCCs) depend on lysosomal iron-ferritinophagy (NCOA4) and lipid-droplet lipophagy",
        "High ploidy + CDKN1A-high quiescent-like signature",
        "NCOA4, FTH1, ATG7, PNPLA2",
        "Slow-cycling polyploid cells buffer oxidative stress by sequestering iron in ferritin and lipids in droplets.",
        "DepMap 24Q4, TCGA",
        "NCOA4 shows no ploidy-dependent vulnerability.",
        4, [8.0, 7.5, 7.8, 5.0, 8.5, 7.5, 7.2, 8.8, 7.2, 7.2])
    add("H096", "Cellular Senescence",
        "cGAS-STING-driven SASP maintenance requires cytosolic DNA-repair nuclease TREX1 suppression and TBK1 activation",
        "High senescence score + intact STING1",
        "TBK1, IKBKE, BCL2L1",
        "Chronic SASP loops act as autocrine survival factors in post-chemotherapy residual tumors.",
        "DepMap 24Q4, TCGA",
        "Cell-autonomous CRISPR screens show no TBK1 dependency.",
        3, [6.8, 7.5, 7.5, 5.5, 8.5, 7.2, 7.2, 8.8, 7.0, 7.2])
    add("H097", "Cellular Senescence",
        "Telomerase-negative ALT (ATRX/DAXX-mutant) tumors rely on BLM/FANCM/RAD52 break-induced telomere replication",
        "ATRX or DAXX damaging mutation",
        "FANCM, BLM, RAD52, TOP3A",
        "ALT telomere lengthening generates unresolved recombination intermediates that collapse without FANCM/BLM.",
        "DepMap 24Q4, MSK-IMPACT 50K, TCGA",
        "Known ALT mechanism; verify if ATRX/DAXX mutants in DepMap show selective FANCM dependency.",
        2, [5.0, 9.0, 8.0, 8.0, 9.0, 8.5, 8.2, 9.0, 8.2, 7.8])
    add("H098", "Cellular Senescence",
        "Lipofuscin/lysosomal storage burden in slow-growing tumors sensitizes to NPC1/SMPD1 (acid sphingomyelinase) cationic amphiphilic drugs",
        "Low growth rate + high lysosomal/CD68-like gene program",
        "SMPD1, NPC1, CTSB",
        "Slow-dividing cells cannot dilute damaged lipids by mitosis, accumulating lysosomal lipofuscin.",
        "DepMap 24Q4 GrowthRate + PRISM siramesine/desipramine",
        "Low-growth-rate lines are globally less sensitive rather than more sensitive to CADs.",
        4, [8.0, 7.5, 7.5, 5.5, 9.0, 7.2, 7.2, 9.0, 6.8, 7.5])
    add("H099", "Cellular Senescence",
        "CDKN2A-intact vs CDKN2A-deleted senescent escape shifts dependency from CDK4/6 onto CDK2/CCNE1",
        "RB1-intact + CCNE1 amp / CDKN2A-intact",
        "CDK2, CCNE1, PKMYT1, WEE1",
        "Known RB1-CDK4/6 vs CCNE1-CDK2/PKMYT1 checkpoint dichotomy.",
        "DepMap 24Q4, MSK-IMPACT",
        "Established benchmark.",
        1, [2.0, 9.5, 9.0, 9.5, 9.5, 9.2, 9.2, 9.5, 8.5, 8.8])
    add("H100", "Cellular Senescence",
        "Nicotinamide-salvage exhaustion in senescent-like cells induces selective vulnerability to mitochondrial SIRT3/SIRT5 desuccinylase",
        "High senescence + low NAMPT/NAPRT",
        "SIRT3, SIRT5, NAMPT",
        "NAD+ depletion impairs mitochondrial sirtuins, causing hyper-succinylation/acetylation collapse.",
        "DepMap 24Q4, TCGA",
        "SIRT3/SIRT5 show zero essentiality in NAMPT-low models.",
        4, [7.8, 7.5, 7.2, 5.0, 9.0, 7.5, 7.2, 8.8, 7.5, 7.5])

    # 12. REGENERATIVE MEDICINE (H101 - H108)
    add("H101", "Regenerative Medicine",
        "Adult tissue regeneration pathway (Hippo/YAP + polyamine eIF5A hypusination) creates regenerative-mimic vulnerability to DHPS/DOHH",
        "High YAP1/TEAD + MYC regenerative signature",
        "DHPS, DOHH, ODC1",
        "Rapid tissue-repair proliferation relies on spermidine-dependent eIF5A hypusination to translate proline-rich ECM/growth factors.",
        "DepMap 24Q4, 3D Organoids, TCGA",
        "DHPS/DOHH dependency does not correlate with YAP1 signature after proliferation adjustment.",
        4, [7.8, 8.0, 7.5, 5.5, 9.0, 7.8, 7.5, 9.0, 7.2, 7.5])
    add("H102", "Regenerative Medicine",
        "Dedifferentiated hepatocyte/pancreatic acinar-to-ductal metaplasia (ADM) mimics regenerative plasticity and creates HNF4A/SOX9 switch dependency",
        "Low HNF4A / high SOX9 regenerative metaplasia",
        "SOX9, KLF5, HNF1B",
        "Metaplastic regeneration locks cells into a fetal-progenitor SOX9/KLF5 transcriptional circuit.",
        "DepMap 24Q4, 3D Organoids PDAC, TCGA PAAD/LIHC",
        "Strictly lineage-restricted to GI adenocarcinoma.",
        3, [6.5, 8.2, 7.8, 7.0, 9.0, 7.8, 7.8, 8.8, 7.2, 7.5])
    add("H103", "Regenerative Medicine",
        "Wound-healing coagulation-fibrinolysis hijacking (F3/PLAU/SERPINE1) drives tumor-intrinsic PAR1/2 (F2R/F2RL1) proliferative addiction",
        "High F3 (Tissue Factor) / F2R expression",
        "F2R, F2RL1, PLAU, PLAUR",
        "Tumors co-opt the wound-healing thrombin/PAR1 cascade as a persistent mitogenic GPCR loop.",
        "DepMap 24Q4, TCGA, PRISM vorapaxar",
        "Cell-autonomous F2R dependency absent in CRISPR screens.",
        4, [7.5, 7.2, 7.5, 5.0, 9.0, 7.2, 7.0, 8.8, 7.5, 7.2])
    add("H104", "Regenerative Medicine",
        "Stem-cell asymmetric division polarity (NUMB/PRKCI/LLGL1) loss creates atypical PKC (PRKCI) & Wnt-porcupine (PORCN) dependency",
        "High PRKCI / 3q26 amplicon or RNF43/ZNRF3 loss",
        "PRKCI, PORCN, WLS, CTNNB1",
        "Loss of asymmetric-division brakes forces symmetric stem expansion dependent on Wnt secretion and aPKC.",
        "DepMap 24Q4, 3D Organoids, PRISM LGK-974",
        "PORCN sensitivity restricted to RNF43/RSPO-altered GI organoids (partially known).",
        2, [5.0, 8.8, 8.0, 8.0, 9.0, 8.2, 8.2, 9.0, 7.8, 7.8])
    add("H105", "Regenerative Medicine",
        "Organ-regeneration polyploidization program (hepatocyte-like E2F7/8 loss) buffers genotoxic stress via translesion polymerase REV1/POLH",
        "High E2F-polyploidization / replication stress",
        "REV1, POLH, RAD18, PRIMPOL",
        "Regenerative endoreduplication tolerates replication blocks via error-prone TLS polymerases.",
        "DepMap 24Q4, TCGA",
        "No selective REV1/POLH dependency in WGD+/high-ploidy models.",
        4, [7.8, 7.5, 7.5, 5.5, 9.0, 7.5, 7.2, 8.8, 7.5, 7.2])
    add("H106", "Regenerative Medicine",
        "Vascular-niche endothelial mimicry (VEGFR2/CDH5/TIE1) sensitizes aggressive mesenchymal tumors to ferroptotic/lipid-peroxidation stress",
        "Vasculogenic mimicry signature (CDH5/KDR/PECAM1 in non-endothelial tumors)",
        "KDR, PIK3CA, SCD",
        "Mesenchymal tumors forming fluid-conducting channels acquire endothelial-like lipid and VEGF signaling.",
        "TCGA, DepMap 24Q4, PRISM",
        "CDH5/KDR expression in bulk TCGA reflects endothelial contamination rather than tumor cells.",
        4, [7.5, 6.8, 7.0, 5.0, 8.5, 6.8, 6.5, 9.0, 6.8, 7.0])
    add("H107", "Regenerative Medicine",
        "Blastema-like LIN28A/B reactivation suppresses let-7 miRNAs, creating RNA-binding IMP1/3 (IGF2BP1/3) & HMGA2 chromatin vulnerability",
        "High LIN28B / HMGA2 expression",
        "LIN28B, IGF2BP1, IGF2BP3, HMGA2",
        "Embryonic blastema reactivation stabilizes oncogenic mRNAs via IGF2BP1/3.",
        "DepMap 24Q4, TCGA",
        "No selective IGF2BP1 dependency after lineage adjustment.",
        3, [6.8, 8.0, 7.5, 6.5, 9.0, 7.8, 7.5, 8.8, 7.8, 7.5])
    add("H108", "Regenerative Medicine",
        "Peroxisomal ether-lipid synthesis (GNPAT/AGPS/FAR1) sustains regenerative membrane remodeling and creates PEX3/PEX19 peroxisome biogenesis vulnerability",
        "High AGPS / GNPAT / FAR1 ether-lipid program",
        "PEX3, PEX19, PEX1, AGPS, GNPAT",
        "Ether phospholipids (plasmalogens) regulate membrane fluidity and ferroptosis sensitivity; peroxisome biogenesis genes become conditionally essential in ether-lipid-rich tumors.",
        "DepMap 24Q4, Sanger SCORE, 3D Organoids, TCGA",
        "PEX gene dependency does not correlate with AGPS/GNPAT expression after lineage adjustment.",
        4, [8.2, 8.2, 7.8, 6.5, 9.5, 8.0, 8.0, 9.0, 7.5, 7.8])

    return rows


def main() -> None:
    rows = build_catalogue()
    df = pd.DataFrame(rows)
    df = df.sort_values(
        by=["Composite_Uncertainty_Adjusted_Score", "Composite_Point_Score"],
        ascending=[False, False],
    ).reset_index(drop=True)
    df["Rank"] = np.arange(1, len(df) + 1)

    csv_path = RESULTS_DIR / "hypothesis_catalogue_108.csv"
    df.to_csv(csv_path, index=False)

    # Save summary stats for downstream documentation
    summary = {
        "total_hypotheses": int(len(df)),
        "bridges_count": df["Cross_Disciplinary_Bridge"].value_counts().to_dict(),
        "novelty_category_counts": df["Novelty_Category_1_to_5"].value_counts().sort_index().to_dict(),
        "top_15": df[
            [
                "Rank",
                "Hypothesis_ID",
                "Lead_Program",
                "Cross_Disciplinary_Bridge",
                "Title",
                "Novelty_Category_1_to_5",
                "Composite_Low_Score",
                "Composite_Point_Score",
                "Composite_High_Score",
                "Composite_Uncertainty_Adjusted_Score",
            ]
        ]
        .head(15)
        .to_dict(orient="records"),
    }
    (RESULTS_DIR / "hypothesis_catalogue_summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")

    # Write Deliverable 2 markdown
    md_lines = [
        "# Deliverable 2: Ranked Catalogue of 108 Cross-Disciplinary Candidate Hypotheses",
        "",
        f"**Total Hypotheses:** {len(df)} | **Disciplines Covered:** {df['Cross_Disciplinary_Bridge'].nunique()} | **Scoring:** 10 dimensions (0–10 scale) with `[Low, Point, High]` uncertainty intervals and uncertainty-adjusted composite rank.",
        "",
        "## Novelty Category Key (Phase C)",
        "- `1`: Already established (positive calibration benchmarks only)",
        "- `2`: Previously hypothesised but untested",
        "- `3`: Partially supported but mechanistically unresolved",
        "- `4`: Supported by isolated findings not yet integrated across oncology/non-oncology disciplines",
        "- `5`: Potentially genuinely novel",
        "",
        "## Leading 5 Programs Selected for Phase E Empirical Testing (Pre-Registered Prior to Holdout Inspection)",
        "- **L1 (`H001`)**: Immunogenomics × Evolutionary Biology — 6p21.3 HLA-LOH collateral trap of MHC Class III genes (`SKIV2L`, `LSM2`, `VARS1`, `CSNK2B`, `BAG6`, `TUBB`).",
        "- **L2 (`H010`–`H017`, `H020`, `H054`)**: Pediatric Inborn Errors of Metabolism (Intoxication IEM / CDG / CASTOR) × Systems Oncology — Asymmetric Faucet→Drain endogenous self-poisoning & cofactor/carrier sequestration traps (`PAPSS1/2→BPNT1`, `DPAGT1/DPM1→MPDU1/RFT1`, `GALK1→GALT/GALE`, `BCAT1→HIBCH/ECHS1`, plus unbiased Reactome scan).",
        "- **L3 (`H021`–`H022`)**: Information Theory × Epigenetics — Transcriptional entropy & nuclear RNA surveillance (`MTREX`, `ZFC3H1`, `EXOSC`, `NXT1`, `SMG1`) in chromatin-deficient & MYC-amplified tumors.",
        "- **L4 (`H029`–`H030`, `H044`)**: Developmental Plasticity × Membrane Biophysics — 3D-preserved, non-GPX4, non-CDS2 secretory/proteoglycan/sphingolipid vulnerabilities in mesenchymal persister states.",
        "- **L5 (`H002`, `H046`–`H047`, `H049`)**: Complex Adaptive Systems × Chromosomal Evolution — Whole-genome doubling (WGD) & aneuploidy non-mitotic proteostasis (`NAE1`, `SAE1`, `UBA2`, `VCP`, `CHMP4B`).",
        "",
        "## Full Ranked Catalogue (`H001`–`H108`)",
        "",
        "| Rank | ID | Prog | Discipline | Title | Cat | Score [Low, Pt, High] | Unc-Adj |",
        "|---:|---|---|---|---|---:|---|---:|",
    ]
    for _, r in df.iterrows():
        prog = r["Lead_Program"] or "-"
        ci_str = f"[{r['Composite_Low_Score']:.2f}, {r['Composite_Point_Score']:.2f}, {r['Composite_High_Score']:.2f}]"
        title_clean = str(r["Title"]).replace("|", "/")
        md_lines.append(
            f"| {int(r['Rank'])} | {r['Hypothesis_ID']} | {prog} | {r['Cross_Disciplinary_Bridge']} | {title_clean} | {int(r['Novelty_Category_1_to_5'])} | {ci_str} | {r['Composite_Uncertainty_Adjusted_Score']:.3f} |"
        )
    (DOCS_DIR / "02_candidate_hypotheses_catalogue_108.md").write_text("\n".join(md_lines), encoding="utf-8")
    print(f"Generated {len(df)} hypotheses -> {csv_path}")
    print("Top 10 by Uncertainty-Adjusted Score:")
    print(df[["Rank", "Hypothesis_ID", "Lead_Program", "Composite_Uncertainty_Adjusted_Score", "Title"]].head(10).to_string(index=False))


if __name__ == "__main__":
    main()
