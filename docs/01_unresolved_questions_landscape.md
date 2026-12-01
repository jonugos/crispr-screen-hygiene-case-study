# Deliverable 1: Landscape of the Most Consequential Unresolved Questions in Cancer Biology (Phase A)

This Phase A opportunity map synthesizes 12 consequential mechanistic contradictions, cross-disciplinary blind spots, and clinical-translational failures across oncology, explicitly distinguishing **genuine knowledge gaps** from **apparent gaps caused by incomplete retrieval or experimental culture artifacts**.

---

## 1. Why Metabolic "Faucet" Inhibitors Fail Clinically vs. Endogenous "Drain" Intoxication Traps
- **Contradiction / Clinical Failure**: First-generation cancer metabolism drugs aimed to *starve* tumors of nutrients or anabolic inputs ("turning off the faucet"), including glutaminase inhibition (telaglenastat / CB-839 in `NCT04265534` KEAPSAKE [TERMINATED] and `NCT02771626` [TERMINATED]), IDO1 blockade (epacadostat in `NCT02752074` KEYNOTE-252/ECHO-301 [COMPLETED, negative primary endpoint] and `NCT03342352` [WITHDRAWN]), and mitochondrial Complex I inhibition (IACS-010759 in `NCT02882321` [TERMINATED] and `NCT03291938` [COMPLETED]). Tumors routinely bypassed faucet inhibitors via metabolic redundancy, stromal nutrient rescue (macropinocytosis, amino-acid cross-feeding), or systemic on-target toxicity (e.g., peripheral neuropathy / lactic acidosis).
- **Genuine Unknown**: Which metabolic pathways exhibit **asymmetric Faucet → Drain stoichiometry**, where inhibiting a downstream *clearance, hydrolysis, flippase, or export* enzyme ($E_{\text{down}}$) causes **non-rescuable intracellular self-poisoning** (accumulation of toxic sugar-nucleotides, 3'-phosphoadenosine 5'-phosphate [PAP], trapped dolichol-phosphate intermediates, or CoA-sequestering thioesters), analogously to **pediatric inborn errors of metabolism (intoxication IEMs, CDGs, and CASTOR conditions)**?
- **Benchmark vs. Gap**: *UGDH → UXS1* (UDP-glucuronic acid) and *SLC34A2 → XPR1* (phosphate) are established proof-of-concept benchmarks (Category 1). Whether the broader human metabolic network—especially sulfation (*PAPSS1/2 → BPNT1/SLC35B2*), dolichol-linked oligosaccharide flipping (*DPAGT1/DPM1 → MPDU1/RFT1*), or branched-chain acyl-CoA detoxification (*BCAT1/BCKDHA → HIBCH/ECHS1*)—harbors pan-cancer, primary-tumor-selected Faucet→Drain vulnerabilities remains systematically unresolved.

## 2. 2D Plastic vs. 3D Organoid / Physiological Media Contradictions
- **Contradiction**: Next-generation 3D organoid dependency mapping (*Nature*, 2026) revealed sharp divergences from 2D adherent cell lines, including dramatic apparent 3D dependencies such as *MSMO1* and *SQLE*. Yet serum/medium-controlled minipool screens demonstrated that sterol-pathway 3D dependencies are largely **culture-medium artifacts** caused by low exogenous lipid/cholesterol in organoid media rather than 3D geometry itself.
- **Genuine Unknown**: Which cellular state vulnerabilities (e.g., mesenchymal glycocalyx, proteoglycan sulfation, sphingolipid trafficking, focal adhesion remodeling) **persist across both 2D and 3D organoids** independently of serum/cholesterol depletion?

## 3. Antagonistic Pleiotropy of Immune Escape: The 6p21.3 Collateral Trap
- **Phenomenon**: Somatic LOH/copy-number loss of HLA class I on chromosome **6p21.3** (`HLA-A/B/C`) is a major mechanism of tumor immune evasion and checkpoint resistance across solid cancers.
- **Overlooked Cross-Disciplinary Link**: The human extended MHC Class III locus (6p21.32–6p21.33) embeds at least 19 essential/housekeeping RNA-surveillance, translation, splicing, and proteostasis genes (*SKIV2L*, *LSM2*, *VARS1*, *CSNK2B*, *BAG6*, *TUBB*, *ABCF1*, *DXO*, *RPS18*, *BRD2*, *PPP1R10*, *NELFE*) directly between the `HLA` clusters.
- **Genuine Unknown**: Does immune-evasive 6p21.3 loss impose systematic, dosage-sensitive CYCLOPS haploinsufficiency or paralog/exosome synthetic lethality on these hitchhiking Class III genes—creating a cell-intrinsic vulnerability specifically in immune-cold, HLA-LOH tumors?

## 4. Whole-Genome Doubling (WGD) & Aneuploidy Beyond Mitotic Kinesins
- **Contradiction**: WGD occurs in >30% of metastatic solid tumors and carries poor prognosis, yet clinical targeting remains largely confined to mitotic spindle kinesin *KIF18A*. Meanwhile, broad ubiquitin-like modifier inhibitors (e.g., neddylation inhibitor pevonedistat / MLN4924 in `NCT03268954` [Phase 3 COMPLETED] and `NCT04090736`; SUMOylation inhibitor subasumstat) showed limited efficacy in **unstratified** trials.
- **Genuine Unknown**: Do WGD+ / high-aneuploidy tumors exhibit selective, non-mitotic proteostasis dependencies (*NAE1/UBA3*, *SAE1/UBA2*, *VCP/p97*, nuclear-envelope ESCRT-III repair) once proliferation rate and lineage are rigorously controlled?

## 5. Transcriptional Entropy & Nuclear RNA Quality-Control Saturation
- **Unresolved Paradox**: Chromatin/epigenetic loss-of-function drivers (*SETD2*, *ARID1A*, *SMARCA4*, *BAP1*, *KMT2C/D*) and *MYC* amplification elevate cryptic transcription, intron retention, and premature termination codons (PTCs), yet these tumors survive without globally activating apoptosis.
- **Genuine Unknown**: Whether chromatin-mutant tumors cross an **information-theoretic channel-capacity threshold** that makes nuclear RNA exosome/PAXT (*MTREX*, *ZFC3H1*, *EXOSC3/10*), mRNP export (*NXT1*, *NXF1*), or nonsense-mediated decay (*SMG1*, *UPF1*) conditionally essential.

## 6. Mesenchymal Therapy-Persister Vulnerabilities Without *GPX4* Toxicity
- **Contradiction**: Mesenchymal/neural-crest-like persister cells resist targeted and cytotoxic therapy and depend on *GPX4* and *CDS2* (Category 1 benchmarks), but direct GPX4 inhibition causes severe systemic renal/hepatic/immune toxicity.
- **Genuine Unknown**: Are there druggable, non-GPX4, non-CDS2 membrane, glycosphingolipid (*UGCG*), glycosaminoglycan (*EXT1/SLC35B2*), or secretory bottlenecks in mesenchymal states that survive lineage adjustment and 3D organoid testing?

## 7. Evolutionary Trade-Offs of Other Recurrent Immune-Evasion Deletions (9p21.3 & 9p24.1)
- **Gap**: Beyond *MTAP–PRMT5* on 9p21.3, how co-deletion of the type-I interferon cluster (*IFNB1*) or co-amplification of *CD274/JAK2* (9p24.1) alters tumor-intrinsic polyamine, nucleotide, or immunoproteasome (*PSMB8/9*) dependencies remains inconsistently tested across pan-cancer functional screens.

## 8. Organotropic Metastasis & Neural Co-Optation (`CNS_BRAIN` vs. `LIVER`)
- **Gap**: Clinical genomics cohorts (e.g., MSK-CHORD) track organ-specific metastases, yet it remains poorly resolved which cell-intrinsic metabolic/synaptic programs (GABA shunt *ABAT*, sialylation, sulfatide lipid remodeling) are selected specifically in brain vs. visceral metastases after controlling for primary tumor histology.

## 9. Protein-Level Buffering vs. mRNA Biomarkers (Proteogenomic Discordance)
- **Apparent vs. Genuine Gap**: Many mRNA biomarkers fail clinically because protein stoichiometry in multimeric complexes is post-translationally buffered. Cross-validating RNA-derived hypotheses in primary human mass-spectrometry proteomics (CPTAC) and TCGA RPPA is essential before claiming translational utility.

## 10. Extrachromosomal DNA (ecDNA) & Copy-Number Cutting Artifacts in CRISPR Screens
- **Methodological Contradiction**: Uncorrected CRISPR-Cas9 screens overestimate dependencies at amplified loci due to double-strand-break cutting toxicity. Any putative dependency linked to focal amplification or high CN burden must explicitly survive both Chronos CN-correction AND sensitivity comparison against uncorrected CRISPR scores.

## 11. Senescence-Associated Secretory Phenotype (SASP) & Slow-Cycling Persistence
- **Gap**: Slow-cycling, polyploid, or senescent-like cancer cells evade cell-cycle drugs; whether lysosomal lipid/iron storage (*NCOA4*, *SMPD1*, *ATP6V1A*) or SASP ER-proteostasis (*ERN1/BCL2L1*) represent cell-autonomous vulnerabilities vs. microenvironmental dependencies remains unsettled.

## 12. Bulk Tumor Deconvolution & Microenvironmental Masking in Survival Analysis
- **Methodological Blind Spot**: In bulk primary tumor cohorts (TCGA), apparent associations between metabolic/immune genes and survival are routinely confounded by leukocyte infiltration, CAF stroma, tumor purity, and proliferation rate. Rigorous survival and epistatic selection models must explicitly adjust for purity, immune fractions, proliferation, and cancer-type stratification.
