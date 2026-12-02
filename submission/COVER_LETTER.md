# Cover Letter — *PLOS One* Research Article Submission

**To:** The Editorial Board and Academic Editor, *PLOS One*  
**Manuscript Title:** *Screen-level assay ontology and sample-linked metadata prevent bidirectional format confounding in multi-format CRISPR screens: A reproducibility case study with two prespecified benchmarks*  
**Short Title:** *Screen-level assay hygiene across multi-format CRISPR benchmarks*  
**Article Type:** Research Article (Reproducibility case study with a prespecified benchmark; `v2.0.0-plos-one-submission`)  
**Repository & Submission Release:** `https://github.com/jonugos/crispr-screen-hygiene-case-study` · Release `v2.0.0-plos-one-submission` (`https://github.com/jonugos/crispr-screen-hygiene-case-study/releases/tag/v2.0.0-plos-one-submission`)

---

**Dear Academic Editor,**

Please find enclosed our revised Research Article (`v2.0.0-plos-one-submission`) for consideration in *PLOS One*, framed explicitly as a **reproducibility case study with a prespecified benchmark** and expanded into a three-study, `114`-screen multi-format validation benchmark. We target *PLOS One* because of its explicit commitment to transparent replication audits, negative findings, and computational methods evaluation (`https://journals.plos.org/plosone/s/criteria-for-publication`), and because we provide complete AI-tool and human-verification disclosure under *PLOS One* policy (`https://journals.plos.org/plosone/s/ethical-publishing-practice`).

In this submission:
1. **Pre-download Git freeze `B1` (`451ac838`, Han et al., `PMC7368463`):** Exposes why standard reagent essentiality QC (`NNMD` `+0.53`–`+1.12`) sits outside format/overlap classification and why unmodified audit rules (`W1`, `src/pipeline_hygiene.py`) rejected `0/15` derived columns, caught `1/4` raw vs `4/4` manually mapped `Exploratory` donor overlaps, and excluded `10/10` (`100%`) valid `3D` spheroids due to cell-line `IsTraditional2D == True` history. Tuning `W2` (`screen_hygiene_v2.py`) achieved `21/21` accuracy and `15/15` derived rejection **only on that same benchmark**.
2. **External `2 x 2` crossover `B2` (Neiswender et al., `Nature 2026`) & prospective pre-download Git freeze `B3` (`2daf627b`, Zimmerman et al., `Nat Commun 2025, PMC11885535`):** `Han`-tuned `W2` collapses to `0/18` (`0.0%`) on `B2` and `0/60` (`0.0%`) on `B3` out of sample, while model-origin grouping (`W0`/`W1`) commits bidirectional `2D <-> 3D` errors in `B2` that invert matched substrate effects (`r = -0.115`) and fabricate `4` false `FDR < 0.05` `"3D"` hits (`RPS4X` sex artifact, `SQLE` serum-free lipid artifact). Evaluating an untouched pre-frozen general ontology (`W3`, `screen_hygiene_v3.py`, `SHA-256: 80ed68aed1e7`) on unseen `B3` resolved `5/5` DepMap PDAC donors and committed `0/40` false-`2D` xenograft calls, while honestly exposing `60/60` header-only abstention (`InVitro1`, blank `A1`, and host-sex `Male1..4`/`Female1..4` column names)—recovering `60/60` (`100%`) and `17` `FDR < 0.05` genes (`AP2S1`, `AP2M1` `FDR = 5.46e-9`; `PTEN` `FDR = 9.76e-5`) only when linked to `MOESM4` metadata via `sample_meta_map`.
3. **Closed worked-example leads & full provenance:** Across reconciled DepMap `24Q4` (`1,103` models) and authentic Sanger `3D` organoids (`N = 155`), **`C2` and `C3` remain closed (`NO-GO`)** and **`C4` remains on hold**. Complete AI-tool and human-author verification disclosures are included, and `[AUTHOR CONFIRMATION REQUIRED]` placeholders await final author sign-off prior to portal upload.

**Sincerely,**  
**João Rocha-Gomes** [AUTHOR CONFIRMATION REQUIRED: Confirm title/degrees, affiliation, postal address, ORCID iD, email `jonugos@gmail.com`, and final author sign-off]  
Corresponding Author
