# Screen-Level Assay Ontology & Sample Metadata Prevent Bidirectional Format Confounding in Multi-Format CRISPR Screens (`v2.0.0-plos-one-submission`)

- **Public GitHub Repository & Release:** [`https://github.com/jonugos/crispr-screen-hygiene-case-study`](https://github.com/jonugos/crispr-screen-hygiene-case-study) · ***PLOS One* Submission Release:** **`v2.0.0-plos-one-submission`** ([`releases/tag/v2.0.0-plos-one-submission`](https://github.com/jonugos/crispr-screen-hygiene-case-study/releases/tag/v2.0.0-plos-one-submission)) · Prior Milestones: `v1.2.0-plos-one-submission`, `v1.1.0-case-study-submission`, `v1.0.0-methods-audit`
- **Framing & Prespecified Benchmark Verdict:** *PLOS One* Research Article — **Reproducibility case study with a prespecified benchmark** (`B1`: `RECOMMEND_NARROWER_REPRODUCIBILITY_CASE_STUDY`), extended with a `2 x 2` crossover benchmark (`B2`) and a **Git-frozen pre-download prospective validation** (`B3`, `commit 2daf627b`, untouched `W3` `SHA-256: 80ed68aed1e7`).
- **Worked-Example Leads Status (Unchanged):** **`C2` (`HLA-LOH / 6p21.3 -> TUBB4B`) and `C3` (`ALAS1 -> UROD`) remain CLOSED (`NO-GO`)**, and **`C4` (`HMGCS1 -> FDPS`) remains ON HOLD**.

---

## Multi-Cohort Benchmark Summary (`114` Screens/Columns Across `B1`, `B2`, `B3`)

| Benchmark (`N`) | `Standard QC` (`NNMD`) | `W0` (`Model.csv`) | `W1` (`Audit v1 +Map`) | `W2` (`Han`-Tuned) | `W3` (`Pre-Frozen Hdr`) | `W3` (`+Sample Meta`) |
|---|---|---|---|---|---|---|
| **`B1` (`Han 2020`, `21` + `15` der.)** | Out of scope (`0/15`, `0/4` `Exp`) | `10/21`, `0/15`, `0/4` `Exp` | `10/21` (`0/10` 3D, `0/15`, `4/4` `Exp`) | `21/21` (in-sample) | `21/21`, `15/15`, `10/10` DM | `21/21`, `15/15`, `10/10` DM |
| **`B2` (`Neiswender 2026`, `18` `2x2`)** | Out of scope (`0/4` DM) | `7/18` (4 FDR artifacts, `r=-0.115`) | `6/18` (`8/11` Dome excl.) | **`0/18` (OOS collapse)** | **`18/18` (`7/7` donors)** | **`18/18` (`7/7` donors)** |
| **`B3` (`Zimmerman 2025`, `60`, Prosp.)** | Out of scope (`NNMD +1.35`) | `20/60` (`40/40` into 2D) | `20/60` (`40/40` excl.) | **`0/60` (`0/5` donors)** | `0/60` hdr-abstains (`0/40` false-2D, **`5/5` DM**) | **`60/60` (`40/40` *in vivo*, `17` FDR hits)** |

---

## Single-Command Reproduction for Outside Reviewers (Zero Local Cache Required)

```bash
git clone https://github.com/jonugos/crispr-screen-hygiene-case-study.git
cd crispr-screen-hygiene-case-study
git checkout v2.0.0-plos-one-submission

# 1. Fast benchmark-only reproduction (~3.4 MB, reproduces B1 Han + B2 Neiswender + B3 Zimmerman):
uv run --frozen python reproduce_methods_study.py --fetch-inputs --fetch-scope benchmark-only --clean-output

# 2. Full zero-cache headline reproduction (~2.53 GB, full DepMap + Sanger + Figures Fig1-Fig3 + S1-S2 + All 4 Verifiers):
uv run --frozen python reproduce_methods_study.py --fetch-inputs --clean-output
```

## Key Submission & Verification Paths

- [`submission/MANUSCRIPT_REPRODUCIBILITY_CASE_STUDY.md`](submission/MANUSCRIPT_REPRODUCIBILITY_CASE_STUDY.md) · [`submission/plos_one/Manuscript_PLOS_One.md`](submission/plos_one/Manuscript_PLOS_One.md)
- [`submission/COVER_LETTER.md`](submission/COVER_LETTER.md) · [`submission/plos_one/Author_Approval_Checklist_and_Declarations.md`](submission/plos_one/Author_Approval_Checklist_and_Declarations.md)
- [`submission/DATA_AND_CODE_AVAILABILITY.md`](submission/DATA_AND_CODE_AVAILABILITY.md) · [`submission/REVIEWER_REPRODUCTION_INSTRUCTIONS.md`](submission/REVIEWER_REPRODUCTION_INSTRUCTIONS.md)
- [`manifests/data_manifest_sha256.csv`](manifests/data_manifest_sha256.csv) (`50` tracked entries) · [`results/methods_study/headline_claims_master_v1.csv`](results/methods_study/headline_claims_master_v1.csv) (`21` claims, `v2.0.0`)
- **Automated Verifiers (all exit `0`):** `src/methods_study/06_verify_methods_study.py`, `src/09_verify_all_deliverables.py`, `src/audit_c4/05_verify_audit.py`, `src/go_nogo_audit/07_verify_go_nogo_audit.py`.
