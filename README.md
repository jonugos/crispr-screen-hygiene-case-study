# Screen-Level Format Verification Prevents False Exclusion of Valid 3D Spheroid CRISPR Screens: Reproducibility Case Study with a Prespecified Benchmark

- **Public GitHub Repository & Submission Release:** [`https://github.com/jonugos/crispr-screen-hygiene-case-study`](https://github.com/jonugos/crispr-screen-hygiene-case-study) · ***PLOS One* Submission Release:** **`v1.2.0-plos-one-submission`** ([`releases/tag/v1.2.0-plos-one-submission`](https://github.com/jonugos/crispr-screen-hygiene-case-study/releases/tag/v1.2.0-plos-one-submission)) · Prior Human-Verified Benchmark Tag: `v1.1.0-case-study-submission` · Audit Baseline Tag: `v1.0.0-methods-audit`
- **Target Journal & Submission Framing:** *PLOS One* Research Article — **Reproducibility case study with a prespecified benchmark** (`RECOMMEND_NARROWER_REPRODUCIBILITY_CASE_STUDY`). Pre-frozen external testing (`451ac838`, `SHA-256: 82c319a4`) on **Han et al. (*Nature* 2020, `PMC7368463`)** exposed an uncompensated failure in our own audit classifier (`W1`, `src/pipeline_hygiene.py`), which falsely excluded **`10/10` (`100%`) valid 3D spheroid screens** because host LUAD cell lines carry `IsTraditional2D == True` in `Model.csv`. A revised screen-level classifier (`W2`, `src/methods_study/screen_hygiene_v2.py`) recovers all `10/10` 3D screens (`21/21` format accuracy, `15/15` derived summary columns rejected) **on the same Han et al. benchmark used to refine it** and awaits independent out-of-sample testing in a future study.
- **Worked-Example Leads Status (Unchanged):** **`C2` (`HLA-LOH / 6p21.3 -> TUBB4B`) and `C3` (`ALAS1 -> UROD`) remain CLOSED (`NO-GO`)**, and **`C4` (`HMGCS1 -> FDPS`) remains ON HOLD** per directive.

---

## Key External Benchmark Results (`Han et al., Nature 2020, PMC7368463`)

| Workflow Tested | Format Classification Scope | Raw `21` Format Match | Derived `15` Cols Rejected | Valid `3D` Falsely Excluded | `Exp` Donor Overlaps Caught (`4`) | Evaluation Context |
|---|---|---:|---:|---:|---:|---|
| **`Standard_Screen_QC`** (`Core-50 NNMD`) | **N/A (outside NNMD QC scope)** | **N/A** | `0/15` | `0/10` | `0/4` | Reagent QC only (`MOESM5` 2D `+1.12`, 3D `+0.85`; `MOESM7` mean `+0.53`) |
| **`W0_Original_PreAudit`** (`Model.csv` negative filter) | In scope (model history) | `10/21` (`47.6%`) | `0/15` | `0/10` (mislabeled `2D`) | `0/4` | Pools `10` 2D + `10` 3D into `"2D"`, erasing `2D`-vs-`3D` test |
| **`W1_Audit_v1_Unmodified_RawString`** (`src/pipeline_hygiene.py`, no ID map) | In scope (model history, raw) | **`1/21` (`4.8%`, `a549_2d`)** | **`0/15`** | **`10/10` (`100%`)** | **`1/4`** (`A549<->JHU-028`) | Pre-frozen (`451ac838`); unmapped raw names miss `h####`/`NCIH####` |
| **`W1_Audit_v1_Unmodified_MappedID`** (`src/pipeline_hygiene.py` + 10-line map) | In scope (model history, mapped) | **`10/21` (`47.6%`)** | **`0/15`** | **`10/10` (`100%`)** | **`4/4`** (`11/11` repeats) | Pre-frozen (`451ac838`); catches overlaps **but fails `<= 5%` 3D exclusion gate** |
| **`W2_Refined_ScreenLevel`** (`src/methods_study/screen_hygiene_v2.py`) | In scope (screen suffixes) | `21/21` (`100.0%`) | `15/15` | `0/10` (`0%`) | `4/4` (`11/11` repeats) | **Same-benchmark refinement**; recovers paired `TLN1`/`NHEJ1` (`FDR < 0.05`) |

---

## Single-Command Reproduction for Outside Reviewers (Zero Local Cache Required)

```bash
git clone https://github.com/jonugos/crispr-screen-hygiene-case-study.git
cd crispr-screen-hygiene-case-study
git checkout v1.2.0-plos-one-submission

# 1. Fast benchmark-only reproduction (~2.7 MB, fetches Han et al. + DepMap/NextGen metadata; independently verified by human author):
uv run --frozen python reproduce_methods_study.py --fetch-inputs --fetch-scope benchmark-only --clean-output

# 2. Full zero-cache headline reproduction (~2.53 GB, fetches DepMap 24Q4 + Sanger SCORE + Sanger 3D Organoids + live CMP JSON:API):
uv run --frozen python reproduce_methods_study.py --fetch-inputs --clean-output
```

See detailed instructions, *PLOS One* submission files, license terms, and exact reproduced-vs-cached boundaries in:
- [`submission/MANUSCRIPT_REPRODUCIBILITY_CASE_STUDY.md`](submission/MANUSCRIPT_REPRODUCIBILITY_CASE_STUDY.md) · [`submission/plos_one/Manuscript_PLOS_One.md`](submission/plos_one/Manuscript_PLOS_One.md)
- [`submission/COVER_LETTER.md`](submission/COVER_LETTER.md) · [`submission/plos_one/Cover_Letter_PLOS_One.md`](submission/plos_one/Cover_Letter_PLOS_One.md)
- [`submission/plos_one/Author_Approval_Checklist_and_Declarations.md`](submission/plos_one/Author_Approval_Checklist_and_Declarations.md)
- [`submission/DATA_AND_CODE_AVAILABILITY.md`](submission/DATA_AND_CODE_AVAILABILITY.md) · [`submission/REVIEWER_REPRODUCTION_INSTRUCTIONS.md`](submission/REVIEWER_REPRODUCTION_INSTRUCTIONS.md)
- [`manifests/data_manifest_sha256.csv`](manifests/data_manifest_sha256.csv) (`47` tracked entries) · [`results/methods_study/headline_claims_master_v1.csv`](results/methods_study/headline_claims_master_v1.csv) (`19` claims, `v1.2.0`)

## Automated Verifiers (All Exit `0`)

1. `src/methods_study/06_verify_methods_study.py`
2. `src/09_verify_all_deliverables.py`
3. `src/audit_c4/05_verify_audit.py`
4. `src/go_nogo_audit/07_verify_go_nogo_audit.py`
