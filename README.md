# Reproducibility Case Study & External Screen-Hygiene Benchmark (`oncology-grand-challenge`)

- **Tag / Version:** `v1.0.0-methods-audit`
- **Experimental Leads Status:** **`C2` (`HLA-LOH / 6p21.3 -> TUBB4B`) and `C3` (`ALAS1 -> UROD`) CLOSED (`NO-GO`)**; **`C4` (`HMGCS1 -> FDPS`) ON HOLD** per directive.
- **Submission Decision:** **`RECOMMEND_NARROWER_REPRODUCIBILITY_CASE_STUDY`** — unmodified `W1` (`src/pipeline_hygiene.py`) caught `4/4` DepMap `Exploratory` donor overlaps (including `A549` $\leftrightarrow$ `PT-cqv92I` $\leftrightarrow$ `JHU-028`) and `11/11` repeat-donor screens in **Han et al. (*Nature* 2020, `PMC7368463`)**, **but falsely excluded `10/10` (`100%`) valid 3D spheroid screens** (`47.6%` format accuracy) because host LUAD cell lines carry `IsTraditional2D == True` in `Model.csv`. Post-benchmark **`W2`** (`src/methods_study/screen_hygiene_v2.py`) achieves `100%` (`21/21`) format accuracy, rejects `15/15` derived summary columns, eliminates all false 3D exclusions (`0/10`), and recovers paired `TLN1` (`q = 0.0376`) and `NHEJ1` (`q = 0.0486`) hits.

---

## Single Reproduction Command

```powershell
# Using local cached data/ (verifies 47 SHA-256 checksums + frozen protocol lock)
.venv\Scripts\python.exe reproduce_methods_study.py --clean-output

# From a clean checkout pointing to an external cached data/ directory (auto-fetches Han et al. XLSX if missing)
python reproduce_methods_study.py --data-source <DATA_DIR> --clean-output
```

---

## Key Artifacts & Manifests

- **Locked Environment:** `uv.lock` · `manifests/environment_pip_freeze.txt` (`126` packages) · `manifests/environment_lock.json`
- **Data Checksum & Blocker Manifest (`47` files + blocked `26Q3` HTTP 403 endpoints):** `manifests/data_manifest_sha256.json` · `manifests/data_manifest_sha256.csv`
- **Pre-Download External Benchmark Protocol Freeze (Git Commit `451ac838...`):** `manifests/frozen_external_benchmark_protocol.json` (`SHA-256: 82c319a4...`)
- **Versioned Headline Claims (`18` rows):** `results/methods_study/headline_claims_master_v1.csv`
- **Reconciled Model Counts (`1,103 = 567 + 238 + 240 + 41 + 17`; `All2D = 1,045`; `+ 41 2DS = 1,086`):** `results/methods_study/model_count_reconciliation.json`
- **Manuscripts & Audit Docs:** `docs/12_scientific_manuscript_draft.md` · `docs/methods_reproducibility_manuscript_v1.md` · `docs/go_nogo_final_audit.md`

## Automated Verifiers (All Exit `0`)

1. `src/09_verify_all_deliverables.py`
2. `src/audit_c4/05_verify_audit.py`
3. `src/go_nogo_audit/07_verify_go_nogo_audit.py`
4. `src/methods_study/06_verify_methods_study.py`
