# Reviewer Reproduction Instructions

These instructions allow an independent reviewer on a clean machine with **zero access to the original host cache** to clone the verified public GitHub repository, fetch required public inputs from authoritative DOIs/URLs, and reproduce the external benchmark and reconciled headline tables end-to-end.

---

## 1. Repository & Release Tags

- **Public GitHub Repository:** `https://github.com/jonugos/crispr-screen-hygiene-case-study`
- **Clone URL:** `https://github.com/jonugos/crispr-screen-hygiene-case-study.git`
- **Submission Release (*PLOS One* Research Article Package):** **`v1.2.0-plos-one-submission`** (`https://github.com/jonugos/crispr-screen-hygiene-case-study/releases/tag/v1.2.0-plos-one-submission`)
- **Prior Human-Verified Benchmark Release:** `v1.1.0-case-study-submission` (`https://github.com/jonugos/crispr-screen-hygiene-case-study/tree/v1.1.0-case-study-submission`)
- **Original Baseline Audit Tag:** `v1.0.0-methods-audit` (`https://github.com/jonugos/crispr-screen-hygiene-case-study/tree/v1.0.0-methods-audit`)
- **Pre-Download External Protocol Freeze Commit:** `451ac83894d0aa63f54d90b061bad422d5db258b` (`SHA-256: 82c319a45385beae1731c508329256eb7af57500b5e177a9cae21babd781df3d`)

---

## 2. Prerequisites

- **Git** and **`uv`** (`https://docs.astral.sh/uv/`), Python **`>= 3.13`** (pinned in `pyproject.toml` and `uv.lock`).
- **Network Access:** HTTPS access to `ndownloader.figshare.com`, `static-content.springer.com`, `cog.sanger.ac.uk`, and `api.cellmodelpassports.sanger.ac.uk`.
- **Disk Space:**
  - `--fetch-scope benchmark-only`: `~5 MB` (`7` files, `< 15 seconds`) — reproduces the entire **Han et al. (`PMC7368463`)** external benchmark (`HC-17`, `HC-18`, `HC-19`). Independently verified line-for-line by the human corresponding author from a clean clone of `v1.1.0-case-study-submission` and re-verified on `v1.2.0-plos-one-submission`.
  - `--fetch-scope headline-all` (default): `~2.7 GB` (`16` public downloads + processed parquet subsets + git-tracked `cohort_lock_manifest.json`) — reproduces all external benchmark outputs, DepMap `1,103` conservation, `All2D` `1,045` vs `1,086` sensitivity regressions, `ALAS1–Heme6` cohort comparisons (`HC-01`, `HC-11`), manifests, `headline_claims_master_v1.csv`, `Fig1`, *PLOS One* submission files, and all `4` verifiers.

---

## 3. Clean Checkout & Zero-Cache Reproduction Commands

```bash
git clone https://github.com/jonugos/crispr-screen-hygiene-case-study.git crispr-hygiene-review
cd crispr-hygiene-review
git checkout v1.2.0-plos-one-submission
```

### Option A — Fast Reviewer Mode (~2.7 MB, External Han et al. Benchmark Only)

```bash
uv run --frozen python reproduce_methods_study.py --fetch-inputs --fetch-scope benchmark-only --clean-output
```

Verify outputs in `results/methods_study/`:
- `external_benchmark_workflow_comparison.csv`
- `external_benchmark_screen_audit.csv`
- `external_benchmark_downstream_impact.csv`
- `external_benchmark_han2020_summary.json`

### Option B — Full Zero-Cache Headline Reproduction (~2.53 GB Download + Parquet Prep + Verifiers)

```bash
uv run --frozen python reproduce_methods_study.py --fetch-inputs --clean-output
```

This single command automatically:
1. Verifies that `manifests/frozen_external_benchmark_protocol.json` matches its pre-download git-freeze `SHA-256` (`82c319a45385beae...`), and verifies commit `451ac83894d0aa63f54d90b061bad422d5db258b` is in git history.
2. Runs `scripts/fetch_public_inputs.py --scope headline-all` to download all `16` public files into `./data/`, checks exact `SHA-256` checksums on all `15` static files plus live Sanger CMP JSON:API schema/counts, and converts the required target/pathway columns into `./data/processed/*.parquet`.
3. Runs steps `01_reconcile_record_and_evidence.py` $\to$ `03_run_external_benchmark_han2020.py` $\to$ `04_build_master_claims_and_manifests.py` $\to$ `05_plot_methods_figure.py` $\to$ `07_package_plos_one_submission.py` $\to$ `06_verify_methods_study.py`.

---

## 4. Running All Four Automated Verifiers in the Fresh Checkout

```bash
uv run --frozen python src/methods_study/06_verify_methods_study.py
uv run --frozen python src/09_verify_all_deliverables.py
uv run --frozen python src/audit_c4/05_verify_audit.py
uv run --frozen python src/go_nogo_audit/07_verify_go_nogo_audit.py
```

All four scripts must exit with code `0`. Note that claims `HC-02`–`HC-10` and `HC-12`–`HC-16` in `results/methods_study/headline_claims_master_v1.csv` read git-committed upstream intermediate tables under `results/`, `results/audit_c4/`, and `results/go_nogo_audit/` verified by these four scripts, rather than re-running upstream Phases A–G from scratch.

> **OS Note:** On Linux/macOS/Windows, if Windows Application Control blocks `.pyd` C-extensions in a user-managed Python environment, `src/stats_utils.py` and `src/methods_study/xlsx_minimal_reader.py` avoid compiled `statsmodels`/`openpyxl`/`sklearn` extensions and run using pure `numpy`, `scipy`, `pandas`, and `pyarrow`.
