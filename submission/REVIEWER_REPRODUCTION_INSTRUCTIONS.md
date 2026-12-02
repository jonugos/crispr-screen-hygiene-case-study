# Reviewer Reproduction Instructions

These instructions allow an independent reviewer on a clean machine with **zero access to the original host cache** to clone the verified public GitHub repository, fetch required public inputs from authoritative DOIs/URLs, and reproduce the three-study multi-format benchmark (`B1`, `B2`, and prospective pre-frozen `B3`) plus all reconciled headline tables end-to-end.

---

## 1. Repository & Release Tags

- **Public GitHub Repository:** `https://github.com/jonugos/crispr-screen-hygiene-case-study`
- **Clone URL:** `https://github.com/jonugos/crispr-screen-hygiene-case-study.git`
- **Revised Submission Release (*PLOS One* `v2.0.0`):** **`v2.0.0-plos-one-submission`** (`https://github.com/jonugos/crispr-screen-hygiene-case-study/releases/tag/v2.0.0-plos-one-submission`)
- **Prior Releases:** `v1.2.0-plos-one-submission`, `v1.1.0-case-study-submission`, `v1.0.0-methods-audit`
- **Git Pre-Download Protocol Freezes:**
  - `B1` (`Han 2020`): `451ac83894d0aa63f54d90b061bad422d5db258b` (`SHA-256: 82c319a45385beae1731c508329256eb7af57500b5e177a9cae21babd781df3d`)
  - `B3` (`Zimmerman 2025` + `W3` `screen_hygiene_v3.py`): `2daf627b420851bc2cb016acb3501f5cc343e551` (`SHA-256: f931ab13273eaeefba05baf97217caa9e849a39f1299159719fa138e23679ea7`; `W3` `SHA-256: 80ed68aed1e7c534bec1bb96f7cb8a5e47234fbd21a8a367b15bfc31eda9137e`)

---

## 2. Clean Checkout & Zero-Cache Reproduction Commands

```bash
git clone https://github.com/jonugos/crispr-screen-hygiene-case-study.git crispr-hygiene-review
cd crispr-hygiene-review
git checkout v2.0.0-plos-one-submission
```

### Option A — Fast Reviewer Mode (~3.4 MB, All 3 Multi-Format Benchmarks `B1` + `B2` + `B3`)

```bash
uv run --frozen python reproduce_methods_study.py --fetch-inputs --fetch-scope benchmark-only --clean-output
```

Fetches `12` checksum-verified public files (`Han 2020`, `Neiswender 2026` minipool, `Zimmerman 2025`, and DepMap/NextGen metadata), verifies both Git pre-download freezes and `W3` byte immutability, runs `03_run_external_benchmark_han2020.py` and `08_run_multicohort_benchmark.py`, and regenerates `external_benchmark_*` and `multicohort_*` CSV/JSON outputs in `results/methods_study/`.

### Option B — Full Zero-Cache Headline Reproduction (~2.53 GB Download + Parquet Prep + Figures + Verifiers)

```bash
uv run --frozen python reproduce_methods_study.py --fetch-inputs --clean-output
```

Runs `scripts/fetch_public_inputs.py --scope headline-all` (`21` public downloads + `data/processed/*.parquet`) and executes steps `01 -> 03 -> 08 -> 04 -> 05 -> go_nogo_audit/05_plot_c3_c2_figure.py -> 07 -> 06`.

---

## 3. Running All Four Automated Verifiers in the Fresh Checkout

```bash
uv run --frozen python src/methods_study/06_verify_methods_study.py
uv run --frozen python src/09_verify_all_deliverables.py
uv run --frozen python src/audit_c4/05_verify_audit.py
uv run --frozen python src/go_nogo_audit/07_verify_go_nogo_audit.py
```

All four scripts must exit with code `0`. Claims `HC-02`–`HC-10` and `HC-12`–`HC-16` assemble git-committed upstream tables verified by `09`, `05`, `07`, and `06`.
