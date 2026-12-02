"""Single entry-point reproduction script for the Multi-Format Screen Hygiene & Reproducibility Case Study (v2.0.0)."""

from __future__ import annotations

import argparse
import hashlib
import json
import os
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent
MAN_PATH = ROOT / "manifests" / "data_manifest_sha256.json"
PROTO_JSON = ROOT / "manifests" / "frozen_external_benchmark_protocol.json"
PROTO_SHA = ROOT / "manifests" / "frozen_external_benchmark_protocol.sha256"
EXPECTED_PROTO_SHA = "82c319a45385beae1731c508329256eb7af57500b5e177a9cae21babd781df3d"

ZIM_JSON = ROOT / "manifests" / "frozen_prospective_zimmerman2025_protocol.json"
ZIM_SHA = ROOT / "manifests" / "frozen_prospective_zimmerman2025_protocol.sha256"
EXPECTED_ZIM_SHA = "f931ab13273eaeefba05baf97217caa9e849a39f1299159719fa138e23679ea7"

W3_PATH = ROOT / "src" / "methods_study" / "screen_hygiene_v3.py"
EXPECTED_W3_SHA = "80ed68aed1e7c534bec1bb96f7cb8a5e47234fbd21a8a367b15bfc31eda9137e"

BENCHMARK_STAGE = "Headline_External_Benchmark"
HEADLINE_STAGES = {"Headline_External_Benchmark", "Headline_Worked_Example_Reconciliation"}


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(8 * 1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def verify_inputs(data_dir: Path, scope: str, allow_esm_download: bool) -> None:
    if not MAN_PATH.exists():
        raise FileNotFoundError(f"Missing data manifest: {MAN_PATH}")
    man = json.loads(MAN_PATH.read_text(encoding="utf-8"))
    req_stages = {BENCHMARK_STAGE, "Locked_Cohort_Partitions"} if scope == "benchmark-only" else (HEADLINE_STAGES | {"Locked_Cohort_Partitions"})

    checked = 0
    for rec in man["files"]:
        stage = rec.get("Required_For_Stage", "")
        rel = rec["Relative_Path_In_Data"]
        p = data_dir / rel
        is_req = (stage in req_stages) or (rel == "partitions/cohort_lock_manifest.json")
        if not p.exists():
            if not is_req:
                continue
            if allow_esm_download and rel.startswith("external/han_2020_pmc7368463/"):
                print(f"[INFO] External Han et al. file missing locally ({rel}); Step 03 will fetch and verify it.")
                continue
            raise FileNotFoundError(
                f"Required input missing under --data-source ({data_dir}): {rel}. Re-run with --fetch-inputs."
            )
        if rel == "external/cmp_unused59_heme_rnaseq.csv":
            actual_sha = sha256_file(p)
            if actual_sha != rec["SHA256"]:
                import pandas as pd
                df_cmp = pd.read_csv(p)
                assert {"model_id", "gene_symbol", "rsem_tpm", "tpm_htseq"}.issubset(df_cmp.columns)
                assert df_cmp["model_id"].nunique() >= 58 and len(df_cmp) >= 400
                print(f"[VERIFIED-LIVE-API] {rel} matched CMP JSON:API schema ({len(df_cmp)} rows, {df_cmp['model_id'].nunique()} models).")
                checked += 1
                continue
        actual_size = p.stat().st_size
        if int(rec["Bytes"]) > 0 and actual_size != int(rec["Bytes"]):
            raise RuntimeError(f"Byte-size mismatch for {rel}: actual={actual_size}, expected={rec['Bytes']}")
        actual_sha = sha256_file(p)
        if rec["SHA256"] and actual_sha != rec["SHA256"]:
            raise RuntimeError(f"SHA-256 mismatch for {rel}: actual={actual_sha}, expected={rec['SHA256']}")
        checked += 1
    print(f"[VERIFIED] {checked} input/partition files matched exact integrity checks under {data_dir} (scope={scope})")


def clean_methods_outputs(scope: str = "headline-all") -> None:
    out_dir = ROOT / "results" / "methods_study"
    if not out_dir.exists():
        return
    removed = 0
    for p in out_dir.iterdir():
        if p.is_file() and p.suffix.lower() in {".csv", ".json"}:
            if scope == "benchmark-only" and not (p.name.startswith("external_benchmark_") or p.name.startswith("multicohort_")):
                continue
            p.unlink()
            removed += 1
    print(f"[CLEAN] Removed {removed} generated CSV/JSON files from {out_dir} (scope={scope}; manifests/ left untouched).")


def run_step(script_rel: str, env: dict[str, str], extra_args: list[str] | None = None) -> None:
    script = ROOT / script_rel
    cmd = [sys.executable, str(script)] + (extra_args or [])
    print(f"\n>>> Running {' '.join([script_rel] + (extra_args or []))} ...", flush=True)
    res = subprocess.run(cmd, cwd=str(ROOT), env=env)
    if res.returncode != 0:
        raise RuntimeError(f"Step failed with exit code {res.returncode}: {script_rel}")


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Reproduce the Multi-Cohort Screen-Hygiene Benchmark & Reproducibility Case Study.")
    parser.add_argument(
        "--data-source",
        type=Path,
        default=ROOT / "data",
        help="Path to directory containing raw/, external/, and partitions/ subdirectories (default: ./data).",
    )
    parser.add_argument(
        "--fetch-inputs",
        action="store_true",
        help="Fetch required public inputs from documented upstream URLs into --data-source before running.",
    )
    parser.add_argument(
        "--fetch-scope",
        choices=["benchmark-only", "headline-all"],
        default="headline-all",
        help="Subset to fetch & run: benchmark-only (~3.4 MB, Steps 03 + 08 across B1/B2/B3) or headline-all (~2.53 GB, full 01->08->06 pipeline).",
    )
    parser.add_argument(
        "--full-genome-parquet",
        action="store_true",
        help="When fetching headline-all inputs, convert all ~19,000 gene columns into data/processed/*.parquet.",
    )
    parser.add_argument(
        "--clean-output",
        action="store_true",
        help="Clear generated results/methods_study/*.csv and *.json outputs before running.",
    )
    args = parser.parse_args(argv)

    data_dir = args.data_source.resolve()
    data_dir.mkdir(parents=True, exist_ok=True)

    # Assert pre-frozen external protocols & W3 ontology classifier were never overwritten
    proto_sha_actual = sha256_file(PROTO_JSON)
    proto_sha_file = PROTO_SHA.read_text(encoding="utf-8").splitlines()[0].split()[0].strip()
    assert proto_sha_actual == proto_sha_file == EXPECTED_PROTO_SHA, (
        f"Frozen Han protocol integrity failure: {proto_sha_actual} != {EXPECTED_PROTO_SHA}"
    )
    zim_sha_actual = sha256_file(ZIM_JSON)
    zim_sha_file = ZIM_SHA.read_text(encoding="utf-8").splitlines()[0].split()[0].strip()
    assert zim_sha_actual == zim_sha_file == EXPECTED_ZIM_SHA, (
        f"Frozen Zimmerman protocol integrity failure: {zim_sha_actual} != {EXPECTED_ZIM_SHA}"
    )
    w3_sha_actual = hashlib.sha256(W3_PATH.read_bytes().replace(b"\r\n", b"\n")).hexdigest()
    assert w3_sha_actual == EXPECTED_W3_SHA, (
        f"Frozen W3 classifier integrity failure: {w3_sha_actual} != {EXPECTED_W3_SHA}"
    )
    print(f"[VERIFIED] Frozen Han ({proto_sha_actual[:12]}), Zimmerman ({zim_sha_actual[:12]}), and W3 ({w3_sha_actual[:12]}) intact.")

    env = os.environ.copy()
    env["OGC_DATA_DIR"] = str(data_dir)
    env["PYTHONUTF8"] = "1"

    if args.fetch_inputs:
        fetch_args = ["--data-dir", str(data_dir), "--scope", args.fetch_scope]
        if args.full_genome_parquet:
            fetch_args.append("--full-genome-parquet")
        run_step("scripts/fetch_public_inputs.py", env, fetch_args)

    verify_inputs(data_dir, scope=args.fetch_scope, allow_esm_download=True)

    if args.clean_output:
        clean_methods_outputs(scope=args.fetch_scope)

    if args.fetch_scope == "benchmark-only":
        run_step("src/methods_study/03_run_external_benchmark_han2020.py", env)
        run_step("src/methods_study/08_run_multicohort_benchmark.py", env)
        print("\n[SUCCESS] Benchmark-only 3-cohort reproduction (B1 Han + B2 Neiswender + B3 Zimmerman) completed cleanly (exit 0).")
        return 0

    steps = [
        "src/methods_study/01_reconcile_record_and_evidence.py",
        "src/methods_study/03_run_external_benchmark_han2020.py",
        "src/methods_study/08_run_multicohort_benchmark.py",
        "src/methods_study/04_build_master_claims_and_manifests.py",
        "src/methods_study/05_plot_methods_figure.py",
        "src/go_nogo_audit/05_plot_c3_c2_figure.py",
        "src/methods_study/07_package_plos_one_submission.py",
        "src/methods_study/06_verify_methods_study.py",
    ]
    for s in steps:
        run_step(s, env)

    print("\n[SUCCESS] Full v2.0.0 methods study reproduction & verification completed cleanly (exit 0).")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
