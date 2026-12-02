"""Public Input Fetcher & Parquet Preprocessor for Outside Reviewer Reproduction.

Downloads all publicly hosted raw inputs required for either:
  - benchmark-only (12 files, ~3.4 MB): Han et al. PMC7368463 MOESM4/5/7 + Neiswender et al. ng3d minipool + Zimmerman et al. PMC11885535 MOESM3/4/5 + DepMap/NextGen metadata
  - headline-all   (21 public files + git-tracked cohort_lock_manifest.json, ~2.53 GB): adds DepMap 24Q4 & Sanger SCORE/3D Organoid matrices + live Sanger CMP JSON:API RNA-seq

Also converts the downloaded CSVs into data/processed/*.parquet so reproduce_methods_study.py
recomputes HC-01, HC-11, and HC-17 through HC-21 directly from raw public downloads with zero
dependency on the original local cache.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import os
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
import requests

ROOT = Path(__file__).resolve().parents[1]
MANIFEST_PATH = ROOT / "manifests" / "data_manifest_sha256.json"
FROZEN_C3_PATH = ROOT / "results" / "go_nogo_audit" / "frozen_c3_protocol.json"

TARGET_CRISPR_GENES = {"PRKAR1A", "TUBB4B", "UROD", "FDPS", "HMGCS1", "SQLE", "ALAS1"}
TARGET_EXPR_GENES = {
    "PRKACA", "GNAI2", "ACSL4", "PRKAR1A", "TUBB", "TUBB4B",
    "ALAS1", "ALAD", "HMBS", "UROS", "UROD", "CPOX", "PPOX", "FECH",
    "HMGCS1", "FDPS", "SQLE", "HMGCR", "MVK", "PMVK", "MVD", "IDI1",
}
TARGET_CN_GENES = {
    "HLA-A", "HLA-B", "HLA-C", "LSM2", "VARS1", "TUBB", "CSNK2B", "BAG6", "ABCF1",
    "TUBB4B", "PRKAR1A", "PRKACA", "UROD", "ALAS1", "FDPS", "HMGCS1",
}

DIRECT_URLS: dict[str, str] = {
    "raw/Model.csv": "https://ndownloader.figshare.com/files/51065297",
    "raw/ng3d_model_metadata.csv": "https://ndownloader.figshare.com/files/64494438",
    "raw/CRISPRScreenMap.csv": "https://ndownloader.figshare.com/files/51065159",
    "raw/AchillesScreenQCReport.csv": "https://ndownloader.figshare.com/files/51063569",
    "raw/ng3d_minipool_chronos.csv": "https://ndownloader.figshare.com/files/64494480",
    "raw/ng3d_minipool_serum_tests.csv": "https://ndownloader.figshare.com/files/64494498",
    "raw/CRISPRInferredModelGrowthRate.csv": "https://ndownloader.figshare.com/files/51065027",
    "raw/CRISPRInferredModelEfficacy.csv": "https://ndownloader.figshare.com/files/51064994",
    "raw/CRISPRGeneEffect.csv": "https://ndownloader.figshare.com/files/51064667",
    "raw/sanger_gene_effect.csv": "https://ndownloader.figshare.com/files/28340607",
    "raw/OmicsExpressionProteinCodingGenesTPMLogp1.csv": "https://ndownloader.figshare.com/files/51065489",
    "raw/OmicsCNGene.csv": "https://ndownloader.figshare.com/files/51065324",
    "external/han_2020_pmc7368463/41586_2020_2099_MOESM4_ESM.xlsx": "https://static-content.springer.com/esm/art%3A10.1038%2Fs41586-020-2099-x/MediaObjects/41586_2020_2099_MOESM4_ESM.xlsx",
    "external/han_2020_pmc7368463/41586_2020_2099_MOESM5_ESM.xlsx": "https://static-content.springer.com/esm/art%3A10.1038%2Fs41586-020-2099-x/MediaObjects/41586_2020_2099_MOESM5_ESM.xlsx",
    "external/han_2020_pmc7368463/41586_2020_2099_MOESM7_ESM.xlsx": "https://static-content.springer.com/esm/art%3A10.1038%2Fs41586-020-2099-x/MediaObjects/41586_2020_2099_MOESM7_ESM.xlsx",
    "external/zimmerman_2025_pmc11885535/41467_2025_57521_MOESM3_ESM.xlsx": "https://static-content.springer.com/esm/art%3A10.1038%2Fs41467-025-57521-2/MediaObjects/41467_2025_57521_MOESM3_ESM.xlsx",
    "external/zimmerman_2025_pmc11885535/41467_2025_57521_MOESM4_ESM.xlsx": "https://static-content.springer.com/esm/art%3A10.1038%2Fs41467-025-57521-2/MediaObjects/41467_2025_57521_MOESM4_ESM.xlsx",
    "external/zimmerman_2025_pmc11885535/41467_2025_57521_MOESM5_ESM.xlsx": "https://static-content.springer.com/esm/art%3A10.1038%2Fs41467-025-57521-2/MediaObjects/41467_2025_57521_MOESM5_ESM.xlsx",
    "external/sanger_organoids/data_CNV-genes_ALL-organoids.csv": "https://ndownloader.figshare.com/files/63130930",
    "external/sanger_organoids/data_RNAseq_ALL-organoids.csv": "https://ndownloader.figshare.com/files/63130957",
    "external/sanger_organoids/Organoids_fitness_scores_20260723.zip": "https://cog.sanger.ac.uk/cmp/download/Organoids_fitness_scores_20260723.zip",
}

BENCHMARK_RELS = [
    "raw/Model.csv",
    "raw/ng3d_model_metadata.csv",
    "raw/CRISPRScreenMap.csv",
    "raw/AchillesScreenQCReport.csv",
    "raw/ng3d_minipool_chronos.csv",
    "raw/ng3d_minipool_serum_tests.csv",
    "external/han_2020_pmc7368463/41586_2020_2099_MOESM4_ESM.xlsx",
    "external/han_2020_pmc7368463/41586_2020_2099_MOESM5_ESM.xlsx",
    "external/han_2020_pmc7368463/41586_2020_2099_MOESM7_ESM.xlsx",
    "external/zimmerman_2025_pmc11885535/41467_2025_57521_MOESM3_ESM.xlsx",
    "external/zimmerman_2025_pmc11885535/41467_2025_57521_MOESM4_ESM.xlsx",
    "external/zimmerman_2025_pmc11885535/41467_2025_57521_MOESM5_ESM.xlsx",
]

HEADLINE_EXTRA_RELS = [
    "raw/CRISPRInferredModelGrowthRate.csv",
    "raw/CRISPRInferredModelEfficacy.csv",
    "raw/sanger_gene_effect.csv",
    "raw/CRISPRGeneEffect.csv",
    "raw/OmicsExpressionProteinCodingGenesTPMLogp1.csv",
    "raw/OmicsCNGene.csv",
    "external/sanger_organoids/data_CNV-genes_ALL-organoids.csv",
    "external/sanger_organoids/data_RNAseq_ALL-organoids.csv",
    "external/sanger_organoids/Organoids_fitness_scores_20260723.zip",
]


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(8 * 1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def download_static(rel: str, dest: Path, expected_bytes: int | None, expected_sha: str | None) -> None:
    dest.parent.mkdir(parents=True, exist_ok=True)
    if dest.exists() and (expected_bytes is None or dest.stat().st_size == expected_bytes):
        if expected_sha and sha256_file(dest) == expected_sha:
            print(f"[SKIP-VERIFIED] {rel} ({dest.stat().st_size / 1e6:.2f} MB)")
            return
    url = DIRECT_URLS[rel]
    print(f"[FETCH] {rel} <- {url}", flush=True)
    t0 = time.time()
    for attempt in range(4):
        try:
            with requests.get(url, stream=True, timeout=(20, 300), headers={"User-Agent": "OncologyRepro/1.1"}) as r:
                r.raise_for_status()
                tmp = dest.with_suffix(dest.suffix + ".part")
                h = hashlib.sha256()
                nbytes = 0
                with tmp.open("wb") as fh:
                    for chunk in r.iter_content(chunk_size=1024 * 1024):
                        if chunk:
                            fh.write(chunk)
                            h.update(chunk)
                            nbytes += len(chunk)
                if expected_bytes is not None and nbytes != expected_bytes:
                    raise RuntimeError(f"Size mismatch for {rel}: {nbytes} != {expected_bytes}")
                digest = h.hexdigest()
                if expected_sha and digest != expected_sha:
                    raise RuntimeError(f"SHA-256 mismatch for {rel}: {digest} != {expected_sha}")
                tmp.replace(dest)
                print(f"  [OK] {rel}: {nbytes / 1e6:.2f} MB in {time.time() - t0:.1f}s (SHA verified)", flush=True)
                return
        except Exception as exc:
            print(f"  [RETRY {attempt + 1}/4] {rel}: {exc}", flush=True)
            time.sleep(3 * (attempt + 1))
    raise RuntimeError(f"Failed downloading {rel}")


def fetch_cmp_unused59_heme_rnaseq(dest: Path) -> None:
    dest.parent.mkdir(parents=True, exist_ok=True)
    if dest.exists() and dest.stat().st_size > 10_000:
        df_chk = pd.read_csv(dest)
        if {"model_id", "gene_symbol", "rsem_tpm", "tpm_htseq"}.issubset(df_chk.columns) and df_chk["model_id"].nunique() >= 58:
            print(f"[SKIP-EXISTS] external/cmp_unused59_heme_rnaseq.csv ({len(df_chk)} rows, {df_chk['model_id'].nunique()} models)")
            return
    proto = json.loads(FROZEN_C3_PATH.read_text(encoding="utf-8"))
    sanger_mids = proto["unused_donor_disjoint_cohorts"]["U1_Unused_Sanger_CMP_CRISPR"]["sanger_model_ids"]
    genes = ["ALAS1", "UROD"] + proto["heme6_genes_excluding_ALAS1_UROD"]
    print(f"[FETCH CMP JSON:API] {len(genes)} heme genes across {len(sanger_mids)} U1 Sanger models...", flush=True)
    r_g = requests.get(
        f"https://api.cellmodelpassports.sanger.ac.uk/genes?filter[symbol]={','.join(sorted(genes))}&page[size]=100",
        timeout=30,
    )
    r_g.raise_for_status()
    gene_map = {}
    for item in r_g.json().get("data", []):
        sym = item["attributes"]["symbol"]
        if sym in genes and sym not in gene_map:
            gene_map[sym] = item["id"]
    assert len(gene_map) == len(genes), f"Incomplete CMP gene map: {set(genes) - set(gene_map)}"
    inv = {v: k for k, v in gene_map.items()}
    sid_param = ",".join(sanger_mids)
    rows = []
    for sym, gid in sorted(gene_map.items()):
        url = f"https://api.cellmodelpassports.sanger.ac.uk/datasets/rnaseq?filter[gene_id]={gid}&filter[model_id]={sid_param}&page[size]=500"
        while url:
            r = requests.get(url, timeout=30)
            r.raise_for_status()
            res = r.json()
            for item in res.get("data", []):
                a = item["attributes"]
                rows.append({
                    "model_id": a.get("model_id"),
                    "gene_symbol": inv.get(a.get("gene_id"), sym),
                    "rsem_tpm": a.get("tpm"),
                    "tpm_htseq": a.get("tpm_htseq"),
                    "data_source": a.get("data_source"),
                })
            nxt = res.get("links", {}).get("next")
            url = nxt if nxt and len(res.get("data", [])) > 0 else None
    df = pd.DataFrame(rows)
    df.to_csv(dest, index=False)
    print(f"  [OK] external/cmp_unused59_heme_rnaseq.csv: {len(df)} rows across {df['model_id'].nunique()} models", flush=True)


def build_processed_parquets(data_dir: Path, full_genome: bool = False) -> None:
    raw = data_dir / "raw"
    proc = data_dir / "processed"
    part = data_dir / "partitions"
    proc.mkdir(parents=True, exist_ok=True)
    part.mkdir(parents=True, exist_ok=True)

    # Ensure cohort_lock_manifest.json is present under DATA_DIR/partitions
    local_lock = part / "cohort_lock_manifest.json"
    repo_lock = ROOT / "data" / "partitions" / "cohort_lock_manifest.json"
    if not local_lock.exists() and repo_lock.exists():
        local_lock.write_bytes(repo_lock.read_bytes())

    conversions = [
        ("CRISPRGeneEffect.csv", "depmap_crispr_effect.parquet", TARGET_CRISPR_GENES),
        ("sanger_gene_effect.csv", "sanger_crispr_effect.parquet", TARGET_CRISPR_GENES),
        ("OmicsExpressionProteinCodingGenesTPMLogp1.csv", "depmap_expr_tpm_logp1.parquet", TARGET_EXPR_GENES),
        ("OmicsCNGene.csv", "depmap_cn_gene.parquet", TARGET_CN_GENES),
    ]
    for csv_name, pq_name, gene_set in conversions:
        pq_path = proc / pq_name
        if pq_path.exists() and pq_path.stat().st_size > 1000 and not full_genome:
            print(f"[SKIP-PARQUET] {pq_name}")
            continue
        csv_path = raw / csv_name
        print(f"[PARQUET] Converting {csv_name} -> {pq_name} (full_genome={full_genome})...", flush=True)
        hdr = list(pd.read_csv(csv_path, nrows=0).columns)
        idx_col = hdr[0]
        if full_genome:
            use_cols = hdr
        else:
            keep = [c for c in hdr[1:] if str(c).split(" (")[0].strip() in gene_set]
            use_cols = [idx_col] + keep
        df = pd.read_csv(csv_path, usecols=use_cols, low_memory=False)
        df = df.set_index(idx_col)
        df.index = df.index.astype(str)
        for c in df.columns:
            df[c] = df[c].astype(np.float32)
        df.to_parquet(pq_path, engine="pyarrow", compression="snappy")
        print(f"  [OK] {pq_name}: shape={df.shape}", flush=True)

    cov_pq = proc / "model_covariates.parquet"
    if not (cov_pq.exists() and cov_pq.stat().st_size > 1000):
        model_df = pd.read_csv(raw / "Model.csv", low_memory=False)
        growth_df = pd.read_csv(raw / "CRISPRInferredModelGrowthRate.csv", low_memory=False)
        eff_df = pd.read_csv(raw / "CRISPRInferredModelEfficacy.csv", low_memory=False)
        growth_df["GrowthRate_Mean"] = growth_df[["Achilles-Avana-2D", "Achilles-Humagne-CD-2D", "Achilles-KY-2D"]].mean(axis=1)
        eff_cols = [c for c in eff_df.columns if c != "ModelID"]
        eff_df["Cas9Efficacy_Mean"] = eff_df[eff_cols].mean(axis=1)
        keep_meta = [
            c for c in [
                "ModelID", "PatientID", "CellLineName", "DepmapModelType", "OncotreeLineage",
                "OncotreePrimaryDisease", "OncotreeSubtype", "Age", "Sex", "PrimaryOrMetastasis",
                "GrowthPattern", "LegacyMolecularSubtype", "PatientSubtypeFeatures",
            ] if c in model_df.columns
        ]
        cov_df = model_df[keep_meta].merge(growth_df[["ModelID", "GrowthRate_Mean"]], on="ModelID", how="left")
        cov_df = cov_df.merge(eff_df[["ModelID", "Cas9Efficacy_Mean"]], on="ModelID", how="left")
        cov_df.to_parquet(cov_pq, index=False)
        print(f"  [OK] model_covariates.parquet: shape={cov_df.shape}", flush=True)


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description="Fetch public inputs for oncology-grand-challenge reproducibility package.")
    ap.add_argument("--data-dir", type=Path, default=Path(os.environ.get("OGC_DATA_DIR", str(ROOT / "data"))))
    ap.add_argument("--scope", choices=["benchmark-only", "headline-all"], default="headline-all")
    ap.add_argument("--full-genome-parquet", action="store_true")
    args = ap.parse_args(argv)

    data_dir = args.data_dir.resolve()
    man = json.loads(MANIFEST_PATH.read_text(encoding="utf-8"))
    man_map = {r["Relative_Path_In_Data"]: r for r in man["files"]}

    rels = list(BENCHMARK_RELS)
    if args.scope == "headline-all":
        rels.extend(HEADLINE_EXTRA_RELS)

    for rel in rels:
        meta = man_map[rel]
        download_static(rel, data_dir / rel, int(meta["Bytes"]), meta["SHA256"])

    # Always copy tracked cohort_lock_manifest.json if data_dir differs from repo data/
    dst_lock = data_dir / "partitions" / "cohort_lock_manifest.json"
    repo_lock = ROOT / "data" / "partitions" / "cohort_lock_manifest.json"
    if not dst_lock.exists() and repo_lock.exists():
        dst_lock.parent.mkdir(parents=True, exist_ok=True)
        dst_lock.write_bytes(repo_lock.read_bytes())

    if args.scope == "headline-all":
        fetch_cmp_unused59_heme_rnaseq(data_dir / "external" / "cmp_unused59_heme_rnaseq.csv")
        build_processed_parquets(data_dir, full_genome=args.full_genome_parquet)

    print(f"[SUCCESS] Public inputs ({args.scope}) ready and checksum-verified in {data_dir}.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
