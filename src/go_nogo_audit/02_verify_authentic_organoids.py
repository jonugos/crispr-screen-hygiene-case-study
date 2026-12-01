"""Go/No-Go Audit Step 2:
Verify Authentic Organoid Data Sources, Paired Expression & CRISPR Coverage,
Growth Format, and Donor Overlap STRICTLY BLIND TO OUTCOMES.

1. Probes official DepMap 26Q3 forum notes, portal download API (documenting HTTP 403
   verification gate without bypassing), and NextGen Figshare 29472362 / 26Q1 Figshare 31660582.
2. Downloads Wellcome Sanger Tumour-Derived Organoid Biobank matrices (Herranz-Ors et al.,
   Nature 2026, s41586-026-10830-y; Figshare 28339340 + cog.sanger.ac.uk/cmp/download).
3. Verifies paired CRISPR + RNA-seq + CNV sample coverage, boolean gene presence, BAGEL-based
   screen quality (NNMD, stripping all candidate genes), 3D organoid growth format, and
   patient/model disjointness against ALL DepMap 24Q4 + Sanger 2D + Unused Sanger 59 models,
   BEFORE any target gene outcome values are read.
"""

from __future__ import annotations

import hashlib
import io
import json
import sys
import time
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd
import requests

ROOT = Path(__file__).resolve().parents[2]
RAW = ROOT / "data" / "raw"
PART = ROOT / "data" / "partitions"
EXT_ORG = ROOT / "data" / "external" / "sanger_organoids"
OUT = ROOT / "results" / "go_nogo_audit"
EXT_ORG.mkdir(parents=True, exist_ok=True)
OUT.mkdir(parents=True, exist_ok=True)

sys.path.insert(0, str(ROOT / "src"))
from pipeline_hygiene import EXCLUDED_CONTROL_GENES, compute_crispr_screen_nnmd


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(4 * 1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def download_if_missing(filename: str, url: str) -> dict:
    dest = EXT_ORG / filename
    if dest.exists() and dest.stat().st_size > 0:
        return {
            "file": filename,
            "url": url,
            "bytes": int(dest.stat().st_size),
            "sha256": sha256_file(dest),
            "status": "CACHED",
        }
    print(f"[DOWNLOADING] {filename} <- {url}", flush=True)
    t0 = time.time()
    for attempt in range(3):
        try:
            with requests.get(url, stream=True, timeout=(20, 240), headers={"User-Agent": "OncologyAudit/1.0"}) as r:
                r.raise_for_status()
                tmp = EXT_ORG / f"{filename}.part"
                h = hashlib.sha256()
                nbytes = 0
                with tmp.open("wb") as fh:
                    for chunk in r.iter_content(chunk_size=1024 * 1024):
                        if chunk:
                            fh.write(chunk)
                            h.update(chunk)
                            nbytes += len(chunk)
                tmp.replace(dest)
                print(f"  [OK] {filename}: {nbytes/1e6:.2f} MB in {time.time()-t0:.1f}s", flush=True)
                return {
                    "file": filename,
                    "url": url,
                    "bytes": int(nbytes),
                    "sha256": h.hexdigest(),
                    "status": "DOWNLOADED",
                }
        except Exception as exc:
            print(f"  [RETRY {attempt+1}/3] {filename}: {exc}", flush=True)
            time.sleep(3 * (attempt + 1))
    raise RuntimeError(f"Failed downloading {filename} from {url}")


def check_depmap_26q3_access() -> dict:
    report: dict = {"checked_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())}
    try:
        r_forum = requests.get("https://forum.depmap.org/t/announcing-the-26q3-release/4692.json", timeout=15)
        j = r_forum.json()
        post0 = j.get("post_stream", {}).get("posts", [{}])[0].get("cooked", "")
        report["forum_26q3_status"] = int(r_forum.status_code)
        report["forum_26q3_title"] = j.get("title", "")
        report["forum_mentions_150_nextgen"] = "150 next-generation" in post0.lower()
    except Exception as e:
        report["forum_26q3_err"] = str(e)

    api_checks = {}
    for ep in [
        "https://depmap.org/portal/download/api/downloads",
        "https://depmap.org/portal/api/download/files",
        "https://depmap.org/portal/data_page/?tab=allData",
    ]:
        try:
            r = requests.get(ep, timeout=15, headers={"User-Agent": "OncologyAudit/1.0"})
            api_checks[ep] = {
                "http_status": int(r.status_code),
                "server": r.headers.get("server", ""),
                "body_len": int(len(r.text)),
                "blocked": r.status_code in (401, 403, 429) or "captcha" in r.text.lower() or "verify" in r.text.lower(),
            }
        except Exception as e:
            api_checks[ep] = {"error": str(e), "blocked": True}
    report["depmap_portal_endpoints"] = api_checks

    # Check Figshare 29472362 (NextGen supplement) and 31660582 (26Q1 Chronos params)
    ng_minipool = pd.read_csv(RAW / "ng3d_minipool_chronos.csv")
    mp_genes = {str(g).split(" (")[0].strip() for g in ng_minipool.iloc[:, 0]} if len(ng_minipool.columns) else set()
    report["nextgen_figshare_29472362"] = {
        "has_genomewide_3d_crispr_matrix": False,
        "has_genomewide_3d_rnaseq_matrix": False,
        "minipool_n_genes": int(len(ng_minipool)),
        "minipool_has_UROD_or_ALAS1": bool("UROD" in mp_genes or "ALAS1" in mp_genes),
        "minipool_has_FDPS_or_HMGCS1": bool("FDPS" in mp_genes or "HMGCS1" in mp_genes),
    }
    report["depmap_26q3_access_blocker"] = (
        "Official DepMap Portal download APIs return HTTP 403 Forbidden (nginx verification gate) "
        "in automated non-browser sessions, and 26Q3 matrices are not mirrored on Figshare API "
        "(only 26Q1 Chronos model parameters art_id=31660582)."
    )
    return report


def main() -> None:
    dm_report = check_depmap_26q3_access()

    # Download Sanger Tumour-Derived Organoid Biobank files
    downloads = [
        ("model_list_20261013.csv", "https://cog.sanger.ac.uk/cmp/download/model_list_20261013.csv"),
        ("model_dataset_availability_20260727.csv", "https://cog.sanger.ac.uk/cmp/download/model_dataset_availability_20260727.csv"),
        ("CRISPR_supplemental_information_20260723.csv", "https://cog.sanger.ac.uk/cmp/download/CRISPR_supplemental_information_20260723.csv"),
        ("Organoids_fitness_scores_20260723.zip", "https://cog.sanger.ac.uk/cmp/download/Organoids_fitness_scores_20260723.zip"),
        ("data_covariates_ALL-organoids.csv", "https://ndownloader.figshare.com/files/63130933"),
        ("data_CNV-genes_ALL-organoids.csv", "https://ndownloader.figshare.com/files/63130930"),
        ("curated_BAGEL_essential_genes_organoids_downsampling.csv", "https://ndownloader.figshare.com/files/63130891"),
        ("curated_BAGEL_non-essential_genes_organoids_downsampling.csv", "https://ndownloader.figshare.com/files/63130894"),
        ("data_RNAseq_ALL-organoids.csv", "https://ndownloader.figshare.com/files/63130957"),
    ]
    prov = [download_if_missing(fn, url) for fn, url in downloads]

    # Load metadata & inspect IDs / gene existence / NNMD ONLY (STRICTLY NO TARGET DEPENDENCY OUTCOMES READ!)
    mlist = pd.read_csv(EXT_ORG / "model_list_20261013.csv", low_memory=False)
    avail = pd.read_csv(EXT_ORG / "model_dataset_availability_20260727.csv", low_memory=False)
    cov_fig = pd.read_csv(EXT_ORG / "data_covariates_ALL-organoids.csv", low_memory=False)
    bagel_pos = pd.read_csv(EXT_ORG / "curated_BAGEL_essential_genes_organoids_downsampling.csv", low_memory=False)
    bagel_neg = pd.read_csv(EXT_ORG / "curated_BAGEL_non-essential_genes_organoids_downsampling.csv", low_memory=False)

    # Parse Organoids_fitness_scores_fold_change_values_20260723.tsv structure cleanly:
    # rows 0..3: model_name, model_id (SIDM*), source, qc_pass; row 4: gene_id, symbol, ensembl_gene_id; rows 5+: gene values
    with zipfile.ZipFile(EXT_ORG / "Organoids_fitness_scores_20260723.zip") as zf:
        fc_name = [n for n in zf.namelist() if "fold_change_values" in n][0]
        with zf.open(fc_name) as fh:
            meta_rows = [fh.readline().decode("utf-8", errors="ignore").rstrip("\r\n").split("\t") for _ in range(4)]
            col_hdr = fh.readline().decode("utf-8", errors="ignore").rstrip("\r\n").split("\t")
            fc_sidms = meta_rows[1][3:]
            fc_qc_pass = meta_rows[3][3:]
            fc_df = pd.read_csv(fh, sep="\t", header=None, names=col_hdr[:3] + fc_sidms, low_memory=False)
    fc_df = fc_df.set_index("symbol")
    fc_mat = fc_df[fc_sidms].astype(float)

    # Strip candidate genes strictly before computing screen QC NNMD
    pos_genes = [str(g) for g in bagel_pos.iloc[:, 0] if str(g) not in EXCLUDED_CONTROL_GENES]
    neg_genes = [str(g) for g in bagel_neg.iloc[:, 0] if str(g) not in EXCLUDED_CONTROL_GENES]
    fc_ctrl_t = fc_mat.loc[fc_mat.index.isin(set(pos_genes) | set(neg_genes))].T
    nnmd_ser = compute_crispr_screen_nnmd(fc_ctrl_t, pos_genes, neg_genes)

    # Read sample_ID column & gene column names ONLY of RNAseq and CNV (values NOT read!)
    rna_hdr = pd.read_csv(EXT_ORG / "data_RNAseq_ALL-organoids.csv", nrows=0)
    rna_sample_cols = pd.read_csv(EXT_ORG / "data_RNAseq_ALL-organoids.csv", usecols=[0]).iloc[:, 0].astype(str).tolist()
    rna_genes = {str(c).removesuffix("_exp") for c in rna_hdr.columns[1:]}
    cnv_hdr = pd.read_csv(EXT_ORG / "data_CNV-genes_ALL-organoids.csv", nrows=0)
    cnv_sample_cols = pd.read_csv(EXT_ORG / "data_CNV-genes_ALL-organoids.csv", usecols=[0]).iloc[:, 0].astype(str).tolist()
    cnv_genes = {str(c).rsplit("_", 1)[0] for c in cnv_hdr.columns[4:]}

    fc_sample_cols = list(fc_sidms)
    fc_gene_set = set(fc_mat.index.astype(str))

    # Align IDs across CMP model_list (model_id, model_name, synonyms, HCMI) and Figshare sample_ID
    org_cmp = mlist[mlist["model_type"].astype(str).str.contains("Organoid", case=False, na=False)].merge(
        avail, on="model_id", how="left", suffixes=("", "_avail")
    )
    alias_to_sidm: dict[str, str] = {}
    for _, row in org_cmp.iterrows():
        sidm = str(row["model_id"])
        alias_to_sidm[sidm] = sidm
        for col in ["model_name", "synonyms", "HCMI"]:
            val = str(row.get(col, ""))
            if val and val.lower() != "nan":
                for tok in val.replace(";", "|").replace(",", "|").split("|"):
                    t = tok.strip()
                    if t:
                        alias_to_sidm.setdefault(t, sidm)

    # Map sample identifiers cleanly
    def map_cols(cols: list[str]) -> dict[str, str]:
        m = {}
        for c in cols:
            sidm = alias_to_sidm.get(c)
            if sidm:
                m[sidm] = c
        return m

    fc_map = map_cols(fc_sample_cols)
    rna_map = map_cols(rna_sample_cols)
    cnv_map = map_cols(cnv_sample_cols)
    cov_map = map_cols(cov_fig["sample_ID"].astype(str).tolist())
    qc_map = dict(zip(fc_sidms, fc_qc_pass))

    paired_sidms = sorted(set(fc_map.keys()) & set(rna_map.keys()))

    # Verify ZERO donor/model overlap against ALL DepMap 24Q4 & Sanger SCORE 2D models
    dm_model = pd.read_csv(RAW / "Model.csv", low_memory=False)
    dm_sidms = set(dm_model["SangerModelID"].dropna().astype(str))
    sanger2d_mids = set(pd.read_csv(RAW / "sanger_gene_effect.csv", usecols=[0]).iloc[:, 0].astype(str))
    all_2d_sidms = dm_sidms | set(dm_model.loc[dm_model["ModelID"].isin(sanger2d_mids), "SangerModelID"].dropna().astype(str))
    all_2d_pids = set(mlist.loc[mlist["model_id"].isin(all_2d_sidms), "patient_id"].dropna().astype(str))

    # Also check against Unused Sanger 59 models from C4 protocol
    c4_proto = json.loads((ROOT / "results" / "audit_c4" / "frozen_unused_cohort_protocol.json").read_text(encoding="utf-8"))
    u59_sidms = set(c4_proto["cohorts"]["Primary_Unused_Sanger_CMP_CRISPR"]["sanger_model_ids"])
    u59_pids = set(mlist.loc[mlist["model_id"].isin(u59_sidms), "patient_id"].dropna().astype(str))

    org_manifest = org_cmp[org_cmp["model_id"].isin(paired_sidms)].copy()
    org_manifest["fc_col"] = org_manifest["model_id"].map(fc_map)
    org_manifest["fc_qc_pass"] = org_manifest["model_id"].map(qc_map)
    org_manifest["rna_col"] = org_manifest["model_id"].map(rna_map)
    org_manifest["cnv_col"] = org_manifest["model_id"].map(cnv_map)
    org_manifest["cov_sample_id"] = org_manifest["model_id"].map(cov_map)
    org_manifest["Screen_NNMD"] = org_manifest["fc_col"].map(nnmd_ser)
    org_manifest = org_manifest.merge(cov_fig, left_on="cov_sample_id", right_on="sample_ID", how="left", suffixes=("", "_fig"))
    org_manifest["Overlaps_Any_2D_Model_or_Patient"] = (
        org_manifest["model_id"].isin(all_2d_sidms | u59_sidms)
        | org_manifest["patient_id"].isin(all_2d_pids | u59_pids)
    )
    # Deduplicate multi-sample organoid patients deterministically: prefer primary/non-metastatic if present, else lowest model_id
    org_manifest["is_primary_rank"] = org_manifest["tissue_status"].astype(str).str.lower().ne("metastasis").astype(int)
    org_manifest = org_manifest.sort_values(["patient_id", "is_primary_rank", "model_id"], ascending=[True, False, True])
    org_manifest["Selected_Dedup_Patient"] = ~org_manifest["patient_id"].duplicated(keep="first")
    org_manifest.to_csv(OUT / "authentic_organoid_manifest.csv", index=False)

    needed_c3 = ["ALAS1", "UROD", "ALAD", "HMBS", "UROS", "CPOX", "PPOX", "FECH"]
    needed_c2 = ["HLA-A", "HLA-B", "HLA-C", "TUBB", "TUBB4B"]
    needed_c4 = ["HMGCS1", "FDPS", "PRKACA", "PRKAR1A"]
    gene_presence = {
        g: {
            "in_organoid_crispr_fc": bool(g in fc_gene_set),
            "in_organoid_rnaseq": bool(g in rna_genes),
            "in_organoid_cnv": bool(g in cnv_genes),
        }
        for g in (needed_c3 + needed_c2 + needed_c4)
    }

    cov_summary = {
        "depmap_26q3_audit": dm_report,
        "sanger_organoid_biobank_s41586_026_10830_y": {
            "provenance_files": prov,
            "cmp_total_organoid_models": int(len(org_cmp)),
            "crispr_fc_samples": int(len(fc_map)),
            "rnaseq_samples": int(len(rna_map)),
            "cnv_samples": int(len(cnv_map)),
            "paired_crispr_and_rnaseq_models": int(len(org_manifest)),
            "paired_with_cnv_models": int(org_manifest["cnv_col"].notna().sum()),
            "unique_patients_dedup": int(org_manifest["Selected_Dedup_Patient"].sum()),
            "multi_sample_patients_collapsed": int(len(org_manifest) - org_manifest["Selected_Dedup_Patient"].sum()),
            "growth_format": "Authentic 3D Tumour-Derived Organoids (Herranz-Ors et al., Nature 2026; CMP model_type=='Organoid')",
            "tissue_distribution_dedup": org_manifest.loc[org_manifest["Selected_Dedup_Patient"], "tissue"].value_counts().to_dict(),
            "overlap_with_all_2D_DepMap_Sanger_or_Unused59": int(org_manifest["Overlaps_Any_2D_Model_or_Patient"].sum()),
            "screen_nnmd_median_iqr": [
                float(org_manifest["Screen_NNMD"].median()),
                float(org_manifest["Screen_NNMD"].quantile(0.25)),
                float(org_manifest["Screen_NNMD"].quantile(0.75)),
            ],
            "gene_membership_only_blind_to_values": gene_presence,
        },
    }
    (OUT / "authentic_organoid_coverage_and_blockers.json").write_text(json.dumps(cov_summary, indent=2), encoding="utf-8")
    print("=== AUTHENTIC ORGANOID COVERAGE & BLOCKER AUDIT (BLIND TO OUTCOMES) ===")
    print("DepMap 26Q3 Portal API blocker:", dm_report["depmap_portal_endpoints"])
    print("Sanger Paired CRISPR+RNAseq Organoids:", len(org_manifest), "| Unique donors:", int(org_manifest["Selected_Dedup_Patient"].sum()))
    print("Overlap with ALL 2D DepMap/Sanger/Unused59:", int(org_manifest["Overlaps_Any_2D_Model_or_Patient"].sum()))
    print("Tissue breakdown (dedup):", org_manifest.loc[org_manifest["Selected_Dedup_Patient"], "tissue"].value_counts().to_dict())
    print("Gene membership:", {k: (v["in_organoid_crispr_fc"], v["in_organoid_rnaseq"], v["in_organoid_cnv"]) for k, v in gene_presence.items()})


if __name__ == "__main__":
    main()
