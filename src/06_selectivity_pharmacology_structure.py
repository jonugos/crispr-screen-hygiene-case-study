"""Step 6 (Phase F & H): Healthy-Tissue Selectivity, Subcellular Compartmentalization,
Open Targets Druggability, ChEMBL Pharmacology, UniProt, & RCSB PDB 3D Structure Retrieval.

Uses official skill CLI scripts with POLITE_HTTP_LOCK_DIR isolated to .locks/.
"""

from __future__ import annotations

import gzip
import json
import os
import shutil
import subprocess
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
ARTIFACT_DIR = Path(os.environ.get("OGC_ARTIFACT_DIR", str(ROOT / "figures")))
STRUCT_DIR = ARTIFACT_DIR / "structures"
OUT_DIR = ROOT / "results" / "selectivity_pharmacology"
OUT_DIR.mkdir(parents=True, exist_ok=True)
STRUCT_DIR.mkdir(parents=True, exist_ok=True)

PY = str(ROOT / ".venv" / "Scripts" / "python.exe")
ENV = os.environ.copy()
ENV["POLITE_HTTP_LOCK_DIR"] = str(ROOT / ".locks")

SKILLS = Path(os.environ.get("OGC_SKILLS_DIR", str(ROOT / "plugins")))
GTEX_CLI = str(SKILLS / "genomics" / "skills" / "gtex_database" / "scripts" / "gtex_cli.py")
HPA_CLI = str(SKILLS / "structural-biology" / "skills" / "human_protein_atlas_database" / "scripts" / "hpa_cli.py")
OT_CLI = str(SKILLS / "genomics" / "skills" / "opentargets_database" / "scripts" / "query_opentargets.py")
CHEMBL_CLI = str(SKILLS / "chemistry" / "skills" / "chembl_database" / "scripts" / "chembl_api.py")
REACTOME_CLI = str(SKILLS / "structural-biology" / "skills" / "reactome_database" / "scripts" / "reactome_analysis.py")
UNIPROT_CLI = str(SKILLS / "structural-biology" / "skills" / "uniprot_database" / "scripts" / "uniprot_tools.py")
PDB_SEARCH = str(SKILLS / "structural-biology" / "skills" / "pdb_database" / "scripts" / "search_pdb.py")
PDB_META = str(SKILLS / "structural-biology" / "skills" / "pdb_database" / "scripts" / "fetch_pdb_metadata.py")
PDB_DL = str(SKILLS / "structural-biology" / "skills" / "pdb_database" / "scripts" / "download_coordinate_files.py")


def run_tool(cmd: list[str], label: str) -> bool:
    print(f"[SKILL] {label}")
    res = subprocess.run([PY, *cmd], env=ENV, capture_output=True, text=True, timeout=90)
    if res.returncode != 0:
        print(f"  [WARN] {label} failed: {res.stderr.strip()[:250]}")
        return False
    return True


def main() -> None:
    genes = ["PRKAR1A", "PRKACA", "GNAI2", "ACSL4", "TUBB", "TUBB4B"]

    # 1. GTEx Normal Tissue RNA Expression (54 tissues)
    gtex_rows = []
    for g in genes:
        id_out = OUT_DIR / f"gtex_id_{g}.json"
        if run_tool([GTEX_CLI, "resolve-gencode-id", g, "--output", str(id_out)], f"GTEx resolve {g}"):
            d = json.loads(id_out.read_text(encoding="utf-8"))
            # handle list or dict schema
            gid = None
            if isinstance(d, dict):
                gid = d.get("gencodeId") or (d.get("data", [{}])[0].get("gencodeId") if d.get("data") else None)
            elif isinstance(d, list) and len(d) > 0:
                gid = d[0].get("gencodeId")
            if gid:
                expr_out = OUT_DIR / f"gtex_expr_{g}.json"
                if run_tool([GTEX_CLI, "get-median-expression", gid, "--output", str(expr_out)], f"GTEx median TPM {g}"):
                    ed = json.loads(expr_out.read_text(encoding="utf-8"))
                    items = ed.get("data", ed) if isinstance(ed, dict) else ed
                    if isinstance(items, list):
                        for it in items:
                            gtex_rows.append({"Gene": g, "GencodeID": gid, "Tissue": it.get("tissueSiteDetailId"), "Median_TPM": it.get("median")})
    gtex_df = pd.DataFrame(gtex_rows)
    if not gtex_df.empty:
        gtex_df.to_csv(OUT_DIR / "gtex_54tissues_expression.csv", index=False)
        piv_gtex = gtex_df.pivot_table(index="Tissue", columns="Gene", values="Median_TPM", aggfunc="first")
        piv_gtex.to_csv(OUT_DIR / "gtex_54tissues_pivot.csv")
        print(f"[GTEx] Saved {len(piv_gtex)} normal tissues x {piv_gtex.shape[1]} genes.")

    # 2. Human Protein Atlas (HPA) IHC & Subcellular Localization
    hpa_summary = {}
    for g in genes:
        id_out = OUT_DIR / f"hpa_id_{g}.json"
        if run_tool([HPA_CLI, "resolve-ensembl-id", g, "--output", str(id_out)], f"HPA resolve {g}"):
            d = json.loads(id_out.read_text(encoding="utf-8"))
            ens_id = d.get("ensembl_id") or d.get("Ensembl") or (d[0].get("Ensembl") if isinstance(d, list) and d else None)
            if ens_id:
                loc_out = OUT_DIR / f"hpa_loc_{g}.json"
                tis_out = OUT_DIR / f"hpa_tis_{g}.json"
                run_tool([HPA_CLI, "get-subcellular-location", ens_id, "--output", str(loc_out)], f"HPA loc {g}")
                run_tool([HPA_CLI, "get-tissue-expression", ens_id, "--output", str(tis_out)], f"HPA tissue {g}")
                loc_d = json.loads(loc_out.read_text(encoding="utf-8")) if loc_out.exists() else {}
                tis_d = json.loads(tis_out.read_text(encoding="utf-8")) if tis_out.exists() else {}
                hpa_summary[g] = {"ensembl_id": ens_id, "subcellular": loc_d, "tissue_summary_keys": list(tis_d.keys()) if isinstance(tis_d, dict) else len(tis_d)}

                # 3. Open Targets Druggability & Safety
                ot_out = OUT_DIR / f"ot_drug_{g}.json"
                run_tool([OT_CLI, "--output", str(ot_out), "get-target-druggability", ens_id], f"OpenTargets druggability {g}")

    (OUT_DIR / "hpa_summary.json").write_text(json.dumps(hpa_summary, indent=2), encoding="utf-8")

    # 4. Reactome Pathway Enrichment of Core Discovered Modules
    run_tool([REACTOME_CLI, "analyze-projection", "--data", "PRKAR1A,PRKACA,GNAI2,ACSL4,TUBB,TUBB4B", "--fdr", "0.05", "--output", str(OUT_DIR / "reactome_enrichment.json")], "Reactome analyze-projection")

    # 5. ChEMBL Pharmacology & Compounds for PRKACA / PRKAR1A / ADCY / PDE4
    for tgt_q in ["PRKACA", "PRKAR1A", "TUBB4B", "ADCY5", "PDE4D"]:
        run_tool([CHEMBL_CLI, "target", "--search", tgt_q, "--limit", "5", "--output", str(OUT_DIR / f"chembl_target_{tgt_q}.json")], f"ChEMBL target {tgt_q}")
    # Check specific compounds (Colforsin/Forskolin, Roflumilast, Eribulin, Paclitaxel)
    for drug_q in ["colforsin", "forskolin", "roflumilast", "H-89"]:
        run_tool([CHEMBL_CLI, "molecule", "--search", drug_q, "--limit", "5", "--output", str(OUT_DIR / f"chembl_mol_{drug_q}.json")], f"ChEMBL molecule {drug_q}")

    # 6. UniProt & RCSB PDB 3D Structure Download for PRKAR1A (and TUBB4B)
    for g in ["PRKAR1A", "TUBB4B"]:
        up_res = subprocess.run([PY, UNIPROT_CLI, "search", f"gene:{g} AND organism_id:9606 AND reviewed:true", "--limit", "3", "--format", "json"], env=ENV, capture_output=True, text=True, timeout=45)
        if up_res.returncode == 0:
            (OUT_DIR / f"uniprot_{g}.json").write_text(up_res.stdout, encoding="utf-8")

    # Query RCSB PDB for high-resolution human PRKAR1A structure bound to cAMP or PRKACA
    pdb_query = json.dumps({
        "type": "group",
        "logical_operator": "and",
        "nodes": [
            {"type": "terminal", "service": "text", "parameters": {"attribute": "rcsb_polymer_entity_container_identifiers.reference_sequence_identifiers.database_accession", "operator": "exact_match", "value": "P10644"}},
            {"type": "terminal", "service": "text", "parameters": {"attribute": "rcsb_entry_info.resolution_combined", "operator": "less_or_equal", "value": 2.5}},
        ],
    })
    pdb_out = OUT_DIR / "pdb_search_PRKAR1A.json"
    if run_tool([PDB_SEARCH, "--query", pdb_query, "--return_type", "entry", "--sort_by", "rcsb_entry_info.resolution_combined", "--sort_direction", "asc", "--rows", "10", "--output", str(pdb_out)], "RCSB PDB search P10644 (PRKAR1A)"):
        pd_data = json.loads(pdb_out.read_text(encoding="utf-8"))
        # Extract entry IDs
        ids = []
        if isinstance(pd_data, dict) and "result_set" in pd_data:
            ids = [x["identifier"] for x in pd_data["result_set"][:5]]
        elif isinstance(pd_data, list):
            ids = [x.get("identifier", x) if isinstance(x, dict) else str(x) for x in pd_data[:5]]
        print(f"[PDB] Top PRKAR1A structures: {ids}")
        if ids:
            # Fetch metadata to pick holoenzyme or cAMP-bound crystal structure
            gql = f'{{ entries(entry_ids: {json.dumps(ids)}) {{ rcsb_id struct {{ title }} rcsb_entry_info {{ resolution_combined nonpolymer_entity_count polymer_entity_count }} }} }}'
            meta_out = OUT_DIR / "pdb_meta_PRKAR1A.json"
            run_tool([PDB_META, "--query", gql, "--output", str(meta_out)], "RCSB PDB metadata PRKAR1A")
            # Download top 2 mmCIF files into artifact structures/
            dl_ids = ",".join(ids[:2])
            run_tool([PDB_DL, "--ids", dl_ids, "--format", "mmcif", "--output_dir", str(STRUCT_DIR)], f"Download mmCIF {dl_ids}")
            # Decompress any .cif.gz files for Mol* viewer
            for gz in STRUCT_DIR.rglob("*.cif.gz"):
                out_cif = gz.with_suffix("")
                with gzip.open(gz, "rb") as fin, out_cif.open("wb") as fout:
                    shutil.copyfileobj(fin, fout)
                print(f"[DECOMPRESSED] {out_cif}")


if __name__ == "__main__":
    main()
