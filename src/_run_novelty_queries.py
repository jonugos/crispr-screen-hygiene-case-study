"""Run Phase A & Phase C ClinicalTrials.gov and Europe PMC queries cleanly via official skill CLIs."""

from __future__ import annotations

import json
import os
import subprocess
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
NOV = ROOT / "results" / "novelty"
NOV.mkdir(parents=True, exist_ok=True)
PY = str(ROOT / ".venv" / "Scripts" / "python.exe")
SKILLS = Path(os.environ.get("OGC_SKILLS_DIR", str(ROOT / "plugins")))
CT_SCRIPT = str(SKILLS / "scientific-literature" / "skills" / "clinical_trials_database" / "scripts" / "clinical_trials_api.py")
EPMC_SCRIPT = str(SKILLS / "scientific-literature" / "skills" / "literature_search_europepmc" / "scripts" / "europepmc_api.py")

ENV = os.environ.copy()
ENV["POLITE_HTTP_LOCK_DIR"] = str(ROOT / ".locks")


def run_cli(args: list[str], label: str) -> None:
    print(f"[RUN] {label}")
    res = subprocess.run([PY, *args], env=ENV, capture_output=True, text=True, timeout=60)
    if res.returncode != 0:
        print(f"  [ERR] {label}: {res.stderr.strip()}")
    else:
        print(f"  [OK] {res.stdout.strip().splitlines()[-1] if res.stdout.strip() else 'done'}")


def main() -> None:
    ct_queries = [
        ("ct_telaglenastat.json", ["--intervention", "telaglenastat", "--phase", "PHASE2", "--fields", "NCTId,BriefTitle,OverallStatus,Phase,Condition", "--limit", "8"]),
        ("ct_epacadostat.json", ["--intervention", "epacadostat", "--phase", "PHASE3", "--fields", "NCTId,BriefTitle,OverallStatus,Phase,Condition", "--limit", "8"]),
        ("ct_pevonedistat.json", ["--intervention", "pevonedistat", "--phase", "PHASE3", "--fields", "NCTId,BriefTitle,OverallStatus,Phase,Condition", "--limit", "8"]),
        ("ct_iacs010759.json", ["--intervention", "IACS-010759", "--fields", "NCTId,BriefTitle,OverallStatus,Phase,Condition", "--limit", "8"]),
    ]
    for out_name, flags in ct_queries:
        run_cli([CT_SCRIPT, "search", *flags, "--output", str(NOV / out_name)], out_name)

    epmc_queries = [
        ("epmc_L1_6p21.json", '("6p21" OR "HLA LOH" OR "HLA loss of heterozygosity") AND ("SKIV2L" OR "LSM2" OR "VARS1" OR "VARS" OR "collateral lethality" OR "synthetic lethality")'),
        ("epmc_L2_sulfation.json", '("PAPSS1" OR "PAPSS2") AND ("BPNT1" OR "SLC35B2") AND ("cancer" OR "synthetic lethality" OR "DepMap")'),
        ("epmc_L2_dolichol.json", '("MPDU1" OR "RFT1") AND ("DPAGT1" OR "DPM1" OR "dolichol") AND ("cancer" OR "DepMap" OR "synthetic lethality")'),
        ("epmc_L2_castor.json", '("HIBCH" OR "ECHS1" OR "MMUT") AND ("BCAT1" OR "BCKDHA" OR "CoA sequestration") AND ("cancer" OR "synthetic lethality")'),
        ("epmc_L3_entropy.json", '("SETD2" OR "ARID1A") AND ("MTREX" OR "ZFC3H1" OR "NXT1" OR "SMG1") AND ("synthetic lethality" OR "intron retention")'),
        ("epmc_L4_mesenchymal.json", '("mesenchymal" OR "EMT") AND ("UGCG" OR "SLC35B2" OR "EXT1" OR "B4GALT1") AND ("DepMap" OR "organoid" OR "synthetic lethality")'),
        ("epmc_L5_wgd.json", '("whole genome doubling" OR "aneuploidy") AND ("NAE1" OR "SAE1" OR "UBA2" OR "pevonedistat" OR "subasumstat") AND ("DepMap" OR "synthetic lethality")'),
        ("epmc_pos_controls.json", '("UGDH" AND "UXS1") OR ("SLC34A2" AND "XPR1") OR ("CDS1" AND "CDS2")'),
    ]
    for out_name, q in epmc_queries:
        run_cli([EPMC_SCRIPT, "search", q, "--max_results", "15", "--output", str(NOV / out_name)], out_name)

    # Summarize hit counts & URLs
    summary = {}
    for p in sorted(NOV.glob("*.json")):
        try:
            d = json.loads(p.read_text(encoding="utf-8"))
            if "studies" in d:
                summary[p.name] = {
                    "count": len(d["studies"]),
                    "items": [
                        {
                            "nct": s.get("protocolSection", {}).get("identificationModule", {}).get("nctId"),
                            "status": s.get("protocolSection", {}).get("statusModule", {}).get("overallStatus"),
                            "title": s.get("protocolSection", {}).get("identificationModule", {}).get("briefTitle"),
                        }
                        for s in d["studies"][:5]
                    ],
                }
            elif "results" in d:
                summary[p.name] = {
                    "hitCount": d.get("hitCount", len(d["results"])),
                    "items": [
                        {
                            "pmid": r.get("pmid"),
                            "pmcid": r.get("pmcid"),
                            "doi": r.get("doi"),
                            "pubYear": r.get("pubYear"),
                            "title": r.get("title"),
                            "url": f"https://europepmc.org/article/MED/{r.get('pmid')}" if r.get("pmid") else (f"https://doi.org/{r.get('doi')}" if r.get("doi") else None),
                        }
                        for r in d["results"][:6]
                    ],
                }
        except Exception as exc:
            summary[p.name] = {"error": str(exc)}
    (NOV / "phase_ac_novelty_summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print("\nSaved phase_ac_novelty_summary.json")


if __name__ == "__main__":
    main()
