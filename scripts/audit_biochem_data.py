"""Comprehensive Biochemical Data Integrity Audit for OpenFEC-Bench.

Runs offline RDKit/schema QA across all curated tables in:
  - data/external/
  - data/track2/
  - data/openbigg_kinetics/

Optionally (--live) runs targeted live cross-verification via the installed
`science` plugin wrappers (`pubchem_api.py` and `uniprot_tools.py`), and writes
the full structured report to `results/biochem_qa_report.json`.
"""

from __future__ import annotations

import argparse
import json
import os
import shutil
import subprocess
import sys
import tempfile
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from openfec.biochem_qa import (
    HAS_RDKIT,
    audit_concentration_table,
    audit_kinetics_table,
    audit_protein_table,
    audit_smiles_table,
    detect_bare_id_collisions,
    validate_smiles,
)

SCIENCE_PLUGINS_DIR = Path(
    os.environ.get(
        "SCIENCE_SKILLS_DIR",
        str(Path.home() / ".gemini" / "config" / "plugins" / "science" / "skills"),
    )
)
PUBCHEM_SCRIPT = SCIENCE_PLUGINS_DIR / "pubchem_database" / "scripts" / "pubchem_api.py"
UNIPROT_SCRIPT = SCIENCE_PLUGINS_DIR / "uniprot_database" / "scripts" / "uniprot_tools.py"

# Representative & flagged metabolites to verify against PubChem PUG-REST
PUBCHEM_AUDIT_TARGETS: list[tuple[str, str]] = [
    ("nad_c", "NAD+"),
    ("nadh_c", "NADH"),
    ("nadp_c", "NADP+"),
    ("nadph_c", "NADPH"),
    ("atp_c", "ATP"),
    ("adp_c", "ADP"),
    ("pyr_c", "pyruvic acid"),
    ("akg_c", "alpha-ketoglutaric acid"),
    ("cit_c", "citric acid"),
    ("icit_c", "isocitric acid"),
    ("g3p_c", "D-glyceraldehyde 3-phosphate"),
    ("pep_c", "phosphoenolpyruvate"),
    ("g6p_c", "D-glucose 6-phosphate"),
    ("fum_c", "fumaric acid"),
    ("accoa_c", "acetyl-CoA"),
]

# Key & flagged enzymes across E. coli, Yeast9, and Human RECON1 to verify against UniProtKB
UNIPROT_AUDIT_ACCESSIONS: list[str] = [
    # E. coli core / iML1515 key enzymes
    "P0A9Q7", "P0A796", "P0AD61", "P0AFG8", "P0A9C5",
    "P0A9B2", "P0A6T1", "P0AB71", "P00350", "P77580",
    # Selenoproteins (U = Sec) in openbigg_unique_proteins.csv
    "P07658", "P07203", "P18283", "P36969", "Q16881", "Q86VQ6", "Q9NNW7",
    # Yeast9 identical-sequence paralogs & core glycolysis
    "P0CH63", "P0CH64", "P0CX08", "P0CX09", "P00549", "P00359",
    # Human RECON1 core glycolysis
    "P04406", "P14618", "P06744",
]


def _find_uv() -> str | None:
    uv = shutil.which("uv")
    if uv:
        return uv
    candidate = Path.home() / ".local" / "bin" / ("uv.exe" if os.name == "nt" else "uv")
    return str(candidate) if candidate.exists() else None


def run_offline_audit() -> dict[str, Any]:
    """Run deterministic offline biochemical QA across all curated repo tables."""
    report: dict[str, Any] = {
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "has_rdkit": HAS_RDKIT,
        "tables": {},
    }

    # 1. Track 2 E. coli core inputs
    km2 = pd.read_csv(ROOT / "data/track2/ecoli_core_km_input.csv")
    kc2 = pd.read_csv(ROOT / "data/track2/ecoli_core_kcat_input.csv")
    report["tables"]["track2_ecoli_core_km"] = audit_smiles_table(km2, id_col="substrate_id")
    report["tables"]["track2_ecoli_core_kcat"] = audit_smiles_table(kc2, id_col="reaction_id")
    report["tables"]["track2_ecoli_core_proteins"] = audit_protein_table(
        kc2.drop_duplicates(subset=["uniprot_id"])
    )

    # Check mapping summary JSON (all 45 metabolites)
    ms_path = ROOT / "data/track2/ecoli_core_mapping_summary.json"
    ms_data = json.loads(ms_path.read_text(encoding="utf-8"))["metabolite_smiles_map"]
    ms_df = pd.DataFrame(
        [{"met_id": k, "SMILES": v["smiles"], "source": v["source"]} for k, v in ms_data.items()]
    )
    report["tables"]["track2_mapping_summary"] = audit_smiles_table(ms_df, id_col="met_id")

    # 2. OpenBiGG-Kinetics tables
    okm = pd.read_csv(ROOT / "data/openbigg_kinetics/openbigg_km_input.csv")
    okc = pd.read_csv(ROOT / "data/openbigg_kinetics/openbigg_kcat_input.csv")
    oprot = pd.read_csv(ROOT / "data/openbigg_kinetics/openbigg_unique_proteins.csv")
    ekm = pd.read_csv(ROOT / "data/openbigg_kinetics/eval_brenda_km_ood.csv")
    ekc = pd.read_csv(ROOT / "data/openbigg_kinetics/eval_brenda_kcat_ood.csv")

    okm_audit = audit_smiles_table(okm, id_col="substrate_bare", group_col="species_key")
    okm_audit["bare_id_collapse"] = detect_bare_id_collisions(okm)
    report["tables"]["openbigg_km_input"] = okm_audit
    report["tables"]["openbigg_kcat_input"] = audit_smiles_table(okc)
    report["tables"]["openbigg_unique_proteins"] = audit_protein_table(oprot)
    report["tables"]["eval_brenda_km_ood"] = audit_smiles_table(ekm)
    report["tables"]["eval_brenda_kcat_ood"] = audit_smiles_table(ekc)

    # 3. External curated tables
    mc = pd.read_csv(ROOT / "data/external/metabolite_conc_curated.csv")
    ich = pd.read_csv(ROOT / "data/external/ich360_curated_kinetics.csv")
    ge2 = pd.read_csv(ROOT / "data/external/gotenzymes2_bigg_kinetics.csv")
    prot = pd.read_csv(ROOT / "data/external/proteome_ecoli_schmidt.csv")

    report["tables"]["metabolite_conc_curated"] = audit_concentration_table(mc)
    ich_audit = audit_kinetics_table(ich)
    ich_audit["na_km_rows"] = (
        ich[ich["km_mM"].isna()][["reaction_id", "substrate_id", "kcat_s1", "mw_kda"]]
        .where(lambda d: d.notna(), None)
        .to_dict("records")
    )
    report["tables"]["ich360_curated_kinetics"] = ich_audit

    ge2_audit = audit_kinetics_table(ge2, mw_col=None)
    ge2_audit["high_kcat_samples"] = ge2[ge2["kcat_s1"] > 1e5][
        ["model_id", "reaction_id", "gene_id", "ec_number", "substrate_id", "kcat_s1", "km_mM"]
    ].to_dict("records")
    ge2_audit["high_km_samples"] = ge2[ge2["km_mM"] > 100.0][
        ["model_id", "reaction_id", "gene_id", "ec_number", "substrate_id", "kcat_s1", "km_mM"]
    ].to_dict("records")
    report["tables"]["gotenzymes2_bigg_kinetics"] = ge2_audit

    report["tables"]["proteome_ecoli_schmidt"] = {
        "n_rows": int(len(prot)),
        "n_conditions": int(prot["condition"].nunique()),
        "negative_values": int((prot["mass_fraction_g_gdw"] < 0).sum()),
        "condition_totals": {
            str(k): round(float(v), 4)
            for k, v in prot.groupby("condition")["mass_fraction_g_gdw"].sum().items()
        },
    }
    return report


def run_live_pubchem_audit(uv_bin: str) -> dict[str, Any]:
    """Cross-verify key/flagged Track 2 metabolites against PubChem via science plugin."""
    if not PUBCHEM_SCRIPT.exists():
        return {"skipped": f"pubchem_api.py not found at {PUBCHEM_SCRIPT}"}
    ms_map = json.loads((ROOT / "data/track2/ecoli_core_mapping_summary.json").read_text(encoding="utf-8"))[
        "metabolite_smiles_map"
    ]
    rows: list[dict[str, Any]] = []
    with tempfile.TemporaryDirectory() as tmpdir:
        for met_id, query_name in PUBCHEM_AUDIT_TARGETS:
            out_json = Path(tmpdir) / f"{met_id}.json"
            cmd = [uv_bin, "run", "--no-project", str(PUBCHEM_SCRIPT), "resolve", "--name", query_name, "--output", str(out_json)]
            proc = subprocess.run(cmd, capture_output=True, text=True, timeout=45)
            local_smi = ms_map.get(met_id, {}).get("smiles", "")
            local_res = validate_smiles(local_smi)
            entry: dict[str, Any] = {
                "met_id": met_id,
                "query_name": query_name,
                "local_inchikey": local_res.inchikey,
                "local_charge": local_res.formal_charge,
                "local_unassigned_chiral": local_res.unassigned_chiral_centers,
            }
            if proc.returncode == 0 and out_json.exists():
                payload = json.loads(out_json.read_text(encoding="utf-8"))
                props = (payload.get("properties") or {}).get("PropertyTable", {}).get("Properties", [])
                if props:
                    p0 = props[0]
                    pub_smi = p0.get("IsomericSMILES") or p0.get("SMILES") or p0.get("CanonicalSMILES") or ""
                    pub_ik = p0.get("InChIKey")
                    entry["pubchem_cid"] = p0.get("CID")
                    entry["pubchem_inchikey"] = pub_ik
                    entry["pubchem_smiles"] = pub_smi
                    if local_res.inchikey and pub_ik:
                        entry["connectivity_match"] = local_res.inchikey.split("-")[0] == pub_ik.split("-")[0]
                        entry["stereo_match"] = local_res.inchikey.split("-")[:2] == pub_ik.split("-")[:2]
                        entry["exact_inchikey_match"] = local_res.inchikey == pub_ik
                else:
                    entry["error"] = payload.get("error", "no_properties")
            else:
                entry["error"] = (proc.stderr or proc.stdout).strip()[:200]
            rows.append(entry)
    return {
        "n_queried": len(rows),
        "n_connectivity_mismatch": sum(1 for r in rows if r.get("connectivity_match") is False),
        "n_stereo_mismatch": sum(1 for r in rows if r.get("stereo_match") is False),
        "n_protonation_only_diff": sum(
            1 for r in rows if r.get("stereo_match") is True and r.get("exact_inchikey_match") is False
        ),
        "entries": rows,
    }


def run_live_uniprot_audit(uv_bin: str) -> dict[str, Any]:
    """Cross-verify key & flagged enzymes against UniProtKB via science plugin."""
    if not UNIPROT_SCRIPT.exists():
        return {"skipped": f"uniprot_tools.py not found at {UNIPROT_SCRIPT}"}
    oprot = pd.read_csv(ROOT / "data/openbigg_kinetics/openbigg_unique_proteins.csv").set_index("uniprot_id")
    query = "accession:(" + " OR ".join(UNIPROT_AUDIT_ACCESSIONS) + ")"
    cmd = [
        uv_bin, "run", "--no-project", str(UNIPROT_SCRIPT), "search", query,
        "--format", "tsv",
        "--fields", "accession,reviewed,gene_primary,organism_id,ec,length,mass",
        "--limit", str(len(UNIPROT_AUDIT_ACCESSIONS) + 5),
    ]
    proc = subprocess.run(cmd, capture_output=True, text=True, timeout=60)
    if proc.returncode != 0:
        return {"error": (proc.stderr or proc.stdout).strip()[:300]}

    lines = [ln for ln in proc.stdout.splitlines() if ln.strip()]
    live_map: dict[str, dict[str, Any]] = {}
    for ln in lines[1:]:
        parts = ln.split("\t")
        if len(parts) < 7:
            continue
        acc, rev, gprim, taxid, ec, length, mass = parts[:7]
        live_map[acc.strip()] = {
            "reviewed": rev.strip() == "reviewed",
            "gene_primary": gprim.strip(),
            "organism_id": int(taxid.strip()) if taxid.strip().isdigit() else taxid.strip(),
            "ec_live": ec.strip(),
            "length_live": int(length.strip()) if length.strip().isdigit() else None,
            "mw_kda_live": round(float(mass.replace(",", "")) / 1000.0, 3) if mass.strip() else None,
        }

    entries: list[dict[str, Any]] = []
    for acc in UNIPROT_AUDIT_ACCESSIONS:
        live = live_map.get(acc)
        local = oprot.loc[acc] if acc in oprot.index else None
        rec: dict[str, Any] = {"uniprot_id": acc, "found_in_uniprot": live is not None}
        if live:
            rec.update(live)
        if local is not None:
            rec["species_key"] = str(local["species_key"])
            rec["gene_local"] = str(local["gene_name"])
            rec["length_local"] = int(local["seq_len"])
            rec["mw_kda_local"] = float(local["mw_kda"])
            rec["ec_local"] = "" if pd.isna(local["ec_number"]) else str(local["ec_number"])
            if live and live["length_live"] is not None:
                rec["length_match"] = rec["length_local"] == live["length_live"]
            if live and live["mw_kda_live"] is not None:
                rec["mw_diff_kda"] = round(abs(rec["mw_kda_local"] - live["mw_kda_live"]), 4)
            if live:
                rec["ec_match"] = rec["ec_local"] == live["ec_live"]
        entries.append(rec)

    return {
        "n_queried": len(UNIPROT_AUDIT_ACCESSIONS),
        "n_found": sum(1 for e in entries if e["found_in_uniprot"]),
        "n_reviewed": sum(1 for e in entries if e.get("reviewed") is True),
        "n_length_mismatch": sum(1 for e in entries if e.get("length_match") is False),
        "n_mw_drift_gt_0_1kda": sum(1 for e in entries if (e.get("mw_diff_kda") or 0.0) > 0.1),
        "n_ec_mismatch": sum(1 for e in entries if e.get("ec_match") is False),
        "entries": entries,
    }


def main() -> None:
    parser = argparse.ArgumentParser(description="Audit OpenFEC-Bench biochemical data integrity.")
    parser.add_argument("--live", action="store_true", help="Also run live PubChem & UniProt verification via science plugin.")
    parser.add_argument("--output", type=Path, default=ROOT / "results" / "biochem_qa_report.json")
    args = parser.parse_args()

    report = run_offline_audit()
    if args.live:
        uv_bin = _find_uv()
        if not uv_bin:
            report["live_verification"] = {"error": "uv executable not found on PATH or ~/.local/bin"}
        else:
            report["live_verification"] = {
                "pubchem": run_live_pubchem_audit(uv_bin),
                "uniprot": run_live_uniprot_audit(uv_bin),
            }

    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(report, indent=2, allow_nan=False), encoding="utf-8")
    print(f"[Biochem-QA] Wrote audit report to {args.output} (has_rdkit={report['has_rdkit']}, live={args.live})")


if __name__ == "__main__":
    main()
