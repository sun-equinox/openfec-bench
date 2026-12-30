"""Prepare CatPred-ready Km and kcat CSV inputs for E. coli core (Track 2 Step 1)."""

from __future__ import annotations

import argparse
import json
import re
import sys
import time
import urllib.parse
from pathlib import Path
from typing import Any

import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from openfec import __version__ as OPENFEC_VERSION
from openfec.cobra_adapter import build_ecoli_core_overflow, load_cobra_model
from track2.ecoli_core_constants import (
    COMPLEX_CATALYTIC_SUBUNIT,
    ECOLI_GLUCOSE_CONC_MM,
    EXCLUDED_REACTANT_IDS,
    FALLBACK_SMILES,
    MEMBRANE_OR_CAP_RXNS,
    PRIMARY_ISOZYMES,
)

UNIPROT_STREAM_URL = (
    "https://rest.uniprot.org/uniprotkb/stream"
    "?query=organism_id:83333+AND+reviewed:true"
    "&format=tsv&fields=accession,gene_oln,gene_primary,sequence,mass,ec"
)
PUBCHEM_BASE = "https://pubchem.ncbi.nlm.nih.gov/rest/pug"
OUT_COLUMNS = [
    "reaction_id",
    "gpr_type",
    "is_primary",
    "is_membrane_or_cap",
    "gene_id",
    "gene_name",
    "uniprot_id",
    "mw_kda",
    "ec_number",
    "substrate_id",
    "x_mM_phys",
    "x_mM_source",
    "SMILES",
    "sequence",
    "pdbpath",
]


def fetch_uniprot_ecoli_map(session: Any) -> dict[str, dict[str, Any]]:
    """Fetch reviewed E. coli K-12 MG1655 proteome once and index by b-number."""
    resp = session.get(UNIPROT_STREAM_URL, timeout=90)
    resp.raise_for_status()
    lines = resp.text.splitlines()
    by_bnum: dict[str, dict[str, Any]] = {}
    for line in lines[1:]:
        parts = line.split("\t")
        if len(parts) < 6:
            continue
        acc, gene_oln, gene_primary, seq, mass, ec = parts[:6]
        seq = seq.strip()
        if not acc or not seq:
            continue
        try:
            mw_kda = round(float(mass.replace(",", "")) / 1000.0, 3)
        except ValueError:
            mw_kda = float("nan")
        entry = {
            "uniprot_id": acc.strip(),
            "gene_primary": gene_primary.strip(),
            "sequence": seq,
            "mw_kda": mw_kda,
            "ec_number": ec.strip(),
        }
        for tok in re.split(r"[\s;,]+", gene_oln.strip()):
            if tok and tok not in by_bnum:
                by_bnum[tok] = entry
    return by_bnum


def _pubchem_smiles_from_url(session: Any, url: str) -> str | None:
    try:
        resp = session.get(url, timeout=15)
        if resp.status_code != 200:
            return None
        data = resp.json()
        props = data.get("PropertyTable", {}).get("Properties", [])
        if props:
            smi = props[0].get("IsomericSMILES") or props[0].get("CanonicalSMILES") or props[0].get("SMILES")
            if smi:
                return str(smi).strip()
    except Exception:
        return None
    return None


def _as_list(val: Any) -> list[str]:
    if val is None:
        return []
    return [str(v) for v in val] if isinstance(val, (list, tuple)) else [str(val)]


def resolve_metabolite_smiles(met: Any, session: Any) -> tuple[str, str]:
    """Resolve canonical SMILES via PubChem (name/SID/ChEBI), with curated BiGG fallback."""
    bigg_id = re.sub(r"_[ce]$", "", met.id)
    ann = dict(met.annotation)
    prop = "IsomericSMILES,CanonicalSMILES"

    # 1. PubChem exact name lookup (never strip '- reduced'/'- oxidized', which
    # would mis-resolve reduced cofactors such as NADH to oxidized NAD+!)
    qname = str(met.name).strip()
    if qname:
        enc = urllib.parse.quote(qname, safe="")
        smi = _pubchem_smiles_from_url(
            session, f"{PUBCHEM_BASE}/compound/name/{enc}/property/{prop}/JSON"
        )
        if smi:
            return smi, "pubchem_name"

    # 2. PubChem Substance ID -> CID -> SMILES
    for sid in _as_list(ann.get("pubchem.substance"))[:2]:
        try:
            r = session.get(f"{PUBCHEM_BASE}/substance/sid/{sid}/cids/JSON", timeout=15)
            if r.status_code == 200:
                info = r.json().get("InformationList", {}).get("Information", [])
                cids = info[0].get("CID", []) if info else []
                if cids:
                    smi = _pubchem_smiles_from_url(
                        session, f"{PUBCHEM_BASE}/compound/cid/{cids[0]}/property/{prop}/JSON"
                    )
                    if smi:
                        return smi, f"pubchem_sid:{sid}"
        except Exception:
            pass

    # 3. Curated fallback table
    if bigg_id in FALLBACK_SMILES:
        return FALLBACK_SMILES[bigg_id], "curated_fallback"
    raise KeyError(f"Could not resolve SMILES for metabolite '{met.id}' ({met.name}).")


def collect_active_reactions(model: Any) -> tuple[dict[str, dict[str, Any]], set[str]]:
    """Collect union of enzymatic reactions across O2={4,12,22}, prioritizing O2=12 orientation."""
    active_info: dict[str, dict[str, Any]] = {}
    all_mets_needed: set[str] = set()

    for o2 in (12.0, 22.0, 4.0):
        sys_obj = build_ecoli_core_overflow(o2_uptake_cap=o2, base_model=model)
        flipped = set(sys_obj.metadata["flipped_reactions"])
        dyn_set = set(sys_obj.state_names)
        for rid in sys_obj.flux_names:
            r = model.reactions.get_by_id(rid)
            gpr = r.gene_reaction_rule.strip()
            sign = -1.0 if rid in flipped else 1.0
            dyn_subs = sorted(m.id for m, c in r.metabolites.items() if sign * c < 0 and m.id in dyn_set)
            all_subs = sorted(
                m.id for m, c in r.metabolites.items()
                if sign * c < 0 and m.id not in EXCLUDED_REACTANT_IDS
            )
            if not gpr or gpr == "s0001" or not dyn_subs:
                continue
            if rid not in active_info:
                active_info[rid] = {
                    "rxn": r,
                    "gpr": gpr,
                    "orientation_o2": o2,
                    "dyn_subs": dyn_subs,
                    "all_subs": all_subs,
                    "o2_active": [o2],
                }
            else:
                active_info[rid]["o2_active"].append(o2)
                for s in dyn_subs:
                    if s not in active_info[rid]["dyn_subs"]:
                        active_info[rid]["dyn_subs"].append(s)
                active_info[rid]["dyn_subs"].sort()
            all_mets_needed.update(active_info[rid]["dyn_subs"])
            all_mets_needed.update(active_info[rid]["all_subs"])
    return active_info, all_mets_needed


def select_genes_for_rxn(rid: str, rxn: Any, gpr: str) -> tuple[str, list[tuple[str, bool]]]:
    """Return (gpr_type, [(gene_id, is_primary), ...])."""
    gids = sorted(g.id for g in rxn.genes if g.id != "s0001")
    if " and " in gpr:
        cat = COMPLEX_CATALYTIC_SUBUNIT.get(rid, gids[0])
        return "complex_catalytic_subunit", [(cat, True)]
    if " or " in gpr:
        prim = PRIMARY_ISOZYMES.get(rid, gids[0])
        if prim not in gids:
            prim = gids[0]
        return "isozyme", [(g, g == prim) for g in gids]
    return "single", [(gids[0], True)]


def main(argv: list[str] | None = None) -> None:
    parser = argparse.ArgumentParser(
        description="Prepare CatPred-ready Km and kcat CSV inputs for E. coli core (Track 2 Step 1)."
    )
    parser.add_argument(
        "--out-dir",
        type=Path,
        default=ROOT / "data" / "track2",
        help="Output directory for ecoli_core_{km,kcat}_input.csv and mapping summary.",
    )
    args = parser.parse_args(argv)

    try:
        import requests
    except ImportError as exc:
        raise ImportError(
            'requests is required to fetch UniProt/PubChem data; install with `pip install -e ".[data]"`.'
        ) from exc

    out_dir = args.out_dir.resolve()
    out_dir.mkdir(parents=True, exist_ok=True)
    model = load_cobra_model("e_coli_core")
    active_info, mets_needed = collect_active_reactions(model)
    print(f"[Track2] Active enzymatic reactions (O2={{4,12,22}} union): {len(active_info)}")
    print(f"[Track2] Unique reactant metabolites to resolve: {len(mets_needed)}")

    session = requests.Session()
    session.headers.update({"User-Agent": f"OpenFEC-Bench/{OPENFEC_VERSION} (research)"})

    t0 = time.perf_counter()
    uniprot_map = fetch_uniprot_ecoli_map(session)
    print(f"[Track2] Loaded {len(uniprot_map)} reviewed E. coli K-12 gene mappings in {time.perf_counter() - t0:.1f}s")

    smiles_map: dict[str, str] = {}
    smiles_src: dict[str, str] = {}
    for mid in sorted(mets_needed):
        met = model.metabolites.get_by_id(mid)
        smi, src = resolve_metabolite_smiles(met, session)
        smiles_map[mid] = smi
        smiles_src[mid] = src
    src_counts = pd.Series(list(smiles_src.values())).value_counts().to_dict()
    print(f"[Track2] Resolved {len(smiles_map)}/{len(mets_needed)} SMILES | sources={src_counts}")

    km_rows: list[dict[str, Any]] = []
    kcat_rows: list[dict[str, Any]] = []
    missing_genes: list[str] = []

    for rid in sorted(active_info):
        info = active_info[rid]
        r = info["rxn"]
        gpr_type, gene_sel = select_genes_for_rxn(rid, r, info["gpr"])
        is_mem = rid in MEMBRANE_OR_CAP_RXNS
        reactant_smiles = ".".join(smiles_map[m] for m in info["all_subs"])
        for gid, is_prim in gene_sel:
            up = uniprot_map.get(gid)
            if up is None:
                missing_genes.append(f"{rid}:{gid}")
                continue
            gene_obj = model.genes.get_by_id(gid)
            base = {
                "reaction_id": rid,
                "gpr_type": gpr_type,
                "is_primary": bool(is_prim),
                "is_membrane_or_cap": bool(is_mem),
                "gene_id": gid,
                "gene_name": gene_obj.name or up["gene_primary"],
                "uniprot_id": up["uniprot_id"],
                "mw_kda": up["mw_kda"],
                "ec_number": up["ec_number"],
                "sequence": up["sequence"],
                "pdbpath": f"AF-{up['uniprot_id']}-F1-model_v4.pdb",
            }
            kcat_rows.append({**base, "substrate_id": ";".join(info["all_subs"]), "x_mM_phys": float("nan"), "x_mM_source": "na", "SMILES": reactant_smiles})
            for sub_id in info["dyn_subs"]:
                x_val = ECOLI_GLUCOSE_CONC_MM.get(sub_id, 1.0)
                x_src = "literature" if sub_id in ECOLI_GLUCOSE_CONC_MM else "default_1mM"
                km_rows.append({**base, "substrate_id": sub_id, "x_mM_phys": float(x_val), "x_mM_source": x_src, "SMILES": smiles_map[sub_id]})

    df_km = pd.DataFrame(km_rows)[OUT_COLUMNS]
    df_kcat = pd.DataFrame(kcat_rows)[OUT_COLUMNS]
    df_km.to_csv(out_dir / "ecoli_core_km_input.csv", index=False)
    df_kcat.to_csv(out_dir / "ecoli_core_kcat_input.csv", index=False)

    summary = {
        "n_enzymatic_reactions": len(active_info),
        "n_unique_metabolites": len(smiles_map),
        "n_unique_genes": int(df_kcat["gene_id"].nunique()),
        "n_unique_uniprot": int(df_kcat["uniprot_id"].nunique()),
        "n_km_rows": int(len(df_km)),
        "n_kcat_rows": int(len(df_kcat)),
        "missing_genes": missing_genes,
        "smiles_sources": src_counts,
        "metabolite_smiles_map": {k: {"smiles": smiles_map[k], "source": smiles_src[k]} for k in sorted(smiles_map)},
    }
    (out_dir / "ecoli_core_mapping_summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print(f"[Track2] Wrote {len(df_km)} Km rows, {len(df_kcat)} kcat rows | unique UniProt={summary['n_unique_uniprot']} | missing_genes={missing_genes}")


if __name__ == "__main__":
    main()
