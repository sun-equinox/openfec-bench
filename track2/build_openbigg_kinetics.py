"""Build OpenBiGG-Kinetics: multi-species genome-scale enzyme-substrate inputs (Step 2)."""

from __future__ import annotations

import argparse
import json
import re
import sys
import time
from pathlib import Path
from typing import Any

import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from openfec import __version__ as OPENFEC_VERSION
from track2.ecoli_core_constants import PRIMARY_ISOZYMES
from track2.openbigg_sources import (
    SPECIES_CONFIGS,
    build_metanetx_smiles_index,
    fetch_uniprot_map,
    load_species_model,
)

# Inorganic ions, water, protons, gases skipped from single-substrate Km rows
SKIP_KM_BARE_IDS: frozenset[str] = frozenset(
    {
        "h", "h2o", "h2o2", "o2", "co2", "hco3", "nh4", "nh3", "pi", "ppi", "pppi",
        "so4", "so3", "h2s", "na1", "k", "cl", "ca2", "fe2", "fe3", "mg2", "mn2",
        "zn2", "cu2", "cu", "cobalt2", "ni2", "mobd", "sel", "tungs", "cd2", "hg2",
    }
)
SKIP_KCAT_BARE_IDS: frozenset[str] = frozenset({"h", "h2o"})
MAX_ISOZYMES_PER_RXN = 3
MIN_SEQ_LEN, MAX_SEQ_LEN = 30, 1022


def _bare_met_id(met: Any) -> str:
    ann = dict(getattr(met, "annotation", {}) or {})
    bm = ann.get("bigg.metabolite")
    if isinstance(bm, str) and bm:
        return bm
    if isinstance(bm, (list, tuple)) and bm:
        return str(bm[0])
    # Preserve generic SBML IDs (e.g., Yeast9 s_0834) instead of stripping to 's'
    if re.match(r"^[a-z]_\d+$", met.id):
        return met.id
    mid = re.sub(r"_[a-zA-Z0-9]+$", "", met.id)
    mid = re.sub(r"\[[a-zA-Z0-9]+\]$", "", mid)
    return mid


def _lookup_smiles(met: Any, mnx_idx: dict[str, str]) -> str | None:
    ann = dict(getattr(met, "annotation", {}) or {})
    # 1. Explicit BiGG annotation (highest priority — avoids Yeast9 s_0027 -> 's' collision!)
    for k in ("bigg.metabolite",):
        vals = ann.get(k)
        for v in ([vals] if isinstance(vals, str) else list(vals or [])):
            if f"bigg:{v}" in mnx_idx:
                return mnx_idx[f"bigg:{v}"]
    # 2. KEGG Compound
    for k in ("kegg.compound", "kegg"):
        vals = ann.get(k)
        for v in ([vals] if isinstance(vals, str) else list(vals or [])):
            if f"kegg:{v}" in mnx_idx:
                return mnx_idx[f"kegg:{v}"]
    # 3. ChEBI
    vals = ann.get("chebi")
    for v in ([vals] if isinstance(vals, str) else list(vals or [])):
        cid = str(v).upper().replace("CHEBI:", "")
        if f"chebi:{cid}" in mnx_idx:
            return mnx_idx[f"chebi:{cid}"]
    # 4. Bare BiGG ID fallback (only if not a generic SBML ID like s_0027 / m_0123)
    if not re.match(r"^[a-z]_\d+$", met.id):
        bare = _bare_met_id(met)
        if f"bigg:{bare}" in mnx_idx:
            return mnx_idx[f"bigg:{bare}"]
    return None


def _is_transport_or_boundary(rxn: Any) -> bool:
    if getattr(rxn, "boundary", False):
        return True
    rid = rxn.id.upper()
    if rid.startswith(("EX_", "DM_", "SK_", "BIOMASS", "ATPM")) or "BIOMASS" in rxn.name.upper():
        return True
    comps = {m.compartment for m in rxn.metabolites if getattr(m, "compartment", None)}
    return len(comps) > 1


def _normalize_gene_id(gid: str, key_name: str) -> str:
    if key_name == "xref_geneid":
        return re.sub(r"_AT\d+$", "", gid)
    return gid


def _select_rxn_genes(
    rid: str, rxn: Any, gpr: str, up_map: dict[str, dict[str, Any]], key_name: str, is_ecoli: bool
) -> tuple[str, list[tuple[str, dict[str, Any], bool]]]:
    raw_gids = sorted({g.id for g in rxn.genes if g.id not in ("s0001", "")})
    mapped: list[tuple[str, dict[str, Any]]] = []
    seen_up: set[str] = set()
    for gid in raw_gids:
        norm = _normalize_gene_id(gid, key_name)
        up = up_map.get(norm)
        if up is None or up["uniprot_id"] in seen_up:
            continue
        seq = up["sequence"]
        if not (MIN_SEQ_LEN <= len(seq) <= MAX_SEQ_LEN):
            continue
        seen_up.add(up["uniprot_id"])
        mapped.append((gid, up))
    if not mapped:
        return "unmapped", []
    if " and " in gpr:
        # Pick longest valid subunit (typically catalytic alpha/E1 subunit)
        cat_gid, cat_up = max(mapped, key=lambda pair: len(pair[1]["sequence"]))
        return "complex_representative", [(cat_gid, cat_up, True)]
    if " or " in gpr:
        prim_target = PRIMARY_ISOZYMES.get(rid) if is_ecoli else None
        chosen = mapped[:MAX_ISOZYMES_PER_RXN]
        if prim_target and all(g != prim_target for g, _ in chosen):
            for g, u in mapped:
                if g == prim_target:
                    chosen = [(g, u)] + chosen[: MAX_ISOZYMES_PER_RXN - 1]
                    break
        prim_gid = prim_target if (prim_target and any(g == prim_target for g, _ in chosen)) else chosen[0][0]
        return "isozyme", [(g, u, g == prim_gid) for g, u in chosen]
    return "single", [(mapped[0][0], mapped[0][1], True)]


def _extract_species(
    key: str, mnx_idx: dict[str, str], session: Any
) -> tuple[list[dict[str, Any]], list[dict[str, Any]], dict[str, Any]]:
    from cobra.flux_analysis import pfba

    cfg = SPECIES_CONFIGS[key]
    t0 = time.perf_counter()
    model, fname = load_species_model(key, session)
    up_map = fetch_uniprot_map(cfg["taxid"], cfg["gene_key"], session)
    print(f"[{key}] Loaded {fname} ({len(model.reactions)} rxns, {len(model.genes)} genes) | UniProt={len(up_map)}", flush=True)

    v_map: dict[str, float] = {}
    try:
        sol = pfba(model)
        if sol.status == "optimal":
            v_map = {r.id: float(sol.fluxes[r.id]) for r in model.reactions}
    except Exception:
        pass

    sub_filter = cfg["subsystem_filter"]
    comp_set = cfg["compartments"]
    km_rows: list[dict[str, Any]] = []
    kc_rows: list[dict[str, Any]] = []
    n_rxn_kept = 0
    n_smi_miss = 0
    n_seq_skip = 0

    for r in sorted(model.reactions, key=lambda x: x.id):
        if _is_transport_or_boundary(r):
            continue
        gpr = (r.gene_reaction_rule or "").strip()
        if not gpr or gpr == "s0001":
            continue
        if sub_filter is not None:
            sub = (r.subsystem or "").lower()
            if not any(tok in sub for tok in sub_filter):
                continue
        r_comps = {m.compartment for m in r.metabolites if getattr(m, "compartment", None)}
        if not (r_comps & comp_set):
            continue

        vj = v_map.get(r.id, 0.0)
        sign = -1.0 if vj < -1e-6 else 1.0
        pfba_active = abs(vj) > 1e-6
        subs = [(m, _bare_met_id(m)) for m, c in r.metabolites.items() if sign * c < 0]
        if not subs:
            continue

        # Resolve SMILES for reactants
        kcat_smis: list[str] = []
        km_subs: list[tuple[str, str, str]] = []
        for m, bare in subs:
            if bare in SKIP_KCAT_BARE_IDS:
                continue
            smi = _lookup_smiles(m, mnx_idx)
            if not smi:
                n_smi_miss += 1
                continue
            kcat_smis.append(smi)
            if bare not in SKIP_KM_BARE_IDS:
                km_subs.append((m.id, bare, smi))
        if not km_subs or not kcat_smis:
            continue

        gpr_type, gene_sel = _select_rxn_genes(r.id, r, gpr, up_map, cfg["gene_key"], key == "ecoli_iML1515")
        if not gene_sel:
            n_seq_skip += 1
            continue

        n_rxn_kept += 1
        reactant_smiles = ".".join(dict.fromkeys(kcat_smis))
        sub_label = (r.subsystem or "unknown").strip()
        for gid, up, is_prim in gene_sel:
            base = {
                "species_key": key,
                "species": cfg["species"],
                "model_id": cfg["model_id"],
                "reaction_id": r.id,
                "subsystem": sub_label,
                "gpr_type": gpr_type,
                "is_primary": bool(is_prim),
                "pfba_active": bool(pfba_active),
                "pfba_flux": round(abs(vj), 6),
                "gene_id": gid,
                "gene_name": up["gene_primary"] or gid,
                "uniprot_id": up["uniprot_id"],
                "mw_kda": up["mw_kda"],
                "ec_number": up["ec_number"],
                "seq_len": len(up["sequence"]),
                "sequence": up["sequence"],
                "pdbpath": f"AF-{up['uniprot_id']}-F1-model_v4.pdb",
            }
            kc_rows.append({**base, "substrate_id": ";".join(s[0] for s in km_subs), "SMILES": reactant_smiles})
            for met_id, bare, smi in km_subs:
                km_rows.append({**base, "substrate_id": met_id, "substrate_bare": bare, "SMILES": smi})

    stats = {
        "source_file": fname,
        "total_model_rxns": len(model.reactions),
        "kept_enzymatic_rxns": n_rxn_kept,
        "unique_uniprot": len({r["uniprot_id"] for r in kc_rows}),
        "km_rows": len(km_rows),
        "kcat_rows": len(kc_rows),
        "skipped_no_mapped_gene_or_seq_len": n_seq_skip,
        "metabolite_smiles_misses": n_smi_miss,
        "elapsed_sec": round(time.perf_counter() - t0, 1),
    }
    print(f"[{key}] Done in {stats['elapsed_sec']}s | rxns={n_rxn_kept} | UniProt={stats['unique_uniprot']} | Km={len(km_rows)} | kcat={len(kc_rows)}", flush=True)
    return km_rows, kc_rows, stats


def main(argv: list[str] | None = None) -> None:
    parser = argparse.ArgumentParser(
        description="Build OpenBiGG-Kinetics multi-species enzyme-substrate inputs (Step 2)."
    )
    parser.add_argument(
        "--out-dir",
        type=Path,
        default=ROOT / "data" / "openbigg_kinetics",
        help="Output directory for openbigg_{km,kcat}_input.csv and summary JSON.",
    )
    args = parser.parse_args(argv)

    try:
        import requests
    except ImportError as exc:
        raise ImportError(
            'requests is required to download BiGG/UniProt/MetaNetX assets; install with `pip install -e ".[data]"`.'
        ) from exc

    out_dir = args.out_dir.resolve()
    out_dir.mkdir(parents=True, exist_ok=True)
    session = requests.Session()
    session.headers.update({"User-Agent": f"OpenFEC-Bench/{OPENFEC_VERSION} (OpenBiGG-Kinetics)"})

    mnx_idx = build_metanetx_smiles_index(session)
    all_km: list[dict[str, Any]] = []
    all_kc: list[dict[str, Any]] = []
    per_species: dict[str, Any] = {}

    for key in ("ecoli_iML1515", "yeast_Yeast9", "human_RECON1_core"):
        km, kc, st = _extract_species(key, mnx_idx, session)
        for i, r in enumerate(km):
            r["pair_id"] = f"{key}_km_{i:05d}"
        for i, r in enumerate(kc):
            r["pair_id"] = f"{key}_kcat_{i:05d}"
        all_km.extend(km)
        all_kc.extend(kc)
        per_species[key] = st

    df_km = pd.DataFrame(all_km)
    df_kc = pd.DataFrame(all_kc)
    # Enforce 1 unique pdbpath per unique protein sequence (CatPred embedding cache invariant)
    seq_canon_pdb: dict[str, str] = {}
    for seq_val, uid_val in sorted(zip(df_kc["sequence"].astype(str), df_kc["uniprot_id"].astype(str)), key=lambda x: x[1]):
        seq_canon_pdb.setdefault(seq_val, f"AF-{uid_val}-F1-model_v4.pdb")
    df_km["pdbpath"] = df_km["sequence"].astype(str).map(seq_canon_pdb)
    df_kc["pdbpath"] = df_kc["sequence"].astype(str).map(seq_canon_pdb)
    # Place pair_id first for readability
    df_km = df_km[["pair_id"] + [c for c in df_km.columns if c != "pair_id"]]
    df_kc = df_kc[["pair_id"] + [c for c in df_kc.columns if c != "pair_id"]]

    df_prot = (
        df_kc[["uniprot_id", "species_key", "species", "gene_id", "gene_name", "mw_kda", "ec_number", "seq_len", "sequence", "pdbpath"]]
        .drop_duplicates(subset=["uniprot_id"])
        .sort_values(["species_key", "uniprot_id"])
        .reset_index(drop=True)
    )

    df_km.to_csv(out_dir / "openbigg_km_input.csv", index=False)
    df_kc.to_csv(out_dir / "openbigg_kcat_input.csv", index=False)
    df_prot.to_csv(out_dir / "openbigg_unique_proteins.csv", index=False)

    summary = {
        "total_km_rows": int(len(df_km)),
        "total_kcat_rows": int(len(df_kc)),
        "total_unique_proteins": int(len(df_prot)),
        "per_species": per_species,
        "km_csv_mb": round((out_dir / "openbigg_km_input.csv").stat().st_size / 1e6, 2),
        "kcat_csv_mb": round((out_dir / "openbigg_kcat_input.csv").stat().st_size / 1e6, 2),
    }
    (out_dir / "openbigg_summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print(f"[OpenBiGG-Kinetics] TOTAL: Km={summary['total_km_rows']} ({summary['km_csv_mb']} MB), kcat={summary['total_kcat_rows']} ({summary['kcat_csv_mb']} MB), unique_proteins={summary['total_unique_proteins']}")


if __name__ == "__main__":
    main()
