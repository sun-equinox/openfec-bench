"""Cross-species BiGG catalog loader and 300-1,000 reaction scalability builders (Step 3)."""

from __future__ import annotations

import json
import os
import time
from pathlib import Path
from typing import Any

import numpy as np

from . import __version__
from .cobra_adapter import (
    DEFAULT_BUFFERED_METABOLITES,
    build_ecoli_core_overflow,
    from_cobra,
    load_cobra_model,
)
from .core import FECSystem
from .external_data import (
    DATA_DIR_HINT,
    load_curated_concentrations,
    load_domain_median_concentration,
    load_gotenzymes2_kinetics,
    lookup_concentration,
    resolve_data_dir,
    strip_compartment,
)
from .kinetics import apply_kinetic_table, michaelis_menten_elasticity

ROOT = Path(__file__).resolve().parent.parent
CACHE_MODELS = resolve_data_dir() / "cache" / "models"
CATALOG_OUT = resolve_data_dir() / "phase3" / "bigg_species_catalog.json"
USER_AGENT = f"OpenFEC-Bench/{__version__}"


def _import_requests() -> Any:
    try:
        import requests
    except ImportError as exc:
        raise ImportError(
            "requests is required to download BiGG models over HTTP; "
            'install the data extra with `pip install -e ".[data]"`.'
        ) from exc
    return requests


def _cache_models_dir() -> Path:
    if os.environ.get("OPENFEC_DATA_DIR", "").strip():
        return resolve_data_dir() / "cache" / "models"
    return CACHE_MODELS


def _catalog_out_path() -> Path:
    if os.environ.get("OPENFEC_DATA_DIR", "").strip():
        return resolve_data_dir() / "phase3" / "bigg_species_catalog.json"
    return CATALOG_OUT

BIGG_SPECIES_CATALOG: dict[str, dict[str, str]] = {
    "e_coli_core": {"species": "E. coli core", "domain": "Bacteria", "url": ""},
    "iAB_RBC_283": {"species": "Homo sapiens RBC", "domain": "Eukaryota", "url": "https://bigg.ucsd.edu/static/models/iAB_RBC_283.json"},
    "iIT341": {"species": "H. pylori 26695", "domain": "Bacteria", "url": "https://bigg.ucsd.edu/static/models/iIT341.json"},
    "iAF692": {"species": "M. barkeri", "domain": "Archaea", "url": "https://bigg.ucsd.edu/static/models/iAF692.json"},
    "iSB619": {"species": "S. aureus N315", "domain": "Bacteria", "url": "https://bigg.ucsd.edu/static/models/iSB619.json"},
    "iNF517": {"species": "L. lactis MG1363", "domain": "Bacteria", "url": "https://bigg.ucsd.edu/static/models/iNF517.json"},
    "iHN637": {"species": "C. ljungdahlii", "domain": "Bacteria", "url": "https://bigg.ucsd.edu/static/models/iHN637.json"},
    "iNJ661": {"species": "M. tuberculosis H37Rv", "domain": "Bacteria", "url": "https://bigg.ucsd.edu/static/models/iNJ661.json"},
    "iYO844": {"species": "B. subtilis 168", "domain": "Bacteria", "url": "https://bigg.ucsd.edu/static/models/iYO844.json"},
    "iMM904": {"species": "S. cerevisiae S288C", "domain": "Eukaryota", "url": "https://bigg.ucsd.edu/static/models/iMM904.json"},
    "STM_v1_0": {"species": "S. Typhimurium LT2", "domain": "Bacteria", "url": "https://bigg.ucsd.edu/static/models/STM_v1_0.json"},
    "iYL1228": {"species": "K. pneumoniae MGH78578", "domain": "Bacteria", "url": "https://bigg.ucsd.edu/static/models/iYL1228.json"},
    "iML1515": {"species": "E. coli K-12 iML1515", "domain": "Bacteria", "url": "https://bigg.ucsd.edu/static/models/iML1515.json"},
    "iJN1463": {"species": "P. putida KT2440", "domain": "Bacteria", "url": "https://bigg.ucsd.edu/static/models/iJN1463.json"},
}

SPECIES_CONC_ORGANISM: dict[str, str] = {
    "e_coli_core": "ecoli",
    "iAB_RBC_283": "mammalian",
    "iIT341": "ecoli",
    "iAF692": "ecoli",
    "iSB619": "ecoli",
    "iNF517": "ecoli",
    "iHN637": "ecoli",
    "iNJ661": "ecoli",
    "iYO844": "ecoli",
    "iMM904": "yeast",
    "STM_v1_0": "ecoli",
    "iYL1228": "ecoli",
    "iML1515": "ecoli",
    "iJN1463": "ecoli",
}

EXTENDED_BUFFERED = frozenset(
    set(DEFAULT_BUFFERED_METABOLITES)
    | {
        "h_p", "h2o_p", "o2_p", "co2_p", "pi_p", "nh4_p", "h_m", "h2o_m", "o2_m", "co2_m",
        "pi_m", "nh4_m", "h_e", "h2o_e", "o2_e", "co2_e", "pi_e", "nh4_e", "na1_c", "k_c",
        "cl_c", "ca2_c", "mg2_c", "fe2_c", "fe3_c", "mn2_c", "zn2_c", "cu2_c", "ppi_c",
        "so4_c", "q8_m", "nad_m", "nadp_m", "adp_m", "coa_m", "h2o2_c", "hco3_c",
    }
)


def load_bigg_model(model_id: str, session: Any | None = None) -> Any:
    if model_id in ("e_coli_core", "textbook"):
        return load_cobra_model("textbook")
    cache_dir = _cache_models_dir()
    cache_dir.mkdir(parents=True, exist_ok=True)
    dest = cache_dir / f"{model_id}.json"
    if not (dest.exists() and dest.stat().st_size > 1000):
        if model_id not in BIGG_SPECIES_CATALOG:
            raise KeyError(f"Unknown BiGG model_id: {model_id}")
        s = session
        if s is None:
            requests = _import_requests()
            s = requests.Session()
        s.headers.update({"User-Agent": USER_AGENT})
        url = BIGG_SPECIES_CATALOG[model_id]["url"]
        r = s.get(url, timeout=120)
        r.raise_for_status()
        tmp = dest.with_name(f"{dest.name}.{os.getpid()}.tmp")
        try:
            tmp.write_bytes(r.content)
            os.replace(tmp, dest)
        except Exception:
            if tmp.exists():
                try:
                    tmp.unlink()
                except OSError:
                    pass
            raise
    if not dest.exists():
        raise FileNotFoundError(f"BiGG model cache file not found: {dest}. {DATA_DIR_HINT}")
    return load_cobra_model(dest)


def _pick_disturbance_reaction(model: Any, v_map: dict[str, float]) -> str:
    """Choose active ATPM or highest-flux active ATP-consuming non-biomass internal reaction."""
    if "ATPM" in model.reactions and abs(v_map.get("ATPM", 0.0)) > 1e-5:
        return "ATPM"
    atp = next((m for m in model.metabolites if m.id == "atp_c"), None)
    best_rid, best_flux = "", 0.0
    if atp is not None:
        for r in model.reactions:
            if getattr(r, "boundary", False) or r.id.startswith("EX_") or "biomass" in r.id.lower():
                continue
            coeff = r.metabolites.get(atp, 0.0)
            v = v_map.get(r.id, 0.0)
            if coeff * v < -1e-6 and abs(v) > best_flux:
                best_rid, best_flux = r.id, abs(v)
    if best_rid:
        return best_rid
    # Fallback: highest-flux active internal reaction
    int_active = [
        (abs(v_map[r.id]), r.id)
        for r in model.reactions
        if not getattr(r, "boundary", False) and not r.id.startswith("EX_") and abs(v_map.get(r.id, 0.0)) > 1e-5
    ]
    if not int_active:
        raise RuntimeError(f"No active internal disturbance reaction found in {model.id}")
    return max(int_active)[1]


def _pick_key_metabolite(sys_obj: FECSystem) -> str:
    for cand in ("atp_c", "nadh_c", "nadph_c", "g6p_c", "pyr_c"):
        if cand in sys_obj.metadata["state_index"]:
            return cand
    return sys_obj.state_names[0]


def build_species_fec_system(
    model_id: str,
    *,
    shock_frac: float = 0.5,
    sub_elasticity: float = 1.0,
    flux_tol: float = 1e-9,
    base_model: Any | None = None,
    reference_fluxes: dict[str, float] | None = None,
    u_max_default: float = 2.5,
    x_min_default: float = 0.2,
    key_x_min: float = 0.6,
) -> tuple[FECSystem, str, str]:
    """Build exact steady-state FECSystem for any BiGG species model. Returns (sys, dist_rxn, key_met)."""
    from cobra.flux_analysis import pfba

    if model_id == "e_coli_core":
        s = build_ecoli_core_overflow(
            o2_uptake_cap=12.0,
            atpm_shock_frac=shock_frac,
            substrate_elasticity=sub_elasticity,
            base_model=base_model,
            reference_fluxes=reference_fluxes,
        )
        return s, "ATPM", "atp_c"

    m = load_bigg_model(model_id) if base_model is None else load_cobra_model(base_model)
    if reference_fluxes is None:
        sol = pfba(m)
        if sol.status != "optimal":
            raise RuntimeError(f"pFBA failed on {model_id}: {sol.status}")
        v_map = {r.id: float(sol.fluxes[r.id]) for r in m.reactions}
    else:
        v_map = dict(reference_fluxes)

    dist_rid = _pick_disturbance_reaction(m, v_map)
    # Build safely: exclude any cytosolic metabolite that touches an active exchange reaction
    active_ex = [r for r in m.reactions if (getattr(r, "boundary", False) or r.id.startswith("EX_")) and abs(v_map.get(r.id, 0.0)) > flux_tol]
    ex_mets = {met.id for r in active_ex for met in r.metabolites}
    buffered = EXTENDED_BUFFERED | ex_mets

    sys_obj = from_cobra(
        m,
        name=f"{model_id} (shock+{shock_frac*100:.0f}%)",
        disturbance_reactions=(dist_rid,),
        disturbance_step=shock_frac,
        reference_fluxes=v_map,
        flux_tol=flux_tol,
        compartments=("c",),
        buffered_metabolites=buffered,
        substrate_elasticity=sub_elasticity,
        u_max_default=u_max_default,
        x_min_default=x_min_default,
        propagate_exchange_caps=False,
    )
    key_met = _pick_key_metabolite(sys_obj)
    ki = sys_obj.metadata["state_index"][key_met]
    sys_obj.x_min[ki] = float(key_x_min)
    return sys_obj, dist_rid, key_met


def apply_gotenzymes2_to_species(
    sys_obj: FECSystem,
    model_id: str,
    *,
    default_x_mM: float | None = None,
    max_kcat_s1: float | None = None,
) -> tuple[FECSystem, dict[str, Any]]:
    """Apply GotEnzymes2 median Km and Park/Bennett curated concentrations to a species FECSystem.

    Note: Dual-track FEC-MPC uses ``km_mM`` only to compute decoupled Michaelis-Menten
    substrate elasticities ``1 / (1 + x / Km)``; ``kcat_s1`` is not used in ``HA`` or
    ``u_max``. Pass ``max_kcat_s1`` (opt-in, default ``None``) to exclude rows whose
    predicted ``kcat_s1`` exceeds a physical ceiling (e.g. ``1e4`` s^-1 to guard against
    GotEnzymes2 outliers such as ``STM_v1_0`` ``TKT2`` at ``104,000 s^-1``) before
    aggregating median ``km_mM``.

    Only active substrate entries (where ``sys_obj.HA[j, i] > 0``) are updated,
    preserving the exact steady-state residual and leaving all membrane/respiratory
    ``u_max`` caps untouched. Uncovered metabolites default to the dynamic domain median
    from ``metabolite_conc_curated.csv``.
    """
    import pandas as pd

    if max_kcat_s1 is not None and float(max_kcat_s1) <= 0.0:
        raise ValueError(f"max_kcat_s1 must be positive when set; got {max_kcat_s1!r}")

    conc_org = SPECIES_CONC_ORGANISM.get(model_id, "ecoli")
    conc_map = load_curated_concentrations(conc_org, include_base_ids=True)
    fallback_x = (
        float(default_x_mM)
        if default_x_mM is not None
        else load_domain_median_concentration(conc_org)
    )
    df_ge = load_gotenzymes2_kinetics(model_id)

    rxn_idx = sys_obj.metadata.get("flux_index") or {
        r: j for j, r in enumerate(sys_obj.flux_names)
    }
    met_idx = sys_obj.metadata.get("state_index") or {
        m: i for i, m in enumerate(sys_obj.state_names)
    }
    n_total_sub_pairs = int(np.count_nonzero(sys_obj.HA > 0.0))

    rows: list[dict[str, Any]] = []
    applied_eps: list[float] = []
    n_curated = 0
    n_filtered_kcat_outliers = 0

    if not df_ge.empty and "km_mM" in df_ge.columns:
        valid = df_ge[pd.to_numeric(df_ge["km_mM"], errors="coerce") > 0.0].copy()
        valid["km_mM"] = valid["km_mM"].astype(float)
        if max_kcat_s1 is not None and "kcat_s1" in valid.columns and not valid.empty:
            kcat_vals = pd.to_numeric(valid["kcat_s1"], errors="coerce")
            outlier_mask = kcat_vals.notna() & (kcat_vals > float(max_kcat_s1))
            n_filtered_kcat_outliers = int(outlier_mask.sum())
            valid = valid[~outlier_mask].copy()
        if not valid.empty:
            grouped = (
                valid.groupby(["reaction_id", "substrate_id"], as_index=False)["km_mM"]
                .median()
            )
            seen_pairs: set[tuple[str, str]] = set()
            for _, row in grouped.iterrows():
                rid = str(row["reaction_id"]).strip()
                if rid not in rxn_idx:
                    continue
                raw_sub = str(row["substrate_id"]).strip()
                if raw_sub in met_idx:
                    sub_id = raw_sub
                else:
                    cand = f"{strip_compartment(raw_sub)}_c"
                    if cand in met_idx:
                        sub_id = cand
                    else:
                        continue
                j, i = rxn_idx[rid], met_idx[sub_id]
                if sys_obj.HA[j, i] <= 0.0:
                    continue
                if (rid, sub_id) in seen_pairs:
                    continue
                seen_pairs.add((rid, sub_id))

                km_med = float(row["km_mM"])
                base_sub = strip_compartment(sub_id)
                is_curated = (
                    sub_id in conc_map
                    or f"{base_sub}_c" in conc_map
                    or base_sub in conc_map
                )
                x_val = lookup_concentration(sub_id, conc_map, default=fallback_x)
                if is_curated:
                    n_curated += 1
                eps = float(michaelis_menten_elasticity(x_val / km_med))
                applied_eps.append(eps)
                rows.append(
                    {
                        "reaction_id": rid,
                        "substrate_id": sub_id,
                        "km_mM": km_med,
                        "x_mM": x_val,
                    }
                )

    new_sys = apply_kinetic_table(sys_obj, rows, default_x_mM=fallback_x)
    n_applied = len(rows)
    meta_stats: dict[str, Any] = {
        "n_applied_pairs": n_applied,
        "n_total_substrate_pairs": n_total_sub_pairs,
        "coverage_frac": float(n_applied / n_total_sub_pairs) if n_total_sub_pairs > 0 else 0.0,
        "mean_eps": float(np.mean(applied_eps)) if applied_eps else 1.0,
        "conc_organism": conc_org,
        "fallback_x_mM": float(fallback_x),
        "frac_curated_conc": float(n_curated / n_applied) if n_applied > 0 else 0.0,
        "n_filtered_kcat_outliers": n_filtered_kcat_outliers,
        "max_kcat_s1": float(max_kcat_s1) if max_kcat_s1 is not None else None,
    }
    return new_sys, meta_stats


def build_rich_reference_fluxes(model: Any, n_samples: int = 8, seed: int = 42) -> dict[str, float]:
    """Blend optimal pFBA with diverse feasible uptake modes to activate 300-1,000 real reactions."""
    from cobra.flux_analysis import pfba

    rng = np.random.default_rng(seed)
    m0 = load_cobra_model(model)
    sol0 = pfba(m0)
    if sol0.status != "optimal":
        raise RuntimeError(f"Base pFBA failed on {model.id}")
    acc = np.array([float(sol0.fluxes[r.id]) for r in m0.reactions], dtype=float)
    n_ok = 1

    # Open secondary uptake exchanges slightly to recruit peripheral real pathways
    uptakes = [r for r in m0.reactions if getattr(r, "boundary", False) and r.id.startswith("EX_") and r.upper_bound > 0]
    for _ in range(n_samples):
        mt = load_cobra_model(m0)
        pick_idx = rng.choice(len(uptakes), size=min(12, len(uptakes)), replace=False)
        for idx in pick_idx:
            rid = uptakes[int(idx)].id
            mt.reactions.get_by_id(rid).lower_bound = -0.3
        try:
            st = pfba(mt)
            if st.status == "optimal":
                acc += np.array([float(st.fluxes[r.id]) for r in m0.reactions], dtype=float)
                n_ok += 1
        except Exception:
            continue
    mean_v = acc / n_ok
    return {r.id: float(mean_v[i]) for i, r in enumerate(m0.reactions)}


def download_and_audit_bigg_catalog(model_ids: list[str] | None = None) -> list[dict[str, Any]]:
    ids = model_ids or list(BIGG_SPECIES_CATALOG.keys())
    requests = _import_requests()
    session = requests.Session()
    session.headers.update({"User-Agent": USER_AGENT})
    rows: list[dict[str, Any]] = []
    for mid in ids:
        t0 = time.perf_counter()
        meta = BIGG_SPECIES_CATALOG[mid]
        try:
            model = load_bigg_model(mid, session)
            sys_obj, dist_rid, key_met = build_species_fec_system(mid, base_model=model)
            row = {
                "model_id": mid,
                "species": meta["species"],
                "domain": meta["domain"],
                "total_rxns": len(model.reactions),
                "total_mets": len(model.metabolites),
                "nx": sys_obj.nx,
                "nv": sys_obj.nv,
                "nu": sys_obj.nu,
                "disturbance_rxn": dist_rid,
                "key_met": key_met,
                "ss_residual": float(sys_obj.metadata["steady_state_residual"]),
                "feasible": True,
                "error": "",
                "elapsed_sec": round(time.perf_counter() - t0, 2),
            }
            print(f"  [OK] {mid:12s} | rxns={row['total_rxns']:4d} | active(nx={row['nx']:3d}, nv={row['nv']:3d}) | dist={dist_rid:10s} | key={key_met:8s} | ss={row['ss_residual']:.1e}", flush=True)
        except Exception as exc:
            row = {"model_id": mid, "species": meta["species"], "domain": meta["domain"], "feasible": False, "error": str(exc)[:180], "elapsed_sec": round(time.perf_counter() - t0, 2)}
            print(f"  [FAIL] {mid:12s} | {row['error']}", flush=True)
        rows.append(row)
    out_path = _catalog_out_path()
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(rows, indent=2), encoding="utf-8")
    return rows


if __name__ == "__main__":
    audit = download_and_audit_bigg_catalog()
    ok = sum(1 for r in audit if r["feasible"])
    print(f"\n[Catalog] Verified {ok}/{len(audit)} BiGG species -> {CATALOG_OUT}")
