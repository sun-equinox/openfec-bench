"""Three-generation benchmark bridge: COBRApy pFBA vs COBRA-k vs OpenFEC-MPC (Step 3)."""

from __future__ import annotations

import dataclasses
import importlib.util
import json
import logging
import os
import shutil
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from scipy.optimize import linprog

from .cobra_adapter import (
    DEFAULT_BUFFERED_METABOLITES,
    build_ecoli_core_overflow,
    from_cobra,
    load_cobra_model,
    solve_cobra_pfba_baseline,
)
from .core import simulate_fec
from .external_data import (
    DATA_DIR_HINT,
    ICH360_COBRAK_JSON,
    ICH360_KINETICS_CSV,
    ICH360_MODEL_JSON,
    load_curated_concentrations,
    load_domain_median_concentration,
    load_ich360_kinetics,
    lookup_concentration,
    resolve_data_dir,
)
from .kinetics import apply_kinetic_table, michaelis_menten_elasticity

logger = logging.getLogger(__name__)
_WARNED_MISSING_IPOPT = False

ROOT = Path(__file__).resolve().parent.parent
DEFAULT_KINETICS_CSV = ROOT / "results" / "track2" / "ecoli_core_catpred_kinetics.csv"
ICH360_VA_JSON = resolve_data_dir() / "external" / "ich360_variability_dict.json"
ECOLI_CORE_DRG0_JSON = resolve_data_dir() / "external" / "ecoli_core_drg0.json"
ECOLI_CORE_VA_JSON = resolve_data_dir() / "external" / "ecoli_core_variability_dict.json"


def _resolve_ext_json(default_path: Path, path: Path | None) -> Path:
    if path is not None:
        return Path(path)
    if os.environ.get("OPENFEC_DATA_DIR", "").strip():
        return resolve_data_dir() / "external" / default_path.name
    return default_path

_ECOLI_CORE_COBRAK_CACHE: dict[str, Any] = {}
_DEFAULT_KINETIC_IGNORED = ("co2_c", "co2_e", "h2o_c", "h2o_e", "h_c", "h_e", "pi_c", "pi_e")
_FIXED_ACTIVITY_METS = frozenset({"h_c", "h2o_c", "h_e", "h2o_e"})
_DEFAULT_LOG_MIN_CONC = float(np.log(1e-6))
_DEFAULT_LOG_MAX_CYTO = float(np.log(0.1))
_DEFAULT_LOG_MAX_EXTRA = float(np.log(0.2))


def load_ecoli_core_drg0(path: Path | None = None) -> dict[str, Any]:
    """Load cached e_coli_core thermodynamic payload (dG0, conc_ranges, R, T)."""
    target = _resolve_ext_json(ECOLI_CORE_DRG0_JSON, path)
    key = f"drg0|{target}"
    if key in _ECOLI_CORE_COBRAK_CACHE:
        return _ECOLI_CORE_COBRAK_CACHE[key]
    if not target.exists():
        return {}
    payload = json.loads(target.read_text(encoding="utf-8"))
    _ECOLI_CORE_COBRAK_CACHE[key] = payload
    return payload


def load_ecoli_core_variability_dict(
    path: Path | None = None,
) -> dict[str, tuple[float, float]] | None:
    """Load precomputed e_coli_core COBRA-k FVA/concentration variability_dict."""
    target = _resolve_ext_json(ECOLI_CORE_VA_JSON, path)
    key = f"va|{target}"
    if key in _ECOLI_CORE_COBRAK_CACHE:
        return _ECOLI_CORE_COBRAK_CACHE[key]
    if not target.exists():
        return None
    raw = json.loads(target.read_text(encoding="utf-8"))
    va = {str(k): (float(v[0]), float(v[1])) for k, v in raw.items()}
    _ECOLI_CORE_COBRAK_CACHE[key] = va
    return va

_ICH360_BUFFERED = frozenset(
    set(DEFAULT_BUFFERED_METABOLITES)
    | {
        "h_p", "h2o_p", "o2_p", "co2_p", "pi_p", "nh4_p",
        "h_e", "h2o_e", "o2_e", "co2_e", "pi_e", "nh4_e",
        "na1_c", "k_c", "cl_c", "ca2_c", "mg2_c", "fe2_c", "fe3_c",
        "mn2_c", "zn2_c", "cu2_c", "ppi_c", "so4_c", "h2o2_c", "hco3_c",
    }
)


def has_native_cobrak() -> bool:
    return importlib.util.find_spec("cobrak") is not None


def has_native_ipopt() -> bool:
    if shutil.which("ipopt") is not None:
        return True
    try:
        from pyomo.environ import SolverFactory

        return bool(SolverFactory("ipopt").available(exception_flag=False))
    except Exception:
        return False


def _load_ecoli_enzyme_params(kinetics_csv: Path | None = None) -> tuple[dict[str, dict[str, float]], list[dict[str, Any]]]:
    """Load CatPred kinetics CSV into (per_rxn_params, apply_kinetic_table_rows)."""
    path = kinetics_csv or DEFAULT_KINETICS_CSV
    if not path.exists():
        return {}, []
    df = pd.read_csv(path)
    df_p = df[df["is_primary"].fillna(True).astype(bool)].copy()
    per_rxn: dict[str, dict[str, float]] = {}
    rows: list[dict[str, Any]] = []
    for rid, g in df_p.groupby("reaction_id"):
        rid_s = str(rid)
        if bool(g["is_membrane_or_cap"].iloc[0]):
            continue
        kcat_s1 = float(g["kcat_s1"].dropna().mean()) if g["kcat_s1"].notna().any() else 50.0
        mw_kda = float(g["mw_kda"].dropna().mean()) if g["mw_kda"].notna().any() else 45.0
        per_rxn[rid_s] = {
            "kcat_s1": max(0.1, kcat_s1),
            "kcat_h1": max(0.1, kcat_s1) * 3600.0,  # COBRA-k native unit: h^-1
            "mw_kda": max(5.0, mw_kda),
        }
        for _, r in g.iterrows():
            if pd.notna(r.get("km_mM")) and pd.notna(r.get("substrate_id")):
                rows.append(
                    {
                        "reaction_id": rid_s,
                        "substrate_id": str(r["substrate_id"]),
                        "x_mM": float(r["x_mM_phys"]) if pd.notna(r.get("x_mM_phys")) else 1.0,
                        "km_mM": float(r["km_mM"]),
                    }
                )
    return per_rxn, rows


def _solve_ec_lp_scipy(
    model: Any,
    per_rxn: dict[str, dict[str, float]],
    *,
    e_pool_g_gdw: float = 0.25,
    sat_factors: dict[str, float] | None = None,
    objective_id: str = "Biomass_Ecoli_core",
    ackr_id: str = "ACKr",
    o2_id: str = "EX_o2_e",
    per_rxn_dir: dict[tuple[str, str], dict[str, float]] | None = None,
    sat_factors_dir: dict[tuple[str, str], float] | None = None,
) -> dict[str, Any]:
    """Solve sMOMENT/COBRA-k-style enzyme-constrained FBA via SciPy HiGHS LP.

    Enzyme constraint: sum_j (MW_j / (kcat_h1_j * sat_j)) * (v_j^+ + v_j^-) <= e_pool_g_gdw
    Units: MW in kDa (= g/mmol), kcat in h^-1, v in mmol/gDW/h -> g_enzyme / gDW.
    """
    rxns = list(model.reactions)
    mets = list(model.metabolites)
    n_r, n_m = len(rxns), len(mets)
    met_idx = {m.id: i for i, m in enumerate(mets)}

    # Split every reaction into irreversible forward/reverse fluxes: [v+, v-]
    A_eq = np.zeros((n_m, 2 * n_r), dtype=float)
    bounds_fwd: list[tuple[float, float]] = []
    bounds_rev: list[tuple[float, float]] = []
    c = np.zeros(2 * n_r, dtype=float)
    e_row = np.zeros(2 * n_r, dtype=float)

    for j, r in enumerate(rxns):
        for m, coeff in r.metabolites.items():
            A_eq[met_idx[m.id], j] = float(coeff)
            A_eq[met_idx[m.id], n_r + j] = -float(coeff)
        lb, ub = float(r.lower_bound), float(r.upper_bound)
        bounds_fwd.append((max(0.0, lb), max(0.0, ub)))
        bounds_rev.append((max(0.0, -ub), max(0.0, -lb)))
        if r.id == objective_id:
            c[j] = -1.0
        for col_idx, d_tag in ((j, "fw"), (n_r + j, "bw")):
            ep = None
            if per_rxn_dir is not None:
                ep = per_rxn_dir.get((r.id, d_tag)) or per_rxn_dir.get((r.id, "fw"))
            elif r.id in per_rxn:
                ep = per_rxn[r.id]
            if ep is not None:
                if sat_factors_dir is not None:
                    sat = float(sat_factors_dir.get((r.id, d_tag), sat_factors_dir.get((r.id, "fw"), 1.0)))
                elif sat_factors is not None:
                    sat = float(sat_factors.get(r.id, 1.0))
                else:
                    sat = 1.0
                e_row[col_idx] = ep["mw_kda"] / max(ep["kcat_h1"] * max(sat, 0.05), 1e-3)

    bounds = bounds_fwd + bounds_rev
    A_ub = e_row[None, :]
    b_ub = np.array([float(e_pool_g_gdw)], dtype=float)
    res = linprog(c=c, A_ub=A_ub, b_ub=b_ub, A_eq=A_eq, b_eq=np.zeros(n_m), bounds=bounds, method="highs")
    if not res.success:
        return {
            "status": "infeasible",
            "biomass": float("nan"),
            "ackr": float("nan"),
            "o2": float("nan"),
            "e_pool_used": float("nan"),
            "e_pool_frac": float("nan"),
        }
    x = res.x
    v_net = {r.id: float(x[j] - x[n_r + j]) for j, r in enumerate(rxns)}
    e_used = float(e_row @ x)
    return {
        "status": "optimal",
        "biomass": v_net.get(objective_id, 0.0),
        "ackr": abs(v_net.get(ackr_id, 0.0)),
        "o2": abs(v_net.get(o2_id, 0.0)),
        "e_pool_used": e_used,
        "e_pool_frac": e_used / max(e_pool_g_gdw, 1e-9),
        "fluxes": v_net,
    }


def _extract_cobrak_ackr(sol: dict[str, Any], ackr_fw: str, ackr_bw: str | None = None) -> float:
    v_fw = float(sol.get(ackr_fw, 0.0)) if ackr_fw in sol else 0.0
    v_bw = float(sol.get(ackr_bw, 0.0)) if (ackr_bw and ackr_bw in sol) else 0.0
    if ackr_fw not in sol and not (ackr_bw and ackr_bw in sol):
        return float("nan")
    return abs(v_fw - v_bw)


def _run_native_cobrak_lp_and_nlp(
    ck_model: Any,
    *,
    objective_id: str,
    ackr_fw: str,
    ackr_bw: str | None,
    e_pool_g_gdw: float,
    variability_dict: dict[str, tuple[float, float]] | None = None,
    errors_out: list[str] | None = None,
) -> dict[str, Any] | None:
    """Run native COBRA-k enzyme LP and true nonlinear NLP (with_kappa=True, with_gamma if dG0)."""
    from cobrak.lps import perform_lp_optimization
    from cobrak.standard_solvers import GLPK, HIGHS

    lp_opt = None
    used_lp_solver = None
    lp_errors: list[str] = []
    for lp_solver in (HIGHS, GLPK):
        try:
            cand = perform_lp_optimization(
                cobrak_model=ck_model,
                objective_target=objective_id,
                objective_sense=+1,
                with_enzyme_constraints=True,
                with_thermodynamic_constraints=False,
                solver=lp_solver,
            )
            if cand and cand.get("all_ok", True) and objective_id in cand:
                lp_opt = cand
                used_lp_solver = lp_solver
                break
            lp_errors.append(f"LP({lp_solver}): no feasible solution")
        except Exception as exc:
            lp_errors.append(f"LP({lp_solver}): {type(exc).__name__}: {exc}")
            continue
    if lp_opt is None:
        if errors_out is not None:
            errors_out.extend(lp_errors)
        return None

    global _WARNED_MISSING_IPOPT
    lp_bio = float(lp_opt.get(objective_id, float("nan")))
    nlp_bio = float("nan")
    nlp_errors: list[str] = []
    ipopt_ok = has_native_ipopt()
    nlp_status = "ipopt_unavailable" if not ipopt_ok else "not_run"
    if not ipopt_ok:
        nlp_errors.append("ipopt solver unavailable")
        if not _WARNED_MISSING_IPOPT:
            _WARNED_MISSING_IPOPT = True
            logger.warning(
                "COBRA-k is installed, but the external IPOPT solver binary is unavailable; "
                "falling back to COBRA-k native LP only. For full nonlinear NLP+Thermo solves, "
                "install IPOPT via conda-forge (e.g. "
                "`micromamba create -n openfec -c conda-forge python=3.11 ipopt=3.14.20`)."
            )
    backend_tag = "cobrak_native_lp"
    best_sol = lp_opt

    if np.isfinite(lp_bio) and lp_bio > 1e-6 and ipopt_ok:
        from cobrak.dataclasses import Solver
        from cobrak.nlps import perform_nlp_irreversible_optimization_with_active_reacs_only

        # Tuned COBRA-k options (matching IPOPT_MA57) for open-source MUMPS 5.8.2
        ipopt_solver = Solver(
            name="ipopt",
            solver_options={
                "max_iter": 4000,
                "halt_on_ampl_error": "yes",
                "mu_strategy": "adaptive",
                "corrector_type": "primal-dual",
                "nlp_scaling_method": "none",
                "tol": 1e-6,
                "acceptable_tol": 1e-5,
                "acceptable_constr_viol_tol": 1e-4,
                "print_level": 0,
            },
        )

        has_dg0 = any(getattr(r, "dG0", None) is not None for r in ck_model.reactions.values())
        gamma_attempts = (True, False) if has_dg0 else (False,)
        if variability_dict is not None:
            base_v_dict: dict[str, tuple[float, float]] = {
                k: (float(v[0]), float(v[1])) for k, v in variability_dict.items()
            }
            for r_id, rxn in ck_model.reactions.items():
                r_min = float(getattr(rxn, "min_flux", 0.0) or 0.0)
                r_max_raw = getattr(rxn, "max_flux", None)
                if r_id in base_v_dict:
                    lo, hi = base_v_dict[r_id]
                    r_max = float(r_max_raw) if r_max_raw is not None else hi
                    new_lo = max(lo, r_min)
                    new_hi = min(hi, r_max)
                    if new_lo > new_hi:
                        new_lo, new_hi = r_min, max(r_min, r_max)
                    base_v_dict[r_id] = (new_lo, new_hi)
                else:
                    r_max = float(r_max_raw) if r_max_raw is not None else max(r_min, 1000.0)
                    base_v_dict[r_id] = (r_min, max(r_min, r_max))
            for m_id, met in getattr(ck_model, "metabolites", {}).items():
                m_lo = getattr(met, "log_min_conc", None)
                m_hi = getattr(met, "log_max_conc", None)
                if m_lo is not None and m_hi is not None:
                    xk = f"x_{m_id}"
                    if xk in base_v_dict:
                        vlo, vhi = base_v_dict[xk]
                        nlo, nhi = max(vlo, float(m_lo)), min(vhi, float(m_hi))
                        base_v_dict[xk] = (nlo, nhi) if nlo <= nhi else (float(m_lo), float(m_hi))
                    else:
                        base_v_dict[xk] = (float(m_lo), float(m_hi))
            enzymes_map = getattr(ck_model, "enzymes", None) or {}
            if enzymes_map and e_pool_g_gdw > 0.0:
                for r_id, rxn in ck_model.reactions.items():
                    erd = getattr(rxn, "enzyme_reaction_data", None)
                    if erd is None:
                        continue
                    for eid in getattr(erd, "identifiers", None) or ():
                        enz = enzymes_map.get(eid)
                        mw = float(getattr(enz, "molecular_weight", 0.0) or 0.0) if enz is not None else 0.0
                        if mw > 0.0:
                            ek = f"enzyme_{eid}_of_{r_id}"
                            e_max = float(e_pool_g_gdw) / mw
                            if ek in base_v_dict:
                                base_v_dict[ek] = (max(0.0, base_v_dict[ek][0]), e_max)
                            else:
                                base_v_dict[ek] = (0.0, e_max)
        else:
            base_v_dict = {}
            for r_id, val in lp_opt.items():
                if r_id not in ck_model.reactions:
                    continue
                rxn = ck_model.reactions[r_id]
                r_min = float(getattr(rxn, "min_flux", 0.0) or 0.0)
                r_max_raw = getattr(rxn, "max_flux", None)
                r_max = float(r_max_raw) if r_max_raw is not None else max(1.0, abs(float(val)) * 2.0)
                hi = min(r_max, max(r_min, abs(float(val)) * 2.0, 1.0)) if r_max >= r_min else r_max
                base_v_dict[r_id] = (r_min, max(r_min, hi))
            for m_id, met in ck_model.metabolites.items():
                lo = getattr(met, "log_min_conc", None)
                hi = getattr(met, "log_max_conc", None)
                if lo is not None and hi is not None:
                    base_v_dict[f"x_{m_id}"] = (float(lo), float(hi))
                else:
                    base_v_dict[f"x_{m_id}"] = (-13.8, -2.3)

        nlp_status = "failed"
        for use_gamma in gamma_attempts:
            seed_opt = lp_opt
            if use_gamma and used_lp_solver is not None:
                try:
                    t_opt = perform_lp_optimization(
                        cobrak_model=ck_model,
                        objective_target=objective_id,
                        objective_sense=+1,
                        with_enzyme_constraints=True,
                        with_thermodynamic_constraints=True,
                        solver=used_lp_solver,
                    )
                    if t_opt and t_opt.get("all_ok", True) and float(t_opt.get(objective_id, 0.0)) > 1e-6:
                        seed_opt = t_opt
                except Exception as exc:
                    nlp_errors.append(f"thermo_seed_LP: {type(exc).__name__}: {exc}")
            try:
                nlp_opt = perform_nlp_irreversible_optimization_with_active_reacs_only(
                    cobrak_model=ck_model,
                    objective_target=objective_id,
                    objective_sense=+1,
                    optimization_dict=seed_opt,
                    variability_dict=base_v_dict,
                    with_kappa=True,
                    with_gamma=use_gamma,
                    solver=ipopt_solver,
                )
                val = float(nlp_opt.get(objective_id, float("nan"))) if nlp_opt else float("nan")
                if nlp_opt and nlp_opt.get("all_ok", True) and np.isfinite(val) and val > 1e-6:
                    if val > lp_bio + 1e-4:
                        nlp_status = "bound_violation_rejected"
                        nlp_errors.append(f"NLP(gamma={use_gamma}): biomass {val:.4f} > LP {lp_bio:.4f}")
                        continue
                    nlp_bio = val
                    nlp_status = "optimal_kappa_gamma" if use_gamma else "optimal_kappa"
                    backend_tag = "cobrak_native_nlp"
                    best_sol = nlp_opt
                    break
                nlp_errors.append(f"NLP(gamma={use_gamma}): non-optimal or zero biomass")
            except Exception as exc:
                nlp_errors.append(f"NLP(gamma={use_gamma}): {type(exc).__name__}: {exc}")
                continue

    prot_used = float(best_sol.get("prot_pool_delivery", float("nan")))
    e_frac = prot_used / max(float(e_pool_g_gdw), 1e-9) if np.isfinite(prot_used) else float("nan")
    return {
        "backend": backend_tag,
        "status": "optimal",
        "lp_biomass": lp_bio,
        "nlp_biomass": nlp_bio,
        "nlp_status": nlp_status,
        "fallback_reason": "" if backend_tag == "cobrak_native_nlp" else "; ".join(nlp_errors),
        "biomass": nlp_bio if (np.isfinite(nlp_bio) and nlp_bio > 0.0) else lp_bio,
        "ackr": _extract_cobrak_ackr(best_sol, ackr_fw, ackr_bw),
        "e_pool_frac": e_frac,
    }


def build_ecoli_core_cobrak_payload(
    model: Any,
    per_rxn: dict[str, dict[str, float]],
    fec_rows: list[dict[str, Any]],
    *,
    e_pool_g_gdw: float = 0.25,
    dg0_by_rxn: dict[str, float] | None = None,
    dg0_data: dict[str, Any] | None = None,
) -> dict[str, Any]:
    """Build a native COBRA-k model payload for e_coli_core with _fw/_bw splits and dG0."""
    thermo = dg0_data if dg0_data is not None else load_ecoli_core_drg0()
    r_const = float(thermo.get("R", 0.008314))
    t_kelvin = float(thermo.get("T", 298.15))
    ignored = list(thermo.get("kinetic_ignored_metabolites", _DEFAULT_KINETIC_IGNORED))
    ignored_set = set(ignored)
    conc_ranges = thermo.get("conc_ranges", {})

    split_dg0: dict[str, float] = {}
    if dg0_by_rxn is not None:
        for k, val in dg0_by_rxn.items():
            if val is None:
                continue
            fval = float(val)
            if k.endswith(("_fw", "_bw")):
                split_dg0[k] = fval
            else:
                split_dg0[f"{k}_fw"] = fval
                split_dg0[f"{k}_bw"] = -fval
    elif thermo.get("dG0_by_split_rxn"):
        split_dg0 = {str(k): float(v) for k, v in thermo["dG0_by_split_rxn"].items() if v is not None}
    elif thermo.get("dG0_by_base_rxn"):
        for k, v in thermo["dG0_by_base_rxn"].items():
            if v is not None:
                split_dg0[f"{k}_fw"] = float(v)
                split_dg0[f"{k}_bw"] = -float(v)
    split_unc = thermo.get("dG0_uncertainty_by_split_rxn", {})

    metabolites: dict[str, dict[str, Any]] = {}
    for m in model.metabolites:
        if m.id in conc_ranges:
            lo, hi = float(conc_ranges[m.id][0]), float(conc_ranges[m.id][1])
        elif m.id in _FIXED_ACTIVITY_METS:
            lo, hi = 0.0, 0.0
        elif m.id.endswith("_e"):
            lo, hi = _DEFAULT_LOG_MIN_CONC, _DEFAULT_LOG_MAX_EXTRA
        else:
            lo, hi = _DEFAULT_LOG_MIN_CONC, _DEFAULT_LOG_MAX_CYTO
        metabolites[m.id] = {"name": m.name, "log_min_conc": lo, "log_max_conc": hi}

    enzymes: dict[str, dict[str, Any]] = {}
    reactions: dict[str, dict[str, Any]] = {}
    km_by_rxn: dict[str, dict[str, float]] = {}
    for row in fec_rows:
        km_by_rxn.setdefault(row["reaction_id"], {})[row["substrate_id"]] = float(row["km_mM"]) * 1e-3  # M

    for r in model.reactions:
        stoich = {m.id: float(c) for m, c in r.metabolites.items()}
        lb, ub = float(r.lower_bound), float(r.upper_bound)
        erd_fwd: dict[str, Any] | None = None
        erd_bw: dict[str, Any] | None = None
        if r.id in per_rxn:
            eid = f"E_{r.id}"
            enzymes[eid] = {"molecular_weight": float(per_rxn[r.id]["mw_kda"]), "name": eid}
            raw_kms = km_by_rxn.get(r.id, {})
            fwd_subs = {mid for mid, coeff in stoich.items() if coeff < 0.0 and mid not in ignored_set}
            bw_subs = {mid for mid, coeff in stoich.items() if coeff > 0.0 and mid not in ignored_set}
            # Map Km entries strictly to actual non-ignored substrates in each direction.
            erd_fwd = {
                "identifiers": [eid],
                "k_cat": float(per_rxn[r.id]["kcat_h1"]),
                "k_ms": {mid: km for mid, km in raw_kms.items() if mid in fwd_subs},
            }
            erd_bw = {
                "identifiers": [eid],
                "k_cat": float(per_rxn[r.id]["kcat_h1"]),
                "k_ms": {mid: km for mid, km in raw_kms.items() if mid in bw_subs},
            }
        if ub > 0.0 or lb >= 0.0:
            fw_id = f"{r.id}_fw"
            reactions[fw_id] = {
                "stoichiometries": stoich,
                "min_flux": max(0.0, lb),
                "max_flux": max(0.0, ub),
                "dG0": split_dg0.get(fw_id),
                "dG0_uncertainty": split_unc.get(fw_id),
                "enzyme_reaction_data": erd_fwd,
            }
        if lb < 0.0:
            bw_id = f"{r.id}_bw"
            reactions[bw_id] = {
                "stoichiometries": {mid: -val for mid, val in stoich.items()},
                "min_flux": max(0.0, -ub),
                "max_flux": max(0.0, -lb),
                "dG0": split_dg0.get(bw_id),
                "dG0_uncertainty": split_unc.get(bw_id),
                "enzyme_reaction_data": erd_bw,
            }

    return {
        "metabolites": metabolites,
        "reactions": reactions,
        "enzymes": enzymes,
        "max_prot_pool": float(e_pool_g_gdw),
        "R": r_const,
        "T": t_kelvin,
        "kinetic_ignored_metabolites": ignored,
        "fwd_suffix": "_fw",
        "rev_suffix": "_bw",
        "max_conc_sum": 0.4,
        "conc_sum_ignore_prefixes": ["h2o_", "h_"],
        "conc_sum_include_suffixes": ["_c"],
    }


def _solve_cobrak_native_or_fallback(
    model: Any,
    per_rxn: dict[str, dict[str, float]],
    fec_rows: list[dict[str, Any]],
    *,
    e_pool_g_gdw: float = 0.25,
    dg0_by_rxn: dict[str, float] | None = None,
    dg0_data: dict[str, Any] | None = None,
    variability_dict: dict[str, tuple[float, float]] | None = None,
) -> dict[str, Any]:
    """Run native COBRA-k LP + nonlinear NLP if installed; otherwise SciPy fixed-saturation LP proxy."""
    fallback_reasons: list[str] = []
    if has_native_cobrak():
        try:
            from cobrak.dataclasses import Enzyme, EnzymeReactionData, Metabolite, Model, Reaction

            payload = build_ecoli_core_cobrak_payload(
                model,
                per_rxn,
                fec_rows,
                e_pool_g_gdw=e_pool_g_gdw,
                dg0_by_rxn=dg0_by_rxn,
                dg0_data=dg0_data,
            )
            mets = {
                mid: Metabolite(
                    name=mdata["name"],
                    log_min_conc=mdata["log_min_conc"],
                    log_max_conc=mdata["log_max_conc"],
                )
                for mid, mdata in payload["metabolites"].items()
            }
            enzymes = {
                eid: Enzyme(molecular_weight=edata["molecular_weight"], name=edata["name"])
                for eid, edata in payload["enzymes"].items()
            }
            reactions: dict[str, Reaction] = {}
            for rid, rdata in payload["reactions"].items():
                erd_raw = rdata["enzyme_reaction_data"]
                erd_obj = (
                    EnzymeReactionData(
                        identifiers=erd_raw["identifiers"],
                        k_cat=erd_raw["k_cat"],
                        k_ms=erd_raw["k_ms"],
                    )
                    if erd_raw is not None
                    else None
                )
                reactions[rid] = Reaction(
                    stoichiometries=rdata["stoichiometries"],
                    min_flux=rdata["min_flux"],
                    max_flux=rdata["max_flux"],
                    dG0=rdata["dG0"],
                    dG0_uncertainty=rdata["dG0_uncertainty"],
                    enzyme_reaction_data=erd_obj,
                )
            ck_model = Model(
                metabolites=mets,
                reactions=reactions,
                enzymes=enzymes,
                max_prot_pool=payload["max_prot_pool"],
                R=payload["R"],
                T=payload["T"],
                kinetic_ignored_metabolites=payload["kinetic_ignored_metabolites"],
                fwd_suffix=payload["fwd_suffix"],
                rev_suffix=payload["rev_suffix"],
                max_conc_sum=payload["max_conc_sum"],
                conc_sum_ignore_prefixes=payload["conc_sum_ignore_prefixes"],
                conc_sum_include_suffixes=payload["conc_sum_include_suffixes"],
            )
            va_dict = variability_dict if variability_dict is not None else load_ecoli_core_variability_dict()
            native_res = _run_native_cobrak_lp_and_nlp(
                ck_model,
                objective_id="Biomass_Ecoli_core_fw",
                ackr_fw="ACKr_fw",
                ackr_bw="ACKr_bw",
                e_pool_g_gdw=e_pool_g_gdw,
                variability_dict=va_dict,
                errors_out=fallback_reasons,
            )
            if native_res is not None:
                return native_res
        except Exception as exc:
            fallback_reasons.append(f"native_cobrak: {type(exc).__name__}: {exc}")
    else:
        fallback_reasons.append("cobrak package not installed")

    # Fixed-concentration Michaelis-Menten saturation LP proxy (not a nonlinear NLP):
    # kappa_j = clip(prod_i (x_i / (x_i + Km_ij)), 0.08, 1.0)
    sat_factors: dict[str, float] = {}
    by_rxn: dict[str, list[float]] = {}
    for row in fec_rows:
        x_val = float(row["x_mM"])
        km_val = float(row["km_mM"])
        by_rxn.setdefault(row["reaction_id"], []).append(x_val / (x_val + max(km_val, 1e-6)))
    for rid, vals in by_rxn.items():
        sat_factors[rid] = float(np.clip(np.prod(vals), 0.08, 1.0))

    eclp = _solve_ec_lp_scipy(model, per_rxn, e_pool_g_gdw=e_pool_g_gdw, sat_factors=None)
    ecmm = _solve_ec_lp_scipy(model, per_rxn, e_pool_g_gdw=e_pool_g_gdw, sat_factors=sat_factors)
    return {
        "backend": "scipy_ecmm_fallback",
        "eclp_status": eclp["status"],
        "eclp_biomass": eclp["biomass"],
        "eclp_ackr": eclp["ackr"],
        "lp_biomass": eclp["biomass"],
        # Reported under nlp_biomass for schema compatibility; nlp_status marks it as LP proxy.
        "nlp_biomass": ecmm["biomass"],
        "nlp_status": "scipy_ecmm_proxy" if ecmm["status"] == "optimal" else "infeasible",
        "fallback_reason": "; ".join(fallback_reasons),
        "status": ecmm["status"],
        "biomass": ecmm["biomass"],
        "ackr": ecmm["ackr"],
        "e_pool_frac": ecmm.get("e_pool_frac", float("nan")),
    }


def run_three_generation_point(
    o2_cap: float,
    atpm_shock_frac: float,
    *,
    R_scale: float = 11.6,
    e_pool_g_gdw: float = 0.25,
    dt: float = 0.025,
    t_init: float = -0.5,
    t_end: float = 3.0,
    T_horizon: float = 0.5,
    kinetics_csv: Path | None = None,
    ode_space: str = "linear",
) -> dict[str, Any]:
    """Compare Gen 1 (COBRApy pFBA) vs Gen 2 (COBRA-k ecLP/NLP) vs Gen 3 (FEC-MPC + CatPred)."""
    per_rxn, fec_rows = _load_ecoli_enzyme_params(kinetics_csv)

    # Gen 1: Static pFBA
    pfba_res = solve_cobra_pfba_baseline(o2_cap, atpm_shock_frac)

    # Gen 2: COBRA-k (post-shock operating point)
    m_post = load_cobra_model("textbook")
    m_post.reactions.EX_o2_e.lower_bound = -abs(float(o2_cap))
    m_post.reactions.EX_glc__D_e.lower_bound = -10.0
    m_post.reactions.ATPM.lower_bound = float(pfba_res["atpm_post"])
    ck_res = _solve_cobrak_native_or_fallback(m_post, per_rxn, fec_rows, e_pool_g_gdw=e_pool_g_gdw)

    # Gen 3: Dynamic FEC-MPC with identical CatPred kinetics
    sys_obj = build_ecoli_core_overflow(o2_uptake_cap=o2_cap, atpm_shock_frac=atpm_shock_frac)
    if fec_rows:
        sys_obj = apply_kinetic_table(sys_obj, fec_rows)
    mi = sys_obj.metadata["state_index"]
    q_diag = np.full(sys_obj.nx, 0.05, dtype=float)
    q_diag[mi["atp_c"]] = 1.0
    if "nadh_c" in mi:
        q_diag[mi["nadh_c"]] = 0.3
    fec_out = simulate_fec(
        sys_obj, Q=q_diag, R=np.full(sys_obj.nu, float(R_scale)),
        t_init=t_init, t_end=t_end, dt=dt, T_horizon=T_horizon, t_disturb=0.0,
        key_state_idx=mi["atp_c"], ode_space=ode_space,
    )
    fm = fec_out["metrics"]
    return {
        "o2_cap": float(o2_cap),
        "atpm_shock_frac": float(atpm_shock_frac),
        "R_scale": float(R_scale),
        "e_pool_g_gdw": float(e_pool_g_gdw),
        "pfba_post_status": pfba_res["post_status"],
        "pfba_biomass": float(pfba_res["post"].get("Biomass_Ecoli_core", float("nan"))),
        "pfba_ackr": abs(float(pfba_res["post"].get("ACKr", float("nan")))),
        "cobrak_backend": ck_res["backend"],
        "cobrak_status": ck_res["status"],
        "cobrak_lp_biomass": float(ck_res.get("lp_biomass", ck_res.get("eclp_biomass", float("nan")))),
        "cobrak_nlp_biomass": float(ck_res.get("nlp_biomass", float("nan"))),
        "cobrak_nlp_status": str(ck_res.get("nlp_status", "unknown")),
        "cobrak_fallback_reason": str(ck_res.get("fallback_reason", "")),
        "cobrak_biomass": float(ck_res["biomass"]),
        "cobrak_ackr": float(ck_res["ackr"]),
        "cobrak_e_pool_frac": float(ck_res.get("e_pool_frac", float("nan"))),
        "fec_converged": bool(fm["converged"]),
        "fec_atp_min": float(fm["key_state_min_post"]),
        "fec_atp_undershoot": float(1.0 - fm["key_state_min_post"]),
        "fec_control_effort": float(fm["control_effort"]),
        "fec_settling_time": float(fm["settling_time_2pct"]),
        "fec_max_slack": float(fm["max_slack"]),
    }


_ICH360_CACHE: dict[str, Any] = {}


def _load_ich360_bundle(
    *,
    model_json: Path | None = None,
    cobrak_json: Path | None = None,
    kinetics_csv: Path | None = None,
) -> dict[str, Any]:
    """Load and cache iCH360 COBRApy model, canonical max_prot_pool, kinetics, and E. coli concs."""
    m_path = _resolve_ext_json(ICH360_MODEL_JSON, model_json)
    ck_path = _resolve_ext_json(ICH360_COBRAK_JSON, cobrak_json)
    k_path = _resolve_ext_json(ICH360_KINETICS_CSV, kinetics_csv)
    cache_key = f"{m_path}|{ck_path}|{k_path}"
    if cache_key in _ICH360_CACHE:
        return _ICH360_CACHE[cache_key]

    if not m_path.exists():
        raise FileNotFoundError(f"iCH360 COBRApy model file not found: {m_path}. {DATA_DIR_HINT}")
    if not ck_path.exists():
        raise FileNotFoundError(f"iCH360 COBRA-k model file not found: {ck_path}. {DATA_DIR_HINT}")
    base_model = load_cobra_model(m_path)
    ck_raw = json.loads(ck_path.read_text(encoding="utf-8"))
    max_prot_pool = float(ck_raw["max_prot_pool"])
    conc_map = load_curated_concentrations("ecoli", include_base_ids=True)
    df_k = load_ich360_kinetics(k_path)

    per_rxn_dir: dict[tuple[str, str], dict[str, float]] = {}
    kms_dir: dict[tuple[str, str], dict[str, float]] = {}
    for rid, g in df_k.groupby("reaction_id"):
        rid_s = str(rid)
        if rid_s.endswith("_bw"):
            base_id, d_tag = rid_s[:-3], "bw"
        elif rid_s.endswith("_fw"):
            base_id, d_tag = rid_s[:-3], "fw"
        else:
            base_id, d_tag = rid_s, "fw"
        kcat_s1 = float(g["kcat_s1"].dropna().mean()) if g["kcat_s1"].notna().any() else 50.0
        mw_kda = float(g["mw_kda"].dropna().mean()) if g["mw_kda"].notna().any() else 45.0
        per_rxn_dir[(base_id, d_tag)] = {
            "kcat_s1": max(1e-4, kcat_s1),
            "kcat_h1": max(1e-4, kcat_s1) * 3600.0,
            "mw_kda": max(1.0, mw_kda),
        }
        d_kms: dict[str, float] = {}
        for _, r in g.iterrows():
            if pd.notna(r.get("km_mM")) and pd.notna(r.get("substrate_id")) and float(r["km_mM"]) > 0.0:
                d_kms[str(r["substrate_id"])] = float(r["km_mM"])
        kms_dir[(base_id, d_tag)] = d_kms

    variability_dict: dict[str, tuple[float, float]] | None = None
    va_path = _resolve_ext_json(ICH360_VA_JSON, None)
    if va_path.exists():
        va_raw = json.loads(va_path.read_text(encoding="utf-8"))
        variability_dict = {k: (float(v[0]), float(v[1])) for k, v in va_raw.items()}

    bundle = {
        "base_model": base_model,
        "cobrak_json": ck_path,
        "max_prot_pool": max_prot_pool,
        "conc_map": conc_map,
        "per_rxn_dir": per_rxn_dir,
        "kms_dir": kms_dir,
        "variability_dict": variability_dict,
    }
    _ICH360_CACHE[cache_key] = bundle
    return bundle


def _solve_ich360_cobrak_native_or_fallback(
    m_post: Any,
    bundle: dict[str, Any],
    *,
    o2_cap: float,
    atpm_post: float,
    glc_cap: float = 10.0,
) -> dict[str, Any]:
    """Run Gen 2a/2b on iCH360: native COBRA-k LP + NLP+Thermo if installed, else SciPy fixed-saturation LP proxy."""
    e_pool = float(bundle["max_prot_pool"])
    fallback_reasons: list[str] = []
    if has_native_cobrak():
        try:
            from cobrak.dataclasses import Model

            ck_path = Path(bundle["cobrak_json"])
            try:
                from cobrak.io import json_load

                ck_model = json_load(str(ck_path), Model)
            except Exception as exc_load:
                fallback_reasons.append(f"json_load: {type(exc_load).__name__}: {exc_load}")
                ck_model = Model.model_validate(json.loads(ck_path.read_text(encoding="utf-8")))
            ck_model.max_prot_pool = e_pool
            if "EX_o2_e_bw" in ck_model.reactions:
                ck_model.reactions["EX_o2_e_bw"].max_flux = abs(float(o2_cap))
            if "EX_glc__D_e_bw" in ck_model.reactions:
                ck_model.reactions["EX_glc__D_e_bw"].max_flux = abs(float(glc_cap))
            if "ATPM_fw" in ck_model.reactions:
                ck_model.reactions["ATPM_fw"].min_flux = float(atpm_post)
            native_res = _run_native_cobrak_lp_and_nlp(
                ck_model,
                objective_id="Biomass_fw",
                ackr_fw="ACKr_fw",
                ackr_bw="ACKr_bw",
                e_pool_g_gdw=e_pool,
                variability_dict=bundle.get("variability_dict"),
                errors_out=fallback_reasons,
            )
            if native_res is not None:
                return native_res
        except Exception as exc:
            fallback_reasons.append(f"native_ich360: {type(exc).__name__}: {exc}")
    else:
        fallback_reasons.append("cobrak package not installed")

    conc_map = bundle["conc_map"]
    fallback_x = load_domain_median_concentration("ecoli")
    per_rxn_dir = bundle["per_rxn_dir"]
    kms_dir = bundle["kms_dir"]
    sat_dir: dict[tuple[str, str], float] = {}
    for r in m_post.reactions:
        for d_tag in ("fw", "bw"):
            d_kms = kms_dir.get((r.id, d_tag)) or kms_dir.get((r.id, "fw")) or {}
            if not d_kms:
                continue
            sats: list[float] = []
            for met, coeff in r.metabolites.items():
                is_sub = (coeff < 0.0) if d_tag == "fw" else (coeff > 0.0)
                if is_sub and met.id in d_kms:
                    x_val = lookup_concentration(met.id, conc_map, default=fallback_x)
                    sats.append(x_val / (x_val + max(d_kms[met.id], 1e-6)))
            if sats:
                sat_dir[(r.id, d_tag)] = float(np.clip(np.prod(sats), 0.08, 1.0))

    eclp = _solve_ec_lp_scipy(
        m_post,
        {},
        e_pool_g_gdw=e_pool,
        objective_id="Biomass",
        ackr_id="ACKr",
        o2_id="EX_o2_e",
        per_rxn_dir=per_rxn_dir,
        sat_factors_dir=None,
    )
    ecmm = _solve_ec_lp_scipy(
        m_post,
        {},
        e_pool_g_gdw=e_pool,
        objective_id="Biomass",
        ackr_id="ACKr",
        o2_id="EX_o2_e",
        per_rxn_dir=per_rxn_dir,
        sat_factors_dir=sat_dir,
    )
    return {
        "backend": "scipy_ecmm_fallback",
        "status": ecmm["status"],
        "lp_biomass": eclp["biomass"],
        # Reported under nlp_biomass for schema compatibility; nlp_status marks it as LP proxy.
        "nlp_biomass": ecmm["biomass"],
        "nlp_status": "scipy_ecmm_proxy" if ecmm["status"] == "optimal" else "infeasible",
        "fallback_reason": "; ".join(fallback_reasons),
        "biomass": ecmm["biomass"],
        "ackr": ecmm["ackr"],
        "e_pool_frac": ecmm.get("e_pool_frac", float("nan")),
    }


ICH360_STEADY_COLUMNS: tuple[str, ...] = (
    "e_pool_g_gdw",
    "pfba_post_status",
    "pfba_biomass",
    "pfba_ackr",
    "pfba_ex_ac",
    "cobrak_backend",
    "cobrak_status",
    "cobrak_lp_biomass",
    "cobrak_nlp_biomass",
    "cobrak_nlp_status",
    "cobrak_biomass",
    "cobrak_ackr",
    "cobrak_e_pool_frac",
)


def ich360_steady_key(o2_cap: float, atpm_shock_frac: float) -> tuple[float, float]:
    """Canonical rounded (o2_cap, atpm_shock_frac) lookup key for iCH360 steady states."""
    return (round(float(o2_cap), 6), round(float(atpm_shock_frac), 6))


def load_ich360_steady_lookup(csv_path: Path | str) -> dict[tuple[float, float], dict[str, Any]]:
    """Load verified iCH360 steady-state columns keyed by (o2_cap, atpm_shock_frac)."""
    df = pd.read_csv(Path(csv_path))
    missing = [c for c in ("o2_cap", "atpm_shock_frac", *ICH360_STEADY_COLUMNS) if c not in df.columns]
    if missing:
        raise ValueError(f"iCH360 steady lookup CSV missing columns: {missing}")
    lookup: dict[tuple[float, float], dict[str, Any]] = {}
    has_fb = "cobrak_fallback_reason" in df.columns
    for _, row in df.iterrows():
        key = ich360_steady_key(row["o2_cap"], row["atpm_shock_frac"])
        rec: dict[str, Any] = {
            "o2_cap": float(row["o2_cap"]),
            "atpm_shock_frac": float(row["atpm_shock_frac"]),
            "e_pool_g_gdw": float(row["e_pool_g_gdw"]),
            "pfba_post_status": str(row["pfba_post_status"]),
            "pfba_biomass": float(row["pfba_biomass"]),
            "pfba_ackr": float(row["pfba_ackr"]),
            "pfba_ex_ac": float(row["pfba_ex_ac"]),
            "cobrak_backend": str(row["cobrak_backend"]),
            "cobrak_status": str(row["cobrak_status"]),
            "cobrak_lp_biomass": float(row["cobrak_lp_biomass"]),
            "cobrak_nlp_biomass": float(row["cobrak_nlp_biomass"]),
            "cobrak_nlp_status": str(row["cobrak_nlp_status"]),
            "cobrak_fallback_reason": (
                "" if (not has_fb or pd.isna(row["cobrak_fallback_reason"])) else str(row["cobrak_fallback_reason"])
            ),
            "cobrak_biomass": float(row["cobrak_biomass"]),
            "cobrak_ackr": float(row["cobrak_ackr"]),
            "cobrak_e_pool_frac": float(row["cobrak_e_pool_frac"]),
        }
        if key in lookup:
            prev = lookup[key]
            for col in ICH360_STEADY_COLUMNS:
                v1, v2 = prev[col], rec[col]
                if isinstance(v1, float) and isinstance(v2, float):
                    if not ((np.isnan(v1) and np.isnan(v2)) or abs(v1 - v2) <= 1e-12):
                        raise ValueError(f"Inconsistent iCH360 steady column '{col}' for key {key}: {v1} vs {v2}")
                elif v1 != v2:
                    raise ValueError(f"Inconsistent iCH360 steady column '{col}' for key {key}: {v1} vs {v2}")
        else:
            lookup[key] = rec
    return lookup


def run_ich360_three_generation_point(
    o2_cap: float,
    atpm_shock_frac: float,
    *,
    R_scale: float = 11.6,
    dt: float = 0.05,
    t_init: float = -0.2,
    t_end: float = 1.8,
    T_horizon: float = 0.35,
    ode_space: str = "linear",
    reuse_steady_row: dict[str, Any] | None = None,
) -> dict[str, Any]:
    """Compare Gen 1 (COBRApy pFBA) vs Gen 2 (iCH360 COBRA-k LP/NLP) vs Gen 3 (FEC-MPC) on iCH360."""
    from cobra.flux_analysis import pfba

    glc_cap = 10.0
    bundle = _load_ich360_bundle()
    e_pool = float(bundle["max_prot_pool"])

    # Pre-shock pFBA is required to anchor the FEC-MPC steady state v_pre
    m_pre = bundle["base_model"].copy()
    m_pre.reactions.EX_o2_e.lower_bound = -abs(float(o2_cap))
    m_pre.reactions.EX_glc__D_e.lower_bound = -glc_cap
    atpm_base = float(m_pre.reactions.ATPM.lower_bound)
    sol_pre = pfba(m_pre)
    if sol_pre.status != "optimal":
        raise RuntimeError(f"iCH360 pre-shock pFBA failed (o2_cap={o2_cap}): {sol_pre.status}")
    v_pre = {r.id: float(sol_pre.fluxes[r.id]) for r in m_pre.reactions}

    if reuse_steady_row is not None:
        if "o2_cap" in reuse_steady_row and abs(float(reuse_steady_row["o2_cap"]) - float(o2_cap)) > 1e-6:
            raise ValueError(
                f"reuse_steady_row o2_cap mismatch: expected {o2_cap}, got {reuse_steady_row['o2_cap']}"
            )
        if (
            "atpm_shock_frac" in reuse_steady_row
            and abs(float(reuse_steady_row["atpm_shock_frac"]) - float(atpm_shock_frac)) > 1e-6
        ):
            raise ValueError(
                f"reuse_steady_row atpm_shock_frac mismatch: expected {atpm_shock_frac}, "
                f"got {reuse_steady_row['atpm_shock_frac']}"
            )
        missing_ss = [c for c in ICH360_STEADY_COLUMNS if c not in reuse_steady_row]
        if missing_ss:
            raise ValueError(f"reuse_steady_row missing required steady-state columns: {missing_ss}")
        fb_raw = reuse_steady_row.get("cobrak_fallback_reason", "")
        steady_fields: dict[str, Any] = {
            "e_pool_g_gdw": float(reuse_steady_row["e_pool_g_gdw"]),
            "pfba_post_status": str(reuse_steady_row["pfba_post_status"]),
            "pfba_biomass": float(reuse_steady_row["pfba_biomass"]),
            "pfba_ackr": float(reuse_steady_row["pfba_ackr"]),
            "pfba_ex_ac": float(reuse_steady_row["pfba_ex_ac"]),
            "cobrak_backend": str(reuse_steady_row["cobrak_backend"]),
            "cobrak_status": str(reuse_steady_row["cobrak_status"]),
            "cobrak_lp_biomass": float(reuse_steady_row["cobrak_lp_biomass"]),
            "cobrak_nlp_biomass": float(reuse_steady_row["cobrak_nlp_biomass"]),
            "cobrak_nlp_status": str(reuse_steady_row["cobrak_nlp_status"]),
            "cobrak_fallback_reason": "" if (fb_raw is None or (isinstance(fb_raw, float) and np.isnan(fb_raw))) else str(fb_raw),
            "cobrak_biomass": float(reuse_steady_row["cobrak_biomass"]),
            "cobrak_ackr": float(reuse_steady_row["cobrak_ackr"]),
            "cobrak_e_pool_frac": float(reuse_steady_row["cobrak_e_pool_frac"]),
        }
    else:
        atpm_post = atpm_base * (1.0 + float(atpm_shock_frac))
        m_post = m_pre.copy()
        m_post.reactions.ATPM.lower_bound = atpm_post
        sol_post = pfba(m_post)
        pfba_ok = sol_post.status == "optimal"

        # Gen 2a/2b: COBRA-k LP and nonlinear NLP+Thermo (or SciPy ecLP/ecMM proxy on Windows)
        ck_res = _solve_ich360_cobrak_native_or_fallback(
            m_post, bundle, o2_cap=o2_cap, atpm_post=atpm_post, glc_cap=glc_cap
        )
        steady_fields = {
            "e_pool_g_gdw": e_pool,
            "pfba_post_status": str(sol_post.status),
            "pfba_biomass": float(sol_post.fluxes["Biomass"]) if pfba_ok else float("nan"),
            "pfba_ackr": abs(float(sol_post.fluxes["ACKr"])) if pfba_ok else float("nan"),
            "pfba_ex_ac": float(sol_post.fluxes["EX_ac_e"]) if pfba_ok else float("nan"),
            "cobrak_backend": str(ck_res["backend"]),
            "cobrak_status": str(ck_res["status"]),
            "cobrak_lp_biomass": float(ck_res.get("lp_biomass", float("nan"))),
            "cobrak_nlp_biomass": float(ck_res.get("nlp_biomass", float("nan"))),
            "cobrak_nlp_status": str(ck_res.get("nlp_status", "unknown")),
            "cobrak_fallback_reason": str(ck_res.get("fallback_reason", "")),
            "cobrak_biomass": float(ck_res["biomass"]),
            "cobrak_ackr": float(ck_res["ackr"]),
            "cobrak_e_pool_frac": float(ck_res.get("e_pool_frac", float("nan"))),
        }

    # Gen 3: Dynamic FEC-MPC (implicit_euler) built from iCH360 via from_cobra
    active_ex = [
        r
        for r in m_pre.reactions
        if (getattr(r, "boundary", False) or r.id.startswith("EX_")) and abs(v_pre[r.id]) > 1e-6
    ]
    ex_mets = {met.id for r in active_ex for met in r.metabolites}
    u0_val = 0.5
    u_max_ov: dict[str, float] = {}
    if abs(v_pre.get("EX_o2_e", 0.0)) >= 0.99 * abs(float(o2_cap)):
        for rid in ("CYTBO3_4pp", "CYTBDpp", "CYTBD2pp", "O2tpp", "O2tex", "NADH16pp"):
            if abs(v_pre.get(rid, 0.0)) > 1e-6:
                u_max_ov[rid] = u0_val * 1.02
    if abs(v_pre.get("EX_glc__D_e", 0.0)) >= 0.99 * glc_cap:
        for rid in ("GLCptspp", "GLCtex_copy1", "GLCtex_copy2"):
            if abs(v_pre.get(rid, 0.0)) > 1e-6:
                u_max_ov[rid] = u0_val * 1.02

    sys_obj = from_cobra(
        m_pre,
        name=f"iCH360 (O2<={o2_cap:g}, ATPM+{atpm_shock_frac * 100:.0f}%)",
        disturbance_reactions=("ATPM",),
        disturbance_step=float(atpm_shock_frac),
        reference_fluxes=v_pre,
        buffered_metabolites=_ICH360_BUFFERED | ex_mets,
        u0_val=u0_val,
        u_max_overrides=u_max_ov,
        x_min_overrides={"atp_c": 0.6},
    )

    # Apply iCH360 experimental Km + Park/Bennett curated E. coli concentrations
    v_ref = sys_obj.flux(sys_obj.x0, sys_obj.u0)
    conc_map = bundle["conc_map"]
    fallback_x = load_domain_median_concentration("ecoli")
    kms_dir = bundle["kms_dir"]
    HA_new = sys_obj.HA.copy()
    flipped = set(sys_obj.metadata["flipped_reactions"])
    n_km_applied = 0
    for j, rid in enumerate(sys_obj.flux_names):
        d_tag = "bw" if rid in flipped else "fw"
        d_kms = kms_dir.get((rid, d_tag)) or kms_dir.get((rid, "fw")) or {}
        if not d_kms:
            continue
        for i, mid in enumerate(sys_obj.state_names):
            if HA_new[j, i] > 0.0 and mid in d_kms:
                x_val = lookup_concentration(mid, conc_map, default=fallback_x)
                HA_new[j, i] = float(michaelis_menten_elasticity(x_val / d_kms[mid]))
                n_km_applied += 1
    sys_obj = dataclasses.replace(sys_obj, HA=HA_new)
    sys_obj.recalibrate_v_std(v_ref)

    mi = sys_obj.metadata["state_index"]
    q_diag = np.full(sys_obj.nx, 0.05, dtype=float)
    q_diag[mi["atp_c"]] = 1.0
    if "nadh_c" in mi:
        q_diag[mi["nadh_c"]] = 0.3
    fec_out = simulate_fec(
        sys_obj,
        Q=q_diag,
        R=np.full(sys_obj.nu, float(R_scale)),
        t_init=t_init,
        t_end=t_end,
        dt=dt,
        T_horizon=T_horizon,
        t_disturb=0.0,
        key_state_idx=mi["atp_c"],
        discretization="implicit_euler",
        ode_space=ode_space,
    )
    fm = fec_out["metrics"]
    return {
        "model_id": "iCH360",
        "o2_cap": float(o2_cap),
        "atpm_shock_frac": float(atpm_shock_frac),
        "R_scale": float(R_scale),
        **steady_fields,
        "fec_nx": int(sys_obj.nx),
        "fec_nv": int(sys_obj.nv),
        "fec_ss_residual": float(sys_obj.metadata["steady_state_residual"]),
        "fec_n_km_applied": int(n_km_applied),
        "fec_converged": bool(fm["converged"]),
        "fec_atp_min": float(fm["key_state_min_post"]),
        "fec_atp_undershoot": float(1.0 - fm["key_state_min_post"]),
        "fec_control_effort": float(fm["control_effort"]),
        "fec_settling_time": float(fm["settling_time_2pct"]),
        "fec_max_slack": float(fm["max_slack"]),
    }


def build_ich360_three_generation_jobs(
    mode: str = "smoke",
    *,
    ode_space: str = "linear",
    reuse_steady_lookup: dict[tuple[float, float], dict[str, Any]] | None = None,
) -> list[dict[str, Any]]:
    """Build parameter grid jobs for the iCH360 three-generation benchmark."""
    smoke = mode == "smoke"
    o2s = [4.0, 12.0, 22.0] if smoke else [4.0, 8.0, 12.0, 16.0, 20.0, 22.0]
    shs = [0.4, 0.8] if smoke else np.linspace(0.2, 1.4, 7).tolist()
    rs = [11.6] if smoke else [2.0, 11.6, 50.0]
    dt, t0, t1, th = (0.05, -0.2, 1.0, 0.35) if smoke else (0.05, -0.2, 1.8, 0.35)
    jobs: list[dict[str, Any]] = []
    for o in o2s:
        for s in shs:
            ss_row = (
                reuse_steady_lookup[ich360_steady_key(o, s)]
                if reuse_steady_lookup is not None
                else None
            )
            for r in rs:
                job: dict[str, Any] = {
                    "o2_cap": float(o),
                    "atpm_shock_frac": float(s),
                    "R_scale": float(r),
                    "dt": dt,
                    "t_init": t0,
                    "t_end": t1,
                    "T_horizon": th,
                    "ode_space": ode_space,
                }
                if ss_row is not None:
                    job["reuse_steady_row"] = ss_row
                jobs.append(job)
    return jobs


def run_ich360_three_generation_job(job: dict[str, Any]) -> dict[str, Any]:
    """ProcessPoolExecutor-friendly wrapper around run_ich360_three_generation_point."""
    return run_ich360_three_generation_point(
        job["o2_cap"],
        job["atpm_shock_frac"],
        R_scale=job["R_scale"],
        dt=job["dt"],
        t_init=job["t_init"],
        t_end=job["t_end"],
        T_horizon=job["T_horizon"],
        ode_space=str(job.get("ode_space", "linear")),
        reuse_steady_row=job.get("reuse_steady_row"),
    )
