"""Three-generation benchmark bridge: COBRApy pFBA vs COBRA-k vs OpenFEC-MPC (Step 3)."""

from __future__ import annotations

import importlib.util
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from scipy.optimize import linprog

from .cobra_adapter import build_ecoli_core_overflow, load_cobra_model, solve_cobra_pfba_baseline
from .core import simulate_fec
from .kinetics import apply_kinetic_table

ROOT = Path(__file__).resolve().parent.parent
DEFAULT_KINETICS_CSV = ROOT / "results" / "track2" / "ecoli_core_catpred_kinetics.csv"


def has_native_cobrak() -> bool:
    return importlib.util.find_spec("cobrak") is not None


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
        if r.id == "Biomass_Ecoli_core":
            c[j] = -1.0
        if r.id in per_rxn:
            ep = per_rxn[r.id]
            sat = float(sat_factors.get(r.id, 1.0)) if sat_factors else 1.0
            cost = ep["mw_kda"] / max(ep["kcat_h1"] * max(sat, 0.05), 1e-3)
            e_row[j] = cost
            e_row[n_r + j] = cost

    bounds = bounds_fwd + bounds_rev

    A_ub = e_row[None, :]
    b_ub = np.array([float(e_pool_g_gdw)], dtype=float)
    res = linprog(c=c, A_ub=A_ub, b_ub=b_ub, A_eq=A_eq, b_eq=np.zeros(n_m), bounds=bounds, method="highs")
    if not res.success:
        return {"status": "infeasible", "biomass": float("nan"), "ackr": float("nan"), "e_pool_used": float("nan")}
    x = res.x
    v_net = {r.id: float(x[j] - x[n_r + j]) for j, r in enumerate(rxns)}
    e_used = float(e_row @ x)
    return {
        "status": "optimal",
        "biomass": v_net.get("Biomass_Ecoli_core", 0.0),
        "ackr": abs(v_net.get("ACKr", 0.0)),
        "o2": abs(v_net.get("EX_o2_e", 0.0)),
        "e_pool_used": e_used,
        "e_pool_frac": e_used / max(e_pool_g_gdw, 1e-9),
        "fluxes": v_net,
    }


def _solve_cobrak_native_or_fallback(
    model: Any,
    per_rxn: dict[str, dict[str, float]],
    fec_rows: list[dict[str, Any]],
    *,
    e_pool_g_gdw: float = 0.25,
) -> dict[str, Any]:
    """Run native COBRA-k if installed; otherwise exact SciPy ecLP + MM-saturation proxy."""
    if has_native_cobrak():
        # Native klamt-lab/COBRA-k path (used on GCP Linux Python 3.11+ venv with IPOPT/HiGHS)
        from cobrak.dataclasses import Enzyme, EnzymeReactionData, Metabolite, Model, Reaction
        from cobrak.lps import perform_lp_optimization
        from cobrak.standard_solvers import GLPK, HIGHS

        mets = {m.id: Metabolite(name=m.name) for m in model.metabolites}
        enzymes: dict[str, Enzyme] = {}
        reactions: dict[str, Reaction] = {}
        km_by_rxn: dict[str, dict[str, float]] = {}
        for row in fec_rows:
            km_by_rxn.setdefault(row["reaction_id"], {})[row["substrate_id"]] = float(row["km_mM"]) * 1e-3  # M
        for r in model.reactions:
            stoich = {m.id: float(c) for m, c in r.metabolites.items()}
            erd = None
            if r.id in per_rxn and r.lower_bound >= 0.0:
                eid = f"E_{r.id}"
                enzymes[eid] = Enzyme(molecular_weight=per_rxn[r.id]["mw_kda"])
                erd = EnzymeReactionData(
                    identifiers=[eid],
                    k_cat=per_rxn[r.id]["kcat_h1"],
                    k_ms=km_by_rxn.get(r.id, {}),
                )
            reactions[r.id] = Reaction(
                stoichiometries=stoich,
                min_flux=float(r.lower_bound),
                max_flux=float(r.upper_bound),
                enzyme_reaction_data=erd,
            )
        ck_model = Model(
            metabolites=mets,
            reactions=reactions,
            enzymes=enzymes,
            max_prot_pool=float(e_pool_g_gdw),
        )
        opt = None
        for lp_solver in (HIGHS, GLPK):
            try:
                opt = perform_lp_optimization(
                    cobrak_model=ck_model,
                    objective_target="Biomass_Ecoli_core",
                    objective_sense=+1,
                    with_enzyme_constraints=True,
                    with_thermodynamic_constraints=False,
                    solver=lp_solver,
                )
                break
            except Exception:
                opt = None
        if opt is not None:
            lp_bio = float(opt.get("Biomass_Ecoli_core", float("nan")))
            nlp_bio = lp_bio
            backend_tag = "cobrak_native_lp"
            if lp_bio > 1e-6:
                try:
                    from cobrak.nlps import perform_nlp_irreversible_optimization_with_active_reacs_only
                    from cobrak.standard_solvers import IPOPT

                    v_dict = {r_id: (0.0, max(1.0, abs(val) * 2.0)) for r_id, val in opt.items() if r_id in ck_model.reactions}
                    nlp_opt = perform_nlp_irreversible_optimization_with_active_reacs_only(
                        cobrak_model=ck_model,
                        objective_target="Biomass_Ecoli_core",
                        objective_sense=+1,
                        optimization_dict=opt,
                        variability_dict=v_dict,
                        with_kappa=True,
                        with_gamma=False,
                        solver=IPOPT,
                    )
                    if nlp_opt and "Biomass_Ecoli_core" in nlp_opt:
                        nlp_bio = float(nlp_opt["Biomass_Ecoli_core"])
                        backend_tag = "cobrak_native_nlp"
                except Exception:
                    pass
            return {
                "backend": backend_tag,
                "status": "optimal",
                "lp_biomass": lp_bio,
                "biomass": nlp_bio,
                "ackr": abs(float(opt.get("ACKr", float("nan")))),
                "e_pool_frac": float("nan"),
            }

    # Exact Michaelis-Menten saturation proxy: kappa_j = prod_i (x_i / (x_i + Km_ij))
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
) -> dict[str, Any]:
    """Compare Gen 1 (COBRApy pFBA) vs Gen 2 (COBRA-k ecLP/MM) vs Gen 3 (FEC-MPC + CatPred)."""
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
        t_init=t_init, t_end=t_end, dt=dt, T_horizon=T_horizon, t_disturb=0.0, key_state_idx=mi["atp_c"],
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
