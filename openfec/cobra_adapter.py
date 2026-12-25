"""COBRApy / SBML adapter to construct Flux Exponent Control (FEC) systems."""

from __future__ import annotations

from pathlib import Path
from typing import Any, Callable, Mapping, Sequence

import numpy as np

from .core import FECSystem

DEFAULT_BUFFERED_METABOLITES = frozenset(
    {
        "h2o_c",
        "h_c",
        "co2_c",
        "o2_c",
        "pi_c",
        "nh4_c",
        "adp_c",
        "nad_c",
        "nadp_c",
        "q8_c",
        "coa_c",
    }
)

DEFAULT_TRACKED_REACTIONS = (
    "Biomass_Ecoli_core",
    "ATPM",
    "ACKr",
    "ACt2r",
    "EX_ac_e",
    "PFK",
    "PYK",
    "PDH",
    "CS",
    "O2t",
    "CYTBD",
    "NADH16",
    "GLCpts",
)


def _set_safe_solver(model: Any) -> Any:
    for sname in ("glpk", "scipy"):
        try:
            model.solver = sname
            return model
        except Exception:
            continue
    return model


def load_cobra_model(model_or_path: Any) -> Any:
    """Load a COBRApy model from an existing instance, built-in ID, JSON, or SBML path."""
    import cobra

    for sname in ("glpk", "scipy"):
        try:
            cobra.Configuration().solver = sname
            break
        except Exception:
            continue

    if hasattr(model_or_path, "reactions") and hasattr(model_or_path, "metabolites"):
        return _set_safe_solver(model_or_path.copy())

    target = str(model_or_path)
    if target in ("textbook", "e_coli_core"):
        return _set_safe_solver(cobra.io.load_model("textbook"))

    path = Path(target)
    if path.suffix.lower() == ".json":
        return _set_safe_solver(cobra.io.load_json_model(str(path)))
    return _set_safe_solver(cobra.io.read_sbml_model(str(path)))


def _is_exchange_reaction(rxn: Any) -> bool:
    return bool(getattr(rxn, "boundary", False) or rxn.id.startswith("EX_"))


def from_cobra(
    model: Any,
    *,
    name: str | None = None,
    disturbance_reactions: Sequence[str] = ("ATPM",),
    disturbance_step: float = 0.5,
    t_disturb: float = 0.0,
    w_func: Callable[[float], np.ndarray] | None = None,
    reference_fluxes: Mapping[str, float] | None = None,
    flux_tol: float = 1e-6,
    compartments: Sequence[str] = ("c",),
    buffered_metabolites: Sequence[str] | set[str] | frozenset[str] | None = None,
    substrate_elasticity: float = 1.0,
    max_lumped_substrates: int = 3,
    allosteric_overrides: Mapping[tuple[str, str], float] | None = None,
    u0_val: float = 0.5,
    u_min_val: float = 0.05,
    u_max_default: float = 2.5,
    flux_caps: Mapping[str, float] | None = None,
    u_max_overrides: Mapping[str, float] | None = None,
    propagate_exchange_caps: bool = True,
    exchange_cap_headroom: float = 1.02,
    x_min_default: float = 0.2,
    x_min_overrides: Mapping[str, float] | None = None,
    xr_func: Callable[[float], np.ndarray] | None = None,
) -> FECSystem:
    """Convert a COBRApy model into an exact steady-state FECSystem centered at pFBA/reference."""
    from cobra.flux_analysis import pfba

    m = load_cobra_model(model)
    pfba_obj: float | None = None
    if reference_fluxes is None:
        sol = pfba(m)
        if sol.status != "optimal":
            raise RuntimeError(f"COBRApy pFBA failed on {m.id}: status={sol.status}")
        v_map = {r.id: float(sol.fluxes[r.id]) for r in m.reactions}
        pfba_obj = float(m.slim_optimize())
    else:
        v_map = {r.id: float(reference_fluxes.get(r.id, 0.0)) for r in m.reactions}

    active = [r for r in m.reactions if abs(v_map[r.id]) > flux_tol]
    ex_rxns = [r for r in active if _is_exchange_reaction(r)]
    dist_set = set(disturbance_reactions)
    active_by_id = {r.id: r for r in active}

    dist_rxns = []
    for rid in disturbance_reactions:
        if rid not in active_by_id:
            raise ValueError(f"Disturbance reaction '{rid}' is missing or inactive (|v| <= {flux_tol}).")
        dist_rxns.append(active_by_id[rid])

    int_rxns = sorted(
        [r for r in active if not _is_exchange_reaction(r) and r.id not in dist_set],
        key=lambda r: r.id,
    )

    comp_set = set(compartments)
    buffered_set = (
        frozenset(DEFAULT_BUFFERED_METABOLITES)
        if buffered_metabolites is None
        else frozenset(buffered_metabolites)
    )
    mets = sorted(
        [
            met
            for met in m.metabolites
            if met.compartment in comp_set
            and met.id not in buffered_set
            and any(abs(r.metabolites.get(met, 0.0) * v_map[r.id]) > 1e-8 for r in active)
        ],
        key=lambda met: met.id,
    )
    if not mets:
        raise ValueError("No dynamic metabolites remained after filtering compartments and buffers.")
    met_idx = {met.id: i for i, met in enumerate(mets)}
    rxn_idx = {r.id: j for j, r in enumerate(int_rxns)}

    for ex in ex_rxns:
        for met in ex.metabolites:
            if met.id in met_idx:
                raise ValueError(
                    f"Dynamic metabolite '{met.id}' participates in excluded exchange reaction '{ex.id}'."
                )

    nx, nv, nw = len(mets), len(int_rxns), len(dist_rxns)
    S = np.zeros((nx, nv), dtype=float)
    v_ref = np.zeros(nv, dtype=float)
    HA = np.zeros((nv, nx), dtype=float)
    flipped_reactions: list[str] = []

    for j, r in enumerate(int_rxns):
        vj = v_map[r.id]
        sign = 1.0 if vj >= 0.0 else -1.0
        if sign < 0.0:
            flipped_reactions.append(r.id)
        v_ref[j] = abs(vj)
        subs: list[tuple[int, float]] = []
        for met, coeff in r.metabolites.items():
            if met.id in met_idx:
                i = met_idx[met.id]
                s_ij = sign * float(coeff)
                S[i, j] = s_ij
                if s_ij < 0.0:
                    subs.append((i, min(1.0, abs(s_ij))))
        if len(subs) > max_lumped_substrates:
            total = sum(val for _, val in subs)
            for i, val in subs:
                HA[j, i] = substrate_elasticity * (val / total)
        else:
            for i, val in subs:
                HA[j, i] = substrate_elasticity * val

    if allosteric_overrides:
        for (rid, mid), val in allosteric_overrides.items():
            if rid not in rxn_idx:
                raise KeyError(f"Reaction '{rid}' not found among active internal reactions.")
            if mid not in met_idx:
                raise KeyError(f"Metabolite '{mid}' not found among dynamic metabolites.")
            HA[rxn_idx[rid], met_idx[mid]] = float(val)

    Sw = np.zeros((nx, nw), dtype=float)
    w0 = np.zeros(nw, dtype=float)
    for j, r in enumerate(dist_rxns):
        vj = v_map[r.id]
        sign = 1.0 if vj >= 0.0 else -1.0
        w0[j] = abs(vj)
        for met, coeff in r.metabolites.items():
            if met.id in met_idx:
                Sw[met_idx[met.id], j] = sign * float(coeff)

    ss_res = float(np.linalg.norm(S @ v_ref + Sw @ w0))
    if ss_res >= 1e-7:
        raise RuntimeError(f"Steady-state balance failed for '{m.id}': ||S v + Sw w|| = {ss_res:.3e}")

    u_max = np.full(nv, float(u_max_default), dtype=float)
    inferred_caps: dict[str, float] = {}
    if propagate_exchange_caps:
        for ex in ex_rxns:
            v_ex = v_map[ex.id]
            bound = ex.lower_bound if v_ex < 0.0 else ex.upper_bound
            if not np.isfinite(bound) or abs(bound) >= 999.0 or len(ex.metabolites) != 1:
                continue
            met_e = next(iter(ex.metabolites))
            linked = [r for r in int_rxns if met_e in r.metabolites]
            if len(linked) == 1:
                j = rxn_idx[linked[0].id]
                v_cap = exchange_cap_headroom * abs(float(bound))
                cap_u = max(u0_val * 1.005, u0_val * v_cap / max(v_ref[j], 1e-12))
                u_max[j] = min(u_max[j], cap_u)
                inferred_caps[linked[0].id] = float(u_max[j])

    if flux_caps:
        for rid, v_cap in flux_caps.items():
            if rid in rxn_idx:
                j = rxn_idx[rid]
                u_max[j] = max(u0_val * 1.005, u0_val * float(v_cap) / max(v_ref[j], 1e-12))

    if u_max_overrides:
        for rid, val in u_max_overrides.items():
            if rid in rxn_idx:
                u_max[rxn_idx[rid]] = float(val)

    x0 = np.ones(nx, dtype=float)
    u0 = np.full(nv, float(u0_val), dtype=float)
    v_std = v_ref / u0
    x_min = np.full(nx, float(x_min_default), dtype=float)
    if x_min_overrides:
        for mid, val in x_min_overrides.items():
            if mid in met_idx:
                x_min[met_idx[mid]] = float(val)

    w0_copy = w0.copy()
    eff_w_func = (
        w_func
        if w_func is not None
        else (lambda t, w_base=w0_copy, step=float(disturbance_step), td=float(t_disturb): w_base * (1.0 + (step if t > td else 0.0)))
    )
    eff_xr_func = xr_func if xr_func is not None else (lambda t, x_ref=x0.copy(): x_ref)

    metadata: dict[str, Any] = {
        "model_id": getattr(m, "id", "unknown"),
        "pfba_objective": pfba_obj,
        "state_index": met_idx,
        "flux_index": rxn_idx,
        "flipped_reactions": flipped_reactions,
        "disturbance_reactions": list(disturbance_reactions),
        "w0": w0.tolist(),
        "v_ref": v_ref.tolist(),
        "inferred_caps": inferred_caps,
        "buffered_metabolites": sorted(buffered_set),
        "steady_state_residual": ss_res,
    }

    return FECSystem(
        name=name or f"COBRA-{getattr(m, 'id', 'model')}",
        S=S,
        Sw=Sw,
        HA=HA,
        HB=np.eye(nv, dtype=float),
        v_std=v_std,
        w_func=eff_w_func,
        state_names=[met.id for met in mets],
        flux_names=[r.id for r in int_rxns],
        x0=x0,
        u0=u0,
        xr_func=eff_xr_func,
        x_min=x_min,
        x_max=np.full(nx, np.inf, dtype=float),
        u_min=np.full(nv, float(u_min_val), dtype=float),
        u_max=u_max,
        metadata=metadata,
    )


def build_ecoli_core_overflow(
    *,
    o2_uptake_cap: float = 12.0,
    glc_uptake_cap: float = 10.0,
    atpm_shock_frac: float = 0.8,
    t_disturb: float = 0.0,
    atp_x_min: float = 0.6,
    respiratory_headroom: float = 1.02,
    substrate_elasticity: float = 1.0,
    allosteric_overrides: Mapping[tuple[str, str], float] | None = None,
    base_model: Any | None = None,
    reference_fluxes: Mapping[str, float] | None = None,
) -> FECSystem:
    """Build System 1 from the real E. coli core SBML model under O2/glucose caps."""
    from cobra.flux_analysis import pfba

    m = load_cobra_model("textbook" if base_model is None else base_model)
    m.reactions.EX_o2_e.lower_bound = -abs(float(o2_uptake_cap))
    m.reactions.EX_glc__D_e.lower_bound = -abs(float(glc_uptake_cap))

    if reference_fluxes is None:
        sol = pfba(m)
        if sol.status != "optimal":
            raise RuntimeError(f"pFBA failed for E. coli core: status={sol.status}")
        v_map = {r.id: float(sol.fluxes[r.id]) for r in m.reactions}
    else:
        v_map = dict(reference_fluxes)

    u_max_overrides: dict[str, float] = {}
    if abs(v_map.get("EX_o2_e", 0.0)) >= 0.99 * abs(o2_uptake_cap):
        for rid in ("O2t", "CYTBD", "NADH16"):
            u_max_overrides[rid] = 0.5 * float(respiratory_headroom)
    if abs(v_map.get("EX_glc__D_e", 0.0)) >= 0.99 * abs(glc_uptake_cap):
        u_max_overrides["GLCpts"] = 0.5 * 1.02

    return from_cobra(
        m,
        name=f"E. coli core (O2<={o2_uptake_cap:g}, ATPM+{atpm_shock_frac * 100:.0f}%)",
        disturbance_reactions=("ATPM",),
        disturbance_step=atpm_shock_frac,
        t_disturb=t_disturb,
        reference_fluxes=v_map,
        substrate_elasticity=substrate_elasticity,
        allosteric_overrides=allosteric_overrides,
        u_max_overrides=u_max_overrides,
        x_min_overrides={"atp_c": atp_x_min},
    )


def solve_cobra_pfba_baseline(
    o2_uptake_cap: float,
    atpm_shock_frac: float,
    glc_uptake_cap: float = 10.0,
    tracked_reactions: Sequence[str] = DEFAULT_TRACKED_REACTIONS,
) -> dict[str, Any]:
    """Solve pre- and post-shock COBRApy pFBA baselines for direct FEC comparison."""
    from cobra.flux_analysis import pfba

    m_pre = load_cobra_model("textbook")
    m_pre.reactions.EX_o2_e.lower_bound = -abs(float(o2_uptake_cap))
    m_pre.reactions.EX_glc__D_e.lower_bound = -abs(float(glc_uptake_cap))
    atpm_base = float(m_pre.reactions.ATPM.lower_bound)
    sol_pre = pfba(m_pre)

    m_post = m_pre.copy()
    m_post.reactions.ATPM.lower_bound = atpm_base * (1.0 + float(atpm_shock_frac))
    sol_post = pfba(m_post)

    rxns = [rid for rid in tracked_reactions if rid in m_pre.reactions]
    return {
        "o2_uptake_cap": float(o2_uptake_cap),
        "glc_uptake_cap": float(glc_uptake_cap),
        "atpm_base": atpm_base,
        "atpm_shock_frac": float(atpm_shock_frac),
        "atpm_post": float(m_post.reactions.ATPM.lower_bound),
        "pre_status": sol_pre.status,
        "post_status": sol_post.status,
        "pre": {rid: float(sol_pre.fluxes[rid]) for rid in rxns},
        "post": {rid: float(sol_post.fluxes[rid]) for rid in rxns},
    }
