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


_GUROBI_USABLE_CACHE: bool | None = None


def _is_gurobi_solver(obj: Any) -> bool:
    """Return True if ``obj`` is a COBRApy/optlang Gurobi solver or interface."""
    if obj is None:
        return False
    iface = getattr(obj, "interface", obj)
    desc = f"{getattr(iface, '__name__', '')} {iface!r}".lower()
    return "gurobi" in desc


def _is_gurobi_usable() -> bool:
    """Probe once per process whether optlang's Gurobi interface has an unrestricted license.

    Pip-installed ``gurobipy`` (e.g. pulled in by ``cobrak``) ships without a full license
    and either raises ``GurobiError`` immediately or fails with a size-limited license error
    above 2,000 variables/constraints. Probing a trivial 2,005-variable LP detects both
    conditions before any COBRApy ``.copy()`` or ``pfba()`` call.
    """
    global _GUROBI_USABLE_CACHE
    if _GUROBI_USABLE_CACHE is not None:
        return _GUROBI_USABLE_CACHE
    try:
        from optlang import gurobi_interface

        prob = gurobi_interface.Model(name="_openfec_gurobi_probe")
        prob.configuration.verbosity = 0
        vars_ = [gurobi_interface.Variable(f"x{i}", lb=0.0, ub=1.0) for i in range(2005)]
        prob.add(vars_)
        prob.objective = gurobi_interface.Objective(vars_[0], direction="max")
        status = prob.optimize()
        _GUROBI_USABLE_CACHE = status == "optimal"
    except Exception:
        _GUROBI_USABLE_CACHE = False
    return _GUROBI_USABLE_CACHE


def _set_safe_solver(model: Any) -> Any:
    """Keep the model's existing solver if usable; otherwise fall back to glpk/scipy."""
    try:
        solver = getattr(model, "solver", None)
        if solver is not None and getattr(solver, "interface", None) is not None:
            if not _is_gurobi_solver(solver) or _is_gurobi_usable():
                return model
    except Exception:
        pass
    for sname in ("glpk", "scipy"):
        try:
            model.solver = sname
            return model
        except Exception:
            continue
    return model


def _ensure_safe_default_solver(cfg: Any) -> tuple[Any, bool]:
    """Switch ``cobra.Configuration().solver`` away from broken Gurobi if detected.

    Returns ``(original_solver, should_restore)`` where ``should_restore`` is ``False``
    when the original default was an unlicensed/size-limited Gurobi interface.
    """
    orig_solver = cfg.solver
    if _is_gurobi_solver(orig_solver) and not _is_gurobi_usable():
        for sname in ("glpk", "scipy"):
            try:
                cfg.solver = sname
                return orig_solver, False
            except Exception:
                continue
        return orig_solver, False
    return orig_solver, True


def load_cobra_model(model_or_path: Any) -> Any:
    """Load a COBRApy model from an existing instance, built-in ID, JSON, or SBML path.

    Detects installed-but-unlicensed (or size-limited) Gurobi interfaces and switches to
    ``glpk``/``scipy`` before ``.copy()`` or model deserialization. Preserves healthy
    ``cobra.Configuration().solver`` defaults without blindly restoring a broken Gurobi
    default.
    """
    import cobra

    cfg = cobra.Configuration()
    orig_solver, should_restore = _ensure_safe_default_solver(cfg)

    def _load_once() -> Any:
        if hasattr(model_or_path, "reactions") and hasattr(model_or_path, "metabolites"):
            if _is_gurobi_solver(getattr(model_or_path, "solver", None)) and not _is_gurobi_usable():
                _set_safe_solver(model_or_path)
            return _set_safe_solver(model_or_path.copy())

        target = str(model_or_path)
        if target in ("textbook", "e_coli_core"):
            return _set_safe_solver(cobra.io.load_model("textbook"))

        path = Path(target)
        if path.suffix.lower() == ".json":
            return _set_safe_solver(cobra.io.load_json_model(str(path)))
        return _set_safe_solver(cobra.io.read_sbml_model(str(path)))

    try:
        return _load_once()
    except Exception as first_err:
        try:
            for sname in ("glpk", "scipy"):
                try:
                    cfg.solver = sname
                    return _load_once()
                except Exception:
                    continue
        finally:
            if should_restore and not (_is_gurobi_solver(orig_solver) and not _is_gurobi_usable()):
                try:
                    cfg.solver = orig_solver
                except Exception:
                    pass
        raise first_err


def _get_boundary_ids(model: Any) -> set[str]:
    """Return boundary/exchange reaction IDs from a COBRApy model."""
    boundary_ids: set[str] = set()
    for attr in ("boundary", "exchanges", "demands", "sinks"):
        group = getattr(model, attr, None)
        if group is not None:
            try:
                boundary_ids.update(r.id for r in group)
            except Exception:
                pass
    return boundary_ids


def _is_exchange_reaction(rxn: Any, boundary_ids: set[str] | None = None) -> bool:
    if boundary_ids and rxn.id in boundary_ids:
        return True
    if hasattr(rxn, "boundary"):
        return bool(rxn.boundary)
    return rxn.id.startswith("EX_")


def _infer_unconstrained_bound_threshold(model: Any) -> float:
    """Infer sentinel magnitude used as 'unconstrained' in a COBRApy model."""
    max_finite = 0.0
    for r in model.reactions:
        for b in (r.lower_bound, r.upper_bound):
            if not np.isfinite(b):
                return float("inf")
            mag = abs(float(b))
            if mag > max_finite:
                max_finite = mag
    return 0.99 * max_finite if max_finite >= 999.0 else float("inf")


def _flux_cap_to_u_max(u0_val: float, v_cap: float, v_ref_j: float) -> float:
    return max(u0_val * 1.005, u0_val * float(v_cap) / max(float(v_ref_j), 1e-12))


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
    unconstrained_bound_threshold: float | None = None,
    controllable_reactions: Sequence[str] | None = None,
    x_min_default: float = 0.2,
    x_min_overrides: Mapping[str, float] | None = None,
    x_max_default: float = np.inf,
    x_max_overrides: Mapping[str, float] | None = None,
    xr_func: Callable[[float], np.ndarray] | None = None,
) -> FECSystem:
    """Convert a COBRApy model into an exact steady-state :class:`FECSystem` centered at pFBA/reference.

    Parameters
    ----------
    model:
        COBRApy ``Model`` instance, built-in ID (``"textbook"`` / ``"e_coli_core"``),
        or path to a ``.json`` / SBML file. Loaded safely via :func:`load_cobra_model`.
    name:
        Optional human-readable name for the returned :class:`FECSystem`.
    disturbance_reactions:
        Active reaction IDs separated into the exogenous load ``w(t)`` (e.g. ``("ATPM",)``).
    disturbance_step, t_disturb, w_func:
        Step shock fraction applied for ``t > t_disturb`` when ``w_func`` is ``None``,
        or an explicit callable ``w_func(t) -> np.ndarray`` of length ``len(disturbance_reactions)``.
    reference_fluxes:
        Optional ``{rxn_id: flux}`` steady-state flux map. If ``None``, computed via COBRApy ``pfba``.
    flux_tol:
        Threshold on ``|v|`` below which reactions are treated as inactive.
    compartments:
        Metabolite compartment IDs retained as dynamic states (default ``("c",)``).
    buffered_metabolites:
        Metabolite IDs held constant (excluded from dynamic states). Defaults to
        :data:`DEFAULT_BUFFERED_METABOLITES` when ``None``.
    substrate_elasticity, max_lumped_substrates, allosteric_overrides:
        Default substrate reaction-order elasticity in ``HA``, normalization threshold for
        high-molecularity reactions (e.g. biomass), and explicit ``{(rxn_id, met_id): eps}``
        overrides.
    u0_val, u_min_val, u_max_default:
        Baseline control level, lower bound, and default upper bound for controllable enzymes.
    flux_caps, u_max_overrides:
        ``flux_caps`` maps ``{rxn_id: max_flux}`` and converts physical flux ceilings to
        normalized ``u_max`` relative to ``v_ref``; ``u_max_overrides`` sets ``u_max``
        directly in normalized control units (takes precedence over ``flux_caps``).
    propagate_exchange_caps, exchange_cap_headroom, unconstrained_bound_threshold:
        When ``True``, tight finite exchange bounds propagate into ``u_max`` on uniquely
        linked internal transport reactions with multiplicative ``exchange_cap_headroom``.
    controllable_reactions:
        Optional subset of active internal reaction IDs assigned control inputs ``u``.
        Defaults to all active internal reactions.
    x_min_default, x_min_overrides, x_max_default, x_max_overrides, xr_func:
        Lower/upper normalized metabolite state bounds and optional reference trajectory ``xr_func(t)``.

    Returns
    -------
    FECSystem
        Steady-state FEC system whose ``metadata`` dict includes:
        ``model_id``, ``pfba_objective``, ``state_index`` (``{met_id: i}``),
        ``flux_index`` (``{rxn_id: j}``), ``control_index`` (``{rxn_id: k}``),
        ``controllable_reactions``, ``flipped_reactions`` (reactions reversed so ``v_ref > 0``),
        ``disturbance_reactions``, ``w0``, ``v_ref``, ``inferred_caps``,
        ``buffered_metabolites``, ``steady_state_residual``, and ``steady_state_rel_residual``.
    """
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

    boundary_ids = _get_boundary_ids(m)
    active = [r for r in m.reactions if abs(v_map[r.id]) > flux_tol]
    ex_rxns = [r for r in active if _is_exchange_reaction(r, boundary_ids)]
    dist_set = set(disturbance_reactions)
    active_by_id = {r.id: r for r in active}

    dist_rxns = []
    for rid in disturbance_reactions:
        if rid not in active_by_id:
            raise ValueError(f"Disturbance reaction '{rid}' is missing or inactive (|v| <= {flux_tol}).")
        dist_rxns.append(active_by_id[rid])

    int_rxns = sorted(
        [r for r in active if not _is_exchange_reaction(r, boundary_ids) and r.id not in dist_set],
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
    v_scale = max(1.0, float(np.linalg.norm(np.concatenate([v_ref, w0]))))
    ss_rel_tol = max(1e-7, 10.0 * float(flux_tol))
    if ss_res / v_scale >= ss_rel_tol:
        raise RuntimeError(
            f"Steady-state balance failed for '{m.id}': "
            f"||S v + Sw w|| = {ss_res:.3e} (relative {ss_res / v_scale:.3e} >= {ss_rel_tol:.1e})"
        )

    if controllable_reactions is None:
        ctrl_rxn_ids = [r.id for r in int_rxns]
    else:
        ctrl_rxn_ids = list(controllable_reactions)
        if not ctrl_rxn_ids:
            raise ValueError("controllable_reactions must be non-empty when specified.")
        if len(set(ctrl_rxn_ids)) != len(ctrl_rxn_ids):
            raise ValueError("controllable_reactions contains duplicate reaction IDs.")
        for rid in ctrl_rxn_ids:
            if rid not in rxn_idx:
                raise KeyError(f"Controllable reaction '{rid}' not found among active internal reactions.")

    nu = len(ctrl_rxn_ids)
    ctrl_idx = {rid: k for k, rid in enumerate(ctrl_rxn_ids)}
    HB = np.zeros((nv, nu), dtype=float)
    for k, rid in enumerate(ctrl_rxn_ids):
        HB[rxn_idx[rid], k] = 1.0

    u_max = np.full(nu, float(u_max_default), dtype=float)
    inferred_caps: dict[str, float] = {}
    if propagate_exchange_caps:
        bound_thresh = (
            _infer_unconstrained_bound_threshold(m)
            if unconstrained_bound_threshold is None
            else float(unconstrained_bound_threshold)
        )
        for ex in ex_rxns:
            v_ex = v_map[ex.id]
            bound = ex.lower_bound if v_ex < 0.0 else ex.upper_bound
            if not np.isfinite(bound) or abs(bound) >= bound_thresh or len(ex.metabolites) != 1:
                continue
            met_e = next(iter(ex.metabolites))
            linked = [r for r in int_rxns if met_e in r.metabolites]
            if len(linked) == 1 and linked[0].id in ctrl_idx:
                rid = linked[0].id
                j = rxn_idx[rid]
                k = ctrl_idx[rid]
                v_cap = exchange_cap_headroom * abs(float(bound))
                cap_u = _flux_cap_to_u_max(u0_val, v_cap, v_ref[j])
                u_max[k] = min(u_max[k], cap_u)
                inferred_caps[rid] = float(u_max[k])

    if flux_caps:
        for rid, v_cap in flux_caps.items():
            if rid not in rxn_idx:
                raise KeyError(f"flux_caps reaction '{rid}' not found among active internal reactions.")
            if rid not in ctrl_idx:
                raise ValueError(f"flux_caps reaction '{rid}' is not in controllable_reactions.")
            if float(v_cap) <= 0.0:
                raise ValueError(f"flux_caps['{rid}'] must be positive; got {v_cap}.")
            j = rxn_idx[rid]
            k = ctrl_idx[rid]
            u_max[k] = _flux_cap_to_u_max(u0_val, float(v_cap), v_ref[j])

    if u_max_overrides:
        for rid, val in u_max_overrides.items():
            if rid not in rxn_idx:
                raise KeyError(f"u_max_overrides reaction '{rid}' not found among active internal reactions.")
            if rid not in ctrl_idx:
                raise ValueError(f"u_max_overrides reaction '{rid}' is not in controllable_reactions.")
            if float(val) <= 0.0:
                raise ValueError(f"u_max_overrides['{rid}'] must be positive; got {val}.")
            u_max[ctrl_idx[rid]] = float(val)

    x0 = np.ones(nx, dtype=float)
    u0 = np.full(nu, float(u0_val), dtype=float)
    v_std = v_ref / np.exp(HA @ np.log(x0) + HB @ np.log(u0))

    x_min = np.full(nx, float(x_min_default), dtype=float)
    if x_min_overrides:
        for mid, val in x_min_overrides.items():
            if mid not in met_idx:
                raise KeyError(f"x_min_overrides metabolite '{mid}' not found among dynamic metabolites.")
            if float(val) <= 0.0:
                raise ValueError(f"x_min_overrides['{mid}'] must be positive; got {val}.")
            x_min[met_idx[mid]] = float(val)

    x_max = np.full(nx, float(x_max_default), dtype=float)
    if x_max_overrides:
        for mid, val in x_max_overrides.items():
            if mid not in met_idx:
                raise KeyError(f"x_max_overrides metabolite '{mid}' not found among dynamic metabolites.")
            if float(val) <= 0.0:
                raise ValueError(f"x_max_overrides['{mid}'] must be positive; got {val}.")
            x_max[met_idx[mid]] = float(val)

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
        "control_index": ctrl_idx,
        "controllable_reactions": ctrl_rxn_ids,
        "flipped_reactions": flipped_reactions,
        "disturbance_reactions": list(disturbance_reactions),
        "w0": w0.tolist(),
        "v_ref": v_ref.tolist(),
        "inferred_caps": inferred_caps,
        "buffered_metabolites": sorted(buffered_set),
        "steady_state_residual": ss_res,
        "steady_state_rel_residual": ss_res / v_scale,
    }

    return FECSystem(
        name=name or f"COBRA-{getattr(m, 'id', 'model')}",
        S=S,
        Sw=Sw,
        HA=HA,
        HB=HB,
        v_std=v_std,
        w_func=eff_w_func,
        state_names=[met.id for met in mets],
        flux_names=[r.id for r in int_rxns],
        x0=x0,
        u0=u0,
        xr_func=eff_xr_func,
        x_min=x_min,
        x_max=x_max,
        u_min=np.full(nu, float(u_min_val), dtype=float),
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

    u0_val = 0.5
    u_max_overrides: dict[str, float] = {}
    if abs(v_map.get("EX_o2_e", 0.0)) >= 0.99 * abs(o2_uptake_cap):
        for rid in ("O2t", "CYTBD", "NADH16"):
            if abs(v_map.get(rid, 0.0)) > 1e-6:
                u_max_overrides[rid] = u0_val * float(respiratory_headroom)
    if abs(v_map.get("EX_glc__D_e", 0.0)) >= 0.99 * abs(glc_uptake_cap):
        if abs(v_map.get("GLCpts", 0.0)) > 1e-6:
            u_max_overrides["GLCpts"] = u0_val * 1.02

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
