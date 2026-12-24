"""Kinetic parameter & reaction-order polyhedron bridge for OpenFEC-Bench Phase 2."""

from __future__ import annotations

from dataclasses import replace
from typing import Any, Mapping, Sequence

import numpy as np

from .core import FECSystem


def michaelis_menten_elasticity(x_over_km: float | np.ndarray) -> float | np.ndarray:
    """Compute local Michaelis-Menten substrate elasticity 1 / (1 + x / K_m)."""
    arr = np.asarray(x_over_km, dtype=float)
    if np.any(arr < 0.0):
        raise ValueError("x_over_km must be non-negative.")
    eps = 1.0 / (1.0 + arr)
    return float(eps) if np.ndim(x_over_km) == 0 else eps


def sample_kinetic_draw(
    base_sys: FECSystem,
    rng: np.random.Generator,
    *,
    eps_range: tuple[float, float] = (0.15, 1.0),
    pfk_atp_range: tuple[float, float] = (-1.2, 0.8),
    pyk_fbp_range: tuple[float, float] = (0.0, 1.2),
    headroom_range: tuple[float, float] = (1.2, 3.0),
    preserve_capped_threshold: float = 0.60,
) -> tuple[FECSystem, dict[str, float]]:
    """Sample a randomized kinetic parameter set within feasible elasticity/headroom bounds.

    Because base_sys.x0 == 1 (log(x0) == 0), scaling HA and u_max preserves the exact
    steady-state operating point (x0, u0).
    """
    HA_new = base_sys.HA.copy()
    u_max_new = (
        base_sys.u_max.copy()
        if base_sys.u_max is not None
        else np.full(base_sys.nu, 2.5, dtype=float)
    )

    sampled_eps: list[float] = []
    eps_lo, eps_hi = float(eps_range[0]), float(eps_range[1])
    for j in range(base_sys.nv):
        pos_idx = np.where(HA_new[j, :] > 0.0)[0]
        if pos_idx.size == 0:
            continue
        if pos_idx.size > 3:
            factor = float(rng.uniform(eps_lo, eps_hi))
            HA_new[j, pos_idx] *= factor
            sampled_eps.append(factor)
        else:
            factors = rng.uniform(eps_lo, eps_hi, size=pos_idx.size)
            HA_new[j, pos_idx] *= factors
            sampled_eps.extend(float(f) for f in factors)

    rxn_idx = base_sys.metadata.get("flux_index") or {
        r: j for j, r in enumerate(base_sys.flux_names)
    }
    met_idx = base_sys.metadata.get("state_index") or {
        m: i for i, m in enumerate(base_sys.state_names)
    }

    pfk_atp_val = float("nan")
    if "PFK" in rxn_idx and "atp_c" in met_idx:
        pfk_atp_val = float(rng.uniform(pfk_atp_range[0], pfk_atp_range[1]))
        HA_new[rxn_idx["PFK"], met_idx["atp_c"]] = pfk_atp_val

    pyk_fbp_val = float("nan")
    if "PYK" in rxn_idx and "fdp_c" in met_idx:
        pyk_fbp_val = float(rng.uniform(pyk_fbp_range[0], pyk_fbp_range[1]))
        HA_new[rxn_idx["PYK"], met_idx["fdp_c"]] = pyk_fbp_val

    log_lo, log_hi = np.log(float(headroom_range[0])), np.log(float(headroom_range[1]))
    headrooms: list[float] = []
    for j in range(base_sys.nu):
        if u_max_new[j] > preserve_capped_threshold:
            hr = float(np.exp(rng.uniform(log_lo, log_hi)))
            u_max_new[j] = float(base_sys.u0[j] * hr)
            headrooms.append(hr)

    draw_summary = {
        "mean_sub_elasticity": float(np.mean(sampled_eps)) if sampled_eps else 1.0,
        "pfk_atp_elasticity": pfk_atp_val,
        "pyk_fbp_elasticity": pyk_fbp_val,
        "median_headroom": float(np.median(headrooms)) if headrooms else 1.0,
    }
    new_sys = replace(base_sys, HA=HA_new, u_max=u_max_new)
    return new_sys, draw_summary


def apply_kinetic_table(
    base_sys: FECSystem,
    rows: Sequence[Mapping[str, Any]],
    *,
    default_x_mM: float = 1.0,
) -> FECSystem:
    """Apply Track 2 enzyme kinetics predictions (CatPred/UniKP/CataPro) to an FECSystem.

    Each row mapping requires ``reaction_id`` and may include:
      - ``km_mM`` (with optional ``substrate_id`` and optional ``x_mM``)
      - ``vmax_ratio`` (ratio of kcat*E_max / v_ref, used to set u_max)
      - ``allosteric_met`` + ``allosteric_elasticity``
    """
    HA_new = base_sys.HA.copy()
    u_max_new = (
        base_sys.u_max.copy()
        if base_sys.u_max is not None
        else np.full(base_sys.nu, 2.5, dtype=float)
    )
    rxn_idx = base_sys.metadata.get("flux_index") or {
        r: j for j, r in enumerate(base_sys.flux_names)
    }
    met_idx = base_sys.metadata.get("state_index") or {
        m: i for i, m in enumerate(base_sys.state_names)
    }

    for row in rows:
        rid = str(row["reaction_id"])
        if rid not in rxn_idx:
            continue
        j = rxn_idx[rid]

        km = row.get("km_mM")
        if km is not None:
            km_val = float(km)
            if km_val <= 0.0:
                raise ValueError(f"km_mM must be positive for reaction '{rid}'.")
            x_val = float(row.get("x_mM", default_x_mM))
            eps = float(michaelis_menten_elasticity(x_val / km_val))
            sub_id = row.get("substrate_id")
            if sub_id is not None:
                if str(sub_id) in met_idx:
                    HA_new[j, met_idx[str(sub_id)]] = eps
            else:
                pos_idx = np.where(HA_new[j, :] > 0.0)[0]
                if pos_idx.size > 0:
                    HA_new[j, pos_idx] *= eps

        vmax_ratio = row.get("vmax_ratio")
        if vmax_ratio is not None:
            ratio = max(1.01, float(vmax_ratio))
            u_max_new[j] = float(base_sys.u0[j] * ratio)

        allo_met = row.get("allosteric_met")
        allo_eps = row.get("allosteric_elasticity")
        if allo_met is not None and allo_eps is not None and str(allo_met) in met_idx:
            HA_new[j, met_idx[str(allo_met)]] = float(allo_eps)

    return replace(base_sys, HA=HA_new, u_max=u_max_new)
