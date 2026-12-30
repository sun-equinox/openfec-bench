"""Kinetic parameter & reaction-order polyhedron bridge for OpenFEC-Bench Phase 2."""

from __future__ import annotations

from dataclasses import replace
import logging
from typing import Any, Mapping, Sequence

import numpy as np

from .core import FECSystem

logger = logging.getLogger(__name__)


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
    preserve_capped_threshold: float | None = None,
) -> tuple[FECSystem, dict[str, float]]:
    """Sample a randomized kinetic parameter set within feasible elasticity/headroom bounds.

    Recalibrates ``v_std`` after modifying ``HA`` so the steady-state operating point
    ``(x0, u0)`` is preserved even when ``x0 != 1``.
    """
    v_ref = base_sys.flux(base_sys.x0, base_sys.u0)
    HA_new = base_sys.HA.copy()
    u_max_new = (
        base_sys.u_max.copy()
        if base_sys.u_max is not None
        else base_sys.u0 * 5.0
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
        cap_thresh = (
            float(base_sys.u0[j] * 1.2)
            if preserve_capped_threshold is None
            else float(preserve_capped_threshold)
        )
        if u_max_new[j] > cap_thresh:
            hr = float(np.exp(rng.uniform(log_lo, log_hi)))
            u_max_new[j] = float(base_sys.u0[j] * hr)
            headrooms.append(hr)

    draw_summary = {
        "mean_sub_elasticity": float(np.mean(sampled_eps)) if sampled_eps else 1.0,
        "pfk_atp_elasticity": pfk_atp_val,
        "pyk_fbp_elasticity": pyk_fbp_val,
        "median_headroom": float(np.median(headrooms)) if headrooms else 1.0,
    }
    new_sys = replace(
        base_sys,
        HA=HA_new,
        u_max=u_max_new,
        metadata=dict(base_sys.metadata),
    )
    new_sys.recalibrate_v_std(v_ref)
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

    Recalibrates ``v_std`` so the steady-state point ``(x0, u0)`` is preserved, logs a
    warning if unknown IDs are skipped, and stores a summary in
    ``metadata['kinetic_table_report']``.
    """
    v_ref = base_sys.flux(base_sys.x0, base_sys.u0)
    HA_new = base_sys.HA.copy()
    u_max_new = (
        base_sys.u_max.copy()
        if base_sys.u_max is not None
        else base_sys.u0 * 5.0
    )
    rxn_idx = base_sys.metadata.get("flux_index") or {
        r: j for j, r in enumerate(base_sys.flux_names)
    }
    met_idx = base_sys.metadata.get("state_index") or {
        m: i for i, m in enumerate(base_sys.state_names)
    }
    ctrl_idx = base_sys.metadata.get("control_index") or (
        rxn_idx if base_sys.nu == base_sys.nv else {}
    )

    if not np.isfinite(float(default_x_mM)) or float(default_x_mM) < 0.0:
        raise ValueError(f"default_x_mM must be finite and non-negative; got {default_x_mM!r}.")

    n_applied_km = 0
    n_applied_vmax = 0
    n_applied_allo = 0
    skipped_reactions: list[str] = []
    skipped_substrates: list[tuple[str, str]] = []
    skipped_allosteric: list[tuple[str, str]] = []
    skipped_vmax_uncontrolled: list[str] = []
    skipped_nonfinite: list[tuple[str, str]] = []

    def _is_nan_scalar(val: Any) -> bool:
        return isinstance(val, (float, np.floating)) and not np.isfinite(float(val))

    for row in rows:
        raw_rid = row.get("reaction_id")
        if raw_rid is None or _is_nan_scalar(raw_rid):
            skipped_nonfinite.append(("<missing>", "reaction_id"))
            continue
        rid = str(raw_rid)
        if rid not in rxn_idx:
            skipped_reactions.append(rid)
            continue
        j = rxn_idx[rid]

        km = row.get("km_mM")
        if km is not None:
            try:
                km_val = float(km)
            except (TypeError, ValueError):
                km_val = float("nan")
            if not np.isfinite(km_val):
                skipped_nonfinite.append((rid, "km_mM"))
            else:
                if km_val <= 0.0:
                    raise ValueError(f"km_mM must be positive for reaction '{rid}'.")
                x_raw = row.get("x_mM", default_x_mM)
                if x_raw is None:
                    x_val = float(default_x_mM)
                else:
                    try:
                        x_val = float(x_raw)
                    except (TypeError, ValueError):
                        x_val = float("nan")
                if not np.isfinite(x_val):
                    skipped_nonfinite.append((rid, "x_mM"))
                else:
                    sub_id = row.get("substrate_id")
                    if _is_nan_scalar(sub_id):
                        skipped_nonfinite.append((rid, "substrate_id"))
                    else:
                        eps = float(michaelis_menten_elasticity(x_val / km_val))
                        if sub_id is not None:
                            sid = str(sub_id)
                            if sid in met_idx:
                                HA_new[j, met_idx[sid]] = eps
                                n_applied_km += 1
                            else:
                                skipped_substrates.append((rid, sid))
                        else:
                            pos_idx = np.where(HA_new[j, :] > 0.0)[0]
                            if pos_idx.size > 0:
                                HA_new[j, pos_idx] *= eps
                                n_applied_km += 1

        vmax_ratio = row.get("vmax_ratio")
        if vmax_ratio is not None:
            try:
                vmax_val = float(vmax_ratio)
            except (TypeError, ValueError):
                vmax_val = float("nan")
            if not np.isfinite(vmax_val):
                skipped_nonfinite.append((rid, "vmax_ratio"))
            elif rid in ctrl_idx:
                k = ctrl_idx[rid]
                ratio = max(1.01, vmax_val)
                u_max_new[k] = float(base_sys.u0[k] * ratio)
                n_applied_vmax += 1
            else:
                skipped_vmax_uncontrolled.append(rid)

        allo_met = row.get("allosteric_met")
        allo_eps = row.get("allosteric_elasticity")
        if allo_met is not None and not _is_nan_scalar(allo_met) and allo_eps is not None:
            try:
                allo_eps_val = float(allo_eps)
            except (TypeError, ValueError):
                allo_eps_val = float("nan")
            if not np.isfinite(allo_eps_val):
                skipped_nonfinite.append((rid, "allosteric_elasticity"))
            else:
                amid = str(allo_met)
                if amid in met_idx:
                    HA_new[j, met_idx[amid]] = allo_eps_val
                    n_applied_allo += 1
                else:
                    skipped_allosteric.append((rid, amid))

    if (
        skipped_reactions
        or skipped_substrates
        or skipped_allosteric
        or skipped_vmax_uncontrolled
        or skipped_nonfinite
    ):
        logger.warning(
            "apply_kinetic_table skipped entries on '%s': "
            "%d unknown reactions, %d unknown substrates, %d unknown allosteric mets, "
            "%d uncontrolled vmax_ratio entries, %d non-finite values.",
            base_sys.name,
            len(skipped_reactions),
            len(skipped_substrates),
            len(skipped_allosteric),
            len(skipped_vmax_uncontrolled),
            len(skipped_nonfinite),
        )

    meta = dict(base_sys.metadata)
    meta["kinetic_table_report"] = {
        "n_rows": len(rows),
        "n_applied_km": n_applied_km,
        "n_applied_vmax": n_applied_vmax,
        "n_applied_allo": n_applied_allo,
        "n_skipped_nonfinite": len(skipped_nonfinite),
        "skipped_reactions": skipped_reactions,
        "skipped_substrates": skipped_substrates,
        "skipped_allosteric": skipped_allosteric,
        "skipped_vmax_uncontrolled": skipped_vmax_uncontrolled,
        "skipped_nonfinite": skipped_nonfinite,
    }
    new_sys = replace(base_sys, HA=HA_new, u_max=u_max_new, metadata=meta)
    new_sys.recalibrate_v_std(v_ref)
    return new_sys
