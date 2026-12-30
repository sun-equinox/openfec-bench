"""Extra ultra-dense Phase 3 modules (52,600+ job target): 4D E. coli cube, CatPred iML1515/core, Aux 2/3."""

from __future__ import annotations

import dataclasses
import json
import logging
import time
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd

from .cobra_adapter import build_ecoli_core_overflow, load_cobra_model
from .core import simulate_fec
from .external_data import (
    DATA_DIR_HINT,
    load_curated_concentrations,
    load_domain_median_concentration,
    load_gotenzymes2_kinetics as _ext_load_gotenzymes2_kinetics,
    load_ich360_kinetics as _ext_load_ich360_kinetics,
    lookup_concentration,
    resolve_data_dir,
)
from .kinetics import apply_kinetic_table, michaelis_menten_elasticity
from .multispecies import build_species_fec_system, load_bigg_model
from .systems import build_microbial_crossfeeding, build_mito_energy_coupling

logger = logging.getLogger(__name__)
ROOT = Path(__file__).resolve().parent.parent
_REF_CACHE: dict[tuple[str, float], tuple[Any, dict[str, float]]] = {}


def _get_ecoli_ref(o2_cap: float) -> tuple[Any, dict[str, float]]:
    key = ("e_coli_core", float(o2_cap))
    if key not in _REF_CACHE:
        from cobra.flux_analysis import pfba

        m = load_cobra_model("textbook")
        m.reactions.EX_o2_e.lower_bound = -abs(float(o2_cap))
        m.reactions.EX_glc__D_e.lower_bound = -10.0
        sol = pfba(m)
        if sol.status != "optimal":
            raise RuntimeError(f"pFBA failed for o2={o2_cap}")
        _REF_CACHE[key] = (m, {r.id: float(sol.fluxes[r.id]) for r in m.reactions})
    return _REF_CACHE[key]


def _get_iml_ref() -> tuple[Any, dict[str, float]]:
    key = ("iML1515", 0.0)
    if key not in _REF_CACHE:
        from cobra.flux_analysis import pfba

        m = load_bigg_model("iML1515")
        sol = pfba(m)
        if sol.status != "optimal":
            raise RuntimeError("pFBA failed for iML1515")
        _REF_CACHE[key] = (m, {r.id: float(sol.fluxes[r.id]) for r in m.reactions})
    return _REF_CACHE[key]


def _validate_ode_space(ode_space: str) -> str:
    val = str(ode_space).strip().lower()
    if val not in ("linear", "log"):
        raise ValueError(f"Unknown ode_space {ode_space!r}; expected 'linear' or 'log'.")
    return val


def build_ecoli_4d_jobs(mode: str, *, ode_space: str = "linear") -> list[dict[str, Any]]:
    ode = _validate_ode_space(ode_space)
    smoke = mode == "smoke"
    o2s = [4.0, 12.0] if smoke else [4.0, 8.0, 12.0, 16.0, 20.0, 22.0]
    shs = [0.4, 1.0] if smoke else np.linspace(0.2, 1.6, 15).tolist()
    rs = [2.0, 20.0] if smoke else np.logspace(np.log10(0.2), np.log10(300.0), 20).tolist()
    subs = [0.5, 1.0] if smoke else np.linspace(0.15, 1.25, 10).tolist()
    return [
        {"o2_cap": float(o), "shock_frac": float(sh), "R_scale": float(rv), "sub_e": float(se), "ode_space": ode}
        for o in o2s for sh in shs for rv in rs for se in subs
    ]


_ECOLI_BASE_SYS: dict[float, Any] = {}
_IML_BASE_SYS: dict[str, Any] = {}


def _get_ecoli_base_sys(o2_cap: float) -> Any:
    key = float(o2_cap)
    if key not in _ECOLI_BASE_SYS:
        bm, v_map = _get_ecoli_ref(key)
        _ECOLI_BASE_SYS[key] = build_ecoli_core_overflow(
            o2_uptake_cap=key, atpm_shock_frac=0.0, substrate_elasticity=1.0,
            base_model=bm, reference_fluxes=v_map,
        )
    return _ECOLI_BASE_SYS[key]


def _get_iml_base_sys() -> tuple[Any, str]:
    if "sys" not in _IML_BASE_SYS:
        bm, v_map = _get_iml_ref()
        s, _, km = build_species_fec_system("iML1515", shock_frac=0.6, base_model=bm, reference_fluxes=v_map)
        _IML_BASE_SYS["sys"] = (s, km)
    return _IML_BASE_SYS["sys"]


def run_ecoli_4d_job(job: dict[str, Any]) -> dict[str, Any]:
    t0 = time.perf_counter()
    base_s = _get_ecoli_base_sys(job["o2_cap"])
    v_ref = base_s.flux(base_s.x0, base_s.u0)
    w0 = np.asarray(base_s.metadata["w0"], dtype=float)
    step = float(job["shock_frac"])
    s = dataclasses.replace(
        base_s,
        HA=base_s.HA * float(job["sub_e"]),
        w_func=lambda t, wb=w0, st=step: wb * (1.0 + (st if t > 0.0 else 0.0)),
    )
    s.recalibrate_v_std(v_ref)
    mi = s.metadata["state_index"]
    qd = np.full(s.nx, 0.05)
    qd[mi["atp_c"]] = 1.0
    if "nadh_c" in mi:
        qd[mi["nadh_c"]] = 0.3
    ode_space = _validate_ode_space(str(job.get("ode_space", "linear")))
    res = simulate_fec(
        s, Q=qd, R=np.full(s.nu, job["R_scale"]),
        t_init=-0.2, t_end=1.3, dt=0.05, T_horizon=0.3, t_disturb=0.0,
        key_state_idx=mi["atp_c"], discretization="implicit_euler",
        ode_space=ode_space,
    )
    m = res["metrics"]
    return {
        **job,
        "ode_space": ode_space,
        "converged": bool(m["converged"]),
        "max_slack": float(m["max_slack"]),
        "atp_min": float(m["key_state_min_post"]),
        "atp_undershoot": float(1.0 - m["key_state_min_post"]),
        "settling_time_2pct": float(m["settling_time_2pct"]),
        "control_effort": float(m["control_effort"]),
        "elapsed_sec": round(time.perf_counter() - t0, 3),
    }


def _organism_for_species_key(species_key: str) -> str:
    sk = species_key.lower()
    if "yeast" in sk or "imm904" in sk:
        return "yeast"
    if "human" in sk or "rbc" in sk or "mammalian" in sk:
        return "mammalian"
    return "ecoli"


def load_real_step2_kinetics_table(species_key: str) -> list[dict[str, Any]]:
    """Join real Step 2 CatPred predictions onto OpenBiGG input metadata for apply_kinetic_table.

    Uses curated intracellular metabolite concentrations (Bennett 2009 + Park 2016)
    via ``load_curated_concentrations`` + ``lookup_concentration``.
    """
    km_in = resolve_data_dir() / "openbigg_kinetics" / "openbigg_km_input.csv"
    km_pr = ROOT / "results" / "openbigg_kinetics" / "raw_preds" / "preds_catpred_openbigg_km.csv"
    missing = [str(p) for p in (km_in, km_pr) if not p.exists()]
    if missing:
        logger.warning(
            "OpenBiGG CatPred kinetics CSV(s) missing for '%s': %s. "
            "Returning empty kinetic table (downstream catpred_mean/catpred_uq runs will fall back "
            "to baseline HA=1). %s",
            species_key,
            ", ".join(missing),
            DATA_DIR_HINT,
        )
        return []
    df_in = pd.read_csv(km_in)
    df_pr = pd.read_csv(km_pr)
    df = df_in[df_in["species_key"] == species_key].merge(df_pr, on="pair_id", how="inner")
    if "is_primary" in df.columns:
        df = df[df["is_primary"].fillna(True).astype(bool)]
    org = _organism_for_species_key(species_key)
    conc_map = load_curated_concentrations(org, include_base_ids=True)
    fallback_x = load_domain_median_concentration(org)
    rows: list[dict[str, Any]] = []
    for _, r in df.iterrows():
        if pd.isna(r.get("pred_log10")):
            continue
        sub_id = str(r["substrate_id"])
        km_log10 = float(r["pred_log10"])
        km_mM = float(10.0 ** km_log10)
        x_val = lookup_concentration(sub_id, conc_map, default=fallback_x)
        rows.append({
            "reaction_id": str(r["reaction_id"]),
            "substrate_id": sub_id,
            "km_mM": km_mM,
            "km_log10": km_log10,
            "km_sd_total": float(r["sd_total"]) if pd.notna(r.get("sd_total")) else 0.45,
            "x_mM": x_val,
            "eps_mm": float(michaelis_menten_elasticity(x_val / km_mM)),
        })
    return rows


def load_gotenzymes2_kinetics(
    model_id: str,
    *,
    organism: str = "ecoli",
    default_x_mM: float | None = None,
    max_kcat_s1: float | None = None,
) -> list[dict[str, Any]]:
    """Load GotEnzymes2 Km kinetics for ``model_id`` formatted for ``apply_kinetic_table``.

    Note: Decoupled FEC-MPC uses ``km_mM`` only (not ``kcat_s1``). Pass opt-in
    ``max_kcat_s1`` (default ``None``) to exclude rows with ``kcat_s1 > max_kcat_s1``
    (e.g., ``1e4`` s^-1 to guard against GotEnzymes2 outliers like ``STM_v1_0`` ``TKT2``
    at ``104,000 s^-1``) before aggregating median ``km_mM`` per ``(reaction_id, substrate_id)``.
    """
    if max_kcat_s1 is not None and float(max_kcat_s1) <= 0.0:
        raise ValueError(f"max_kcat_s1 must be positive when set; got {max_kcat_s1!r}")
    df = _ext_load_gotenzymes2_kinetics(model_id)
    if df.empty:
        return []
    df = df.dropna(subset=["reaction_id", "substrate_id", "km_mM"]).copy()
    df["km_mM"] = pd.to_numeric(df["km_mM"], errors="coerce")
    df = df[np.isfinite(df["km_mM"]) & (df["km_mM"] > 0.0)]
    if max_kcat_s1 is not None and "kcat_s1" in df.columns and not df.empty:
        kcat_vals = pd.to_numeric(df["kcat_s1"], errors="coerce")
        df = df[~(kcat_vals.notna() & (kcat_vals > float(max_kcat_s1)))].copy()
    if df.empty:
        return []
    conc_map = load_curated_concentrations(organism, include_base_ids=True)
    fallback_x = (
        float(default_x_mM)
        if default_x_mM is not None
        else load_domain_median_concentration(organism)
    )
    rows: list[dict[str, Any]] = []
    for (rid, sid), grp in df.groupby(["reaction_id", "substrate_id"], sort=True):
        km_med = float(np.median(grp["km_mM"].to_numpy(dtype=float)))
        sub_id = str(sid)
        x_val = lookup_concentration(sub_id, conc_map, default=fallback_x)
        rows.append({
            "reaction_id": str(rid),
            "substrate_id": sub_id,
            "km_mM": km_med,
            "km_log10": float(np.log10(km_med)),
            "x_mM": x_val,
            "eps_mm": float(michaelis_menten_elasticity(x_val / km_med)),
        })
    return rows


def load_ich360_kinetics(
    *,
    referenced_only: bool = True,
    organism: str = "ecoli",
    default_x_mM: float | None = None,
) -> list[dict[str, Any]]:
    """Load curated experimental iCH360 kinetics formatted for ``apply_kinetic_table``.

    Parameters
    ----------
    referenced_only:
        If True, retain only entries with ``km_has_ref == True`` (literature-referenced Km).
        If False, include all finite positive Km entries in ``ich360_curated_kinetics.csv``.
    """
    df = _ext_load_ich360_kinetics()
    if df.empty:
        return []
    if referenced_only and "km_has_ref" in df.columns:
        df = df[df["km_has_ref"].fillna(False).astype(bool)].copy()
    rid_col = "base_reaction_id" if "base_reaction_id" in df.columns else "reaction_id"
    df = df.dropna(subset=[rid_col, "substrate_id", "km_mM"]).copy()
    df["km_mM"] = pd.to_numeric(df["km_mM"], errors="coerce")
    df = df[np.isfinite(df["km_mM"]) & (df["km_mM"] > 0.0)]
    if df.empty:
        return []
    conc_map = load_curated_concentrations(organism, include_base_ids=True)
    fallback_x = (
        float(default_x_mM)
        if default_x_mM is not None
        else load_domain_median_concentration(organism)
    )
    rows: list[dict[str, Any]] = []
    for (rid, sid), grp in df.groupby([rid_col, "substrate_id"], sort=True):
        km_med = float(np.median(grp["km_mM"].to_numpy(dtype=float)))
        sub_id = str(sid)
        x_val = lookup_concentration(sub_id, conc_map, default=fallback_x)
        rows.append({
            "reaction_id": str(rid),
            "substrate_id": sub_id,
            "km_mM": km_med,
            "km_log10": float(np.log10(km_med)),
            "x_mM": x_val,
            "eps_mm": float(michaelis_menten_elasticity(x_val / km_med)),
        })
    return rows


def filter_substrate_kinetic_rows(base_sys: Any, rows: list[dict[str, Any]]) -> list[dict[str, Any]]:
    """Keep only kinetic rows whose (reaction_id, substrate_id) is an active substrate in base_sys.HA."""
    rxn_idx = base_sys.metadata.get("flux_index") or {r: j for j, r in enumerate(base_sys.flux_names)}
    met_idx = base_sys.metadata.get("state_index") or {m: i for i, m in enumerate(base_sys.state_names)}
    filtered: list[dict[str, Any]] = []
    for r in rows:
        rid = str(r.get("reaction_id", ""))
        if rid not in rxn_idx:
            continue
        sid = r.get("substrate_id")
        if sid is not None:
            sid_s = str(sid)
            if sid_s not in met_idx:
                continue
            if base_sys.HA[rxn_idx[rid], met_idx[sid_s]] <= 0.0:
                continue
        filtered.append(r)
    return filtered


def build_catpred_closedloop_jobs(mode: str, *, ode_space: str = "linear") -> list[dict[str, Any]]:
    ode = _validate_ode_space(ode_space)
    smoke = mode == "smoke"
    n_core = 2 if smoke else 200
    r_core = [2.0, 20.0] if smoke else np.logspace(np.log10(0.2), np.log10(300.0), 20).tolist()
    n_iml = 1 if smoke else 200
    r_iml = [10.0] if smoke else np.logspace(np.log10(0.5), np.log10(150.0), 10).tolist()
    jobs = [{"model": "e_coli_core", "draw_id": d, "R_scale": float(rv), "ode_space": ode} for d in range(n_core) for rv in r_core]
    jobs += [{"model": "iML1515", "draw_id": d, "R_scale": float(rv), "ode_space": ode} for d in range(n_iml) for rv in r_iml]
    return jobs


_CAT_TABLES: dict[str, list[dict[str, Any]]] = {}


def _get_cat_rows(model_name: str) -> list[dict[str, Any]]:
    if model_name not in _CAT_TABLES:
        if model_name == "e_coli_core":
            p = ROOT / "results" / "track2" / "ecoli_core_catpred_kinetics.csv"
            if p.exists():
                conc_map = load_curated_concentrations("ecoli", include_base_ids=True)
                fallback_x = load_domain_median_concentration("ecoli")
                df = pd.read_csv(p)
                df = df[(df["is_primary"].fillna(True)) & (~df["is_membrane_or_cap"].fillna(False))]
                rows: list[dict[str, Any]] = []
                for _, r in df.iterrows():
                    if pd.isna(r.get("km_log10")):
                        continue
                    sub_id = str(r["substrate_id"])
                    km_log10 = float(r["km_log10"])
                    km_mM = float(10.0 ** km_log10)
                    x_val = (
                        float(r["x_mM_phys"])
                        if pd.notna(r.get("x_mM_phys"))
                        else lookup_concentration(sub_id, conc_map, default=fallback_x)
                    )
                    rows.append(
                        {
                            "reaction_id": str(r["reaction_id"]),
                            "substrate_id": sub_id,
                            "km_mM": km_mM,
                            "km_log10": km_log10,
                            "km_sd_total": float(r["km_sd_total"]) if pd.notna(r.get("km_sd_total")) else 0.45,
                            "x_mM": x_val,
                            "eps_mm": float(michaelis_menten_elasticity(x_val / km_mM)),
                        }
                    )
                _CAT_TABLES[model_name] = rows
            else:
                logger.warning(
                    "Track 2 CatPred kinetics CSV missing for '%s': %s. "
                    "Returning empty kinetic table (runs will fall back to baseline HA=1).",
                    model_name,
                    p,
                )
                _CAT_TABLES[model_name] = []
        else:
            _CAT_TABLES[model_name] = load_real_step2_kinetics_table("ecoli_iML1515")
    return _CAT_TABLES[model_name]


FIVEWAY_SOURCES: tuple[str, ...] = (
    "ideal_ha1",
    "ich360_exp_ref",
    "ich360_exp_all",
    "catpred_mean",
    "catpred_uq",
    "gotenzymes2",
)

_FIVEWAY_TABLE_CACHE: dict[tuple[str, str, float | None], list[dict[str, Any]]] = {}


def _get_fiveway_rows(
    model_name: str,
    kinetics_source: str,
    *,
    max_kcat_s1: float | None = None,
) -> list[dict[str, Any]]:
    if kinetics_source == "ideal_ha1":
        return []
    key = (model_name, kinetics_source, max_kcat_s1)
    if key not in _FIVEWAY_TABLE_CACHE:
        if kinetics_source == "ich360_exp_ref":
            _FIVEWAY_TABLE_CACHE[key] = load_ich360_kinetics(referenced_only=True, organism="ecoli")
        elif kinetics_source == "ich360_exp_all":
            _FIVEWAY_TABLE_CACHE[key] = load_ich360_kinetics(referenced_only=False, organism="ecoli")
        elif kinetics_source in ("catpred_mean", "catpred_uq"):
            _FIVEWAY_TABLE_CACHE[key] = _get_cat_rows(model_name)
        elif kinetics_source == "gotenzymes2":
            _FIVEWAY_TABLE_CACHE[key] = load_gotenzymes2_kinetics(
                model_name, organism="ecoli", max_kcat_s1=max_kcat_s1
            )
        else:
            raise ValueError(f"Unknown kinetics_source: {kinetics_source!r}")
    return _FIVEWAY_TABLE_CACHE[key]


def build_fiveway_closedloop_jobs(
    mode: str = "smoke",
    *,
    ode_space: str = "linear",
    max_kcat_s1: float | None = None,
) -> list[dict[str, Any]]:
    """Build 5-way downstream kinetics closed-loop Pareto jobs on e_coli_core and iML1515.

    Compares ``ideal_ha1``, ``ich360_exp_ref``, ``ich360_exp_all``, ``catpred_mean``,
    ``catpred_uq`` (Monte Carlo draws via ``km_sd_total``), and ``gotenzymes2``.
    """
    ode = _validate_ode_space(ode_space)
    smoke = mode == "smoke"
    r_core = [2.0, 20.0] if smoke else np.logspace(np.log10(0.2), np.log10(300.0), 15).tolist()
    n_uq_core = 2 if smoke else 50
    r_iml = [10.0] if smoke else np.logspace(np.log10(0.5), np.log10(150.0), 10).tolist()
    n_uq_iml = 1 if smoke else 30

    det_sources = ("ideal_ha1", "ich360_exp_ref", "ich360_exp_all", "catpred_mean", "gotenzymes2")
    jobs: list[dict[str, Any]] = []
    for model_name, r_grid, n_uq in (
        ("e_coli_core", r_core, n_uq_core),
        ("iML1515", r_iml, n_uq_iml),
    ):
        for src in det_sources:
            for rv in r_grid:
                job_d: dict[str, Any] = {
                    "model": model_name,
                    "kinetics_source": src,
                    "draw_id": -1,
                    "R_scale": float(rv),
                    "ode_space": ode,
                }
                if max_kcat_s1 is not None:
                    job_d["max_kcat_s1"] = float(max_kcat_s1)
                jobs.append(job_d)
        for d in range(n_uq):
            for rv in r_grid:
                jobs.append({
                    "model": model_name,
                    "kinetics_source": "catpred_uq",
                    "draw_id": int(d),
                    "R_scale": float(rv),
                    "ode_space": ode,
                })
    return jobs


def run_fiveway_closedloop_job(job: dict[str, Any]) -> dict[str, Any]:
    """Execute one 5-way downstream kinetics closed-loop FEC-MPC job."""
    t0 = time.perf_counter()
    model_name = str(job["model"])
    source = str(job["kinetics_source"])
    draw_id = int(job.get("draw_id", -1))

    if model_name == "e_coli_core":
        base_s = _get_ecoli_base_sys(12.0)
        w0 = np.asarray(base_s.metadata["w0"], dtype=float)
        s = dataclasses.replace(base_s, w_func=lambda t, wb=w0: wb * (1.0 + (0.8 if t > 0.0 else 0.0)))
        ki = s.metadata["state_index"]["atp_c"]
        t0_sim, t1_sim, dt, th = -0.2, 1.3, 0.05, 0.3
    elif model_name == "iML1515":
        s, km = _get_iml_base_sys()
        ki = s.metadata["state_index"][km]
        t0_sim, t1_sim, dt, th = 0.0, 0.8, 0.1, 0.3
    else:
        raise ValueError(f"Unsupported model for five-way closed-loop job: {model_name!r}")

    max_kcat_s1 = job.get("max_kcat_s1")
    raw_rows = _get_fiveway_rows(model_name, source, max_kcat_s1=max_kcat_s1)
    if source == "catpred_uq":
        rng = np.random.default_rng(80000 + draw_id)
        rows = [
            {
                "reaction_id": r["reaction_id"],
                "substrate_id": r["substrate_id"],
                "x_mM": r["x_mM"],
                "km_mM": float(10.0 ** (r["km_log10"] + float(rng.normal(0.0, r.get("km_sd_total", 0.45))))),
            }
            for r in raw_rows
        ]
    else:
        rows = raw_rows

    applied_rows = filter_substrate_kinetic_rows(s, rows) if rows else []
    if applied_rows:
        s = apply_kinetic_table(s, applied_rows)
        mean_eps = float(
            np.mean([
                michaelis_menten_elasticity(float(r["x_mM"]) / float(r["km_mM"]))
                for r in applied_rows
                if "km_mM" in r
            ])
        )
    else:
        mean_eps = 1.0

    qd = np.full(s.nx, 0.05, dtype=float)
    qd[ki] = 1.0
    if model_name == "e_coli_core" and "nadh_c" in s.metadata["state_index"]:
        qd[s.metadata["state_index"]["nadh_c"]] = 0.3

    ode_space = _validate_ode_space(str(job.get("ode_space", "linear")))
    res = simulate_fec(
        s,
        Q=qd,
        R=np.full(s.nu, float(job["R_scale"]), dtype=float),
        t_init=t0_sim,
        t_end=t1_sim,
        dt=dt,
        T_horizon=th,
        t_disturb=0.0,
        key_state_idx=ki,
        discretization="implicit_euler",
        ode_space=ode_space,
    )
    m = res["metrics"]
    return {
        "model": model_name,
        "kinetics_source": source,
        "draw_id": draw_id,
        "R_scale": float(job["R_scale"]),
        "ode_space": ode_space,
        "nv": int(s.nv),
        "n_applied_km": int(len(applied_rows)),
        "mean_eps": float(mean_eps),
        "converged": bool(m["converged"]),
        "max_slack": float(m["max_slack"]),
        "atp_min": float(m["key_state_min_post"]),
        "atp_undershoot": float(1.0 - m["key_state_min_post"]),
        "control_effort": float(m["control_effort"]),
        "settling_time_2pct": float(m["settling_time_2pct"]),
        "elapsed_sec": round(time.perf_counter() - t0, 3),
    }


def run_catpred_closedloop_job(job: dict[str, Any]) -> dict[str, Any]:
    t0 = time.perf_counter()
    model_name = job["model"]
    rng = np.random.default_rng(70000 + int(job["draw_id"]))
    base_rows = _get_cat_rows(model_name)
    sampled = [
        {
            "reaction_id": r["reaction_id"],
            "substrate_id": r["substrate_id"],
            "x_mM": r["x_mM"],
            "km_mM": float(10.0 ** (r["km_log10"] + float(rng.normal(0.0, r["km_sd_total"])))),
        }
        for r in base_rows
    ]
    if model_name == "e_coli_core":
        base_s = _get_ecoli_base_sys(12.0)
        w0 = np.asarray(base_s.metadata["w0"], dtype=float)
        s = dataclasses.replace(base_s, w_func=lambda t, wb=w0: wb * (1.0 + (0.8 if t > 0.0 else 0.0)))
        ki = s.metadata["state_index"]["atp_c"]
        dt, t1, th = 0.05, 1.3, 0.3
    else:
        s, km = _get_iml_base_sys()
        ki = s.metadata["state_index"][km]
        dt, t1, th = 0.1, 0.8, 0.3
    applied_rows = filter_substrate_kinetic_rows(s, sampled) if sampled else []
    if applied_rows:
        s = apply_kinetic_table(s, applied_rows)
    qd = np.full(s.nx, 0.05)
    qd[ki] = 1.0
    ode_space = _validate_ode_space(str(job.get("ode_space", "linear")))
    res = simulate_fec(
        s, Q=qd, R=np.full(s.nu, job["R_scale"]),
        t_init=-0.2 if model_name == "e_coli_core" else 0.0,
        t_end=t1, dt=dt, T_horizon=th, t_disturb=0.0,
        key_state_idx=ki, discretization="implicit_euler",
        ode_space=ode_space,
    )
    m = res["metrics"]
    return {
        "model": model_name, "draw_id": int(job["draw_id"]), "R_scale": float(job["R_scale"]),
        "ode_space": ode_space,
        "nv": s.nv, "n_applied_km": int(len(applied_rows)),
        "converged": bool(m["converged"]),
        "atp_min": float(m["key_state_min_post"]),
        "atp_undershoot": float(1.0 - m["key_state_min_post"]),
        "control_effort": float(m["control_effort"]),
        "settling_time_2pct": float(m["settling_time_2pct"]),
        "elapsed_sec": round(time.perf_counter() - t0, 3),
    }


def build_aux_ultra_jobs(mode: str, *, ode_space: str = "linear") -> list[dict[str, Any]]:
    ode = _validate_ode_space(ode_space)
    smoke = mode == "smoke"
    if smoke:
        return [
            {"sub": "sys2", "p1": 2.0, "p2": 0.3, "p3": 1.0, "ode_space": ode},
            {"sub": "sys2", "p1": 10.0, "p2": 0.6, "p3": 2.0, "ode_space": ode},
            {"sub": "sys3", "p1": 2.0, "p2": 0.3, "p3": 0.55, "ode_space": ode},
            {"sub": "sys3", "p1": 15.0, "p2": 0.6, "p3": 1.2, "ode_space": ode},
        ]
    jobs: list[dict[str, Any]] = []
    # 10,000 Sys2 jobs: 25 ratios x 20 shocks x 20 r_base
    for rt in np.logspace(np.log10(0.1), np.log10(80.0), 25):
        for sh in np.linspace(0.05, 0.85, 20):
            for rb in np.logspace(np.log10(0.5), np.log10(20.0), 20):
                jobs.append({"sub": "sys2", "p1": float(rt), "p2": float(sh), "p3": float(rb), "ode_space": ode})
    # 10,000 Sys3 jobs: 25 r_oxp x 20 caps x 20 shocks
    for ro in np.logspace(np.log10(0.3), np.log10(150.0), 25):
        for cp in np.linspace(0.51, 1.8, 20):
            for sh in np.linspace(0.1, 0.85, 20):
                jobs.append({"sub": "sys3", "p1": float(ro), "p2": float(sh), "p3": float(cp), "ode_space": ode})
    return jobs


def run_aux_ultra_job(job: dict[str, Any]) -> dict[str, Any]:
    if job["sub"] == "sys2":
        s = build_microbial_crossfeeding(t_disturb=0.0, shock_sp1=job["p2"], shock_sp2=0.0)
        q = np.diag([0.2, 0.2, 0.4, 0.3])
        r = np.diag([job["p3"], job["p3"], job["p3"] * job["p1"], job["p3"] * job["p1"]])
        ki = 2
    else:
        s = build_mito_energy_coupling(t_disturb=0.0, shock_frac=job["p2"], oxphos_u_max=job["p3"])
        q = np.diag([0.12, 0.12, 0.18, 0.45])
        r = np.diag([2.0, 2.0, 2.0, job["p1"]])
        ki = 3
    ode_space = _validate_ode_space(str(job.get("ode_space", "linear")))
    res = simulate_fec(
        s, Q=q, R=r, t_init=-1.0, t_end=10.0, dt=0.05, T_horizon=0.8,
        t_disturb=0.0, key_state_idx=ki, ode_space=ode_space,
    )
    m = res["metrics"]
    return {
        **job,
        "ode_space": ode_space,
        "converged": bool(m["converged"]),
        "key_min": float(m["key_state_min_post"]),
        "control_effort": float(m["control_effort"]),
        "settling_time_2pct": float(m["settling_time_2pct"]),
    }
