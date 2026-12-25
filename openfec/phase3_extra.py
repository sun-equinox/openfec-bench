"""Extra ultra-dense Phase 3 modules (52,600+ job target): 4D E. coli cube, CatPred iML1515/core, Aux 2/3."""

from __future__ import annotations

import dataclasses
import json
import time
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd

from .cobra_adapter import build_ecoli_core_overflow, load_cobra_model
from .core import simulate_fec
from .kinetics import apply_kinetic_table, michaelis_menten_elasticity
from .multispecies import build_species_fec_system, load_bigg_model
from .systems import build_microbial_crossfeeding, build_mito_energy_coupling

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


def build_ecoli_4d_jobs(mode: str) -> list[dict[str, Any]]:
    smoke = mode == "smoke"
    o2s = [4.0, 12.0] if smoke else [4.0, 8.0, 12.0, 16.0, 20.0, 22.0]
    shs = [0.4, 1.0] if smoke else np.linspace(0.2, 1.6, 15).tolist()
    rs = [2.0, 20.0] if smoke else np.logspace(np.log10(0.2), np.log10(300.0), 20).tolist()
    subs = [0.5, 1.0] if smoke else np.linspace(0.15, 1.25, 10).tolist()
    return [
        {"o2_cap": float(o), "shock_frac": float(sh), "R_scale": float(rv), "sub_e": float(se)}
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
    w0 = np.asarray(base_s.metadata["w0"], dtype=float)
    step = float(job["shock_frac"])
    s = dataclasses.replace(
        base_s,
        HA=base_s.HA * float(job["sub_e"]),
        w_func=lambda t, wb=w0, st=step: wb * (1.0 + (st if t > 0.0 else 0.0)),
    )
    mi = s.metadata["state_index"]
    qd = np.full(s.nx, 0.05)
    qd[mi["atp_c"]] = 1.0
    if "nadh_c" in mi:
        qd[mi["nadh_c"]] = 0.3
    res = simulate_fec(
        s, Q=qd, R=np.full(s.nu, job["R_scale"]),
        t_init=-0.2, t_end=1.3, dt=0.05, T_horizon=0.3, t_disturb=0.0,
        key_state_idx=mi["atp_c"], discretization="implicit_euler",
    )
    m = res["metrics"]
    return {
        **job,
        "converged": bool(m["converged"]),
        "max_slack": float(m["max_slack"]),
        "atp_min": float(m["key_state_min_post"]),
        "atp_undershoot": float(1.0 - m["key_state_min_post"]),
        "settling_time_2pct": float(m["settling_time_2pct"]),
        "control_effort": float(m["control_effort"]),
        "elapsed_sec": round(time.perf_counter() - t0, 3),
    }


def load_real_step2_kinetics_table(species_key: str) -> list[dict[str, Any]]:
    """Join real Step 2 CatPred predictions onto OpenBiGG input metadata for apply_kinetic_table."""
    km_in = ROOT / "data" / "openbigg_kinetics" / "openbigg_km_input.csv"
    km_pr = ROOT / "results" / "openbigg_kinetics" / "raw_preds" / "preds_catpred_openbigg_km.csv"
    if not (km_in.exists() and km_pr.exists()):
        return []
    df_in = pd.read_csv(km_in)
    df_pr = pd.read_csv(km_pr)
    df = df_in[df_in["species_key"] == species_key].merge(df_pr, on="pair_id", how="inner")
    if "is_primary" in df.columns:
        df = df[df["is_primary"].fillna(True).astype(bool)]
    rows: list[dict[str, Any]] = []
    for _, r in df.iterrows():
        if pd.isna(r.get("pred_log10")):
            continue
        rows.append({
            "reaction_id": str(r["reaction_id"]),
            "substrate_id": str(r["substrate_id"]),
            "km_log10": float(r["pred_log10"]),
            "km_sd_total": float(r["sd_total"]) if pd.notna(r.get("sd_total")) else 0.45,
            "x_mM": 1.0,
        })
    return rows


def build_catpred_closedloop_jobs(mode: str) -> list[dict[str, Any]]:
    smoke = mode == "smoke"
    n_core = 2 if smoke else 200
    r_core = [2.0, 20.0] if smoke else np.logspace(np.log10(0.2), np.log10(300.0), 20).tolist()
    n_iml = 1 if smoke else 200
    r_iml = [10.0] if smoke else np.logspace(np.log10(0.5), np.log10(150.0), 10).tolist()
    jobs = [{"model": "e_coli_core", "draw_id": d, "R_scale": float(rv)} for d in range(n_core) for rv in r_core]
    jobs += [{"model": "iML1515", "draw_id": d, "R_scale": float(rv)} for d in range(n_iml) for rv in r_iml]
    return jobs


_CAT_TABLES: dict[str, list[dict[str, Any]]] = {}


def _get_cat_rows(model_name: str) -> list[dict[str, Any]]:
    if model_name not in _CAT_TABLES:
        if model_name == "e_coli_core":
            p = ROOT / "results" / "track2" / "ecoli_core_catpred_kinetics.csv"
            if p.exists():
                df = pd.read_csv(p)
                df = df[(df["is_primary"].fillna(True)) & (~df["is_membrane_or_cap"].fillna(False))]
                _CAT_TABLES[model_name] = [
                    {
                        "reaction_id": str(r["reaction_id"]),
                        "substrate_id": str(r["substrate_id"]),
                        "km_log10": float(r["km_log10"]),
                        "km_sd_total": float(r["km_sd_total"]),
                        "x_mM": float(r["x_mM_phys"]) if pd.notna(r.get("x_mM_phys")) else 1.0,
                    }
                    for _, r in df.iterrows()
                    if pd.notna(r.get("km_log10"))
                ]
            else:
                _CAT_TABLES[model_name] = []
        else:
            _CAT_TABLES[model_name] = load_real_step2_kinetics_table("ecoli_iML1515")
    return _CAT_TABLES[model_name]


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
    if sampled:
        s = apply_kinetic_table(s, sampled)
    qd = np.full(s.nx, 0.05)
    qd[ki] = 1.0
    res = simulate_fec(
        s, Q=qd, R=np.full(s.nu, job["R_scale"]),
        t_init=-0.2 if model_name == "e_coli_core" else 0.0,
        t_end=t1, dt=dt, T_horizon=th, t_disturb=0.0,
        key_state_idx=ki, discretization="implicit_euler",
    )
    m = res["metrics"]
    return {
        "model": model_name, "draw_id": int(job["draw_id"]), "R_scale": float(job["R_scale"]),
        "nv": s.nv, "n_applied_km": len(sampled),
        "converged": bool(m["converged"]),
        "atp_min": float(m["key_state_min_post"]),
        "atp_undershoot": float(1.0 - m["key_state_min_post"]),
        "control_effort": float(m["control_effort"]),
        "settling_time_2pct": float(m["settling_time_2pct"]),
        "elapsed_sec": round(time.perf_counter() - t0, 3),
    }


def build_aux_ultra_jobs(mode: str) -> list[dict[str, Any]]:
    smoke = mode == "smoke"
    if smoke:
        return [
            {"sub": "sys2", "p1": 2.0, "p2": 0.3, "p3": 1.0},
            {"sub": "sys2", "p1": 10.0, "p2": 0.6, "p3": 2.0},
            {"sub": "sys3", "p1": 2.0, "p2": 0.3, "p3": 0.55},
            {"sub": "sys3", "p1": 15.0, "p2": 0.6, "p3": 1.2},
        ]
    jobs: list[dict[str, Any]] = []
    # 10,000 Sys2 jobs: 25 ratios x 20 shocks x 20 r_base
    for rt in np.logspace(np.log10(0.1), np.log10(80.0), 25):
        for sh in np.linspace(0.05, 0.85, 20):
            for rb in np.logspace(np.log10(0.5), np.log10(20.0), 20):
                jobs.append({"sub": "sys2", "p1": float(rt), "p2": float(sh), "p3": float(rb)})
    # 10,000 Sys3 jobs: 25 r_oxp x 20 caps x 20 shocks
    for ro in np.logspace(np.log10(0.3), np.log10(150.0), 25):
        for cp in np.linspace(0.51, 1.8, 20):
            for sh in np.linspace(0.1, 0.85, 20):
                jobs.append({"sub": "sys3", "p1": float(ro), "p2": float(sh), "p3": float(cp)})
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
    res = simulate_fec(s, Q=q, R=r, t_init=-1.0, t_end=10.0, dt=0.05, T_horizon=0.8, t_disturb=0.0, key_state_idx=ki)
    m = res["metrics"]
    return {
        **job,
        "converged": bool(m["converged"]),
        "key_min": float(m["key_state_min_post"]),
        "control_effort": float(m["control_effort"]),
        "settling_time_2pct": float(m["settling_time_2pct"]),
    }
