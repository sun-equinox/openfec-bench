"""Master Phase 3 sweep: cross-species BiGG atlas, scalability (40->900+ rxns), and COBRA-k 3-way."""

from __future__ import annotations

import os

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_v, "1")

import argparse
import json
import sys
import time
import tracemalloc
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from openfec.cobrak_bridge import (
    build_ich360_three_generation_jobs,
    run_ich360_three_generation_job,
    run_three_generation_point,
)
from openfec.core import simulate_fec
import dataclasses
from openfec.multispecies import (
    CATALOG_OUT,
    SPECIES_CONC_ORGANISM,
    apply_gotenzymes2_to_species,
    build_rich_reference_fluxes,
    build_species_fec_system,
    load_bigg_model,
)
from openfec.phase3_extra import (
    build_aux_ultra_jobs,
    build_catpred_closedloop_jobs,
    build_ecoli_4d_jobs,
    build_fiveway_closedloop_jobs,
    run_aux_ultra_job,
    run_catpred_closedloop_job,
    run_ecoli_4d_job,
    run_fiveway_closedloop_job,
)
from openfec.plotting_phase3 import (
    plot_phase3_cobrak_threeway,
    plot_phase3_cross_species,
    plot_phase3_cross_species_dual,
    plot_phase3_scalability,
)

_MODEL_CACHE: dict[str, tuple[Any, dict[str, float]]] = {}


def _get_cached_species(model_id: str) -> tuple[Any, dict[str, float]]:
    if model_id not in _MODEL_CACHE:
        from cobra.flux_analysis import pfba

        m = load_bigg_model(model_id)
        if model_id == "e_coli_core":
            m.reactions.EX_o2_e.lower_bound = -12.0
            m.reactions.EX_glc__D_e.lower_bound = -10.0
        sol = pfba(m)
        if sol.status != "optimal":
            raise RuntimeError(f"pFBA failed for {model_id}: {sol.status}")
        _MODEL_CACHE[model_id] = (m, {r.id: float(sol.fluxes[r.id]) for r in m.reactions})
    return _MODEL_CACHE[model_id]


_BASE_SYS_CACHE: dict[str, tuple[Any, str, str]] = {}
_GE_SYS_CACHE: dict[str, tuple[Any, dict[str, Any], str, str]] = {}


def _get_cached_base_sys(model_id: str) -> tuple[Any, str, str]:
    if model_id not in _BASE_SYS_CACHE:
        base_m, v_map = _get_cached_species(model_id)
        _BASE_SYS_CACHE[model_id] = build_species_fec_system(
            model_id, shock_frac=0.0, sub_elasticity=1.0, base_model=base_m, reference_fluxes=v_map
        )
    return _BASE_SYS_CACHE[model_id]


def _get_cached_gotenzymes2_sys(model_id: str) -> tuple[Any, dict[str, Any], str, str]:
    if model_id not in _GE_SYS_CACHE:
        base_sys, dist_rid, key_met = _get_cached_base_sys(model_id)
        ge_sys, meta = apply_gotenzymes2_to_species(base_sys, model_id)
        _GE_SYS_CACHE[model_id] = (ge_sys, meta, dist_rid, key_met)
    return _GE_SYS_CACHE[model_id]


def _run_cs_dual_job(job: dict[str, Any]) -> dict[str, Any]:
    t0 = time.perf_counter()
    mid = job["model_id"]
    kmode = str(job["kinetics_mode"])
    if kmode == "gotenzymes2":
        base_sys, meta, dist_rid, key_met = _get_cached_gotenzymes2_sys(mid)
        ha_eff = base_sys.HA
    else:
        base_sys, dist_rid, key_met = _get_cached_base_sys(mid)
        meta = {
            "n_applied_pairs": 0,
            "mean_eps": 1.0,
            "conc_organism": SPECIES_CONC_ORGANISM.get(mid, "ecoli"),
            "frac_curated_conc": 0.0,
        }
        ha_eff = base_sys.HA * float(job.get("sub_e", 1.0))

    w0 = np.asarray(base_sys.metadata["w0"], dtype=float)
    step = float(job["shock_frac"])
    sys_obj = dataclasses.replace(
        base_sys,
        HA=ha_eff,
        w_func=lambda t, wb=w0, st=step: wb * (1.0 + (st if t > 0.0 else 0.0)),
    )
    ki = sys_obj.metadata["state_index"][key_met]
    q_diag = np.full(sys_obj.nx, 0.05, dtype=float)
    q_diag[ki] = 1.0
    r_diag = np.full(sys_obj.nu, float(job["R_scale"]), dtype=float)
    disc = "implicit_euler" if sys_obj.nv >= 80 else "van_loan"
    res = simulate_fec(
        sys_obj, Q=q_diag, R=r_diag,
        t_init=job["t_init"], t_end=job["t_end"], dt=job["dt"], T_horizon=job["T_horizon"],
        t_disturb=0.0, key_state_idx=ki, discretization=disc,
    )
    m = res["metrics"]
    return {
        **job,
        "nx": sys_obj.nx,
        "nv": sys_obj.nv,
        "nu": sys_obj.nu,
        "disturbance_rxn": dist_rid,
        "key_met": key_met,
        "conc_organism": meta["conc_organism"],
        "n_applied_pairs": int(meta["n_applied_pairs"]),
        "mean_eps": float(meta["mean_eps"]),
        "frac_curated_conc": float(meta["frac_curated_conc"]),
        "converged": bool(m["converged"]),
        "max_slack": float(m["max_slack"]),
        "key_min": float(m["key_state_min_post"]),
        "key_undershoot": float(1.0 - m["key_state_min_post"]),
        "settling_time_2pct": float(m["settling_time_2pct"]),
        "control_effort": float(m["control_effort"]),
        "elapsed_sec": round(time.perf_counter() - t0, 3),
    }


def _run_cs_job(job: dict[str, Any]) -> dict[str, Any]:
    t0 = time.perf_counter()
    mid = job["model_id"]
    base_sys, dist_rid, key_met = _get_cached_base_sys(mid)
    w0 = np.asarray(base_sys.metadata["w0"], dtype=float)
    step = float(job["shock_frac"])
    sys_obj = dataclasses.replace(
        base_sys,
        HA=base_sys.HA * float(job["sub_e"]),
        w_func=lambda t, wb=w0, st=step: wb * (1.0 + (st if t > 0.0 else 0.0)),
    )
    ki = sys_obj.metadata["state_index"][key_met]
    q_diag = np.full(sys_obj.nx, 0.05, dtype=float)
    q_diag[ki] = 1.0
    r_diag = np.full(sys_obj.nu, float(job["R_scale"]), dtype=float)
    disc = "implicit_euler" if sys_obj.nv >= 80 else "van_loan"
    res = simulate_fec(
        sys_obj, Q=q_diag, R=r_diag,
        t_init=job["t_init"], t_end=job["t_end"], dt=job["dt"], T_horizon=job["T_horizon"],
        t_disturb=0.0, key_state_idx=ki, discretization=disc,
    )
    m = res["metrics"]
    out = {
        **job,
        "nx": sys_obj.nx,
        "nv": sys_obj.nv,
        "nu": sys_obj.nu,
        "disturbance_rxn": dist_rid,
        "key_met": key_met,
        "converged": bool(m["converged"]),
        "max_slack": float(m["max_slack"]),
        "key_min": float(m["key_state_min_post"]),
        "key_undershoot": float(1.0 - m["key_state_min_post"]),
        "settling_time_2pct": float(m["settling_time_2pct"]),
        "control_effort": float(m["control_effort"]),
        "elapsed_sec": round(time.perf_counter() - t0, 3),
    }
    return out


def _run_ck_job(job: dict[str, Any]) -> dict[str, Any]:
    return run_three_generation_point(
        job["o2_cap"], job["atpm_shock_frac"], R_scale=job["R_scale"],
        e_pool_g_gdw=job["e_pool_g_gdw"], dt=job["dt"], t_init=job["t_init"],
        t_end=job["t_end"], T_horizon=job["T_horizon"],
    )


def _run_scalability_suite(mode: str) -> pd.DataFrame:
    smoke = mode == "smoke"
    targets = (
        [("e_coli_core", "e_coli_core", False), ("iAB_RBC_283", "iAB_RBC_283", False), ("iIT341", "iIT341", False), ("iML1515_rich", "iML1515", True)]
        if smoke
        else [
            ("e_coli_core", "e_coli_core", False), ("iAB_RBC_283", "iAB_RBC_283", False),
            ("iIT341", "iIT341", False), ("iSB619", "iSB619", False),
            ("iYO844", "iYO844", False), ("iMM904_rich", "iMM904", True),
            ("iML1515_rich", "iML1515", True), ("iJN1463_rich", "iJN1463", True),
        ]
    )
    rows: list[dict[str, Any]] = []
    for label, mid, rich in targets:
        try:
            m = load_bigg_model(mid)
            v_map = build_rich_reference_fluxes(m, n_samples=6 if smoke else 12) if rich else None
            sys_obj, _, key_met = build_species_fec_system(mid, shock_frac=0.5, base_model=m, reference_fluxes=v_map)
            ki = sys_obj.metadata["state_index"][key_met]
            q_diag = np.full(sys_obj.nx, 0.05, dtype=float)
            q_diag[ki] = 1.0
            r_diag = np.full(sys_obj.nu, 10.0, dtype=float)

            # Cap dt/horizon cleanly for ultra-large networks so OSQP stays crisp
            dt = 0.05 if sys_obj.nv < 400 else 0.1
            th = 0.25 if sys_obj.nv < 400 else 0.3
            t_end = 0.25 if smoke else 0.6
            n_steps = max(1, int(round(t_end / dt)))
            n_h = max(1, int(round(th / dt)))
            nz = sys_obj.nx * (n_h + 1) + sys_obj.nu * n_h + sys_obj.nx * n_h
            methods = ("van_loan", "implicit_euler") if sys_obj.nv <= 300 else ("implicit_euler",)
            for method in methods:
                tracemalloc.start()
                t0 = time.perf_counter()
                res = simulate_fec(
                    sys_obj, Q=q_diag, R=r_diag, t_init=0.0, t_end=t_end,
                    dt=dt, T_horizon=th, t_disturb=0.0, key_state_idx=ki, discretization=method,
                )
                total_s = time.perf_counter() - t0
                _, peak_bytes = tracemalloc.get_traced_memory()
                tracemalloc.stop()
                rows.append({
                    "label": label, "model_id": mid, "rich_mode": rich, "method": method,
                    "nx": sys_obj.nx, "nv": sys_obj.nv, "nu": sys_obj.nu, "nz_qp": nz,
                    "n_steps": n_steps, "total_sec": round(total_s, 3),
                    "avg_step_ms": round(1000.0 * total_s / n_steps, 2),
                    "peak_ram_mb": round(peak_bytes / 1e6, 2),
                    "ss_residual": float(sys_obj.metadata["steady_state_residual"]),
                    "converged": bool(res["metrics"]["converged"]),
                })
                print(f"  [Scale] {label:14s} ({method:14s}) | nx={sys_obj.nx:3d}, nv={sys_obj.nv:4d}, nz={nz:5d} | {rows[-1]['avg_step_ms']:7.1f} ms/step | peak={rows[-1]['peak_ram_mb']:6.1f} MB | conv={rows[-1]['converged']}", flush=True)
        except Exception as exc:
            print(f"  [Scale FAIL] {label}: {exc}", flush=True)
    return pd.DataFrame(rows)


def _export_sciml_trajectories(model_ids: list[str], out_npz: Path) -> int:
    payload: dict[str, np.ndarray] = {}
    count = 0
    for mid in model_ids:
        try:
            sys_obj, _, key_met = build_species_fec_system(mid, shock_frac=0.6)
            ki = sys_obj.metadata["state_index"][key_met]
            q_diag = np.full(sys_obj.nx, 0.05)
            q_diag[ki] = 1.0
            res = simulate_fec(
                sys_obj, Q=q_diag, R=np.full(sys_obj.nu, 10.0),
                t_init=-0.25, t_end=1.5, dt=0.05, T_horizon=0.35, t_disturb=0.0,
                key_state_idx=ki, discretization="implicit_euler" if sys_obj.nv >= 80 else "van_loan",
            )
            payload[f"{mid}__t"] = res["t"]
            payload[f"{mid}__x"] = res["x"].astype(np.float32)
            payload[f"{mid}__u"] = res["u"].astype(np.float32)
            payload[f"{mid}__key_idx"] = np.array([ki], dtype=np.int32)
            count += 1
        except Exception:
            continue
    np.savez_compressed(out_npz, **payload)
    return count


def _export_sciml_trajectories_dual(model_ids: list[str], out_npz: Path) -> int:
    payload: dict[str, np.ndarray] = {}
    count = 0
    for mid in model_ids:
        try:
            base_sys, _, key_met = build_species_fec_system(mid, shock_frac=0.6)
            ge_sys, _ = apply_gotenzymes2_to_species(base_sys, mid)
            ki = base_sys.metadata["state_index"][key_met]
            q_diag = np.full(base_sys.nx, 0.05)
            q_diag[ki] = 1.0
            disc = "implicit_euler" if base_sys.nv >= 80 else "van_loan"
            for kmode, s_obj in (("topology", base_sys), ("gotenzymes2", ge_sys)):
                res = simulate_fec(
                    s_obj, Q=q_diag, R=np.full(s_obj.nu, 10.0),
                    t_init=-0.25, t_end=1.5, dt=0.05, T_horizon=0.35, t_disturb=0.0,
                    key_state_idx=ki, discretization=disc,
                )
                payload[f"{mid}__{kmode}__t"] = res["t"]
                payload[f"{mid}__{kmode}__x"] = res["x"].astype(np.float32)
                payload[f"{mid}__{kmode}__u"] = res["u"].astype(np.float32)
                payload[f"{mid}__{kmode}__key_idx"] = np.array([ki], dtype=np.int32)
                count += 1
        except Exception:
            continue
    np.savez_compressed(out_npz, **payload)
    return count


def _write_hf_card(out_dir: Path, summary: dict[str, Any]) -> None:
    card = f"""---
license: mit
task_categories:
- time-series-forecasting
- tabular-regression
tags:
- biology
- systems-biology
- metabolic-control
- mpc
- sciml
---

# OpenFEC-Bench (Phase 3 Cross-Species & Scalability)

Closed-loop dynamic Flux Exponent Control (FEC-MPC) benchmark extending Xiao, Li & Doyle (ACC 2023) to **multi-species BiGG metabolic models**, **300-1,000 reaction scalability tests**, and **COBRApy pFBA vs COBRA-k vs FEC-MPC** three-generation comparison.

- **Mode**: `{summary['mode']}`
- **Cross-species jobs**: {summary.get('cross_species_jobs', 0)}
- **COBRA-k 3-way jobs**: {summary.get('cobrak_jobs', 0)}
- **SciML trajectories saved**: {summary.get('sciml_trajectories', 0)}
"""
    (out_dir / "dataset_card_OpenFEC_Bench.md").write_text(card, encoding="utf-8")


def main() -> None:
    p = argparse.ArgumentParser(description="OpenFEC-Bench Phase 3 sweep")
    p.add_argument("--mode", choices=["smoke", "full"], default="smoke")
    p.add_argument("--modules", default="all")
    p.add_argument(
        "--only",
        default=None,
        help="Comma-separated subset of modules to run (e.g. cobrak_ich360,fiveway_closedloop,cross_species_dual or all). Overrides --modules.",
    )
    p.add_argument("--workers", type=int, default=min(8, os.cpu_count() or 1))
    p.add_argument("--out-dir", type=Path, default=None)
    args = p.parse_args()

    out_dir = args.out_dir or (ROOT / "results" / ("phase3_smoke" if args.mode == "smoke" else "phase3"))
    out_dir.mkdir(parents=True, exist_ok=True)
    all_mods = (
        "cross_species",
        "cross_species_dual",
        "ecoli_4d_cube",
        "catpred_closedloop",
        "fiveway_closedloop",
        "aux_ultra",
        "scalability",
        "cobrak_threeway",
        "cobrak_ich360",
    )
    selector = args.only if args.only is not None else args.modules
    mods = all_mods if selector == "all" else tuple(x.strip() for x in selector.split(",") if x.strip())
    smoke = args.mode == "smoke"
    ckpt_dir = out_dir / "checkpoints"
    ckpt_dir.mkdir(exist_ok=True)
    summary: dict[str, Any] = {"mode": args.mode, "workers": args.workers}

    # Load verified species from catalog audit (keep fast subset in smoke)
    if CATALOG_OUT.exists():
        cat = [r["model_id"] for r in json.loads(CATALOG_OUT.read_text(encoding="utf-8")) if r.get("feasible")]
    else:
        cat = ["e_coli_core", "iAB_RBC_283", "iIT341"]
    cs_models = [m for m in cat if m in ("e_coli_core", "iAB_RBC_283", "iIT341", "iSB619", "iNF517")][:4] if smoke else cat

    if "cross_species" in mods:
        rs = [2.0, 20.0] if smoke else np.logspace(np.log10(0.2), np.log10(300.0), 10).tolist()
        shs = [0.4, 0.8] if smoke else np.linspace(0.2, 1.4, 8).tolist()
        subs = [1.0] if smoke else [0.25, 0.5, 0.75, 1.0, 1.25]
        dt, t0, t1, th = (0.05, -0.25, 1.25, 0.3) if smoke else (0.05, -0.2, 1.3, 0.3)
        parts: list[pd.DataFrame] = []
        for mid in cs_models:
            cpath = ckpt_dir / f"cs_{mid}.csv"
            if cpath.exists() and not smoke:
                parts.append(pd.read_csv(cpath))
                continue
            sp_jobs = [{"model_id": mid, "R_scale": float(rv), "shock_frac": float(sh), "sub_e": float(se), "dt": dt, "t_init": t0, "t_end": t1, "T_horizon": th}
                       for rv in rs for sh in shs for se in subs]
            print(f"[Phase 3:cross_species] {mid} | jobs={len(sp_jobs)} | workers={args.workers}", flush=True)
            with ProcessPoolExecutor(max_workers=args.workers) as pool:
                df_sp = pd.DataFrame(list(pool.map(_run_cs_job, sp_jobs)))
            df_sp.to_csv(cpath, index=False)
            parts.append(df_sp)
        df_cs = pd.concat(parts, ignore_index=True)
        df_cs.to_csv(out_dir / "phase3_cross_species.csv", index=False)
        plot_phase3_cross_species(df_cs, out_dir / "phase3_cross_species.png")
        summary["cross_species_jobs"] = int(len(df_cs))
        summary["cross_species_conv_rate"] = round(float(df_cs["converged"].mean()), 4)
        n_traj = _export_sciml_trajectories(cs_models[:3] if smoke else cs_models, out_dir / "sciml_trajectories.npz")
        summary["sciml_trajectories"] = n_traj

    if "cross_species_dual" in mods:
        dual_models = [m for m in ("e_coli_core", "iAB_RBC_283", "iMM904") if m in cat] if smoke else cat
        rs = [2.0, 20.0] if smoke else np.logspace(np.log10(0.2), np.log10(300.0), 10).tolist()
        shs = [0.4, 0.8] if smoke else np.linspace(0.2, 1.4, 8).tolist()
        dt, t0, t1, th = (0.05, -0.25, 1.25, 0.3) if smoke else (0.05, -0.2, 1.3, 0.3)
        parts_dual: list[pd.DataFrame] = []
        for mid in dual_models:
            cpath = ckpt_dir / f"cs_dual_{mid}.csv"
            if cpath.exists() and not smoke:
                parts_dual.append(pd.read_csv(cpath))
                continue
            sp_jobs = [
                {
                    "model_id": mid,
                    "kinetics_mode": kmode,
                    "R_scale": float(rv),
                    "shock_frac": float(sh),
                    "sub_e": 1.0,
                    "dt": dt,
                    "t_init": t0,
                    "t_end": t1,
                    "T_horizon": th,
                }
                for kmode in ("topology", "gotenzymes2")
                for rv in rs
                for sh in shs
            ]
            print(f"[Phase 3:cross_species_dual] {mid} | jobs={len(sp_jobs)} | workers={args.workers}", flush=True)
            with ProcessPoolExecutor(max_workers=args.workers) as pool:
                df_sp = pd.DataFrame(list(pool.map(_run_cs_dual_job, sp_jobs)))
            df_sp.to_csv(cpath, index=False)
            parts_dual.append(df_sp)
        df_dual = pd.concat(parts_dual, ignore_index=True)
        df_dual.to_csv(out_dir / "phase3_cross_species_dual.csv", index=False)
        plot_phase3_cross_species_dual(df_dual, out_dir / "phase3_cross_species_dual.png")
        summary["cross_species_dual_jobs"] = int(len(df_dual))
        summary["cross_species_dual_conv_rate"] = round(float(df_dual["converged"].mean()), 4)
        n_traj_dual = _export_sciml_trajectories_dual(dual_models, out_dir / "sciml_trajectories_dual.npz")
        summary["sciml_trajectories_dual"] = n_traj_dual

    if "ecoli_4d_cube" in mods:
        e_jobs = build_ecoli_4d_jobs(args.mode)
        print(f"[Phase 3:ecoli_4d_cube] jobs={len(e_jobs)} | workers={args.workers}", flush=True)
        with ProcessPoolExecutor(max_workers=args.workers) as pool:
            df_4d = pd.DataFrame(list(pool.map(run_ecoli_4d_job, e_jobs)))
        df_4d.to_csv(out_dir / "phase3_ecoli_4d_cube.csv", index=False)
        summary["ecoli_4d_jobs"] = int(len(df_4d))
        summary["ecoli_4d_conv_rate"] = round(float(df_4d["converged"].mean()), 4)

    if "catpred_closedloop" in mods:
        cp_jobs = build_catpred_closedloop_jobs(args.mode)
        print(f"[Phase 3:catpred_closedloop] jobs={len(cp_jobs)} | workers={args.workers}", flush=True)
        with ProcessPoolExecutor(max_workers=args.workers) as pool:
            df_cp = pd.DataFrame(list(pool.map(run_catpred_closedloop_job, cp_jobs)))
        df_cp.to_csv(out_dir / "phase3_catpred_closedloop.csv", index=False)
        summary["catpred_closedloop_jobs"] = int(len(df_cp))
        summary["catpred_closedloop_conv_rate"] = round(float(df_cp["converged"].mean()), 4)

    if "fiveway_closedloop" in mods:
        fw_jobs = build_fiveway_closedloop_jobs(args.mode)
        print(f"[Phase 3:fiveway_closedloop] jobs={len(fw_jobs)} | workers={args.workers}", flush=True)
        with ProcessPoolExecutor(max_workers=args.workers) as pool:
            df_fw = pd.DataFrame(list(pool.map(run_fiveway_closedloop_job, fw_jobs)))
        df_fw.to_csv(out_dir / "phase3_fiveway_closedloop.csv", index=False)
        summary["fiveway_closedloop_jobs"] = int(len(df_fw))
        summary["fiveway_closedloop_conv_rate"] = round(float(df_fw["converged"].mean()), 4)

    if "aux_ultra" in mods:
        au_jobs = build_aux_ultra_jobs(args.mode)
        print(f"[Phase 3:aux_ultra] jobs={len(au_jobs)} | workers={args.workers}", flush=True)
        with ProcessPoolExecutor(max_workers=args.workers) as pool:
            df_au = pd.DataFrame(list(pool.map(run_aux_ultra_job, au_jobs)))
        df_au.to_csv(out_dir / "phase3_aux_ultra.csv", index=False)
        summary["aux_ultra_jobs"] = int(len(df_au))
        summary["aux_ultra_conv_rate"] = round(float(df_au["converged"].mean()), 4)

    if "scalability" in mods:
        print(f"[Phase 3:scalability] mode={args.mode}", flush=True)
        df_sc = _run_scalability_suite(args.mode)
        df_sc.to_csv(out_dir / "phase3_scalability.csv", index=False)
        if not df_sc.empty:
            plot_phase3_scalability(df_sc, out_dir / "phase3_scalability.png")
        summary["scalability_max_nv"] = int(df_sc["nv"].max()) if not df_sc.empty else 0

    if "cobrak_threeway" in mods:
        o2s = [4.0, 12.0, 22.0] if smoke else [4.0, 8.0, 12.0, 16.0, 20.0, 22.0]
        shs = [0.4, 0.8, 1.2] if smoke else np.linspace(0.2, 1.8, 9).tolist()
        pools = [0.25] if smoke else [0.15, 0.25, 0.40]
        rs = [11.6] if smoke else [2.0, 11.6, 50.0]
        dt, t0, t1, th = (0.04, -0.4, 1.6, 0.35) if smoke else (0.025, -0.5, 3.0, 0.5)
        ck_jobs = [{"o2_cap": float(o), "atpm_shock_frac": float(s), "R_scale": float(r), "e_pool_g_gdw": float(ep), "dt": dt, "t_init": t0, "t_end": t1, "T_horizon": th}
                   for o in o2s for s in shs for r in rs for ep in pools]
        print(f"[Phase 3:cobrak_threeway] jobs={len(ck_jobs)} | workers={args.workers}", flush=True)
        with ProcessPoolExecutor(max_workers=args.workers) as pool:
            df_ck = pd.DataFrame(list(pool.map(_run_ck_job, ck_jobs)))
        df_ck.to_csv(out_dir / "phase3_cobrak_threeway.csv", index=False)
        plot_phase3_cobrak_threeway(df_ck, out_dir / "phase3_cobrak_threeway.png")
        summary["cobrak_jobs"] = int(len(df_ck))
        summary["cobrak_backend"] = str(df_ck["cobrak_backend"].iloc[0]) if not df_ck.empty else "none"

    if "cobrak_ich360" in mods:
        i360_jobs = build_ich360_three_generation_jobs(args.mode)
        print(f"[Phase 3:cobrak_ich360] jobs={len(i360_jobs)} | workers={args.workers}", flush=True)
        with ProcessPoolExecutor(max_workers=args.workers) as pool:
            df_i360 = pd.DataFrame(list(pool.map(run_ich360_three_generation_job, i360_jobs)))
        df_i360.to_csv(out_dir / "phase3_cobrak_ich360.csv", index=False)
        plot_phase3_cobrak_threeway(df_i360, out_dir / "phase3_cobrak_ich360.png")
        summary["cobrak_ich360_jobs"] = int(len(df_i360))
        summary["cobrak_ich360_backend"] = str(df_i360["cobrak_backend"].iloc[0]) if not df_i360.empty else "none"
        summary["cobrak_ich360_conv_rate"] = round(float(df_i360["fec_converged"].mean()), 4) if not df_i360.empty else 0.0

    summary["total_jobs"] = sum(
        int(summary.get(k, 0))
        for k in (
            "cross_species_jobs",
            "cross_species_dual_jobs",
            "ecoli_4d_jobs",
            "catpred_closedloop_jobs",
            "fiveway_closedloop_jobs",
            "aux_ultra_jobs",
            "cobrak_jobs",
            "cobrak_ich360_jobs",
        )
    )
    (out_dir / "phase3_summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    _write_hf_card(out_dir, summary)
    print("[Phase 3] Done:", json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
