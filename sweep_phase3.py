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

from openfec.cobrak_bridge import run_three_generation_point
from openfec.core import simulate_fec
from openfec.multispecies import (
    CATALOG_OUT,
    build_rich_reference_fluxes,
    build_species_fec_system,
    load_bigg_model,
)
from openfec.plotting_phase3 import (
    plot_phase3_cobrak_threeway,
    plot_phase3_cross_species,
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


def _run_cs_job(job: dict[str, Any]) -> dict[str, Any]:
    t0 = time.perf_counter()
    mid = job["model_id"]
    base_m, v_map = _get_cached_species(mid)
    sys_obj, dist_rid, key_met = build_species_fec_system(
        mid,
        shock_frac=job["shock_frac"],
        sub_elasticity=job["sub_e"],
        base_model=base_m,
        reference_fluxes=v_map,
    )
    ki = sys_obj.metadata["state_index"][key_met]
    q_diag = np.full(sys_obj.nx, 0.05, dtype=float)
    q_diag[ki] = 1.0
    r_diag = np.full(sys_obj.nu, float(job["R_scale"]), dtype=float)
    disc = "implicit_euler" if sys_obj.nv >= 100 else "van_loan"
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
            res = simulate_fec(sys_obj, Q=q_diag, R=np.full(sys_obj.nu, 10.0), t_init=-0.25, t_end=1.5, dt=0.05, T_horizon=0.35, t_disturb=0.0, key_state_idx=ki)
            payload[f"{mid}__t"] = res["t"]
            payload[f"{mid}__x"] = res["x"].astype(np.float32)
            payload[f"{mid}__u"] = res["u"].astype(np.float32)
            payload[f"{mid}__key_idx"] = np.array([ki], dtype=np.int32)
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
    p.add_argument("--workers", type=int, default=min(8, os.cpu_count() or 1))
    p.add_argument("--out-dir", type=Path, default=None)
    args = p.parse_args()

    out_dir = args.out_dir or (ROOT / "results" / ("phase3_smoke" if args.mode == "smoke" else "phase3"))
    out_dir.mkdir(parents=True, exist_ok=True)
    mods = ("cross_species", "scalability", "cobrak_threeway") if args.modules == "all" else tuple(x.strip() for x in args.modules.split(","))
    smoke = args.mode == "smoke"
    summary: dict[str, Any] = {"mode": args.mode, "workers": args.workers}

    # Load verified species from catalog audit (keep fast subset in smoke)
    if CATALOG_OUT.exists():
        cat = [r["model_id"] for r in json.loads(CATALOG_OUT.read_text(encoding="utf-8")) if r.get("feasible")]
    else:
        cat = ["e_coli_core", "iAB_RBC_283", "iIT341"]
    cs_models = [m for m in cat if m in ("e_coli_core", "iAB_RBC_283", "iIT341", "iSB619", "iNF517")][:4] if smoke else cat

    if "cross_species" in mods:
        rs = [2.0, 20.0] if smoke else np.logspace(np.log10(0.2), np.log10(300.0), 18).tolist()
        shs = [0.4, 0.8] if smoke else np.linspace(0.2, 1.4, 14).tolist()
        subs = [1.0] if smoke else [0.25, 0.5, 0.75, 1.0, 1.25]
        dt, t0, t1, th = (0.05, -0.25, 1.25, 0.3) if smoke else (0.04, -0.4, 2.0, 0.4)
        jobs = [{"model_id": mid, "R_scale": float(rv), "shock_frac": float(sh), "sub_e": float(se), "dt": dt, "t_init": t0, "t_end": t1, "T_horizon": th}
                for mid in cs_models for rv in rs for sh in shs for se in subs]
        print(f"[Phase 3:cross_species] models={len(cs_models)} | jobs={len(jobs)} | workers={args.workers}", flush=True)
        with ProcessPoolExecutor(max_workers=args.workers) as pool:
            df_cs = pd.DataFrame(list(pool.map(_run_cs_job, jobs)))
        df_cs.to_csv(out_dir / "phase3_cross_species.csv", index=False)
        plot_phase3_cross_species(df_cs, out_dir / "phase3_cross_species.png")
        summary["cross_species_jobs"] = int(len(df_cs))
        summary["cross_species_conv_rate"] = round(float(df_cs["converged"].mean()), 4)
        n_traj = _export_sciml_trajectories(cs_models[:3] if smoke else cs_models[:8], out_dir / "sciml_trajectories.npz")
        summary["sciml_trajectories"] = n_traj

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

    (out_dir / "phase3_summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    _write_hf_card(out_dir, summary)
    print("[Phase 3] Done:", json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
