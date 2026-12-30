"""Parallel Phase 1 parameter sweep for E. coli core SBML FEC benchmark."""

from __future__ import annotations

import os

for _env_var in (
    "OMP_NUM_THREADS",
    "OPENBLAS_NUM_THREADS",
    "MKL_NUM_THREADS",
    "NUMEXPR_NUM_THREADS",
):
    os.environ.setdefault(_env_var, "1")

import argparse
import json
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from openfec.cobra_adapter import (
    build_ecoli_core_overflow,
    load_cobra_model,
    solve_cobra_pfba_baseline,
)
from openfec.core import simulate_fec

# Per-worker cache keyed by o2_cap to avoid reloading COBRApy/solving pFBA repeatedly.
_WORKER_CACHE: dict[float, tuple[Any, dict[str, float]]] = {}


def _get_cached_ecoli_ref(o2_cap: float, glc_cap: float = 10.0) -> tuple[Any, dict[str, float]]:
    key = float(o2_cap)
    if key not in _WORKER_CACHE:
        from cobra.flux_analysis import pfba

        m = load_cobra_model("textbook")
        m.reactions.EX_o2_e.lower_bound = -abs(key)
        m.reactions.EX_glc__D_e.lower_bound = -abs(float(glc_cap))
        sol = pfba(m)
        if sol.status != "optimal":
            raise RuntimeError(f"pFBA failed for o2_cap={key}: status={sol.status}")
        v_map = {r.id: float(sol.fluxes[r.id]) for r in m.reactions}
        _WORKER_CACHE[key] = (m, v_map)
    return _WORKER_CACHE[key]


def _classify_regime(
    converged: bool,
    atp_min: float,
    max_slack: float,
    settling_time: float,
    post_duration: float,
    atp_floor: float = 0.6,
) -> int:
    if not converged or not np.isfinite(atp_min) or atp_min <= 0.35:
        return 3
    if atp_min < atp_floor or max_slack > 1e-3:
        return 2
    if not np.isfinite(settling_time) or settling_time > 0.5 * post_duration:
        return 1
    return 0


def _build_weights(sys: Any, r_scale: float) -> tuple[np.ndarray, np.ndarray]:
    met_idx = sys.metadata["state_index"]
    q_diag = np.full(sys.nx, 0.05, dtype=float)
    if "atp_c" in met_idx:
        q_diag[met_idx["atp_c"]] = 1.0
    if "nadh_c" in met_idx:
        q_diag[met_idx["nadh_c"]] = 0.3
    r_diag = np.full(sys.nu, float(r_scale), dtype=float)
    return q_diag, r_diag


def _run_single_job(job: dict[str, Any]) -> dict[str, Any]:
    t0 = time.perf_counter()
    o2_cap = float(job["o2_cap"])
    shock = float(job["shock"])
    r_scale = float(job["R_scale"])
    t_horizon = float(job["T_horizon"])
    dt = float(job["dt"])
    t_init = float(job["t_init"])
    t_end = float(job["t_end"])
    atp_floor = float(job.get("atp_floor", 0.6))

    base_model, v_map = _get_cached_ecoli_ref(o2_cap)
    sys = build_ecoli_core_overflow(
        o2_uptake_cap=o2_cap,
        atpm_shock_frac=shock,
        t_disturb=0.0,
        atp_x_min=atp_floor,
        base_model=base_model,
        reference_fluxes=v_map,
    )
    met_idx = sys.metadata["state_index"]
    rxn_idx = sys.metadata["flux_index"]
    atp_idx = met_idx["atp_c"]
    nadh_idx = met_idx.get("nadh_c")
    ackr_idx = rxn_idx.get("ACKr")
    bio_idx = rxn_idx.get("Biomass_Ecoli_core")

    q_diag, r_diag = _build_weights(sys, r_scale)
    res = simulate_fec(
        sys,
        Q=q_diag,
        R=r_diag,
        t_init=t_init,
        t_end=t_end,
        dt=dt,
        T_horizon=t_horizon,
        t_disturb=0.0,
        key_state_idx=atp_idx,
    )
    m = res["metrics"]
    post_mask = res["t"] >= 0.0
    atp_post = res["x"][atp_idx, post_mask]
    atp_min = float(m["key_state_min_post"])
    atp_tv = float(np.sum(np.abs(np.diff(atp_post)))) if atp_post.size > 1 else 0.0
    nadh_max = float(np.max(res["x"][nadh_idx, post_mask])) if nadh_idx is not None else float("nan")
    ackr_pre = float(res["v"][ackr_idx, 0]) if ackr_idx is not None else 0.0
    ackr_end = float(res["v"][ackr_idx, -1]) if ackr_idx is not None else 0.0
    bio_pre = float(res["v"][bio_idx, 0]) if bio_idx is not None else 0.0
    bio_end = float(res["v"][bio_idx, -1]) if bio_idx is not None else 0.0
    regime = _classify_regime(
        bool(m["converged"]),
        atp_min,
        float(m["max_slack"]),
        float(m["settling_time_2pct"]),
        t_end,
        atp_floor=atp_floor,
    )
    elapsed = time.perf_counter() - t0

    row: dict[str, Any] = {
        "kind": job["kind"],
        "o2_regime": job["o2_regime"],
        "o2_cap": o2_cap,
        "shock_frac": shock,
        "R_scale": r_scale,
        "T_horizon": t_horizon,
        "dt": dt,
        "converged": bool(m["converged"]),
        "max_slack": float(m["max_slack"]),
        "max_x_min_violation": float(m["max_x_min_violation"]),
        "atp_min": atp_min,
        "atp_undershoot": float(1.0 - atp_min),
        "atp_p2p": float(m["key_state_p2p_post"]),
        "atp_tv": atp_tv,
        "nadh_max_post": nadh_max,
        "settling_time_2pct": float(m["settling_time_2pct"]),
        "control_effort": float(m["control_effort"]),
        "ackr_pre": ackr_pre,
        "ackr_end": ackr_end,
        "biomass_pre": bio_pre,
        "biomass_end": bio_end,
        "regime": regime,
        "elapsed_sec": round(elapsed, 3),
    }

    if job.get("return_traj"):
        row["traj"] = {
            "label": job["label"],
            "t": res["t"],
            "atp": res["x"][atp_idx],
            "nadh": res["x"][nadh_idx] if nadh_idx is not None else np.ones_like(res["t"]),
            "ackr": res["v"][ackr_idx] if ackr_idx is not None else np.zeros_like(res["t"]),
            "biomass": res["v"][bio_idx] if bio_idx is not None else np.zeros_like(res["t"]),
        }
    return row


def _build_jobs(mode: str) -> tuple[list[dict[str, Any]], dict[str, float]]:
    if mode == "smoke":
        cfg = {"dt": 0.04, "t_init": -0.4, "t_end": 2.0, "T_traj": 0.4, "shock_pareto": 0.8}
        r_pareto = [0.5, 3.0, 15.0, 80.0]
        horizons = [0.4]
        r_phase = [0.5, 4.0, 30.0, 200.0]
        s_phase = [0.4, 0.9, 1.4, 1.9]
        traj_rs = [("Aggressive (R=0.5)", 0.5), ("Balanced (R=5)", 5.0), ("Stiff (R=80)", 80.0)]
    else:
        cfg = {"dt": 0.025, "t_init": -0.5, "t_end": 3.5, "T_traj": 0.5, "shock_pareto": 0.8}
        r_pareto = np.logspace(np.log10(0.1), np.log10(500.0), 24).tolist()
        horizons = [0.3, 0.6]
        r_phase = np.logspace(np.log10(0.2), np.log10(500.0), 20).tolist()
        s_phase = np.linspace(0.2, 2.0, 16).tolist()
        traj_rs = [("Aggressive (R=0.5)", 0.5), ("Balanced (R=5)", 5.0), ("Stiff (R=80)", 80.0)]

    jobs: list[dict[str, Any]] = []
    for o2_regime, o2_cap in [("overflow_o2_12", 12.0), ("aerobic_o2_22", 22.0)]:
        for h_val in horizons:
            for r_val in r_pareto:
                jobs.append(
                    {
                        "kind": "pareto",
                        "o2_regime": o2_regime,
                        "o2_cap": o2_cap,
                        "shock": cfg["shock_pareto"],
                        "R_scale": float(r_val),
                        "T_horizon": float(h_val),
                        "dt": cfg["dt"],
                        "t_init": cfg["t_init"],
                        "t_end": cfg["t_end"],
                    }
                )

    for s_val in s_phase:
        for r_val in r_phase:
            jobs.append(
                {
                    "kind": "phase2d",
                    "o2_regime": "overflow_o2_12",
                    "o2_cap": 12.0,
                    "shock": float(s_val),
                    "R_scale": float(r_val),
                    "T_horizon": cfg["T_traj"],
                    "dt": cfg["dt"],
                    "t_init": cfg["t_init"],
                    "t_end": cfg["t_end"],
                }
            )

    for label, r_val in traj_rs:
        jobs.append(
            {
                "kind": "trajectory",
                "label": label,
                "return_traj": True,
                "o2_regime": "overflow_o2_12",
                "o2_cap": 12.0,
                "shock": cfg["shock_pareto"],
                "R_scale": float(r_val),
                "T_horizon": cfg["T_traj"],
                "dt": cfg["dt"],
                "t_init": cfg["t_init"],
                "t_end": cfg["t_end"],
            }
        )
    return jobs, cfg


def main() -> None:
    parser = argparse.ArgumentParser(description="OpenFEC-Bench Phase 1 E. coli core sweep")
    parser.add_argument("--mode", choices=["smoke", "full"], default="smoke")
    parser.add_argument("--workers", type=int, default=min(8, os.cpu_count() or 1))
    parser.add_argument("--out-dir", type=Path, default=None)
    parser.add_argument("--no-plot", action="store_true", help="Skip generating matplotlib PNG figures.")
    args = parser.parse_args()

    out_dir = args.out_dir or (
        Path(__file__).resolve().parent
        / "results"
        / ("phase1_smoke" if args.mode == "smoke" else "phase1")
    )
    out_dir.mkdir(parents=True, exist_ok=True)

    t_start = time.perf_counter()
    jobs, cfg = _build_jobs(args.mode)
    print(f"[Phase 1] mode={args.mode} | jobs={len(jobs)} | workers={args.workers} | out={out_dir}")

    fba_baselines = {
        "overflow_o2_12": solve_cobra_pfba_baseline(12.0, cfg["shock_pareto"]),
        "aerobic_o2_22": solve_cobra_pfba_baseline(22.0, cfg["shock_pareto"]),
    }

    if args.workers <= 1:
        results = [_run_single_job(j) for j in jobs]
    else:
        with ProcessPoolExecutor(max_workers=args.workers) as pool:
            results = list(pool.map(_run_single_job, jobs))

    trajectories = [r.pop("traj") for r in results if r["kind"] == "trajectory" and "traj" in r]
    df_all = pd.DataFrame(results)
    df_pareto = df_all[df_all["kind"] == "pareto"].reset_index(drop=True)
    df_phase = df_all[df_all["kind"] == "phase2d"].reset_index(drop=True)

    df_pareto.to_csv(out_dir / "phase1_pareto.csv", index=False)
    df_phase.to_csv(out_dir / "phase1_phase2d.csv", index=False)

    if not args.no_plot:
        from openfec.plotting import (
            plot_phase1_pareto,
            plot_phase1_phase_diagram,
            plot_phase1_trajectories,
        )

        plot_phase1_pareto(df_pareto, fba_baselines, out_dir / "phase1_pareto.png")
        plot_phase1_phase_diagram(df_phase, out_dir / "phase1_phase2d.png")
        plot_phase1_trajectories(
            trajectories, fba_baselines["overflow_o2_12"], out_dir / "phase1_trajectories.png"
        )

    total_sec = time.perf_counter() - t_start
    regime_counts = {str(k): int(v) for k, v in df_phase["regime"].value_counts().sort_index().items()}
    summary = {
        "mode": args.mode,
        "workers": args.workers,
        "total_jobs": len(jobs),
        "elapsed_sec": round(total_sec, 2),
        "converged_rate": round(float(df_all["converged"].mean()), 4),
        "pareto_rows": int(len(df_pareto)),
        "phase2d_rows": int(len(df_phase)),
        "phase2d_regime_counts": regime_counts,
        "phase2d_atp_min_range": [
            round(float(df_phase["atp_min"].min()), 4),
            round(float(df_phase["atp_min"].max()), 4),
        ],
        "fba_baselines": fba_baselines,
        "config": cfg,
    }
    (out_dir / "phase1_summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print(f"[DONE] {len(jobs)} jobs finished in {total_sec:.2f}s | converged={summary['converged_rate']:.1%}")
    print(f"       phase2d regimes={regime_counts} | atp_min range={summary['phase2d_atp_min_range']}")


if __name__ == "__main__":
    main()
