"""Parallel Phase 2 scale-up sweep for OpenFEC-Bench."""

from __future__ import annotations

import os

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_v, "1")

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

from openfec.cobra_adapter import build_ecoli_core_overflow, load_cobra_model, solve_cobra_pfba_baseline
from openfec.core import simulate_fec
from openfec.kinetics import sample_kinetic_draw
from openfec.systems import build_microbial_crossfeeding, build_mito_energy_coupling

_WORKER_CACHE: dict[float, tuple[Any, dict[str, float]]] = {}


def _get_cached_ref(o2_cap: float) -> tuple[Any, dict[str, float]]:
    key = float(o2_cap)
    if key not in _WORKER_CACHE:
        from cobra.flux_analysis import pfba

        m = load_cobra_model("textbook")
        m.reactions.EX_o2_e.lower_bound = -abs(key)
        m.reactions.EX_glc__D_e.lower_bound = -10.0
        sol = pfba(m)
        if sol.status != "optimal":
            raise RuntimeError(f"pFBA failed for o2_cap={key}: status={sol.status}")
        _WORKER_CACHE[key] = (m, {r.id: float(sol.fluxes[r.id]) for r in m.reactions})
    return _WORKER_CACHE[key]


def _ecoli_weights(sys: Any, r_scale: float) -> tuple[np.ndarray, np.ndarray]:
    met_idx = sys.metadata["state_index"]
    q_diag = np.full(sys.nx, 0.05, dtype=float)
    q_diag[met_idx["atp_c"]] = 1.0
    if "nadh_c" in met_idx:
        q_diag[met_idx["nadh_c"]] = 0.3
    return q_diag, np.full(sys.nu, float(r_scale), dtype=float)


def _run_job(job: dict[str, Any]) -> dict[str, Any]:
    t0 = time.perf_counter()
    mod = job["module"]
    if mod in ("o2_atlas", "kinetics", "mc_ensemble"):
        base_m, v_map = _get_cached_ref(job["o2_cap"])
        allo = job.get("allosteric")
        sys = build_ecoli_core_overflow(
            o2_uptake_cap=job["o2_cap"],
            atpm_shock_frac=job["shock_frac"],
            substrate_elasticity=job.get("sub_e", 1.0),
            allosteric_overrides=allo,
            base_model=base_m,
            reference_fluxes=v_map,
        )
        extra: dict[str, Any] = {}
        if mod == "mc_ensemble" and not job["is_baseline"]:
            rng = np.random.default_rng(int(job["draw_seed"]))
            sys, extra = sample_kinetic_draw(sys, rng)
        mi = sys.metadata["state_index"]
        atp_idx = mi["atp_c"]
        q, r = _ecoli_weights(sys, job["R_scale"])
        res = simulate_fec(
            sys, Q=q, R=r, t_init=job["t_init"], t_end=job["t_end"],
            dt=job["dt"], T_horizon=job["T_horizon"], t_disturb=0.0, key_state_idx=atp_idx,
        )
        m = res["metrics"]
        atp_min = float(m["key_state_min_post"])
        out = {
            **{k: v for k, v in job.items() if k not in ("allosteric",)},
            **extra,
            "converged": bool(m["converged"]),
            "max_slack": float(m["max_slack"]),
            "atp_min": atp_min,
            "atp_undershoot": float(1.0 - atp_min),
            "atp_p2p": float(m["key_state_p2p_post"]),
            "settling_time_2pct": float(m["settling_time_2pct"]),
            "control_effort": float(m["control_effort"]),
            "elapsed_sec": round(time.perf_counter() - t0, 3),
        }
        return out

    # aux_systems
    sub = job["subkind"]
    if sub.startswith("sys2_"):
        sys = build_microbial_crossfeeding(t_disturb=0.0, shock_sp1=job["shock_param"], shock_sp2=0.0)
        q = np.diag([0.2, 0.2, 0.4, 0.3])
        r = np.diag([float(job["r1"]), float(job["r1"]), float(job["r2"]), float(job["r2"])])
        key_idx = 2
    else:
        cap = None if job["cap_param"] is None else float(job["cap_param"])
        sys = build_mito_energy_coupling(t_disturb=0.0, shock_frac=job["shock_param"], oxphos_u_max=cap)
        q = np.diag([0.12, 0.12, 0.18, 0.45])
        r = np.diag([float(job["r_base"]), float(job["r_base"]), float(job["r_base"]), float(job["r_oxp"])])
        key_idx = 3

    res = simulate_fec(
        sys, Q=q, R=r, t_init=job["t_init"], t_end=job["t_end"],
        dt=job["dt"], T_horizon=job["T_horizon"], t_disturb=0.0, key_state_idx=key_idx,
    )
    m = res["metrics"]
    return {
        "module": mod,
        "subkind": sub,
        "R_param": float(job["R_param"]),
        "shock_param": float(job["shock_param"]),
        "cap_param": float("nan") if job["cap_param"] is None else float(job["cap_param"]),
        "converged": bool(m["converged"]),
        "max_slack": float(m["max_slack"]),
        "key_state_min": float(m["key_state_min_post"]),
        "key_state_p2p": float(m["key_state_p2p_post"]),
        "settling_time_2pct": float(m["settling_time_2pct"]),
        "control_effort": float(m["control_effort"]),
        "elapsed_sec": round(time.perf_counter() - t0, 3),
    }


def _build_module_jobs(mod: str, mode: str, seed: int) -> list[dict[str, Any]]:
    smoke = mode == "smoke"
    jobs: list[dict[str, Any]] = []
    if mod == "o2_atlas":
        o2s = [4.0, 12.0, 22.0] if smoke else [4.0, 8.0, 12.0, 16.0, 20.0, 22.0]
        rs = [2.0, 30.0] if smoke else np.logspace(np.log10(0.2), np.log10(300.0), 12).tolist()
        shs = [0.6, 1.4] if smoke else np.linspace(0.3, 2.1, 10).tolist()
        dt, t0, t1, th = (0.04, -0.4, 2.0, 0.4) if smoke else (0.025, -0.5, 3.0, 0.5)
        for o2 in o2s:
            for sh in shs:
                for rv in rs:
                    jobs.append({"module": mod, "o2_cap": float(o2), "shock_frac": float(sh),
                                 "R_scale": float(rv), "dt": dt, "t_init": t0, "t_end": t1, "T_horizon": th})
    elif mod == "kinetics":
        sub_es = [0.25, 0.6, 1.0] if smoke else np.linspace(0.15, 1.0, 12).tolist()
        pfks = [-1.0, 0.0, 1.0] if smoke else np.linspace(-1.5, 1.0, 15).tolist()
        pyks = [0.0, 1.0] if smoke else np.linspace(0.0, 2.0, 12).tolist()
        dt, t0, t1, th = (0.04, -0.4, 2.0, 0.4) if smoke else (0.025, -0.5, 3.0, 0.5)
        for se in sub_es:
            for pfk in pfks:
                jobs.append({"module": mod, "grid": "sub_vs_pfk", "o2_cap": 12.0, "shock_frac": 1.0,
                             "R_scale": 15.0, "sub_e": float(se), "pfk_atp": float(pfk), "pyk_fbp": 0.0,
                             "allosteric": {("PFK", "atp_c"): float(pfk)},
                             "dt": dt, "t_init": t0, "t_end": t1, "T_horizon": th})
        for pyk in pyks:
            for pfk in pfks:
                jobs.append({"module": mod, "grid": "pfk_vs_pyk", "o2_cap": 12.0, "shock_frac": 1.0,
                             "R_scale": 15.0, "sub_e": 0.5, "pfk_atp": float(pfk), "pyk_fbp": float(pyk),
                             "allosteric": {("PFK", "atp_c"): float(pfk), ("PYK", "fdp_c"): float(pyk)},
                             "dt": dt, "t_init": t0, "t_end": t1, "T_horizon": th})
    elif mod == "mc_ensemble":
        n_draws = 3 if smoke else 120
        rs = [0.5, 5.0, 50.0] if smoke else np.logspace(np.log10(0.2), np.log10(300.0), 10).tolist()
        dt, t0, t1, th = (0.04, -0.4, 2.0, 0.4) if smoke else (0.025, -0.5, 3.0, 0.5)
        for rv in rs:
            jobs.append({"module": mod, "is_baseline": True, "draw_id": -1, "draw_seed": 0,
                         "o2_cap": 12.0, "shock_frac": 0.8, "R_scale": float(rv),
                         "dt": dt, "t_init": t0, "t_end": t1, "T_horizon": th})
        for d in range(n_draws):
            dseed = seed * 10000 + d
            for rv in rs:
                jobs.append({"module": mod, "is_baseline": False, "draw_id": d, "draw_seed": dseed,
                             "o2_cap": 12.0, "shock_frac": 0.8, "R_scale": float(rv),
                             "dt": dt, "t_init": t0, "t_end": t1, "T_horizon": th})
    elif mod == "aux_systems":
        t0, t1, dt, th = (-1.0, 10.0, 0.05, 0.8) if smoke else (-2.0, 15.0, 0.05, 0.8)
        ratios = [0.5, 4.0, 20.0] if smoke else np.logspace(np.log10(0.2), np.log10(50.0), 16).tolist()
        s2_sh = [0.2, 0.6] if smoke else np.linspace(0.1, 0.8, 12).tolist()
        for sh in s2_sh:
            for rt in ratios:
                jobs.append({"module": mod, "subkind": "sys2_ratio_shock", "R_param": float(rt),
                             "r1": 2.0, "r2": 2.0 * float(rt), "shock_param": float(sh), "cap_param": None,
                             "dt": dt, "t_init": t0, "t_end": t1, "T_horizon": th})
        s2_par = [1.0, 10.0] if smoke else np.logspace(np.log10(0.5), np.log10(80.0), 20).tolist()
        for rv in s2_par:
            jobs.append({"module": mod, "subkind": "sys2_pareto_sym", "R_param": float(rv),
                         "r1": float(rv), "r2": float(rv), "shock_param": 0.35, "cap_param": None,
                         "dt": dt, "t_init": t0, "t_end": t1, "T_horizon": th})
            jobs.append({"module": mod, "subkind": "sys2_pareto_asym", "R_param": float(rv),
                         "r1": float(rv), "r2": float(rv) * 10.0, "shock_param": 0.35, "cap_param": None,
                         "dt": dt, "t_init": t0, "t_end": t1, "T_horizon": th})
        rox = [1.0, 10.0, 60.0] if smoke else np.logspace(np.log10(0.5), np.log10(100.0), 16).tolist()
        caps = [0.55, 1.2] if smoke else np.linspace(0.52, 1.5, 12).tolist()
        for cp in caps:
            for rv in rox:
                jobs.append({"module": mod, "subkind": "sys3_roxp_cap", "R_param": float(rv),
                             "r_base": 2.0, "r_oxp": float(rv), "shock_param": 0.30, "cap_param": float(cp),
                             "dt": dt, "t_init": t0, "t_end": t1, "T_horizon": th})
        s3_sh = [0.2, 0.7] if smoke else np.linspace(0.1, 0.9, 12).tolist()
        if not smoke:
            for sh in s3_sh:
                for rv in np.logspace(np.log10(0.5), np.log10(100.0), 16).tolist():
                    jobs.append({"module": mod, "subkind": "sys3_r_shock", "R_param": float(rv),
                                 "r_base": float(rv), "r_oxp": float(rv), "shock_param": float(sh), "cap_param": None,
                                 "dt": dt, "t_init": t0, "t_end": t1, "T_horizon": th})
        s3_par = [1.0, 15.0] if smoke else np.logspace(np.log10(0.5), np.log10(80.0), 15).tolist()
        for rv in s3_par:
            jobs.append({"module": mod, "subkind": "sys3_pareto_healthy", "R_param": float(rv),
                         "r_base": float(rv), "r_oxp": float(rv), "shock_param": 0.30, "cap_param": None,
                         "dt": dt, "t_init": t0, "t_end": t1, "T_horizon": th})
            jobs.append({"module": mod, "subkind": "sys3_pareto_warburg", "R_param": float(rv),
                         "r_base": float(rv), "r_oxp": float(rv), "shock_param": 0.30, "cap_param": 0.55,
                         "dt": dt, "t_init": t0, "t_end": t1, "T_horizon": th})
    else:
        raise ValueError(f"Unknown module: {mod}")
    return jobs


def _run_pool(jobs: list[dict[str, Any]], workers: int) -> list[dict[str, Any]]:
    if workers <= 1:
        return [_run_job(j) for j in jobs]
    with ProcessPoolExecutor(max_workers=workers) as pool:
        return list(pool.map(_run_job, jobs))


def main() -> None:
    all_mods = ("o2_atlas", "kinetics", "mc_ensemble", "aux_systems")
    parser = argparse.ArgumentParser(description="OpenFEC-Bench Phase 2 scale-up sweep")
    parser.add_argument("--mode", choices=["smoke", "full"], default="smoke")
    parser.add_argument("--modules", default="all")
    parser.add_argument("--workers", type=int, default=min(8, os.cpu_count() or 1))
    parser.add_argument("--out-dir", type=Path, default=None)
    parser.add_argument("--seed", type=int, default=42)
    parser.add_argument("--no-plot", action="store_true", help="Skip generating matplotlib PNG figures.")
    args = parser.parse_args()

    selected = list(all_mods) if args.modules == "all" else [m.strip() for m in args.modules.split(",") if m.strip()]
    out_dir = args.out_dir or (
        Path(__file__).resolve().parent / "results" / ("phase2_smoke" if args.mode == "smoke" else "phase2")
    )
    out_dir.mkdir(parents=True, exist_ok=True)
    t_all = time.perf_counter()
    summary: dict[str, Any] = {"mode": args.mode, "workers": args.workers, "seed": args.seed, "modules": {}}

    for mod in selected:
        t0 = time.perf_counter()
        jobs = _build_module_jobs(mod, args.mode, args.seed)
        print(f"[Phase 2:{mod}] mode={args.mode} | jobs={len(jobs)} | workers={args.workers}", flush=True)
        rows = _run_pool(jobs, args.workers)
        df = pd.DataFrame(rows)
        df.to_csv(out_dir / f"phase2_{mod}.csv", index=False)
        elapsed = round(time.perf_counter() - t0, 2)
        conv_rate = round(float(df["converged"].mean()), 4)
        mod_stats: dict[str, Any] = {"jobs": len(jobs), "elapsed_sec": elapsed, "converged_rate": conv_rate}

        if mod == "o2_atlas":
            o2_vals = sorted(df["o2_cap"].unique())
            fba_by_o2 = {f"{v:g}": solve_cobra_pfba_baseline(float(v), 0.8) for v in o2_vals}
            if not args.no_plot:
                from openfec.plotting_phase2 import plot_phase2_o2_atlas

                plot_phase2_o2_atlas(df, fba_by_o2, out_dir / "phase2_o2_atlas.png")
            summary["fba_by_o2"] = fba_by_o2
        elif mod == "kinetics" and not args.no_plot:
            from openfec.plotting_phase2 import plot_phase2_kinetics

            plot_phase2_kinetics(df, out_dir / "phase2_kinetics_allostery.png")
        elif mod == "mc_ensemble" and not args.no_plot:
            from openfec.plotting_phase2 import plot_phase2_mc_pareto

            plot_phase2_mc_pareto(df, out_dir / "phase2_mc_pareto.png")
        elif mod == "aux_systems" and not args.no_plot:
            from openfec.plotting_phase2 import plot_phase2_aux_systems

            plot_phase2_aux_systems(df, out_dir / "phase2_aux_systems.png")

        summary["modules"][mod] = mod_stats
        print(f"[DONE:{mod}] {len(jobs)} jobs in {elapsed:.2f}s | converged={conv_rate:.1%}", flush=True)

    summary["total_jobs"] = int(sum(m["jobs"] for m in summary["modules"].values()))
    summary["total_elapsed_sec"] = round(time.perf_counter() - t_all, 2)
    (out_dir / "phase2_summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print(f"[PHASE2_DONE] total_jobs={summary['total_jobs']} elapsed={summary['total_elapsed_sec']:.2f}s -> {out_dir}")


if __name__ == "__main__":
    main()
