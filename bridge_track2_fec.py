"""Track 2 bridge: feed CatPred AI kinetics CSV into OpenFEC-Bench apply_kinetic_table."""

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

from openfec.cobra_adapter import build_ecoli_core_overflow, load_cobra_model
from openfec.core import simulate_fec
from openfec.kinetics import apply_kinetic_table, michaelis_menten_elasticity
from openfec.phase3_extra import (
    filter_substrate_kinetic_rows,
    load_gotenzymes2_kinetics,
    load_ich360_kinetics,
)

_R_GRID = np.logspace(np.log10(0.2), np.log10(300.0), 10).tolist()
_BASE_CACHE: dict[str, tuple[Any, dict[str, float]]] = {}


def _repo_rel_posix(path: Path) -> str:
    """Return a repo-relative POSIX path, falling back to the filename if outside ROOT."""
    try:
        return path.resolve().relative_to(ROOT.resolve()).as_posix()
    except ValueError:
        return path.name


def _get_ref() -> tuple[Any, dict[str, float]]:
    if "o2_12" not in _BASE_CACHE:
        from cobra.flux_analysis import pfba

        m = load_cobra_model("textbook")
        m.reactions.EX_o2_e.lower_bound = -12.0
        m.reactions.EX_glc__D_e.lower_bound = -10.0
        sol = pfba(m)
        if sol.status != "optimal":
            raise RuntimeError(f"pFBA failed: {sol.status}")
        _BASE_CACHE["o2_12"] = (m, {r.id: float(sol.fluxes[r.id]) for r in m.reactions})
    return _BASE_CACHE["o2_12"]


def aggregate_kinetics_table(
    df_kin: pd.DataFrame,
    v_ref_map: dict[str, float],
    *,
    isozyme_agg: str = "primary",
    x_mode: str = "phys",
) -> tuple[list[dict[str, Any]], pd.DataFrame]:
    """Aggregate raw per-isozyme CatPred predictions into apply_kinetic_table rows."""
    df = df_kin.copy()
    if "is_membrane_or_cap" in df.columns:
        df = df[~df["is_membrane_or_cap"].fillna(False).astype(bool)].copy()
    if isozyme_agg == "primary" and "is_primary" in df.columns:
        df = df[df["is_primary"].fillna(True).astype(bool)].copy()

    def _agg_log(vals: pd.Series, mode: str) -> float:
        arr = vals.dropna().to_numpy(dtype=float)
        if arr.size == 0:
            return float("nan")
        if mode == "max_eff":
            return float(np.min(arr))  # lowest Km -> highest affinity
        return float(np.mean(arr))

    # Aggregate Km per (reaction_id, substrate_id)
    km_records: list[dict[str, Any]] = []
    for (rid, sid), g in df.groupby(["reaction_id", "substrate_id"], dropna=False):
        if pd.isna(sid) or not str(sid):
            continue
        if "km_log10" in g.columns and g["km_log10"].notna().any():
            log_km = _agg_log(g["km_log10"], isozyme_agg)
        else:
            vals = g["km_mM"].dropna().to_numpy(dtype=float)
            log_km = float(np.mean(np.log10(np.maximum(vals, 1e-9)))) if vals.size else float("nan")
        if not np.isfinite(log_km):
            continue
        sd_km = float(g["km_sd_total"].dropna().mean()) if "km_sd_total" in g.columns and g["km_sd_total"].notna().any() else 0.45
        x_val = float(g["x_mM_phys"].dropna().iloc[0]) if (x_mode == "phys" and "x_mM_phys" in g.columns and g["x_mM_phys"].notna().any()) else 1.0
        km_val = float(10.0 ** log_km)
        eps_mm = float(michaelis_menten_elasticity(x_val / km_val))
        eps_lo = float(michaelis_menten_elasticity(x_val / (10.0 ** (log_km - sd_km))))
        eps_hi = float(michaelis_menten_elasticity(x_val / (10.0 ** (log_km + sd_km))))
        km_records.append(
            {
                "reaction_id": str(rid),
                "substrate_id": str(sid),
                "x_mM": x_val,
                "km_mM": km_val,
                "km_log10": log_km,
                "km_sd_total": sd_km,
                "eps_mm": eps_mm,
                "eps_lo": eps_lo,
                "eps_hi": eps_hi,
            }
        )

    # Aggregate kcat/MW per reaction_id and map proteome burden -> vmax_ratio in [1.2, 3.0]
    burden_raw: dict[str, dict[str, float]] = {}
    for rid, g in df.groupby("reaction_id"):
        rid_s = str(rid)
        if rid_s not in v_ref_map or v_ref_map[rid_s] <= 0.0:
            continue
        if "kcat_log10" in g.columns and g["kcat_log10"].notna().any():
            log_kc = float(g["kcat_log10"].dropna().max() if isozyme_agg == "max_eff" else g["kcat_log10"].dropna().mean())
        elif "kcat_s1" in g.columns and g["kcat_s1"].notna().any():
            vals = g["kcat_s1"].dropna().to_numpy(dtype=float)
            log_kc = float(np.log10(np.maximum(vals, 1e-6)).max() if isozyme_agg == "max_eff" else np.log10(np.maximum(vals, 1e-6)).mean())
        else:
            continue
        mw = float(g["mw_kda"].dropna().mean()) if "mw_kda" in g.columns and g["mw_kda"].notna().any() else 45.0
        sd_kc = float(g["kcat_sd_total"].dropna().mean()) if "kcat_sd_total" in g.columns and g["kcat_sd_total"].notna().any() else 0.45
        burden = float(np.log10(v_ref_map[rid_s] * mw / max(10.0 ** log_kc, 1e-3)))
        burden_raw[rid_s] = {"kcat_log10": log_kc, "kcat_sd_total": sd_kc, "mw_kda": mw, "burden": burden}

    vmax_map = _burden_to_vmax_ratio(burden_raw)
    rows: list[dict[str, Any]] = list(km_records)
    for rid_s, vr in vmax_map.items():
        b = burden_raw[rid_s]
        rows.append(
            {
                "reaction_id": rid_s,
                "vmax_ratio": vr,
                "kcat_log10": b["kcat_log10"],
                "kcat_sd_total": b["kcat_sd_total"],
                "mw_kda": b["mw_kda"],
            }
        )
    return rows, pd.DataFrame(km_records)


def _burden_to_vmax_ratio(burden_raw: dict[str, dict[str, float]], lo: float = 1.2, hi: float = 3.0) -> dict[str, float]:
    if not burden_raw:
        return {}
    vals = np.array([v["burden"] for v in burden_raw.values()], dtype=float)
    bmin, bmax = float(vals.min()), float(vals.max())
    if bmax - bmin < 1e-9:
        return {k: 0.5 * (lo + hi) for k in burden_raw}
    out: dict[str, float] = {}
    for k, v in burden_raw.items():
        frac = (v["burden"] - bmin) / (bmax - bmin)
        # Higher proteome burden -> tighter headroom (closer to lo=1.2)
        out[k] = float(np.clip(hi - frac * (hi - lo), lo, hi))
    return out


def _sample_rows(base_rows: list[dict[str, Any]], v_ref_map: dict[str, float], seed: int) -> list[dict[str, Any]]:
    rng = np.random.default_rng(seed)
    sampled: list[dict[str, Any]] = []
    burden_draw: dict[str, dict[str, float]] = {}
    for r in base_rows:
        if "km_mM" in r:
            sd = float(r.get("km_sd_total", 0.45))
            log_km = float(r["km_log10"]) + float(rng.normal(0.0, sd))
            sampled.append({"reaction_id": r["reaction_id"], "substrate_id": r["substrate_id"], "x_mM": r["x_mM"], "km_mM": float(10.0 ** log_km)})
        elif "kcat_log10" in r:
            rid = r["reaction_id"]
            sd = float(r.get("kcat_sd_total", 0.45))
            log_kc = float(r["kcat_log10"]) + float(rng.normal(0.0, sd))
            mw = float(r["mw_kda"])
            burden_draw[rid] = {"burden": float(np.log10(v_ref_map[rid] * mw / max(10.0 ** log_kc, 1e-3)))}
    vmax_draw = _burden_to_vmax_ratio(burden_draw)
    for rid, vr in vmax_draw.items():
        sampled.append({"reaction_id": rid, "vmax_ratio": vr})
    return sampled


def _make_synthetic_kinetics(km_in: Path, kcat_in: Path, seed: int = 2026) -> pd.DataFrame:
    """Create a realistic deterministic synthetic CatPred CSV for dry-run verification."""
    rng = np.random.default_rng(seed)
    df_km = pd.read_csv(km_in)
    df_kc = pd.read_csv(kcat_in)
    kc_map = {}
    for _, row in df_kc.iterrows():
        log_kc = float(rng.normal(1.6, 0.7))
        kc_map[(row["reaction_id"], row["gene_id"])] = (log_kc, float(rng.uniform(0.25, 0.65)))
    records = []
    for _, row in df_km.iterrows():
        log_km = float(rng.normal(-0.5, 0.65))
        sd_km = float(rng.uniform(0.25, 0.60))
        log_kc, sd_kc = kc_map[(row["reaction_id"], row["gene_id"])]
        records.append(
            {
                "reaction_id": row["reaction_id"],
                "gpr_type": row["gpr_type"],
                "is_primary": row["is_primary"],
                "is_membrane_or_cap": row["is_membrane_or_cap"],
                "gene_id": row["gene_id"],
                "gene_name": row["gene_name"],
                "uniprot_id": row["uniprot_id"],
                "mw_kda": row["mw_kda"],
                "substrate_id": row["substrate_id"],
                "x_mM_phys": row["x_mM_phys"],
                "km_mM": float(10.0 ** log_km),
                "km_log10": log_km,
                "km_sd_aleatoric": round(sd_km * 0.7, 4),
                "km_sd_epistemic": round(sd_km * 0.7, 4),
                "km_sd_total": round(sd_km, 4),
                "kcat_s1": float(10.0 ** log_kc),
                "kcat_log10": log_kc,
                "kcat_sd_aleatoric": round(sd_kc * 0.7, 4),
                "kcat_sd_epistemic": round(sd_kc * 0.7, 4),
                "kcat_sd_total": round(sd_kc, 4),
                "model_name": "synthetic_dryrun",
            }
        )
    return pd.DataFrame(records)


def _run_job(job: dict[str, Any]) -> dict[str, Any]:
    t0 = time.perf_counter()
    base_m, v_map = _get_ref()
    allo = {("PFK", "atp_c"): -1.0, ("PYK", "fdp_c"): 0.8} if job["regime"] == "catpred_km_kcat_allo" else None
    sys_obj = build_ecoli_core_overflow(
        o2_uptake_cap=12.0, atpm_shock_frac=0.8, allosteric_overrides=allo, base_model=base_m, reference_fluxes=v_map
    )
    if job["rows"]:
        sys_obj = apply_kinetic_table(sys_obj, job["rows"])
    mi = sys_obj.metadata["state_index"]
    q_diag = np.full(sys_obj.nx, 0.05, dtype=float)
    q_diag[mi["atp_c"]] = 1.0
    if "nadh_c" in mi:
        q_diag[mi["nadh_c"]] = 0.3
    r_diag = np.full(sys_obj.nu, float(job["R_scale"]), dtype=float)
    ode_space = str(job.get("ode_space", "linear"))
    res = simulate_fec(
        sys_obj, Q=q_diag, R=r_diag, t_init=-0.5, t_end=3.0, dt=0.025, T_horizon=0.5, t_disturb=0.0,
        key_state_idx=mi["atp_c"], ode_space=ode_space,
    )
    m = res["metrics"]
    return {
        "regime": job["regime"],
        "draw_id": job["draw_id"],
        "ode_space": ode_space,
        "R_scale": float(job["R_scale"]),
        "converged": bool(m["converged"]),
        "atp_min": float(m["key_state_min_post"]),
        "atp_undershoot": float(1.0 - m["key_state_min_post"]),
        "settling_time_2pct": float(m["settling_time_2pct"]),
        "control_effort": float(m["control_effort"]),
        "elapsed_sec": round(time.perf_counter() - t0, 3),
    }


def run_fiveway_track2(
    df_kin: pd.DataFrame,
    df_mc: pd.DataFrame | None,
    out_dir: Path,
    *,
    isozyme_agg: str = "primary",
    x_mode: str = "phys",
    n_uncert_draws: int = 30,
    workers: int = 1,
    r_grid: list[float] | None = None,
    is_synthetic: bool = False,
    ode_space: str = "linear",
    no_plot: bool = False,
) -> dict[str, Any]:
    """Run 5-way comparison on e_coli_core: Ideal vs MC vs iCH360 Exp vs CatPred ± UQ vs GotEnzymes2."""
    t0 = time.perf_counter()
    out_dir.mkdir(parents=True, exist_ok=True)
    grid = list(r_grid) if r_grid is not None else list(_R_GRID)

    base_m, v_map = _get_ref()
    base_sys = build_ecoli_core_overflow(
        o2_uptake_cap=12.0, atpm_shock_frac=0.8, base_model=base_m, reference_fluxes=v_map
    )
    v_ref_map = {r: float(base_sys.metadata["v_ref"][j]) for j, r in enumerate(base_sys.flux_names)}
    full_rows, _ = aggregate_kinetics_table(df_kin, v_ref_map, isozyme_agg=isozyme_agg, x_mode=x_mode)
    catpred_km_rows = filter_substrate_kinetic_rows(base_sys, [r for r in full_rows if "km_mM" in r])
    ich_ref_rows = filter_substrate_kinetic_rows(base_sys, load_ich360_kinetics(referenced_only=True, organism="ecoli"))
    ich_all_rows = filter_substrate_kinetic_rows(base_sys, load_ich360_kinetics(referenced_only=False, organism="ecoli"))
    ge2_rows = filter_substrate_kinetic_rows(base_sys, load_gotenzymes2_kinetics("e_coli_core", organism="ecoli"))

    jobs: list[dict[str, Any]] = []
    for rv in grid:
        jobs.append({"regime": "ideal_ha1", "draw_id": -1, "R_scale": rv, "rows": [], "ode_space": ode_space})
        jobs.append({"regime": "ich360_exp_ref", "draw_id": -1, "R_scale": rv, "rows": ich_ref_rows, "ode_space": ode_space})
        jobs.append({"regime": "ich360_exp_all", "draw_id": -1, "R_scale": rv, "rows": ich_all_rows, "ode_space": ode_space})
        jobs.append({"regime": "catpred_mean", "draw_id": -1, "R_scale": rv, "rows": catpred_km_rows, "ode_space": ode_space})
        jobs.append({"regime": "gotenzymes2", "draw_id": -1, "R_scale": rv, "rows": ge2_rows, "ode_space": ode_space})
    for d in range(n_uncert_draws):
        drows = _sample_rows(catpred_km_rows, v_ref_map, seed=9500 + d)
        for rv in grid:
            jobs.append({"regime": "catpred_uq", "draw_id": d, "R_scale": rv, "rows": drows, "ode_space": ode_space})

    if workers > 1:
        with ProcessPoolExecutor(max_workers=workers) as pool:
            results = list(pool.map(_run_job, jobs))
    else:
        results = [_run_job(j) for j in jobs]
    df_res = pd.DataFrame(results)
    df_res.to_csv(out_dir / "track2_fiveway_metrics.csv", index=False)

    # Elasticity comparison table across sources
    elast_rows: list[dict[str, Any]] = []
    for src_name, rlist in (
        ("ich360_exp_ref", ich_ref_rows),
        ("catpred_mean", catpred_km_rows),
        ("gotenzymes2", ge2_rows),
    ):
        for r in rlist:
            elast_rows.append(
                {
                    "source": src_name,
                    "reaction_id": r["reaction_id"],
                    "substrate_id": r["substrate_id"],
                    "x_mM": float(r["x_mM"]),
                    "km_mM": float(r["km_mM"]),
                    "eps_mm": float(michaelis_menten_elasticity(float(r["x_mM"]) / float(r["km_mM"]))),
                }
            )
    df_elast_comp = pd.DataFrame(elast_rows)

    # Representative trajectories
    r_rep = float(grid[len(grid) // 2])
    traj_bundle: dict[str, dict[str, Any]] = {}
    for lbl, rows in (
        ("Ideal (HA=1)", []),
        ("iCH360 Exp (ref)", ich_ref_rows),
        ("CatPred Mean", catpred_km_rows),
        ("GotEnzymes2", ge2_rows),
    ):
        s = build_ecoli_core_overflow(
            o2_uptake_cap=12.0, atpm_shock_frac=0.8, base_model=base_m, reference_fluxes=v_map
        )
        if rows:
            s = apply_kinetic_table(s, rows)
        mi = s.metadata["state_index"]
        qd = np.full(s.nx, 0.05)
        qd[mi["atp_c"]] = 1.0
        if "nadh_c" in mi:
            qd[mi["nadh_c"]] = 0.3
        out = simulate_fec(
            s, Q=qd, R=np.full(s.nu, r_rep), t_init=-0.5, t_end=3.0, dt=0.025, T_horizon=0.5, t_disturb=0.0,
            key_state_idx=mi["atp_c"], ode_space=ode_space,
        )
        traj_bundle[lbl] = {"t": out["t"], "atp": out["x"][mi["atp_c"], :]}

    fig_path = out_dir / "track2_fiveway_pareto.png"
    if not no_plot:
        from openfec.plotting_track2 import plot_track2_fiveway

        plot_track2_fiveway(df_res, df_mc, df_elast_comp, traj_bundle, fig_path, is_synthetic=is_synthetic)

    summary = {
        "mode": "fiveway",
        "ode_space": ode_space,
        "synthetic": bool(is_synthetic),
        "n_applied_pairs": {
            "ich360_exp_ref": len(ich_ref_rows),
            "ich360_exp_all": len(ich_all_rows),
            "catpred_mean": len(catpred_km_rows),
            "gotenzymes2": len(ge2_rows),
        },
        "converged_rate": float(df_res["converged"].mean()),
        "total_jobs": int(len(df_res)),
        "elapsed_sec": round(time.perf_counter() - t0, 2),
        "figure": _repo_rel_posix(fig_path),
    }
    (out_dir / "track2_fiveway_summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    return summary


def main() -> None:
    p = argparse.ArgumentParser(description="Bridge CatPred kinetics CSV into OpenFEC-Bench")
    p.add_argument("--kinetics-csv", type=Path, default=ROOT / "results" / "track2" / "ecoli_core_catpred_kinetics.csv")
    p.add_argument("--mc-csv", type=Path, default=ROOT / "results" / "phase2" / "phase2_mc_ensemble.csv")
    p.add_argument("--out-dir", type=Path, default=None)
    p.add_argument("--isozyme-agg", choices=["primary", "geom_mean", "max_eff"], default="primary")
    p.add_argument("--x-mode", choices=["phys", "uniform"], default="phys")
    p.add_argument("--n-uncert-draws", type=int, default=30)
    p.add_argument("--workers", type=int, default=min(8, os.cpu_count() or 1))
    p.add_argument("--ode-space", choices=["linear", "log"], default="linear", help="ODE integration space (default: linear).")
    p.add_argument("--no-plot", action="store_true", help="Skip generating matplotlib PNG figures.")
    p.add_argument("--dry-run-synthetic", action="store_true")
    p.add_argument("--fiveway", action="store_true", help="Run 5-way comparison (Ideal vs MC vs iCH360 Exp vs CatPred ± UQ vs GotEnzymes2)")
    args = p.parse_args()

    out_dir = args.out_dir or (ROOT / "results" / ("track2_dryrun" if args.dry_run_synthetic else "track2"))
    out_dir.mkdir(parents=True, exist_ok=True)
    if args.dry_run_synthetic:
        df_kin = _make_synthetic_kinetics(ROOT / "data" / "track2" / "ecoli_core_km_input.csv", ROOT / "data" / "track2" / "ecoli_core_kcat_input.csv")
        df_kin.to_csv(out_dir / "synthetic_kinetics_input.csv", index=False)
    else:
        df_kin = pd.read_csv(args.kinetics_csv)

    if args.fiveway:
        df_mc = pd.read_csv(args.mc_csv) if args.mc_csv.exists() else None
        summary = run_fiveway_track2(
            df_kin,
            df_mc,
            out_dir,
            isozyme_agg=args.isozyme_agg,
            x_mode=args.x_mode,
            n_uncert_draws=args.n_uncert_draws,
            workers=args.workers,
            is_synthetic=args.dry_run_synthetic,
            ode_space=args.ode_space,
            no_plot=args.no_plot,
        )
        print(
            f"[Track2 Five-Way] Done in {summary['elapsed_sec']}s | conv={summary['converged_rate']*100:.1f}% | jobs={summary['total_jobs']}",
            flush=True,
        )
        return

    base_m, v_map = _get_ref()
    base_sys = build_ecoli_core_overflow(o2_uptake_cap=12.0, atpm_shock_frac=0.8, base_model=base_m, reference_fluxes=v_map)
    v_ref_map = {r: float(base_sys.metadata["v_ref"][j]) for j, r in enumerate(base_sys.flux_names)}
    full_rows, df_km_agg = aggregate_kinetics_table(df_kin, v_ref_map, isozyme_agg=args.isozyme_agg, x_mode=args.x_mode)
    km_only_rows = [r for r in full_rows if "km_mM" in r]

    jobs: list[dict[str, Any]] = []
    for rv in _R_GRID:
        jobs.append({"regime": "catpred_km_only", "draw_id": -1, "R_scale": rv, "rows": km_only_rows, "ode_space": args.ode_space})
        jobs.append({"regime": "catpred_km_kcat", "draw_id": -1, "R_scale": rv, "rows": full_rows, "ode_space": args.ode_space})
        jobs.append({"regime": "catpred_km_kcat_allo", "draw_id": -1, "R_scale": rv, "rows": full_rows, "ode_space": args.ode_space})
    for d in range(args.n_uncert_draws):
        drows = _sample_rows(full_rows, v_ref_map, seed=9000 + d)
        for rv in _R_GRID:
            jobs.append({"regime": "catpred_uncert", "draw_id": d, "R_scale": rv, "rows": drows, "ode_space": args.ode_space})

    print(
        f"[Track2 Bridge] jobs={len(jobs)} | ode_space={args.ode_space} | workers={args.workers} | synthetic={args.dry_run_synthetic}",
        flush=True,
    )
    t0 = time.perf_counter()
    if args.workers <= 1:
        results = [_run_job(j) for j in jobs]
    else:
        with ProcessPoolExecutor(max_workers=args.workers) as pool:
            results = list(pool.map(_run_job, jobs))
    df_res = pd.DataFrame(results)
    df_res.to_csv(out_dir / "track2_threeway_metrics.csv", index=False)

    # Representative trajectories at R ~ 11.6
    r_rep = float(_R_GRID[5])
    traj_bundle: dict[str, dict[str, Any]] = {}
    for lbl, rows, allo in (
        ("Ideal (HA=1)", [], None),
        ("CatPred Km+kcat", full_rows, None),
        ("CatPred+Allostery", full_rows, {("PFK", "atp_c"): -1.0, ("PYK", "fdp_c"): 0.8}),
    ):
        s = build_ecoli_core_overflow(o2_uptake_cap=12.0, atpm_shock_frac=0.8, allosteric_overrides=allo, base_model=base_m, reference_fluxes=v_map)
        if rows:
            s = apply_kinetic_table(s, rows)
        mi = s.metadata["state_index"]
        qd = np.full(s.nx, 0.05)
        qd[mi["atp_c"]] = 1.0
        if "nadh_c" in mi:
            qd[mi["nadh_c"]] = 0.3
        out = simulate_fec(
            s, Q=qd, R=np.full(s.nu, r_rep), t_init=-0.5, t_end=3.0, dt=0.025, T_horizon=0.5, t_disturb=0.0,
            key_state_idx=mi["atp_c"], ode_space=args.ode_space,
        )
        traj_bundle[lbl] = {"t": out["t"], "atp": out["x"][mi["atp_c"], :]}

    if args.mc_csv.exists():
        df_mc = pd.read_csv(args.mc_csv)
    else:
        print(
            f"[WARN] Phase 2 MC CSV not found at {args.mc_csv}; proceeding without MC reference band.",
            file=sys.stderr,
        )
        df_mc = pd.DataFrame(columns=["converged", "is_baseline", "R_scale", "control_effort", "atp_undershoot"])

    fig_path = out_dir / "track2_threeway_pareto.png"
    if not args.no_plot:
        from openfec.plotting_track2 import plot_track2_threeway

        plot_track2_threeway(df_res, df_mc, df_km_agg, traj_bundle, fig_path, is_synthetic=args.dry_run_synthetic)

    mc_ens = df_mc[(df_mc["converged"] == True) & (df_mc["is_baseline"] == False)] if not df_mc.empty else df_mc
    p05 = mc_ens.groupby("R_scale")["atp_undershoot"].quantile(0.05) if not mc_ens.empty else pd.Series(dtype=float)
    p95 = mc_ens.groupby("R_scale")["atp_undershoot"].quantile(0.95) if not mc_ens.empty else pd.Series(dtype=float)
    cp_ok = df_res[(df_res["regime"] == "catpred_km_kcat") & (df_res["converged"] == True)]
    if p05.empty:
        pct_in_band: float | None = None
    else:
        in_band = 0
        for _, row in cp_ok.iterrows():
            nearest_r = min(p05.index, key=lambda x: abs(x - row["R_scale"]))
            if p05[nearest_r] <= row["atp_undershoot"] <= p95[nearest_r]:
                in_band += 1
        pct_in_band = round(100.0 * in_band / max(1, len(cp_ok)), 1)
    summary = {
        "ode_space": args.ode_space,
        "synthetic": bool(args.dry_run_synthetic),
        "isozyme_agg": args.isozyme_agg,
        "x_mode": args.x_mode,
        "n_mapped_km_pairs": int(len(df_km_agg)),
        "mean_mm_elasticity": float(df_km_agg["eps_mm"].mean()) if not df_km_agg.empty else float("nan"),
        "converged_rate": float(df_res["converged"].mean()),
        "pct_catpred_in_mc_5_95": pct_in_band,
        "total_jobs": int(len(df_res)),
        "elapsed_sec": round(time.perf_counter() - t0, 2),
        "figure": _repo_rel_posix(fig_path),
    }
    (out_dir / "track2_summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print(f"[Track2 Bridge] Done in {summary['elapsed_sec']}s | conv={summary['converged_rate']*100:.1f}% | in_MC_band={summary['pct_catpred_in_mc_5_95']}%", flush=True)


if __name__ == "__main__":
    main()
