"""Phase 0 local prototype runner: verify Xiao 2023 Fig. 5 & compare 3 biological systems."""

from __future__ import annotations

import argparse
import json
import sys
import time
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from openfec import (
    build_glycolysis_paper,
    build_microbial_crossfeeding,
    build_mito_energy_coupling,
    build_overflow_metabolism,
    simulate_fec,
    solve_static_fba,
    verify_steady_state,
)
from openfec._mpl_style import ensure_agg_backend

OUT_DIR = ROOT / "results"


def run_glycolysis_verification(out_dir: Path, no_plot: bool = False) -> dict:
    sys_obj = build_glycolysis_paper(t_disturb=0.0)
    ss_res = verify_steady_state(sys_obj, t_before=-1.0)
    print(f"[PASS] {sys_obj.name} steady-state residual = {ss_res:.2e}")

    Q = np.diag([0.3, 0.08])
    r_vals = [3.0, 4.25, 5.5]
    runs = {}
    fig, axes, plt = None, None, None
    if not no_plot:
        ensure_agg_backend()
        import matplotlib.pyplot as plt  # noqa: PLC0415

        fig, axes = plt.subplots(2, 1, figsize=(8.5, 6.2), sharex=True)
    blues = ["#0b4f8a", "#2b83ba", "#74add1"]

    for r, col in zip(r_vals, blues):
        t0 = time.perf_counter()
        res = simulate_fec(
            sys_obj, Q=Q, R=np.diag([r, r]), t_init=-10.0, t_end=40.0,
            dt=0.03, T_horizon=0.6, t_disturb=0.0, key_state_idx=1, max_step_dlogu=None,
        )
        elapsed = time.perf_counter() - t0
        m = res["metrics"]
        m["elapsed_sec"] = round(elapsed, 2)
        runs[f"R={r}"] = m
        if axes is not None:
            axes[0].plot(res["t"], res["x"][1], color=col, lw=2.0, label=f"FEC (R={r})")
            axes[1].plot(res["t"], res["v"][1], color=col, lw=2.0, label=f"FEC (R={r})")
        print(f"  R={r:<4} | conv={m['converged']} | min_ATP={m['key_state_min_post']:.4f} | p2p={m['key_state_p2p_post']:.4f} | {elapsed:.1f}s")

    fba_pre = solve_static_fba(sys_obj.S, sys_obj.Sw, sys_obj.eval_w(-1.0), np.array([1.0, 1.0]), [(0, None)] * 2)
    fba_post = solve_static_fba(sys_obj.S, sys_obj.Sw, sys_obj.eval_w(1.0), np.array([1.0, 1.0]), [(0, None)] * 2)
    if fig is not None and axes is not None and plt is not None:
        t_fba = np.array([-10.0, 0.0, 0.0, 40.0])
        v_fba = np.array([fba_pre[1], fba_pre[1], fba_post[1], fba_post[1]])
        axes[1].plot(t_fba, v_fba, color="#ff7f0e", lw=2.2, ls="--", label="Static FBA")

        axes[0].set_ylabel("ATP ($x_2$)")
        axes[0].set_ylim(0.80, 1.10)
        axes[0].set_title("Phase 0 Parity Check: Glycolysis (Xiao et al., ACC 2023 Fig. 5)")
        axes[0].legend(loc="upper right", frameon=True, fontsize=9)
        axes[0].grid(alpha=0.25)

        axes[1].set_ylabel("PK Flux ($v_2$)")
        axes[1].set_xlabel("Time")
        axes[1].set_ylim(0.90, 1.25)
        axes[1].set_xlim(-10, 40)
        axes[1].legend(loc="upper right", frameon=True, fontsize=9)
        axes[1].grid(alpha=0.25)

        fig.tight_layout()
        fig.savefig(out_dir / "phase0_glycolysis_verify.png", dpi=160)
        plt.close(fig)
    return {"steady_state_residual": ss_res, "runs": runs}


def run_three_systems_comparison(out_dir: Path, no_plot: bool = False) -> dict:
    specs = [
        {
            "key": "overflow_metabolism",
            "title": "System 1: Core Carbon & Crabtree/Warburg Overflow",
            "sys": build_overflow_metabolism(t_disturb=0.0),
            "Q": np.diag([0.15, 0.15, 0.35, 0.25]),
            "regimes": [
                ("Aggressive", np.diag([1.0] * 5), "#0b4f8a"),
                ("Balanced", np.diag([4.0] * 5), "#2b83ba"),
                ("Conservative", np.diag([12.0] * 5), "#74add1"),
            ],
            "key_state": 2,
            "state_label": "ATP (normalized)",
            "key_flux": 3,
            "flux_label": "Overflow Flux $v_4$",
            "fba_c": np.array([1.0, 0.0, 0.0, 0.0, 0.0]),
            "fba_bounds": [(0, None), (0, None), (0, None), (0, None), (0, 3.3)],
        },
        {
            "key": "microbial_crossfeeding",
            "title": "System 2: Two-Species Microbial Cross-Feeding",
            "sys": build_microbial_crossfeeding(t_disturb=0.0),
            "Q": np.diag([0.2, 0.2, 0.4, 0.3]),
            "regimes": [
                ("Aggressive", np.diag([1.0, 1.0, 1.0, 1.0]), "#1b7837"),
                ("Balanced", np.diag([4.0, 4.0, 4.0, 4.0]), "#5aae61"),
                ("Asym. Stiff Sp2", np.diag([2.0, 2.0, 15.0, 15.0]), "#a6dba0"),
            ],
            "key_state": 2,
            "state_label": "Species 1 Energy ($E_1$)",
            "key_flux": 1,
            "flux_label": "Sp1 Cross-Feed Flux $v_2$",
            "fba_c": np.array([1.0, 1.0, 1.0, 1.0]),
            "fba_bounds": [(0, None)] * 4,
        },
        {
            "key": "mito_energy_coupling",
            "title": "System 3: Glycolysis-Mitochondria Energy Coupling",
            "sys": build_mito_energy_coupling(t_disturb=0.0),
            "Q": np.diag([0.12, 0.12, 0.18, 0.45]),
            "regimes": [
                ("Aggressive", np.diag([1.0, 1.0, 1.0, 1.0]), "#762a83"),
                ("Balanced", np.diag([4.0, 4.0, 4.0, 4.0]), "#9970ab"),
                ("Stiff OxPhos ($R_4$=20)", np.diag([2.0, 2.0, 2.0, 20.0]), "#c2a5cf"),
            ],
            "key_state": 3,
            "state_label": "Cytosolic ATP",
            "key_flux": 3,
            "flux_label": "OxPhos Flux $v_4$",
            "fba_c": np.array([1.0, 1.0, 1.0, 1.0]),
            "fba_bounds": [(0, None)] * 4,
        },
    ]

    fig, axes, plt = None, None, None
    if not no_plot:
        ensure_agg_backend()
        import matplotlib.pyplot as plt  # noqa: PLC0415

        fig, axes = plt.subplots(3, 2, figsize=(12.0, 9.6), sharex=True)
    summary: dict = {}

    for row, sp in enumerate(specs):
        sys_obj = sp["sys"]
        ss_res = verify_steady_state(sys_obj, t_before=-1.0)
        print(f"\n[PASS] {sys_obj.name} steady-state residual = {ss_res:.2e}")
        fba_pre = solve_static_fba(sys_obj.S, sys_obj.Sw, sys_obj.eval_w(-1.0), sp["fba_c"], sp["fba_bounds"])
        fba_post = solve_static_fba(sys_obj.S, sys_obj.Sw, sys_obj.eval_w(1.0), sp["fba_c"], sp["fba_bounds"])
        t_fba = np.array([-5.0, 0.0, 0.0, 35.0])
        v_fba = np.array([fba_pre[sp["key_flux"]], fba_pre[sp["key_flux"]], fba_post[sp["key_flux"]], fba_post[sp["key_flux"]]])

        runs = {}
        ax_x = axes[row, 0] if axes is not None else None
        ax_v = axes[row, 1] if axes is not None else None
        for label, R, col in sp["regimes"]:
            t0 = time.perf_counter()
            res = simulate_fec(
                sys_obj, Q=sp["Q"], R=R, t_init=-5.0, t_end=35.0,
                dt=0.05, T_horizon=1.0, t_disturb=0.0, key_state_idx=sp["key_state"],
            )
            elapsed = time.perf_counter() - t0
            m = res["metrics"]
            m["elapsed_sec"] = round(elapsed, 2)
            runs[label] = m
            if ax_x is not None and ax_v is not None:
                ax_x.plot(res["t"], res["x"][sp["key_state"]], color=col, lw=2.1, label=label)
                ax_v.plot(res["t"], res["v"][sp["key_flux"]], color=col, lw=2.1, label=label)
            print(
                f"  {label:<22} | conv={m['converged']} | min={m['key_state_min_post']:.3f} | "
                f"p2p={m['key_state_p2p_post']:.3f} | settle={m['settling_time_2pct']:.2f} | "
                f"effort={m['control_effort']:.3f} | {elapsed:.1f}s"
            )

        if ax_x is not None and ax_v is not None:
            ax_x.axhline(sys_obj.xr_func(1.0)[sp["key_state"]], color="#666666", lw=1.0, ls=":", label="Target $x_r$")
            ax_x.axvline(0.0, color="#999999", lw=0.8, ls="--")
            ax_x.set_title(f"{sp['title']} — State", fontsize=10.5)
            ax_x.set_ylabel(sp["state_label"])
            ax_x.legend(loc="best", fontsize=8, frameon=True)
            ax_x.grid(alpha=0.25)

            ax_v.plot(t_fba, v_fba, color="#ff7f0e", lw=2.2, ls="--", label="Static FBA")
            ax_v.axvline(0.0, color="#999999", lw=0.8, ls="--")
            ax_v.set_title(f"{sp['title']} — Flux vs Static FBA", fontsize=10.5)
            ax_v.set_ylabel(sp["flux_label"])
            ax_v.legend(loc="best", fontsize=8, frameon=True)
            ax_v.grid(alpha=0.25)

        summary[sp["key"]] = {
            "name": sys_obj.name,
            "steady_state_residual": ss_res,
            "fba_pre": np.round(fba_pre, 4).tolist(),
            "fba_post": np.round(fba_post, 4).tolist(),
            "runs": runs,
        }

    if fig is not None and axes is not None and plt is not None:
        axes[2, 0].set_xlabel("Time")
        axes[2, 1].set_xlabel("Time")
        axes[2, 0].set_xlim(-5, 35)
        fig.suptitle("OpenFEC-Bench Phase 0: 3 Candidate Biological Systems ($0 Local Prototype)", fontsize=12.5, y=0.995)
        fig.tight_layout(rect=(0, 0, 1, 0.98))
        fig.savefig(out_dir / "phase0_3systems_overview.png", dpi=160)
        plt.close(fig)
    return summary


def main() -> None:
    parser = argparse.ArgumentParser(description="OpenFEC-Bench Phase 0 prototype verification runner.")
    parser.add_argument("--out-dir", type=Path, default=OUT_DIR, help="Output directory for JSON and figures.")
    parser.add_argument("--no-plot", action="store_true", help="Skip generating matplotlib PNG figures.")
    args = parser.parse_args()

    out_dir = args.out_dir
    out_dir.mkdir(parents=True, exist_ok=True)
    t_start = time.perf_counter()
    gly_summary = run_glycolysis_verification(out_dir=out_dir, no_plot=args.no_plot)
    sys_summary = run_three_systems_comparison(out_dir=out_dir, no_plot=args.no_plot)
    payload = {"glycolysis_verify": gly_summary, "candidate_systems": sys_summary}
    (out_dir / "phase0_metrics.json").write_text(json.dumps(payload, indent=2), encoding="utf-8")
    print(f"\nAll Phase 0 simulations completed in {time.perf_counter() - t_start:.1f}s.")
    print(f"Saved outputs to {out_dir}")


if __name__ == "__main__":
    main()
