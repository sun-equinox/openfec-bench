"""Plotting utilities for OpenFEC-Bench Phase 1 sweeps."""

from __future__ import annotations

from pathlib import Path
from typing import Any, Mapping, Sequence

import numpy as np
import pandas as pd
from ._mpl_style import ensure_agg_backend, save_figure

REGIME_LABELS = [
    "0: Viable & Smooth",
    "1: Viable & Sluggish",
    "2: Energy Crisis\n(ATP < 0.6 / Slack)",
    "3: Collapse / Failure",
]
REGIME_COLORS = ["#2b83ba", "#fdae61", "#d7191c", "#4d4d4d"]


def _pareto_front(x: np.ndarray, y: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Return non-dominated points minimizing both x and y, sorted by x."""
    order = np.argsort(x)
    xs, ys = [], []
    best_y = np.inf
    for idx in order:
        if y[idx] <= best_y:
            xs.append(x[idx])
            ys.append(y[idx])
            best_y = y[idx]
    return np.asarray(xs), np.asarray(ys)


def plot_phase1_pareto(
    df_pareto: pd.DataFrame,
    fba_baselines: Mapping[str, Mapping[str, Any]],
    out_path: str | Path,
) -> None:
    """Plot speed-robustness Pareto fronts comparing overflow vs aerobic regimes."""
    ensure_agg_backend()
    import matplotlib.pyplot as plt

    fig, axes = plt.subplots(1, 2, figsize=(12.2, 5.2))
    palette = {"overflow_o2_12": "#0b4f8a", "aerobic_o2_22": "#1b7837"}
    labels = {"overflow_o2_12": "Overflow (O2 <= 12)", "aerobic_o2_22": "Aerobic (O2 <= 22)"}
    markers = ["o", "s", "^", "D"]

    for regime_key, g_reg in df_pareto.groupby("o2_regime"):
        color = palette.get(str(regime_key), "#555555")
        base_label = labels.get(str(regime_key), str(regime_key))
        horizons = sorted(g_reg["T_horizon"].unique())
        for hi, h_val in enumerate(horizons):
            sub = g_reg[(g_reg["T_horizon"] == h_val) & (g_reg["converged"])].copy()
            if sub.empty:
                continue
            mk = markers[hi % len(markers)]
            lbl = f"{base_label}, T={h_val:g}"
            axes[0].scatter(
                sub["control_effort"],
                sub["atp_undershoot"],
                color=color,
                marker=mk,
                alpha=0.75,
                s=44,
                label=lbl,
            )
            px, py = _pareto_front(
                sub["control_effort"].to_numpy(), sub["atp_undershoot"].to_numpy()
            )
            axes[0].plot(px, py, color=color, lw=1.8, ls="-" if hi == 0 else "--", alpha=0.9)

            axes[1].scatter(
                sub["settling_time_2pct"],
                sub["atp_undershoot"],
                color=color,
                marker=mk,
                alpha=0.75,
                s=44,
                label=lbl,
            )

    ov_base = fba_baselines.get("overflow_o2_12")
    if ov_base:
        ac_pre = ov_base["pre"].get("ACKr", 0.0)
        ac_post = ov_base["post"].get("ACKr", 0.0)
        axes[1].text(
            0.97,
            0.04,
            f"Static pFBA (O2<=12, +80%):\n|ACKr| {abs(ac_pre):.2f} -> {abs(ac_post):.2f}",
            transform=axes[1].transAxes,
            ha="right",
            va="bottom",
            fontsize=8.5,
            bbox={"boxstyle": "round,pad=0.35", "facecolor": "#f7f7f7", "edgecolor": "#bbbbbb"},
        )

    axes[0].set_xscale("log")
    axes[0].set_xlabel("Control Effort ($\\int \\|\\dot{u}/u\\|^2 dt$)")
    axes[0].set_ylabel("ATP Undershoot ($1 - x_{\\mathrm{ATP,min}}$)")
    axes[0].set_title("Effort vs ATP Robustness Pareto Front")
    axes[0].grid(alpha=0.25)
    axes[0].legend(fontsize=8, frameon=True)

    axes[1].set_xlabel("2% Settling Time")
    axes[1].set_ylabel("ATP Undershoot ($1 - x_{\\mathrm{ATP,min}}$)")
    axes[1].set_title("Settling Time vs ATP Robustness")
    axes[1].grid(alpha=0.25)
    axes[1].legend(fontsize=8, frameon=True)

    fig.suptitle("Phase 1 E. coli Core: Speed-Robustness Tradeoff", fontsize=12.5)
    fig.tight_layout(rect=(0, 0, 1, 0.95))
    save_figure(fig, out_path, dpi=160)


def plot_phase1_phase_diagram(df_phase: pd.DataFrame, out_path: str | Path) -> None:
    """Plot 2D stability heatmap and discrete viability map over (log10(R), shock)."""
    ensure_agg_backend()
    import matplotlib.pyplot as plt
    from matplotlib.colors import BoundaryNorm, ListedColormap
    from matplotlib.patches import Patch

    r_vals = np.sort(df_phase["R_scale"].unique())
    s_vals = np.sort(df_phase["shock_frac"].unique())
    log_r = np.log10(r_vals)

    atp_grid = (
        df_phase.pivot(index="shock_frac", columns="R_scale", values="atp_min")
        .reindex(index=s_vals, columns=r_vals)
        .to_numpy()
    )
    reg_grid = (
        df_phase.pivot(index="shock_frac", columns="R_scale", values="regime")
        .reindex(index=s_vals, columns=r_vals)
        .to_numpy()
    )

    fig, axes = plt.subplots(1, 2, figsize=(12.6, 5.1))
    extent = [log_r[0], log_r[-1], s_vals[0] * 100.0, s_vals[-1] * 100.0]

    im0 = axes[0].imshow(
        atp_grid,
        origin="lower",
        aspect="auto",
        extent=extent,
        vmin=0.25,
        vmax=1.0,
        cmap="viridis",
    )
    if len(r_vals) >= 2 and len(s_vals) >= 2 and np.nanmin(atp_grid) < 0.6 < np.nanmax(atp_grid):
        X, Y = np.meshgrid(log_r, s_vals * 100.0)
        cs = axes[0].contour(X, Y, atp_grid, levels=[0.6], colors="white", linewidths=2.2, linestyles="--")
        axes[0].clabel(cs, fmt="ATP=%.1f", fontsize=8.5)
    cbar0 = fig.colorbar(im0, ax=axes[0])
    cbar0.set_label("Minimum Post-Shock ATP ($x_{\\mathrm{ATP,min}}$)")
    axes[0].set_xlabel("$\\log_{10}(R_{\\mathrm{scale}})$")
    axes[0].set_ylabel("ATPM Shock (%)")
    axes[0].set_title("Minimum ATP Viability Surface")

    cmap = ListedColormap(REGIME_COLORS)
    norm = BoundaryNorm([-0.5, 0.5, 1.5, 2.5, 3.5], cmap.N)
    axes[1].imshow(
        reg_grid,
        origin="lower",
        aspect="auto",
        extent=extent,
        cmap=cmap,
        norm=norm,
    )
    axes[1].set_xlabel("$\\log_{10}(R_{\\mathrm{scale}})$")
    axes[1].set_ylabel("ATPM Shock (%)")
    axes[1].set_title("Discrete Stability Regime Map")
    handles = [Patch(facecolor=c, label=l) for c, l in zip(REGIME_COLORS, REGIME_LABELS)]
    axes[1].legend(handles=handles, loc="upper left", fontsize=7.5, frameon=True)

    fig.suptitle("Phase 1 E. coli Core (O2 <= 12): 2D Stability Phase Diagram", fontsize=12.5)
    fig.tight_layout(rect=(0, 0, 1, 0.95))
    save_figure(fig, out_path, dpi=160)


def plot_phase1_trajectories(
    trajectories: Sequence[Mapping[str, Any]],
    fba_baseline: Mapping[str, Any],
    out_path: str | Path,
) -> None:
    """Plot 2x2 closed-loop trajectories for representative R values vs Static pFBA."""
    ensure_agg_backend()
    import matplotlib.pyplot as plt

    fig, axes = plt.subplots(2, 2, figsize=(11.6, 8.0), sharex=True)
    colors = ["#0b4f8a", "#2b83ba", "#d95f02", "#762a83"]

    t_min = min(float(tr["t"][0]) for tr in trajectories)
    t_max = max(float(tr["t"][-1]) for tr in trajectories)
    t_fba = np.array([t_min, 0.0, 0.0, t_max])

    for idx, tr in enumerate(trajectories):
        c = colors[idx % len(colors)]
        lbl = tr["label"]
        t = tr["t"]
        axes[0, 0].plot(t, tr["atp"], color=c, lw=2.0, label=lbl)
        axes[0, 1].plot(t, tr["nadh"], color=c, lw=2.0, label=lbl)
        axes[1, 0].plot(t, tr["ackr"], color=c, lw=2.0, label=lbl)
        axes[1, 1].plot(t, tr["biomass"], color=c, lw=2.0, label=lbl)

    axes[0, 0].axhline(1.0, color="#666666", lw=1.0, ls=":", label="Target (1.0)")
    axes[0, 0].axhline(0.6, color="#d7191c", lw=1.2, ls="--", label="Floor (0.6)")
    axes[0, 0].set_ylabel("ATP (atp_c, norm.)")
    axes[0, 0].set_title("Cytosolic ATP")

    axes[0, 1].axhline(1.0, color="#666666", lw=1.0, ls=":", label="Target (1.0)")
    axes[0, 1].set_ylabel("NADH (nadh_c, norm.)")
    axes[0, 1].set_title("Cytosolic NADH")

    ac_pre = abs(float(fba_baseline["pre"].get("ACKr", 0.0)))
    ac_post = abs(float(fba_baseline["post"].get("ACKr", 0.0)))
    axes[1, 0].plot(t_fba, [ac_pre, ac_pre, ac_post, ac_post], color="#ff7f0e", lw=2.0, ls="--", label="Static pFBA")
    axes[1, 0].set_ylabel("|ACKr| Overflow Flux")
    axes[1, 0].set_title("Acetate Overflow Flux vs Static pFBA")
    axes[1, 0].set_xlabel("Time")

    b_pre = float(fba_baseline["pre"].get("Biomass_Ecoli_core", 0.0))
    b_post = float(fba_baseline["post"].get("Biomass_Ecoli_core", 0.0))
    axes[1, 1].plot(t_fba, [b_pre, b_pre, b_post, b_post], color="#ff7f0e", lw=2.0, ls="--", label="Static pFBA")
    axes[1, 1].set_ylabel("Biomass Flux")
    axes[1, 1].set_title("Growth Rate vs Static pFBA")
    axes[1, 1].set_xlabel("Time")

    for ax in axes.flat:
        ax.axvline(0.0, color="#999999", lw=0.8, ls="--")
        ax.grid(alpha=0.25)
        ax.legend(fontsize=8, frameon=True, loc="best")
        ax.set_xlim(t_min, t_max)

    shock_pct = fba_baseline.get("atpm_shock_frac", 0.0) * 100.0
    fig.suptitle(
        f"Phase 1 E. coli Core (O2 <= {fba_baseline.get('o2_uptake_cap', 12):g}, ATPM +{shock_pct:.0f}%): FEC vs Static pFBA",
        fontsize=12.5,
    )
    fig.tight_layout(rect=(0, 0, 1, 0.95))
    save_figure(fig, out_path, dpi=160)
