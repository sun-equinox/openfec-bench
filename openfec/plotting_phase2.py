"""Plotting utilities for OpenFEC-Bench Phase 2 scale-up sweeps."""

from __future__ import annotations

from pathlib import Path
from typing import Any, Mapping

import numpy as np
import pandas as pd
from ._mpl_style import ensure_agg_backend, save_figure


def plot_phase2_o2_atlas(
    df_o2: pd.DataFrame,
    fba_by_o2: Mapping[str, Mapping[str, Any]],
    out_path: str | Path,
) -> None:
    """Plot regulatory effort surge across O2 caps and overlaid viability boundaries."""
    ensure_agg_backend()
    import matplotlib.pyplot as plt

    fig, axes = plt.subplots(1, 2, figsize=(12.6, 5.2))
    o2_vals = np.sort(df_o2["o2_cap"].unique())

    # Select representative mid shock (~0.8) and mid R (~10) from available grid.
    shocks = np.sort(df_o2["shock_frac"].unique())
    rs = np.sort(df_o2["R_scale"].unique())
    sh_rep = float(shocks[np.argmin(np.abs(shocks - 0.8))])
    r_rep = float(rs[np.argmin(np.abs(np.log10(rs) - np.log10(10.0)))])

    sub_rep = df_o2[
        (np.isclose(df_o2["shock_frac"], sh_rep))
        & (np.isclose(df_o2["R_scale"], r_rep))
        & (df_o2["converged"])
    ].sort_values("o2_cap")

    ax_eff = axes[0]
    if not sub_rep.empty:
        ax_eff.plot(
            sub_rep["o2_cap"],
            sub_rep["control_effort"],
            color="#0b4f8a",
            marker="o",
            lw=2.2,
            label=f"Control Effort (R={r_rep:.2g}, shock=+{sh_rep*100:.0f}%)",
        )
    ax_eff.set_xlabel("O2 Uptake Cap (mmol/gDW/h)")
    ax_eff.set_ylabel("Control Effort", color="#0b4f8a")
    ax_eff.tick_params(axis="y", labelcolor="#0b4f8a")
    ax_eff.grid(alpha=0.25)

    ax_ac = ax_eff.twinx()
    ackr_pre = [abs(float(fba_by_o2.get(f"{v:g}", {}).get("pre", {}).get("ACKr", 0.0))) for v in o2_vals]
    ackr_post = [abs(float(fba_by_o2.get(f"{v:g}", {}).get("post", {}).get("ACKr", 0.0))) for v in o2_vals]
    ax_ac.plot(o2_vals, ackr_pre, color="#ff7f0e", ls="--", marker="s", lw=1.8, label="pFBA |ACKr| Pre")
    ax_ac.plot(o2_vals, ackr_post, color="#d7191c", ls=":", marker="^", lw=1.8, label="pFBA |ACKr| Post")
    ax_ac.set_ylabel("Acetate Overflow |ACKr|", color="#d7191c")
    ax_ac.tick_params(axis="y", labelcolor="#d7191c")
    h1, l1 = ax_eff.get_legend_handles_labels()
    h2, l2 = ax_ac.get_legend_handles_labels()
    ax_eff.legend(h1 + h2, l1 + l2, loc="upper right", fontsize=8, frameon=True)
    ax_eff.set_title("Control Effort Surge vs Acetate Overflow")

    cmap = plt.get_cmap("plasma", max(len(o2_vals), 2))
    for idx, o2 in enumerate(o2_vals):
        g = df_o2[df_o2["o2_cap"] == o2]
        r_g = np.sort(g["R_scale"].unique())
        max_shock = []
        for rv in r_g:
            viable = g[(g["R_scale"] == rv) & (g["converged"]) & (g["atp_min"] >= 0.6)]
            max_shock.append(float(viable["shock_frac"].max() * 100.0) if not viable.empty else 0.0)
        axes[1].plot(
            np.log10(r_g),
            max_shock,
            color=cmap(idx),
            marker="o",
            ms=4,
            lw=2.0,
            label=f"O2 <= {o2:g}",
        )
    axes[1].set_xlabel("$\\log_{10}(R_{\\mathrm{scale}})$")
    axes[1].set_ylabel("Max Survivable ATPM Shock (%)")
    axes[1].set_title("Viability Boundary (ATP >= 0.6) Across O2 Gradient")
    axes[1].grid(alpha=0.25)
    axes[1].legend(fontsize=8, frameon=True, loc="best")

    fig.suptitle("Phase 2 E. coli Core: Full Oxygen Gradient Atlas", fontsize=12.5)
    fig.tight_layout(rect=(0, 0, 1, 0.95))
    save_figure(fig, out_path, dpi=160)


def plot_phase2_kinetics(df_kin: pd.DataFrame, out_path: str | Path) -> None:
    """Plot 2D allostery & saturation sensitivity heatmaps."""
    ensure_agg_backend()
    import matplotlib.pyplot as plt

    fig, axes = plt.subplots(1, 2, figsize=(12.6, 5.1))

    g1 = df_kin[(df_kin["grid"] == "sub_vs_pfk") & (df_kin["converged"])]
    if not g1.empty:
        xs = np.sort(g1["pfk_atp"].unique())
        ys = np.sort(g1["sub_e"].unique())
        eff = g1.pivot(index="sub_e", columns="pfk_atp", values="control_effort").reindex(index=ys, columns=xs).to_numpy()
        atp = g1.pivot(index="sub_e", columns="pfk_atp", values="atp_min").reindex(index=ys, columns=xs).to_numpy()
        im0 = axes[0].imshow(eff, origin="lower", aspect="auto", extent=[xs[0], xs[-1], ys[0], ys[-1]], cmap="magma_r")
        if len(xs) >= 2 and len(ys) >= 2 and np.nanmax(atp) > np.nanmin(atp):
            X, Y = np.meshgrid(xs, ys)
            cs = axes[0].contour(X, Y, atp, levels=4, colors="cyan", linewidths=1.2, linestyles="--")
            axes[0].clabel(cs, fmt="%.2f", fontsize=7.5)
        fig.colorbar(im0, ax=axes[0], label="Control Effort")
    axes[0].set_xlabel("PFK-ATP Allosteric Elasticity")
    axes[0].set_ylabel("Substrate Elasticity (Saturation)")
    axes[0].set_title("Saturation vs PFK Feedback (Effort & ATP Contour)")

    g2 = df_kin[(df_kin["grid"] == "pfk_vs_pyk") & (df_kin["converged"])]
    if not g2.empty:
        xs = np.sort(g2["pfk_atp"].unique())
        ys = np.sort(g2["pyk_fbp"].unique())
        atp = g2.pivot(index="pyk_fbp", columns="pfk_atp", values="atp_min").reindex(index=ys, columns=xs).to_numpy()
        im1 = axes[1].imshow(atp, origin="lower", aspect="auto", extent=[xs[0], xs[-1], ys[0], ys[-1]], cmap="viridis")
        fig.colorbar(im1, ax=axes[1], label="Min Post-Shock ATP")
    axes[1].set_xlabel("PFK-ATP Allosteric Elasticity")
    axes[1].set_ylabel("PYK-FBP Feedforward Elasticity")
    axes[1].set_title("PFK Feedback vs PYK Feedforward (ATP Min)")

    fig.suptitle("Phase 2 E. coli Core (O2 <= 12, +100% Shock, R=15): Kinetics & Allostery", fontsize=12.2)
    fig.tight_layout(rect=(0, 0, 1, 0.95))
    save_figure(fig, out_path, dpi=160)


def plot_phase2_mc_pareto(df_mc: pd.DataFrame, out_path: str | Path) -> None:
    """Plot Monte Carlo kinetic ensemble Pareto uncertainty bands vs baseline."""
    ensure_agg_backend()
    import matplotlib.pyplot as plt

    fig, axes = plt.subplots(1, 2, figsize=(12.4, 5.1))
    conv = df_mc[df_mc["converged"]].copy()
    ens = conv[~conv["is_baseline"]]
    base = conv[conv["is_baseline"]].sort_values("R_scale")

    for ax, xcol, xlabel, title, use_log in (
        (axes[0], "control_effort", "Control Effort", "Effort vs ATP Robustness (MC Ensemble)", True),
        (axes[1], "settling_time_2pct", "2% Settling Time", "Settling Time vs ATP Robustness", False),
    ):
        if not ens.empty:
            grp = ens.groupby("R_scale")
            stats = pd.DataFrame(
                {
                    "x_med": grp[xcol].median(),
                    "y_med": grp["atp_undershoot"].median(),
                    "y_p25": grp["atp_undershoot"].quantile(0.25),
                    "y_p75": grp["atp_undershoot"].quantile(0.75),
                    "y_p05": grp["atp_undershoot"].quantile(0.05),
                    "y_p95": grp["atp_undershoot"].quantile(0.95),
                }
            ).sort_values("x_med")
            xv = stats["x_med"].to_numpy()
            ax.fill_between(xv, stats["y_p05"], stats["y_p95"], color="#2b83ba", alpha=0.18, label="MC 5-95% band")
            ax.fill_between(xv, stats["y_p25"], stats["y_p75"], color="#2b83ba", alpha=0.38, label="MC 25-75% IQR")
            ax.plot(xv, stats["y_med"], color="#0b4f8a", marker="o", lw=2.2, label="MC Median")

        if not base.empty:
            bs = base.sort_values(xcol)
            ax.plot(bs[xcol], bs["atp_undershoot"], color="#d7191c", ls="--", marker="s", lw=2.0, label="Baseline (HA=1)")

        if use_log:
            ax.set_xscale("log")
        ax.set_xlabel(xlabel)
        ax.set_ylabel("ATP Undershoot ($1 - x_{\\mathrm{ATP,min}}$)")
        ax.set_title(title)
        ax.grid(alpha=0.25)
        ax.legend(fontsize=8, frameon=True)

    fig.suptitle("Phase 2 E. coli Core (O2 <= 12, +80%): Kinetic Uncertainty Pareto", fontsize=12.5)
    fig.tight_layout(rect=(0, 0, 1, 0.95))
    save_figure(fig, out_path, dpi=160)


def plot_phase2_aux_systems(df_aux: pd.DataFrame, out_path: str | Path) -> None:
    """Plot 2x2 summary for System 2 (cross-feeding) and System 3 (mito coupling)."""
    ensure_agg_backend()
    import matplotlib.pyplot as plt

    fig, axes = plt.subplots(2, 2, figsize=(12.2, 8.6))

    s2_map = df_aux[(df_aux["subkind"] == "sys2_ratio_shock") & (df_aux["converged"])]
    if not s2_map.empty:
        xs = np.log10(np.sort(s2_map["R_param"].unique()))
        ys = np.sort(s2_map["shock_param"].unique())
        grid = s2_map.pivot(index="shock_param", columns="R_param", values="key_state_min").to_numpy()
        im0 = axes[0, 0].imshow(grid, origin="lower", aspect="auto", extent=[xs[0], xs[-1], ys[0], ys[-1]], cmap="viridis")
        fig.colorbar(im0, ax=axes[0, 0], label="Min Sp1 Energy ($E_1$)")
    axes[0, 0].set_xlabel("$\\log_{10}(R_{\\mathrm{Sp2}} / R_{\\mathrm{Sp1}})$")
    axes[0, 0].set_ylabel("Sp1 Shock Fraction")
    axes[0, 0].set_title("System 2: Cross-Feeding Viability Surface")

    s2_par = df_aux[(df_aux["subkind"].isin(["sys2_pareto_sym", "sys2_pareto_asym"])) & (df_aux["converged"])]
    for key, lbl, col in (("sys2_pareto_sym", "Symmetric", "#1b7837"), ("sys2_pareto_asym", "Asym. Stiff Sp2", "#d95f02")):
        g = s2_par[s2_par["subkind"] == key].sort_values("control_effort")
        if not g.empty:
            axes[0, 1].plot(g["control_effort"], 1.0 - g["key_state_min"], marker="o", ms=4, lw=2.0, color=col, label=lbl)
    axes[0, 1].set_xscale("log")
    axes[0, 1].set_xlabel("Control Effort")
    axes[0, 1].set_ylabel("Sp1 Energy Undershoot ($1 - E_{1,\\min}$)")
    axes[0, 1].set_title("System 2: Symmetric vs Asymmetric Pareto")
    axes[0, 1].grid(alpha=0.25)
    axes[0, 1].legend(fontsize=8, frameon=True)

    s3_map = df_aux[(df_aux["subkind"] == "sys3_roxp_cap") & (df_aux["converged"])]
    if not s3_map.empty:
        xs = np.log10(np.sort(s3_map["R_param"].unique()))
        ys = np.sort(s3_map["cap_param"].unique())
        grid = s3_map.pivot(index="cap_param", columns="R_param", values="key_state_min").to_numpy()
        im2 = axes[1, 0].imshow(grid, origin="lower", aspect="auto", extent=[xs[0], xs[-1], ys[0], ys[-1]], cmap="viridis")
        fig.colorbar(im2, ax=axes[1, 0], label="Min Cytosolic ATP")
    axes[1, 0].set_xlabel("$\\log_{10}(R_{\\mathrm{OxPhos}})$")
    axes[1, 0].set_ylabel("OxPhos $u_{\\max}$ Cap")
    axes[1, 0].set_title("System 3: Mito Coupling Viability Surface")

    s3_par = df_aux[(df_aux["subkind"].isin(["sys3_pareto_healthy", "sys3_pareto_warburg"])) & (df_aux["converged"])]
    for key, lbl, col in (("sys3_pareto_healthy", "Healthy OxPhos", "#762a83"), ("sys3_pareto_warburg", "Warburg Cap (0.55)", "#d7191c")):
        g = s3_par[s3_par["subkind"] == key].sort_values("control_effort")
        if not g.empty:
            axes[1, 1].plot(g["control_effort"], 1.0 - g["key_state_min"], marker="o", ms=4, lw=2.0, color=col, label=lbl)
    axes[1, 1].set_xscale("log")
    axes[1, 1].set_xlabel("Control Effort")
    axes[1, 1].set_ylabel("ATP Undershoot ($1 - \\mathrm{ATP}_{\\min}$)")
    axes[1, 1].set_title("System 3: Healthy vs Warburg-Capped Pareto")
    axes[1, 1].grid(alpha=0.25)
    axes[1, 1].legend(fontsize=8, frameon=True)

    fig.suptitle("Phase 2 Auxiliary Systems: Cross-Feeding & Mito Energy Coupling", fontsize=12.5)
    fig.tight_layout(rect=(0, 0, 1, 0.95))
    save_figure(fig, out_path, dpi=160)
