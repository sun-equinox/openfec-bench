"""Publication-grade plotting for Track 2 AI kinetics vs Phase 2 MC vs Ideal."""

from __future__ import annotations

from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from ._mpl_style import ensure_agg_backend, save_figure


def plot_track2_threeway(
    df_metrics: pd.DataFrame,
    df_mc: pd.DataFrame,
    df_kinetics: pd.DataFrame,
    traj_bundle: dict[str, dict[str, Any]],
    out_path: str | Path,
    *,
    is_synthetic: bool = False,
) -> None:
    """Render 3-panel Track 2 closed-loop comparison figure."""
    ensure_agg_backend()
    import matplotlib.pyplot as plt

    fig, axes = plt.subplots(1, 3, figsize=(15.5, 4.9))

    # --- Panel A: Three-way Pareto ---
    ax = axes[0]
    mc_ok = df_mc[df_mc["converged"] == True]
    mc_ens = mc_ok[mc_ok["is_baseline"] == False]
    mc_base = mc_ok[mc_ok["is_baseline"] == True].sort_values("control_effort")
    if not mc_ens.empty:
        grp = mc_ens.groupby("R_scale")
        st = pd.DataFrame(
            {
                "x": grp["control_effort"].median(),
                "y50": grp["atp_undershoot"].median(),
                "y25": grp["atp_undershoot"].quantile(0.25),
                "y75": grp["atp_undershoot"].quantile(0.75),
                "y05": grp["atp_undershoot"].quantile(0.05),
                "y95": grp["atp_undershoot"].quantile(0.95),
            }
        ).sort_values("x")
        ax.fill_between(st["x"], st["y05"], st["y95"], color="#2b83ba", alpha=0.16, label="MC 5-95% band")
        ax.fill_between(st["x"], st["y25"], st["y75"], color="#2b83ba", alpha=0.33, label="MC 25-75% IQR")
        ax.plot(st["x"], st["y50"], color="#0b4f8a", lw=1.8, alpha=0.85, label="MC Median")
    if not mc_base.empty:
        ax.plot(mc_base["control_effort"], mc_base["atp_undershoot"], color="#d7191c", ls="--", marker="s", ms=4, lw=1.9, label="Ideal (HA=1)")

    ok = df_metrics[df_metrics["converged"] == True]
    unc = ok[ok["regime"] == "catpred_uncert"]
    if not unc.empty:
        grp = unc.groupby("R_scale")
        su = pd.DataFrame(
            {
                "x": grp["control_effort"].median(),
                "y10": grp["atp_undershoot"].quantile(0.10),
                "y90": grp["atp_undershoot"].quantile(0.90),
            }
        ).sort_values("x")
        ax.fill_between(su["x"], su["y10"], su["y90"], color="#fdae61", alpha=0.35, label="CatPred 10-90% unc.")

    style_map = [
        ("catpred_km_only", "CatPred Km only", "#e66101", "o", "-"),
        ("catpred_km_kcat", "CatPred Km+kcat", "#b2182b", "^", "-"),
        ("catpred_km_kcat_allo", "CatPred+Allostery", "#5e3c99", "D", "-."),
    ]
    for reg, lbl, col, mk, ls in style_map:
        g = ok[ok["regime"] == reg].sort_values("control_effort")
        if not g.empty:
            ax.plot(g["control_effort"], g["atp_undershoot"], color=col, marker=mk, ms=4.5, ls=ls, lw=2.0, label=lbl)

    ax.set_xscale("log")
    ax.set_xticks([0.2, 0.3, 0.5, 1.0, 2.0])
    ax.set_xticklabels(["0.2", "0.3", "0.5", "1.0", "2.0"])
    ax.xaxis.set_minor_formatter(plt.NullFormatter())
    ax.set_xlabel("Control Effort")
    ax.set_ylabel("ATP Undershoot (1 - ATP_min)")
    ax.set_title("A. Three-Way Pareto (O2<=12, ATPM+80%)")
    ax.grid(alpha=0.25)
    ax.legend(fontsize=7.2, frameon=True, loc="best")

    # --- Panel B: Key enzyme elasticities with uncertainty ---
    ax = axes[1]
    sub_df = df_kinetics.copy()
    if "reaction_id" in sub_df.columns and "eps_mm" in sub_df.columns:
        focus = ["PFK", "PYK", "GAPD", "PGK", "PGI", "ENO", "FBA", "PDH", "CS", "ACKr", "PTAr", "G6PDH2r"]
        sub_df = sub_df[sub_df["reaction_id"].isin(focus)].copy()
        if not sub_df.empty:
            sub_df["label"] = sub_df["reaction_id"] + " (" + sub_df["substrate_id"].astype(str) + ")"
            sub_df = sub_df.sort_values("eps_mm").tail(14)
            y = np.arange(len(sub_df))
            x = sub_df["eps_mm"].to_numpy(dtype=float)
            xerr_lo = np.maximum(0.0, x - sub_df["eps_lo"].to_numpy(dtype=float))
            xerr_hi = np.maximum(0.0, sub_df["eps_hi"].to_numpy(dtype=float) - x)
            ax.errorbar(x, y, xerr=[xerr_lo, xerr_hi], fmt="o", color="#b2182b", ecolor="#fdae61", elinewidth=2.4, capsize=3, ms=5)
            ax.set_yticks(y)
            ax.set_yticklabels(sub_df["label"].tolist(), fontsize=7.5)
            ax.set_xlim(0.0, 1.05)
    ax.set_xlabel("MM Elasticity 1 / (1 + x / Km)")
    ax.set_title("B. Key Enzyme Saturation & AI Unc.")
    ax.grid(axis="x", alpha=0.25)

    # --- Panel C: Representative trajectories at R ~ 11.6 ---
    ax = axes[2]
    t_colors = {"Ideal (HA=1)": ("#d7191c", "--"), "CatPred Km+kcat": ("#b2182b", "-"), "CatPred+Allostery": ("#5e3c99", "-.")}
    for lbl, tr in traj_bundle.items():
        col, ls = t_colors.get(lbl, ("#333333", "-"))
        ax.plot(tr["t"], tr["atp"], color=col, ls=ls, lw=2.0, label=f"{lbl} ATP")
    ax.axhline(0.6, color="#666666", ls=":", lw=1.2, label="ATP_min floor (0.6)")
    ax.axvline(0.0, color="#999999", ls=":", lw=1.0)
    ax.set_xlim(-0.2, 1.0)
    ax.set_xlabel("Time (a.u.)")
    ax.set_ylabel("ATP (atp_c, norm.)")
    ax.set_title("C. Closed-Loop ATP Trajectory (R~11.6)")
    ax.grid(alpha=0.25)
    ax.legend(fontsize=7.3, frameon=True, loc="best")

    tag = " [SYNTHETIC DRY-RUN]" if is_synthetic else ""
    fig.suptitle(f"Track 2 Closed-Loop Benchmark: Ideal vs Phase 2 MC vs CatPred AI Kinetics{tag}", fontsize=12.0)
    fig.tight_layout(rect=(0, 0, 1, 0.94))
    save_figure(fig, out_path, dpi=160)


def plot_track2_fiveway(
    df_metrics: pd.DataFrame,
    df_mc: pd.DataFrame | None,
    df_elast_comp: pd.DataFrame,
    traj_bundle: dict[str, dict[str, Any]],
    out_path: str | Path,
    *,
    is_synthetic: bool = False,
) -> None:
    """Render 3-panel 5-way downstream kinetics closed-loop comparison figure.

    Compares Ideal (HA=1) vs Phase 2 MC band vs iCH360 Exp (ref/all) vs
    CatPred (mean +/- UQ) vs GotEnzymes2 on e_coli_core.
    """
    ensure_agg_backend()
    import matplotlib.pyplot as plt

    fig, axes = plt.subplots(1, 3, figsize=(16.2, 5.2))

    # --- Panel A: Five-Way Pareto ---
    ax = axes[0]
    if df_mc is not None and not df_mc.empty:
        mc_ok = df_mc[df_mc["converged"] == True]
        mc_ens = mc_ok[mc_ok["is_baseline"] == False]
        if not mc_ens.empty:
            grp = mc_ens.groupby("R_scale")
            st = pd.DataFrame(
                {
                    "x": grp["control_effort"].median(),
                    "y50": grp["atp_undershoot"].median(),
                    "y25": grp["atp_undershoot"].quantile(0.25),
                    "y75": grp["atp_undershoot"].quantile(0.75),
                    "y05": grp["atp_undershoot"].quantile(0.05),
                    "y95": grp["atp_undershoot"].quantile(0.95),
                }
            ).sort_values("x")
            ax.fill_between(st["x"], st["y05"], st["y95"], color="#2b83ba", alpha=0.14, label="Phase 2 MC 5-95%")
            ax.fill_between(st["x"], st["y25"], st["y75"], color="#2b83ba", alpha=0.28, label="Phase 2 MC IQR")
            ax.plot(st["x"], st["y50"], color="#0b4f8a", lw=1.6, alpha=0.85, label="Phase 2 MC Median")

    ok = df_metrics[df_metrics["converged"] == True]
    regime_col = "regime" if "regime" in ok.columns else "kinetics_source"
    unc = ok[ok[regime_col] == "catpred_uq"]
    if not unc.empty:
        grp = unc.groupby("R_scale")
        su = pd.DataFrame(
            {
                "x": grp["control_effort"].median(),
                "y10": grp["atp_undershoot"].quantile(0.10),
                "y90": grp["atp_undershoot"].quantile(0.90),
            }
        ).sort_values("x")
        ax.fill_between(su["x"], su["y10"], su["y90"], color="#fdae61", alpha=0.35, label="CatPred 10-90% UQ")

    style_map = [
        ("ideal_ha1", "Ideal (HA=1)", "#d7191c", "s", "--"),
        ("ich360_exp_ref", "iCH360 Exp (ref)", "#1b9e77", "P", "-"),
        ("ich360_exp_all", "iCH360 Exp (all)", "#66a61e", "v", ":"),
        ("catpred_mean", "CatPred Mean", "#b2182b", "^", "-"),
        ("gotenzymes2", "GotEnzymes2", "#7570b3", "D", "-."),
    ]
    for reg, lbl, col, mk, ls in style_map:
        g = ok[ok[regime_col] == reg].sort_values("control_effort")
        if not g.empty:
            ax.plot(g["control_effort"], g["atp_undershoot"], color=col, marker=mk, ms=4.5, ls=ls, lw=1.9, label=lbl)

    ax.set_xscale("log")
    ax.set_xticks([0.2, 0.3, 0.5, 1.0, 2.0])
    ax.set_xticklabels(["0.2", "0.3", "0.5", "1.0", "2.0"])
    ax.xaxis.set_minor_formatter(plt.NullFormatter())
    ax.set_xlabel("Control Effort")
    ax.set_ylabel("ATP Undershoot (1 - ATP_min)")
    ax.set_title("A. Five-Way Pareto (O2<=12, ATPM+80%)")
    ax.grid(alpha=0.25)
    ax.legend(fontsize=6.8, frameon=True, loc="best", ncol=1)

    # --- Panel B: Cross-Source MM Elasticity Comparison ---
    ax = axes[1]
    if df_elast_comp is not None and not df_elast_comp.empty and {"reaction_id", "substrate_id", "source", "eps_mm"}.issubset(df_elast_comp.columns):
        focus = ["PFK", "PYK", "GAPD", "PGK", "PGI", "ENO", "FBA", "PDH", "CS", "ACKr", "PTAr", "G6PDH2r", "ICDHyr", "MDH"]
        sub_df = df_elast_comp[df_elast_comp["reaction_id"].isin(focus)].copy()
        if sub_df.empty:
            sub_df = df_elast_comp.copy()
        sub_df["label"] = sub_df["reaction_id"].astype(str) + " (" + sub_df["substrate_id"].astype(str) + ")"
        order = sub_df.groupby("label")["eps_mm"].mean().sort_values().tail(14).index.tolist()
        sub_df = sub_df[sub_df["label"].isin(order)]
        y_map = {lbl: idx for idx, lbl in enumerate(order)}
        src_styles = [
            ("ich360_exp_ref", "iCH360 Exp (ref)", "#1b9e77", "P", -0.18),
            ("catpred_mean", "CatPred Mean", "#b2182b", "^", 0.0),
            ("gotenzymes2", "GotEnzymes2", "#7570b3", "D", 0.18),
        ]
        for src, lbl, col, mk, dy in src_styles:
            gs = sub_df[sub_df["source"] == src]
            if not gs.empty:
                ys = [y_map[k] + dy for k in gs["label"]]
                ax.scatter(gs["eps_mm"].to_numpy(dtype=float), ys, color=col, marker=mk, s=36, label=lbl, zorder=3)
        ax.set_yticks(list(range(len(order))))
        ax.set_yticklabels(order, fontsize=7.4)
        ax.set_xlim(-0.03, 1.05)
        ax.legend(fontsize=7.2, frameon=True, loc="lower right")
    ax.set_xlabel("MM Elasticity 1 / (1 + [S] / Km)")
    ax.set_title("B. Enzyme Saturation Across Kinetics Sources")
    ax.grid(axis="x", alpha=0.25)

    # --- Panel C: Representative ATP Trajectories ---
    ax = axes[2]
    t_colors = {
        "Ideal (HA=1)": ("#d7191c", "--"),
        "iCH360 Exp (ref)": ("#1b9e77", "-"),
        "iCH360 Exp (all)": ("#66a61e", ":"),
        "CatPred Mean": ("#b2182b", "-"),
        "GotEnzymes2": ("#7570b3", "-."),
    }
    for lbl, tr in traj_bundle.items():
        col, ls = t_colors.get(lbl, ("#333333", "-"))
        ax.plot(tr["t"], tr["atp"], color=col, ls=ls, lw=1.9, label=lbl)
    ax.axhline(0.6, color="#666666", ls=":", lw=1.2, label="ATP_min floor (0.6)")
    ax.axvline(0.0, color="#999999", ls=":", lw=1.0)
    ax.set_xlim(-0.2, 1.0)
    ax.set_xlabel("Time (a.u.)")
    ax.set_ylabel("ATP (atp_c, norm.)")
    ax.set_title("C. Closed-Loop ATP Trajectory (R~11.6)")
    ax.grid(alpha=0.25)
    ax.legend(fontsize=7.0, frameon=True, loc="best")

    tag = " [SYNTHETIC DRY-RUN]" if is_synthetic else ""
    fig.suptitle(
        f"Five-Way Downstream Kinetics Comparison: Ideal vs MC vs iCH360 Exp vs CatPred vs GotEnzymes2{tag}",
        fontsize=11.5,
    )
    fig.tight_layout(rect=(0, 0, 1, 0.94))
    save_figure(fig, out_path, dpi=200)
