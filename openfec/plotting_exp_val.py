"""Publication-grade 3-panel experimental validation figure for OpenFEC-Bench."""

from __future__ import annotations

from pathlib import Path
from typing import Any

import matplotlib

matplotlib.use("Agg")
import matplotlib.gridspec as gridspec
import matplotlib.pyplot as plt
import numpy as np


def _apply_style() -> None:
    plt.rcParams.update(
        {
            "font.family": "DejaVu Sans",
            "font.size": 8.8,
            "axes.titlesize": 10.2,
            "axes.titleweight": "bold",
            "axes.labelsize": 9.2,
            "axes.edgecolor": "#334155",
            "axes.linewidth": 0.9,
            "xtick.color": "#1e293b",
            "ytick.color": "#1e293b",
            "legend.frameon": True,
            "legend.facecolor": "white",
            "legend.edgecolor": "#cbd5e1",
            "legend.framealpha": 0.92,
            "savefig.facecolor": "white",
        }
    )


def _clean_spines(ax: plt.Axes, keep_right: bool = False) -> None:
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(keep_right)
    ax.grid(color="#cbd5e1", linestyle=":", linewidth=0.65, alpha=0.75)
    ax.set_axisbelow(True)


def _plot_panel_a_yao(ax: plt.Axes, yao: dict[str, Any], p2: dict[str, Any]) -> None:
    d_vals = np.asarray(yao["dilution_rates"], dtype=float)
    q_glc = np.asarray(yao["exp_qglc"], dtype=float)
    q_ac_exp = np.asarray(yao["exp_qac"], dtype=float)
    q_ac_core = np.asarray(yao["core_pfba_qac"], dtype=float)
    eff = np.asarray(yao["fec_control_effort"], dtype=float)
    o2_ceil = float(yao["o2_cap_used"])

    ax.axvspan(0.45, 0.75, color="#fee2e2", alpha=0.45, zorder=0, label="Overflow regime")
    ax.axvline(0.45, color="#b91c1c", linestyle=":", linewidth=0.9, alpha=0.75)
    ax.text(
        0.31,
        10.75,
        "Respiratory",
        fontsize=7.3,
        color="#334155",
        ha="center",
        fontstyle="italic",
    )
    ax.text(
        0.60,
        10.75,
        "Overflow",
        fontsize=7.3,
        color="#991b1b",
        ha="center",
        fontstyle="italic",
    )

    l1 = ax.plot(
        d_vals,
        q_glc,
        "o-",
        color="#1d4ed8",
        lw=2.0,
        ms=6.5,
        label=r"Exp $q_{\mathrm{Glc}}$ (Yao 2011)",
        zorder=4,
    )
    l2 = ax.plot(
        d_vals,
        q_ac_exp,
        "s-",
        color="#dc2626",
        lw=2.0,
        ms=6.2,
        label=r"Exp $q_{\mathrm{Ac}}$ (Yao 2011)",
        zorder=4,
    )
    l3 = ax.plot(
        d_vals,
        q_ac_core,
        "s--",
        color="#f97316",
        mfc="white",
        mew=1.6,
        lw=1.7,
        ms=6.0,
        label=rf"pFBA $q_{{\mathrm{{Ac}}}}$ ($\mathrm{{O_2}}\leq{o2_ceil:.1f}$)",
        zorder=3,
    )

    ax.set_xlabel(r"Chemostat Dilution Rate $D$ ($\mathrm{h}^{-1}$)")
    ax.set_ylabel(r"Specific Flux ($\mathrm{mmol\ gDW^{-1}\ h^{-1}}$)")
    ax.set_xlim(0.15, 0.75)
    ax.set_ylim(-1.35, 11.4)
    ax.set_xticks(d_vals)
    _clean_spines(ax, keep_right=True)

    ax2 = ax.twinx()
    ax2.spines["top"].set_visible(False)
    ax2.spines["right"].set_color("#6d28d9")
    ax2.tick_params(axis="y", colors="#6d28d9")
    l4 = ax2.plot(
        d_vals,
        eff,
        "D:",
        color="#6d28d9",
        lw=1.8,
        ms=5.8,
        label="FEC-MPC Effort (ATPM+70%)",
        zorder=5,
    )
    ax2.set_ylabel("FEC-MPC Control Effort (a.u.)", color="#6d28d9")
    e_min, e_max = float(np.min(eff)), float(np.max(eff))
    pad = max(0.08 * (e_max - e_min), 0.05)
    ax2.set_ylim(max(0.0, e_min - pad * 3.8), e_max + pad * 4.8)

    lines = l1 + l2 + l3 + l4
    labels = [ln.get_label() for ln in lines]
    ax.legend(
        lines,
        labels,
        loc="upper center",
        bbox_to_anchor=(0.50, 0.94),
        fontsize=6.8,
        ncol=2,
        columnspacing=0.9,
        handletextpad=0.45,
    )

    ratio = float(p2.get("effort_ratio_o2_4_vs_22", np.nan))
    if np.isfinite(ratio):
        ax.text(
            0.50,
            0.025,
            rf"Phase 2 $\mathrm{{O_2}}$ atlas ($22\to4$): {ratio:.1f}$\times$ effort surge under $\mathrm{{O_2}}$ limit",
            transform=ax.transAxes,
            fontsize=6.8,
            ha="center",
            va="bottom",
            color="#4c1d95",
            bbox={"boxstyle": "round,pad=0.25", "facecolor": "#f5f3ff", "edgecolor": "#c4b5fd", "lw": 0.7},
        )
    ax.set_title("A. Yao 2011: Overflow Onset vs. Control Effort", loc="left", pad=8)


def _plot_panel_b_millard(
    fig: plt.Figure,
    slot: gridspec.SubplotSpec,
    millard: dict[str, Any],
) -> None:
    sub_gs = gridspec.GridSpecFromSubplotSpec(2, 1, subplot_spec=slot, hspace=0.18, height_ratios=[1.05, 1.0])
    ax_top = fig.add_subplot(sub_gs[0])
    ax_bot = fig.add_subplot(sub_gs[1], sharex=ax_top)

    palette = {
        "ace_1mM": ("#dc2626", "o", "1 mM Ace"),
        "ace_10mM": ("#d97706", "^", "10 mM Ace"),
        "ace_30mM": ("#0f766e", "s", "30 mM Ace"),
    }

    ax_top.axhline(0.0, color="#475569", linestyle="--", lw=0.9, zorder=1)
    for key in ("ace_1mM", "ace_10mM", "ace_30mM"):
        cond = millard["conditions"][key]
        t = np.asarray(cond["time_h"], dtype=float)
        ace = np.asarray(cond["ace_mM"], dtype=float)
        dace = ace - ace[0]
        col, mk, short = palette[key]
        yld = float(cond["dAce_dGlc"])
        lbl = f"{short} ({yld:+.2f} mol/mol)"
        ax_top.plot(t, dace, f"{mk}-", color=col, lw=1.8, ms=4.8, label=lbl, zorder=3)

    ax_top.set_ylabel(r"$\Delta$Acetate (mM)")
    ax_top.set_ylim(-3.55, 3.85)
    _clean_spines(ax_top)
    ax_top.tick_params(axis="x", labelbottom=False)
    ax_top.legend(loc="upper left", fontsize=7.0, ncol=1)
    ax_top.text(5.76, 2.35, "Secretion\n(overflow)", fontsize=6.7, color="#991b1b", ha="right", va="center")
    ax_top.text(0.15, -2.55, "Net co-uptake\n(acetate consumption)", fontsize=6.7, color="#115e59", ha="left", va="center")
    ax_top.set_title("B. Millard 2021: Overflow-to-Co-Consumption Switch", loc="left", pad=8)

    ax_x = ax_bot.twinx()
    ax_x.spines["top"].set_visible(False)
    ax_x.spines["right"].set_color("#334155")
    for key in ("ace_1mM", "ace_10mM", "ace_30mM"):
        cond = millard["conditions"][key]
        t = np.asarray(cond["time_h"], dtype=float)
        glc = np.asarray(cond["glc_mM"], dtype=float)
        bm = np.asarray(cond["biomass_gDW_L"], dtype=float)
        mu = float(cond["mu_h1"])
        col, mk, short = palette[key]
        ax_bot.plot(t, glc, f"{mk}-", color=col, lw=1.7, ms=4.2, label=rf"{short}: $\mu={mu:.2f}\ \mathrm{{h}}^{{-1}}$")
        ax_x.plot(t, bm, "--", color=col, lw=1.3, alpha=0.82)

    ax_bot.set_xlabel("Batch Time (h)")
    ax_bot.set_ylabel("Glucose (mM)")
    ax_x.set_ylabel(r"Biomass $X$ ($\mathrm{gDW\ L^{-1}}$)")
    ax_bot.set_xlim(-0.15, 5.95)
    ax_bot.set_ylim(-0.6, 15.2)
    ax_x.set_ylim(0.0, 1.32)
    _clean_spines(ax_bot, keep_right=True)
    ax_bot.legend(loc="lower left", fontsize=6.9)
    ax_bot.text(
        0.98,
        0.95,
        "Solid: Glc | Dashed: X",
        transform=ax_bot.transAxes,
        fontsize=6.8,
        ha="right",
        va="top",
        color="#334155",
        bbox={"boxstyle": "round,pad=0.2", "facecolor": "#f8fafc", "edgecolor": "#cbd5e1", "lw": 0.65},
    )


def _plot_panel_c_ishii(ax: plt.Axes, ishii: dict[str, Any]) -> None:
    rows = ishii["matched_fluxes"]
    exp_v = np.asarray([r["exp_pct"] for r in rows], dtype=float)
    core_v = np.asarray([r["core_pct"] for r in rows], dtype=float)
    ich_v = np.asarray([r["ich360_pct"] for r in rows], dtype=float)
    names = [str(r["observable"]) for r in rows]

    lim_min, lim_max = -15.0, 295.0
    xs = np.linspace(0.0, lim_max, 200)
    ax.fill_between(xs, xs * 0.80, xs * 1.20, color="#e2e8f0", alpha=0.55, zorder=0, label=r"$\pm 20\%$ parity band")
    ax.plot([lim_min, lim_max], [lim_min, lim_max], color="#334155", linestyle="--", lw=1.1, zorder=1, label="1:1 identity")

    cm = ishii["e_coli_core"]
    im = ishii["iCH360"]
    ax.scatter(
        exp_v,
        core_v,
        s=34,
        color="#2563eb",
        alpha=0.82,
        edgecolors="white",
        linewidths=0.45,
        zorder=3,
        label=rf"e_coli_core ($r={cm['pearson_r']:.3f}$, $\rho={cm['spearman_rho']:.3f}$)",
    )
    ax.scatter(
        exp_v,
        ich_v,
        s=32,
        marker="^",
        color="#059669",
        alpha=0.85,
        edgecolors="white",
        linewidths=0.45,
        zorder=4,
        label=rf"iCH360 ($r={im['pearson_r']:.3f}$, $\rho={im['spearman_rho']:.3f}$)",
    )

    label_offsets = {
        "EX_co2(e)": (-44, -13),
        "GAPD": (-36, 7),
        "PGM": (6, -11),
        "PDH": (6, -12),
        "GLCptspp": (-54, 14),
        "EX_pyr(e)": (7, 5),
        "ICL": (6, 13),
        "EX_akg(e)": (7, -11),
    }
    for nm, ev, iv in zip(names, exp_v, ich_v):
        if nm in label_offsets:
            dx, dy = label_offsets[nm]
            disp = nm.replace("(e)", "")
            ax.annotate(
                disp,
                (ev, iv),
                xytext=(dx, dy),
                textcoords="offset points",
                fontsize=6.9,
                color="#1e293b",
                arrowprops={"arrowstyle": "-", "color": "#64748b", "lw": 0.55},
            )

    ax.set_xlim(lim_min, lim_max)
    ax.set_ylim(lim_min, lim_max)
    ax.set_xlabel(r"Measured Flux, Ishii 2007 (% of $q_{\mathrm{Glc}}$)")
    ax.set_ylabel(r"pFBA Predicted Flux (% of $q_{\mathrm{Glc}}$)")
    _clean_spines(ax)
    ax.legend(loc="upper left", fontsize=7.0)
    ax.text(
        0.98,
        0.04,
        f"n = {ishii['n_matched']} central carbon rxns\n(PGM, RPI canonically oriented)",
        transform=ax.transAxes,
        fontsize=6.9,
        ha="right",
        va="bottom",
        color="#334155",
        bbox={"boxstyle": "round,pad=0.25", "facecolor": "#f8fafc", "edgecolor": "#cbd5e1", "lw": 0.7},
    )
    ax.set_title("C. Ishii 2007: Central Carbon Flux Parity", loc="left", pad=8)


def plot_exp_validation_anchoring(summary: dict[str, Any], out_path: str | Path) -> Path:
    """Render the 3-panel publication-grade experimental validation figure at 300 DPI."""
    _apply_style()
    fig = plt.figure(figsize=(16.2, 5.5))
    gs = gridspec.GridSpec(1, 3, width_ratios=[1.05, 1.02, 1.02], wspace=0.33)

    ax_a = fig.add_subplot(gs[0])
    _plot_panel_a_yao(ax_a, summary["yao2011"], summary["phase2_o2_atlas_anchor"])
    _plot_panel_b_millard(fig, gs[1], summary["millard2021"])
    ax_c = fig.add_subplot(gs[2])
    _plot_panel_c_ishii(ax_c, summary["ishii2007"])

    fig.suptitle(
        "OpenFEC-Bench Experimental Validation Anchoring Against E. coli BW25113 Wet-Lab Datasets",
        fontsize=12.4,
        fontweight="bold",
        y=0.985,
        color="#0f172a",
    )
    fig.subplots_adjust(left=0.052, right=0.985, top=0.865, bottom=0.125)

    dest = Path(out_path)
    dest.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(dest, dpi=300)
    plt.close(fig)
    return dest
