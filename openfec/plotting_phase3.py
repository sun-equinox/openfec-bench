"""Publication-grade plotting for Phase 3 cross-species, scalability, and COBRA-k 3-way benchmarks."""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd
from ._mpl_style import ensure_agg_backend, save_figure


def plot_phase3_cross_species(df_cs: pd.DataFrame, out_path: str | Path) -> None:
    ensure_agg_backend()
    import matplotlib.pyplot as plt

    fig, axes = plt.subplots(1, 2, figsize=(13.0, 5.0))
    ok = df_cs[df_cs["converged"] == True].copy()

    ax = axes[0]
    if not ok.empty:
        grp = ok.groupby("model_id").agg(
            nv=("nv", "first"),
            eff_med=("control_effort", "median"),
            und_med=("key_undershoot", "median"),
        ).reset_index()
        sc = ax.scatter(grp["eff_med"], grp["und_med"], s=40 + 0.6 * grp["nv"], c=np.log10(np.maximum(grp["nv"], 1)), cmap="viridis", alpha=0.85, edgecolors="#222222", lw=0.7)
        for _, r in grp.iterrows():
            ax.annotate(str(r["model_id"]), (r["eff_med"], r["und_med"]), xytext=(5, 4), textcoords="offset points", fontsize=7.5)
        fig.colorbar(sc, ax=ax, label="log10(Active Reactions nv)")
    ax.margins(x=0.22, y=0.14)
    ax.set_xscale("log")
    ax.set_xlabel("Median Control Effort")
    ax.set_ylabel("Median Key-State Undershoot")
    ax.set_title("A. Cross-Species Robustness vs Effort")
    ax.grid(alpha=0.25)

    ax = axes[1]
    if not ok.empty:
        order = ok.groupby("model_id")["control_effort"].median().sort_values().index.tolist()
        data = [ok.loc[ok["model_id"] == mid, "control_effort"].to_numpy() for mid in order]
        ax.boxplot(data, vert=False, tick_labels=order, showfliers=False, patch_artist=True,
                   boxprops={"facecolor": "#2b83ba", "alpha": 0.45})
    ax.set_xscale("log")
    ax.set_xlabel("Control Effort Distribution")
    ax.set_title("B. Cross-Species Control Effort Spread")
    ax.grid(axis="x", alpha=0.25)

    fig.suptitle("Phase 3 Cross-Species OpenFEC-Bench Atlas", fontsize=12.2)
    fig.tight_layout(rect=(0, 0, 1, 0.94))
    save_figure(fig, out_path, dpi=160)


def plot_phase3_scalability(df_sc: pd.DataFrame, out_path: str | Path) -> None:
    ensure_agg_backend()
    import matplotlib.pyplot as plt

    fig, axes = plt.subplots(1, 2, figsize=(12.2, 4.8))
    ok = df_sc[df_sc["nv"] > 0].sort_values("nv").copy()

    ax = axes[0]
    if not ok.empty:
        if "method" in ok.columns:
            styles = {"van_loan": ("#d7191c", "s--", "Dense Van Loan"), "implicit_euler": ("#1b7837", "o-", "Sparse Implicit-Euler")}
            for meth, g in ok.groupby("method"):
                g = g.sort_values("nv")
                nv = g["nv"].to_numpy(dtype=float)
                st = g["avg_step_ms"].to_numpy(dtype=float)
                col, fmt, lbl = styles.get(str(meth), ("#333333", "o-", str(meth)))
                if len(nv) >= 2 and np.all(st > 0):
                    slope, _ = np.polyfit(np.log10(nv), np.log10(st), 1)
                    lbl = f"{lbl} (O(nv^{slope:.2f}))"
                ax.loglog(nv, st, fmt, color=col, lw=2.0, ms=6.2, label=lbl)
        else:
            nv = ok["nv"].to_numpy(dtype=float)
            st = ok["avg_step_ms"].to_numpy(dtype=float)
            ax.loglog(nv, st, "o-", color="#b2182b", lw=2.0, ms=6.5, label="Measured avg MPC step")
    ax.set_xlabel("Active Internal Reactions (nv)")
    ax.set_ylabel("Avg MPC Step Time (ms)")
    ax.set_title("A. Step Latency Scaling (Xiao 2023 Sec IV)")
    ax.grid(True, which="both", alpha=0.22)
    ax.legend(fontsize=8.0, frameon=True)

    ax = axes[1]
    if not ok.empty:
        sub_ram = ok[ok["method"] == "implicit_euler"] if "method" in ok.columns and (ok["method"] == "implicit_euler").any() else ok
        sub_ram = sub_ram.sort_values("nv")
        ax.plot(sub_ram["nv"], sub_ram["peak_ram_mb"], "s-", color="#2166ac", lw=2.0, ms=6.5, label="Sparse Implicit-Euler RAM")
        if "method" in ok.columns and (ok["method"] == "van_loan").any():
            sv = ok[ok["method"] == "van_loan"].sort_values("nv")
            ax.plot(sv["nv"], sv["peak_ram_mb"], "o--", color="#d7191c", lw=1.8, ms=5.5, label="Dense Van Loan RAM")
        for _, r in sub_ram.iterrows():
            ax.annotate(str(r["label"]), (r["nv"], r["peak_ram_mb"]), xytext=(4, 5), textcoords="offset points", fontsize=7.2)
    ax.set_xlabel("Active Internal Reactions (nv)")
    ax.set_ylabel("Peak Traced Memory (MB)")
    ax.set_title("B. Sparse Hessian Memory Footprint")
    ax.grid(alpha=0.25)
    ax.legend(fontsize=8.2, frameon=True)

    fig.suptitle("Phase 3 Scalability Benchmark: Sparse OSQP FEC-MPC (40 -> 900+ Reactions)", fontsize=12.0)
    fig.tight_layout(rect=(0, 0, 1, 0.94))
    save_figure(fig, out_path, dpi=160)


def plot_phase3_cobrak_threeway(df_ck: pd.DataFrame, out_path: str | Path) -> None:
    ensure_agg_backend()
    import matplotlib.pyplot as plt

    fig, axes = plt.subplots(1, 3, figsize=(15.0, 4.7))
    o2s = sorted(df_ck["o2_cap"].unique())
    shs = sorted(df_ck["atpm_shock_frac"].unique())

    panels = [
        (axes[0], "pfba_ackr", "A. Gen 1: COBRApy pFBA |ACKr|", "Blues"),
        (axes[1], "cobrak_biomass", "B. Gen 2: COBRA-k Biomass", "Greens"),
        (axes[2], "fec_atp_min", "C. Gen 3: FEC-MPC Min ATP", "viridis"),
    ]
    for ax, col, title, cmap in panels:
        piv = df_ck.pivot_table(index="o2_cap", columns="atpm_shock_frac", values=col, aggfunc="mean")
        arr = piv.to_numpy(dtype=float)
        if arr.size and len(o2s) >= 2 and len(shs) >= 2:
            im = ax.imshow(arr, origin="lower", aspect="auto", cmap=cmap, extent=[shs[0], shs[-1], o2s[0], o2s[-1]])
            fig.colorbar(im, ax=ax, shrink=0.88)
        elif arr.size:
            im = ax.imshow(arr, origin="lower", aspect="auto", cmap=cmap)
            fig.colorbar(im, ax=ax, shrink=0.88)
        ax.set_xlabel("ATPM Shock Fraction")
        ax.set_ylabel("O2 Uptake Cap (mmol/gDW/h)")
        ax.set_title(title)

    backend = str(df_ck["cobrak_backend"].iloc[0]) if not df_ck.empty and "cobrak_backend" in df_ck.columns else "unknown"
    fig.suptitle(f"Phase 3 Three-Generation Benchmark (Gen 2 backend: {backend})", fontsize=12.0)
    fig.tight_layout(rect=(0, 0, 1, 0.93))
    save_figure(fig, out_path, dpi=160)


def plot_phase3_cross_species_dual(df_dual: pd.DataFrame, out_path: str | Path) -> None:
    """Plot dual-track comparison: Topology (HA=1) vs GotEnzymes2 + Park/Bennett across BiGG species."""
    ensure_agg_backend()
    import matplotlib.pyplot as plt

    fig, axes = plt.subplots(1, 3, figsize=(16.0, 5.2))
    ok = df_dual[df_dual["converged"] == True].copy()

    if ok.empty or "kinetics_mode" not in ok.columns:
        for ax in axes:
            ax.text(0.5, 0.5, "No converged dual-track data", ha="center", va="center")
        save_figure(fig, out_path, dpi=160)
        return

    grp = (
        ok.groupby(["model_id", "kinetics_mode"])
        .agg(
            eff_med=("control_effort", "median"),
            und_med=("key_undershoot", "median"),
            mean_eps=("mean_eps", "first"),
            conc_organism=("conc_organism", "first"),
            nv=("nv", "first"),
        )
        .reset_index()
    )
    piv_eff = grp.pivot(index="model_id", columns="kinetics_mode", values="eff_med")
    piv_und = grp.pivot(index="model_id", columns="kinetics_mode", values="und_med")
    order = (
        piv_eff["topology"].sort_values().index.tolist()
        if "topology" in piv_eff.columns
        else piv_eff.index.tolist()
    )
    y = np.arange(len(order))
    h = 0.36

    # Panel A: Median Control Effort
    ax = axes[0]
    if "topology" in piv_eff.columns:
        ax.barh(y - h / 2, [piv_eff.loc[m, "topology"] for m in order], height=h, color="#2b83ba", alpha=0.85, label="Topology (HA=1)")
    if "gotenzymes2" in piv_eff.columns:
        ax.barh(y + h / 2, [piv_eff.loc[m, "gotenzymes2"] for m in order], height=h, color="#d7191c", alpha=0.85, label="GotEnzymes2 + Park/Bennett")
    ax.set_yticks(y)
    ax.set_yticklabels(order, fontsize=8.0)
    ax.set_xscale("log")
    ax.set_xlabel("Median Control Effort")
    ax.set_title("A. Control Effort: Topology vs GotEnzymes2")
    ax.grid(axis="x", alpha=0.25)
    ax.legend(fontsize=8.0, frameon=True)

    # Panel B: Median Key-State Undershoot
    ax = axes[1]
    if "topology" in piv_und.columns:
        ax.barh(y - h / 2, [piv_und.loc[m, "topology"] for m in order], height=h, color="#2b83ba", alpha=0.85, label="Topology (HA=1)")
    if "gotenzymes2" in piv_und.columns:
        ax.barh(y + h / 2, [piv_und.loc[m, "gotenzymes2"] for m in order], height=h, color="#d7191c", alpha=0.85, label="GotEnzymes2 + Park/Bennett")
    ax.set_yticks(y)
    ax.set_yticklabels(order, fontsize=8.0)
    ax.set_xlabel("Median Key-State Undershoot (1 - x_min)")
    ax.set_title("B. Dynamic Fragility Shift")
    ax.grid(axis="x", alpha=0.25)
    ax.legend(fontsize=8.0, frameon=True)

    # Panel C: Effort Ratio vs Mean Substrate Elasticity
    ax = axes[2]
    ge = grp[grp["kinetics_mode"] == "gotenzymes2"].set_index("model_id")
    org_colors = {"ecoli": "#1b9e77", "yeast": "#7570b3", "mammalian": "#e7298a"}
    if "topology" in piv_eff.columns and "gotenzymes2" in piv_eff.columns:
        plotted_orgs: set[str] = set()
        for mid in order:
            if mid not in ge.index:
                continue
            t_val = piv_eff.loc[mid, "topology"]
            g_val = piv_eff.loc[mid, "gotenzymes2"]
            if pd.isna(t_val) or pd.isna(g_val) or t_val <= 0:
                continue
            ratio = float(g_val / t_val)
            eps = float(ge.loc[mid, "mean_eps"])
            org = str(ge.loc[mid, "conc_organism"])
            col = org_colors.get(org, "#333333")
            lbl = org if org not in plotted_orgs else None
            plotted_orgs.add(org)
            ax.scatter(eps, ratio, s=55, color=col, edgecolors="#222222", lw=0.7, label=lbl, zorder=3)
            ax.annotate(mid, (eps, ratio), xytext=(4, 3), textcoords="offset points", fontsize=7.2)
    ax.axhline(1.0, color="#666666", ls="--", lw=1.0)
    ax.margins(x=0.22, y=0.12)
    ax.set_xlabel("Mean Applied MM Elasticity (eps)")
    ax.set_ylabel("Effort Ratio (GotEnzymes2 / Topology)")
    ax.set_title("C. Kinetic Saturation Effect by Organism")
    ax.grid(alpha=0.25)
    if ax.get_legend_handles_labels()[0]:
        ax.legend(title="Conc. Organism", fontsize=7.8, title_fontsize=8.0, frameon=True)

    fig.suptitle("Phase 3 Cross-Species Dual-Track: Topology vs GotEnzymes2 + Park/Bennett", fontsize=12.2)
    fig.tight_layout(rect=(0, 0, 1, 0.94))
    save_figure(fig, out_path, dpi=160)
