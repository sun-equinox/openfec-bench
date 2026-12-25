"""Publication-grade plotting for Phase 3 cross-species, scalability, and COBRA-k 3-way benchmarks."""

from __future__ import annotations

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd


def plot_phase3_cross_species(df_cs: pd.DataFrame, out_path: str | Path) -> None:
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
    fig.savefig(out_path, dpi=160)
    plt.close(fig)


def plot_phase3_scalability(df_sc: pd.DataFrame, out_path: str | Path) -> None:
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
    fig.savefig(out_path, dpi=160)
    plt.close(fig)


def plot_phase3_cobrak_threeway(df_ck: pd.DataFrame, out_path: str | Path) -> None:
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
    fig.savefig(out_path, dpi=160)
    plt.close(fig)
