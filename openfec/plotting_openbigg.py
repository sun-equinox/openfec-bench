"""Publication-grade figures for Step 2 OpenBiGG-Kinetics & anti-leakage benchmark."""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd
from ._mpl_style import ensure_agg_backend, save_figure

MODEL_COLORS = {
    "CatPred": "#b2182b",
    "UniKP": "#2166ac",
    "CataPro": "#1b7837",
    "EITLEM": "#762a83",
}


def plot_ood_benchmark(
    df_leaderboard: pd.DataFrame,
    df_eval_merged: pd.DataFrame,
    out_path: str | Path,
    *,
    is_synthetic: bool = False,
) -> None:
    """2-panel figure: OOD RMSE by sequence-identity bin + CatPred epistemic calibration."""
    ensure_agg_backend()
    import matplotlib.pyplot as plt

    fig, axes = plt.subplots(1, 2, figsize=(12.2, 4.8))

    # Panel A: RMSE across sequence-identity bins for Km (solid) and kcat (dashed)
    ax = axes[0]
    bin_order = ["seq<=20%", "seq<=40%", "seq<=60%", "seq<=80%", "seq<=99%", "seq<=100%", "in_dist_test"]
    sub = df_leaderboard[df_leaderboard["param"] == "km"].copy()
    if not sub.empty:
        present = [b for b in bin_order if b in set(sub["seq_id_bin"])]
        if not present:
            present = sorted(sub["seq_id_bin"].unique())
        x_idx = {b: i for i, b in enumerate(present)}
        for mname, g in sub.groupby("model_name"):
            g = g[g["seq_id_bin"].isin(present)].copy()
            g["xi"] = g["seq_id_bin"].map(x_idx)
            g = g.sort_values("xi")
            col = MODEL_COLORS.get(str(mname), "#555555")
            ax.plot(g["xi"], g["rmse"], marker="o", lw=2.0, color=col, label=str(mname))
        ax.set_xticks(range(len(present)))
        ax.set_xticklabels(present, rotation=20, ha="right", fontsize=8.5)
    ax.set_ylabel("log10(Km) RMSE")
    ax.set_title("A. Anti-Leakage OOD Benchmark (BRENDA/SABIO-RK)")
    ax.grid(alpha=0.25)
    ax.legend(fontsize=8.2, frameon=True)

    # Panel B: Epistemic uncertainty calibration (binned |error| vs CatPred sd_epistemic)
    ax = axes[1]
    cp = df_eval_merged[(df_eval_merged["model_name"] == "CatPred") & (df_eval_merged["sd_epistemic"].notna())].copy()
    if not cp.empty:
        cp["abs_err"] = (cp["pred_log10"] - cp["true_log10"]).abs()
        try:
            cp["qbin"] = pd.qcut(cp["sd_epistemic"], q=min(6, cp["sd_epistemic"].nunique()), duplicates="drop")
            grp = cp.groupby("qbin", observed=True).agg(sd_med=("sd_epistemic", "median"), err_med=("abs_err", "median"), err_iqr=("abs_err", lambda s: s.quantile(0.75) - s.quantile(0.25)))
            ax.errorbar(grp["sd_med"], grp["err_med"], yerr=0.5 * grp["err_iqr"], fmt="o-", color="#b2182b", ecolor="#fdae61", lw=2.0, capsize=3, label="CatPred binned |err|")
            lim = max(float(grp["sd_med"].max()), float(grp["err_med"].max())) * 1.15
            ax.plot([0, lim], [0, lim], ls="--", color="#666666", lw=1.2, label="Ideal calibration y=x")
        except Exception:
            ax.scatter(cp["sd_epistemic"], cp["abs_err"], alpha=0.35, s=16, color="#b2182b")
    ax.set_xlabel("CatPred Epistemic Uncertainty (sd_epistemic)")
    ax.set_ylabel("Median |Prediction Error| (log10)")
    ax.set_title("B. Uncertainty Calibration on Held-Out Eval")
    ax.grid(alpha=0.25)
    ax.legend(fontsize=8.2, frameon=True)

    tag = " [SYNTHETIC DRY-RUN]" if is_synthetic else ""
    fig.suptitle(f"OpenBiGG-Kinetics: Multi-Model OOD Evaluation & Calibration{tag}", fontsize=12.0)
    fig.tight_layout(rect=(0, 0, 1, 0.94))
    save_figure(fig, out_path, dpi=160)


def plot_disagreement_atlas(
    df_consensus_km: pd.DataFrame,
    out_path: str | Path,
    *,
    is_synthetic: bool = False,
) -> None:
    """2-panel figure: cross-model disagreement (or single-model epistemic unc.) by species & pathway."""
    ensure_agg_backend()
    import matplotlib.pyplot as plt

    fig, axes = plt.subplots(1, 2, figsize=(12.8, 4.9))
    has_multi = df_consensus_km["cross_model_std"].dropna().gt(0).any()
    metric_col = "cross_model_std" if has_multi else "sd_epistemic"
    metric_label = "Cross-Model Std (log10 Km)" if has_multi else "CatPred Epistemic Std (log10 Km)"
    title_a = "A. Multi-Model Disagreement Across Species" if has_multi else "A. Epistemic Uncertainty Across Species"
    title_b = "B. Top Disagreement Pathways (n >= 5 pairs)" if has_multi else "B. Top Epistemic Uncertainty Pathways (n >= 5)"
    sup_kind = "Cross-Model Disagreement Atlas" if has_multi else "Epistemic Uncertainty Atlas (CatPred)"

    # Panel A: Uncertainty/Disagreement by species
    ax = axes[0]
    species_order = sorted(df_consensus_km["species_key"].dropna().unique())
    data = [df_consensus_km.loc[df_consensus_km["species_key"] == sp, metric_col].dropna().to_numpy() for sp in species_order]
    if any(len(d) > 0 for d in data):
        parts = ax.violinplot(data, showmedians=True, showextrema=False)
        for body in parts["bodies"]:
            body.set_facecolor("#2b83ba")
            body.set_alpha(0.45)
        ax.set_xticks(range(1, len(species_order) + 1))
        ax.set_xticklabels([s.replace("_", "\n") for s in species_order], fontsize=8.5)
    ax.axhline(0.75, color="#d7191c", ls="--", lw=1.2, label="High uncertainty (0.75 log10)")
    ax.set_ylabel(metric_label)
    ax.set_title(title_a)
    ax.grid(axis="y", alpha=0.25)
    ax.legend(fontsize=8.0, frameon=True)

    # Panel B: Top 12 highest-uncertainty metabolic subsystems
    ax = axes[1]
    sub = df_consensus_km.copy()
    sub["subsystem"] = sub["subsystem"].fillna("unknown").astype(str).str.slice(0, 34)
    grp = sub.groupby("subsystem")[metric_col].agg(["count", "median"]).reset_index()
    grp = grp[grp["count"] >= 5].sort_values("median", ascending=True).tail(12)
    if not grp.empty:
        y = np.arange(len(grp))
        ax.barh(y, grp["median"], color="#e66101", alpha=0.8)
        ax.set_yticks(y)
        ax.set_yticklabels(grp["subsystem"].tolist(), fontsize=7.8)
    ax.set_xlabel(f"Median {metric_label}")
    ax.set_title(title_b)
    ax.grid(axis="x", alpha=0.25)

    tag = " [SYNTHETIC DRY-RUN]" if is_synthetic else ""
    fig.suptitle(f"OpenBiGG-Kinetics: {sup_kind}{tag}", fontsize=12.0)
    fig.tight_layout(rect=(0, 0, 1, 0.94))
    save_figure(fig, out_path, dpi=160)
