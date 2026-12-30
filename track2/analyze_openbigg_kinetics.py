"""Aggregate multi-model OpenBiGG-Kinetics predictions, benchmark OOD, and package HF bundle."""

from __future__ import annotations

import argparse
import json
import math
import sys
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from scipy.stats import pearsonr, spearmanr

ROOT = Path(__file__).resolve().parent.parent
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

DATA_DIR = ROOT / "data" / "openbigg_kinetics"
MODELS = ("CatPred", "UniKP", "CataPro", "EITLEM")


def _sanitize_json(obj: Any) -> Any:
    if isinstance(obj, dict):
        return {str(k): _sanitize_json(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [_sanitize_json(v) for v in obj]
    if isinstance(obj, (np.floating, float)):
        v = float(obj)
        return None if (math.isnan(v) or math.isinf(v)) else v
    if isinstance(obj, (np.integer, int)):
        return int(obj)
    if isinstance(obj, (np.bool_, bool)):
        return bool(obj)
    return obj


def compute_regression_metrics(y_true: np.ndarray, y_pred: np.ndarray) -> dict[str, float]:
    yt = np.asarray(y_true, dtype=float)
    yp = np.asarray(y_pred, dtype=float)
    mask = np.isfinite(yt) & np.isfinite(yp)
    yt, yp = yt[mask], yp[mask]
    n = int(yt.size)
    if n < 3:
        return {"n": n, "rmse": float("nan"), "mae": float("nan"), "r2": float("nan"), "pearson_r": float("nan"), "spearman_rho": float("nan")}
    err = yp - yt
    rmse = float(np.sqrt(np.mean(err ** 2)))
    mae = float(np.mean(np.abs(err)))
    ss_tot = float(np.sum((yt - yt.mean()) ** 2))
    r2 = float(1.0 - np.sum(err ** 2) / ss_tot) if ss_tot > 1e-12 else float("nan")
    pr = float(pearsonr(yt, yp)[0]) if np.std(yp) > 1e-12 and np.std(yt) > 1e-12 else float("nan")
    sr = float(spearmanr(yt, yp)[0]) if np.std(yp) > 1e-12 and np.std(yt) > 1e-12 else float("nan")
    return {"n": n, "rmse": round(rmse, 4), "mae": round(mae, 4), "r2": round(r2, 4), "pearson_r": round(pr, 4), "spearman_rho": round(sr, 4)}


def compute_consensus_table(df_base: pd.DataFrame, df_preds: pd.DataFrame, outlier_spread: float = 1.5) -> pd.DataFrame:
    """Pivot multi-model pred_log10 onto base pairs and compute consensus & disagreement stats."""
    piv = df_preds.pivot_table(index="pair_id", columns="model_name", values="pred_log10", aggfunc="mean")
    model_cols = [c for c in MODELS if c in piv.columns] or list(piv.columns)
    piv_sub = piv[model_cols].copy()
    piv_sub["consensus_log10"] = piv_sub[model_cols].median(axis=1)
    piv_sub["cross_model_std"] = piv_sub[model_cols].std(axis=1, ddof=0)
    piv_sub["max_model_spread"] = piv_sub[model_cols].max(axis=1) - piv_sub[model_cols].min(axis=1)
    piv_sub["outlier_flag"] = piv_sub["max_model_spread"] > float(outlier_spread)

    # Carry CatPred uncertainty columns if present
    cp_unc = df_preds[df_preds["model_name"] == "CatPred"][["pair_id", "sd_aleatoric", "sd_epistemic", "sd_total"]].drop_duplicates("pair_id")
    out = df_base.merge(piv_sub.reset_index(), on="pair_id", how="left")
    if not cp_unc.empty:
        out = out.merge(cp_unc, on="pair_id", how="left")
    return out


def _make_synthetic_preds(df_km: pd.DataFrame, df_eval_km: pd.DataFrame, seed: int = 2026) -> tuple[pd.DataFrame, pd.DataFrame]:
    rng = np.random.default_rng(seed)
    # Synthetic OpenBiGG predictions
    base_truth = rng.normal(-0.5, 0.85, size=len(df_km))
    model_bias_noise = {"CatPred": 0.42, "UniKP": 0.50, "CataPro": 0.48, "EITLEM": 0.56}
    open_parts = []
    for m, sig in model_bias_noise.items():
        plog = base_truth + rng.normal(0.0, sig, size=len(df_km))
        open_parts.append(
            pd.DataFrame(
                {
                    "pair_id": df_km["pair_id"].to_numpy(),
                    "model_name": m,
                    "pred_log10": plog,
                    "pred_value": 10.0 ** plog,
                    "sd_aleatoric": rng.uniform(0.2, 0.5, size=len(df_km)) if m == "CatPred" else np.nan,
                    "sd_epistemic": rng.uniform(0.15, 0.6, size=len(df_km)) if m == "CatPred" else np.nan,
                    "sd_total": rng.uniform(0.25, 0.8, size=len(df_km)) if m == "CatPred" else np.nan,
                }
            )
        )
    # Synthetic OOD eval predictions degrading at lower sequence identity
    bin_noise = {"seq<=20%": 1.05, "seq<=40%": 0.88, "seq<=60%": 0.72, "seq<=80%": 0.58, "seq<=99%": 0.46, "seq<=100%": 0.40, "in_dist_test": 0.42}
    eval_parts = []
    if not df_eval_km.empty:
        bn = df_eval_km["seq_id_bin"].map(bin_noise).fillna(0.75).to_numpy()
        for m, mult in (("CatPred", 0.92), ("UniKP", 1.05), ("CataPro", 1.00), ("EITLEM", 1.12)):
            noise = bn * mult
            plog = df_eval_km["true_log10"].to_numpy() + rng.normal(0.0, noise)
            eval_parts.append(
                pd.DataFrame(
                    {
                        "pair_id": df_eval_km["pair_id"].to_numpy(),
                        "model_name": m,
                        "pred_log10": plog,
                        "pred_value": 10.0 ** plog,
                        "sd_aleatoric": 0.25 if m == "CatPred" else np.nan,
                        "sd_epistemic": (noise * 0.85) if m == "CatPred" else np.nan,
                        "sd_total": noise if m == "CatPred" else np.nan,
                    }
                )
            )
    return pd.concat(open_parts, ignore_index=True), (pd.concat(eval_parts, ignore_index=True) if eval_parts else pd.DataFrame())


def _write_hf_dataset_card(out_dir: Path, summary: dict[str, Any]) -> None:
    card = f"""---
license: other
task_categories:
- tabular-regression
tags:
- biology
- metabolism
- enzyme-kinetics
- cobrapy
- bigg
---

# OpenBiGG-Kinetics

Multi-species genome-scale enzyme kinetics (`Km`, `kcat`) benchmark generated across **E. coli iML1515**, **S. cerevisiae Yeast9**, and **Human RECON1 (core)** with multi-model predictions (`CatPred`, `UniKP`, `CataPro`, `EITLEM`) and anti-leakage BRENDA/SABIO-RK OOD evaluation splits.

- **Total OpenBiGG Km rows analyzed**: {summary['n_openbigg_km_pairs']}
- **High-disagreement outlier rate (`max_spread > 1.5 log10`)**: {summary['outlier_pct']}%
- **Uncertainty calibration (CatPred `sd_epistemic` vs `|error|`, Spearman)**: {summary['epistemic_err_spearman']}
- **Uncertainty vs cross-model disagreement (Spearman)**: {summary['epistemic_disagree_spearman']}
"""
    (out_dir / "dataset_card_README.md").write_text(card, encoding="utf-8")


def main() -> None:
    p = argparse.ArgumentParser(description="Analyze multi-model OpenBiGG-Kinetics predictions")
    p.add_argument("--preds-dir", type=Path, default=ROOT / "results" / "openbigg_kinetics" / "raw_preds")
    p.add_argument("--out-dir", type=Path, default=None)
    p.add_argument("--dry-run-synthetic", action="store_true")
    p.add_argument("--no-plot", action="store_true", help="Skip generating matplotlib PNG figures.")
    p.add_argument(
        "--write-card",
        action="store_true",
        help="Opt-in: write minimal dataset_card_README.md stub into --out-dir (disabled by default to preserve curated cards).",
    )
    args = p.parse_args()

    out_dir = args.out_dir or (ROOT / "results" / ("openbigg_dryrun" if args.dry_run_synthetic else "openbigg_kinetics"))
    out_dir.mkdir(parents=True, exist_ok=True)
    df_km = pd.read_csv(DATA_DIR / "openbigg_km_input.csv")
    eval_km_path = DATA_DIR / "eval_brenda_km_ood.csv"
    eval_kc_path = DATA_DIR / "eval_brenda_kcat_ood.csv"
    df_kc = pd.read_csv(DATA_DIR / "openbigg_kcat_input.csv")
    df_eval_km = pd.read_csv(eval_km_path) if eval_km_path.exists() else pd.DataFrame(columns=["pair_id", "true_log10", "seq_id_bin"])
    df_eval_kc = pd.read_csv(eval_kc_path) if eval_kc_path.exists() else pd.DataFrame(columns=["pair_id", "true_log10", "seq_id_bin"])

    df_open_kc_preds = pd.DataFrame()
    df_eval_kc_preds = pd.DataFrame()
    if args.dry_run_synthetic:
        if df_eval_km.empty:
            df_eval_km = pd.DataFrame(
                {
                    "pair_id": [f"eval_km_{i:05d}" for i in range(400)],
                    "true_log10": np.random.default_rng(7).normal(-0.8, 1.0, 400),
                    "seq_id_bin": np.repeat(["seq<=20%", "seq<=40%", "seq<=60%", "seq<=80%", "in_dist_test"], 80),
                }
            )
        df_open_preds, df_eval_preds = _make_synthetic_preds(df_km, df_eval_km)
    else:
        open_files = sorted(args.preds_dir.glob("preds_*_openbigg_km.csv"))
        eval_files = sorted(args.preds_dir.glob("preds_*_eval_km.csv"))
        open_kc_files = sorted(args.preds_dir.glob("preds_*_openbigg_kcat.csv"))
        eval_kc_files = sorted(args.preds_dir.glob("preds_*_eval_kcat.csv"))
        if not open_files:
            raise FileNotFoundError(f"No preds_*_openbigg_km.csv found in {args.preds_dir}")
        df_open_preds = pd.concat([pd.read_csv(f) for f in open_files], ignore_index=True)
        df_eval_preds = pd.concat([pd.read_csv(f) for f in eval_files], ignore_index=True) if eval_files else pd.DataFrame()
        df_open_kc_preds = pd.concat([pd.read_csv(f) for f in open_kc_files], ignore_index=True) if open_kc_files else pd.DataFrame()
        df_eval_kc_preds = pd.concat([pd.read_csv(f) for f in eval_kc_files], ignore_index=True) if eval_kc_files else pd.DataFrame()

    df_cons = compute_consensus_table(df_km, df_open_preds)
    df_cons.to_csv(out_dir / "openbigg_kinetics_km_consensus.csv", index=False)

    df_kc_cons = pd.DataFrame()
    if not df_open_kc_preds.empty:
        df_kc_cons = compute_consensus_table(df_kc, df_open_kc_preds)
        df_kc_cons.to_csv(out_dir / "openbigg_kinetics_kcat_consensus.csv", index=False)

    lb_rows: list[dict[str, Any]] = []
    df_eval_merged = pd.DataFrame()
    if not df_eval_preds.empty and not df_eval_km.empty:
        df_eval_merged = df_eval_preds.merge(df_eval_km[["pair_id", "true_log10", "seq_id_bin"]], on="pair_id", how="inner")
        for (mname, sbin), g in df_eval_merged.groupby(["model_name", "seq_id_bin"]):
            m = compute_regression_metrics(g["true_log10"].to_numpy(), g["pred_log10"].to_numpy())
            lb_rows.append({"param": "km", "model_name": mname, "seq_id_bin": sbin, **m})
        for mname, g in df_eval_merged.groupby("model_name"):
            m = compute_regression_metrics(g["true_log10"].to_numpy(), g["pred_log10"].to_numpy())
            lb_rows.append({"param": "km", "model_name": mname, "seq_id_bin": "ALL", **m})
    df_eval_kc_merged = pd.DataFrame()
    if not df_eval_kc_preds.empty and not df_eval_kc.empty:
        df_eval_kc_merged = df_eval_kc_preds.merge(df_eval_kc[["pair_id", "true_log10", "seq_id_bin"]], on="pair_id", how="inner")
        for (mname, sbin), g in df_eval_kc_merged.groupby(["model_name", "seq_id_bin"]):
            m = compute_regression_metrics(g["true_log10"].to_numpy(), g["pred_log10"].to_numpy())
            lb_rows.append({"param": "kcat", "model_name": mname, "seq_id_bin": sbin, **m})
        for mname, g in df_eval_kc_merged.groupby("model_name"):
            m = compute_regression_metrics(g["true_log10"].to_numpy(), g["pred_log10"].to_numpy())
            lb_rows.append({"param": "kcat", "model_name": mname, "seq_id_bin": "ALL", **m})
    df_lb = pd.DataFrame(lb_rows)
    df_lb.to_csv(out_dir / "openbigg_ood_leaderboard.csv", index=False)

    # Calibration correlations
    err_rho = float("nan")
    if not df_eval_merged.empty:
        cp = df_eval_merged[(df_eval_merged["model_name"] == "CatPred") & df_eval_merged["sd_epistemic"].notna()]
        if len(cp) >= 10:
            err_rho = round(float(spearmanr(cp["sd_epistemic"], (cp["pred_log10"] - cp["true_log10"]).abs())[0]), 4)
    kc_err_rho = float("nan")
    if not df_eval_kc_merged.empty:
        cpk = df_eval_kc_merged[(df_eval_kc_merged["model_name"] == "CatPred") & df_eval_kc_merged["sd_epistemic"].notna()]
        if len(cpk) >= 10:
            kc_err_rho = round(float(spearmanr(cpk["sd_epistemic"], (cpk["pred_log10"] - cpk["true_log10"]).abs())[0]), 4)
    dis_rho = float("nan")
    if "sd_epistemic" in df_cons.columns:
        valid = df_cons[["sd_epistemic", "cross_model_std"]].dropna()
        if len(valid) >= 10 and valid["cross_model_std"].std() > 1e-12:
            dis_rho = round(float(spearmanr(valid["sd_epistemic"], valid["cross_model_std"])[0]), 4)

    if not args.no_plot:
        from openfec.plotting_openbigg import plot_disagreement_atlas, plot_ood_benchmark

        plot_ood_benchmark(df_lb, df_eval_merged, out_dir / "openbigg_ood_benchmark.png", is_synthetic=args.dry_run_synthetic)
        plot_disagreement_atlas(df_cons, out_dir / "openbigg_disagreement_atlas.png", is_synthetic=args.dry_run_synthetic)

    summary = _sanitize_json(
        {
            "synthetic": bool(args.dry_run_synthetic),
            "n_openbigg_km_pairs": int(len(df_cons)),
            "n_openbigg_kcat_pairs": int(len(df_kc_cons)),
            "n_eval_km_pairs": int(len(df_eval_merged)),
            "n_eval_kcat_pairs": int(len(df_eval_kc_merged)),
            "outlier_pct": round(100.0 * float(df_cons["outlier_flag"].mean()), 2),
            "epistemic_err_spearman": err_rho,
            "kcat_epistemic_err_spearman": kc_err_rho,
            "epistemic_disagree_spearman": dis_rho,
            "models_present": sorted(df_open_preds["model_name"].unique().tolist()),
        }
    )
    (out_dir / "openbigg_analysis_summary.json").write_text(
        json.dumps(summary, indent=2, allow_nan=False), encoding="utf-8"
    )
    if args.write_card:
        _write_hf_dataset_card(out_dir, summary)
    print("[Analyze] Summary:", json.dumps(summary, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
