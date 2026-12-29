"""Anchor OpenFEC-Bench against E. coli wet-lab datasets (Yao 2011, Millard 2021, Ishii 2007)."""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from cobra.flux_analysis import pfba
from scipy.stats import pearsonr, spearmanr

ROOT = Path(__file__).resolve().parent.parent
try:
    from openfec.cobra_adapter import build_ecoli_core_overflow, load_cobra_model
    from openfec.core import simulate_fec
    from openfec.external_data import ICH360_MODEL_JSON, load_exp_validation_data
    from openfec.plotting_exp_val import plot_exp_validation_anchoring
except ImportError:
    if str(ROOT) not in sys.path:
        sys.path.insert(0, str(ROOT))
    from openfec.cobra_adapter import build_ecoli_core_overflow, load_cobra_model
    from openfec.core import simulate_fec
    from openfec.external_data import ICH360_MODEL_JSON, load_exp_validation_data
    from openfec.plotting_exp_val import plot_exp_validation_anchoring

PHASE2_ATLAS_CSV = ROOT / "results" / "phase2" / "phase2_o2_atlas.csv"
OUT_JSON = ROOT / "results" / "phase3" / "exp_validation_summary.json"
OUT_PNG = ROOT / "results" / "phase3" / "exp_validation_anchoring.png"

# Canonical BiGG reaction ID aliases (exp_obs -> (e_coli_core_id, iCH360_id))
ISHII_ALIAS: dict[str, tuple[str, str]] = {
    "GLCptspp": ("GLCpts", "GLCptspp"),
    "PFKA": ("PFK", "PFK"),
    "PYKF": ("PYK", "PYK"),
    "EX_akg(e)": ("EX_akg_e", "EX_akg_e"),
    "EX_co2(e)": ("EX_co2_e", "EX_co2_e"),
    "EX_pyr(e)": ("EX_pyr_e", "EX_pyr_e"),
}

# Only these 2 reversible reactions are written opposite to forward glycolysis/oxPPP in BiGG
CANONICAL_FORWARD_SIGN: dict[str, float] = {
    "PGM": -1.0,  # BiGG: 2pg_c <=> 3pg_c (glycolysis runs 3pg -> 2pg)
    "RPI": -1.0,  # BiGG: r5p_c <=> ru5p__D_c (oxPPP runs ru5p -> r5p)
}


def _safe_corr(x: list[float] | np.ndarray, y: list[float] | np.ndarray) -> tuple[float, float]:
    xa = np.asarray(x, dtype=float)
    ya = np.asarray(y, dtype=float)
    if len(xa) < 2 or np.std(xa) == 0.0 or np.std(ya) == 0.0:
        return float("nan"), float("nan")
    return float(pearsonr(xa, ya)[0]), float(spearmanr(xa, ya)[0])


def summarize_phase2_o2_atlas(path: Path = PHASE2_ATLAS_CSV) -> dict[str, Any]:
    """Summarize existing Phase 2 e_coli_core O2 atlas for overflow-regime anchoring."""
    if not path.exists():
        return {"available": False, "by_o2_cap": [], "effort_ratio_o2_4_vs_22": float("nan")}

    df = pd.read_csv(path)
    ok = df[df["converged"] == True].copy()  # noqa: E712
    by_o2: list[dict[str, float]] = []
    for o2_cap, grp in ok.groupby("o2_cap"):
        by_o2.append(
            {
                "o2_cap": float(o2_cap),
                "n_runs": int(len(grp)),
                "median_control_effort": float(grp["control_effort"].median()),
                "median_atp_undershoot": float(grp["atp_undershoot"].median()),
                "median_settling_time_2pct": float(grp["settling_time_2pct"].median()),
            }
        )
    by_o2.sort(key=lambda r: r["o2_cap"])

    eff_4 = next((r["median_control_effort"] for r in by_o2 if np.isclose(r["o2_cap"], 4.0)), float("nan"))
    eff_22 = next((r["median_control_effort"] for r in by_o2 if np.isclose(r["o2_cap"], 22.0)), float("nan"))
    ratio = float(eff_4 / eff_22) if np.isfinite(eff_4) and np.isfinite(eff_22) and eff_22 > 0 else float("nan")
    return {
        "available": True,
        "source": str(path.relative_to(ROOT)).replace("\\", "/"),
        "n_converged": int(len(ok)),
        "effort_ratio_o2_4_vs_22": ratio,
        "by_o2_cap": by_o2,
    }


def analyze_yao2011(
    df_all: pd.DataFrame,
    *,
    o2_cap: float = 14.7,
    atpm_shock_frac: float = 0.7,
    r_scale: float = 10.8,
) -> dict[str, Any]:
    """Anchor Yao 2011 chemostat dilution series against e_coli_core pFBA and FEC-MPC."""
    yao = df_all[df_all["dataset"] == "Yao2011"].copy()
    piv = yao.pivot_table(index="axis_value", columns="observable", values="value").sort_index()
    d_vals = [float(d) for d in piv.index]
    exp_qglc = [float(piv.loc[d, "qGlc"]) for d in piv.index]
    exp_qac = [float(piv.loc[d, "ACKr"]) for d in piv.index]
    exp_pdh = [float(piv.loc[d, "PDH"]) for d in piv.index]
    exp_cs = [float(piv.loc[d, "CS"]) for d in piv.index]

    core_mu: list[float] = []
    core_qac: list[float] = []
    fec_effort: list[float] = []
    fec_undershoot: list[float] = []
    fec_settling: list[float] = []
    fec_converged: list[bool] = []
    ss_residuals: list[float] = []

    for qg in exp_qglc:
        m = load_cobra_model("e_coli_core")
        m.reactions.EX_glc__D_e.lower_bound = -abs(qg)
        m.reactions.EX_o2_e.lower_bound = -abs(o2_cap)
        sol = pfba(m)
        core_mu.append(float(sol.fluxes["Biomass_Ecoli_core"]))
        core_qac.append(float(sol.fluxes["EX_ac_e"]))

        sys_obj = build_ecoli_core_overflow(
            o2_uptake_cap=o2_cap,
            glc_uptake_cap=qg,
            atpm_shock_frac=atpm_shock_frac,
            t_disturb=0.0,
        )
        ss_residuals.append(float(sys_obj.metadata["steady_state_residual"]))
        atp_idx = sys_obj.state_names.index("atp_c")
        Q = np.eye(sys_obj.nx, dtype=float)
        Q[atp_idx, atp_idx] = 20.0
        R = float(r_scale) * np.eye(sys_obj.nv, dtype=float)
        sim = simulate_fec(
            sys_obj,
            Q=Q,
            R=R,
            t_init=-0.2,
            t_end=2.0,
            dt=0.05,
            T_horizon=0.4,
            t_disturb=0.0,
            key_state_idx=atp_idx,
            discretization="implicit_euler",
        )
        mt = sim["metrics"]
        fec_converged.append(bool(mt["converged"]))
        fec_effort.append(float(mt["control_effort"]))
        fec_undershoot.append(float(1.0 - mt["key_state_min_post"]))
        fec_settling.append(float(mt["settling_time_2pct"]))

    r_qac, rho_qac = _safe_corr(exp_qac, core_qac)
    r_mu, rho_mu = _safe_corr(d_vals, core_mu)
    r_eff_ac, rho_eff_ac = _safe_corr(exp_qac, fec_effort)

    return {
        "source": "Yao2011 (E. coli BW25113 WT chemostat)",
        "o2_cap_used": float(o2_cap),
        "atpm_shock_frac": float(atpm_shock_frac),
        "r_scale": float(r_scale),
        "dilution_rates": d_vals,
        "exp_qglc": exp_qglc,
        "exp_qac": exp_qac,
        "exp_pdh": exp_pdh,
        "exp_cs": exp_cs,
        "core_pfba_mu": core_mu,
        "core_pfba_qac": core_qac,
        "fec_converged": fec_converged,
        "fec_control_effort": fec_effort,
        "fec_atp_undershoot": fec_undershoot,
        "fec_settling_time_2pct": fec_settling,
        "max_steady_state_residual": float(max(ss_residuals)),
        "qac_pearson_r": r_qac,
        "qac_spearman_rho": rho_qac,
        "mu_vs_D_pearson_r": r_mu,
        "mu_vs_D_spearman_rho": rho_mu,
        "effort_vs_exp_qac_pearson_r": r_eff_ac,
        "effort_vs_exp_qac_spearman_rho": rho_eff_ac,
    }


def analyze_millard2021(df_all: pd.DataFrame) -> dict[str, Any]:
    """Analyze Millard 2021 overflow-to-co-consumption time-series (1, 10, 30 mM acetate)."""
    mil = df_all[df_all["dataset"] == "Millard2021"].copy()
    conds: dict[str, Any] = {}
    for cond_name in ("ace_1mM", "ace_10mM", "ace_30mM"):
        sub = (
            mil[mil["condition"] == cond_name]
            .pivot(index="axis_value", columns="observable", values="value")
            .sort_index()
        )
        t = sub.index.to_numpy(dtype=float)
        ace = sub["Ace"].to_numpy(dtype=float)
        glc = sub["Glc"].to_numpy(dtype=float)
        bm = sub["X"].to_numpy(dtype=float)

        log_x = np.log(bm)
        slope, intercept = np.polyfit(t, log_x, 1)
        pred = slope * t + intercept
        ss_res = float(np.sum((log_x - pred) ** 2))
        ss_tot = float(np.sum((log_x - np.mean(log_x)) ** 2))
        r2 = float(1.0 - ss_res / ss_tot) if ss_tot > 0 else float("nan")

        d_ace = float(ace[-1] - ace[0])
        d_glc = float(glc[0] - glc[-1])
        yield_ac = float(d_ace / d_glc) if d_glc > 0 else float("nan")
        regime = "overflow_secretion" if yield_ac > 0.15 else ("threshold_switch" if yield_ac >= 0.0 else "co_consumption")

        conds[cond_name] = {
            "time_h": t.tolist(),
            "ace_mM": ace.tolist(),
            "glc_mM": glc.tolist(),
            "biomass_gDW_L": bm.tolist(),
            "ace_0_mM": float(ace[0]),
            "ace_end_mM": float(ace[-1]),
            "dAce_mM": d_ace,
            "dGlc_consumed_mM": d_glc,
            "dAce_dGlc": yield_ac,
            "mu_h1": float(slope),
            "growth_fit_r2": r2,
            "regime": regime,
        }

    return {
        "source": "Millard2021 (E. coli K-12 MG1655 batch, 1/10/30 mM acetate)",
        "units": {"time_h": "h", "ace_mM": "mM", "glc_mM": "mM", "biomass_gDW_L": "gDW/L"},
        "conditions": conds,
    }


def analyze_ishii2007(df_all: pd.DataFrame) -> dict[str, Any]:
    """Compare Ishii 2007 WT fluxes (% of qGlc) against e_coli_core and iCH360 pFBA."""
    ishii = df_all[df_all["dataset"] == "Ishii2007"].copy()
    qglc_exp = float(ishii.loc[ishii["observable"] == "qGlc", "value"].iloc[0])
    flux_df = ishii[ishii["observable"] != "qGlc"].copy()

    core = load_cobra_model("e_coli_core")
    core.reactions.EX_glc__D_e.lower_bound = -qglc_exp
    sol_core = pfba(core)

    ich = load_cobra_model(ICH360_MODEL_JSON)
    ich.reactions.EX_glc__D_e.lower_bound = -qglc_exp
    sol_ich = pfba(ich)

    matched: list[dict[str, Any]] = []
    for _, row in flux_df.iterrows():
        obs = str(row["observable"])
        rc, ri = ISHII_ALIAS.get(obs, (obs, obs))
        if rc not in core.reactions or ri not in ich.reactions:
            continue
        sgn = CANONICAL_FORWARD_SIGN.get(obs, 1.0)
        exp_pct = 100.0 * float(row["value"]) / qglc_exp
        core_raw = 100.0 * float(sol_core.fluxes[rc]) / qglc_exp
        ich_raw = 100.0 * float(sol_ich.fluxes[ri]) / qglc_exp
        matched.append(
            {
                "observable": obs,
                "core_rxn": rc,
                "ich360_rxn": ri,
                "orientation_sign": float(sgn),
                "exp_pct": float(exp_pct),
                "core_pct": float(sgn * core_raw),
                "ich360_pct": float(sgn * ich_raw),
                "core_raw_pct": float(core_raw),
                "ich360_raw_pct": float(ich_raw),
            }
        )

    matched.sort(key=lambda r: r["exp_pct"], reverse=True)
    exp_arr = np.asarray([r["exp_pct"] for r in matched], dtype=float)
    core_arr = np.asarray([r["core_pct"] for r in matched], dtype=float)
    ich_arr = np.asarray([r["ich360_pct"] for r in matched], dtype=float)
    core_raw_arr = np.asarray([r["core_raw_pct"] for r in matched], dtype=float)
    ich_raw_arr = np.asarray([r["ich360_raw_pct"] for r in matched], dtype=float)

    def _stats(pred: np.ndarray, pred_raw: np.ndarray, mu: float) -> dict[str, float]:
        pr, sr = _safe_corr(exp_arr, pred)
        pr_raw, sr_raw = _safe_corr(exp_arr, pred_raw)
        diff = pred - exp_arr
        return {
            "pfba_mu_h1": float(mu),
            "pearson_r": pr,
            "spearman_rho": sr,
            "mae_pct": float(np.mean(np.abs(diff))),
            "rmse_pct": float(np.sqrt(np.mean(diff**2))),
            "raw_signed_pearson_r": pr_raw,
            "raw_signed_spearman_rho": sr_raw,
        }

    top_residuals = sorted(
        [
            {"observable": r["observable"], "exp_pct": r["exp_pct"], "ich360_pct": r["ich360_pct"], "abs_err_pct": abs(r["ich360_pct"] - r["exp_pct"])}
            for r in matched
        ],
        key=lambda r: r["abs_err_pct"],
        reverse=True,
    )[:5]

    return {
        "source": "Ishii2007 (E. coli BW25113 WT chemostat, D=0.2 h^-1)",
        "qglc_exp_mmol_gdw_h": qglc_exp,
        "n_matched": int(len(matched)),
        "flipped_for_convention": sorted(CANONICAL_FORWARD_SIGN.keys()),
        "e_coli_core": _stats(core_arr, core_raw_arr, float(sol_core.fluxes["Biomass_Ecoli_core"])),
        "iCH360": _stats(ich_arr, ich_raw_arr, float(sol_ich.fluxes["Biomass"])),
        "top_residuals_ich360": top_residuals,
        "matched_fluxes": matched,
    }


def main(argv: list[str] | None = None) -> None:
    parser = argparse.ArgumentParser(description="Anchor OpenFEC-Bench against E. coli wet-lab datasets.")
    parser.add_argument(
        "--out-dir",
        type=Path,
        default=OUT_JSON.parent,
        help=f"Output directory for summary JSON and figure PNG (default: {OUT_JSON.parent}).",
    )
    args = parser.parse_args(argv)
    out_dir = args.out_dir.resolve()
    out_json = out_dir / OUT_JSON.name
    out_png = out_dir / OUT_PNG.name

    df_all = load_exp_validation_data()
    summary: dict[str, Any] = {
        "phase2_o2_atlas_anchor": summarize_phase2_o2_atlas(),
        "yao2011": analyze_yao2011(df_all),
        "millard2021": analyze_millard2021(df_all),
        "ishii2007": analyze_ishii2007(df_all),
    }

    out_json.parent.mkdir(parents=True, exist_ok=True)
    out_json.write_text(json.dumps(summary, indent=2), encoding="utf-8")
    png_path = plot_exp_validation_anchoring(summary, out_png)

    ish = summary["ishii2007"]
    yao = summary["yao2011"]
    mil = summary["millard2021"]["conditions"]
    p2 = summary["phase2_o2_atlas_anchor"]
    print(f"Saved summary JSON -> {out_json}")
    print(f"Saved figure PNG   -> {png_path} ({png_path.stat().st_size:,} bytes)")
    print(
        f"Ishii2007 (n={ish['n_matched']}): "
        f"e_coli_core r={ish['e_coli_core']['pearson_r']:.4f}, rho={ish['e_coli_core']['spearman_rho']:.4f} | "
        f"iCH360 r={ish['iCH360']['pearson_r']:.4f}, rho={ish['iCH360']['spearman_rho']:.4f}"
    )
    print(
        f"Yao2011 (O2<={yao['o2_cap_used']}): "
        f"qAc r={yao['qac_pearson_r']:.4f}, rho={yao['qac_spearman_rho']:.4f}, "
        f"FEC effort={[round(v, 3) for v in yao['fec_control_effort']]}, "
        f"P2 O2 4/22 effort ratio={p2['effort_ratio_o2_4_vs_22']:.2f}x"
    )
    print(
        "Millard2021 dAce/dGlc: "
        f"1mM={mil['ace_1mM']['dAce_dGlc']:+.3f} (mu={mil['ace_1mM']['mu_h1']:.3f}), "
        f"10mM={mil['ace_10mM']['dAce_dGlc']:+.3f} (mu={mil['ace_10mM']['mu_h1']:.3f}), "
        f"30mM={mil['ace_30mM']['dAce_dGlc']:+.3f} (mu={mil['ace_30mM']['mu_h1']:.3f})"
    )


if __name__ == "__main__":
    main()
