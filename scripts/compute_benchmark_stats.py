"""Compute publication-grade statistical analyses for archived Phase 3 benchmark CSVs."""

from __future__ import annotations

import argparse
import json
import math
import sys
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from openfec.multispecies import BIGG_SPECIES_CATALOG
from openfec.stats import (
    benjamini_hochberg,
    bootstrap_ci,
    bootstrap_ratio_ci,
    cliffs_delta,
    mann_whitney_u,
    scaling_sensitivity_analysis,
    wilcoxon_paired,
    wilson_ci,
)


def _sanitize_json(obj: Any) -> Any:
    if isinstance(obj, dict):
        return {str(k): _sanitize_json(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [_sanitize_json(v) for v in obj]
    if isinstance(obj, (np.bool_, bool)):
        return bool(obj)
    if isinstance(obj, (np.integer, int)):
        return int(obj)
    if isinstance(obj, (np.floating, float)):
        v = float(obj)
        return None if (math.isnan(v) or math.isinf(v)) else v
    return obj


def audit_inventory(phase3_dir: Path) -> dict[str, Any]:
    """Count exact unique rows across Phase 3 CSVs and flag summary overlap."""
    csv_files = sorted(phase3_dir.glob("*.csv"))
    counts = {p.name: int(len(pd.read_csv(p))) for p in csv_files}
    # Phase 3 sweep rows exclude scalability metadata rows when computing the 53,627 figure
    # (53,977 including Track 2 five-way rows), matching docs/RESULTS.md; report both clearly.
    sweep_names = [
        "phase3_cross_species.csv",
        "phase3_ecoli_4d_cube.csv",
        "phase3_catpred_closedloop.csv",
        "phase3_aux_ultra.csv",
        "phase3_cobrak_threeway.csv",
        "phase3_cross_species_dual.csv",
        "phase3_fiveway_closedloop.csv",
        "phase3_cobrak_ich360.csv",
    ]
    unique_phase3_sweep = sum(counts.get(n, 0) for n in sweep_names)
    track2_path = phase3_dir.parent / "track2" / "track2_fiveway_metrics.csv"
    track2_rows = int(len(pd.read_csv(track2_path))) if track2_path.exists() else 0
    return {
        "csv_row_counts": counts,
        "unique_phase3_sweep_rows": unique_phase3_sweep,
        "scalability_rows": counts.get("phase3_scalability.csv", 0),
        "track2_fiveway_rows": track2_rows,
        "total_unique_benchmark_runs": unique_phase3_sweep + track2_rows,
        "cobrak_threeway_overlap_rows": counts.get("phase3_cobrak_threeway.csv", 0),
        "overlap_note": (
            "phase3_cobrak_threeway.csv (486 rows) appears in both phase3_summary.json "
            "and phase3_stage2_summary.json; summing those two JSON totals double-counts 486 rows."
        ),
    }


def analyze_fiveway(df: pd.DataFrame, *, n_boot: int = 10000, seed: int = 42) -> dict[str, Any]:
    """Bootstrap CIs and FDR-adjusted hypothesis tests for five-way kinetics benchmark."""
    ref_src = "ich360_exp_ref"
    sources = [
        "ich360_exp_ref",
        "ich360_exp_all",
        "catpred_mean",
        "catpred_uq",
        "gotenzymes2",
        "ideal_ha1",
    ]
    strata = {"pooled": df}
    for m in sorted(df["model"].unique()):
        strata[str(m)] = df[df["model"] == m]

    out: dict[str, Any] = {"reference_source": ref_src, "strata": {}}
    for s_name, sdf in strata.items():
        stratum_res: dict[str, Any] = {}
        for subset_label, sub in [("all_rows", sdf), ("converged_only", sdf[sdf["converged"].astype(bool)])]:
            summaries: dict[str, Any] = {}
            for src in sources:
                g_all = sdf[sdf["kinetics_source"] == src]
                g = sub[sub["kinetics_source"] == src]
                conv_ci = wilson_ci(int(g_all["converged"].astype(bool).sum()), int(len(g_all)))
                summaries[src] = {
                    "n_total": int(len(g_all)),
                    "n_used": int(len(g)),
                    "convergence": conv_ci,
                    "control_effort": bootstrap_ci(g["control_effort"].to_numpy(), n_boot=n_boot, seed=seed),
                    "atp_undershoot": bootstrap_ci(g["atp_undershoot"].to_numpy(), n_boot=n_boot, seed=seed + 1),
                }

            ref_df = sub[sub["kinetics_source"] == ref_src].copy()
            comparisons: list[dict[str, Any]] = []
            pvals_eff: list[float] = []
            pvals_und: list[float] = []
            for src in sources:
                if src == ref_src:
                    continue
                alt_df = sub[sub["kinetics_source"] == src].copy()
                if src == "catpred_uq":
                    eff_test = mann_whitney_u(alt_df["control_effort"], ref_df["control_effort"])
                    und_test = mann_whitney_u(alt_df["atp_undershoot"], ref_df["atp_undershoot"])
                    eff_ratio = bootstrap_ratio_ci(
                        alt_df["control_effort"], ref_df["control_effort"],
                        paired=False, n_boot=n_boot, seed=seed + 2,
                    )
                    und_ratio = bootstrap_ratio_ci(
                        alt_df["atp_undershoot"], ref_df["atp_undershoot"],
                        paired=False, n_boot=n_boot, seed=seed + 3,
                    )
                    test_type = "mann_whitney_u"
                else:
                    merged = alt_df.merge(
                        ref_df, on=["model", "R_scale"], suffixes=("_alt", "_ref"), how="inner"
                    )
                    eff_test = wilcoxon_paired(
                        merged["control_effort_alt"], merged["control_effort_ref"]
                    )
                    eff_test["cliffs_delta"] = cliffs_delta(
                        merged["control_effort_alt"], merged["control_effort_ref"]
                    )["delta"]
                    und_test = wilcoxon_paired(
                        merged["atp_undershoot_alt"], merged["atp_undershoot_ref"]
                    )
                    und_test["cliffs_delta"] = cliffs_delta(
                        merged["atp_undershoot_alt"], merged["atp_undershoot_ref"]
                    )["delta"]
                    eff_ratio = bootstrap_ratio_ci(
                        merged["control_effort_alt"], merged["control_effort_ref"],
                        paired=True, n_boot=n_boot, seed=seed + 2,
                    )
                    und_ratio = bootstrap_ratio_ci(
                        merged["atp_undershoot_alt"], merged["atp_undershoot_ref"],
                        paired=True, n_boot=n_boot, seed=seed + 3,
                    )
                    test_type = "wilcoxon_signed_rank"
                pvals_eff.append(float(eff_test["p_value"]))
                pvals_und.append(float(und_test["p_value"]))
                comparisons.append({
                    "source": src,
                    "vs": ref_src,
                    "test_type": test_type,
                    "control_effort_test": eff_test,
                    "control_effort_ratio": eff_ratio,
                    "atp_undershoot_test": und_test,
                    "atp_undershoot_ratio": und_ratio,
                })

            bh_eff = benjamini_hochberg(pvals_eff)
            bh_und = benjamini_hochberg(pvals_und)
            for idx, comp in enumerate(comparisons):
                comp["control_effort_test"]["q_value_bh"] = bh_eff["q_values"][idx]
                comp["control_effort_test"]["significant_fdr05"] = bh_eff["rejected"][idx]
                comp["atp_undershoot_test"]["q_value_bh"] = bh_und["q_values"][idx]
                comp["atp_undershoot_test"]["significant_fdr05"] = bh_und["rejected"][idx]

            stratum_res[subset_label] = {"summaries": summaries, "comparisons_vs_ref": comparisons}
        out["strata"][s_name] = stratum_res
    return out


def analyze_cross_species_dual(df: pd.DataFrame, *, n_boot: int = 10000, seed: int = 42) -> dict[str, Any]:
    """Per-species paired GotEnzymes2 vs topology tests with BH-FDR and domain check."""
    overall_conv = wilson_ci(int(df["converged"].astype(bool).sum()), int(len(df)))
    species_rows: list[dict[str, Any]] = []
    pvals_eff: list[float] = []
    pvals_und: list[float] = []

    for mid in sorted(df["model_id"].unique()):
        sub = df[df["model_id"] == mid]
        dom = BIGG_SPECIES_CATALOG.get(str(mid), {}).get("domain", "Unknown")
        sp_name = BIGG_SPECIES_CATALOG.get(str(mid), {}).get("species", str(mid))
        g_ge = sub[sub["kinetics_mode"] == "gotenzymes2"]
        g_top = sub[sub["kinetics_mode"] == "topology"]
        conv_all = wilson_ci(int(sub["converged"].astype(bool).sum()), int(len(sub)))
        conv_ge = wilson_ci(int(g_ge["converged"].astype(bool).sum()), int(len(g_ge)))
        conv_top = wilson_ci(int(g_top["converged"].astype(bool).sum()), int(len(g_top)))

        ge_c = g_ge[g_ge["converged"].astype(bool)]
        top_c = g_top[g_top["converged"].astype(bool)]
        eff_ge_ci = bootstrap_ci(ge_c["control_effort"], n_boot=n_boot, seed=seed)
        eff_top_ci = bootstrap_ci(top_c["control_effort"], n_boot=n_boot, seed=seed + 1)
        unpaired_ratio = bootstrap_ratio_ci(
            ge_c["control_effort"], top_c["control_effort"], paired=False, n_boot=n_boot, seed=seed + 2
        )

        # Matched pairs where BOTH gotenzymes2 and topology converged at identical (R_scale, shock_frac)
        m_both = ge_c.merge(
            top_c, on=["R_scale", "shock_frac"], suffixes=("_ge", "_top"), how="inner"
        )
        eff_w = wilcoxon_paired(m_both["control_effort_ge"], m_both["control_effort_top"])
        eff_cd = cliffs_delta(m_both["control_effort_ge"], m_both["control_effort_top"])
        eff_w["cliffs_delta"] = eff_cd["delta"]
        eff_w["magnitude"] = eff_cd["magnitude"]
        paired_ratio = bootstrap_ratio_ci(
            m_both["control_effort_ge"], m_both["control_effort_top"],
            paired=True, n_boot=n_boot, seed=seed + 3,
        )
        und_w = wilcoxon_paired(m_both["key_undershoot_ge"], m_both["key_undershoot_top"])
        pvals_eff.append(float(eff_w["p_value"]))
        pvals_und.append(float(und_w["p_value"]))

        species_rows.append({
            "model_id": str(mid),
            "species": sp_name,
            "domain": dom,
            "mean_eps_gotenzymes2": float(g_ge["mean_eps"].iloc[0]) if len(g_ge) else float("nan"),
            "convergence_all": conv_all,
            "convergence_gotenzymes2": conv_ge,
            "convergence_topology": conv_top,
            "n_matched_both_converged": int(len(m_both)),
            "effort_gotenzymes2_conv": eff_ge_ci,
            "effort_topology_conv": eff_top_ci,
            "effort_ratio_conv_unpaired": unpaired_ratio,
            "effort_ratio_matched_paired": paired_ratio,
            "effort_wilcoxon_paired": eff_w,
            "undershoot_wilcoxon_paired": und_w,
        })

    bh_eff = benjamini_hochberg(pvals_eff)
    bh_und = benjamini_hochberg(pvals_und)
    for idx, row in enumerate(species_rows):
        row["effort_wilcoxon_paired"]["q_value_bh"] = bh_eff["q_values"][idx]
        row["effort_wilcoxon_paired"]["significant_fdr05"] = bh_eff["rejected"][idx]
        row["undershoot_wilcoxon_paired"]["q_value_bh"] = bh_und["q_values"][idx]
        row["undershoot_wilcoxon_paired"]["significant_fdr05"] = bh_und["rejected"][idx]

    # Domain comparison on species-level matched effort ratios (Bacteria vs Eukaryota)
    bact_ratios = [
        r["effort_ratio_matched_paired"]["ratio"]
        for r in species_rows
        if r["domain"] == "Bacteria" and np.isfinite(r["effort_ratio_matched_paired"]["ratio"])
    ]
    euk_ratios = [
        r["effort_ratio_matched_paired"]["ratio"]
        for r in species_rows
        if r["domain"] == "Eukaryota" and np.isfinite(r["effort_ratio_matched_paired"]["ratio"])
    ]
    domain_test = mann_whitney_u(euk_ratios, bact_ratios)
    return {
        "n_total": int(len(df)),
        "overall_convergence": overall_conv,
        "species": species_rows,
        "eukaryota_vs_bacteria_effort_ratio_mwu": domain_test,
    }


def analyze_cobrak(df_ich: pd.DataFrame, df_ecoli: pd.DataFrame, *, n_boot: int = 10000, seed: int = 42) -> dict[str, Any]:
    """Statistical analysis for COBRA-k iCH360 (n=126) and e_coli_core threeway (n=486)."""
    # iCH360
    nlp = df_ich["cobrak_nlp_biomass"].to_numpy(dtype=float)
    lp = df_ich["cobrak_lp_biomass"].to_numpy(dtype=float)
    pfba = df_ich["pfba_biomass"].to_numpy(dtype=float)
    nlp_vs_lp_ratio = bootstrap_ratio_ci(nlp, lp, stat_fn=np.mean, paired=True, n_boot=n_boot, seed=seed)
    nlp_vs_lp_med = bootstrap_ratio_ci(nlp, lp, stat_fn=np.median, paired=True, n_boot=n_boot, seed=seed + 1)
    nlp_vs_lp_w = wilcoxon_paired(nlp, lp)
    ich_conv = wilson_ci(int(df_ich["fec_converged"].astype(bool).sum()), int(len(df_ich)))

    ich_c = df_ich[df_ich["fec_converged"].astype(bool)]
    low_o2 = ich_c[ich_c["o2_cap"] <= 12.0]["fec_control_effort"]
    high_o2 = ich_c[ich_c["o2_cap"] > 12.0]["fec_control_effort"]
    ich_o2_mwu = mann_whitney_u(low_o2, high_o2)
    ich_o2_ratio = bootstrap_ratio_ci(low_o2, high_o2, paired=False, n_boot=n_boot, seed=seed + 2)

    # e_coli_core threeway (v0.2 genuine IPOPT NLP or v0.1 LP fallback audit)
    n_nlp_failed = int((df_ecoli["cobrak_nlp_status"].astype(str) == "failed").sum())
    n_nlp_optimal = int((df_ecoli["cobrak_nlp_status"].astype(str) == "optimal_kappa_gamma").sum())
    max_lp_pfba_diff = float(
        np.max(np.abs(df_ecoli["cobrak_lp_biomass"].to_numpy(dtype=float) - df_ecoli["pfba_biomass"].to_numpy(dtype=float)))
    )
    ec_conv = wilson_ci(int(df_ecoli["fec_converged"].astype(bool).sum()), int(len(df_ecoli)))
    ec_c = df_ecoli[df_ecoli["fec_converged"].astype(bool)]
    ec_low = ec_c[ec_c["o2_cap"] <= 12.0]["fec_control_effort"]
    ec_high = ec_c[ec_c["o2_cap"] > 12.0]["fec_control_effort"]
    ec_o2_mwu = mann_whitney_u(ec_low, ec_high)
    ec_o2_ratio = bootstrap_ratio_ci(ec_low, ec_high, paired=False, n_boot=n_boot, seed=seed + 3)

    return {
        "ich360": {
            "n_rows": int(len(df_ich)),
            "n_nlp_optimal": int((df_ich["cobrak_nlp_status"].astype(str) == "optimal_kappa_gamma").sum()),
            "max_nlp_minus_lp": float(np.max(nlp - lp)),
            "mean_pfba_biomass": float(np.mean(pfba)),
            "mean_lp_biomass": float(np.mean(lp)),
            "mean_nlp_biomass": float(np.mean(nlp)),
            "nlp_vs_lp_mean_ratio": nlp_vs_lp_ratio,
            "nlp_vs_lp_median_ratio": nlp_vs_lp_med,
            "nlp_vs_lp_wilcoxon": nlp_vs_lp_w,
            "fec_convergence": ich_conv,
            "fec_effort_low_vs_high_o2_mwu": ich_o2_mwu,
            "fec_effort_low_vs_high_o2_ratio": ich_o2_ratio,
        },
        "e_coli_core_threeway": {
            "n_rows": int(len(df_ecoli)),
            "n_nlp_optimal": n_nlp_optimal,
            "n_nlp_failed_lp_fallback": n_nlp_failed,
            "max_abs_lp_minus_pfba": max_lp_pfba_diff,
            "mean_pfba_biomass": float(np.mean(df_ecoli["pfba_biomass"].to_numpy(dtype=float))),
            "mean_lp_biomass": float(np.mean(df_ecoli["cobrak_lp_biomass"].to_numpy(dtype=float))),
            "mean_nlp_biomass": float(np.mean(df_ecoli["cobrak_nlp_biomass"].to_numpy(dtype=float))),
            "fec_convergence": ec_conv,
            "fec_effort_low_vs_high_o2_mwu": ec_o2_mwu,
            "fec_effort_low_vs_high_o2_ratio": ec_o2_ratio,
        },
    }


def analyze_scalability(df_scal: pd.DataFrame, *, seed: int = 42) -> dict[str, Any]:
    """Power-law scaling sensitivity across nv, nz_qp, and peak RAM with/without outliers."""
    rows = df_scal.to_dict(orient="records")
    return {
        "n_rows": int(len(rows)),
        "non_converged_labels": [str(r["label"]) for r in rows if not bool(r["converged"])],
        "step_ms_vs_nv": scaling_sensitivity_analysis(rows, x_key="nv", y_key="avg_step_ms", seed=seed),
        "step_ms_vs_nz_qp": scaling_sensitivity_analysis(rows, x_key="nz_qp", y_key="avg_step_ms", seed=seed + 1),
        "peak_ram_mb_vs_nv": scaling_sensitivity_analysis(rows, x_key="nv", y_key="peak_ram_mb", seed=seed + 2),
    }


def _fmt(v: float | None, digits: int = 4) -> str:
    if v is None or (isinstance(v, float) and (math.isnan(v) or math.isinf(v))):
        return "N/A"
    return f"{v:.{digits}f}"


def _fmt_p(v: float | None) -> str:
    if v is None or (isinstance(v, float) and math.isnan(v)):
        return "N/A"
    if v < 1e-4:
        return f"{v:.2e}"
    return f"{v:.4f}"


def render_markdown(summary: dict[str, Any]) -> str:
    """Render concise publication-grade Markdown statistical analysis report."""
    inv = summary["inventory"]
    lines: list[str] = [
        "# OpenFEC-Bench Statistical Rigor Analysis (`results/phase3/`)",
        "",
        "**Language / 语言**: **English** | [简体中文](STATISTICAL_ANALYSIS.zh-CN.md)",
        "",
        "> **Methodology**: Computed deterministically (`seed=42`, `n_boot=10,000`, Wilson 95% CIs, paired Wilcoxon signed-rank / Mann-Whitney U tests, Cliff's delta / rank-biserial effect sizes, and Benjamini-Hochberg FDR correction) over the regenerated `v0.2.0` CSVs in `results/phase3/` (`ode_space='log'`, fixed `-diag(bc)` Jacobian and MPC horizon indexing, NADH-patched CatPred inputs, and genuine `e_coli_core` IPOPT NLP).",
        "",
        "## 1. Benchmark Run Inventory & Overlap Audit",
        "",
        f"- Unique Phase 3 sweep rows: **{inv['unique_phase3_sweep_rows']:,}** (`phase3_scalability.csv` adds {inv['scalability_rows']} timing rows separately).",
        f"- Track 2 five-way Pareto rows: **{inv['track2_fiveway_rows']:,}**; total unique benchmark runs: **{inv['total_unique_benchmark_runs']:,}**.",
        f"- Overlap audit: {inv['overlap_note']}",
        "",
        "## 2. Five-Way Kinetics Sensitivity (`phase3_fiveway_closedloop.csv`, n=1,175)",
        "",
        "Because `phase3_fiveway_closedloop.csv` pools two networks whose control efforts differ by ~30x (`e_coli_core`: n=15/det, 750 UQ; `iML1515`: n=10/det, 300 UQ), both **pooled** and **model-stratified** results are reported below (converged runs only; all-row statistics are included in `results/phase3/statistical_rigor_summary.json`). Deterministic comparisons use **matched converged pairs** across identical `(model, R_scale)` grids.",
        "",
    ]

    for stratum in ("pooled", "e_coli_core", "iML1515"):
        st = summary["fiveway_kinetics"]["strata"][stratum]["converged_only"]
        lines.append(f"### 2.{('pooled','e_coli_core','iML1515').index(stratum)+1} Stratum: `{stratum}` (Converged Only)")
        lines.append("")
        lines.append("| Source | n (conv/tot) | Conv. Rate [95% Wilson CI] | Median Effort [95% Boot CI] | Median ATP Undershoot [95% Boot CI] |")
        lines.append("|---|---:|---:|---:|---:|")
        for src, sdata in st["summaries"].items():
            c = sdata["convergence"]
            ef = sdata["control_effort"]
            un = sdata["atp_undershoot"]
            lines.append(
                f"| `{src}` | {c['k']}/{c['n']} | {100*c['rate']:.1f}% [{100*c['ci_low']:.1f}%, {100*c['ci_high']:.1f}%] | "
                f"{_fmt(ef['estimate'])} [{_fmt(ef['ci_low'])}, {_fmt(ef['ci_high'])}] | "
                f"{_fmt(un['estimate'])} [{_fmt(un['ci_low'])}, {_fmt(un['ci_high'])}] |"
            )
        lines.append("")
        lines.append("| Comparison vs `ich360_exp_ref` | Test | Effort Ratio [95% Boot CI] | Effort p (BH q) | Effect Size (r_rb / delta) | FDR<0.05 |")
        lines.append("|---|---|---:|---:|---:|:---:|")
        for comp in st["comparisons_vs_ref"]:
            et = comp["control_effort_test"]
            er = comp["control_effort_ratio"]
            eff_sz = et.get("rank_biserial", et.get("cliffs_delta"))
            sig = "Yes" if et["significant_fdr05"] else "No"
            lines.append(
                f"| `{comp['source']}` | {comp['test_type']} | "
                f"{_fmt(er['ratio'], 3)} [{_fmt(er['ci_low'], 3)}, {_fmt(er['ci_high'], 3)}] | "
                f"{_fmt_p(et['p_value'])} ({_fmt_p(et['q_value_bh'])}) | {_fmt(eff_sz, 3)} | {sig} |"
            )
        lines.append("")

    # Section 3: Cross-species dual-track
    csd = summary["cross_species_dual"]
    oc = csd["overall_convergence"]
    by_id = {sp["model_id"]: sp for sp in csd["species"]}
    r_imm = by_id.get("iMM904", {}).get("effort_ratio_matched_paired", {}).get("ratio")
    r_rbc = by_id.get("iAB_RBC_283", {}).get("effort_ratio_matched_paired", {}).get("ratio")
    bact_vals = [
        sp["effort_ratio_matched_paired"]["ratio"]
        for sp in csd["species"]
        if sp["domain"] == "Bacteria" and np.isfinite(sp["effort_ratio_matched_paired"]["ratio"])
    ]
    bact_lo, bact_hi = (min(bact_vals), max(bact_vals)) if bact_vals else (float("nan"), float("nan"))
    lines.extend([
        f"## 3. 14-Species Dual-Track Benchmark (`phase3_cross_species_dual.csv`, n={csd['n_total']:,})",
        "",
        f"- Overall convergence: **{100*oc['rate']:.2f}%** ({oc['k']}/{oc['n']}, 95% Wilson CI [{100*oc['ci_low']:.2f}%, {100*oc['ci_high']:.2f}%]).",
        f"- Eukaryota vs Bacteria species-level effort-ratio Mann-Whitney U (`n_Euk=2`, `n_Bact={len(bact_vals)}` testable; `iSB619` excluded with 0 converged pairs): `p = {_fmt_p(csd['eukaryota_vs_bacteria_effort_ratio_mwu']['p_value'])}`, Cliff's delta = `{_fmt(csd['eukaryota_vs_bacteria_effort_ratio_mwu']['cliffs_delta'], 3)}`. Although the two eukaryotic GEMs (`iMM904` {_fmt(r_imm, 3)}, `iAB_RBC_283` {_fmt(r_rbc, 3)}) lie at the lower tail, the test is underpowered (`n_Euk=2`) and bacterial ratios span both `< 1` and `> 1` (`{_fmt(bact_lo, 3)}`–`{_fmt(bact_hi, 3)}`), so domain-level generalization remains tentative.",
        "",
        "| Model | Domain | Conv. [95% Wilson CI] | Paired n | Effort Ratio (GE2/Top) [95% Boot CI] | Wilcoxon p (BH q) | r_rb | FDR<0.05 |",
        "|---|---|---:|---:|---:|---:|---:|:---:|",
    ])
    for sp in csd["species"]:
        c = sp["convergence_all"]
        pr = sp["effort_ratio_matched_paired"]
        wt = sp["effort_wilcoxon_paired"]
        sig = "Yes" if wt["significant_fdr05"] else "No"
        lines.append(
            f"| `{sp['model_id']}` | {sp['domain']} | {100*c['rate']:.1f}% [{100*c['ci_low']:.1f}%, {100*c['ci_high']:.1f}%] | "
            f"{sp['n_matched_both_converged']} | {_fmt(pr['ratio'], 3)} [{_fmt(pr['ci_low'], 3)}, {_fmt(pr['ci_high'], 3)}] | "
            f"{_fmt_p(wt['p_value'])} ({_fmt_p(wt['q_value_bh'])}) | {_fmt(wt['rank_biserial'], 3)} | {sig} |"
        )
    lines.append("")

    # Section 4: COBRA-k
    ck = summary["cobrak"]
    ich, ec = ck["ich360"], ck["e_coli_core_threeway"]
    nr = ich["nlp_vs_lp_mean_ratio"]
    lines.extend([
        "## 4. Steady-State vs Dynamic Comparison (`COBRA-k` and `FEC-MPC`)",
        "",
        f"- **`iCH360` (`phase3_cobrak_ich360.csv`, n={ich['n_rows']})**: `{ich['n_nlp_optimal']}/{ich['n_rows']}` `optimal_kappa_gamma`. NLP/LP mean biomass ratio = **{_fmt(nr['ratio'], 4)}** (95% paired bootstrap CI [{_fmt(nr['ci_low'], 4)}, {_fmt(nr['ci_high'], 4)}], change **{_fmt(nr['pct_change'], 2)}%**; Wilcoxon `p = {_fmt_p(ich['nlp_vs_lp_wilcoxon']['p_value'])}`, `r_rb = {_fmt(ich['nlp_vs_lp_wilcoxon']['rank_biserial'], 3)}`). FEC convergence = **{100*ich['fec_convergence']['rate']:.2f}%** (95% Wilson CI [{100*ich['fec_convergence']['ci_low']:.2f}%, {100*ich['fec_convergence']['ci_high']:.2f}%]). Low vs high O2 (`<=12` vs `>12`) FEC effort ratio = **{_fmt(ich['fec_effort_low_vs_high_o2_ratio']['ratio'], 2)}x** (MWU `p = {_fmt_p(ich['fec_effort_low_vs_high_o2_mwu']['p_value'])}`, Cliff's delta = `{_fmt(ich['fec_effort_low_vs_high_o2_mwu']['cliffs_delta'], 3)}`).",
        f"- **`e_coli_core` (`phase3_cobrak_threeway.csv`, n={ec['n_rows']})**: `{ec.get('n_nlp_optimal', 0)}/{ec['n_rows']}` `optimal_kappa_gamma` (`{ec['n_nlp_failed_lp_fallback']}/{ec['n_rows']}` LP fallback; `max|LP - pFBA| = {ec['max_abs_lp_minus_pfba']:.2e}`). FEC convergence = **{100*ec['fec_convergence']['rate']:.2f}%** (95% Wilson CI [{100*ec['fec_convergence']['ci_low']:.2f}%, {100*ec['fec_convergence']['ci_high']:.2f}%]). Low vs high O2 FEC effort ratio = **{_fmt(ec['fec_effort_low_vs_high_o2_ratio']['ratio'], 2)}x** (MWU `p = {_fmt_p(ec['fec_effort_low_vs_high_o2_mwu']['p_value'])}`, Cliff's delta = `{_fmt(ec['fec_effort_low_vs_high_o2_mwu']['cliffs_delta'], 3)}`).",
        "",
        f"## 5. Scalability Power-Law Sensitivity (`phase3_scalability.csv`, n={summary['scalability']['n_rows']})",
        "",
        "| Method | Subset (vs `nv`) | n | Exponent `b` | R^2 | 95% Student-t CI | 95% Boot CI | LOO Range |",
        "|---|---|---:|---:|---:|---|---|---|",
    ])
    for meth, subs in summary["scalability"]["step_ms_vs_nv"].items():
        for sub_name, fit in subs.items():
            lines.append(
                f"| `{meth}` | `{sub_name}` | {fit['n']} | {_fmt(fit['exponent'], 3)} | {_fmt(fit['r_squared'], 3)} | "
                f"[{_fmt(fit['ci_low_t'], 2)}, {_fmt(fit['ci_high_t'], 2)}] | "
                f"[{_fmt(fit['ci_low_boot'], 2)}, {_fmt(fit['ci_high_boot'], 2)}] | "
                f"[{_fmt(fit['loo_exponent_min'], 2)}, {_fmt(fit['loo_exponent_max'], 2)}] |"
            )
    ie_nz = summary["scalability"]["step_ms_vs_nz_qp"].get("implicit_euler", {}).get("converged_only", {})
    lines.extend([
        "",
        f"Note: Rich-medium models (`nv >= 485`) use a shorter MPC horizon (`N = 3`, `dt = 0.1`, `T = 0.3`) than standard-medium models (`N = 5`, `dt = 0.05`, `T = 0.25`), which confounds `avg_step_ms` vs `nv`. Fitting against the QP decision dimension `nz_qp` resolves this confounding (`R^2 = {_fmt(ie_nz.get('r_squared'), 3)}` on converged `implicit_euler`, `b = {_fmt(ie_nz.get('exponent'), 3)}`, near-linear `O(nz_qp)` scaling):",
        "",
        "| Metric | Method | Subset | n | Exponent `b` | R^2 | 95% Student-t CI | LOO Range |",
        "|---|---|---|---:|---:|---:|---|---|",
    ])
    for metric_key, metric_label in [("step_ms_vs_nz_qp", "avg_step_ms vs nz_qp"), ("peak_ram_mb_vs_nv", "peak_ram_mb vs nv")]:
        for meth, subs in summary["scalability"][metric_key].items():
            for sub_name in ("all_rows", "converged_only", "converged_standard_medium"):
                if sub_name in subs:
                    fit = subs[sub_name]
                    lines.append(
                        f"| {metric_label} | `{meth}` | `{sub_name}` | {fit['n']} | {_fmt(fit['exponent'], 3)} | {_fmt(fit['r_squared'], 3)} | "
                        f"[{_fmt(fit['ci_low_t'], 2)}, {_fmt(fit['ci_high_t'], 2)}] | "
                        f"[{_fmt(fit['loo_exponent_min'], 2)}, {_fmt(fit['loo_exponent_max'], 2)}] |"
                    )
    lines.append("")
    return "\n".join(lines)


def render_markdown_zh(summary: dict[str, Any]) -> str:
    """Render concise publication-grade Simplified Chinese statistical analysis report."""
    inv = summary["inventory"]
    domain_zh = {"Bacteria": "细菌", "Eukaryota": "真核生物", "Archaea": "古菌"}
    lines: list[str] = [
        "# OpenFEC-Bench 统计严谨性分析（`results/phase3/`）",
        "",
        "**Language / 语言**: [English](STATISTICAL_ANALYSIS.md) | **简体中文**",
        "",
        "> **统计方法**：本报告基于 `v0.2.0` 重新生成的 `results/phase3/` CSV 数据（采用对数空间 ODE 积分 `ode_space='log'`，并应用了修复后的 `-diag(bc)` Jacobian 矩阵与 MPC 预测时域索引、经 NADH 异构体修正的 CatPred 输入以及 `e_coli_core` 真实非线性 IPOPT NLP 求解结果），以固定随机种子确定性计算得到（`seed=42`、`n_boot=10,000`、95% Wilson 置信区间、配对 Wilcoxon 符号秩检验 / Mann-Whitney U 检验、Cliff's delta 效应量与秩双列相关效应量（`r_rb`），以及 Benjamini-Hochberg 错误发现率（FDR）校正）。",
        "",
        "## 1. 基准运行样本清单与重复计数审计",
        "",
        f"- 去重后的 Phase 3 参数扫描样本数：**{inv['unique_phase3_sweep_rows']:,}**（`phase3_scalability.csv` 另含 {inv['scalability_rows']} 条可扩展性计时记录）。",
        f"- Track 2 五种动力学来源对比 Pareto 样本数：**{inv['track2_fiveway_rows']:,}** -> 去重后基准运行总样本数：**{inv['total_unique_benchmark_runs']:,}**。",
        f"- 重复计数审计：`phase3_cobrak_threeway.csv`（{inv['cobrak_threeway_overlap_rows']} 行）同时计入了 `phase3_summary.json` 与 `phase3_stage2_summary.json`；若将两份汇总 JSON 的总数直接相加，会导致这 {inv['cobrak_threeway_overlap_rows']} 行被重复统计。",
        "",
        "## 2. 五种动力学来源对比敏感性分析（`phase3_fiveway_closedloop.csv`，n=1,175）",
        "",
        "由于 `phase3_fiveway_closedloop.csv` 合并了两个控制代价相差约 30 倍的代谢网络（`e_coli_core`：确定性模式每组 n=15、UQ 样本 n=750；`iML1515`：确定性模式每组 n=10、UQ 样本 n=300），下文同时给出**合并样本（`pooled`）**与**按模型分层**的统计结果（仅纳入收敛样本；全样本统计量详见 `results/phase3/statistical_rigor_summary.json`）。各确定性动力学来源之间的统计检验均基于相同 `(model, R_scale)` 网格下的**同网格配对收敛样本**。",
        "",
    ]

    for stratum in ("pooled", "e_coli_core", "iML1515"):
        st = summary["fiveway_kinetics"]["strata"][stratum]["converged_only"]
        lines.append(f"### 2.{('pooled','e_coli_core','iML1515').index(stratum)+1} 分层：`{stratum}`（仅收敛样本）")
        lines.append("")
        lines.append("| 动力学来源 | 收敛数 / 总数 | 收敛率 [95% Wilson CI] | 控制代价中位数 [95% Boot CI] | ATP 跌落幅度中位数 [95% Boot CI] |")
        lines.append("|---|---:|---:|---:|---:|")
        for src, sdata in st["summaries"].items():
            c = sdata["convergence"]
            ef = sdata["control_effort"]
            un = sdata["atp_undershoot"]
            lines.append(
                f"| `{src}` | {c['k']}/{c['n']} | {100*c['rate']:.1f}% [{100*c['ci_low']:.1f}%, {100*c['ci_high']:.1f}%] | "
                f"{_fmt(ef['estimate'])} [{_fmt(ef['ci_low'])}, {_fmt(ef['ci_high'])}] | "
                f"{_fmt(un['estimate'])} [{_fmt(un['ci_low'])}, {_fmt(un['ci_high'])}] |"
            )
        lines.append("")
        lines.append("| 对比组（基准：`ich360_exp_ref`） | 检验方法 | 控制代价比值 [95% Boot CI] | 控制代价 p 值（BH q 值） | 效应量（`r_rb` / Cliff's delta） | FDR < 0.05 |")
        lines.append("|---|---|---:|---:|---:|:---:|")
        for comp in st["comparisons_vs_ref"]:
            et = comp["control_effort_test"]
            er = comp["control_effort_ratio"]
            eff_sz = et.get("rank_biserial", et.get("cliffs_delta"))
            sig = "是" if et["significant_fdr05"] else "否"
            lines.append(
                f"| `{comp['source']}` | {comp['test_type']} | "
                f"{_fmt(er['ratio'], 3)} [{_fmt(er['ci_low'], 3)}, {_fmt(er['ci_high'], 3)}] | "
                f"{_fmt_p(et['p_value'])} ({_fmt_p(et['q_value_bh'])}) | {_fmt(eff_sz, 3)} | {sig} |"
            )
        lines.append("")

    csd = summary["cross_species_dual"]
    oc = csd["overall_convergence"]
    by_id = {sp["model_id"]: sp for sp in csd["species"]}
    r_imm = by_id.get("iMM904", {}).get("effort_ratio_matched_paired", {}).get("ratio")
    r_rbc = by_id.get("iAB_RBC_283", {}).get("effort_ratio_matched_paired", {}).get("ratio")
    bact_vals = [
        sp["effort_ratio_matched_paired"]["ratio"]
        for sp in csd["species"]
        if sp["domain"] == "Bacteria" and np.isfinite(sp["effort_ratio_matched_paired"]["ratio"])
    ]
    bact_lo, bact_hi = (min(bact_vals), max(bact_vals)) if bact_vals else (float("nan"), float("nan"))
    lines.extend([
        f"## 3. 14 物种双轨基准评测（`phase3_cross_species_dual.csv`，n={csd['n_total']:,}）",
        "",
        f"- 总体收敛率：**{100*oc['rate']:.2f}%**（{oc['k']}/{oc['n']}，95% Wilson CI：[{100*oc['ci_low']:.2f}%, {100*oc['ci_high']:.2f}%]）。",
        f"- 跨生物域（真核生物 vs 细菌）物种级控制代价比值的 Mann-Whitney U 检验（`n_Euk=2`，可检验细菌数 `n_Bact={len(bact_vals)}`；`iSB619` 因无同网格配对收敛样本而剔除）：`p = {_fmt_p(csd['eukaryota_vs_bacteria_effort_ratio_mwu']['p_value'])}`，Cliff's delta 效应量 = `{_fmt(csd['eukaryota_vs_bacteria_effort_ratio_mwu']['cliffs_delta'], 3)}`。尽管两个真核生物 GEM（`iMM904`：{_fmt(r_imm, 3)}；`iAB_RBC_283`：{_fmt(r_rbc, 3)}）位于分布低端，但受限于真核样本量过小（`n_Euk=2`），统计检验效能不足，且细菌模型的控制代价比值同时跨越 `< 1` 与 `> 1`（`{_fmt(bact_lo, 3)}`–`{_fmt(bact_hi, 3)}`），因此跨生物域（真核 vs 细菌）的普适性差异尚不足以确立。",
        "",
        "| 模型 | 生物域 | 收敛率 [95% Wilson CI] | 配对样本数 n | 控制代价比值（GE2/Top）[95% Boot CI] | Wilcoxon p 值（BH q 值） | `r_rb` | FDR < 0.05 |",
        "|---|---|---:|---:|---:|---:|---:|:---:|",
    ])
    for sp in csd["species"]:
        c = sp["convergence_all"]
        pr = sp["effort_ratio_matched_paired"]
        wt = sp["effort_wilcoxon_paired"]
        sig = "是" if wt["significant_fdr05"] else "否"
        dom_label = domain_zh.get(sp["domain"], sp["domain"])
        lines.append(
            f"| `{sp['model_id']}` | {dom_label} | {100*c['rate']:.1f}% [{100*c['ci_low']:.1f}%, {100*c['ci_high']:.1f}%] | "
            f"{sp['n_matched_both_converged']} | {_fmt(pr['ratio'], 3)} [{_fmt(pr['ci_low'], 3)}, {_fmt(pr['ci_high'], 3)}] | "
            f"{_fmt_p(wt['p_value'])} ({_fmt_p(wt['q_value_bh'])}) | {_fmt(wt['rank_biserial'], 3)} | {sig} |"
        )
    lines.append("")

    ck = summary["cobrak"]
    ich, ec = ck["ich360"], ck["e_coli_core_threeway"]
    nr = ich["nlp_vs_lp_mean_ratio"]
    lines.extend([
        "## 4. 稳态优化与闭环动态控制对比（`COBRA-k` 与 `FEC-MPC`）",
        "",
        f"- **`iCH360`（`phase3_cobrak_ich360.csv`，n={ich['n_rows']}）**：`{ich['n_nlp_optimal']}/{ich['n_rows']}` 例达到 `optimal_kappa_gamma` 最优解。NLP/LP 平均生物量比值 = **{_fmt(nr['ratio'], 4)}**（95% 配对 bootstrap CI：[{_fmt(nr['ci_low'], 4)}, {_fmt(nr['ci_high'], 4)}]，相对变化 **{_fmt(nr['pct_change'], 2)}%**；Wilcoxon `p = {_fmt_p(ich['nlp_vs_lp_wilcoxon']['p_value'])}`，秩双列相关效应量 `r_rb = {_fmt(ich['nlp_vs_lp_wilcoxon']['rank_biserial'], 3)}`）。FEC 闭环收敛率 = **{100*ich['fec_convergence']['rate']:.2f}%**（95% Wilson CI：[{100*ich['fec_convergence']['ci_low']:.2f}%, {100*ich['fec_convergence']['ci_high']:.2f}%]）。低氧与高氧工况（`<=12` vs `>12`）下的 FEC 控制代价比值 = **{_fmt(ich['fec_effort_low_vs_high_o2_ratio']['ratio'], 2)}x**（Mann-Whitney U `p = {_fmt_p(ich['fec_effort_low_vs_high_o2_mwu']['p_value'])}`，Cliff's delta 效应量 = `{_fmt(ich['fec_effort_low_vs_high_o2_mwu']['cliffs_delta'], 3)}`）。",
        f"- **`e_coli_core`（`phase3_cobrak_threeway.csv`，n={ec['n_rows']}）**：`{ec.get('n_nlp_optimal', 0)}/{ec['n_rows']}` 例达到 `optimal_kappa_gamma` 最优解（`{ec['n_nlp_failed_lp_fallback']}/{ec['n_rows']}` 例回退至 LP；`max|LP - pFBA| = {ec['max_abs_lp_minus_pfba']:.2e}`）。FEC 闭环收敛率 = **{100*ec['fec_convergence']['rate']:.2f}%**（95% Wilson CI：[{100*ec['fec_convergence']['ci_low']:.2f}%, {100*ec['fec_convergence']['ci_high']:.2f}%]）。低氧与高氧工况下的 FEC 控制代价比值 = **{_fmt(ec['fec_effort_low_vs_high_o2_ratio']['ratio'], 2)}x**（Mann-Whitney U `p = {_fmt_p(ec['fec_effort_low_vs_high_o2_mwu']['p_value'])}`，Cliff's delta 效应量 = `{_fmt(ec['fec_effort_low_vs_high_o2_mwu']['cliffs_delta'], 3)}`）。",
        "",
        f"## 5. 可扩展性幂律标度敏感性分析（`phase3_scalability.csv`，n={summary['scalability']['n_rows']}）",
        "",
        "| 离散化方法 | 拟合子集（自变量 `nv`） | n | 标度指数 `b` | R^2 | 95% Student-t CI | 95% Boot CI | 留一法（LOO）范围 |",
        "|---|---|---:|---:|---:|---|---|---|",
    ])
    for meth, subs in summary["scalability"]["step_ms_vs_nv"].items():
        for sub_name, fit in subs.items():
            lines.append(
                f"| `{meth}` | `{sub_name}` | {fit['n']} | {_fmt(fit['exponent'], 3)} | {_fmt(fit['r_squared'], 3)} | "
                f"[{_fmt(fit['ci_low_t'], 2)}, {_fmt(fit['ci_high_t'], 2)}] | "
                f"[{_fmt(fit['ci_low_boot'], 2)}, {_fmt(fit['ci_high_boot'], 2)}] | "
                f"[{_fmt(fit['loo_exponent_min'], 2)}, {_fmt(fit['loo_exponent_max'], 2)}] |"
            )
    ie_nz = summary["scalability"]["step_ms_vs_nz_qp"].get("implicit_euler", {}).get("converged_only", {})
    lines.extend([
        "",
        f"注：富营养培养基模型（`nv >= 485`）采用的 MPC 预测时域（`N = 3`、`dt = 0.1`、`T = 0.3`）短于标准培养基模型（`N = 5`、`dt = 0.05`、`T = 0.25`），这会干扰 `avg_step_ms` 随反应数 `nv` 变化的标度拟合。改用 QP 决策变量维度 `nz_qp` 作为自变量进行拟合可消除这一混杂因素（在收敛的 `implicit_euler` 子集上 `R^2 = {_fmt(ie_nz.get('r_squared'), 3)}`，`b = {_fmt(ie_nz.get('exponent'), 3)}`，呈近似线性 `O(nz_qp)` 标度）：",
        "",
        "| 拟合指标 | 离散化方法 | 拟合子集 | n | 标度指数 `b` | R^2 | 95% Student-t CI | 留一法（LOO）范围 |",
        "|---|---|---|---:|---:|---:|---|---|",
    ])
    for metric_key, metric_label in [("step_ms_vs_nz_qp", "avg_step_ms vs nz_qp"), ("peak_ram_mb_vs_nv", "peak_ram_mb vs nv")]:
        for meth, subs in summary["scalability"][metric_key].items():
            for sub_name in ("all_rows", "converged_only", "converged_standard_medium"):
                if sub_name in subs:
                    fit = subs[sub_name]
                    lines.append(
                        f"| {metric_label} | `{meth}` | `{sub_name}` | {fit['n']} | {_fmt(fit['exponent'], 3)} | {_fmt(fit['r_squared'], 3)} | "
                        f"[{_fmt(fit['ci_low_t'], 2)}, {_fmt(fit['ci_high_t'], 2)}] | "
                        f"[{_fmt(fit['loo_exponent_min'], 2)}, {_fmt(fit['loo_exponent_max'], 2)}] |"
                    )
    lines.append("")
    return "\n".join(lines)


def main() -> None:
    parser = argparse.ArgumentParser(description="Compute Phase 3 statistical rigor summary and report.")
    parser.add_argument("--phase3-dir", type=Path, default=ROOT / "results" / "phase3")
    parser.add_argument(
        "--json-out",
        type=Path,
        default=None,
        help="Output JSON path (default: <phase3-dir>/statistical_rigor_summary.json).",
    )
    parser.add_argument("--md-out", type=Path, default=ROOT / "docs" / "STATISTICAL_ANALYSIS.md")
    parser.add_argument("--md-zh-out", type=Path, default=ROOT / "docs" / "STATISTICAL_ANALYSIS.zh-CN.md")
    parser.add_argument("--n-boot", type=int, default=10000)
    parser.add_argument("--seed", type=int, default=42)
    args = parser.parse_args()

    p3 = args.phase3_dir
    json_out = args.json_out if args.json_out is not None else (p3 / "statistical_rigor_summary.json")
    df_fw = pd.read_csv(p3 / "phase3_fiveway_closedloop.csv")
    df_csd = pd.read_csv(p3 / "phase3_cross_species_dual.csv")
    df_ich = pd.read_csv(p3 / "phase3_cobrak_ich360.csv")
    df_ec = pd.read_csv(p3 / "phase3_cobrak_threeway.csv")
    df_sc = pd.read_csv(p3 / "phase3_scalability.csv")

    summary = {
        "config": {"n_boot": args.n_boot, "seed": args.seed, "alpha": 0.05},
        "inventory": audit_inventory(p3),
        "fiveway_kinetics": analyze_fiveway(df_fw, n_boot=args.n_boot, seed=args.seed),
        "cross_species_dual": analyze_cross_species_dual(df_csd, n_boot=args.n_boot, seed=args.seed),
        "cobrak": analyze_cobrak(df_ich, df_ec, n_boot=args.n_boot, seed=args.seed),
        "scalability": analyze_scalability(df_sc, seed=args.seed),
    }

    json_out.parent.mkdir(parents=True, exist_ok=True)
    json_out.write_text(json.dumps(_sanitize_json(summary), indent=2) + "\n", encoding="utf-8")
    args.md_out.parent.mkdir(parents=True, exist_ok=True)
    args.md_out.write_text(render_markdown(summary), encoding="utf-8")
    args.md_zh_out.parent.mkdir(parents=True, exist_ok=True)
    args.md_zh_out.write_text(render_markdown_zh(summary), encoding="utf-8")
    print(f"Wrote {json_out}, {args.md_out}, and {args.md_zh_out}")


if __name__ == "__main__":
    main()
