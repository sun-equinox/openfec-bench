"""Build deterministic offline COBRA-k thermodynamic and FVA inputs for e_coli_core.

Generates:
  - data/external/ecoli_core_drg0.json
  - data/external/ecoli_core_variability_dict.json
  - data/external/ecoli_core_cobrak_meta.json
"""

from __future__ import annotations

import os

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_v, "1")

import argparse
import json
import math
import sys
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from cobra.flux_analysis import flux_variability_analysis
from scipy.optimize import linprog

ROOT = Path(__file__).resolve().parent.parent
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from openfec.cobra_adapter import load_cobra_model
from openfec.cobrak_bridge import _load_ecoli_enzyme_params, _solve_ec_lp_scipy

DRG0_CSV = ROOT / "data" / "cache" / "external" / "drg0_prime_mean.csv"
ICH360_COBRAK_JSON = ROOT / "data" / "external" / "ich360_cobrak_model.json"
OUT_DIR = ROOT / "data" / "external"

# Reference generous uptake envelope covering all sweep operating points (o2<=22, glc<=10, e_pool<=0.40)
REF_O2_CAP = 30.0
REF_GLC_CAP = 15.0
REF_E_POOL_G_GDW = 0.50

KINETIC_IGNORED_METABOLITES = sorted(
    {"h2o_c", "h2o_e", "h_c", "h_e", "co2_c", "co2_e", "pi_c", "pi_e"}
)
FIXED_ACTIVITY_METS = frozenset({"h_c", "h2o_c", "h_e", "h2o_e"})
LOG_CONC_MIN = math.log(1e-6)
LOG_CONC_MAX_CYTO = math.log(0.1)
LOG_CONC_MAX_EXTRA = math.log(0.2)


def _norm_stoich_p_to_e(stoich: dict[str, float]) -> dict[str, float]:
    out: dict[str, float] = {}
    for mid, coeff in stoich.items():
        nk = f"{mid[:-2]}_e" if mid.endswith("_p") else mid
        out[nk] = out.get(nk, 0.0) + float(coeff)
    return {k: v for k, v in out.items() if abs(v) > 1e-12}


def _match_scalar_multiple(
    target: dict[str, float], ref: dict[str, float], tol: float = 1e-9
) -> float | None:
    if set(target.keys()) != set(ref.keys()) or not target:
        return None
    ratios = [target[k] / ref[k] for k in target]
    scale = ratios[0]
    if abs(scale) <= tol:
        return None
    if all(abs(r - scale) <= tol * max(1.0, abs(scale)) for r in ratios):
        return float(scale)
    return None


def _build_conc_ranges(model: Any) -> dict[str, list[float]]:
    ranges: dict[str, list[float]] = {}
    for met in sorted(model.metabolites, key=lambda x: x.id):
        if met.id in FIXED_ACTIVITY_METS:
            ranges[met.id] = [0.0, 0.0]
        elif met.id.endswith("_e"):
            ranges[met.id] = [LOG_CONC_MIN, LOG_CONC_MAX_EXTRA]
        else:
            ranges[met.id] = [LOG_CONC_MIN, LOG_CONC_MAX_CYTO]
    return ranges


def _map_ecoli_core_dg0(
    model: Any, drg0_csv: Path, ich360_json: Path
) -> tuple[dict[str, float], dict[str, dict[str, Any]], float, float]:
    drg_df = pd.read_csv(drg0_csv, index_col=0)
    drg_csv_map = {str(k): float(v) for k, v in drg_df.iloc[:, 0].dropna().items()}
    ich = json.loads(ich360_json.read_text(encoding="utf-8"))
    r_const = float(ich["R"])
    t_kelvin = float(ich["T"])

    ich_fw_rxns: list[tuple[str, float, dict[str, float]]] = []
    ich_norm_index: dict[tuple[tuple[str, float], ...], tuple[str, float]] = {}
    for k, rdata in sorted(ich["reactions"].items()):
        if rdata.get("dG0") is None or k.endswith("_bw"):
            continue
        base = k[:-3] if k.endswith("_fw") else k
        st_norm = _norm_stoich_p_to_e(rdata["stoichiometries"])
        if not st_norm:
            continue
        dg_val = float(rdata["dG0"])
        ich_fw_rxns.append((base, dg_val, st_norm))
        key = tuple(sorted(st_norm.items()))
        ich_norm_index.setdefault(key, (base, dg_val))

    dg0_base: dict[str, float] = {}
    prov: dict[str, dict[str, Any]] = {}
    for rxn in sorted(model.reactions, key=lambda x: x.id):
        rid = rxn.id
        if rid.startswith("EX_") or rid == "Biomass_Ecoli_core":
            continue
        st_ec = {m.id: float(c) for m, c in rxn.metabolites.items()}
        if rid in drg_csv_map:
            dg_val = drg_csv_map[rid]
            ich_entry = ich["reactions"].get(f"{rid}_fw")
            if ich_entry is not None:
                st_ich = {mk: float(mv) for mk, mv in ich_entry["stoichiometries"].items()}
                if st_ec != st_ich:
                    raise ValueError(f"Stoichiometry mismatch for direct ID match {rid}")
            dg0_base[rid] = dg_val
            prov[rid] = {"source": "exact_bigg_id", "matched_id": rid, "scale": 1.0}
            continue

        key_pos = tuple(sorted(st_ec.items()))
        key_neg = tuple(sorted((k, -v) for k, v in st_ec.items()))
        if key_pos in ich_norm_index:
            m_id, m_dg = ich_norm_index[key_pos]
            dg0_base[rid] = m_dg
            prov[rid] = {"source": "exact_stoich_p_to_e", "matched_id": m_id, "scale": 1.0}
            continue
        if key_neg in ich_norm_index:
            m_id, m_dg = ich_norm_index[key_neg]
            dg0_base[rid] = -m_dg
            prov[rid] = {"source": "exact_stoich_p_to_e", "matched_id": m_id, "scale": -1.0}
            continue

        for m_id, m_dg, st_ref in ich_fw_rxns:
            scale = _match_scalar_multiple(st_ec, st_ref)
            if scale is not None:
                dg0_base[rid] = scale * m_dg
                prov[rid] = {"source": "exact_scalar_multiple", "matched_id": m_id, "scale": scale}
                break

    return dg0_base, prov, r_const, t_kelvin


def _verify_mdf_grid(
    model: Any,
    dg0_base: dict[str, float],
    conc_ranges: dict[str, list[float]],
    rt_val: float,
    per_rxn: dict[str, dict[str, float]],
) -> dict[str, Any]:
    mets = list(model.metabolites)
    met_idx = {m.id: i for i, m in enumerate(mets)}
    n_m = len(mets)
    x_bounds = [(conc_ranges[m.id][0], conc_ranges[m.id][1]) for m in mets]
    mdfs: list[float] = []
    n_active_thermo: list[int] = []
    for o2 in (4.0, 8.0, 12.0, 16.0, 20.0, 22.0):
        for sh in (0.2, 0.6, 1.0, 1.4, 1.8):
            m = model.copy()
            m.reactions.EX_o2_e.lower_bound = -o2
            m.reactions.EX_glc__D_e.lower_bound = -10.0
            m.reactions.ATPM.lower_bound = 8.39 * (1.0 + sh)
            sol = _solve_ec_lp_scipy(m, per_rxn, e_pool_g_gdw=0.25)
            if sol["status"] != "optimal":
                continue
            a_rows: list[np.ndarray] = []
            b_vals: list[float] = []
            for r in m.reactions:
                v = sol["fluxes"].get(r.id, 0.0)
                if abs(v) <= 1e-7 or r.id not in dg0_base:
                    continue
                sgn = 1.0 if v > 0.0 else -1.0
                row = np.zeros(n_m + 1, dtype=float)
                for met, coeff in r.metabolites.items():
                    row[met_idx[met.id]] = sgn * rt_val * float(coeff)
                row[n_m] = 1.0
                a_rows.append(row)
                b_vals.append(-sgn * dg0_base[r.id])
            c_obj = np.zeros(n_m + 1, dtype=float)
            c_obj[n_m] = -1.0
            res = linprog(
                c_obj,
                A_ub=np.asarray(a_rows),
                b_ub=np.asarray(b_vals),
                bounds=x_bounds + [(-100.0, 100.0)],
                method="highs",
            )
            if not res.success or float(res.x[n_m]) <= 0.0:
                raise RuntimeError(f"MDF infeasible at o2={o2}, shock={sh}")
            mdfs.append(float(res.x[n_m]))
            n_active_thermo.append(len(a_rows))
    return {
        "n_grid_points_verified": len(mdfs),
        "min_mdf_kJ_mol": min(mdfs),
        "max_mdf_kJ_mol": max(mdfs),
        "min_active_thermo_rxns": min(n_active_thermo),
        "max_active_thermo_rxns": max(n_active_thermo),
    }


def build_ecoli_core_cobrak_inputs(
    *,
    out_dir: Path = OUT_DIR,
    drg0_csv: Path = DRG0_CSV,
    ich360_json: Path = ICH360_COBRAK_JSON,
    kinetics_csv: Path | None = None,
) -> dict[str, Any]:
    out_dir.mkdir(parents=True, exist_ok=True)
    model = load_cobra_model("textbook")
    conc_ranges = _build_conc_ranges(model)
    dg0_base, prov, r_const, t_kelvin = _map_ecoli_core_dg0(model, drg0_csv, ich360_json)
    rt_val = r_const * t_kelvin
    per_rxn, fec_rows = _load_ecoli_enzyme_params(kinetics_csv)
    km_by_rxn: dict[str, dict[str, float]] = {}
    for row in fec_rows:
        km_by_rxn.setdefault(row["reaction_id"], {})[row["substrate_id"]] = float(row["km_mM"]) * 1e-3

    # FVA under generous uptake bounds covering the full benchmark grid
    m_fva = model.copy()
    m_fva.reactions.EX_o2_e.lower_bound = -REF_O2_CAP
    m_fva.reactions.EX_glc__D_e.lower_bound = -REF_GLC_CAP
    m_fva.reactions.ATPM.lower_bound = 0.0
    fva = flux_variability_analysis(m_fva, fraction_of_optimum=0.0, processes=1)

    dg0_split: dict[str, float] = {}
    dg0_unc_split: dict[str, None] = {}
    va_dict: dict[str, list[float]] = {}
    ignored = set(KINETIC_IGNORED_METABOLITES)

    for rxn in sorted(model.reactions, key=lambda x: x.id):
        rid = rxn.id
        lb, ub = float(m_fva.reactions.get_by_id(rid).lower_bound), float(m_fva.reactions.get_by_id(rid).upper_bound)
        f_lo, f_hi = float(fva.loc[rid, "minimum"]), float(fva.loc[rid, "maximum"])
        stoich_fwd = {m.id: float(c) for m, c in rxn.metabolites.items()}
        ep = per_rxn.get(rid)
        raw_kms = km_by_rxn.get(rid, {})
        enz_cap = (REF_E_POOL_G_GDW * ep["kcat_h1"] / ep["mw_kda"]) if ep is not None else float("inf")

        splits: list[tuple[str, dict[str, float], float, float, float, float, float | None]] = []
        if ub > 0.0 or lb >= 0.0:
            r_min, r_max = max(0.0, lb), max(0.0, ub)
            v_lo = max(r_min, max(0.0, f_lo))
            v_hi = min(r_max, max(0.0, f_hi), enz_cap)
            if v_lo > v_hi:
                v_lo, v_hi = r_min, min(r_max, enz_cap)
            dg = dg0_base[rid] if rid in dg0_base else None
            splits.append((f"{rid}_fw", stoich_fwd, v_lo, v_hi, r_min, r_max, dg))
        if lb < 0.0:
            r_min, r_max = max(0.0, -ub), max(0.0, -lb)
            v_lo = max(r_min, max(0.0, -f_hi))
            v_hi = min(r_max, max(0.0, -f_lo), enz_cap)
            if v_lo > v_hi:
                v_lo, v_hi = r_min, min(r_max, enz_cap)
            dg = -dg0_base[rid] if rid in dg0_base else None
            splits.append((f"{rid}_bw", {k: -v for k, v in stoich_fwd.items()}, v_lo, v_hi, r_min, r_max, dg))

        for s_id, st, v_lo, v_hi, _r_min, _r_max, dg in splits:
            va_dict[s_id] = [float(v_lo), float(v_hi)]
            if dg is not None:
                dg0_split[s_id] = float(dg)
                dg0_unc_split[s_id] = None
                s_min, s_max = 0.0, 0.0
                for mid, coeff in st.items():
                    xlo, xhi = conc_ranges[mid]
                    if coeff > 0.0:
                        s_min += coeff * xlo
                        s_max += coeff * xhi
                    else:
                        s_min += coeff * xhi
                        s_max += coeff * xlo
                va_dict[f"f_var_{s_id}"] = [float(-dg - rt_val * s_max), float(-dg - rt_val * s_min)]
            if ep is not None:
                eid = f"E_{rid}"
                va_dict[f"enzyme_{eid}_of_{s_id}"] = [0.0, float(REF_E_POOL_G_GDW / ep["mw_kda"])]
                ks_lo, ks_hi, has_ks = 0.0, 0.0, False
                for mid, coeff in st.items():
                    if coeff >= 0.0 or mid in ignored or mid not in raw_kms:
                        continue
                    xlo, xhi = conc_ranges[mid]
                    ln_km = math.log(raw_kms[mid])
                    ks_lo += abs(coeff) * (xlo - ln_km)
                    ks_hi += abs(coeff) * (xhi - ln_km)
                    has_ks = True
                if has_ks:
                    va_dict[f"kappa_substrates_{s_id}"] = [float(ks_lo), float(ks_hi)]

    for mid, bounds in conc_ranges.items():
        va_dict[f"x_{mid}"] = [float(bounds[0]), float(bounds[1])]

    mdf_stats = _verify_mdf_grid(model, dg0_base, conc_ranges, rt_val, per_rxn)
    src_counts: dict[str, int] = {}
    for p in prov.values():
        src_counts[p["source"]] = src_counts.get(p["source"], 0) + 1
    n_non_ex = sum(1 for r in model.reactions if not r.id.startswith("EX_") and r.id != "Biomass_Ecoli_core")
    coverage = {
        "total_reactions": len(model.reactions),
        "non_exchange_non_biomass": n_non_ex,
        "mapped_base_reactions": len(dg0_base),
        "mapped_split_reactions": len(dg0_split),
        "exact_bigg_id": src_counts.get("exact_bigg_id", 0),
        "exact_stoich_p_to_e": src_counts.get("exact_stoich_p_to_e", 0),
        "exact_scalar_multiple": src_counts.get("exact_scalar_multiple", 0),
        "coverage_frac_total": round(len(dg0_base) / len(model.reactions), 4),
        "coverage_frac_metabolic": round(len(dg0_base) / max(n_non_ex, 1), 4),
    }

    drg0_payload = {
        "model_id": "e_coli_core",
        "units": {"dG0": "kJ/mol", "R": "kJ/(mol*K)", "T": "K", "conc": "ln(M)", "k_cat": "h^-1", "k_ms": "M", "mw": "kDa"},
        "R": r_const,
        "T": t_kelvin,
        "fwd_suffix": "_fw",
        "rev_suffix": "_bw",
        "kinetic_ignored_metabolites": KINETIC_IGNORED_METABOLITES,
        "conc_ranges": conc_ranges,
        "dG0_by_base_rxn": {k: dg0_base[k] for k in sorted(dg0_base)},
        "dG0_by_split_rxn": {k: dg0_split[k] for k in sorted(dg0_split)},
        "dG0_uncertainty_by_split_rxn": {k: dg0_unc_split[k] for k in sorted(dg0_unc_split)},
        "provenance": {k: prov[k] for k in sorted(prov)},
        "coverage": coverage,
    }
    va_sorted = {k: va_dict[k] for k in sorted(va_dict)}
    meta_payload = {
        "model_id": "e_coli_core",
        "ref_o2_cap": REF_O2_CAP,
        "ref_glc_cap": REF_GLC_CAP,
        "ref_e_pool_g_gdw": REF_E_POOL_G_GDW,
        "R": r_const,
        "T": t_kelvin,
        "coverage": coverage,
        "mdf_verification": mdf_stats,
        "variability_dict_counts": {
            "total_keys": len(va_sorted),
            "reactions": sum(1 for k in va_sorted if k.endswith(("_fw", "_bw")) and not k.startswith(("f_var_", "enzyme_", "kappa_"))),
            "metabolites": sum(1 for k in va_sorted if k.startswith("x_")),
            "f_var": sum(1 for k in va_sorted if k.startswith("f_var_")),
            "enzymes": sum(1 for k in va_sorted if k.startswith("enzyme_")),
            "kappa_substrates": sum(1 for k in va_sorted if k.startswith("kappa_substrates_")),
            "kappa_products": sum(1 for k in va_sorted if k.startswith("kappa_products_")),
        },
    }

    (out_dir / "ecoli_core_drg0.json").write_text(json.dumps(drg0_payload, indent=2) + "\n", encoding="utf-8")
    (out_dir / "ecoli_core_variability_dict.json").write_text(json.dumps(va_sorted, indent=2) + "\n", encoding="utf-8")
    (out_dir / "ecoli_core_cobrak_meta.json").write_text(json.dumps(meta_payload, indent=2) + "\n", encoding="utf-8")
    return meta_payload


def main(argv: list[str] | None = None) -> None:
    parser = argparse.ArgumentParser(description="Build e_coli_core COBRA-k dG0 and variability_dict JSONs.")
    parser.add_argument("--out-dir", type=Path, default=OUT_DIR)
    args = parser.parse_args(argv)
    meta = build_ecoli_core_cobrak_inputs(out_dir=args.out_dir.resolve())
    cov = meta["coverage"]
    va = meta["variability_dict_counts"]
    mdf = meta["mdf_verification"]
    print(
        f"[OK] e_coli_core COBRA-k inputs built -> {args.out_dir.resolve()}\n"
        f"     dG0 coverage: {cov['mapped_base_reactions']}/{cov['non_exchange_non_biomass']} metabolic "
        f"({cov['coverage_frac_metabolic']*100:.1f}%), {cov['mapped_base_reactions']}/{cov['total_reactions']} total "
        f"(exact={cov['exact_bigg_id']}, p->e={cov['exact_stoich_p_to_e']}, scalar={cov['exact_scalar_multiple']}), "
        f"split_dG0={cov['mapped_split_reactions']}\n"
        f"     variability_dict: {va['total_keys']} keys (rxns={va['reactions']}, x={va['metabolites']}, "
        f"f_var={va['f_var']}, enz={va['enzymes']}, k_sub={va['kappa_substrates']}, k_prod={va['kappa_products']})\n"
        f"     MDF verified ({mdf['n_grid_points_verified']} grid pts): "
        f"[{mdf['min_mdf_kJ_mol']:.3f}, {mdf['max_mdf_kJ_mol']:.3f}] kJ/mol",
        flush=True,
    )


if __name__ == "__main__":
    main()
