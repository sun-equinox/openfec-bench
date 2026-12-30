"""Normalize cached authoritative external data into compact data/external/ tables."""

from __future__ import annotations

import argparse
import json
import re
import shutil
import sys
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
import scipy.io as sio
from scipy.stats import pearsonr, spearmanr

ROOT = Path(__file__).resolve().parent.parent
try:
    from openfec.cobra_adapter import load_cobra_model
    from openfec.kinetics import michaelis_menten_elasticity
    from track2.ecoli_core_constants import ECOLI_GLUCOSE_CONC_MM
except ImportError:
    if str(ROOT) not in sys.path:
        sys.path.insert(0, str(ROOT))
    from openfec.cobra_adapter import load_cobra_model
    from openfec.kinetics import michaelis_menten_elasticity
    from track2.ecoli_core_constants import ECOLI_GLUCOSE_CONC_MM

CACHE_DIR = ROOT / "data" / "cache" / "external"
PARK_DIR = CACHE_DIR / "species_omics"
GE2_DIR = CACHE_DIR / "gotenzymes2"
MODELS_DIR = ROOT / "data" / "cache" / "models"
MNX_XREF = ROOT / "data" / "cache" / "metanetx" / "chem_xref.tsv"
OUT_DIR = ROOT / "data" / "external"

PARK_MAT_SPECS: tuple[tuple[str, str, str, str], ...] = (
    ("ecoli", "park2016_ecoli_ecoli_integrate.mat", "ecoli_FREN", "Park2016_ecoli"),
    ("yeast", "park2016_scerevisiae_yeast_integrate.mat", "yeast_FREN", "Park2016_yeast"),
    ("mammalian", "park2016_mammalia_mammalia_integrate.mat", "mammalia_FREN", "Park2016_mammalian"),
)
BIGG_TO_KEGG_ORG: dict[str, str] = {
    "e_coli_core": "eco", "iML1515": "eco", "iAB_RBC_283": "hsa", "iIT341": "hpy",
    "iAF692": "mba", "iSB619": "sau", "iNF517": "llm", "iHN637": "clj",
    "iNJ661": "mtu", "iYO844": "bsu", "iMM904": "sce", "STM_v1_0": "stm",
    "iYL1228": "kpn", "iJN1463": "ppu",
}
_COMP_RE = re.compile(r"_[a-z]$")
_BRACKET_COMP_RE = re.compile(r"^(.+?)\[([a-z]+)\]$")


def _strip_dir_suffix(rid: str) -> tuple[str, str]:
    for suf, d in (("_fw", "fw"), ("_rv", "rv"), ("_FWD", "fw"), ("_REV", "rv")):
        if rid.endswith(suf):
            return rid[: -len(suf)], d
    return rid, "fw"


def _load_bigg_id_set() -> set[str]:
    raw = json.loads((CACHE_DIR / "bigg_models_metabolites.json").read_text(encoding="utf-8"))
    return set(raw.keys()) if isinstance(raw, dict) else {r["bigg_id"] for r in raw if "bigg_id" in r}


def _normalize_bigg_id(raw_base: str, bigg_ids: set[str]) -> str:
    if raw_base in bigg_ids:
        return raw_base
    for cand in (re.sub(r"-([A-Za-z0-9]+)$", r"__\1", raw_base), raw_base.replace("-", "__"), raw_base.replace("-", "_")):
        if cand in bigg_ids:
            return cand
    return raw_base


def build_ich360_tables() -> pd.DataFrame:
    shutil.copy2(CACHE_DIR / "Escherichia_coli_iCH360.json", OUT_DIR / "ich360_model.json")
    shutil.copy2(CACHE_DIR / "iCH360_cobrak.json", OUT_DIR / "ich360_cobrak_model.json")
    ck = json.loads((CACHE_DIR / "iCH360_cobrak.json").read_text(encoding="utf-8"))
    drg_df = pd.read_csv(CACHE_DIR / "drg0_prime_mean.csv")
    drg_map = dict(zip(drg_df.iloc[:, 0].astype(str), pd.to_numeric(drg_df.iloc[:, 1], errors="coerce")))
    enz_mw = {eid: float(e["molecular_weight"]) for eid, e in ck["enzymes"].items() if e.get("molecular_weight") is not None}

    rows: list[dict[str, Any]] = []
    for rid, r in ck["reactions"].items():
        erd = r.get("enzyme_reaction_data")
        if not erd:
            continue
        base_rid, direction = _strip_dir_suffix(rid)
        kcat_h1 = erd.get("k_cat")
        kcat_s1 = float(kcat_h1) / 3600.0 if (kcat_h1 is not None and float(kcat_h1) > 0) else np.nan
        mw_vals = [enz_mw[e] for e in (erd.get("identifiers") or []) if e in enz_mw]
        mw_kda = float(np.sum(mw_vals)) if mw_vals else np.nan
        dg0 = r.get("dG0") if r.get("dG0") is not None else drg_map.get(base_rid, np.nan)
        kms, km_refs = erd.get("k_ms") or {}, erd.get("k_m_references") or {}
        if kms:
            for sub_id, km_M in kms.items():
                if km_M is None or float(km_M) <= 0:
                    continue
                rows.append({
                    "reaction_id": rid, "base_reaction_id": base_rid, "direction": direction,
                    "substrate_id": str(sub_id), "kcat_s1": kcat_s1, "km_mM": float(km_M) * 1000.0,
                    "km_has_ref": bool(km_refs.get(sub_id)), "mw_kda": mw_kda,
                    "dG0_kJ_mol": float(dg0) if dg0 is not None else np.nan, "source": "iCH360_COBRAk",
                })
        elif np.isfinite(kcat_s1):
            rows.append({
                "reaction_id": rid, "base_reaction_id": base_rid, "direction": direction,
                "substrate_id": "", "kcat_s1": kcat_s1, "km_mM": np.nan, "km_has_ref": False,
                "mw_kda": mw_kda, "dG0_kJ_mol": float(dg0) if dg0 is not None else np.nan, "source": "iCH360_COBRAk",
            })
    df = pd.DataFrame(rows)
    df.to_csv(OUT_DIR / "ich360_curated_kinetics.csv", index=False)
    return df


def _extract_park2016_mat(mat_path: Path, struct_key: str, bigg_ids: set[str]) -> dict[str, tuple[float, float, float]]:
    st = sio.loadmat(mat_path, squeeze_me=True, struct_as_record=False)[struct_key]
    mets = [str(x).strip() for x in st.mets]
    mea = np.asarray(st.metConc_mea, dtype=float)
    by_bigg: dict[str, tuple[str, float, float, float]] = {}
    for i in np.where(np.isfinite(mea[:, 0]) & (mea[:, 0] > 0.0))[0]:
        mean_m, lb_m, ub_m = float(mea[i, 0]), float(mea[i, 1]), float(mea[i, 2])
        if mean_m == 1.0 and lb_m == 1.0 and ub_m == 1.0:
            continue  # Skip fixed 1 M thermodynamic reference activities (h, h2o)
        m = _BRACKET_COMP_RE.match(mets[i])
        raw_base, comp = (m.group(1), m.group(2)) if m else (_COMP_RE.sub("", mets[i]), "c")
        bid = _normalize_bigg_id(raw_base, bigg_ids)
        if bid not in by_bigg or comp == "c":
            by_bigg[bid] = (comp, mean_m * 1000.0, lb_m * 1000.0, ub_m * 1000.0)
    return {bid: (v[1], v[2], v[3]) for bid, v in by_bigg.items()}


def _check_required_cache(*, skip_missing_cache: bool = False) -> None:
    """Validate that required raw cache assets exist before building external tables."""
    missing_core = [
        CACHE_DIR / fn
        for fn in (
            "Escherichia_coli_iCH360.json",
            "iCH360_cobrak.json",
            "drg0_prime_mean.csv",
            "bigg_models_metabolites.json",
            "Bennett_2009_full_data.json",
            "schmidt_2016_mass_abundance_mapped_NNLS.csv",
            "millard_data_1mM.txt",
            "millard_data_10mM.txt",
            "millard_data_30mM.txt",
            "yao2011_tidy.csv",
            "ishii2007_tidy.csv",
        )
        if not (CACHE_DIR / fn).exists()
    ]
    missing_park = [PARK_DIR / fn for _, fn, _, _ in PARK_MAT_SPECS if not (PARK_DIR / fn).exists()]
    missing_mnx = [MNX_XREF] if not MNX_XREF.exists() else []
    missing_all = missing_core + missing_park + missing_mnx
    if not missing_all:
        return

    if skip_missing_cache and not missing_core:
        for p in missing_park + missing_mnx:
            print(f"[WARN] Missing optional cache asset (skipped due to --skip-missing-cache): {p}", file=sys.stderr)
        return

    lines = [
        "Missing required raw cache file(s) for scripts/build_external_tables.py:",
        *[f"  - {p}" for p in missing_all],
        "",
        "Note: Prebuilt normalized tables are already committed in data/external/;",
        "most users do not need to re-run build_external_tables.py.",
        "To rebuild from raw caches:",
        "  1. Run `python scripts/fetch_external_benchmarks.py` for GitHub/iCH360/GotEnzymes2/BiGG assets.",
        "  2. Download MetaNetX `chem_xref.tsv` (https://www.metanetx.org/ftp/latest/chem_xref.tsv)",
        f"     into `{MNX_XREF}` (required for GotEnzymes2 KEGG->BiGG substrate mapping).",
        "  3. Place Park et al. (2016) Nature Chem Biol FREN `.mat` files (`park2016_*.mat`)",
        f"     under `{PARK_DIR}`.",
        "  4. Or pass `--skip-missing-cache` (once core files exist) to build partial tables without Park2016/MetaNetX.",
    ]
    raise FileNotFoundError("\n".join(lines))


def build_concentration_table(*, skip_missing_cache: bool = False) -> pd.DataFrame:
    bigg_ids = _load_bigg_id_set()
    rows: list[dict[str, Any]] = []
    seen: set[tuple[str, str]] = set()

    # 1. E. coli primary: Bennett 2009 (COBRA-k JSON)
    ben = json.loads((CACHE_DIR / "Bennett_2009_full_data.json").read_text(encoding="utf-8"))
    for met_id, rec in ben.items():
        if not met_id or met_id == "N/A" or not isinstance(rec, dict) or rec.get("mean") is None:
            continue
        mean_m = float(rec["mean"])
        if mean_m <= 0:
            continue
        base = _normalize_bigg_id(_strip_dir_suffix(_COMP_RE.sub("", met_id))[0], bigg_ids)
        met_c = f"{base}_c"
        if ("ecoli", met_c) in seen:
            continue
        rows.append({
            "organism": "ecoli", "bigg_id": base, "met_id_c": met_c,
            "x_mM": mean_m * 1000.0,
            "x_min_mM": float(rec.get("lb", mean_m)) * 1000.0,
            "x_max_mM": float(rec.get("ub", mean_m)) * 1000.0,
            "source": "Bennett2009_COBRAk",
        })
        seen.add(("ecoli", met_c))

    # 2. Park 2016 3-species measured concentrations (.mat): ecoli overlay, yeast, mammalian
    for org, fn, key, src_label in PARK_MAT_SPECS:
        mat_path = PARK_DIR / fn
        if not mat_path.exists():
            if skip_missing_cache:
                continue
            raise FileNotFoundError(
                f"Missing Park et al. (2016) .mat cache file: {mat_path}. "
                "Prebuilt tables are already committed in data/external/; pass --skip-missing-cache to skip."
            )
        for bid, (x_mM, lb_mM, ub_mM) in sorted(_extract_park2016_mat(mat_path, key, bigg_ids).items()):
            met_c = f"{bid}_c"
            if (org, met_c) in seen:
                continue
            rows.append({
                "organism": org, "bigg_id": bid, "met_id_c": met_c,
                "x_mM": x_mM, "x_min_mM": lb_mM, "x_max_mM": ub_mM, "source": src_label,
            })
            seen.add((org, met_c))

    # 3. E. coli central-carbon fallback gaps
    for met_c, val_mM in ECOLI_GLUCOSE_CONC_MM.items():
        if ("ecoli", met_c) not in seen and val_mM > 0:
            rows.append({
                "organism": "ecoli", "bigg_id": _COMP_RE.sub("", met_c), "met_id_c": met_c,
                "x_mM": float(val_mM), "x_min_mM": np.nan, "x_max_mM": np.nan,
                "source": "Bennett2009_Park2016_curated",
            })
            seen.add(("ecoli", met_c))

    df = pd.DataFrame(rows).sort_values(["organism", "met_id_c"]).reset_index(drop=True)
    df.to_csv(OUT_DIR / "metabolite_conc_curated.csv", index=False)
    return df


def build_schmidt_table() -> pd.DataFrame:
    raw = pd.read_csv(CACHE_DIR / "schmidt_2016_mass_abundance_mapped_NNLS.csv")
    cond_cols = [c for c in raw.columns if c.endswith("_g_gDW")]
    long_df = raw.melt(id_vars=["enzyme"], value_vars=cond_cols, var_name="condition", value_name="mass_fraction_g_gdw")
    long_df["condition"] = long_df["condition"].str.replace("_g_gDW", "", regex=False)
    long_df = long_df.dropna(subset=["mass_fraction_g_gdw"]).rename(columns={"enzyme": "enzyme_id"})
    long_df["source"] = "Schmidt2016_COBRAk_NNLS"
    long_df.to_csv(OUT_DIR / "proteome_ecoli_schmidt.csv", index=False)
    return long_df


def _build_kegg_to_bigg_map() -> dict[str, set[str]]:
    mnx_kegg, mnx_bigg = {}, {}
    if not MNX_XREF.exists():
        return {}
    with MNX_XREF.open("r", encoding="utf-8", errors="ignore") as f:
        for line in f:
            if not line or line.startswith("#"):
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 2:
                continue
            src, mnx = parts[0], parts[1]
            if src.startswith(("kegg.compound:", "kegg:C")):
                mnx_kegg.setdefault(mnx, set()).add(src.split(":", 1)[1])
            elif src.startswith(("bigg.metabolite:", "biggM:")):
                bid = src.split(":", 1)[1]
                if not bid.startswith("M_"):
                    mnx_bigg.setdefault(mnx, set()).add(bid)
    out: dict[str, set[str]] = {}
    for mnx, kset in mnx_kegg.items():
        if bset := mnx_bigg.get(mnx):
            for k in kset:
                out.setdefault(k, set()).update(bset)
    return out


def _candidate_gene_ids(g: Any) -> list[str]:
    cands: list[str] = []
    raw_id = str(g.id).strip()
    for base in (raw_id, raw_id.split(".")[0]):
        if base and base not in cands:
            cands.append(base)
        if m_hp := re.match(r"^HP(\d+[a-z]?)$", base):
            alt = f"HP_{m_hp.group(1)}"
            if alt not in cands:
                cands.append(alt)
    ann = getattr(g, "annotation", {}) or {}
    for key in ("refseq_old_locus_tag", "ncbigene", "refseq_locus_tag", "kegg.genes"):
        val = ann.get(key)
        for v in (val if isinstance(val, (list, tuple, set)) else ([val] if val else [])):
            vs = str(v).strip().split(":", 1)[-1]
            if vs and vs not in cands:
                cands.append(vs)
    return cands


def build_gotenzymes2_table(*, skip_missing_cache: bool = False) -> tuple[pd.DataFrame, dict[str, Any]]:
    if not MNX_XREF.exists():
        if not skip_missing_cache:
            raise FileNotFoundError(
                f"Missing MetaNetX xref cache: {MNX_XREF}. "
                "Download https://www.metanetx.org/ftp/latest/chem_xref.tsv or pass --skip-missing-cache."
            )
        print(
            f"[WARN] {MNX_XREF} missing; GotEnzymes2 KEGG->BiGG substrate mapping will be empty.",
            file=sys.stderr,
        )
    kegg_to_bigg = _build_kegg_to_bigg_map()
    ge_cache: dict[str, dict[str, list[dict]]] = {}
    for org in sorted(set(BIGG_TO_KEGG_ORG.values())):
        p = GE2_DIR / f"{org}.json"
        if not p.exists():
            continue
        by_gene: dict[str, list[dict]] = {}
        for rec in json.loads(p.read_text(encoding="utf-8")):
            if g := str(rec.get("gene", "")).strip():
                by_gene.setdefault(g, []).append(rec)
                by_gene.setdefault(g.lower(), []).append(rec)
        ge_cache[org] = by_gene

    rows, cov = [], {}
    for mid, org in BIGG_TO_KEGG_ORG.items():
        by_gene = ge_cache.get(org, {})
        if not by_gene:
            cov[mid] = {"org": org, "mapped_rxns": 0, "total_gene_rxns": 0, "rows": 0}
            continue
        model = load_cobra_model("textbook") if mid == "e_coli_core" else load_cobra_model(MODELS_DIR / f"{mid}.json")
        total_gene_rxns, mapped_rxns = 0, set()
        for r in model.reactions:
            if not r.genes:
                continue
            total_gene_rxns += 1
            met_bases = {_COMP_RE.sub("", m.id): m.id for m in r.metabolites}
            for g in r.genes:
                recs, matched_gid = None, g.id.split(".")[0]
                for cand in _candidate_gene_ids(g):
                    recs = by_gene.get(cand) or by_gene.get(cand.lower())
                    if recs:
                        matched_gid = cand
                        break
                if not recs:
                    continue
                for rec in recs:
                    kc, km = rec.get("kcat_values"), rec.get("km_values")
                    if kc is None and km is None:
                        continue
                    ck = str(rec.get("compound") or "")
                    sub_id = next((met_bases[b] for b in kegg_to_bigg.get(ck, ()) if b in met_bases), "")
                    if not sub_id and ck:
                        continue
                    mapped_rxns.add(r.id)
                    rows.append({
                        "model_id": mid, "organism_kegg": org, "reaction_id": r.id,
                        "gene_id": g.id.split(".")[0], "kegg_gene_id": matched_gid,
                        "ec_number": str(rec.get("ec_number") or ""), "compound_kegg": ck, "substrate_id": sub_id,
                        "kcat_s1": float(kc) if kc is not None else np.nan,
                        "km_mM": float(km) if km is not None else np.nan,
                        "topt_c": float(rec["topt"]) if rec.get("topt") is not None else np.nan,
                        "tm_c": float(rec["tm"]) if rec.get("tm") is not None else np.nan,
                        "source": "GotEnzymes2_API",
                    })
        cov[mid] = {"org": org, "total_gene_rxns": total_gene_rxns, "mapped_rxns": len(mapped_rxns),
                    "rxn_coverage": round(len(mapped_rxns) / max(1, total_gene_rxns), 4), "rows": 0}
    df = pd.DataFrame(rows)
    if not df.empty:
        df = df[(df["kcat_s1"].isna() | (df["kcat_s1"] > 0)) & (df["km_mM"].isna() | (df["km_mM"] > 0))]
        df = df.drop_duplicates(subset=["model_id", "reaction_id", "gene_id", "substrate_id"])
        for mid, cnt in df["model_id"].value_counts().items():
            if mid in cov:
                cov[mid]["rows"] = int(cnt)
    df.to_csv(OUT_DIR / "gotenzymes2_bigg_kinetics.csv", index=False)
    return df, cov


def build_exp_validation_table() -> pd.DataFrame:
    rows: list[dict[str, Any]] = []
    for cond in ("1mM", "10mM", "30mM"):
        df = pd.read_csv(CACHE_DIR / f"millard_data_{cond}.txt", sep="\t")
        for _, r in df.iterrows():
            for obs in ("Ace", "X", "Glc"):
                if obs in r and pd.notna(r[obs]):
                    rows.append({"dataset": "Millard2021", "condition": f"ace_{cond}", "axis_name": "time_h",
                                 "axis_value": float(r["time"]), "observable": obs, "value": float(r[obs]), "sd": np.nan})
    for ds_name, fn in (("Yao2011", "yao2011_tidy.csv"), ("Ishii2007", "ishii2007_tidy.csv")):
        df = pd.read_csv(CACHE_DIR / fn)
        sub = df[df["Genotype"] == "WT"] if "Genotype" in df.columns else df
        for _, r in sub.iterrows():
            val = pd.to_numeric(r.get("Value"), errors="coerce")
            if pd.notna(val):
                rows.append({
                    "dataset": ds_name, "condition": str(r.get("Medium", "GLC")), "axis_name": "dilution_rate_h1",
                    "axis_value": float(r["Dilution"]) if pd.notna(r.get("Dilution")) else np.nan,
                    "observable": str(r.get("Measurement_ID", "")), "value": float(val),
                    "sd": float(r["Error"]) if pd.notna(r.get("Error")) else np.nan,
                })
    out = pd.DataFrame(rows)
    out.to_csv(OUT_DIR / "exp_validation_ecoli.csv", index=False)
    return out


def _pair_stats(a: pd.Series, b: pd.Series) -> dict[str, Any]:
    mask = (a > 0) & (b > 0) & np.isfinite(a) & np.isfinite(b)
    n = int(mask.sum())
    if n < 3:
        return {"n": n}
    la, lb = np.log10(a[mask].to_numpy()), np.log10(b[mask].to_numpy())
    diff = la - lb
    return {"n": n, "pearson_r_log10": round(float(pearsonr(la, lb)[0]), 4),
            "spearman_rho_log10": round(float(spearmanr(la, lb)[0]), 4),
            "rmse_log10": round(float(np.sqrt(np.mean(diff ** 2))), 4),
            "median_abs_log10_diff": round(float(np.median(np.abs(diff))), 4)}


def build_coverage_report(
    ich: pd.DataFrame, conc: pd.DataFrame, sch: pd.DataFrame,
    ge2: pd.DataFrame, ge2_cov: dict[str, Any], exp_df: pd.DataFrame,
) -> dict[str, Any]:
    ecoli_conc = conc[conc["organism"] == "ecoli"]
    conc_map = dict(zip(ecoli_conc["met_id_c"], ecoli_conc["x_mM"]))
    iml_shift, h2h, iml_vs_ge2 = {}, {}, {}
    km_in = ROOT / "data" / "openbigg_kinetics" / "openbigg_km_input.csv"
    km_pr = ROOT / "results" / "openbigg_kinetics" / "raw_preds" / "preds_catpred_openbigg_km.csv"
    if km_in.exists() and km_pr.exists():
        m = pd.read_csv(km_in).query("species_key == 'ecoli_iML1515'").merge(pd.read_csv(km_pr), on="pair_id")
        m["km_mM"] = 10.0 ** m["pred_log10"]
        sub = m.assign(x_real=m["substrate_id"].map(conc_map)).dropna(subset=["x_real", "km_mM"])
        eps_1 = michaelis_menten_elasticity(1.0 / sub["km_mM"].to_numpy())
        eps_r = michaelis_menten_elasticity(sub["x_real"].to_numpy() / sub["km_mM"].to_numpy())
        de = np.abs(eps_r - eps_1)
        iml_shift = {
            "total_iml1515_km_pairs": int(len(m)), "pairs_with_curated_conc": int(len(sub)),
            "median_abs_delta_eps": round(float(np.median(de)), 4),
            "frac_shift_gt_0_2": round(float(np.mean(de > 0.2)), 4),
            "mean_eps_hardcoded_1mM": round(float(np.mean(eps_1)), 4),
            "mean_eps_real_conc": round(float(np.mean(eps_r)), 4),
        }
        ge_iml = ge2[ge2["model_id"] == "iML1515"].groupby(["reaction_id", "gene_id", "substrate_id"], as_index=False).agg(ge_km=("km_mM", "median"))
        jm = m.merge(ge_iml, on=["reaction_id", "gene_id", "substrate_id"], how="inner")
        iml_vs_ge2["km"] = _pair_stats(jm["km_mM"], jm["ge_km"])

    cp_core_path = ROOT / "results" / "track2" / "ecoli_core_catpred_kinetics.csv"
    if cp_core_path.exists():
        cp_p = pd.read_csv(cp_core_path)
        cp_p = cp_p[cp_p["is_primary"].fillna(True)]
        ich_g = ich.groupby(["base_reaction_id", "substrate_id"], as_index=False).agg(
            ich_km=("km_mM", "median"), ich_kcat=("kcat_s1", "median"), ich_km_ref=("km_has_ref", "any"))
        ge_c = ge2[ge2["model_id"] == "e_coli_core"].groupby(["reaction_id", "substrate_id"], as_index=False).agg(
            ge_km=("km_mM", "median"), ge_kcat=("kcat_s1", "median"))
        j1 = cp_p.merge(ich_g, left_on=["reaction_id", "substrate_id"], right_on=["base_reaction_id", "substrate_id"])
        j2 = cp_p.merge(ge_c, on=["reaction_id", "substrate_id"])
        j3 = ich_g.merge(ge_c, left_on=["base_reaction_id", "substrate_id"], right_on=["reaction_id", "substrate_id"])
        h2h = {
            "ecoli_core_catpred_vs_ich360_km_all": _pair_stats(j1["km_mM"], j1["ich_km"]),
            "ecoli_core_catpred_vs_ich360_km_referenced_only": _pair_stats(j1[j1["ich_km_ref"]]["km_mM"], j1[j1["ich_km_ref"]]["ich_km"]),
            "ecoli_core_catpred_vs_ich360_kcat": _pair_stats(j1["kcat_s1"], j1["ich_kcat"]),
            "ecoli_core_catpred_vs_ge2_km": _pair_stats(j2["km_mM"], j2["ge_km"]),
            "ecoli_core_catpred_vs_ge2_kcat": _pair_stats(j2["kcat_s1"], j2["ge_kcat"]),
            "ecoli_core_ich360_vs_ge2_km_all": _pair_stats(j3["ich_km"], j3["ge_km"]),
            "ecoli_core_ich360_vs_ge2_km_referenced_only": _pair_stats(j3[j3["ich_km_ref"]]["ich_km"], j3[j3["ich_km_ref"]]["ge_km"]),
            "ecoli_core_ich360_vs_ge2_kcat": _pair_stats(j3["ich_kcat"], j3["ge_kcat"]),
        }

    report = {
        "ich360_rows": int(len(ich)), "ich360_km_referenced_rows": int(ich["km_has_ref"].sum()),
        "ich360_median_kcat_s1": round(float(ich["kcat_s1"].dropna().median()), 3),
        "ich360_median_km_mM": round(float(ich["km_mM"].dropna().median()), 4),
        "metabolite_conc_rows": int(len(conc)),
        "metabolite_conc_by_organism": {k: int(v) for k, v in conc["organism"].value_counts().items()},
        "metabolite_conc_sources": {k: int(v) for k, v in conc["source"].value_counts().items()},
        "park2016_note": "Park et al. (2016) Nature Chem Biol 3-species FREN .mat measured concentrations (ecoli, yeast, mammalian) overlaid with Bennett 2009 COBRA-k + central-carbon fallback for E. coli.",
        "schmidt_rows": int(len(sch)),
        "schmidt_glucose_mg1655_pool_g_gdw": round(float(sch[sch["condition"] == "glucose_MG1655"]["mass_fraction_g_gdw"].sum()), 4),
        "gotenzymes2_total_rows": int(len(ge2)),
        "gotenzymes2_models_covered": int(sum(1 for v in ge2_cov.values() if v["rows"] > 0)),
        "gotenzymes2_species_coverage": ge2_cov,
        "exp_validation_counts": {k: int(v) for k, v in exp_df["dataset"].value_counts().items()},
        "iml1515_elasticity_shift_1mM_vs_real": iml_shift,
        "kinetics_head_to_head": h2h, "iml1515_catpred_vs_gotenzymes2": iml_vs_ge2,
    }
    (OUT_DIR / "external_coverage_report.json").write_text(json.dumps(report, indent=2), encoding="utf-8")
    return report


def main(argv: list[str] | None = None) -> None:
    global OUT_DIR
    parser = argparse.ArgumentParser(description="Build normalized external benchmark tables.")
    parser.add_argument(
        "--out-dir",
        type=Path,
        default=OUT_DIR,
        help=f"Output directory for generated tables (default: {OUT_DIR}).",
    )
    parser.add_argument(
        "--skip-missing-cache",
        action="store_true",
        help="Skip missing optional Park2016 .mat / MetaNetX chem_xref.tsv caches instead of failing.",
    )
    args = parser.parse_args(argv)
    _check_required_cache(skip_missing_cache=args.skip_missing_cache)
    OUT_DIR = args.out_dir.resolve()
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    ich = build_ich360_tables()
    conc = build_concentration_table(skip_missing_cache=args.skip_missing_cache)
    sch = build_schmidt_table()
    ge2, ge2_cov = build_gotenzymes2_table(skip_missing_cache=args.skip_missing_cache)
    exp_df = build_exp_validation_table()
    print(json.dumps(build_coverage_report(ich, conc, sch, ge2, ge2_cov, exp_df), indent=2))


if __name__ == "__main__":
    main()
