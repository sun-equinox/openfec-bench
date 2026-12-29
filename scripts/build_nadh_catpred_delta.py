"""Extract and merge CatPred NADH-fix delta inputs/predictions for Track 2 & OpenBiGG.

Usage:
  # 1) Extract minimal Colab-ready delta CSVs (Track 2 e_coli_core, optional OpenBiGG):
  python scripts/build_nadh_catpred_delta.py --extract [--include-openbigg]

  # 2) Merge Colab CatPred delta predictions cleanly into ecoli_core_catpred_kinetics.csv:
  python scripts/build_nadh_catpred_delta.py --merge pred_km.csv pred_kcat.csv [--target ...] [--output ...]
"""

from __future__ import annotations

import argparse
import shutil
import sys
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
KM_COLS = ["km_mM", "km_log10", "km_sd_aleatoric", "km_sd_epistemic", "km_sd_total"]
KCAT_COLS = ["kcat_s1", "kcat_log10", "kcat_sd_aleatoric", "kcat_sd_epistemic", "kcat_sd_total"]


def _has_nadh_substrate(val: Any) -> bool:
    if pd.isna(val):
        return False
    tokens = [tok.strip().lower() for tok in str(val).split(";") if tok.strip()]
    return any(tok == "nadh" or tok.startswith("nadh_") for tok in tokens)


def _select_changed_rows(
    df_new: pd.DataFrame,
    df_old: pd.DataFrame | None,
    key_cols: list[str],
    nadh_fallback_col: str,
) -> pd.DataFrame:
    """Select rows whose SMILES changed vs df_old, or fallback to NADH-containing rows."""
    if df_old is not None:
        old_map = (
            df_old.drop_duplicates(subset=key_cols)
            .set_index(key_cols)["SMILES"]
            .astype(str)
            .to_dict()
        )
        mask = [
            old_map.get(tuple(row[k] for k in key_cols)) != str(row["SMILES"])
            for _, row in df_new.iterrows()
        ]
        return df_new.loc[mask].copy().reset_index(drop=True)
    mask = df_new[nadh_fallback_col].map(_has_nadh_substrate)
    return df_new.loc[mask].copy().reset_index(drop=True)


def extract_track2_delta(
    km_input: Path,
    kcat_input: Path,
    out_dir: Path,
    old_km: Path | None = None,
    old_kcat: Path | None = None,
) -> dict[str, Any]:
    """Extract minimal CatPred delta CSVs for Track 2 e_coli_core."""
    df_km_new = pd.read_csv(km_input)
    df_kc_new = pd.read_csv(kcat_input)
    df_km_old = pd.read_csv(old_km) if old_km else None
    df_kc_old = pd.read_csv(old_kcat) if old_kcat else None

    delta_km = _select_changed_rows(
        df_km_new, df_km_old, ["reaction_id", "gene_id", "substrate_id"], "substrate_id"
    )
    delta_kc = _select_changed_rows(
        df_kc_new, df_kc_old, ["reaction_id", "gene_id"], "substrate_id"
    )

    if "pair_id" not in delta_km.columns:
        delta_km.insert(
            0,
            "pair_id",
            delta_km["reaction_id"].astype(str)
            + "__"
            + delta_km["gene_id"].astype(str)
            + "__"
            + delta_km["substrate_id"].astype(str),
        )
    if "pair_id" not in delta_kc.columns:
        delta_kc.insert(
            0,
            "pair_id",
            delta_kc["reaction_id"].astype(str) + "__" + delta_kc["gene_id"].astype(str),
        )

    out_dir.mkdir(parents=True, exist_ok=True)
    km_out = out_dir / "catpred_nadh_delta_km.csv"
    kc_out = out_dir / "catpred_nadh_delta_kcat.csv"
    delta_km.to_csv(km_out, index=False)
    delta_kc.to_csv(kc_out, index=False)
    return {
        "km_out": str(km_out),
        "kcat_out": str(kc_out),
        "n_km_rows": int(len(delta_km)),
        "n_kcat_rows": int(len(delta_kc)),
        "n_unique_uniprot": int(
            len(set(delta_km["uniprot_id"]).union(set(delta_kc["uniprot_id"])))
        ),
    }


def extract_openbigg_delta(
    openbigg_dir: Path,
    out_dir: Path,
    old_km: Path | None = None,
    old_kcat: Path | None = None,
) -> dict[str, Any]:
    """Extract NADH-affected rows from OpenBiGG-Kinetics Km and kcat tables."""
    df_km_new = pd.read_csv(openbigg_dir / "openbigg_km_input.csv")
    df_kc_new = pd.read_csv(openbigg_dir / "openbigg_kcat_input.csv")
    df_km_old = pd.read_csv(old_km) if old_km else None
    df_kc_old = pd.read_csv(old_kcat) if old_kcat else None

    if df_km_old is not None:
        delta_km = _select_changed_rows(df_km_new, df_km_old, ["pair_id"], "substrate_bare")
    else:
        delta_km = df_km_new[df_km_new["substrate_bare"].astype(str) == "nadh"].copy().reset_index(drop=True)

    if df_kc_old is not None:
        delta_kc = _select_changed_rows(df_kc_new, df_kc_old, ["pair_id"], "substrate_id")
    else:
        nadh_rxn_genes = set(zip(delta_km["species_key"], delta_km["reaction_id"], delta_km["gene_id"]))
        mask_kc = [
            (r.species_key, r.reaction_id, r.gene_id) in nadh_rxn_genes
            for r in df_kc_new.itertuples(index=False)
        ]
        delta_kc = df_kc_new.loc[mask_kc].copy().reset_index(drop=True)

    out_dir.mkdir(parents=True, exist_ok=True)
    km_out = out_dir / "catpred_nadh_delta_openbigg_km.csv"
    kc_out = out_dir / "catpred_nadh_delta_openbigg_kcat.csv"
    delta_km.to_csv(km_out, index=False)
    delta_kc.to_csv(kc_out, index=False)
    return {
        "km_out": str(km_out),
        "kcat_out": str(kc_out),
        "n_km_rows": int(len(delta_km)),
        "n_kcat_rows": int(len(delta_kc)),
        "km_by_species": delta_km["species_key"].value_counts().to_dict(),
        "kcat_by_species": delta_kc["species_key"].value_counts().to_dict(),
    }


def _pick_float_col(df: pd.DataFrame, candidates: list[str]) -> pd.Series:
    low = {c.lower(): c for c in df.columns}
    for cand in candidates:
        if cand.lower() in low:
            return pd.to_numeric(df[low[cand.lower()]], errors="coerce")
    return pd.Series(np.nan, index=df.index, dtype=float)


def parse_catpred_predictions(df_raw: pd.DataFrame, param: str) -> pd.DataFrame:
    """Normalize raw CatPred demo_run.py or OpenFEC prediction columns."""
    unit_col = "km_mM" if param == "km" else "kcat_s1"
    log_val = _pick_float_col(
        df_raw,
        [f"{param}_log10", "pred_log10", "Prediction_log10", f"log10{param}_mean", "log10_mean", "Prediction"],
    )
    lin_val = _pick_float_col(df_raw, [unit_col, "pred_value"])
    if log_val.isna().all() and not lin_val.isna().all():
        log_val = np.log10(lin_val)
    if lin_val.isna().all() and not log_val.isna().all():
        lin_val = 10.0 ** log_val
    if log_val.isna().any() or lin_val.isna().any():
        raise ValueError(f"[{param}] Missing or non-numeric prediction values in input CSV.")

    sd_alea = _pick_float_col(df_raw, [f"{param}_sd_aleatoric", "SD_aleatoric", "sd_aleatoric"])
    sd_epis = _pick_float_col(df_raw, [f"{param}_sd_epistemic", "SD_epistemic", "sd_epistemic"])
    sd_tot = _pick_float_col(df_raw, [f"{param}_sd_total", "SD_total", "sd_total"])
    if sd_tot.isna().all() and not (sd_alea.isna().all() and sd_epis.isna().all()):
        sd_tot = np.sqrt(sd_alea.fillna(0.0) ** 2 + sd_epis.fillna(0.0) ** 2)

    out = df_raw.copy()
    out[unit_col] = lin_val
    out[f"{param}_log10"] = log_val
    out[f"{param}_sd_aleatoric"] = sd_alea
    out[f"{param}_sd_epistemic"] = sd_epis
    out[f"{param}_sd_total"] = sd_tot
    return out


def _ensure_keys(df: pd.DataFrame, key_cols: list[str], label: str) -> pd.DataFrame:
    if set(key_cols).issubset(df.columns):
        return df
    if "pair_id" in df.columns:
        parts = df["pair_id"].astype(str).str.split("__", expand=True)
        if parts.shape[1] == len(key_cols):
            out = df.copy()
            for idx, col in enumerate(key_cols):
                out[col] = parts[idx]
            return out
    raise ValueError(f"[{label}] Must contain key columns {key_cols} or matching 'pair_id'.")


def merge_track2_delta(
    pred_km_csv: Path,
    pred_kcat_csv: Path,
    target_csv: Path,
    output_csv: Path | None = None,
    backup: bool = True,
) -> dict[str, Any]:
    """Patch target ecoli_core_catpred_kinetics.csv by strict key matching."""
    target = pd.read_csv(target_csv)
    orig_cols = list(target.columns)
    orig_len = len(target)

    df_km = _ensure_keys(
        parse_catpred_predictions(pd.read_csv(pred_km_csv), "km"),
        ["reaction_id", "gene_id", "substrate_id"],
        "km",
    )
    df_kc = _ensure_keys(
        parse_catpred_predictions(pd.read_csv(pred_kcat_csv), "kcat"),
        ["reaction_id", "gene_id"],
        "kcat",
    )

    if df_km.duplicated(subset=["reaction_id", "gene_id", "substrate_id"]).any():
        raise ValueError("[km] Duplicate (reaction_id, gene_id, substrate_id) keys in delta CSV.")
    if df_kc.duplicated(subset=["reaction_id", "gene_id"]).any():
        raise ValueError("[kcat] Duplicate (reaction_id, gene_id) keys in delta CSV.")

    patched = target.copy()
    km_key_index = {
        (r.reaction_id, r.gene_id, r.substrate_id): idx
        for idx, r in enumerate(patched.itertuples(index=False))
    }
    km_updated = 0
    for row in df_km.itertuples(index=False):
        key = (row.reaction_id, row.gene_id, row.substrate_id)
        if key not in km_key_index:
            raise ValueError(f"[km] Delta key {key} not found in target {target_csv}.")
        row_idx = km_key_index[key]
        for col in KM_COLS:
            patched.at[row_idx, col] = getattr(row, col)
        km_updated += 1

    kc_updated_rows = 0
    for row in df_kc.itertuples(index=False):
        mask = (patched["reaction_id"] == row.reaction_id) & (patched["gene_id"] == row.gene_id)
        n_match = int(mask.sum())
        if n_match == 0:
            raise ValueError(f"[kcat] Delta key {(row.reaction_id, row.gene_id)} not found in target {target_csv}.")
        for col in KCAT_COLS:
            patched.loc[mask, col] = getattr(row, col)
        kc_updated_rows += n_match

    if len(patched) != orig_len or list(patched.columns) != orig_cols:
        raise RuntimeError("Schema or row count changed unexpectedly during merge.")

    dest = output_csv if output_csv is not None else target_csv
    if dest.resolve() == target_csv.resolve() and backup:
        bak = target_csv.with_suffix(target_csv.suffix + ".bak")
        shutil.copy2(target_csv, bak)
    dest.parent.mkdir(parents=True, exist_ok=True)
    patched.to_csv(dest, index=False)
    return {
        "target_rows": orig_len,
        "km_rows_patched": km_updated,
        "kcat_keys_applied": int(len(df_kc)),
        "kcat_target_rows_patched": kc_updated_rows,
        "output": str(dest),
    }


OPENBIGG_PRED_COLS = [
    "pair_id",
    "model_name",
    "pred_log10",
    "pred_value",
    "sd_aleatoric",
    "sd_epistemic",
    "sd_total",
]


def _atomic_write_csv(df: pd.DataFrame, dest: Path) -> None:
    dest.parent.mkdir(parents=True, exist_ok=True)
    tmp = dest.with_suffix(dest.suffix + ".tmp")
    df.to_csv(tmp, index=False)
    tmp.replace(dest)


def _merge_single_openbigg(
    pred_csv: Path,
    target_csv: Path,
    param: str,
    output_csv: Path | None = None,
    backup: bool = True,
) -> dict[str, Any]:
    target = pd.read_csv(target_csv)
    orig_cols = list(target.columns)
    if orig_cols != OPENBIGG_PRED_COLS:
        raise ValueError(f"[{param}] Unexpected target schema in {target_csv}: {orig_cols}")
    if target["pair_id"].duplicated().any():
        raise ValueError(f"[{param}] Duplicate pair_id values found in target {target_csv}.")

    df_new = parse_catpred_predictions(pd.read_csv(pred_csv), param)
    if "pair_id" not in df_new.columns:
        raise ValueError(f"[{param}] Delta prediction CSV {pred_csv} must contain 'pair_id'.")
    if df_new["pair_id"].duplicated().any():
        raise ValueError(f"[{param}] Duplicate pair_id values found in delta CSV {pred_csv}.")

    unit_col = "km_mM" if param == "km" else "kcat_s1"
    model_col = df_new["model_name"].astype(str) if "model_name" in df_new.columns else "CatPred"
    updates = pd.DataFrame(
        {
            "pair_id": df_new["pair_id"].astype(str),
            "model_name": model_col,
            "pred_log10": df_new[f"{param}_log10"].astype(float),
            "pred_value": df_new[unit_col].astype(float),
            "sd_aleatoric": df_new[f"{param}_sd_aleatoric"].astype(float),
            "sd_epistemic": df_new[f"{param}_sd_epistemic"].astype(float),
            "sd_total": df_new[f"{param}_sd_total"].astype(float),
        }
    )

    patched = target.copy()
    patched["pair_id"] = patched["pair_id"].astype(str)
    idx_map = {pid: idx for idx, pid in enumerate(patched["pair_id"])}

    n_updated = 0
    to_append: list[dict[str, Any]] = []
    for rec in updates.to_dict(orient="records"):
        pid = rec["pair_id"]
        if pid in idx_map:
            row_idx = idx_map[pid]
            for col in OPENBIGG_PRED_COLS[1:]:
                patched.at[row_idx, col] = rec[col]
            n_updated += 1
        else:
            to_append.append(rec)

    if to_append:
        patched = pd.concat([patched, pd.DataFrame(to_append)], ignore_index=True)
        patched = patched.sort_values("pair_id", kind="mergesort").reset_index(drop=True)

    dest = output_csv if output_csv is not None else target_csv
    if dest.resolve() == target_csv.resolve() and backup:
        bak = target_csv.with_suffix(target_csv.suffix + ".bak")
        shutil.copy2(target_csv, bak)
    _atomic_write_csv(patched, dest)
    return {
        "target_rows_before": int(len(target)),
        "target_rows_after": int(len(patched)),
        "n_updated": n_updated,
        "n_appended": len(to_append),
        "output": str(dest),
    }


def merge_openbigg_delta(
    pred_km_csv: Path,
    pred_kcat_csv: Path,
    target_km_csv: Path,
    target_kcat_csv: Path,
    out_km_csv: Path | None = None,
    out_kcat_csv: Path | None = None,
    make_backup: bool = True,
) -> dict[str, Any]:
    """Patch OpenBiGG CatPred raw prediction tables by pair_id (update + append new)."""
    km_res = _merge_single_openbigg(pred_km_csv, target_km_csv, "km", out_km_csv, backup=make_backup)
    kc_res = _merge_single_openbigg(pred_kcat_csv, target_kcat_csv, "kcat", out_kcat_csv, backup=make_backup)
    return {"km": km_res, "kcat": kc_res}


def main(argv: list[str] | None = None) -> None:
    p = argparse.ArgumentParser(description="Extract/merge CatPred NADH-fix delta tables.")
    p.add_argument("--extract", action="store_true", help="Extract minimal Colab-ready NADH delta CSVs.")
    p.add_argument("--include-openbigg", action="store_true", help="Also extract OpenBiGG-Kinetics NADH delta CSVs.")
    p.add_argument("--km-input", type=Path, default=ROOT / "data/track2/ecoli_core_km_input.csv")
    p.add_argument("--kcat-input", type=Path, default=ROOT / "data/track2/ecoli_core_kcat_input.csv")
    p.add_argument("--old-km", type=Path, default=None)
    p.add_argument("--old-kcat", type=Path, default=None)
    p.add_argument("--out-dir", type=Path, default=ROOT / "data/track2")
    p.add_argument("--openbigg-dir", type=Path, default=ROOT / "data/openbigg_kinetics")
    p.add_argument("--merge", nargs=2, metavar=("PRED_KM_CSV", "PRED_KCAT_CSV"), help="Patch Track 2 kinetics CSV.")
    p.add_argument("--target", type=Path, default=ROOT / "results/track2/ecoli_core_catpred_kinetics.csv")
    p.add_argument("--output", type=Path, default=None)
    p.add_argument(
        "--merge-openbigg",
        nargs=2,
        metavar=("PRED_KM_CSV", "PRED_KCAT_CSV"),
        help="Patch OpenBiGG raw CatPred prediction CSVs by pair_id.",
    )
    p.add_argument(
        "--target-openbigg-km",
        type=Path,
        default=ROOT / "results/openbigg_kinetics/raw_preds/preds_catpred_openbigg_km.csv",
    )
    p.add_argument(
        "--target-openbigg-kcat",
        type=Path,
        default=ROOT / "results/openbigg_kinetics/raw_preds/preds_catpred_openbigg_kcat.csv",
    )
    p.add_argument("--out-openbigg-km", type=Path, default=None)
    p.add_argument("--out-openbigg-kcat", type=Path, default=None)
    p.add_argument("--no-backup", action="store_true", help="Skip .bak backup when patching in-place.")
    args = p.parse_args(argv)

    if not args.extract and not args.merge and not args.merge_openbigg:
        p.error("Specify --extract, --merge PRED_KM PRED_KCAT, or --merge-openbigg PRED_KM PRED_KCAT.")

    if args.extract:
        res = extract_track2_delta(args.km_input, args.kcat_input, args.out_dir, args.old_km, args.old_kcat)
        print(f"[Delta-Extract] Track 2: {res}")
        if args.include_openbigg:
            ob_res = extract_openbigg_delta(args.openbigg_dir, args.openbigg_dir)
            print(f"[Delta-Extract] OpenBiGG: {ob_res}")

    if args.merge:
        res = merge_track2_delta(
            Path(args.merge[0]), Path(args.merge[1]), args.target, args.output, backup=not args.no_backup
        )
        print(f"[Delta-Merge] Track 2 Patched: {res}")

    if args.merge_openbigg:
        res = merge_openbigg_delta(
            Path(args.merge_openbigg[0]),
            Path(args.merge_openbigg[1]),
            args.target_openbigg_km,
            args.target_openbigg_kcat,
            out_km_csv=args.out_openbigg_km,
            out_kcat_csv=args.out_openbigg_kcat,
            make_backup=not args.no_backup,
        )
        print(f"[Delta-Merge] OpenBiGG Patched: {res}")


if __name__ == "__main__":
    main()
