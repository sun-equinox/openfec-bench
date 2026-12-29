"""Run CatPred CPU inference for Track 2 (7+7) and OpenBiGG (156+156) NADH deltas.

Designed to run inside the dedicated `catpred-cpu` micromamba environment on a
Debian 12 GCP VM (no GPU required). Supports `--dry-run` for offline testing.
"""

from __future__ import annotations

import argparse
import os
import re
import subprocess
import sys
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
STD_AA_RE = re.compile(r"^[ACDEFGHIKLMNPQRSTVWY]+$")

DELTA_SPECS: tuple[tuple[str, str, str], ...] = (
    ("track2_km", "km", "data/track2/catpred_nadh_delta_km.csv"),
    ("track2_kcat", "kcat", "data/track2/catpred_nadh_delta_kcat.csv"),
    ("openbigg_km", "km", "data/openbigg_kinetics/catpred_nadh_delta_openbigg_km.csv"),
    ("openbigg_kcat", "kcat", "data/openbigg_kinetics/catpred_nadh_delta_openbigg_kcat.csv"),
)


def prepare_catpred_input(src_csv: Path, dst_csv: Path) -> dict[str, Any]:
    """Filter wildcard SMILES / non-20-AA sequences and write CatPred demo_run CSV."""
    df = pd.read_csv(src_csv)
    if "pair_id" not in df.columns:
        raise ValueError(f"Missing 'pair_id' column in {src_csv}")

    keep_mask: list[bool] = []
    skipped_wildcard = 0
    skipped_seq = 0
    skipped_empty = 0

    for row in df.itertuples(index=False):
        smi = str(getattr(row, "SMILES", "")).strip()
        seq = str(getattr(row, "sequence", "")).strip().upper()
        if not smi or smi.lower() == "nan" or not seq or seq.lower() == "nan":
            keep_mask.append(False)
            skipped_empty += 1
        elif "*" in smi:
            keep_mask.append(False)
            skipped_wildcard += 1
        elif not STD_AA_RE.match(seq):
            keep_mask.append(False)
            skipped_seq += 1
        else:
            keep_mask.append(True)

    kept = df.loc[keep_mask].copy().reset_index(drop=True)
    if kept["pair_id"].duplicated().any():
        raise ValueError(f"Duplicate pair_id values in {src_csv}")

    out_df = pd.DataFrame(
        {
            "pair_id": kept["pair_id"].astype(str),
            "SMILES": kept["SMILES"].astype(str).str.strip(),
            "sequence": kept["sequence"].astype(str).str.strip().str.upper(),
            "pdbpath": kept["pdbpath"].astype(str) if "pdbpath" in kept.columns else "",
        }
    )
    dst_csv.parent.mkdir(parents=True, exist_ok=True)
    out_df.to_csv(dst_csv, index=False)
    return {
        "name": dst_csv.stem,
        "input_rows": int(len(df)),
        "kept_rows": int(len(out_df)),
        "skipped_empty": skipped_empty,
        "skipped_wildcard": skipped_wildcard,
        "skipped_nonstandard_aa": skipped_seq,
        "dst_csv": str(dst_csv),
    }


def _pick_float_col(df: pd.DataFrame, candidates: list[str]) -> pd.Series:
    low = {c.lower(): c for c in df.columns}
    for cand in candidates:
        if cand.lower() in low:
            return pd.to_numeric(df[low[cand.lower()]], errors="coerce")
    return pd.Series(np.nan, index=df.index, dtype=float)


def normalize_catpred_output(
    raw_csv: Path,
    input_df: pd.DataFrame,
    param: str,
    out_csv: Path,
) -> dict[str, Any]:
    """Verify row-count parity with filtered input and emit normalized delta prediction CSV."""
    raw = pd.read_csv(raw_csv)
    if len(raw) != len(input_df):
        raise RuntimeError(
            f"[{param}] CatPred output row count mismatch: got {len(raw)} vs {len(input_df)} inputs ({raw_csv})."
        )
    log_val = _pick_float_col(
        raw,
        ["Prediction_log10", f"log10{param}_mean", "log10_mean", "Prediction", "pred_log10"],
    )
    sd_alea = _pick_float_col(raw, ["SD_aleatoric", f"{param}_sd_aleatoric", "sd_aleatoric"])
    sd_epis = _pick_float_col(raw, ["SD_epistemic", f"{param}_sd_epistemic", "sd_epistemic"])
    sd_tot = _pick_float_col(raw, ["SD_total", f"{param}_sd_total", "sd_total"])
    if sd_tot.isna().all() and not (sd_alea.isna().all() and sd_epis.isna().all()):
        sd_tot = np.sqrt(sd_alea.fillna(0.0) ** 2 + sd_epis.fillna(0.0) ** 2)
    if log_val.isna().any():
        raise RuntimeError(f"[{param}] NaN values found in CatPred predictions ({raw_csv}).")

    unit_col = "km_mM" if param == "km" else "kcat_s1"
    norm = pd.DataFrame(
        {
            "pair_id": input_df["pair_id"].astype(str).values,
            "model_name": "CatPred",
            "pred_log10": log_val.values,
            "pred_value": 10.0 ** log_val.values,
            f"{param}_log10": log_val.values,
            unit_col: 10.0 ** log_val.values,
            "sd_aleatoric": sd_alea.values,
            "sd_epistemic": sd_epis.values,
            "sd_total": sd_tot.values,
            f"{param}_sd_aleatoric": sd_alea.values,
            f"{param}_sd_epistemic": sd_epis.values,
            f"{param}_sd_total": sd_tot.values,
        }
    )
    out_csv.parent.mkdir(parents=True, exist_ok=True)
    norm.to_csv(out_csv, index=False)
    return {"rows": int(len(norm)), "out_csv": str(out_csv)}


def _find_latest_result_csv(results_dir: Path, before: set[Path]) -> Path:
    after = set(results_dir.glob("**/*.csv"))
    new_files = sorted(after - before, key=lambda p: p.stat().st_mtime)
    if not new_files:
        raise FileNotFoundError(f"No new CatPred output CSV found under {results_dir}")
    return new_files[-1]


def build_demo_cmd(param: str, input_csv: Path, ckpt_dir: Path) -> list[str]:
    return [
        sys.executable,
        "demo_run.py",
        "--parameter",
        param,
        "--input_file",
        str(input_csv),
        "--checkpoint_dir",
        str(ckpt_dir),
    ]


def main(argv: list[str] | None = None) -> None:
    p = argparse.ArgumentParser(description="Run CatPred CPU NADH delta inference and merge results.")
    p.add_argument("--repo-root", type=Path, default=ROOT)
    p.add_argument("--catpred-dir", type=Path, default=Path.home() / "catpred_work" / "CatPred")
    p.add_argument(
        "--weights-root",
        type=Path,
        default=Path.home() / "catpred_work" / "data" / "pretrained" / "production",
    )
    p.add_argument("--work-dir", type=Path, default=Path.home() / "catpred_work" / "delta_run")
    p.add_argument("--threads", type=int, default=max(1, os.cpu_count() or 1))
    p.add_argument("--dry-run", action="store_true", help="Prepare inputs and print commands without running CatPred.")
    p.add_argument("--no-merge", action="store_true", help="Skip merging outputs back into repo results/.")
    args = p.parse_args(argv)

    repo_root = args.repo_root.resolve()
    in_dir = args.work_dir / "inputs"
    out_dir = args.work_dir / "preds"
    prepared: dict[str, dict[str, Any]] = {}
    commands: list[tuple[str, str, list[str]]] = []

    for name, param, rel_src in DELTA_SPECS:
        src_csv = repo_root / rel_src
        if not src_csv.exists():
            raise FileNotFoundError(f"Missing delta input CSV: {src_csv}")
        dst_csv = in_dir / f"{name}_clean.csv"
        info = prepare_catpred_input(src_csv, dst_csv)
        prepared[name] = info
        ckpt_dir = args.weights_root / param
        cmd = build_demo_cmd(param, dst_csv, ckpt_dir)
        commands.append((name, param, cmd))
        print(
            f"[catpred-delta] Prepared {name}: kept {info['kept_rows']}/{info['input_rows']} "
            f"(skipped wildcard={info['skipped_wildcard']}, nonstd_aa={info['skipped_nonstandard_aa']}, "
            f"empty={info['skipped_empty']})"
        )

    if args.dry_run:
        for name, _, cmd in commands:
            print(f"[dry-run] {name}: {' '.join(cmd)}")
        return

    if not args.catpred_dir.exists():
        raise FileNotFoundError(f"CatPred repo not found: {args.catpred_dir}")

    env = os.environ.copy()
    env["OMP_NUM_THREADS"] = str(args.threads)
    env["MKL_NUM_THREADS"] = str(args.threads)
    env["OPENBLAS_NUM_THREADS"] = str(args.threads)
    results_dir = args.catpred_dir.parent / "results"
    norm_paths: dict[str, Path] = {}

    for name, param, cmd in commands:
        ckpt_dir = args.weights_root / param
        if not ckpt_dir.exists():
            raise FileNotFoundError(f"Missing CatPred checkpoint dir: {ckpt_dir}")
        before = set(results_dir.glob("**/*.csv")) if results_dir.exists() else set()
        print(f"[catpred-delta] Running CPU inference for {name} (threads={args.threads})...")
        subprocess.run(cmd, cwd=str(args.catpred_dir), env=env, check=True)
        raw_csv = _find_latest_result_csv(results_dir, before)
        in_df = pd.read_csv(prepared[name]["dst_csv"])
        norm_csv = out_dir / f"{name}_norm.csv"
        norm_info = normalize_catpred_output(raw_csv, in_df, param, norm_csv)
        norm_paths[name] = norm_csv
        print(f"[catpred-delta] Normalized {name}: {norm_info['rows']} rows -> {norm_csv}")

    if args.no_merge:
        return

    merge_script = repo_root / "scripts" / "build_nadh_catpred_delta.py"
    subprocess.run(
        [
            sys.executable,
            str(merge_script),
            "--merge",
            str(norm_paths["track2_km"]),
            str(norm_paths["track2_kcat"]),
        ],
        cwd=str(repo_root),
        check=True,
    )
    subprocess.run(
        [
            sys.executable,
            str(merge_script),
            "--merge-openbigg",
            str(norm_paths["openbigg_km"]),
            str(norm_paths["openbigg_kcat"]),
        ],
        cwd=str(repo_root),
        check=True,
    )
    print("[catpred-delta] COMPLETE: Track 2 & OpenBiGG predictions patched.")


if __name__ == "__main__":
    main()
