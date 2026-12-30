"""Build anti-leakage BRENDA/SABIO-RK OOD eval benchmark from official CatPred-DB.

IMPORTANT (zero-leakage reproducibility note):
    The public GitHub repo ``maranasgroup/CatPred-DB`` (``main``) has a ~60%
    ``kcat`` split drift relative to the official S3 ``capsule_data_update.tar.gz``
    bundle paired with ``reproduce_checkpoints/kcat``. To reproduce a strictly
    zero-leakage OOD benchmark aligned with CatPred's published checkpoints,
    extract ``capsule_data_update.tar.gz`` locally and pass:

        python track2/build_antileakage_eval.py --s3-data-dir <extracted_splits_dir>

    When ``--s3-data-dir`` is omitted, the script falls back to GitHub
    ``maranasgroup/CatPred-DB`` and prints a drift warning.
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from openfec import __version__ as OPENFEC_VERSION


def _import_requests() -> Any:
    try:
        import requests
    except ImportError as exc:
        raise ImportError(
            'requests is required for online CatPred-DB fetching; install with `pip install -e ".[data]"` '
            "or pass `--s3-data-dir` for offline execution."
        ) from exc
    return requests

CACHE_DIR = ROOT / "data" / "cache" / "catpred_db"
OUT_DIR = ROOT / "data" / "openbigg_kinetics"
HF_API = "https://huggingface.co/api/datasets/RosettaCommons/CatPred-DB"
GH_API = "https://api.github.com/repos/maranasgroup/CatPred-DB/git/trees/main?recursive=1"


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Build anti-leakage BRENDA/SABIO-RK OOD evaluation sets from CatPred-DB."
    )
    parser.add_argument(
        "--s3-data-dir",
        type=Path,
        default=None,
        help=(
            "Local directory containing extracted CatPred official S3 capsule_data_update "
            "splits (e.g. capsule_data_update/data/CatPred-DB/splits or a parent directory)."
        ),
    )
    parser.add_argument(
        "--out-dir",
        type=Path,
        default=OUT_DIR,
        help="Output directory for eval_brenda_*_ood.csv and eval_manifest_summary.json.",
    )
    parser.add_argument(
        "--n-per-bin",
        type=int,
        default=160,
        help="Maximum sampled rows per sequence-identity bin (default: 160).",
    )
    parser.add_argument(
        "--seed",
        type=int,
        default=42,
        help="Base RNG seed for stratified sampling (default: 42; kcat uses seed+1).",
    )
    parser.add_argument(
        "--allow-leakage",
        action="store_true",
        help="Opt-in override to keep exact (sequence, SMILES) overlaps with trainval splits.",
    )
    return parser.parse_args(argv)


def _download_bytes(url: str, dest: Path, session: Any) -> Path:
    dest.parent.mkdir(parents=True, exist_ok=True)
    if dest.exists() and dest.stat().st_size > 200:
        return dest
    r = session.get(url, timeout=90)
    r.raise_for_status()
    dest.write_bytes(r.content)
    return dest


def _list_local_csvs(s3_dir: Path) -> list[tuple[str, Path]]:
    """Recursively discover CSV files under a local extracted S3 capsule directory."""
    if not s3_dir.exists() or not s3_dir.is_dir():
        raise FileNotFoundError(f"--s3-data-dir does not exist or is not a directory: {s3_dir}")
    out = [(p.relative_to(s3_dir).as_posix(), p) for p in sorted(s3_dir.rglob("*.csv"))]
    if not out:
        raise RuntimeError(f"No CSV files discovered under --s3-data-dir: {s3_dir}")
    print(f"[Eval] Found {len(out)} local CSVs under {s3_dir}", flush=True)
    return out


def _list_repo_csvs(session: Any) -> list[tuple[str, str]]:
    """Return list of (relative_path, download_url) from public GitHub maranasgroup/CatPred-DB."""
    out: list[tuple[str, str]] = []
    r = session.get(GH_API, timeout=30)
    if r.status_code == 200:
        for item in r.json().get("tree", []):
            path = item.get("path", "")
            if path.endswith(".csv"):
                url = f"https://raw.githubusercontent.com/maranasgroup/CatPred-DB/main/{path}"
                out.append((path, url))
        if out:
            print(f"[Eval] Found {len(out)} CSVs on GitHub maranasgroup/CatPred-DB", flush=True)
            return out

    # Fallback: check public GitHub CataPro benchmark datasets (40% seq-id splits from BRENDA/SABIO-RK)
    cp_api = "https://api.github.com/repos/zchwang/CataPro/git/trees/main?recursive=1"
    r2 = session.get(cp_api, timeout=30)
    if r2.status_code == 200:
        for item in r2.json().get("tree", []):
            path = item.get("path", "")
            if path.endswith(".csv"):
                url = f"https://raw.githubusercontent.com/zchwang/CataPro/main/{path}"
                out.append((path, url))
        if out:
            print(f"[Eval] Found {len(out)} CSVs on GitHub zchwang/CataPro", flush=True)
            return out
    return out


def _read_source_csv(rel: str, src: str | Path, session: Any | None) -> pd.DataFrame | None:
    if isinstance(src, Path):
        local = src
    else:
        if session is None:
            raise ValueError("HTTP session is required when reading remote URL sources.")
        local = _download_bytes(src, CACHE_DIR / rel.replace("/", "_"), session)
    try:
        return pd.read_csv(local)
    except Exception:
        return None


def _extract_seq_and_pairs(raw: pd.DataFrame) -> tuple[set[str], set[tuple[str, str]]]:
    low = {c.lower(): c for c in raw.columns}
    seq_col = next((low[k] for k in ("sequence", "protein_sequence", "seq") if k in low), None)
    smi_col = next((low[k] for k in ("smiles", "substrate_smiles", "reactant_smiles", "ligand_smiles") if k in low), None)
    if not seq_col:
        return set(), set()
    seqs_series = raw[seq_col].dropna().astype(str).str.strip()
    seqs = set(seqs_series[seqs_series.str.len() > 0])
    pairs: set[tuple[str, str]] = set()
    if smi_col:
        sub = raw[[seq_col, smi_col]].dropna()
        s_clean = sub[seq_col].astype(str).str.strip()
        m_clean = sub[smi_col].astype(str).str.strip()
        pairs = {(s, m) for s, m in zip(s_clean, m_clean) if s and m}
    return seqs, pairs


def _canonicalize_pdbpath(df: pd.DataFrame) -> pd.DataFrame:
    """Assign a single canonical pdbpath per unique sequence (matching build_openbigg_kinetics.py)."""
    if df.empty:
        return df
    canon: dict[str, str] = {}
    for seq, pdb in zip(df["sequence"], df["pdbpath"]):
        if seq not in canon:
            canon[seq] = pdb
        elif canon[seq].startswith("eval_") and pdb.startswith("AF-"):
            canon[seq] = pdb
    df = df.copy()
    df["pdbpath"] = df["sequence"].map(canon)
    return df


def _normalize_eval_df(raw: pd.DataFrame, param: str, seq_bin: str, source_file: str) -> pd.DataFrame:
    low = {c.lower(): c for c in raw.columns}
    seq_col = next((low[k] for k in ("sequence", "protein_sequence", "seq") if k in low), None)
    smi_col = next((low[k] for k in ("smiles", "substrate_smiles", "reactant_smiles", "ligand_smiles") if k in low), None)
    val_col = next(
        (low[k] for k in (f"log10{param}_mean", f"log10{param}", f"{param}_log10", "log10_value", "value", param, "km", "kcat") if k in low),
        None,
    )
    up_col = next((low[k] for k in ("uniprot", "uniprot_id", "accession") if k in low), None)
    if not (seq_col and smi_col and val_col):
        return pd.DataFrame()

    df = pd.DataFrame(
        {
            "sequence": raw[seq_col].astype(str).str.strip(),
            "SMILES": raw[smi_col].astype(str).str.strip(),
            "uniprot_id": raw[up_col].astype(str).str.strip() if up_col else "",
            "raw_val": pd.to_numeric(raw[val_col], errors="coerce"),
            "seq_id_bin": seq_bin,
            "source_file": source_file,
        }
    )
    df = df[(df["sequence"].str.len() >= 30) & (df["sequence"].str.len() <= 1022) & (df["SMILES"].str.len() > 0)].dropna(subset=["raw_val"])
    if df.empty:
        return df
    # Detect whether values are already log10 (CatPred-DB *_mean columns are log10)
    is_log = ("log" in val_col.lower()) or (df["raw_val"].min() < 0 and df["raw_val"].max() < 12)
    if is_log:
        df["true_log10"] = df["raw_val"]
        df["true_value"] = 10.0 ** df["raw_val"]
    else:
        df = df[df["raw_val"] > 0]
        df["true_value"] = df["raw_val"]
        df["true_log10"] = np.log10(df["raw_val"])
    df["pdbpath"] = [
        f"AF-{u}-F1-model_v4.pdb" if (u and u not in ("nan", "None")) else f"eval_{param}_{i:05d}.pdb"
        for i, u in enumerate(df["uniprot_id"])
    ]
    return df[["uniprot_id", "sequence", "SMILES", "pdbpath", "true_log10", "true_value", "seq_id_bin", "source_file"]]


def _infer_bin(name: str) -> str:
    n = name.lower()
    for b in ("20", "40", "60", "80", "99", "100"):
        if f"_{b}" in n or f"{b}cluster" in n or f"seq{b}" in n or f"id{b}" in n:
            return f"seq<={b}%"
    if "random" in n or "test" in n:
        return "in_dist_test"
    return "train_or_other"


def _build_param_eval(
    param: str,
    repo_files: list[tuple[str, str | Path]],
    session: Any | None,
    n_per_bin: int = 160,
    seed: int = 42,
    allow_leakage: bool = False,
) -> tuple[pd.DataFrame, set[str], dict[str, Any]]:
    rng = np.random.default_rng(seed)
    matched = [
        (p, u) for p, u in repo_files
        if param in p.lower() and not (param == "km" and "kcat" in p.lower() and "km" not in p.lower().replace("kcat", ""))
    ]
    # Collect trainval (preferred) or train splits for exact (sequence, SMILES) leakage checking
    trainval_files = [(p, u) for p, u in matched if "trainval" in p.lower() and "test" not in p.lower()]
    if not trainval_files:
        trainval_files = [(p, u) for p, u in matched if "train" in p.lower() and "test" not in p.lower()]

    train_seqs: set[str] = set()
    train_pairs: set[tuple[str, str]] = set()
    trainval_used: list[str] = []
    for rel, src in trainval_files:
        raw = _read_source_csv(rel, src, session)
        if raw is None:
            continue
        seqs, pairs = _extract_seq_and_pairs(raw)
        train_seqs.update(seqs)
        train_pairs.update(pairs)
        trainval_used.append(rel)

    # Prioritize held-out / cluster test files (strictly excluding train/trainval/trainvaltest)
    test_files = [
        (p, u)
        for p, u in matched
        if ("test" in p.lower() or "ood" in p.lower() or "cluster" in p.lower())
        and "train" not in p.lower()
    ]
    if not test_files:
        test_files = [(p, u) for p, u in matched if "train" not in p.lower()][:4]

    frames: list[pd.DataFrame] = []
    for rel, src in test_files:
        raw = _read_source_csv(rel, src, session)
        if raw is None:
            continue
        norm = _normalize_eval_df(raw, param, _infer_bin(rel), rel)
        if not norm.empty:
            frames.append(norm)

    leak_stats: dict[str, Any] = {
        "trainval_files_used": trainval_used,
        "trainval_pairs_checked": len(train_pairs),
        "exact_pair_overlap_before_filter": 0,
        "filtered_leak_rows": 0,
        "exact_pair_overlap_after_filter": 0,
    }

    if not frames:
        return pd.DataFrame(), train_seqs, leak_stats

    combined = pd.concat(frames, ignore_index=True).drop_duplicates(subset=["sequence", "SMILES", "seq_id_bin"])
    combined = _canonicalize_pdbpath(combined)

    if train_pairs:
        overlap_mask = np.array(
            [(s, sm) in train_pairs for s, sm in zip(combined["sequence"], combined["SMILES"])],
            dtype=bool,
        )
        n_overlap = int(overlap_mask.sum())
        leak_stats["exact_pair_overlap_before_filter"] = n_overlap
        if n_overlap and not allow_leakage:
            print(
                f"[Eval:{param}] Filtering {n_overlap} exact (sequence, SMILES) rows overlapping trainval splits.",
                flush=True,
            )
            combined = combined.loc[~overlap_mask].copy()
            leak_stats["filtered_leak_rows"] = n_overlap

    sampled_parts = []
    for _, g in combined.groupby("seq_id_bin"):
        take = min(n_per_bin, len(g))
        idx = rng.choice(len(g), size=take, replace=False) if len(g) > take else np.arange(len(g))
        sampled_parts.append(g.iloc[idx])

    if not sampled_parts:
        return pd.DataFrame(), train_seqs, leak_stats

    out = pd.concat(sampled_parts, ignore_index=True)
    out.insert(0, "pair_id", [f"eval_{param}_{i:05d}" for i in range(len(out))])

    if train_pairs:
        remaining = sum(
            (s, sm) in train_pairs for s, sm in zip(out["sequence"], out["SMILES"])
        )
        leak_stats["exact_pair_overlap_after_filter"] = int(remaining)
        if not allow_leakage and remaining != 0:
            raise AssertionError(
                f"[{param}] Zero-leakage check failed: {remaining} exact (sequence, SMILES) overlaps remain."
            )

    return out, train_seqs, leak_stats


def main(argv: list[str] | None = None) -> None:
    args = parse_args(argv)
    out_dir: Path = args.out_dir
    out_dir.mkdir(parents=True, exist_ok=True)

    session: Any | None = None
    repo_files: list[tuple[str, str | Path]]
    if args.s3_data_dir is not None:
        data_source = "local_s3_capsule_data_update"
        repo_files = _list_local_csvs(args.s3_data_dir)
    else:
        data_source = "github_maranasgroup_catpred_db_fallback"
        print(
            "[WARNING] --s3-data-dir not provided; falling back to GitHub maranasgroup/CatPred-DB. "
            "GitHub main has a ~60% kcat split drift vs. official S3 capsule_data_update.tar.gz "
            "(reproduce_checkpoints/kcat). Pass --s3-data-dir <extracted_splits_dir> for strict "
            "zero-leakage CatPred OOD reproduction.",
            flush=True,
        )
        requests = _import_requests()
        session = requests.Session()
        session.headers.update({"User-Agent": f"OpenFEC-Bench/{OPENFEC_VERSION} (anti-leakage)"})
        repo_files = list(_list_repo_csvs(session))
        if not repo_files:
            raise RuntimeError("No CSV files discovered in CatPred-DB.")

    df_km_eval, km_seqs, km_leak = _build_param_eval(
        "km",
        repo_files,
        session,
        n_per_bin=args.n_per_bin,
        seed=args.seed,
        allow_leakage=args.allow_leakage,
    )
    df_kc_eval, kc_seqs, kc_leak = _build_param_eval(
        "kcat",
        repo_files,
        session,
        n_per_bin=args.n_per_bin,
        seed=args.seed + 1,
        allow_leakage=args.allow_leakage,
    )

    if not df_km_eval.empty:
        df_km_eval.to_csv(out_dir / "eval_brenda_km_ood.csv", index=False)
    if not df_kc_eval.empty:
        df_kc_eval.to_csv(out_dir / "eval_brenda_kcat_ood.csv", index=False)

    # Leakage audit vs OpenBiGG-Kinetics unique proteins
    prot_path = out_dir / "openbigg_unique_proteins.csv"
    audit_summary: dict[str, Any] = {}
    if prot_path.exists():
        df_prot = pd.read_csv(prot_path)
        all_eval_seqs = (
            set(km_seqs)
            | set(kc_seqs)
            | set(df_km_eval["sequence"] if not df_km_eval.empty else [])
            | set(df_kc_eval["sequence"] if not df_kc_eval.empty else [])
        )
        df_prot["in_catpred_db_seq"] = df_prot["sequence"].isin(all_eval_seqs)
        df_prot[["uniprot_id", "species_key", "gene_id", "in_catpred_db_seq"]].to_csv(
            out_dir / "openbigg_leakage_audit.csv", index=False
        )
        audit_summary = {
            "total_openbigg_proteins": int(len(df_prot)),
            "exact_seq_in_eval_or_train_cache": int(df_prot["in_catpred_db_seq"].sum()),
            "novel_protein_fraction": round(1.0 - float(df_prot["in_catpred_db_seq"].mean()), 4),
        }

    summary = {
        "data_source": data_source,
        "repo_csvs_discovered": len(repo_files),
        "sample_repo_paths": [p for p, _ in repo_files[:15]],
        "eval_km_rows": int(len(df_km_eval)),
        "eval_km_bins": df_km_eval["seq_id_bin"].value_counts().to_dict() if not df_km_eval.empty else {},
        "eval_kcat_rows": int(len(df_kc_eval)),
        "eval_kcat_bins": df_kc_eval["seq_id_bin"].value_counts().to_dict() if not df_kc_eval.empty else {},
        "km_leakage_check": km_leak,
        "kcat_leakage_check": kc_leak,
        "leakage_audit": audit_summary,
    }
    (out_dir / "eval_manifest_summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print("[Eval] Summary:", json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
