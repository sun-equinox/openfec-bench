"""Build anti-leakage BRENDA/SABIO-RK OOD eval benchmark from official CatPred-DB."""

from __future__ import annotations

import json
import sys
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
import requests

ROOT = Path(__file__).resolve().parent.parent
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

CACHE_DIR = ROOT / "data" / "cache" / "catpred_db"
OUT_DIR = ROOT / "data" / "openbigg_kinetics"
HF_API = "https://huggingface.co/api/datasets/RosettaCommons/CatPred-DB"
GH_API = "https://api.github.com/repos/maranasgroup/CatPred-DB/git/trees/main?recursive=1"


def _download_bytes(url: str, dest: Path, session: requests.Session) -> Path:
    dest.parent.mkdir(parents=True, exist_ok=True)
    if dest.exists() and dest.stat().st_size > 200:
        return dest
    r = session.get(url, timeout=90)
    r.raise_for_status()
    dest.write_bytes(r.content)
    return dest


def _list_repo_csvs(session: requests.Session) -> list[tuple[str, str]]:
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
    param: str, repo_files: list[tuple[str, str]], session: requests.Session, n_per_bin: int = 160, seed: int = 42
) -> tuple[pd.DataFrame, set[str]]:
    rng = np.random.default_rng(seed)
    matched = [
        (p, u) for p, u in repo_files
        if param in p.lower() and not (param == "km" and "kcat" in p.lower() and "km" not in p.lower().replace("kcat", ""))
    ]
    # Prioritize held-out / cluster test files
    test_files = [(p, u) for p, u in matched if ("test" in p.lower() or "ood" in p.lower() or "cluster" in p.lower())]
    if not test_files:
        test_files = matched[:4]

    frames: list[pd.DataFrame] = []
    train_seqs: set[str] = set()
    for rel, url in test_files[:10]:
        local = _download_bytes(url, CACHE_DIR / rel.replace("/", "_"), session)
        try:
            raw = pd.read_csv(local)
        except Exception:
            continue
        if "train" in rel.lower():
            low = {c.lower(): c for c in raw.columns}
            if "sequence" in low:
                train_seqs.update(raw[low["sequence"]].dropna().astype(str).str.strip())
            continue
        norm = _normalize_eval_df(raw, param, _infer_bin(rel), rel)
        if not norm.empty:
            frames.append(norm)

    if not frames:
        return pd.DataFrame(), train_seqs

    combined = pd.concat(frames, ignore_index=True).drop_duplicates(subset=["sequence", "SMILES", "seq_id_bin"])
    sampled_parts = []
    for sbin, g in combined.groupby("seq_id_bin"):
        take = min(n_per_bin, len(g))
        idx = rng.choice(len(g), size=take, replace=False) if len(g) > take else np.arange(len(g))
        sampled_parts.append(g.iloc[idx])
    out = pd.concat(sampled_parts, ignore_index=True)
    out.insert(0, "pair_id", [f"eval_{param}_{i:05d}" for i in range(len(out))])
    return out, train_seqs


def main() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    session = requests.Session()
    session.headers.update({"User-Agent": "OpenFEC-Bench/0.3 (anti-leakage)"})
    repo_files = _list_repo_csvs(session)
    if not repo_files:
        raise RuntimeError("No CSV files discovered in CatPred-DB.")

    df_km_eval, km_seqs = _build_param_eval("km", repo_files, session, n_per_bin=160, seed=42)
    df_kc_eval, kc_seqs = _build_param_eval("kcat", repo_files, session, n_per_bin=160, seed=43)

    if not df_km_eval.empty:
        df_km_eval.to_csv(OUT_DIR / "eval_brenda_km_ood.csv", index=False)
    if not df_kc_eval.empty:
        df_kc_eval.to_csv(OUT_DIR / "eval_brenda_kcat_ood.csv", index=False)

    # Leakage audit vs OpenBiGG-Kinetics unique proteins
    prot_path = OUT_DIR / "openbigg_unique_proteins.csv"
    audit_summary: dict[str, Any] = {}
    if prot_path.exists():
        df_prot = pd.read_csv(prot_path)
        all_eval_seqs = set(km_seqs) | set(kc_seqs) | set(df_km_eval["sequence"] if not df_km_eval.empty else []) | set(df_kc_eval["sequence"] if not df_kc_eval.empty else [])
        df_prot["in_catpred_db_seq"] = df_prot["sequence"].isin(all_eval_seqs)
        df_prot[["uniprot_id", "species_key", "gene_id", "in_catpred_db_seq"]].to_csv(OUT_DIR / "openbigg_leakage_audit.csv", index=False)
        audit_summary = {
            "total_openbigg_proteins": int(len(df_prot)),
            "exact_seq_in_eval_or_train_cache": int(df_prot["in_catpred_db_seq"].sum()),
            "novel_protein_fraction": round(1.0 - float(df_prot["in_catpred_db_seq"].mean()), 4),
        }

    summary = {
        "repo_csvs_discovered": len(repo_files),
        "sample_repo_paths": [p for p, _ in repo_files[:15]],
        "eval_km_rows": int(len(df_km_eval)),
        "eval_km_bins": df_km_eval["seq_id_bin"].value_counts().to_dict() if not df_km_eval.empty else {},
        "eval_kcat_rows": int(len(df_kc_eval)),
        "eval_kcat_bins": df_kc_eval["seq_id_bin"].value_counts().to_dict() if not df_kc_eval.empty else {},
        "leakage_audit": audit_summary,
    }
    (OUT_DIR / "eval_manifest_summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print("[Eval] Summary:", json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
