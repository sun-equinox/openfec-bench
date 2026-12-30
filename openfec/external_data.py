"""Read-only loaders for curated authoritative external datasets under data/external/."""

from __future__ import annotations

import json
import os
import re
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
DATA_DIR_HINT = (
    "Run from a cloned OpenFEC-Bench repository (`pip install -e .`), "
    "or set the OPENFEC_DATA_DIR environment variable to your `data/` directory."
)


def resolve_data_dir() -> Path:
    """Resolve the OpenFEC-Bench ``data/`` directory, honoring ``OPENFEC_DATA_DIR``."""
    env_val = os.environ.get("OPENFEC_DATA_DIR", "").strip()
    if env_val:
        candidate = Path(env_val).expanduser().resolve()
        if (candidate / "data").is_dir() and not (candidate / "external").is_dir():
            return candidate / "data"
        return candidate
    return ROOT / "data"


EXTERNAL_DIR = resolve_data_dir() / "external"


def _resolve_external_path(default_path: Path, path: Path | None) -> Path:
    if path is not None:
        return Path(path)
    if os.environ.get("OPENFEC_DATA_DIR", "").strip():
        return resolve_data_dir() / "external" / default_path.name
    return default_path

CONC_CSV = EXTERNAL_DIR / "metabolite_conc_curated.csv"
ICH360_KINETICS_CSV = EXTERNAL_DIR / "ich360_curated_kinetics.csv"
ICH360_MODEL_JSON = EXTERNAL_DIR / "ich360_model.json"
ICH360_COBRAK_JSON = EXTERNAL_DIR / "ich360_cobrak_model.json"
GOTENZYMES2_CSV = EXTERNAL_DIR / "gotenzymes2_bigg_kinetics.csv"
SCHMIDT_CSV = EXTERNAL_DIR / "proteome_ecoli_schmidt.csv"
EXP_VAL_CSV = EXTERNAL_DIR / "exp_validation_ecoli.csv"
COVERAGE_JSON = EXTERNAL_DIR / "external_coverage_report.json"

_COMP_SUFFIX_RE = re.compile(r"(?:_[a-z]\d?|\[[a-zA-Z0-9_]+\])$")


def strip_compartment(met_id: str) -> str:
    """Strip a trailing BiGG ('_c'), ModelSEED ('_c0'), or bracket ('[c]') compartment suffix."""
    return _COMP_SUFFIX_RE.sub("", str(met_id).strip())


def load_curated_concentrations(
    organism: str = "ecoli",
    *,
    path: Path | None = None,
    include_base_ids: bool = False,
) -> dict[str, float]:
    """Load curated intracellular metabolite concentrations (mM) as {met_id_c: x_mM}.

    Parameters
    ----------
    organism:
        One of ``"ecoli"``, ``"yeast"``, ``"mammalian"``, or ``"all"``.
    include_base_ids:
        If True, also populate compartment-stripped ``bigg_id`` keys when absent.
    """
    src = _resolve_external_path(CONC_CSV, path)
    if not src.exists():
        raise FileNotFoundError(f"Curated concentration file not found: {src}. {DATA_DIR_HINT}")
    df = pd.read_csv(src)
    org = organism.strip().lower()
    if org != "all":
        df = df[df["organism"].str.lower() == org]
    out: dict[str, float] = {}
    for _, row in df.iterrows():
        val = row.get("x_mM")
        if pd.isna(val) or float(val) <= 0.0:
            continue
        met_c = str(row["met_id_c"]).strip()
        if met_c and met_c not in out:
            out[met_c] = float(val)
    if include_base_ids:
        for _, row in df.iterrows():
            val = row.get("x_mM")
            if pd.isna(val) or float(val) <= 0.0:
                continue
            bid = str(row["bigg_id"]).strip()
            if bid and bid not in out:
                out[bid] = float(val)
    return out


def load_domain_median_concentration(
    organism: str = "ecoli",
    *,
    path: Path | None = None,
) -> float:
    """Compute the median curated metabolite concentration (mM) for ``organism`` dynamically.

    Uses ``metabolite_conc_curated.csv`` (Bennett 2009 + Park 2016) so uncovered
    metabolites fall back to a physiological domain median (e.g. ecoli ~ 0.188 mM,
    yeast ~ 0.277 mM, mammalian ~ 0.307 mM) instead of a hardcoded 1.0 mM constant.
    """
    conc_map = load_curated_concentrations(organism, path=path, include_base_ids=False)
    if not conc_map:
        raise ValueError(f"No positive curated concentrations found for organism={organism!r}")
    return float(np.median(list(conc_map.values())))


def lookup_concentration(
    met_id: str,
    conc_map: dict[str, float],
    default: float = 1.0,
) -> float:
    """Look up a metabolite concentration by exact ID, cytosolic ID, or base BiGG ID."""
    mid = str(met_id).strip()
    if mid in conc_map:
        return float(conc_map[mid])
    base = strip_compartment(mid)
    if f"{base}_c" in conc_map:
        return float(conc_map[f"{base}_c"])
    if base in conc_map:
        return float(conc_map[base])
    return float(default)


def load_ich360_kinetics(path: Path | None = None) -> pd.DataFrame:
    """Load curated experimental iCH360-COBRA-k kinetics (kcat_s1, km_mM, mw_kda, dG0_kJ_mol)."""
    src = _resolve_external_path(ICH360_KINETICS_CSV, path)
    if not src.exists():
        raise FileNotFoundError(f"iCH360 kinetics file not found: {src}. {DATA_DIR_HINT}")
    return pd.read_csv(src)


def load_gotenzymes2_kinetics(
    model_id: str | None = None,
    *,
    path: Path | None = None,
) -> pd.DataFrame:
    """Load GotEnzymes2 precomputed kinetics mapped onto BiGG models."""
    src = _resolve_external_path(GOTENZYMES2_CSV, path)
    if not src.exists():
        raise FileNotFoundError(f"GotEnzymes2 kinetics file not found: {src}. {DATA_DIR_HINT}")
    df = pd.read_csv(src)
    if model_id is not None:
        df = df[df["model_id"] == model_id].copy()
    return df


def load_schmidt_proteome(
    condition: str | None = None,
    *,
    path: Path | None = None,
) -> pd.DataFrame:
    """Load Schmidt et al. (2016) E. coli mass abundance table (g/gDW)."""
    src = _resolve_external_path(SCHMIDT_CSV, path)
    if not src.exists():
        raise FileNotFoundError(f"Schmidt 2016 proteome file not found: {src}. {DATA_DIR_HINT}")
    df = pd.read_csv(src)
    if condition is not None:
        df = df[df["condition"] == condition].copy()
    return df


def load_exp_validation_data(
    dataset: str | None = None,
    *,
    path: Path | None = None,
) -> pd.DataFrame:
    """Load experimental E. coli overflow/perturbation validation data."""
    src = _resolve_external_path(EXP_VAL_CSV, path)
    if not src.exists():
        raise FileNotFoundError(f"Experimental validation file not found: {src}. {DATA_DIR_HINT}")
    df = pd.read_csv(src)
    if dataset is not None:
        df = df[df["dataset"] == dataset].copy()
    return df


def load_coverage_report(path: Path | None = None) -> dict[str, Any]:
    """Load the Stage 1A external coverage & local-vs-external discrepancy report."""
    src = _resolve_external_path(COVERAGE_JSON, path)
    if not src.exists():
        raise FileNotFoundError(f"External coverage report not found: {src}. {DATA_DIR_HINT}")
    return json.loads(src.read_text(encoding="utf-8"))
