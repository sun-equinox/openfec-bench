"""Fetch authoritative external datasets into data/cache/external/ (idempotent)."""

from __future__ import annotations

import argparse
import importlib.metadata
import json
import os
import sys
import time
import urllib.request
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

CACHE_DIR = ROOT / "data" / "cache" / "external"
GE2_DIR = CACHE_DIR / "gotenzymes2"

RAW_FILES: dict[str, str] = {
    "iCH360_cobrak.json": "https://raw.githubusercontent.com/klamt-lab/COBRA-k/main/cobrak/data/iCH360_cobrak.json",
    "Bennett_2009_full_data.json": "https://raw.githubusercontent.com/klamt-lab/COBRA-k/main/examples/common_needed_external_resources/Bennett_2009_full_data.json",
    "Schmidt_2016_full_data.json": "https://raw.githubusercontent.com/klamt-lab/COBRA-k/main/examples/common_needed_external_resources/Schmidt_2016_full_data.json",
    "schmidt_2016_mass_abundance_mapped_NNLS.csv": "https://raw.githubusercontent.com/klamt-lab/COBRA-k/main/examples/common_needed_external_resources/schmidt_2016_mass_abundance_mapped_NNLS.csv",
    "bigg_models_metabolites.json": "https://raw.githubusercontent.com/klamt-lab/COBRA-k/main/examples/common_needed_external_resources/bigg_models_metabolites.json",
    "Escherichia_coli_iCH360.json": "https://raw.githubusercontent.com/marco-corrao/iCH360/main/Model/iCH360/Escherichia_coli_iCH360.json",
    "apparent_turnover_numbers.csv": "https://raw.githubusercontent.com/marco-corrao/iCH360/main/Parameters/apparent_turnover_numbers/apparent_turnover_numbers.csv",
    "drg0_prime_mean.csv": "https://raw.githubusercontent.com/marco-corrao/iCH360/main/Parameters/thermodynamics/gibbs_free_energies_of_reaction/drg0_prime_mean.csv",
    "millard_data_1mM.txt": "https://raw.githubusercontent.com/MetaSys-LISBP/acetate_regulation/master/model/cps/data_1mM.txt",
    "millard_data_10mM.txt": "https://raw.githubusercontent.com/MetaSys-LISBP/acetate_regulation/master/model/cps/data_10mM.txt",
    "millard_data_30mM.txt": "https://raw.githubusercontent.com/MetaSys-LISBP/acetate_regulation/master/model/cps/data_30mM.txt",
    "ishii2007_tidy.csv": "https://raw.githubusercontent.com/biosustain/EcoliKineticBenchmark/master/data/datasets/ishii2007_tidy.csv",
    "long2019_tidy.csv": "https://raw.githubusercontent.com/biosustain/EcoliKineticBenchmark/master/data/datasets/long2019_tidy.csv",
    "nicolas2007_tidy.csv": "https://raw.githubusercontent.com/biosustain/EcoliKineticBenchmark/master/data/datasets/nicolas2007_tidy.csv",
    "usui2012_tidy.csv": "https://raw.githubusercontent.com/biosustain/EcoliKineticBenchmark/master/data/datasets/usui2012_tidy.csv",
    "yao2011_tidy.csv": "https://raw.githubusercontent.com/biosustain/EcoliKineticBenchmark/master/data/datasets/yao2011_tidy.csv",
}

# Exact strain-level KEGG organism codes verified against GotEnzymes2 API
BIGG_TO_KEGG_ORG: dict[str, str] = {
    "e_coli_core": "eco",
    "iML1515": "eco",
    "iAB_RBC_283": "hsa",
    "iIT341": "hpy",
    "iAF692": "mba",
    "iSB619": "sau",
    "iNF517": "llm",
    "iHN637": "clj",
    "iNJ661": "mtu",
    "iYO844": "bsu",
    "iMM904": "sce",
    "STM_v1_0": "stm",
    "iYL1228": "kpn",
    "iJN1463": "ppu",
}

GE2_API = "https://digitallifethu.com/api/v2/gotenzymes/enzymes"
try:
    from openfec import __version__ as _PKG_VERSION
except Exception:
    try:
        _PKG_VERSION = importlib.metadata.version("openfec-bench")
    except importlib.metadata.PackageNotFoundError:
        _PKG_VERSION = "0.2.0"
USER_AGENT = f"OpenFEC-Bench/{_PKG_VERSION}"
UA = {"User-Agent": USER_AGENT}


def _get_json(url: str, timeout: int = 30, retries: int = 3) -> dict:
    last_err: Exception | None = None
    for attempt in range(retries):
        try:
            req = urllib.request.Request(url, headers=UA)
            with urllib.request.urlopen(req, timeout=timeout) as r:
                return json.loads(r.read().decode("utf-8"))
        except Exception as e:
            last_err = e
            time.sleep(1.5 * (attempt + 1))
    raise RuntimeError(f"Failed GET {url}: {last_err}")


def fetch_raw_files() -> None:
    CACHE_DIR.mkdir(parents=True, exist_ok=True)
    for name, url in RAW_FILES.items():
        dest = CACHE_DIR / name
        if dest.exists() and dest.stat().st_size > 100:
            print(f"[CACHED] {name} ({dest.stat().st_size} bytes)", flush=True)
            continue
        req = urllib.request.Request(url, headers=UA)
        with urllib.request.urlopen(req, timeout=60) as r:
            data = r.read()
        dest.write_bytes(data)
        print(f"[OK] {name} ({len(data)} bytes)", flush=True)


def fetch_gotenzymes2_org(org: str, page_size: int = 500) -> Path:
    GE2_DIR.mkdir(parents=True, exist_ok=True)
    dest = GE2_DIR / f"{org}.json"
    if dest.exists() and dest.stat().st_size > 1000:
        cached = json.loads(dest.read_text(encoding="utf-8"))
        print(f"[CACHED] GE2:{org} ({len(cached)} rows)", flush=True)
        return dest

    rows: list[dict] = []
    page = 1
    total: int | None = None
    while True:
        url = (
            f"{GE2_API}?filters[organism]={org}"
            f"&pagination[page]={page}&pagination[pageSize]={page_size}"
        )
        obj = _get_json(url, timeout=30, retries=3)
        batch = obj.get("enzymes", [])
        if total is None:
            total = int(obj.get("totalCount") or 0)
        if not batch:
            break
        rows.extend(batch)
        if len(rows) >= total or len(batch) < page_size:
            break
        page += 1
        time.sleep(0.08)

    dest.write_text(json.dumps(rows), encoding="utf-8")
    print(f"[OK] GE2:{org} fetched {len(rows)}/{total} rows ({page} pages)", flush=True)
    return dest


def fetch_all_bigg_models(models_dir: Path | None = None) -> None:
    from openfec.multispecies import BIGG_SPECIES_CATALOG

    default_ext = (ROOT / "data" / "cache" / "external").resolve()
    if models_dir is None:
        models_dir = (ROOT / "data" / "cache" / "models") if CACHE_DIR.resolve() == default_ext else (CACHE_DIR / "models")
    models_dir.mkdir(parents=True, exist_ok=True)

    for mid, info in BIGG_SPECIES_CATALOG.items():
        url = str(info.get("url") or "").strip()
        if not url:
            print(f"[MODEL BUNDLED] {mid}", flush=True)
            continue
        dest = models_dir / f"{mid}.json"
        if dest.exists() and dest.stat().st_size > 1000:
            print(f"[MODEL CACHED] {mid} -> {dest}", flush=True)
            continue
        try:
            req = urllib.request.Request(url, headers=UA)
            with urllib.request.urlopen(req, timeout=120) as r:
                data = r.read()
            tmp = dest.with_suffix(f".json.{os.getpid()}.tmp")
            tmp.write_bytes(data)
            os.replace(tmp, dest)
            print(f"[MODEL OK] {mid} ({len(data)} bytes) -> {dest}", flush=True)
        except Exception as e:
            print(f"[MODEL WARN] {mid}: {e}", flush=True)


def main(argv: list[str] | None = None) -> None:
    global CACHE_DIR, GE2_DIR
    parser = argparse.ArgumentParser(description="Fetch authoritative external benchmark datasets.")
    parser.add_argument(
        "--out-dir",
        type=Path,
        default=CACHE_DIR,
        help=f"Cache output directory (default: {CACHE_DIR}).",
    )
    args = parser.parse_args(argv)
    CACHE_DIR = args.out_dir.resolve()
    GE2_DIR = CACHE_DIR / "gotenzymes2"

    fetch_raw_files()
    unique_orgs = sorted(set(BIGG_TO_KEGG_ORG.values()))
    for org in unique_orgs:
        fetch_gotenzymes2_org(org)
    fetch_all_bigg_models()
    print(f"[DONE] All external raw assets cached under {CACHE_DIR}", flush=True)


if __name__ == "__main__":
    main()
