"""Model definitions, bulk UniProt fetcher, and MetaNetX SMILES resolver for OpenBiGG-Kinetics."""

from __future__ import annotations

import json
import re
import time
from pathlib import Path
from typing import Any

import requests

from track2.ecoli_core_constants import FALLBACK_SMILES

ROOT = Path(__file__).resolve().parent.parent
CACHE_DIR = ROOT / "data" / "cache"
MODELS_DIR = CACHE_DIR / "models"
MNX_DIR = CACHE_DIR / "metanetx"

SPECIES_CONFIGS: dict[str, dict[str, Any]] = {
    "ecoli_iML1515": {
        "species": "Escherichia coli",
        "model_id": "iML1515",
        "urls": ["http://bigg.ucsd.edu/static/models/iML1515.json"],
        "filename": "iML1515.json",
        "taxid": 83333,
        "gene_key": "gene_oln",
        "compartments": {"c", "p"},
        "preferred_comp": "c",
        "subsystem_filter": None,
    },
    "yeast_Yeast9": {
        "species": "Saccharomyces cerevisiae",
        "model_id": "Yeast9",
        "urls": [
            "https://raw.githubusercontent.com/SysBioChalmers/yeast-GEM/v9.1.1/model/yeast-GEM.xml",
            "http://bigg.ucsd.edu/static/models/iMM904.json",
        ],
        "filename": "yeast-GEM.xml",
        "taxid": 559292,
        "gene_key": "gene_oln",
        "compartments": {"c", "m"},
        "preferred_comp": "c",
        "subsystem_filter": None,
    },
    "human_RECON1_core": {
        "species": "Homo sapiens",
        "model_id": "RECON1_core",
        "urls": ["http://bigg.ucsd.edu/static/models/RECON1.json"],
        "filename": "RECON1.json",
        "taxid": 9606,
        "gene_key": "xref_geneid",
        "compartments": {"c", "m"},
        "preferred_comp": "c",
        "subsystem_filter": (
            "glycolysis", "citric acid", "tca", "pentose phosphate",
            "oxidative phosphorylation", "pyruvate", "glutamate", "alanine",
            "aspartate", "arginine", "proline", "glycine", "serine", "threonine",
            "cysteine", "methionine", "valine", "leucine", "isoleucine",
            "phenylalanine", "tyrosine", "tryptophan", "histidine", "lysine",
            "urea cycle", "nucleotide", "purine", "pyrimidine", "fatty acid oxidation",
            "beta-oxidation", "folate", "tryptophan", "glutathione",
        ),
    },
}


def download_file(url: str, dest: Path, session: requests.Session, timeout: int = 120) -> Path:
    dest.parent.mkdir(parents=True, exist_ok=True)
    if dest.exists() and dest.stat().st_size > 1000:
        return dest
    with session.get(url, stream=True, timeout=timeout) as r:
        r.raise_for_status()
        tmp = dest.with_suffix(dest.suffix + ".tmp")
        with tmp.open("wb") as fh:
            for chunk in r.iter_content(chunk_size=1 << 16):
                if chunk:
                    fh.write(chunk)
        tmp.replace(dest)
    return dest


def load_species_model(key: str, session: requests.Session) -> tuple[Any, str]:
    import cobra

    cfg = SPECIES_CONFIGS[key]
    last_err: Exception | None = None
    for url in cfg["urls"]:
        fname = url.rsplit("/", 1)[-1]
        dest = MODELS_DIR / fname
        try:
            download_file(url, dest, session, timeout=180)
            model = cobra.io.load_json_model(str(dest)) if dest.suffix == ".json" else cobra.io.read_sbml_model(str(dest))
            return model, fname
        except Exception as exc:
            last_err = exc
    raise RuntimeError(f"Failed to download/load model for {key}: {last_err}")


def fetch_uniprot_map(taxid: int, gene_key: str, session: requests.Session) -> dict[str, dict[str, Any]]:
    """Fetch reviewed UniProt proteome once (cached in data/cache/) and index by gene key."""
    CACHE_DIR.mkdir(parents=True, exist_ok=True)
    tsv_path = CACHE_DIR / f"uniprot_{taxid}.tsv"
    if not (tsv_path.exists() and tsv_path.stat().st_size > 1000):
        url = (
            f"https://rest.uniprot.org/uniprotkb/stream"
            f"?query=organism_id:{taxid}+AND+reviewed:true"
            f"&format=tsv&fields=accession,gene_oln,gene_primary,xref_geneid,sequence,mass,ec"
        )
        t0 = time.perf_counter()
        download_file(url, tsv_path, session, timeout=180)
        print(f"  [UniProt] Downloaded taxid={taxid} in {time.perf_counter()-t0:.1f}s", flush=True)

    mapping: dict[str, dict[str, Any]] = {}
    with tsv_path.open("r", encoding="utf-8") as fh:
        header = fh.readline().rstrip("\n").split("\t")
        for line in fh:
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 7:
                continue
            acc, gene_oln, gene_primary, geneid, seq, mass, ec = parts[:7]
            seq = seq.strip()
            if not acc or not seq:
                continue
            try:
                mw_kda = round(float(mass.replace(",", "")) / 1000.0, 3)
            except ValueError:
                mw_kda = float("nan")
            entry = {
                "uniprot_id": acc.strip(),
                "gene_primary": gene_primary.strip(),
                "sequence": seq,
                "mw_kda": mw_kda,
                "ec_number": ec.strip(),
            }
            raw_keys = gene_oln if gene_key == "gene_oln" else geneid
            for tok in re.split(r"[\s;,]+", raw_keys.strip()):
                if tok and tok not in mapping:
                    mapping[tok] = entry
    return mapping


def build_metanetx_smiles_index(session: requests.Session) -> dict[str, str]:
    """Stream MetaNetX chem_xref.tsv + chem_prop.tsv to index BiGG/KEGG/ChEBI -> SMILES."""
    MNX_DIR.mkdir(parents=True, exist_ok=True)
    idx_file = CACHE_DIR / "mnx_smiles_index.json"
    if idx_file.exists() and idx_file.stat().st_size > 10_000:
        return json.loads(idx_file.read_text(encoding="utf-8"))

    prop_path = MNX_DIR / "chem_prop.tsv"
    xref_path = MNX_DIR / "chem_xref.tsv"
    print("  [MetaNetX] Downloading chem_prop.tsv & chem_xref.tsv (one-time cache)...", flush=True)
    download_file("https://www.metanetx.org/ftp/latest/chem_prop.tsv", prop_path, session, timeout=240)
    download_file("https://www.metanetx.org/ftp/latest/chem_xref.tsv", xref_path, session, timeout=240)

    mnx_to_smiles: dict[str, str] = {}
    with prop_path.open("r", encoding="utf-8", errors="ignore") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) >= 9 and parts[8].strip():
                mnx_to_smiles[parts[0].strip()] = parts[8].strip()

    index: dict[str, str] = {}
    prefixes = ("bigg.metabolite:", "biggM:", "bigg:", "kegg.compound:", "keggC:", "chebi:", "CHEBI:")
    with xref_path.open("r", encoding="utf-8", errors="ignore") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 2:
                continue
            xref, mnx_id = parts[0].strip(), parts[1].strip()
            smi = mnx_to_smiles.get(mnx_id)
            if not smi:
                continue
            if xref.startswith(prefixes):
                index[xref] = smi
                if xref.startswith(("bigg.metabolite:", "biggM:", "bigg:")):
                    bare = xref.split(":", 1)[1]
                    index.setdefault(f"bigg:{bare}", smi)
                elif xref.startswith(("kegg.compound:", "keggC:")):
                    index.setdefault(f"kegg:{xref.split(':', 1)[1]}", smi)
                elif xref.lower().startswith("chebi:"):
                    index.setdefault(f"chebi:{xref.split(':', 1)[1]}", smi)

    # Seed with Step 1 curated fallbacks & PubChem-verified e_coli_core map
    for k, v in FALLBACK_SMILES.items():
        index.setdefault(f"bigg:{k}", v)
    s1_map = ROOT / "data" / "track2" / "ecoli_core_mapping_summary.json"
    if s1_map.exists():
        data = json.loads(s1_map.read_text(encoding="utf-8")).get("metabolite_smiles_map", {})
        for met_id, info in data.items():
            bare = re.sub(r"_[ce]$", "", met_id)
            index.setdefault(f"bigg:{bare}", info["smiles"])

    idx_file.write_text(json.dumps(index), encoding="utf-8")
    print(f"  [MetaNetX] Indexed {len(index)} xref->SMILES entries.", flush=True)
    return index
