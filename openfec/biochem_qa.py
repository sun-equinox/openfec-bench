"""Biochemical data integrity and QA utilities for OpenFEC-Bench.

Provides offline-safe validation of:
- Metabolite SMILES (syntax, RDKit sanitization, pseudo-atoms/wildcards,
  canonical SMILES & InChIKey, formal charge / pH 7.4 ionization, chirality,
  and cross-metabolite SMILES/InChIKey collisions).
- Enzyme sequences & UniProt metadata (accession format, standard vs.
  selenocysteine/ambiguous amino acids, sequence length & monomeric MW/AA
  consistency, EC number format, and pdbpath<->sequence bijection).
- Kinetic constants (kcat, Km, MW, Topt, Tm) and metabolite concentration
  physical bounds and key uniqueness.

All functions work cleanly offline without RDKit (falling back to pure-Python
checks) and automatically enable full RDKit sanitization, InChIKey, chirality,
and pH 7.4 SMARTS ionization audits when RDKit is installed.
"""

from __future__ import annotations

import math
import re
from dataclasses import asdict, dataclass, field
from typing import Any

import pandas as pd

try:
    from rdkit import Chem, RDLogger  # type: ignore[import-not-found]
    from rdkit.Chem import Descriptors  # type: ignore[import-not-found]

    RDLogger.DisableLog("rdApp.*")
    HAS_RDKIT = True
except Exception:  # pragma: no cover - environment dependent
    Chem = None  # type: ignore[assignment]
    Descriptors = None  # type: ignore[assignment]
    HAS_RDKIT = False

STANDARD_AA: frozenset[str] = frozenset("ACDEFGHIKLMNPQRSTVWY")
RARE_BIOLOGICAL_AA: frozenset[str] = frozenset("UO")  # Selenocysteine, Pyrrolysine
AMBIGUOUS_AA: frozenset[str] = frozenset("BZXJ*")

UNIPROT_ACC_RE = re.compile(
    r"^(?:[OPQ][0-9][A-Z0-9]{3}[0-9]|[A-NR-Z][0-9](?:[A-Z][A-Z0-9]{2}[0-9]){1,2})(?:-\d+)?$"
)
EC_TOKEN_RE = re.compile(r"^\d+\.(?:\d+|-)\.(?:\d+|-)\.(?:\d+|n\d+|-)$")
WILDCARD_RE = re.compile(r"\*")
SBML_GENERIC_ID_RE = re.compile(r"^[a-z]_\d+$")

# Approximate average residue mass (kDa/aa) bounds for monomeric polypeptides
MIN_KDA_PER_AA = 0.085
MAX_KDA_PER_AA = 0.145


@dataclass
class SmilesCheckResult:
    """Validation result for a single SMILES (or dot-separated reactant SMILES)."""

    smiles: str
    valid: bool
    has_wildcard: bool = False
    is_empty: bool = False
    n_components: int = 0
    canonical_smiles: str | None = None
    inchikey: str | None = None
    formal_charge: int | None = None
    mol_weight: float | None = None
    unassigned_chiral_centers: int | None = None
    protonated_acid_groups: int | None = None
    unprotonated_aliphatic_amines: int | None = None
    issues: list[str] = field(default_factory=list)

    def to_dict(self) -> dict[str, Any]:
        return asdict(self)


def _balanced_delimiters(s: str) -> bool:
    depth_paren = 0
    in_bracket = False
    for ch in s:
        if ch == "[":
            if in_bracket:
                return False
            in_bracket = True
        elif ch == "]":
            if not in_bracket:
                return False
            in_bracket = False
        elif not in_bracket:
            if ch == "(":
                depth_paren += 1
            elif ch == ")":
                depth_paren -= 1
                if depth_paren < 0:
                    return False
    return depth_paren == 0 and not in_bracket


def _rdkit_ph74_flags(mol: Any) -> tuple[int, int]:
    """Count neutral acidic groups (-COOH, -PO(OH)) and neutral aliphatic amines."""
    acid_count = 0
    for smarts in ("[CX3](=O)[OX2H1]", "[PX4](=O)[OX2H1]", "[SX4](=O)(=O)[OX2H1]"):
        patt = Chem.MolFromSmarts(smarts)
        if patt is not None:
            acid_count += len(mol.GetSubstructMatches(patt))
    amine_count = 0
    patt_amine = Chem.MolFromSmarts("[NX3;H2,H1,H0;!$(NC=O);!$(NS=O);!$(Nc);!$(N=*)][CX4]")
    if patt_amine is not None:
        amine_count = len(mol.GetSubstructMatches(patt_amine))
    return acid_count, amine_count


def validate_smiles(smiles: Any) -> SmilesCheckResult:
    """Validate a SMILES string (uses RDKit when available, pure-Python fallback otherwise)."""
    if smiles is None or (isinstance(smiles, float) and math.isnan(smiles)):
        return SmilesCheckResult(smiles="", valid=False, is_empty=True, issues=["empty_smiles"])
    s = str(smiles).strip()
    if not s or s.lower() == "nan":
        return SmilesCheckResult(smiles=s, valid=False, is_empty=True, issues=["empty_smiles"])

    issues: list[str] = []
    has_wildcard = bool(WILDCARD_RE.search(s))
    if has_wildcard:
        issues.append("contains_wildcard_pseudoatom")

    parts = [p for p in s.split(".") if p]
    if not _balanced_delimiters(s):
        issues.append("unbalanced_brackets_or_parens")
        return SmilesCheckResult(
            smiles=s, valid=False, has_wildcard=has_wildcard, n_components=len(parts), issues=issues
        )

    if not HAS_RDKIT:
        # Pure-Python structural sanity fallback
        valid = not bool(re.search(r"\s", s))
        if not valid:
            issues.append("contains_whitespace")
        return SmilesCheckResult(
            smiles=s,
            valid=valid,
            has_wildcard=has_wildcard,
            n_components=len(parts),
            issues=issues,
        )

    mol = Chem.MolFromSmiles(s)
    if mol is None:
        issues.append("rdkit_parse_failed")
        return SmilesCheckResult(
            smiles=s, valid=False, has_wildcard=has_wildcard, n_components=len(parts), issues=issues
        )

    canon = Chem.MolToSmiles(mol, canonical=True, isomericSmiles=True)
    ik: str | None = None
    if not has_wildcard:
        try:
            ik = Chem.MolToInchiKey(mol) or None
        except Exception:
            ik = None
    charge = int(Chem.GetFormalCharge(mol))
    mw = round(float(Descriptors.MolWt(mol)), 3)
    chiral = Chem.FindMolChiralCenters(mol, includeUnassigned=True)
    unassigned = sum(1 for _, label in chiral if label == "?")
    acid_n, amine_n = _rdkit_ph74_flags(mol)
    if unassigned > 0:
        issues.append(f"unassigned_chiral_centers:{unassigned}")
    if acid_n > 0 or amine_n > 0:
        issues.append(f"non_ph74_neutral_ionizable:acid={acid_n},amine={amine_n}")

    return SmilesCheckResult(
        smiles=s,
        valid=True,
        has_wildcard=has_wildcard,
        n_components=len(parts),
        canonical_smiles=canon,
        inchikey=ik,
        formal_charge=charge,
        mol_weight=mw,
        unassigned_chiral_centers=unassigned,
        protonated_acid_groups=acid_n,
        unprotonated_aliphatic_amines=amine_n,
        issues=issues,
    )


def validate_uniprot_accession(acc: Any) -> bool:
    """Return True if `acc` matches UniProtKB accession syntax."""
    if acc is None or (isinstance(acc, float) and math.isnan(acc)):
        return False
    return bool(UNIPROT_ACC_RE.match(str(acc).strip()))


def validate_ec_string(ec: Any) -> tuple[bool, list[str]]:
    """Validate a semicolon/space-delimited EC number string; empty is allowed as missing."""
    if ec is None or (isinstance(ec, float) and math.isnan(ec)):
        return True, []
    s = str(ec).strip()
    if not s or s.lower() == "nan":
        return True, []
    tokens = [t.strip() for t in re.split(r"[;,\s]+", s) if t.strip()]
    bad = [t for t in tokens if not EC_TOKEN_RE.match(t)]
    return len(bad) == 0, bad


def validate_protein_sequence(seq: Any, min_len: int = 30, max_len: int = 1022) -> dict[str, Any]:
    """Validate an amino-acid sequence and classify rare (U/O) vs. invalid residues."""
    if seq is None or (isinstance(seq, float) and math.isnan(seq)):
        return {"valid": False, "length": 0, "rare_aa": [], "invalid_chars": ["<empty>"], "in_plm_window": False}
    s = str(seq).strip().upper()
    if not s:
        return {"valid": False, "length": 0, "rare_aa": [], "invalid_chars": ["<empty>"], "in_plm_window": False}
    chars = set(s)
    rare = sorted(chars & RARE_BIOLOGICAL_AA)
    invalid = sorted(chars - STANDARD_AA - RARE_BIOLOGICAL_AA)
    return {
        "valid": len(invalid) == 0,
        "length": len(s),
        "rare_aa": rare,
        "invalid_chars": invalid,
        "in_plm_window": min_len <= len(s) <= max_len,
    }


def audit_smiles_table(
    df: pd.DataFrame,
    *,
    smiles_col: str = "SMILES",
    id_col: str | None = None,
    group_col: str | None = None,
) -> dict[str, Any]:
    """Audit all unique SMILES in a DataFrame for syntax, wildcards, chirality, pH 7.4, and collisions."""
    unique_smis = df[smiles_col].dropna().astype(str).unique().tolist()
    results: dict[str, SmilesCheckResult] = {s: validate_smiles(s) for s in unique_smis}

    empty_rows = int((df[smiles_col].isna() | (df[smiles_col].astype(str).str.strip() == "")).sum())
    invalid_smis = [s for s, r in results.items() if not r.valid]
    wildcard_smis = [s for s, r in results.items() if r.has_wildcard]
    invalid_rows = int(df[smiles_col].astype(str).isin(invalid_smis).sum()) + empty_rows
    wildcard_rows = int(df[smiles_col].astype(str).isin(wildcard_smis).sum())

    unassigned_chiral_unique = sum(
        1 for r in results.values() if r.unassigned_chiral_centers is not None and r.unassigned_chiral_centers > 0
    )
    non_ph74_unique = sum(
        1
        for r in results.values()
        if (r.protonated_acid_groups or 0) > 0 or (r.unprotonated_aliphatic_amines or 0) > 0
    )
    charged_unique = sum(1 for r in results.values() if r.formal_charge is not None and r.formal_charge != 0)
    neutral_unique = sum(1 for r in results.values() if r.formal_charge == 0)

    # Detect distinct metabolite IDs collapsing to the same canonical SMILES / InChIKey
    collisions: list[dict[str, Any]] = []
    if id_col and id_col in df.columns:
        groups = [("", df)] if not (group_col and group_col in df.columns) else list(df.groupby(group_col))
        for grp_name, sub in groups:
            key_to_ids: dict[str, set[str]] = {}
            key_to_smi: dict[str, str] = {}
            for mid, smi in zip(sub[id_col].astype(str), sub[smiles_col].astype(str)):
                res = results.get(smi)
                if res is None or not res.valid:
                    continue
                canon_key = res.inchikey or res.canonical_smiles or smi
                key_to_ids.setdefault(canon_key, set()).add(mid)
                key_to_smi.setdefault(canon_key, smi)
            for k, mids in sorted(key_to_ids.items()):
                if len(mids) > 1:
                    collisions.append(
                        {
                            "group": str(grp_name),
                            "key": k,
                            "ids": sorted(mids),
                            "sample_smiles": key_to_smi[k][:100],
                        }
                    )

    return {
        "has_rdkit": HAS_RDKIT,
        "n_rows": int(len(df)),
        "n_unique_smiles": len(unique_smis),
        "empty_rows": empty_rows,
        "invalid_unique": len(invalid_smis),
        "invalid_rows": invalid_rows,
        "invalid_samples": invalid_smis[:10],
        "wildcard_unique": len(wildcard_smis),
        "wildcard_rows": wildcard_rows,
        "wildcard_samples": wildcard_smis[:10],
        "unassigned_chiral_unique": unassigned_chiral_unique if HAS_RDKIT else None,
        "non_ph74_unique": non_ph74_unique if HAS_RDKIT else None,
        "charged_unique": charged_unique if HAS_RDKIT else None,
        "neutral_unique": neutral_unique if HAS_RDKIT else None,
        "id_structure_collisions": collisions,
        "n_id_structure_collisions": len(collisions),
    }


def detect_bare_id_collisions(
    df: pd.DataFrame, *, id_col: str = "substrate_id", bare_col: str = "substrate_bare"
) -> dict[str, Any]:
    """Detect collapsed bare metabolite IDs (e.g., Yeast9 s_XXXX stripped to 's')."""
    if id_col not in df.columns or bare_col not in df.columns:
        return {"n_collapsed_rows": 0, "collapsed_bare_ids": []}
    collapsed = []
    n_rows = 0
    for bare, grp in df.groupby(bare_col):
        uniq_ids = sorted(grp[id_col].astype(str).unique())
        sbml_ids = [u for u in uniq_ids if SBML_GENERIC_ID_RE.match(u)]
        if len(sbml_ids) > 1 and len(str(bare)) == 1:
            n_rows += int(len(grp))
            collapsed.append(
                {
                    "substrate_bare": str(bare),
                    "n_rows": int(len(grp)),
                    "n_unique_substrate_ids": len(uniq_ids),
                    "sample_ids": sbml_ids[:10],
                }
            )
    return {"n_collapsed_rows": n_rows, "collapsed_bare_ids": collapsed}


def audit_protein_table(df: pd.DataFrame) -> dict[str, Any]:
    """Audit UniProt accessions, sequences, MW/AA consistency, EC format, and pdbpath bijection."""
    bad_acc: list[str] = []
    bad_seq: list[dict[str, Any]] = []
    rare_aa_entries: list[dict[str, Any]] = []
    seq_len_mismatch = 0
    out_of_plm_window = 0
    mw_anomalies: list[dict[str, Any]] = []
    bad_ec: list[dict[str, Any]] = []

    for _, row in df.iterrows():
        uid = str(row.get("uniprot_id", ""))
        if not validate_uniprot_accession(uid):
            bad_acc.append(uid)
        seq = row.get("sequence", "")
        sres = validate_protein_sequence(seq)
        if not sres["valid"]:
            bad_seq.append({"uniprot_id": uid, "invalid_chars": sres["invalid_chars"]})
        if sres["rare_aa"]:
            rare_aa_entries.append(
                {
                    "uniprot_id": uid,
                    "species_key": str(row.get("species_key", "")),
                    "gene_name": str(row.get("gene_name", "")),
                    "rare_aa": sres["rare_aa"],
                    "seq_len": sres["length"],
                }
            )
        if "seq_len" in df.columns and pd.notna(row.get("seq_len")):
            if int(row["seq_len"]) != sres["length"]:
                seq_len_mismatch += 1
        if not sres["in_plm_window"]:
            out_of_plm_window += 1
        if "mw_kda" in df.columns and sres["length"] > 0:
            mw = row.get("mw_kda")
            if pd.isna(mw) or float(mw) <= 0:
                mw_anomalies.append({"uniprot_id": uid, "mw_kda": None, "seq_len": sres["length"]})
            else:
                ratio = float(mw) / float(sres["length"])
                if not (MIN_KDA_PER_AA <= ratio <= MAX_KDA_PER_AA):
                    mw_anomalies.append(
                        {"uniprot_id": uid, "mw_kda": float(mw), "seq_len": sres["length"], "kda_per_aa": round(ratio, 4)}
                    )
        if "ec_number" in df.columns:
            ok_ec, bad_toks = validate_ec_string(row.get("ec_number"))
            if not ok_ec:
                bad_ec.append({"uniprot_id": uid, "ec_number": str(row.get("ec_number")), "bad_tokens": bad_toks})

    pdb_seq_collisions = 0
    seq_pdb_collisions = 0
    identical_seq_pairs = 0
    if "pdbpath" in df.columns and "sequence" in df.columns:
        seq_pdb_collisions = int((df.groupby("sequence")["pdbpath"].nunique() > 1).sum())
        pdb_seq_collisions = int((df.groupby("pdbpath")["sequence"].nunique() > 1).sum())
        identical_seq_pairs = int(df.duplicated("sequence", keep=False).sum())

    return {
        "n_rows": int(len(df)),
        "invalid_uniprot_accessions": len(bad_acc),
        "invalid_uniprot_samples": bad_acc[:10],
        "invalid_sequences": len(bad_seq),
        "rare_aa_selenoproteins": rare_aa_entries,
        "seq_len_mismatch": seq_len_mismatch,
        "out_of_plm_window": out_of_plm_window,
        "mw_anomalies": mw_anomalies,
        "invalid_ec_entries": bad_ec,
        "seq_to_multiple_pdbpath": seq_pdb_collisions,
        "pdbpath_to_multiple_seq": pdb_seq_collisions,
        "identical_sequence_paralog_rows": identical_seq_pairs,
    }


def audit_kinetics_table(
    df: pd.DataFrame,
    *,
    kcat_col: str = "kcat_s1",
    km_col: str = "km_mM",
    mw_col: str | None = "mw_kda",
    kcat_bounds: tuple[float, float] = (1e-4, 1e6),
    km_bounds: tuple[float, float] = (1e-6, 1e3),
) -> dict[str, Any]:
    """Audit kinetic parameter positivity, missingness, and biophysical bounds."""
    out: dict[str, Any] = {"n_rows": int(len(df))}
    if kcat_col in df.columns:
        vals = pd.to_numeric(df[kcat_col], errors="coerce")
        out["kcat"] = {
            "na_count": int(vals.isna().sum()),
            "nonpositive_count": int((vals <= 0).sum()),
            "min": float(vals.min()) if vals.notna().any() else None,
            "max": float(vals.max()) if vals.notna().any() else None,
            "below_bound": int((vals < kcat_bounds[0]).sum()),
            "above_bound": int((vals > kcat_bounds[1]).sum()),
            "above_1e5_review": int((vals > 1e5).sum()),
        }
    if km_col in df.columns:
        vals = pd.to_numeric(df[km_col], errors="coerce")
        out["km_mM"] = {
            "na_count": int(vals.isna().sum()),
            "nonpositive_count": int((vals <= 0).sum()),
            "min": float(vals.min()) if vals.notna().any() else None,
            "max": float(vals.max()) if vals.notna().any() else None,
            "below_bound": int((vals < km_bounds[0]).sum()),
            "above_bound": int((vals > km_bounds[1]).sum()),
            "above_100mM_review": int((vals > 100.0).sum()),
        }
    if mw_col and mw_col in df.columns:
        vals = pd.to_numeric(df[mw_col], errors="coerce")
        out["mw_kda"] = {
            "na_count": int(vals.isna().sum()),
            "nonpositive_count": int((vals <= 0).sum()),
            "min": float(vals.min()) if vals.notna().any() else None,
            "max": float(vals.max()) if vals.notna().any() else None,
            "above_500kDa_complexes": int((vals > 500.0).sum()),
        }
    if "topt_c" in df.columns:
        topt = pd.to_numeric(df["topt_c"], errors="coerce")
        out["topt_c_out_of_range"] = int(((topt < 0.0) | (topt > 120.0)).sum())
    if "tm_c" in df.columns:
        tm = pd.to_numeric(df["tm_c"], errors="coerce")
        out["tm_c_out_of_range"] = int(((tm < 10.0) | (tm > 130.0)).sum())
    return out


def audit_concentration_table(df: pd.DataFrame) -> dict[str, Any]:
    """Audit curated intracellular metabolite concentration bounds and key uniqueness."""
    x = pd.to_numeric(df["x_mM"], errors="coerce")
    has_bounds = df["x_min_mM"].notna() & df["x_max_mM"].notna()
    bad_bounds = df[
        has_bounds
        & (
            (df["x_min_mM"] > df["x_mM"])
            | (df["x_mM"] > df["x_max_mM"])
            | (df["x_min_mM"] > df["x_max_mM"])
        )
    ]
    dup_keys = df[df.duplicated(["organism", "bigg_id"], keep=False)]
    return {
        "n_rows": int(len(df)),
        "organisms": {str(k): int(v) for k, v in df["organism"].value_counts().to_dict().items()},
        "na_count": int(x.isna().sum()),
        "nonpositive_count": int((x <= 0).sum()),
        "min_mM": float(x.min()) if x.notna().any() else None,
        "max_mM": float(x.max()) if x.notna().any() else None,
        "out_of_bounds_count": int(len(bad_bounds)),
        "duplicate_organism_bigg_keys": int(len(dup_keys)),
    }

