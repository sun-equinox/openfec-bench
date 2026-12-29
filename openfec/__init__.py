"""OpenFEC-Bench: Flux Exponent Control (FEC) modeling and MPC benchmark suite."""

from importlib.metadata import PackageNotFoundError, version as _pkg_version

try:
    __version__ = _pkg_version("openfec-bench")
except PackageNotFoundError:
    __version__ = "0.1.0a0"

from .cobra_adapter import (
    build_ecoli_core_overflow,
    from_cobra,
    load_cobra_model,
    solve_cobra_pfba_baseline,
)
from .core import (
    DEFAULT_OSQP_SETTINGS,
    FECMPCController,
    FECSystem,
    simulate_fec,
    solve_static_fba,
)
from .kinetics import (
    apply_kinetic_table,
    michaelis_menten_elasticity,
    sample_kinetic_draw,
)
from .stats import (
    benjamini_hochberg,
    bootstrap_ci,
    bootstrap_ratio_ci,
    cliffs_delta,
    mann_whitney_u,
    power_law_fit,
    scaling_sensitivity_analysis,
    wilcoxon_paired,
    wilson_ci,
)
from .systems import (
    build_glycolysis_paper,
    build_microbial_crossfeeding,
    build_mito_energy_coupling,
    build_overflow_metabolism,
    verify_steady_state,
)

__all__ = [
    "__version__",
    "DEFAULT_OSQP_SETTINGS",
    "FECSystem",
    "FECMPCController",
    "simulate_fec",
    "solve_static_fba",
    "from_cobra",
    "load_cobra_model",
    "build_ecoli_core_overflow",
    "solve_cobra_pfba_baseline",
    "michaelis_menten_elasticity",
    "sample_kinetic_draw",
    "apply_kinetic_table",
    "build_glycolysis_paper",
    "build_overflow_metabolism",
    "build_microbial_crossfeeding",
    "build_mito_energy_coupling",
    "verify_steady_state",
    "wilson_ci",
    "bootstrap_ci",
    "bootstrap_ratio_ci",
    "cliffs_delta",
    "wilcoxon_paired",
    "mann_whitney_u",
    "benjamini_hochberg",
    "power_law_fit",
    "scaling_sensitivity_analysis",
    "SmilesCheckResult",
    "validate_smiles",
    "validate_uniprot_accession",
    "validate_ec_string",
    "validate_protein_sequence",
    "audit_smiles_table",
    "detect_bare_id_collisions",
    "audit_protein_table",
    "audit_kinetics_table",
    "audit_concentration_table",
]

_BIOCHEM_QA_EXPORTS = frozenset({
    "SmilesCheckResult",
    "validate_smiles",
    "validate_uniprot_accession",
    "validate_ec_string",
    "validate_protein_sequence",
    "audit_smiles_table",
    "detect_bare_id_collisions",
    "audit_protein_table",
    "audit_kinetics_table",
    "audit_concentration_table",
})


def __getattr__(name: str):
    if name in _BIOCHEM_QA_EXPORTS:
        from . import biochem_qa

        return getattr(biochem_qa, name)
    raise AttributeError(f"module {__name__!r} has no attribute {name!r}")
