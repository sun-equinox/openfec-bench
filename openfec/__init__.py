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
]
