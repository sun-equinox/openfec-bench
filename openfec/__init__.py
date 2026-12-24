"""OpenFEC-Bench Phase 0 prototype package."""

from .core import FECMPCController, FECSystem, simulate_fec, solve_static_fba
from .systems import (
    build_glycolysis_paper,
    build_microbial_crossfeeding,
    build_mito_energy_coupling,
    build_overflow_metabolism,
    verify_steady_state,
)

__all__ = [
    "FECSystem",
    "FECMPCController",
    "simulate_fec",
    "solve_static_fba",
    "build_glycolysis_paper",
    "build_overflow_metabolism",
    "build_microbial_crossfeeding",
    "build_mito_energy_coupling",
    "verify_steady_state",
]
