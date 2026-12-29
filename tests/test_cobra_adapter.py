"""Unit tests for the COBRApy/SBML adapter and Phase 0/1 regression checks."""

from __future__ import annotations

import unittest

from openfec import (
    FECSystem,
    build_ecoli_core_overflow,
    build_glycolysis_paper,
    build_microbial_crossfeeding,
    build_mito_energy_coupling,
    build_overflow_metabolism,
    from_cobra,
    verify_steady_state,
)


class TestCobraAdapter(unittest.TestCase):
    """Regression and integrity tests for Phase 0 systems and the COBRApy adapter."""

    def test_phase0_regression_steady_state(self) -> None:
        builders = (
            build_glycolysis_paper,
            build_overflow_metabolism,
            build_microbial_crossfeeding,
            build_mito_energy_coupling,
        )
        for builder in builders:
            with self.subTest(builder=builder.__name__):
                sys = builder()
                res = verify_steady_state(sys, tol=1e-10)
                self.assertLess(res, 1e-10)

    def test_from_cobra_and_overflow_steady_state(self) -> None:
        for name, sys in (
            ("from_cobra", FECSystem.from_cobra("textbook")),
            ("overflow", build_ecoli_core_overflow()),
        ):
            with self.subTest(system=name):
                res = verify_steady_state(sys, tol=1e-12)
                self.assertLess(res, 1e-12)

    def test_caps_and_biomass_elasticity(self) -> None:
        sys = build_ecoli_core_overflow(o2_uptake_cap=12.0, glc_uptake_cap=10.0)
        rxn_idx = sys.metadata["flux_index"]
        for rid in ("O2t", "CYTBD", "NADH16", "GLCpts"):
            with self.subTest(reaction=rid):
                self.assertLessEqual(sys.u_max[rxn_idx[rid]], 0.5 * 1.02 + 1e-9)

        self.assertIsInstance(sys.metadata["inferred_caps"], dict)
        biomass_sum = float(sys.HA[rxn_idx["Biomass_Ecoli_core"], :].sum())
        self.assertAlmostEqual(biomass_sum, 1.0, places=9)

    def test_allosteric_overrides_and_invalid_exchange_met(self) -> None:
        sys = build_ecoli_core_overflow(allosteric_overrides={("PFK", "atp_c"): -0.75})
        rxn_idx = sys.metadata["flux_index"]
        met_idx = sys.metadata["state_index"]
        self.assertEqual(sys.HA[rxn_idx["PFK"], met_idx["atp_c"]], -0.75)

        with self.assertRaises(ValueError):
            from_cobra("textbook", compartments=("c", "e"))


if __name__ == "__main__":
    unittest.main()
