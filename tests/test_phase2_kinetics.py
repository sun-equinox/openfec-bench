"""Unit tests for Phase 2 kinetic parameterization and parameterized auxiliary systems."""

from __future__ import annotations

import unittest

import numpy as np

from openfec import (
    apply_kinetic_table,
    build_ecoli_core_overflow,
    build_microbial_crossfeeding,
    build_mito_energy_coupling,
    michaelis_menten_elasticity,
    sample_kinetic_draw,
    verify_steady_state,
)


class TestPhase2Kinetics(unittest.TestCase):
    """Tests for Track 2 kinetics bridge and parameterized auxiliary system builders."""

    def test_michaelis_menten_elasticity(self) -> None:
        self.assertEqual(michaelis_menten_elasticity(0.0), 1.0)
        self.assertAlmostEqual(michaelis_menten_elasticity(1.0), 0.5)
        self.assertAlmostEqual(michaelis_menten_elasticity(9.0), 0.1)
        with self.assertRaises(ValueError):
            michaelis_menten_elasticity(-0.1)

    def test_sample_kinetic_draw_invariants(self) -> None:
        base = build_ecoli_core_overflow(o2_uptake_cap=12.0)
        drawn1, _ = sample_kinetic_draw(base, np.random.default_rng(123))
        self.assertLess(verify_steady_state(drawn1, tol=1e-12), 1e-12)

        rxn_idx = base.metadata["flux_index"]
        for rid in ("O2t", "CYTBD", "NADH16", "GLCpts"):
            with self.subTest(reaction=rid):
                j = rxn_idx[rid]
                self.assertEqual(drawn1.u_max[j], base.u_max[j])

        drawn2, _ = sample_kinetic_draw(base, np.random.default_rng(123))
        np.testing.assert_array_equal(drawn1.HA, drawn2.HA)
        np.testing.assert_array_equal(drawn1.u_max, drawn2.u_max)

    def test_apply_kinetic_table(self) -> None:
        base = build_ecoli_core_overflow()
        table = [
            {
                "reaction_id": "PFK",
                "substrate_id": "f6p_c",
                "km_mM": 1.0,
                "x_mM": 3.0,
                "vmax_ratio": 1.8,
                "allosteric_met": "atp_c",
                "allosteric_elasticity": -0.6,
            }
        ]
        updated = apply_kinetic_table(base, table)
        self.assertLess(verify_steady_state(updated, tol=1e-12), 1e-12)

        rxn_idx = base.metadata["flux_index"]
        met_idx = base.metadata["state_index"]
        pfk = rxn_idx["PFK"]
        self.assertEqual(updated.HA[pfk, met_idx["f6p_c"]], 0.25)
        self.assertEqual(updated.HA[pfk, met_idx["atp_c"]], -0.6)
        self.assertAlmostEqual(updated.u_max[pfk], base.u0[pfk] * 1.8)

    def test_parameterized_aux_systems(self) -> None:
        sys2 = build_microbial_crossfeeding(shock_sp1=0.4, shock_sp2=0.1)
        self.assertLess(verify_steady_state(sys2, tol=1e-12), 1e-12)

        sys3 = build_mito_energy_coupling(shock_frac=0.5, oxphos_u_max=0.55)
        self.assertLess(verify_steady_state(sys3, tol=1e-12), 1e-12)
        self.assertEqual(sys3.u_max[3], 0.55)

        np.testing.assert_allclose(build_microbial_crossfeeding().w_func(1.0), [1.25, 1.0])
        np.testing.assert_allclose(build_mito_energy_coupling().w_func(1.0), [4.8])


if __name__ == "__main__":
    unittest.main()
