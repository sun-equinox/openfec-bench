"""Unit tests for Package C: 14 BiGG species dual-track Topology vs GotEnzymes2 + Park/Bennett."""

from __future__ import annotations

import unittest
from pathlib import Path

import numpy as np

from openfec.external_data import load_domain_median_concentration
from openfec.multispecies import (
    BIGG_SPECIES_CATALOG,
    SPECIES_CONC_ORGANISM,
    apply_gotenzymes2_to_species,
    build_species_fec_system,
)

ROOT = Path(__file__).resolve().parent.parent


class TestPkgCDualTrack(unittest.TestCase):
    def test_species_conc_organism_mapping_complete_and_strict(self) -> None:
        self.assertEqual(set(SPECIES_CONC_ORGANISM.keys()), set(BIGG_SPECIES_CATALOG.keys()))
        self.assertEqual(len(SPECIES_CONC_ORGANISM), 14)
        self.assertEqual(SPECIES_CONC_ORGANISM["iMM904"], "yeast")
        self.assertEqual(SPECIES_CONC_ORGANISM["iAB_RBC_283"], "mammalian")
        for mid, org in SPECIES_CONC_ORGANISM.items():
            if mid not in ("iMM904", "iAB_RBC_283"):
                self.assertEqual(org, "ecoli", f"Expected ecoli for {mid}, got {org}")

    def test_apply_gotenzymes2_across_three_domains(self) -> None:
        cases = [
            ("e_coli_core", "ecoli"),
            ("iMM904", "yeast"),
            ("iAB_RBC_283", "mammalian"),
        ]
        for mid, expected_org in cases:
            with self.subTest(model_id=mid):
                base_sys, _, _ = build_species_fec_system(mid, shock_frac=0.5)
                new_sys, meta = apply_gotenzymes2_to_species(base_sys, mid)

                self.assertEqual(meta["conc_organism"], expected_org)
                expected_med = load_domain_median_concentration(expected_org)
                self.assertAlmostEqual(meta["fallback_x_mM"], expected_med, places=6)
                self.assertLess(expected_med, 0.5)
                self.assertGreater(expected_med, 0.05)
                self.assertGreater(meta["n_applied_pairs"], 0)
                self.assertGreater(meta["mean_eps"], 0.0)
                self.assertLessEqual(meta["mean_eps"], 1.0)
                self.assertGreaterEqual(meta["frac_curated_conc"], 0.0)
                self.assertLessEqual(meta["frac_curated_conc"], 1.0)

                # Membrane / respiratory caps (u_max) must be completely untouched
                if base_sys.u_max is not None and new_sys.u_max is not None:
                    np.testing.assert_array_equal(new_sys.u_max, base_sys.u_max)

                # Only pre-existing active substrate entries (HA > 0) may be modified
                non_sub_mask = base_sys.HA <= 0.0
                np.testing.assert_array_equal(new_sys.HA[non_sub_mask], base_sys.HA[non_sub_mask])

                # Exact steady-state residual < 1e-7
                ss_res = float(new_sys.metadata["steady_state_residual"])
                self.assertLess(ss_res, 1e-7)
                dx0 = new_sys.rhs(0.0, new_sys.x0, new_sys.u0)
                self.assertLess(float(np.max(np.abs(dx0))), 1e-7)


if __name__ == "__main__":
    unittest.main()
