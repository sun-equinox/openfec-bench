"""Unit tests for the COBRApy/SBML adapter and Phase 0/1 regression checks."""

from __future__ import annotations

import csv
import json
import math
from pathlib import Path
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

REPO_ROOT = Path(__file__).resolve().parents[1]
SMOKE_DIR = REPO_ROOT / "results" / "phase1_smoke"


class TestCobraAdapter(unittest.TestCase):
    """Regression and integrity tests for Phase 0 systems, COBRA adapter, and smoke outputs."""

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

    def test_smoke_outputs_integrity(self) -> None:
        if not SMOKE_DIR.exists():
            self.skipTest(f"Smoke output directory not found: {SMOKE_DIR}")

        expected_files = (
            "phase1_summary.json",
            "phase1_pareto.csv",
            "phase1_phase2d.csv",
            "phase1_pareto.png",
            "phase1_phase2d.png",
            "phase1_trajectories.png",
        )
        for fname in expected_files:
            fpath = SMOKE_DIR / fname
            self.assertTrue(fpath.is_file(), f"Missing smoke output: {fpath}")
            if fname.endswith(".png"):
                self.assertGreater(fpath.stat().st_size, 0, f"Empty PNG: {fpath}")

        required_cols = {"converged", "atp_min", "control_effort", "regime"}
        for csv_name in ("phase1_pareto.csv", "phase1_phase2d.csv"):
            with (SMOKE_DIR / csv_name).open("r", encoding="utf-8", newline="") as f:
                reader = csv.DictReader(f)
                self.assertIsNotNone(reader.fieldnames)
                self.assertTrue(required_cols.issubset(set(reader.fieldnames)))
                rows = list(reader)
                self.assertGreater(len(rows), 0, f"No rows in {csv_name}")
                for idx, row in enumerate(rows):
                    for col in ("atp_min", "control_effort"):
                        val = float(row[col])
                        self.assertFalse(
                            math.isnan(val), f"NaN found in {csv_name} row {idx} col {col}"
                        )

        summary = json.loads((SMOKE_DIR / "phase1_summary.json").read_text(encoding="utf-8"))
        self.assertGreater(summary["converged_rate"], 0)


if __name__ == "__main__":
    unittest.main()
