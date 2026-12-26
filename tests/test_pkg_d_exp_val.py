"""Unit tests for Package D wet-lab experimental validation anchoring."""

from __future__ import annotations

import json
import math
import tempfile
import unittest
from pathlib import Path

from openfec.plotting_exp_val import plot_exp_validation_anchoring

ROOT = Path(__file__).resolve().parent.parent
SUMMARY_JSON = ROOT / "results" / "phase3" / "exp_validation_summary.json"
FIGURE_PNG = ROOT / "results" / "phase3" / "exp_validation_anchoring.png"


class TestExpValidationAnchoring(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        assert SUMMARY_JSON.exists(), f"Missing summary JSON: {SUMMARY_JSON}"
        cls.summary = json.loads(SUMMARY_JSON.read_text(encoding="utf-8"))

    def test_top_level_sections(self) -> None:
        for key in ("phase2_o2_atlas_anchor", "yao2011", "millard2021", "ishii2007"):
            self.assertIn(key, self.summary)

    def test_ishii2007_parity_metrics(self) -> None:
        ish = self.summary["ishii2007"]
        self.assertGreaterEqual(ish["n_matched"], 30)
        self.assertEqual(len(ish["matched_fluxes"]), ish["n_matched"])
        for model_key in ("e_coli_core", "iCH360"):
            st = ish[model_key]
            self.assertTrue(math.isfinite(st["pearson_r"]))
            self.assertTrue(math.isfinite(st["spearman_rho"]))
            self.assertGreater(st["pearson_r"], 0.90)
            self.assertGreater(st["spearman_rho"], 0.80)
            self.assertTrue(math.isfinite(st["mae_pct"]))
            self.assertTrue(math.isfinite(st["rmse_pct"]))

    def test_yao2011_overflow_and_fec_metrics(self) -> None:
        yao = self.summary["yao2011"]
        self.assertEqual(yao["dilution_rates"], [0.2, 0.4, 0.6, 0.7])
        self.assertTrue(all(yao["fec_converged"]))
        self.assertLess(yao["max_steady_state_residual"], 1e-7)
        for field in ("exp_qglc", "exp_qac", "core_pfba_qac", "fec_control_effort", "fec_atp_undershoot"):
            vals = yao[field]
            self.assertEqual(len(vals), 4)
            self.assertTrue(all(math.isfinite(v) for v in vals))
        self.assertGreater(yao["qac_pearson_r"], 0.85)
        self.assertGreater(yao["mu_vs_D_pearson_r"], 0.95)
        self.assertTrue(math.isfinite(yao["effort_vs_exp_qac_pearson_r"]))

    def test_millard2021_switch_metrics(self) -> None:
        conds = self.summary["millard2021"]["conditions"]
        y1 = conds["ace_1mM"]["dAce_dGlc"]
        y10 = conds["ace_10mM"]["dAce_dGlc"]
        y30 = conds["ace_30mM"]["dAce_dGlc"]
        self.assertGreater(y1, 0.0)
        self.assertLess(y30, 0.0)
        self.assertGreater(y1, y10)
        self.assertGreater(y10, y30)
        for key in ("ace_1mM", "ace_10mM", "ace_30mM"):
            mu = conds[key]["mu_h1"]
            self.assertTrue(math.isfinite(mu) and mu > 0.3)
            self.assertGreater(conds[key]["growth_fit_r2"], 0.95)

    def test_phase2_o2_atlas_anchor(self) -> None:
        p2 = self.summary["phase2_o2_atlas_anchor"]
        self.assertTrue(p2["available"])
        self.assertGreater(p2["effort_ratio_o2_4_vs_22"], 1.5)
        self.assertGreaterEqual(len(p2["by_o2_cap"]), 4)

    def test_png_output_and_plot_helper(self) -> None:
        self.assertTrue(FIGURE_PNG.exists())
        self.assertGreater(FIGURE_PNG.stat().st_size, 50_000)
        with tempfile.TemporaryDirectory() as td:
            tmp_png = Path(td) / "test_exp_val.png"
            out = plot_exp_validation_anchoring(self.summary, tmp_png)
            self.assertTrue(out.exists())
            self.assertGreater(out.stat().st_size, 50_000)


if __name__ == "__main__":
    unittest.main()
