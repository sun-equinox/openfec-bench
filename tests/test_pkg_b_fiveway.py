"""Unit tests for Package B: curated [S] lookup, 5-way kinetics loaders, closed-loop runner, and five-way plotting."""

from __future__ import annotations

import tempfile
import unittest
from pathlib import Path

import numpy as np
import pandas as pd

from openfec.external_data import load_curated_concentrations, lookup_concentration
from openfec.phase3_extra import (
    FIVEWAY_SOURCES,
    build_catpred_closedloop_jobs,
    build_fiveway_closedloop_jobs,
    load_gotenzymes2_kinetics,
    load_ich360_kinetics,
    load_real_step2_kinetics_table,
    run_catpred_closedloop_job,
    run_fiveway_closedloop_job,
)
from openfec.plotting_track2 import plot_track2_fiveway


class TestPkgBFiveWay(unittest.TestCase):
    def test_iml1515_step2_kinetics_uses_curated_concentrations(self) -> None:
        rows = load_real_step2_kinetics_table("ecoli_iML1515")
        self.assertGreater(len(rows), 100)
        conc_map = load_curated_concentrations("ecoli", include_base_ids=True)

        by_sub: dict[str, set[float]] = {}
        for r in rows:
            by_sub.setdefault(r["substrate_id"], set()).add(float(r["x_mM"]))

        for met in ("atp_c", "fdp_c", "g6p_c"):
            self.assertIn(met, by_sub, f"Expected {met} in iML1515 Step 2 kinetics table")
            expected = lookup_concentration(met, conc_map, default=1.0)
            self.assertNotAlmostEqual(expected, 1.0, places=3, msg=f"Curated {met} should not be 1.0")
            for val in by_sub[met]:
                self.assertNotAlmostEqual(val, 1.0, places=3, msg=f"Hardcoded 1.0 found for {met}")
                self.assertAlmostEqual(val, expected, places=6)

    def test_gotenzymes2_and_ich360_loaders(self) -> None:
        ge_core = load_gotenzymes2_kinetics("e_coli_core")
        ge_iml = load_gotenzymes2_kinetics("iML1515")
        ich_ref = load_ich360_kinetics(referenced_only=True)
        ich_all = load_ich360_kinetics(referenced_only=False)

        self.assertGreater(len(ge_core), 20)
        self.assertGreater(len(ge_iml), 200)
        self.assertGreater(len(ich_ref), 50)
        self.assertGreater(len(ich_all), len(ich_ref))

        for table in (ge_core, ge_iml, ich_ref, ich_all):
            for r in table[:25]:
                self.assertGreater(float(r["km_mM"]), 0.0)
                self.assertGreater(float(r["x_mM"]), 0.0)
                self.assertGreater(float(r["eps_mm"]), 0.0)
                self.assertLess(float(r["eps_mm"]), 1.0)

    def test_fiveway_closedloop_smoke_all_sources_converge(self) -> None:
        jobs = build_fiveway_closedloop_jobs("smoke")
        self.assertGreaterEqual(len(jobs), 12)
        seen_pairs: set[tuple[str, str]] = set()
        results: list[dict] = []
        for job in jobs:
            res = run_fiveway_closedloop_job(job)
            results.append(res)
            seen_pairs.add((res["model"], res["kinetics_source"]))
            self.assertTrue(res["converged"], f"Job failed to converge: {res}")
            for metric in ("atp_min", "atp_undershoot", "control_effort", "settling_time_2pct", "mean_eps"):
                self.assertTrue(np.isfinite(res[metric]), f"Non-finite {metric} in {res}")
            if res["kinetics_source"] != "ideal_ha1":
                self.assertGreater(res["n_applied_km"], 0, f"No Km rows applied for {res}")

        for model in ("e_coli_core", "iML1515"):
            for src in FIVEWAY_SOURCES:
                self.assertIn((model, src), seen_pairs, f"Missing ({model}, {src}) in smoke jobs")

    def test_catpred_closedloop_backward_compat(self) -> None:
        jobs = build_catpred_closedloop_jobs("smoke")
        self.assertGreaterEqual(len(jobs), 3)
        res = run_catpred_closedloop_job(jobs[0])
        self.assertTrue(res["converged"])
        self.assertTrue(np.isfinite(res["atp_undershoot"]))

    def test_plot_track2_fiveway_renders_png(self) -> None:
        df_metrics = pd.DataFrame(
            [
                {"regime": src, "draw_id": -1, "R_scale": r, "converged": True, "control_effort": 0.4 + 0.1 * i, "atp_undershoot": 0.12 + 0.02 * i}
                for i, src in enumerate(("ideal_ha1", "ich360_exp_ref", "ich360_exp_all", "catpred_mean", "gotenzymes2"))
                for r in (2.0, 20.0)
            ]
            + [
                {"regime": "catpred_uq", "draw_id": d, "R_scale": r, "converged": True, "control_effort": 0.6 + 0.02 * d, "atp_undershoot": 0.15 + 0.01 * d}
                for d in range(3)
                for r in (2.0, 20.0)
            ]
        )
        df_elast = pd.DataFrame(
            [
                {"source": "ich360_exp_ref", "reaction_id": "PFK", "substrate_id": "f6p_c", "eps_mm": 0.35},
                {"source": "catpred_mean", "reaction_id": "PFK", "substrate_id": "f6p_c", "eps_mm": 0.42},
                {"source": "gotenzymes2", "reaction_id": "PFK", "substrate_id": "f6p_c", "eps_mm": 0.51},
            ]
        )
        t = np.linspace(-0.2, 1.0, 25)
        traj = {
            "Ideal (HA=1)": {"t": t, "atp": np.ones_like(t) * 0.9},
            "iCH360 Exp (ref)": {"t": t, "atp": np.ones_like(t) * 0.85},
            "CatPred Mean": {"t": t, "atp": np.ones_like(t) * 0.83},
            "GotEnzymes2": {"t": t, "atp": np.ones_like(t) * 0.86},
        }
        with tempfile.TemporaryDirectory() as tmpdir:
            out_png = Path(tmpdir) / "fiveway_test.png"
            plot_track2_fiveway(df_metrics, None, df_elast, traj, out_png)
            self.assertTrue(out_png.exists())
            data = out_png.read_bytes()
            self.assertGreater(len(data), 5000)
            self.assertEqual(data[:4], b"\x89PNG")


if __name__ == "__main__":
    unittest.main()
