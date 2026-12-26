"""Unit tests for Package A: COBRA-k NLP upgrade and iCH360 three-generation benchmark."""

from __future__ import annotations

import math
import sys
import types
import unittest
from unittest.mock import patch

from openfec.cobrak_bridge import (
    _run_native_cobrak_lp_and_nlp,
    build_ich360_three_generation_jobs,
    has_native_cobrak,
    run_ich360_three_generation_point,
    run_three_generation_point,
)


class TestCobrakUpgrade(unittest.TestCase):
    def test_ecoli_core_three_generation_new_keys_and_fallback(self) -> None:
        row = run_three_generation_point(
            12.0, 0.4, R_scale=11.6, dt=0.05, t_init=-0.25, t_end=0.8, T_horizon=0.3
        )
        for key in (
            "pfba_biomass",
            "pfba_ackr",
            "cobrak_lp_biomass",
            "cobrak_nlp_biomass",
            "cobrak_biomass",
            "cobrak_ackr",
            "fec_atp_min",
            "fec_control_effort",
        ):
            self.assertTrue(math.isfinite(row[key]), f"{key} should be finite: {row[key]}")
        self.assertTrue(row["fec_converged"])
        self.assertGreater(row["cobrak_lp_biomass"], 0.0)
        self.assertGreater(row["cobrak_nlp_biomass"], 0.0)
        self.assertLessEqual(row["cobrak_nlp_biomass"], row["cobrak_lp_biomass"] + 1e-6)
        if not has_native_cobrak():
            self.assertEqual(row["cobrak_backend"], "scipy_ecmm_fallback")
            self.assertEqual(row["cobrak_nlp_status"], "scipy_ecmm_proxy")
        else:
            self.assertIn(row["cobrak_backend"], ("cobrak_native_lp", "cobrak_native_nlp"))

    def test_ich360_three_generation_point(self) -> None:
        row = run_ich360_three_generation_point(
            12.0, 0.4, R_scale=11.6, dt=0.05, t_init=-0.2, t_end=1.0, T_horizon=0.35
        )
        self.assertEqual(row["model_id"], "iCH360")
        self.assertAlmostEqual(row["e_pool_g_gdw"], 0.224, places=6)
        self.assertLess(row["fec_ss_residual"], 1e-7)
        self.assertGreater(row["fec_n_km_applied"], 100)
        self.assertTrue(row["fec_converged"])
        self.assertEqual(row["pfba_post_status"], "optimal")
        self.assertEqual(row["cobrak_status"], "optimal")
        for key in (
            "pfba_biomass",
            "pfba_ackr",
            "cobrak_lp_biomass",
            "cobrak_nlp_biomass",
            "cobrak_biomass",
            "cobrak_ackr",
            "fec_atp_min",
            "fec_atp_undershoot",
            "fec_control_effort",
            "fec_max_slack",
        ):
            self.assertTrue(math.isfinite(row[key]), f"{key} should be finite: {row[key]}")
        self.assertGreater(row["pfba_biomass"], 0.0)
        self.assertGreater(row["cobrak_lp_biomass"], 0.0)
        self.assertGreater(row["cobrak_nlp_biomass"], 0.0)
        self.assertLessEqual(row["cobrak_nlp_biomass"], row["cobrak_lp_biomass"] + 1e-6)
        self.assertLess(row["fec_max_slack"], 1e-4)
        if not has_native_cobrak():
            self.assertEqual(row["cobrak_backend"], "scipy_ecmm_fallback")
            self.assertEqual(row["cobrak_nlp_status"], "scipy_ecmm_proxy")
        else:
            self.assertIn(row["cobrak_backend"], ("cobrak_native_lp", "cobrak_native_nlp"))

    def test_ich360_jobs_builder(self) -> None:
        smoke_jobs = build_ich360_three_generation_jobs("smoke")
        full_jobs = build_ich360_three_generation_jobs("full")
        self.assertGreaterEqual(len(smoke_jobs), 4)
        self.assertGreater(len(full_jobs), len(smoke_jobs))
        required = {"o2_cap", "atpm_shock_frac", "R_scale", "dt", "t_init", "t_end", "T_horizon"}
        for j in smoke_jobs:
            self.assertTrue(required.issubset(j.keys()))

    def test_native_cobrak_lp_and_nlp_gamma_fallback_logic(self) -> None:
        """Verify native LP -> NLP(with_gamma=True) -> fallback NLP(with_gamma=False) path."""
        calls: list[tuple[bool, bool]] = []

        fake_lps = types.ModuleType("cobrak.lps")
        fake_nlps = types.ModuleType("cobrak.nlps")
        fake_dc = types.ModuleType("cobrak.dataclasses")
        fake_dc.Solver = lambda **kw: types.SimpleNamespace(**kw)
        fake_solvers = types.ModuleType("cobrak.standard_solvers")
        fake_solvers.HIGHS = "highs"
        fake_solvers.GLPK = "glpk"
        fake_solvers.IPOPT = "ipopt"

        def _fake_lp(**kwargs):
            return {"all_ok": True, "Biomass_fw": 0.72, "ACKr_fw": 0.0, "ACKr_bw": 5.0, "prot_pool_delivery": 0.224}

        def _fake_va(**kwargs):
            return {"Biomass_fw": (0.0, 1.0)}

        def _fake_nlp(**kwargs):
            wk, wg = bool(kwargs["with_kappa"]), bool(kwargs["with_gamma"])
            calls.append((wk, wg))
            if wg:
                raise RuntimeError("thermo infeasible")
            return {"all_ok": True, "Biomass_fw": 0.54, "ACKr_fw": 0.0, "ACKr_bw": 6.2, "prot_pool_delivery": 0.224}

        fake_lps.perform_lp_optimization = _fake_lp
        fake_lps.perform_lp_variability_analysis = _fake_va
        fake_nlps.perform_nlp_irreversible_optimization_with_active_reacs_only = _fake_nlp

        fake_rxn = types.SimpleNamespace(dG0=-12.5)
        fake_met = types.SimpleNamespace(log_min_conc=-13.8, log_max_conc=-2.3)
        fake_model = types.SimpleNamespace(
            reactions={"Biomass_fw": fake_rxn, "ACKr_fw": fake_rxn, "ACKr_bw": fake_rxn},
            metabolites={"atp_c": fake_met},
        )
        fake_pkg = types.ModuleType("cobrak")
        with patch.dict(
            sys.modules,
            {
                "cobrak": fake_pkg,
                "cobrak.dataclasses": fake_dc,
                "cobrak.lps": fake_lps,
                "cobrak.nlps": fake_nlps,
                "cobrak.standard_solvers": fake_solvers,
            },
        ), patch("openfec.cobrak_bridge.has_native_ipopt", return_value=True):
            res = _run_native_cobrak_lp_and_nlp(
                fake_model,
                objective_id="Biomass_fw",
                ackr_fw="ACKr_fw",
                ackr_bw="ACKr_bw",
                e_pool_g_gdw=0.224,
            )

        self.assertIsNotNone(res)
        self.assertEqual(calls, [(True, True), (True, False)])
        self.assertEqual(res["backend"], "cobrak_native_nlp")
        self.assertEqual(res["nlp_status"], "optimal_kappa")
        self.assertAlmostEqual(res["lp_biomass"], 0.72, places=6)
        self.assertAlmostEqual(res["nlp_biomass"], 0.54, places=6)
        self.assertAlmostEqual(res["biomass"], 0.54, places=6)
        self.assertAlmostEqual(res["ackr"], 6.2, places=6)
        self.assertAlmostEqual(res["e_pool_frac"], 1.0, places=6)

    def test_variability_dict_clamping_and_nlp_upper_bound_guard(self) -> None:
        """Verify variability bounds intersect reaction bounds and NLP > LP is rejected."""
        captured_vdicts: list[dict] = []

        fake_lps = types.ModuleType("cobrak.lps")
        fake_nlps = types.ModuleType("cobrak.nlps")
        fake_dc = types.ModuleType("cobrak.dataclasses")
        fake_dc.Solver = lambda **kw: types.SimpleNamespace(**kw)
        fake_solvers = types.ModuleType("cobrak.standard_solvers")
        fake_solvers.HIGHS = "highs"
        fake_solvers.GLPK = "glpk"

        fake_lps.perform_lp_optimization = lambda **kw: {
            "all_ok": True,
            "Biomass_fw": 0.60,
            "EX_o2_e": 14.0,
            "ATPM": 10.0,
        }

        def _fake_nlp(**kw):
            captured_vdicts.append(dict(kw["variability_dict"]))
            return {"all_ok": True, "Biomass_fw": 0.55}

        fake_nlps.perform_nlp_irreversible_optimization_with_active_reacs_only = _fake_nlp
        fake_model = types.SimpleNamespace(
            reactions={
                "Biomass_fw": types.SimpleNamespace(dG0=None, min_flux=0.0, max_flux=2.0),
                "EX_o2_e": types.SimpleNamespace(dG0=None, min_flux=0.0, max_flux=16.0),
                "ATPM": types.SimpleNamespace(dG0=None, min_flux=10.0, max_flux=10.0),
            },
            metabolites={"atp_c": types.SimpleNamespace(log_min_conc=-13.8, log_max_conc=-2.3)},
        )
        fake_mods = {
            "cobrak": types.ModuleType("cobrak"),
            "cobrak.dataclasses": fake_dc,
            "cobrak.lps": fake_lps,
            "cobrak.nlps": fake_nlps,
            "cobrak.standard_solvers": fake_solvers,
        }

        with patch.dict(sys.modules, fake_mods), patch(
            "openfec.cobrak_bridge.has_native_ipopt", return_value=True
        ):
            # Case 1: Precomputed variability_dict must be tightened to rxn bounds
            _run_native_cobrak_lp_and_nlp(
                fake_model,
                objective_id="Biomass_fw",
                ackr_fw="ACKr_fw",
                ackr_bw=None,
                e_pool_g_gdw=0.224,
                variability_dict={"Biomass_fw": (0.0, 2.0), "EX_o2_e": (0.0, 20.0), "ATPM": (6.86, 6.86)},
            )
            self.assertEqual(captured_vdicts[-1]["EX_o2_e"], (0.0, 16.0))
            self.assertEqual(captured_vdicts[-1]["ATPM"], (10.0, 10.0))

            # Case 2: No variability_dict must not widen EX_o2_e above max_flux (2*14=28 -> 16)
            _run_native_cobrak_lp_and_nlp(
                fake_model,
                objective_id="Biomass_fw",
                ackr_fw="ACKr_fw",
                ackr_bw=None,
                e_pool_g_gdw=0.224,
                variability_dict=None,
            )
            self.assertEqual(captured_vdicts[-1]["EX_o2_e"], (0.0, 16.0))
            self.assertEqual(captured_vdicts[-1]["ATPM"], (10.0, 10.0))

            # Case 3: NLP biomass > LP biomass + 1e-4 must be rejected
            fake_nlps.perform_nlp_irreversible_optimization_with_active_reacs_only = (
                lambda **kw: {"all_ok": True, "Biomass_fw": 0.90}
            )
            res_bad = _run_native_cobrak_lp_and_nlp(
                fake_model,
                objective_id="Biomass_fw",
                ackr_fw="ACKr_fw",
                ackr_bw=None,
                e_pool_g_gdw=0.224,
                variability_dict=None,
            )
            self.assertEqual(res_bad["backend"], "cobrak_native_lp")
            self.assertEqual(res_bad["nlp_status"], "bound_violation_rejected")
            self.assertAlmostEqual(res_bad["biomass"], 0.60, places=6)


if __name__ == "__main__":
    unittest.main()
