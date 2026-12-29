"""Offline unit tests for P2 e_coli_core COBRA-k thermodynamics/FVA, ode_space, and iCH360 reuse."""

from __future__ import annotations

import json
import math
import sys
import types
import unittest
from pathlib import Path
from unittest.mock import patch

from openfec.cobra_adapter import load_cobra_model
from openfec.cobrak_bridge import (
    ECOLI_CORE_DRG0_JSON,
    ECOLI_CORE_VA_JSON,
    ICH360_STEADY_COLUMNS,
    _load_ecoli_enzyme_params,
    _solve_cobrak_native_or_fallback,
    build_ecoli_core_cobrak_payload,
    build_ich360_three_generation_jobs,
    ich360_steady_key,
    load_ecoli_core_drg0,
    load_ecoli_core_variability_dict,
    load_ich360_steady_lookup,
    run_ich360_three_generation_job,
    run_ich360_three_generation_point,
    run_three_generation_point,
)

ROOT = Path(__file__).resolve().parent.parent
ICH360_CSV = ROOT / "results" / "phase3" / "phase3_cobrak_ich360.csv"
ICH360_CK_JSON = ROOT / "data" / "external" / "ich360_cobrak_model.json"


class TestEcoliCoreCobrakP2(unittest.TestCase):
    def test_drg0_and_variability_json_sign_and_units(self) -> None:
        self.assertTrue(ECOLI_CORE_DRG0_JSON.exists(), "ecoli_core_drg0.json must exist")
        self.assertTrue(ECOLI_CORE_VA_JSON.exists(), "ecoli_core_variability_dict.json must exist")
        drg = load_ecoli_core_drg0()
        va = load_ecoli_core_variability_dict()
        self.assertIsNotNone(va)
        assert va is not None

        ich = json.loads(ICH360_CK_JSON.read_text(encoding="utf-8"))
        self.assertAlmostEqual(drg["R"], float(ich["R"]), places=9)
        self.assertAlmostEqual(drg["T"], float(ich["T"]), places=6)
        self.assertEqual(drg["units"]["dG0"], "kJ/mol")
        self.assertEqual(drg["units"]["k_ms"], "M")
        self.assertEqual(drg["units"]["k_cat"], "h^-1")
        self.assertEqual(drg["units"]["mw"], "kDa")
        self.assertGreaterEqual(drg["coverage"]["mapped_base_reactions"], 68)

        split_dg = drg["dG0_by_split_rxn"]
        # Reversible splits must negate both dG0 and f_var exactly
        checked_rev = 0
        for rid, val in split_dg.items():
            if rid.endswith("_fw"):
                bw = f"{rid[:-3]}_bw"
                if bw in split_dg:
                    checked_rev += 1
                    self.assertAlmostEqual(split_dg[bw], -val, places=10)
                    f_fw = va[f"f_var_{rid}"]
                    f_bw = va[f"f_var_{bw}"]
                    self.assertAlmostEqual(f_bw[0], -f_fw[1], places=9)
                    self.assertAlmostEqual(f_bw[1], -f_fw[0], places=9)
        self.assertGreaterEqual(checked_rev, 30)

        # Spot-check exact thermodynamic provenance: CYTBD = 0.5*CYTBDpp, FRD7 = -SUCDi
        self.assertAlmostEqual(
            split_dg["CYTBD_fw"], 0.5 * float(ich["reactions"]["CYTBDpp_fw"]["dG0"]), places=9
        )
        self.assertAlmostEqual(split_dg["FRD7_fw"], -split_dg["SUCDi_fw"], places=9)
        for fixed_met in ("h_c", "h2o_c", "h_e", "h2o_e"):
            self.assertEqual(drg["conc_ranges"][fixed_met], [0.0, 0.0])
            self.assertEqual(va[f"x_{fixed_met}"], (0.0, 0.0))

    def test_ecoli_core_cobrak_payload_validity_and_km_directionality(self) -> None:
        m = load_cobra_model("textbook")
        m.reactions.EX_o2_e.lower_bound = -8.0
        m.reactions.EX_glc__D_e.lower_bound = -10.0
        m.reactions.ATPM.lower_bound = 12.5
        per_rxn, fec_rows = _load_ecoli_enzyme_params()
        payload = build_ecoli_core_cobrak_payload(m, per_rxn, fec_rows, e_pool_g_gdw=0.15)

        self.assertEqual(payload["fwd_suffix"], "_fw")
        self.assertEqual(payload["rev_suffix"], "_bw")
        self.assertAlmostEqual(payload["max_prot_pool"], 0.15, places=9)
        self.assertAlmostEqual(payload["reactions"]["EX_o2_e_bw"]["max_flux"], 8.0, places=9)
        self.assertAlmostEqual(payload["reactions"]["EX_glc__D_e_bw"]["max_flux"], 10.0, places=9)
        self.assertAlmostEqual(payload["reactions"]["ATPM_fw"]["min_flux"], 12.5, places=9)
        self.assertAlmostEqual(
            payload["reactions"]["PGI_bw"]["dG0"], -payload["reactions"]["PGI_fw"]["dG0"], places=10
        )

        # Directional Km filtering: ACKr actp_c Km belongs only to ACKr_bw, never ACKr_fw
        self.assertEqual(payload["reactions"]["ACKr_fw"]["enzyme_reaction_data"]["k_ms"], {})
        self.assertIn("actp_c", payload["reactions"]["ACKr_bw"]["enzyme_reaction_data"]["k_ms"])
        # Units: Km in M (< 0.1 M), k_cat in h^-1 (> 100), mw in kDa (5..300)
        for rid, rdata in payload["reactions"].items():
            erd = rdata["enzyme_reaction_data"]
            if erd is None:
                continue
            self.assertGreater(erd["k_cat"], 100.0, f"k_cat should be in h^-1 for {rid}")
            st = rdata["stoichiometries"]
            for mid, km_m in erd["k_ms"].items():
                self.assertLess(st[mid], 0.0, f"{mid} in {rid} k_ms must be a substrate")
                self.assertGreater(km_m, 0.0)
                self.assertLess(km_m, 1.0, f"Km should be in M for {rid}:{mid}")

        # Explicit dg0_by_rxn override sets _fw/+ and _bw/-
        ov = build_ecoli_core_cobrak_payload(m, per_rxn, fec_rows, dg0_by_rxn={"PGI": 3.5})
        self.assertAlmostEqual(ov["reactions"]["PGI_fw"]["dG0"], 3.5, places=10)
        self.assertAlmostEqual(ov["reactions"]["PGI_bw"]["dG0"], -3.5, places=10)

    def test_mocked_native_ecoli_core_nlp_variability_intersection(self) -> None:
        captured: dict[str, object] = {}

        fake_dc = types.ModuleType("cobrak.dataclasses")
        fake_dc.Metabolite = lambda **kw: types.SimpleNamespace(**kw)
        fake_dc.Enzyme = lambda **kw: types.SimpleNamespace(**kw)
        fake_dc.EnzymeReactionData = lambda **kw: types.SimpleNamespace(**kw)
        fake_dc.Reaction = lambda **kw: types.SimpleNamespace(**kw)
        fake_dc.Model = lambda **kw: types.SimpleNamespace(**kw)
        fake_dc.Solver = lambda **kw: types.SimpleNamespace(**kw)

        fake_solvers = types.ModuleType("cobrak.standard_solvers")
        fake_solvers.HIGHS = "highs"
        fake_solvers.GLPK = "glpk"

        fake_lps = types.ModuleType("cobrak.lps")
        fake_lps.perform_lp_optimization = lambda **kw: {
            "all_ok": True,
            "Biomass_Ecoli_core_fw": 0.45,
            "ACKr_fw": 0.0,
            "ACKr_bw": 8.0,
            "prot_pool_delivery": 0.15,
        }

        def _fake_nlp(**kw):
            captured["variability_dict"] = dict(kw["variability_dict"])
            captured["with_kappa"] = kw["with_kappa"]
            captured["with_gamma"] = kw["with_gamma"]
            captured["objective_target"] = kw["objective_target"]
            return {
                "all_ok": True,
                "Biomass_Ecoli_core_fw": 0.36,
                "ACKr_fw": 0.0,
                "ACKr_bw": 6.5,
                "prot_pool_delivery": 0.15,
            }

        fake_nlps = types.ModuleType("cobrak.nlps")
        fake_nlps.perform_nlp_irreversible_optimization_with_active_reacs_only = _fake_nlp

        m = load_cobra_model("textbook")
        m.reactions.EX_o2_e.lower_bound = -8.0
        m.reactions.EX_glc__D_e.lower_bound = -10.0
        m.reactions.ATPM.lower_bound = 14.0
        per_rxn, fec_rows = _load_ecoli_enzyme_params()

        fake_mods = {
            "cobrak": types.ModuleType("cobrak"),
            "cobrak.dataclasses": fake_dc,
            "cobrak.lps": fake_lps,
            "cobrak.nlps": fake_nlps,
            "cobrak.standard_solvers": fake_solvers,
        }
        with patch.dict(sys.modules, fake_mods), patch(
            "openfec.cobrak_bridge.has_native_cobrak", return_value=True
        ), patch("openfec.cobrak_bridge.has_native_ipopt", return_value=True):
            res = _solve_cobrak_native_or_fallback(m, per_rxn, fec_rows, e_pool_g_gdw=0.15)

        self.assertEqual(res["backend"], "cobrak_native_nlp")
        self.assertEqual(res["nlp_status"], "optimal_kappa_gamma")
        self.assertAlmostEqual(res["nlp_biomass"], 0.36, places=6)
        self.assertAlmostEqual(res["ackr"], 6.5, places=6)
        self.assertEqual(captured["objective_target"], "Biomass_Ecoli_core_fw")
        self.assertTrue(captured["with_kappa"])
        self.assertTrue(captured["with_gamma"])
        vdict = captured["variability_dict"]
        assert isinstance(vdict, dict)
        self.assertEqual(vdict["EX_o2_e_bw"], (0.0, 8.0))
        self.assertEqual(vdict["EX_glc__D_e_bw"], (0.0, 10.0))
        self.assertGreaterEqual(vdict["ATPM_fw"][0], 14.0)
        # Enzyme upper bound tightened from REF_E_POOL=0.50 to e_pool_g_gdw=0.15
        pfk_mw = per_rxn["PFK"]["mw_kda"]
        self.assertAlmostEqual(vdict["enzyme_E_PFK_of_PFK_fw"][1], 0.15 / pfk_mw, places=9)

    def test_ode_space_log_plumbing_ecoli_core(self) -> None:
        row = run_three_generation_point(
            12.0, 0.4, R_scale=11.6, dt=0.05, t_init=-0.25, t_end=0.6, T_horizon=0.3, ode_space="log"
        )
        self.assertTrue(row["fec_converged"])
        self.assertTrue(math.isfinite(row["fec_atp_min"]))
        self.assertGreater(row["fec_atp_min"], 0.5)

    def test_ich360_reuse_steady_row_and_log_ode_space(self) -> None:
        self.assertTrue(ICH360_CSV.exists(), "Verified phase3_cobrak_ich360.csv must exist")
        lookup = load_ich360_steady_lookup(ICH360_CSV)
        self.assertEqual(len(lookup), 42)
        ss_ref = lookup[ich360_steady_key(12.0, 0.4)]
        self.assertEqual(ss_ref["cobrak_backend"], "cobrak_native_nlp")
        self.assertEqual(ss_ref["cobrak_nlp_status"], "optimal_kappa_gamma")

        with patch(
            "openfec.cobrak_bridge._solve_ich360_cobrak_native_or_fallback",
            side_effect=AssertionError("steady COBRA-k solver must not be called when reusing steady row"),
        ):
            row = run_ich360_three_generation_point(
                12.0,
                0.4,
                R_scale=11.6,
                dt=0.05,
                t_init=-0.2,
                t_end=0.8,
                T_horizon=0.35,
                ode_space="log",
                reuse_steady_row=ss_ref,
            )

        for col in ICH360_STEADY_COLUMNS:
            self.assertEqual(row[col], ss_ref[col], f"Steady column {col} not preserved verbatim")
        self.assertTrue(row["fec_converged"])
        self.assertTrue(math.isfinite(row["fec_atp_min"]))
        self.assertGreater(row["fec_n_km_applied"], 100)

        # Mismatched operating point must fail fast
        with self.assertRaises(ValueError):
            run_ich360_three_generation_point(8.0, 0.4, reuse_steady_row=ss_ref)

        # Job builder wires ode_space + reuse_steady_row cleanly
        jobs = build_ich360_three_generation_jobs("smoke", ode_space="log", reuse_steady_lookup=lookup)
        self.assertEqual(len(jobs), 6)
        self.assertEqual(jobs[0]["ode_space"], "log")
        self.assertIn("reuse_steady_row", jobs[0])
        with patch(
            "openfec.cobrak_bridge._solve_ich360_cobrak_native_or_fallback",
            side_effect=AssertionError("steady COBRA-k solver must not be called via job wrapper"),
        ):
            job_short = dict(jobs[0], t_end=0.5)
            out = run_ich360_three_generation_job(job_short)
        self.assertEqual(out["cobrak_nlp_status"], "optimal_kappa_gamma")
        self.assertEqual(out["cobrak_nlp_biomass"], jobs[0]["reuse_steady_row"]["cobrak_nlp_biomass"])


if __name__ == "__main__":
    unittest.main()
