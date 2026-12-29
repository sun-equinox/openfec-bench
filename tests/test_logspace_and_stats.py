"""Unit and regression tests for log-space ODE integration and statistical rigor utilities."""

from __future__ import annotations

import json
import math
import unittest
from pathlib import Path

import numpy as np

from openfec.cobra_adapter import build_ecoli_core_overflow
from openfec.core import FECSystem, simulate_fec
from openfec.multispecies import CACHE_MODELS, build_species_fec_system
from openfec.stats import (
    benjamini_hochberg,
    bootstrap_ci,
    bootstrap_ratio_ci,
    cliffs_delta,
    mann_whitney_u,
    power_law_fit,
    scaling_sensitivity_analysis,
    wilcoxon_paired,
    wilson_ci,
)

ROOT = Path(__file__).resolve().parent.parent


def _make_fractional_ha_system(v1_0: float = 3.0, ha_val: float = 0.15) -> FECSystem:
    """Two-state pathway with fractional HA < 1 whose steady-state floor dips near 0+."""
    S = np.array([[1.0, -1.0, 0.0], [0.0, 1.0, -1.0]], dtype=float)
    Sw = np.array([[1.0], [0.0]], dtype=float)
    HA = np.array([[0.0, 0.0], [ha_val, 0.0], [0.0, ha_val]], dtype=float)
    HB = np.eye(3, dtype=float)
    x0 = np.array([1.0, 1.0], dtype=float)
    u0 = np.array([1.0, 1.0, 1.0], dtype=float)
    v_std = np.array([v1_0, 30.0, 30.0], dtype=float)
    w0 = 30.0 - v1_0
    return FECSystem(
        name=f"frac_ha_{ha_val}",
        S=S,
        Sw=Sw,
        HA=HA,
        HB=HB,
        v_std=v_std,
        w_func=lambda t, w0v=w0: np.array([w0v if t <= 0.0 else 0.0]),
        state_names=["m1", "m2"],
        flux_names=["v1", "v2", "v3"],
        x0=x0,
        u0=u0,
        xr_func=lambda t: x0.copy(),
        x_min=np.array([0.05, 0.05], dtype=float),
        x_max=np.array([np.inf, np.inf], dtype=float),
        u_min=np.full(3, 0.1, dtype=float),
        u_max=np.full(3, 5.0, dtype=float),
    )


class TestLogSpaceODEIntegrator(unittest.TestCase):
    def test_log_rhs_and_analytical_jacobian_vs_finite_difference(self) -> None:
        sys_obj = _make_fractional_ha_system(v1_0=3.0, ha_val=0.25)
        z = np.array([-4.2, 0.65], dtype=float)
        x = np.exp(z)
        u = np.array([0.8, 1.35, 0.9], dtype=float)
        t = 0.2

        g = sys_obj.log_rhs(t, z, u)
        np.testing.assert_allclose(g, sys_obj.rhs(t, x, u) / x, rtol=1e-12, atol=1e-12)

        J_an = sys_obj.log_jacobian(t, z, u).toarray()
        Ac, _, bc = sys_obj.linearize_continuous(x, u, sys_obj.eval_w(t))
        np.testing.assert_allclose(g, bc, rtol=1e-12, atol=1e-12)
        np.testing.assert_allclose(J_an, Ac.toarray(), rtol=1e-12, atol=1e-12)

        eps = 1e-6
        J_fd = np.zeros_like(J_an)
        for j in range(sys_obj.nx):
            e = np.zeros(sys_obj.nx)
            e[j] = eps
            J_fd[:, j] = (sys_obj.log_rhs(t, z + e, u) - sys_obj.log_rhs(t, z - e, u)) / (2.0 * eps)
        np.testing.assert_allclose(J_an, J_fd, rtol=1e-6, atol=1e-7)

    def test_invalid_ode_space_raises_value_error(self) -> None:
        sys_obj = _make_fractional_ha_system()
        with self.assertRaisesRegex(ValueError, "ode_space"):
            simulate_fec(
                sys_obj, Q=np.ones(2), R=np.ones(3),
                t_init=0.0, t_end=0.1, dt=0.05, T_horizon=0.1, ode_space="polar",
            )

    def test_default_linear_preservation_and_ecoli_smooth_equivalence(self) -> None:
        sys_ec = build_ecoli_core_overflow(
            o2_uptake_cap=12.0, atpm_shock_frac=0.5, substrate_elasticity=0.5
        )
        ki = sys_ec.metadata["state_index"]["atp_c"]
        Q = np.full(sys_ec.nx, 0.05)
        Q[ki] = 1.0
        R = np.full(sys_ec.nu, 10.0)

        res_def = simulate_fec(
            sys_ec, Q, R, t_init=0.0, t_end=0.8, dt=0.02, T_horizon=0.2,
            t_disturb=0.0, key_state_idx=ki, discretization="van_loan",
        )
        res_lin = simulate_fec(
            sys_ec, Q, R, t_init=0.0, t_end=0.8, dt=0.02, T_horizon=0.2,
            t_disturb=0.0, key_state_idx=ki, discretization="van_loan", ode_space="linear",
        )
        res_log = simulate_fec(
            sys_ec, Q, R, t_init=0.0, t_end=0.8, dt=0.02, T_horizon=0.2,
            t_disturb=0.0, key_state_idx=ki, discretization="van_loan", ode_space="log",
        )
        self.assertTrue(res_def["converged"] and res_lin["converged"] and res_log["converged"])
        np.testing.assert_array_equal(res_def["x"], res_lin["x"])
        np.testing.assert_array_equal(res_def["u"], res_lin["u"])
        self.assertLess(float(np.max(np.abs(res_log["x"] - res_lin["x"]))), 1e-4)
        self.assertLess(float(np.max(np.abs(res_log["u"] - res_lin["u"]))), 1e-5)

    def test_stiff_fractional_ha_log_space_recovers_where_linear_aborts(self) -> None:
        for v1_0, ha_val in [(3.0, 0.15), (2.0, 0.12)]:
            sys_obj = _make_fractional_ha_system(v1_0=v1_0, ha_val=ha_val)
            r_lin = simulate_fec(
                sys_obj, Q=np.ones(2), R=np.full(3, 50.0),
                t_init=-0.1, t_end=0.8, dt=0.05, T_horizon=0.2,
                t_disturb=0.0, key_state_idx=0, discretization="implicit_euler", ode_space="linear",
            )
            r_log = simulate_fec(
                sys_obj, Q=np.ones(2), R=np.full(3, 50.0),
                t_init=-0.1, t_end=0.8, dt=0.05, T_horizon=0.2,
                t_disturb=0.0, key_state_idx=0, discretization="implicit_euler", ode_space="log",
            )
            self.assertFalse(r_lin["converged"])
            self.assertTrue(r_log["converged"])
            self.assertTrue(np.all(np.isfinite(r_log["x"])))
            self.assertTrue(np.all(r_log["x"] > 0.0))

    def test_cached_stiff_gem_log_space_convergence(self) -> None:
        for mid, sh in [("iSB619", 0.02), ("iIT341", 0.5)]:
            if not (CACHE_MODELS / f"{mid}.json").exists():
                continue
            sys_obj, _, key_met = build_species_fec_system(
                mid, shock_frac=sh, sub_elasticity=0.25
            )
            ki = sys_obj.metadata["state_index"][key_met]
            Q = np.full(sys_obj.nx, 0.05)
            Q[ki] = 1.0
            R = np.full(sys_obj.nu, 10.0)
            res = simulate_fec(
                sys_obj, Q, R, t_init=-0.1, t_end=0.4, dt=0.05, T_horizon=0.2,
                t_disturb=0.0, key_state_idx=ki, discretization="implicit_euler", ode_space="log",
            )
            self.assertTrue(res["converged"], msg=f"log-space failed on {mid}")
            self.assertTrue(np.all(res["x"] > 0.0))


class TestStatisticalRigorModule(unittest.TestCase):
    def test_wilson_ci_bounds_and_validation(self) -> None:
        c = wilson_ci(23, 25)
        self.assertAlmostEqual(c["rate"], 0.92, places=12)
        self.assertTrue(0.70 < c["ci_low"] < c["rate"] < c["ci_high"] < 1.0)
        c0 = wilson_ci(0, 10)
        self.assertEqual(c0["ci_low"], 0.0)
        self.assertGreater(c0["ci_high"], 0.0)
        c_empty = wilson_ci(0, 0)
        self.assertTrue(math.isnan(c_empty["rate"]))
        with self.assertRaises(ValueError):
            wilson_ci(11, 10)

    def test_bootstrap_ci_and_ratio_ci(self) -> None:
        x = np.array([1.0, 2.0, 3.0, 4.0, 10.0, np.nan])
        c1 = bootstrap_ci(x, n_boot=2000, seed=7)
        c2 = bootstrap_ci(x, n_boot=2000, seed=7)
        self.assertEqual(c1, c2)
        self.assertEqual(c1["n"], 5)
        self.assertAlmostEqual(c1["estimate"], 3.0)
        self.assertLessEqual(c1["ci_low"], c1["estimate"])
        self.assertGreaterEqual(c1["ci_high"], c1["estimate"])

        c_bca = bootstrap_ci(x, n_boot=2000, seed=7, method="bca")
        self.assertTrue(c_bca["ci_low"] <= c_bca["estimate"] <= c_bca["ci_high"])

        const = bootstrap_ci([5.0, 5.0, 5.0], n_boot=500, method="bca")
        self.assertEqual(const["ci_low"], 5.0)
        self.assertEqual(const["ci_high"], 5.0)

        a = np.array([2.0, 4.0, 6.0, 8.0, 10.0])
        b = np.array([1.0, 2.0, 3.0, 4.0, 5.0])
        r = bootstrap_ratio_ci(a, b, paired=True, n_boot=2000, seed=11)
        self.assertAlmostEqual(r["ratio"], 2.0, places=12)
        self.assertAlmostEqual(r["ci_low"], 2.0, places=12)
        self.assertAlmostEqual(r["pct_change"], 100.0, places=12)

    def test_hypothesis_tests_cliffs_delta_and_bh_fdr(self) -> None:
        a = np.array([10.0, 11.0, 12.0, 13.0, 14.0, 15.0])
        b = np.array([1.0, 2.0, 3.0, 4.0, 5.0, 6.0])
        cd = cliffs_delta(a, b)
        self.assertAlmostEqual(cd["delta"], 1.0, places=12)
        self.assertEqual(cd["magnitude"], "large")

        mwu = mann_whitney_u(a, b)
        self.assertLess(mwu["p_value"], 0.01)
        self.assertAlmostEqual(mwu["cliffs_delta"], 1.0, places=12)

        w = wilcoxon_paired(a, b)
        self.assertAlmostEqual(w["rank_biserial"], 1.0, places=12)
        self.assertLess(w["p_value"], 0.05)

        w_zero = wilcoxon_paired(b, b)
        self.assertEqual(w_zero["p_value"], 1.0)
        self.assertEqual(w_zero["rank_biserial"], 0.0)

        bh = benjamini_hochberg([0.001, 0.04, 0.03, float("nan"), 0.5], alpha=0.05)
        self.assertEqual(bh["m_tested"], 4)
        self.assertAlmostEqual(bh["q_values"][0], 0.004, places=12)
        self.assertAlmostEqual(bh["q_values"][2], 0.05333333333333334, places=12)
        self.assertTrue(math.isnan(bh["q_values"][3]))
        self.assertEqual(bh["rejected"], [True, False, False, False, False])

    def test_power_law_fit_and_scaling_sensitivity(self) -> None:
        x = np.array([10.0, 20.0, 50.0, 100.0, 200.0])
        y = 2.5 * (x ** 1.75)
        fit = power_law_fit(x, y, n_boot=1000, seed=42)
        self.assertAlmostEqual(fit["exponent"], 1.75, places=10)
        self.assertAlmostEqual(fit["prefactor"], 2.5, places=10)
        self.assertAlmostEqual(fit["r_squared"], 1.0, places=10)

        rows = [
            {"method": "m1", "nv": 10, "avg_step_ms": 10.0, "converged": True, "rich_mode": False},
            {"method": "m1", "nv": 100, "avg_step_ms": 100.0, "converged": True, "rich_mode": False},
            {"method": "m1", "nv": 1000, "avg_step_ms": 1000.0, "converged": True, "rich_mode": True},
            {"method": "m1", "nv": 50, "avg_step_ms": 5000.0, "converged": False, "rich_mode": False},
        ]
        sens = scaling_sensitivity_analysis(rows)
        self.assertAlmostEqual(sens["m1"]["converged_only"]["exponent"], 1.0, places=10)
        self.assertEqual(sens["m1"]["all_rows"]["n"], 4)
        self.assertEqual(sens["m1"]["converged_only"]["n"], 3)

    def test_benchmark_stats_artifacts_and_invariants(self) -> None:
        json_path = ROOT / "results" / "phase3" / "statistical_rigor_summary.json"
        md_path = ROOT / "docs" / "STATISTICAL_ANALYSIS.md"
        self.assertTrue(json_path.exists())
        self.assertTrue(md_path.exists())
        data = json.loads(json_path.read_text(encoding="utf-8"))
        inv = data["inventory"]
        self.assertEqual(inv["unique_phase3_sweep_rows"], 53627)
        self.assertEqual(inv["total_unique_benchmark_runs"], 53977)
        self.assertEqual(inv["cobrak_threeway_overlap_rows"], 486)
        self.assertEqual(data["cobrak"]["ich360"]["n_nlp_optimal"], 126)
        self.assertEqual(data["cobrak"]["e_coli_core_threeway"]["n_nlp_optimal"], 486)
        self.assertEqual(data["cobrak"]["e_coli_core_threeway"]["n_nlp_failed_lp_fallback"], 0)
        self.assertEqual(data["cross_species_dual"]["n_total"], 2240)
        self.assertEqual(data["scalability"]["step_ms_vs_nv"]["implicit_euler"]["converged_only"]["n"], 14)
        self.assertEqual(data["scalability"]["step_ms_vs_nv"]["van_loan"]["converged_only"]["n"], 3)

    def test_log_space_overflow_guard_and_top_level_exports(self) -> None:
        # Huge positive supply drives z above _LOG_Z_MAX / expo above _LOG_EXP_MAX -> clean abort, no NaN crash.
        sys_blow = _make_fractional_ha_system(v1_0=3.0, ha_val=0.15)
        sys_blow.HA = np.array([[0.0, 0.0], [10.0, 0.0], [0.0, 10.0]], dtype=float)
        sys_blow.w_func = lambda t: np.array([27.0 if t <= 0.0 else 1e9])
        res = simulate_fec(
            sys_blow, Q=np.ones(2), R=np.ones(3),
            t_init=-0.05, t_end=0.2, dt=0.05, T_horizon=0.1,
            t_disturb=0.0, key_state_idx=0, ode_space="log",
        )
        self.assertFalse(res["converged"])

        import openfec

        for sym in (
            "wilson_ci", "bootstrap_ci", "bootstrap_ratio_ci", "cliffs_delta",
            "wilcoxon_paired", "mann_whitney_u", "benjamini_hochberg",
            "power_law_fit", "scaling_sensitivity_analysis",
            "SmilesCheckResult", "validate_smiles", "validate_uniprot_accession",
            "audit_smiles_table", "audit_kinetics_table",
        ):
            self.assertIn(sym, openfec.__all__)
            self.assertTrue(hasattr(openfec, sym), msg=f"Missing top-level export {sym}")


if __name__ == "__main__":
    unittest.main()
