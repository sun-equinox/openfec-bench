"""Rigor and generality tests for core FEC math, MPC horizon, COBRA adapter, and plotting."""

from __future__ import annotations

import math
import subprocess
import sys
import unittest

import cobra
import numpy as np

from openfec.cobra_adapter import from_cobra
from openfec.core import FECMPCController, FECSystem, simulate_fec
from openfec.external_data import strip_compartment


def _make_two_state_system(
    *, x0=None, u0=None, x_max=None, w_func=None
) -> FECSystem:
    S = np.array([[1.0, -1.0, 0.0], [0.0, 1.0, -1.0]], dtype=float)
    Sw = np.array([[0.0], [-1.0]], dtype=float)
    HA = np.array([[0.0, -0.3], [0.8, 0.0], [0.0, 0.7]], dtype=float)
    HB = np.eye(3, dtype=float)
    x0_arr = np.ones(2) if x0 is None else np.asarray(x0, dtype=float)
    u0_arr = np.ones(3) if u0 is None else np.asarray(u0, dtype=float)
    v_ref = np.array([3.0, 3.0, 2.0], dtype=float)
    v_std = v_ref / np.exp(HA @ np.log(x0_arr) + HB @ np.log(u0_arr))
    eff_w = (lambda t: np.array([1.0 + (0.6 if t > 0.0 else 0.0)])) if w_func is None else w_func
    return FECSystem(
        name="two_state_test", S=S, Sw=Sw, HA=HA, HB=HB, v_std=v_std, w_func=eff_w,
        state_names=["m1", "m2"], flux_names=["v1", "v2", "v3"],
        x0=x0_arr, u0=u0_arr, xr_func=lambda t, xr=x0_arr.copy(): xr,
        x_min=np.full(2, 0.2),
        x_max=np.full(2, np.inf) if x_max is None else np.asarray(x_max, dtype=float),
        u_min=np.full(3, 0.1), u_max=np.full(3, 5.0),
        metadata={"v_ref": v_ref.tolist()},
    )


class TestCoreRigorAndGenerality(unittest.TestCase):
    def test_off_steady_state_linearize_continuous_vs_finite_difference(self) -> None:
        sys_obj = _make_two_state_system()
        x = np.array([1.35, 0.72], dtype=float)
        u = np.array([0.85, 1.4, 0.9], dtype=float)
        w = np.array([1.8], dtype=float)

        Ac, Bc, bc = sys_obj.linearize_continuous(x, u, w)
        self.assertGreater(float(np.linalg.norm(bc)), 0.1)

        def log_rhs(log_x: np.ndarray, log_u: np.ndarray) -> np.ndarray:
            xv = np.exp(log_x)
            uv = np.exp(log_u)
            return (sys_obj.S @ sys_obj.flux(xv, uv) + sys_obj.Sw @ w) / xv

        lx, lu = np.log(x), np.log(u)
        eps = 1e-6
        Ac_fd = np.zeros((sys_obj.nx, sys_obj.nx), dtype=float)
        for j in range(sys_obj.nx):
            e = np.zeros(sys_obj.nx)
            e[j] = eps
            Ac_fd[:, j] = (log_rhs(lx + e, lu) - log_rhs(lx - e, lu)) / (2.0 * eps)

        Bc_fd = np.zeros((sys_obj.nx, sys_obj.nu), dtype=float)
        for j in range(sys_obj.nu):
            e = np.zeros(sys_obj.nu)
            e[j] = eps
            Bc_fd[:, j] = (log_rhs(lx, lu + e) - log_rhs(lx, lu - e)) / (2.0 * eps)

        self.assertLess(float(np.max(np.abs(bc - log_rhs(lx, lu)))), 1e-12)
        self.assertLess(float(np.max(np.abs(Ac.toarray() - Ac_fd))), 1e-7)
        self.assertLess(float(np.max(np.abs(Bc.toarray() - Bc_fd))), 1e-7)

    def test_mpc_n1_tracking_and_x_max_feasibility_above_bound(self) -> None:
        sys_obj = _make_two_state_system()
        res_q0 = simulate_fec(
            sys_obj, Q=np.zeros(2), R=np.ones(3), t_init=-0.1, t_end=0.5, dt=0.1, T_horizon=0.1
        )
        res_qh = simulate_fec(
            sys_obj, Q=np.full(2, 1e3), R=np.ones(3), t_init=-0.1, t_end=0.5, dt=0.1, T_horizon=0.1
        )
        self.assertTrue(res_q0["converged"] and res_qh["converged"])
        self.assertGreater(float(np.max(np.abs(res_qh["u"] - res_q0["u"]))), 1e-2)

        sys_cap = _make_two_state_system(x_max=np.array([1.2, np.inf]))
        ctrl = FECMPCController(sys_cap, Q=np.ones(2), R=np.ones(3), dt_pred=0.1, T_horizon=0.3)
        du, stop_flag, slack = ctrl.step(0.0, np.array([1.25, 1.0]), sys_cap.u0)
        self.assertFalse(stop_flag)
        self.assertTrue(np.isfinite(slack))
        self.assertTrue(np.all(np.isfinite(du)))

    def test_failed_and_unsettled_run_metrics_no_zero_padding(self) -> None:
        # Mid-run abort after t_disturb=0: huge negative drain forces state <= 0 and Radau abort.
        sys_abort = _make_two_state_system(
            w_func=lambda t: np.array([1.0 if t <= 0.1 else 1e5]),
        )
        res = simulate_fec(
            sys_abort, Q=np.ones(2), R=np.ones(3), t_init=-0.1, t_end=0.6, dt=0.05, T_horizon=0.15,
            key_state_idx=1,
        )
        self.assertFalse(res["converged"])
        self.assertTrue(math.isnan(res["metrics"]["settling_time_2pct"]))
        self.assertTrue(np.isnan(res["x"][:, -1]).all())
        self.assertGreater(res["metrics"]["key_state_min_post"], 0.0)

        # Converged run that never settles within 2% by t_end must also report NaN settling time.
        sys_drift = _make_two_state_system()
        res_unsettled = simulate_fec(
            sys_drift, Q=np.zeros(2), R=np.full(3, 10.0), t_init=-0.1, t_end=0.3, dt=0.05,
            T_horizon=0.15, key_state_idx=1,
        )
        self.assertTrue(res_unsettled["converged"])
        self.assertTrue(math.isnan(res_unsettled["metrics"]["settling_time_2pct"]))

    def test_system_validation_and_recalibrate_v_std_non_unit_x0(self) -> None:
        base = _make_two_state_system()
        base_kw = dict(
            name="v", S=base.S, Sw=base.Sw, HA=base.HA, HB=base.HB, v_std=base.v_std,
            w_func=base.w_func, state_names=base.state_names, flux_names=base.flux_names,
            x0=base.x0, u0=base.u0, xr_func=base.xr_func, x_min=base.x_min, x_max=base.x_max,
        )
        for override, pat in [
            ({"S": np.ones(3)}, "S"),
            ({"x0": np.array([0.0, 1.0])}, "x0"),
            ({"u0": np.array([1.0, -0.5, 1.0])}, "u0"),
        ]:
            with self.assertRaisesRegex(ValueError, pat):
                FECSystem(**(base_kw | override))

        sys_nu = _make_two_state_system(x0=np.array([2.4, 0.35]), u0=np.array([0.6, 1.5, 0.9]))
        v_ref = np.array(sys_nu.metadata["v_ref"], dtype=float)
        sys_nu.HA = np.array([[0.2, -0.5], [0.4, 0.1], [-0.1, 0.9]], dtype=float)
        sys_nu.recalibrate_v_std(v_ref)
        self.assertLess(float(np.linalg.norm(sys_nu.rhs(0.0, sys_nu.x0, sys_nu.u0))), 1e-12)
        np.testing.assert_allclose(sys_nu.flux(sys_nu.x0, sys_nu.u0), v_ref, atol=1e-12)

    def test_synthetic_cobra_model_generality_and_typo_errors(self) -> None:
        model = cobra.Model("synthetic_non_ecoli")
        model.compartments = {"cyt": "cytoplasm", "ext": "extracellular"}
        sub_ext = cobra.Metabolite("sub_ext", compartment="ext")
        prod_ext = cobra.Metabolite("prod_ext", compartment="ext")
        sink_ext = cobra.Metabolite("sink_ext", compartment="ext")
        m1 = cobra.Metabolite("m1_cyt", compartment="cyt")
        m2 = cobra.Metabolite("m2_cyt", compartment="cyt")

        for rid, met, lb, ub in [
            ("BND_sub", sub_ext, -10.0, 0.0),
            ("BND_prod", prod_ext, 0.0, 100.0),
            ("BND_sink", sink_ext, 0.0, 100.0),
        ]:
            rxn = cobra.Reaction(rid, lower_bound=lb, upper_bound=ub)
            rxn.add_metabolites({met: -1.0})
            model.add_reactions([rxn])

        for rid, stoich, lb, ub in [
            ("R_in", {sub_ext: -1.0, m1: 1.0}, 0.0, 100.0),
            ("R_mid", {m1: -1.0, m2: 1.0}, 0.0, 100.0),
            ("R_out", {m2: -1.0, prod_ext: 1.0}, 0.0, 100.0),
            ("R_load", {m2: -1.0, sink_ext: 1.0}, 2.0, 2.0),
        ]:
            rxn = cobra.Reaction(rid, lower_bound=lb, upper_bound=ub)
            rxn.add_metabolites(stoich)
            model.add_reactions([rxn])
        model.objective = "R_out"

        sys_obj = from_cobra(
            model,
            compartments=("cyt",),
            buffered_metabolites=(),
            disturbance_reactions=("R_load",),
            disturbance_step=0.4,
            controllable_reactions=("R_in", "R_mid"),
            x_max_overrides={"m1_cyt": 3.5},
        )
        self.assertEqual((sys_obj.nx, sys_obj.nv, sys_obj.nu), (2, 3, 2))
        self.assertEqual(sys_obj.x_max[sys_obj.metadata["state_index"]["m1_cyt"]], 3.5)
        self.assertLess(float(np.linalg.norm(sys_obj.rhs(0.0, sys_obj.x0, sys_obj.u0))), 1e-12)

        sim = simulate_fec(
            sys_obj, Q=np.ones(sys_obj.nx), R=np.ones(sys_obj.nu),
            t_init=-0.1, t_end=0.6, dt=0.05, T_horizon=0.2,
        )
        self.assertTrue(sim["converged"])

        with self.assertRaises(KeyError):
            from_cobra(
                model, compartments=("cyt",), buffered_metabolites=(),
                disturbance_reactions=("R_load",), u_max_overrides={"R_TYPO": 1.5},
            )
        with self.assertRaises(KeyError):
            from_cobra(
                model, compartments=("cyt",), buffered_metabolites=(),
                disturbance_reactions=("R_load",), x_min_overrides={"m_typo": 0.2},
            )

    def test_strip_compartment_formats_and_stereochemistry(self) -> None:
        self.assertEqual(strip_compartment("atp_c"), "atp")
        self.assertEqual(strip_compartment("glc__D_c0"), "glc__D")
        self.assertEqual(strip_compartment("pyr[c]"), "pyr")
        self.assertEqual(strip_compartment("glc__D"), "glc__D")
        self.assertEqual(strip_compartment("lac__L_e"), "lac__L")

    def test_plotting_phase3_import_preserves_matplotlib_backend(self) -> None:
        code = (
            "import matplotlib; matplotlib.use('svg'); "
            "before = matplotlib.get_backend(); "
            "import openfec.plotting_phase3; "
            "after = matplotlib.get_backend(); "
            "assert before == after, f'{before} != {after}'"
        )
        proc = subprocess.run([sys.executable, "-c", code], capture_output=True, text=True)
        self.assertEqual(proc.returncode, 0, msg=proc.stderr)


if __name__ == "__main__":
    unittest.main()
