"""Unit tests for Step 3 sparse MPC scaling, BiGG catalog, and COBRA-k bridge."""

from __future__ import annotations

import json
import unittest
from pathlib import Path

import numpy as np
import scipy.sparse as sp

from openfec.cobrak_bridge import run_three_generation_point
from openfec.core import FECMPCController, FECSystem

ROOT = Path(__file__).resolve().parent.parent


def _dense_ref_P(Q: np.ndarray, R: np.ndarray, nx: int, nu: int, N: int, slack_weight: float) -> np.ndarray:
    nz_x, nz_u, nz_s = nx * (N + 1), nu * N, nx * N
    nz = nz_x + nz_u + nz_s
    P = np.zeros((nz, nz), dtype=float)
    for k in range(N):
        ix = slice((k + 1) * nx, (k + 2) * nx)
        P[ix, ix] += 2.0 * Q
        iu = slice(nz_x + k * nu, nz_x + (k + 1) * nu)
        P[iu, iu] += 2.0 * R
        if k > 0:
            ip = slice(nz_x + (k - 1) * nu, nz_x + k * nu)
            P[ip, ip] += 2.0 * R
            P[ip, iu] -= 2.0 * R
            P[iu, ip] -= 2.0 * R
        isl = slice(nz_x + nz_u + k * nx, nz_x + nz_u + (k + 1) * nx)
        P[isl, isl] += 2.0 * slack_weight * np.eye(nx)
    return sp.triu(sp.csc_matrix(P), format="csc").toarray()


def _dummy_sys(nx: int, nu: int) -> FECSystem:
    return FECSystem(
        name="dummy",
        S=np.zeros((nx, nu)),
        Sw=np.zeros((nx, 1)),
        HA=np.zeros((nu, nx)),
        HB=np.eye(nu),
        v_std=np.ones(nu),
        w_func=lambda t: np.ones(1),
        state_names=[f"x{i}" for i in range(nx)],
        flux_names=[f"v{j}" for j in range(nu)],
        x0=np.ones(nx),
        u0=np.ones(nu),
        xr_func=lambda t: np.ones(nx),
        x_min=np.full(nx, 0.2),
        x_max=np.full(nx, np.inf),
    )


class TestPhase3Step3(unittest.TestCase):
    def test_sparse_hessian_exact_match_dense(self) -> None:
        rng = np.random.default_rng(1)
        nx, nu, sw = 4, 3, 1e4
        Q = np.diag(rng.uniform(0.1, 2.0, size=nx))
        R = np.diag(rng.uniform(0.5, 5.0, size=nu))
        sys_obj = _dummy_sys(nx, nu)
        for N in (1, 5):
            ctrl = FECMPCController(sys_obj, Q, R, dt_pred=0.1, T_horizon=0.1 * N, slack_weight=sw)
            P_ref = _dense_ref_P(Q, R, nx, nu, N, sw)
            self.assertLess(float(np.max(np.abs(ctrl.P.toarray() - P_ref))), 1e-12)

    def test_large_scale_controller_init_sparse(self) -> None:
        sys_big = _dummy_sys(nx=300, nu=500)
        ctrl = FECMPCController(sys_big, np.ones(300), np.ones(500), dt_pred=0.1, T_horizon=0.5)
        self.assertEqual(ctrl.nz, 300 * 6 + 500 * 5 + 300 * 5)
        self.assertLess(ctrl.P.nnz, 50_000)

    def test_bigg_catalog_verified(self) -> None:
        cat_path = ROOT / "data" / "phase3" / "bigg_species_catalog.json"
        if not cat_path.exists():
            self.skipTest("Catalog audit not yet generated.")
        rows = json.loads(cat_path.read_text(encoding="utf-8"))
        ok = [r for r in rows if r.get("feasible")]
        self.assertGreaterEqual(len(ok), 8)
        for r in ok:
            self.assertLess(r["ss_residual"], 1e-10)

    def test_cobrak_threeway_smoke_point(self) -> None:
        row = run_three_generation_point(12.0, 0.4, R_scale=11.6, dt=0.05, t_init=-0.25, t_end=0.8, T_horizon=0.3)
        self.assertTrue(row["fec_converged"])
        self.assertGreater(row["cobrak_biomass"], 0.0)
        self.assertIn(row["cobrak_backend"], ("cobrak_native_lp", "cobrak_native_nlp", "scipy_ecmm_fallback"))

    def test_implicit_euler_parity_on_ecoli_core(self) -> None:
        from openfec.cobra_adapter import build_ecoli_core_overflow
        from openfec.core import simulate_fec

        sys_obj = build_ecoli_core_overflow(o2_uptake_cap=12.0, atpm_shock_frac=0.8)
        ki = sys_obj.metadata["state_index"]["atp_c"]
        q = np.full(sys_obj.nx, 0.05)
        q[ki] = 1.0
        r = np.full(sys_obj.nu, 11.6)
        res_vl = simulate_fec(sys_obj, Q=q, R=r, t_init=-0.25, t_end=1.0, dt=0.025, T_horizon=0.4, key_state_idx=ki, discretization="van_loan")
        res_ie = simulate_fec(sys_obj, Q=q, R=r, t_init=-0.25, t_end=1.0, dt=0.025, T_horizon=0.4, key_state_idx=ki, discretization="implicit_euler")
        self.assertTrue(res_vl["converged"] and res_ie["converged"])
        diff = abs(res_vl["metrics"]["key_state_min_post"] - res_ie["metrics"]["key_state_min_post"])
        self.assertLess(diff, 0.03)


if __name__ == "__main__":
    unittest.main()
