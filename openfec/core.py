"""Core Flux Exponent Control (FEC) system dynamics, direct sparse OSQP MPC, and FBA baseline."""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Any, Callable, Sequence

import numpy as np
import osqp
import scipy.sparse as sp
from scipy.integrate import solve_ivp
from scipy.linalg import expm
from scipy.optimize import linprog


@dataclass
class FECSystem:
    """Generic Flux Exponent Control (FEC) metabolic system.

    Dynamics:
        v(x, u) = v_std * exp(HA @ log(x) + HB @ log(u))
        dx/dt   = S @ v(x, u) + Sw @ w(t)
    """

    name: str
    S: np.ndarray
    Sw: np.ndarray
    HA: np.ndarray
    HB: np.ndarray
    v_std: np.ndarray
    w_func: Callable[[float], np.ndarray]
    state_names: list[str]
    flux_names: list[str]
    x0: np.ndarray
    u0: np.ndarray
    xr_func: Callable[[float], np.ndarray]
    x_min: np.ndarray
    x_max: np.ndarray
    u_min: np.ndarray | None = None
    u_max: np.ndarray | None = None
    metadata: dict[str, Any] = field(default_factory=dict)

    @classmethod
    def from_cobra(cls, model: Any, **kwargs: Any) -> "FECSystem":
        from .cobra_adapter import from_cobra as _from_cobra

        return _from_cobra(model, **kwargs)

    def __post_init__(self) -> None:
        self.S = np.asarray(self.S, dtype=float)
        self.Sw = np.asarray(self.Sw, dtype=float)
        if self.Sw.ndim == 1:
            self.Sw = self.Sw[:, None]
        self.HA = np.asarray(self.HA, dtype=float)
        self.HB = np.asarray(self.HB, dtype=float)
        self.v_std = np.asarray(self.v_std, dtype=float)
        self.x0 = np.asarray(self.x0, dtype=float)
        self.u0 = np.asarray(self.u0, dtype=float)
        self.x_min = np.asarray(self.x_min, dtype=float)
        self.x_max = np.asarray(self.x_max, dtype=float)
        if self.u_min is not None:
            self.u_min = np.asarray(self.u_min, dtype=float)
        if self.u_max is not None:
            self.u_max = np.asarray(self.u_max, dtype=float)

    @property
    def nx(self) -> int:
        return int(self.S.shape[0])

    @property
    def nv(self) -> int:
        return int(self.S.shape[1])

    @property
    def nu(self) -> int:
        return int(self.HB.shape[1])

    def eval_w(self, t: float) -> np.ndarray:
        return np.atleast_1d(np.asarray(self.w_func(t), dtype=float))

    def flux(self, x: np.ndarray, u: np.ndarray) -> np.ndarray:
        log_x = np.log(np.maximum(x, 1e-12))
        log_u = np.log(np.maximum(u, 1e-12))
        return self.v_std * np.exp(self.HA @ log_x + self.HB @ log_u)

    def rhs(self, t: float, x: np.ndarray, u: np.ndarray) -> np.ndarray:
        v = self.flux(x, u)
        w = self.eval_w(t)
        return self.S @ v + self.Sw @ w

    def linearize_continuous(
        self, x: np.ndarray, u: np.ndarray, w: np.ndarray
    ) -> tuple[sp.csc_matrix, sp.csc_matrix, np.ndarray]:
        """Return sparse continuous-time Jacobian (Ac, Bc, bc) in fold-change coordinates."""
        v = self.flux(x, u)
        f0 = self.S @ v + self.Sw @ w
        inv_x = 1.0 / np.maximum(x, 1e-12)
        Ac = (inv_x[:, None] * self.S) @ (v[:, None] * self.HA)
        Bc = (inv_x[:, None] * self.S) @ (v[:, None] * self.HB)
        bc = inv_x * f0
        return sp.csc_matrix(Ac), sp.csc_matrix(Bc), bc

    def linearize_discretize(
        self, dt: float, x: np.ndarray, u: np.ndarray, w: np.ndarray
    ) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        """Exact zero-order-hold discretization in fold-change variables via Van Loan."""
        nx = self.nx
        v = self.flux(x, u)
        f0 = self.S @ v + self.Sw @ w
        inv_x = 1.0 / np.maximum(x, 1e-12)

        Ac = (inv_x[:, None] * self.S) @ (v[:, None] * self.HA)
        Bc = (inv_x[:, None] * self.S) @ (v[:, None] * self.HB)
        bc = inv_x * f0

        M = np.zeros((2 * nx, 2 * nx), dtype=float)
        M[:nx, :nx] = Ac * dt
        M[:nx, nx:] = np.eye(nx) * dt
        E = expm(M)

        Ad = E[:nx, :nx]
        psi1 = E[:nx, nx:]
        Bd = psi1 @ Bc
        bd = psi1 @ bc
        return Ad, Bd, bd


class FECMPCController:
    """Direct sparse OSQP receding-horizon controller in fold-change coordinates.

    Decision vector:
        z = [dlogx_0..dlogx_N, dlogu_0..dlogu_{N-1}, s_0..s_{N-1}]
    """

    def __init__(
        self,
        system: FECSystem,
        Q: np.ndarray,
        R: np.ndarray,
        dt_pred: float,
        T_horizon: float,
        max_step_dlogu: float | None = 0.5,
        slack_weight: float = 1e5,
        discretization: str = "van_loan",
    ) -> None:
        if discretization not in ("van_loan", "implicit_euler"):
            raise ValueError(f"Unknown discretization '{discretization}'.")
        self.system = system
        self.dt_pred = float(dt_pred)
        self.N = max(1, int(round(T_horizon / dt_pred)))
        self.nx = system.nx
        self.nu = system.nu
        self.max_step_dlogu = max_step_dlogu
        self.discretization = discretization

        Q = np.asarray(Q, dtype=float)
        R = np.asarray(R, dtype=float)
        self.Q = np.diag(Q) if Q.ndim == 1 else Q
        self.R = np.diag(R) if R.ndim == 1 else R

        nx, nu, N = self.nx, self.nu, self.N
        self.nz_x = nx * (N + 1)
        self.nz_u = nu * N
        self.nz_s = nx * N
        self.nz = self.nz_x + self.nz_u + self.nz_s

        # Build constant upper-triangular sparse Hessian P once (exact match to 1/2 z^T P z).
        Q_sp = sp.csc_matrix(2.0 * self.Q)
        P_x = sp.block_diag(
            [sp.kron(sp.eye(N, format="csc"), Q_sp, format="csc"), sp.csc_matrix((nx, nx))],
            format="csc",
        )

        R_sp = sp.csc_matrix(2.0 * self.R)
        if N == 1:
            M_u = sp.csc_matrix([[1.0]])
        else:
            diag_u = np.full(N, 2.0, dtype=float)
            diag_u[-1] = 1.0
            off_u = np.full(N - 1, -1.0, dtype=float)
            M_u = sp.diags([off_u, diag_u, off_u], offsets=[-1, 0, 1], format="csc")
        P_u = sp.kron(M_u, R_sp, format="csc")

        P_s = sp.eye(self.nz_s, format="csc") * (2.0 * slack_weight)
        self.P = sp.triu(sp.block_diag([P_x, P_u, P_s], format="csc"), format="csc")

        # Pre-build constant constraint blocks.
        self._init_block = sp.hstack(
            [sp.eye(nx, format="csc"), sp.csc_matrix((nx, self.nz - nx))], format="csc"
        )
        self._slack_block = sp.hstack(
            [
                sp.eye(N * nx, format="csc"),
                sp.csc_matrix((N * nx, nx + self.nz_u)),
                sp.eye(N * nx, format="csc"),
            ],
            format="csc",
        )
        self._eye_nz = sp.eye(self.nz, format="csc")
        self._zero_s = sp.csc_matrix((N * nx, self.nz_s))
        self._dyn_eye_next = sp.hstack(
            [sp.csc_matrix((N * nx, nx)), sp.eye(N * nx, format="csc")], format="csc"
        )
        self._dyn_pad_k = sp.csc_matrix((N * nx, nx))

        self._has_x_min = np.isfinite(system.x_min)
        self._has_x_max = np.isfinite(system.x_max)
        self._log_x_min = np.log(np.where(self._has_x_min, system.x_min, 1.0))
        self._log_x_max = np.log(np.where(self._has_x_max, system.x_max, 1.0))

        self._has_u_min = (
            np.isfinite(system.u_min) if system.u_min is not None else np.zeros(nu, dtype=bool)
        )
        self._has_u_max = (
            np.isfinite(system.u_max) if system.u_max is not None else np.zeros(nu, dtype=bool)
        )
        self._log_u_min = (
            np.log(np.where(self._has_u_min, system.u_min, 1.0))
            if system.u_min is not None
            else None
        )
        self._log_u_max = (
            np.log(np.where(self._has_u_max, system.u_max, 1.0))
            if system.u_max is not None
            else None
        )

    def step(self, t: float, x_now: np.ndarray, u_now: np.ndarray) -> tuple[np.ndarray, bool, float]:
        nx, nu, N = self.nx, self.nu, self.N
        w_now = self.system.eval_w(t)
        xr_now = np.asarray(self.system.xr_func(t), dtype=float)

        logx_init = np.log(np.maximum(x_now, 1e-12))
        logu_init = np.log(np.maximum(u_now, 1e-12))
        logx_r = np.log(np.maximum(xr_now, 1e-12))

        q = np.zeros(self.nz, dtype=float)
        q_step = 2.0 * (self.Q @ (logx_init - logx_r))
        q[: N * nx] = np.tile(q_step, N)

        I_N = sp.eye(N, format="csc")
        if self.discretization == "implicit_euler":
            Ac_sp, Bc_sp, bc = self.system.linearize_continuous(x_now, u_now, w_now)
            lhs_next = sp.eye(nx, format="csc") - self.dt_pred * Ac_sp
            dyn_x = sp.hstack(
                [sp.csc_matrix((N * nx, nx)), sp.kron(I_N, lhs_next, format="csc")], format="csc"
            ) - sp.hstack([sp.eye(N * nx, format="csc"), self._dyn_pad_k], format="csc")
            dyn_u = -sp.kron(I_N, self.dt_pred * Bc_sp, format="csc")
            bb_rep = np.tile(self.dt_pred * bc, N)
            osqp_tol, use_polish = 1e-5, False
        else:
            Ad, Bd, bb = self.system.linearize_discretize(self.dt_pred, x_now, u_now, w_now)
            dyn_x = self._dyn_eye_next - sp.hstack(
                [sp.kron(I_N, sp.csc_matrix(Ad), format="csc"), self._dyn_pad_k], format="csc"
            )
            dyn_u = -sp.kron(I_N, sp.csc_matrix(Bd), format="csc")
            bb_rep = np.tile(bb, N)
            osqp_tol, use_polish = 1e-6, True
        dyn_block = sp.hstack([dyn_x, dyn_u, self._zero_s], format="csc")

        # Soft state lower bound: dlogx_k + s_k >= log(x_min) - logx_init
        l_slack_step = np.where(self._has_x_min, self._log_x_min - logx_init, -np.inf)
        l_slack = np.tile(l_slack_step, N)
        u_slack = np.full(N * nx, np.inf, dtype=float)

        # Box bounds on z
        lb = np.full(self.nz, -np.inf, dtype=float)
        ub = np.full(self.nz, np.inf, dtype=float)
        ub_x_step = np.where(self._has_x_max, self._log_x_max - logx_init, np.inf)
        ub[: N * nx] = np.tile(ub_x_step, N)

        lb_u_step = np.full(nu, -np.inf, dtype=float)
        ub_u_step = np.full(nu, np.inf, dtype=float)
        if self._log_u_min is not None:
            lb_u_step = np.where(self._has_u_min, self._log_u_min - logu_init, -np.inf)
        if self._log_u_max is not None:
            ub_u_step = np.where(self._has_u_max, self._log_u_max - logu_init, np.inf)
        if self.max_step_dlogu is not None:
            lb_u_step = np.maximum(lb_u_step, -self.max_step_dlogu)
            ub_u_step = np.minimum(ub_u_step, self.max_step_dlogu)
        lb[self.nz_x : self.nz_x + self.nz_u] = np.tile(lb_u_step, N)
        ub[self.nz_x : self.nz_x + self.nz_u] = np.tile(ub_u_step, N)
        lb[self.nz_x + self.nz_u :] = 0.0

        A = sp.vstack([self._init_block, dyn_block, self._slack_block, self._eye_nz], format="csc")
        l = np.concatenate([np.zeros(nx), bb_rep, l_slack, lb])
        u = np.concatenate([np.zeros(nx), bb_rep, u_slack, ub])

        solver = osqp.OSQP()
        solver.setup(
            P=self.P,
            q=q,
            A=A,
            l=l,
            u=u,
            verbose=False,
            eps_abs=osqp_tol,
            eps_rel=osqp_tol,
            max_iter=4000,
            polishing=use_polish,
        )
        res = solver.solve()
        if res.info.status_val not in (1, 2) or res.x is None:
            return np.zeros_like(u_now), True, 0.0

        dlogu0 = np.asarray(res.x[self.nz_x : self.nz_x + nu], dtype=float)
        slack_max = float(np.max(res.x[self.nz_x + self.nz_u :]))
        du = u_now * (np.exp(dlogu0) - 1.0)
        return du, False, slack_max


class _IntegrationAbort(Exception):
    """Internal abort raised when Radau fallback hits blowup or evaluation cap."""


def _rk4_step(system: FECSystem, t: float, x: np.ndarray, u: np.ndarray, dt: float) -> np.ndarray:
    """Two-substep RK4 over [t, t + dt]."""
    h = 0.5 * dt
    cur = x
    tau = t
    for _ in range(2):
        k1 = system.rhs(tau, cur, u)
        k2 = system.rhs(tau + 0.5 * h, cur + 0.5 * h * k1, u)
        k3 = system.rhs(tau + 0.5 * h, cur + 0.5 * h * k2, u)
        k4 = system.rhs(tau + h, cur + h * k3, u)
        cur = cur + (h / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4)
        tau += h
    return cur


def simulate_fec(
    system: FECSystem,
    Q: np.ndarray,
    R: np.ndarray,
    t_init: float,
    t_end: float,
    dt: float,
    T_horizon: float,
    t_disturb: float = 0.0,
    key_state_idx: int = 0,
    max_step_dlogu: float | None = 0.5,
    dt_pred: float | None = None,
    discretization: str = "van_loan",
) -> dict[str, Any]:
    """Run closed-loop FEC-MPC simulation and compute dynamic metrics."""
    ctrl = FECMPCController(
        system, Q, R,
        dt_pred=dt if dt_pred is None else dt_pred,
        T_horizon=T_horizon,
        max_step_dlogu=max_step_dlogu,
        discretization=discretization,
    )
    nsim = int(round((t_end - t_init) / dt))
    t_arr = t_init + dt * np.arange(nsim + 1)

    x_traj = np.zeros((system.nx, nsim + 1), dtype=float)
    u_traj = np.zeros((system.nu, nsim + 1), dtype=float)
    v_traj = np.zeros((system.nv, nsim + 1), dtype=float)
    nw = system.Sw.shape[1]
    w_traj = np.zeros((nw, nsim + 1), dtype=float)

    x_now = system.x0.copy()
    u_now = system.u0.copy()
    x_traj[:, 0] = x_now
    u_traj[:, 0] = u_now
    v_traj[:, 0] = system.flux(x_now, u_now)
    w_traj[:, 0] = system.eval_w(t_arr[0])

    converged = True
    max_slack = 0.0
    for i in range(nsim):
        t = float(t_arr[i])
        du, stop_flag, slack = ctrl.step(t, x_now, u_now)
        max_slack = max(max_slack, slack)
        if stop_flag:
            converged = False
            break
        u_next = np.maximum(u_now + du, 1e-12)
        if system.u_min is not None:
            u_next = np.maximum(u_next, system.u_min)
        if system.u_max is not None:
            u_next = np.minimum(u_next, system.u_max)
        u_now = u_next

        x_cand = _rk4_step(system, t, x_now, u_now, dt)
        if np.any(~np.isfinite(x_cand)) or np.any(x_cand <= 0):
            n_evals = 0
            max_evals = max(4000, 20 * system.nx)

            def _guarded_rhs(tau: float, y: np.ndarray) -> np.ndarray:
                nonlocal n_evals
                n_evals += 1
                if (
                    n_evals > max_evals
                    or np.any(~np.isfinite(y))
                    or np.any(y <= 1e-12)
                    or np.any(y > 1e6)
                ):
                    raise _IntegrationAbort()
                return system.rhs(tau, y, u_now)

            try:
                sol = solve_ivp(
                    _guarded_rhs,
                    (t, t + dt),
                    x_now,
                    method="Radau",
                    rtol=1e-6,
                    atol=1e-8,
                )
            except _IntegrationAbort:
                converged = False
                break
            if not sol.success or np.any(~np.isfinite(sol.y[:, -1])) or np.any(sol.y[:, -1] <= 0):
                converged = False
                break
            x_cand = sol.y[:, -1]

        x_now = x_cand
        x_traj[:, i + 1] = x_now
        u_traj[:, i + 1] = u_now
        v_traj[:, i + 1] = system.flux(x_now, u_now)
        w_traj[:, i + 1] = system.eval_w(float(t_arr[i + 1]))

    post = t_arr >= t_disturb
    key_post = x_traj[key_state_idx, post]
    t_post = t_arr[post]
    xr_end = float(np.asarray(system.xr_func(t_end), dtype=float)[key_state_idx])
    dlogu_diff = np.diff(np.log(np.maximum(u_traj, 1e-12)), axis=1) / dt
    effort = float(np.sum(dlogu_diff**2) * dt)

    outside = np.where(np.abs(key_post - xr_end) > 0.02 * max(abs(xr_end), 1e-6))[0]
    settling_time = float(t_post[outside[-1]] - t_disturb) if outside.size else 0.0
    max_bound_viol = float(
        np.max(
            np.maximum(
                0.0,
                np.where(np.isfinite(system.x_min)[:, None], system.x_min[:, None] - x_traj, 0.0),
            )
        )
    )

    metrics = {
        "converged": converged,
        "max_slack": max_slack,
        "max_x_min_violation": max_bound_viol,
        "key_state_min_post": float(np.min(key_post)),
        "key_state_p2p_post": float(np.max(key_post) - np.min(key_post)),
        "settling_time_2pct": settling_time,
        "control_effort": effort,
    }
    return {
        "t": t_arr,
        "x": x_traj,
        "u": u_traj,
        "v": v_traj,
        "w": w_traj,
        "converged": converged,
        "metrics": metrics,
    }


def solve_static_fba(
    S: np.ndarray,
    Sw: np.ndarray,
    w: np.ndarray,
    c_obj: np.ndarray,
    v_bounds: Sequence[tuple[float, float | None]],
) -> np.ndarray:
    """Solve static FBA LP: min c_obj^T v s.t. S v = -Sw w, v in v_bounds."""
    S = np.asarray(S, dtype=float)
    Sw = np.asarray(Sw, dtype=float)
    if Sw.ndim == 1:
        Sw = Sw[:, None]
    w = np.atleast_1d(np.asarray(w, dtype=float))
    res = linprog(
        c=np.asarray(c_obj, dtype=float),
        A_eq=S,
        b_eq=-(Sw @ w),
        bounds=list(v_bounds),
        method="highs",
    )
    if not res.success:
        raise RuntimeError(f"Static FBA infeasible: {res.message}")
    return np.asarray(res.x, dtype=float)
