"""Core Flux Exponent Control (FEC) system dynamics, direct sparse OSQP MPC, and FBA baseline."""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Any, Callable, Mapping, Sequence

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
        self._validate()

    def _validate(self) -> None:
        """Check matrix shapes, broadcast bounds and require strictly positive x0/u0."""
        if self.S.ndim != 2:
            raise ValueError(f"S must be 2-D (nx, nv); got shape {self.S.shape}.")
        nx, nv = self.S.shape
        if self.Sw.ndim != 2 or self.Sw.shape[0] != nx:
            raise ValueError(f"Sw must have shape ({nx}, nw); got {self.Sw.shape}.")
        if self.HA.shape != (nv, nx):
            raise ValueError(f"HA must have shape ({nv}, {nx}); got {self.HA.shape}.")
        if self.HB.ndim != 2 or self.HB.shape[0] != nv:
            raise ValueError(f"HB must have shape ({nv}, nu); got {self.HB.shape}.")
        nu = self.HB.shape[1]
        if self.v_std.shape != (nv,):
            raise ValueError(f"v_std must have shape ({nv},); got {self.v_std.shape}.")
        if self.x0.shape != (nx,):
            raise ValueError(f"x0 must have shape ({nx},); got {self.x0.shape}.")
        if self.u0.shape != (nu,):
            raise ValueError(f"u0 must have shape ({nu},); got {self.u0.shape}.")
        for label, arr in (("S", self.S), ("Sw", self.Sw), ("HA", self.HA), ("HB", self.HB), ("v_std", self.v_std)):
            if not np.all(np.isfinite(arr)):
                raise ValueError(f"{label} contains non-finite entries.")
        if not (np.all(np.isfinite(self.x0)) and np.all(self.x0 > 0.0)):
            raise ValueError("x0 must be finite and strictly positive (log-coordinates).")
        if not (np.all(np.isfinite(self.u0)) and np.all(self.u0 > 0.0)):
            raise ValueError("u0 must be finite and strictly positive (log-coordinates).")
        self.x_min = self._as_bound(self.x_min, nx, "x_min")
        self.x_max = self._as_bound(self.x_max, nx, "x_max")
        if self.u_min is not None:
            self.u_min = self._as_bound(self.u_min, nu, "u_min")
        if self.u_max is not None:
            self.u_max = self._as_bound(self.u_max, nu, "u_max")
        if self.len_mismatch(self.state_names, nx) or self.len_mismatch(self.flux_names, nv):
            sn_len = len(self.state_names) if self.state_names is not None else None
            fn_len = len(self.flux_names) if self.flux_names is not None else None
            raise ValueError(
                f"state_names/flux_names lengths ({sn_len}, {fn_len}) "
                f"must match (nx, nv) = ({nx}, {nv})."
            )

    @staticmethod
    def len_mismatch(names: Sequence[str] | None, n: int) -> bool:
        return names is not None and len(names) != n

    @staticmethod
    def _as_bound(arr: Any, n: int, label: str) -> np.ndarray:
        out = np.asarray(arr, dtype=float)
        if out.ndim == 0:
            return np.full(n, float(out), dtype=float)
        if out.shape != (n,):
            raise ValueError(f"{label} must be a scalar or have shape ({n},); got {out.shape}.")
        return out.copy()

    def recalibrate_v_std(self, v_ref: np.ndarray | None = None) -> np.ndarray:
        """Rescale ``v_std`` so that ``flux(x0, u0) == v_ref`` exactly (in place).

        Call after any edit of ``HA``/``HB`` so the steady state is preserved even when
        ``x0 != 1``. ``v_ref`` defaults to ``metadata['v_ref']`` when present; raises
        ``ValueError`` if neither ``v_ref`` nor ``metadata['v_ref']`` is available.
        """
        if v_ref is None:
            v_ref = self.metadata.get("v_ref") if self.metadata else None
        if v_ref is None:
            raise ValueError("recalibrate_v_std needs v_ref (none passed and metadata['v_ref'] missing).")
        v_ref = np.asarray(v_ref, dtype=float)
        if v_ref.shape != (self.nv,):
            raise ValueError(f"v_ref must have shape ({self.nv},); got {v_ref.shape}.")
        expo = self.HA @ np.log(self.x0) + self.HB @ np.log(self.u0)
        self.v_std = v_ref / np.exp(expo)
        return self.v_std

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
        # Values are clamped at 1e-12 before the log to stay finite on non-positive input.
        log_x = np.log(np.maximum(x, 1e-12))
        log_u = np.log(np.maximum(u, 1e-12))
        return self.v_std * np.exp(self.HA @ log_x + self.HB @ log_u)

    def rhs(self, t: float, x: np.ndarray, u: np.ndarray) -> np.ndarray:
        v = self.flux(x, u)
        w = self.eval_w(t)
        return self.S @ v + self.Sw @ w

    def log_rhs(self, t: float, z: np.ndarray, u: np.ndarray) -> np.ndarray:
        """Log-space dynamics dz/dt = exp(-z) * (S @ v(exp(z), u) + Sw @ w(t))."""
        z_arr = np.asarray(z, dtype=float)
        log_u = np.log(np.maximum(np.asarray(u, dtype=float), 1e-12))
        v = self.v_std * np.exp(self.HA @ z_arr + self.HB @ log_u)
        w = self.eval_w(t)
        return np.exp(-z_arr) * (self.S @ v + self.Sw @ w)

    def log_jacobian(
        self,
        t: float,
        z: np.ndarray,
        u: np.ndarray,
        *,
        S_sp: sp.csc_matrix | None = None,
        HA_sp: sp.csc_matrix | None = None,
    ) -> sp.csc_matrix:
        """Exact analytical Jacobian d(dz/dt)/dz = diag(e^-z) S diag(v) HA - diag(dz/dt)."""
        z_arr = np.asarray(z, dtype=float)
        log_u = np.log(np.maximum(np.asarray(u, dtype=float), 1e-12))
        inv_x = np.exp(-z_arr)
        v = self.v_std * np.exp(self.HA @ z_arr + self.HB @ log_u)
        f = self.S @ v + self.Sw @ self.eval_w(t)
        bc = inv_x * f
        S_mat = sp.csc_matrix(self.S) if S_sp is None else S_sp
        HA_mat = sp.csc_matrix(self.HA) if HA_sp is None else HA_sp
        return (sp.diags(inv_x, format="csc") @ S_mat) @ (sp.diags(v, format="csc") @ HA_mat) - sp.diags(bc, format="csc")

    def linearize_continuous(
        self, x: np.ndarray, u: np.ndarray, w: np.ndarray
    ) -> tuple[sp.csc_matrix, sp.csc_matrix, np.ndarray]:
        """Return continuous-time Jacobian (Ac, Bc, bc) of d(log x)/dt = f(x,u,w)/x.

        d/d(log x_j) [f_i/x_i] = (1/x_i) sum_k S_ik v_k HA_kj - delta_ij f_i/x_i, so the
        ``- diag(bc)`` term is required whenever the linearization point is off steady state.
        """
        Ac, Bc, bc = self._jacobian_dense(x, u, w)
        return sp.csc_matrix(Ac), sp.csc_matrix(Bc), bc

    def _jacobian_dense(
        self, x: np.ndarray, u: np.ndarray, w: np.ndarray
    ) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        v = self.flux(x, u)
        f0 = self.S @ v + self.Sw @ np.atleast_1d(np.asarray(w, dtype=float))
        inv_x = 1.0 / np.maximum(x, 1e-12)
        bc = inv_x * f0
        Ac = (inv_x[:, None] * self.S) @ (v[:, None] * self.HA) - np.diag(bc)
        Bc = (inv_x[:, None] * self.S) @ (v[:, None] * self.HB)
        return Ac, Bc, bc

    def linearize_discretize(
        self, dt: float, x: np.ndarray, u: np.ndarray, w: np.ndarray
    ) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        """Exact zero-order-hold discretization in fold-change variables via Van Loan."""
        nx = self.nx
        Ac, Bc, bc = self._jacobian_dense(x, u, w)

        M = np.zeros((2 * nx, 2 * nx), dtype=float)
        M[:nx, :nx] = Ac * dt
        M[:nx, nx:] = np.eye(nx) * dt
        E = expm(M)

        Ad = E[:nx, :nx]
        psi1 = E[:nx, nx:]
        Bd = psi1 @ Bc
        bd = psi1 @ bc
        return Ad, Bd, bd


DEFAULT_OSQP_SETTINGS: dict[str, Any] = {
    "verbose": False,
    "eps_abs": 1e-6,
    "eps_rel": 1e-6,
    "max_iter": 4000,
    "polishing": True,
}


class FECMPCController:
    """Direct sparse OSQP receding-horizon controller in fold-change coordinates.

    Decision vector:
        z = [dlogx_0..dlogx_N, dlogu_0..dlogu_{N-1}, s_1..s_N]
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
        osqp_settings: Mapping[str, Any] | None = None,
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
        self.osqp_settings: dict[str, Any] = dict(DEFAULT_OSQP_SETTINGS)
        if osqp_settings is not None:
            self.osqp_settings.update(osqp_settings)

        Q = np.asarray(Q, dtype=float)
        R = np.asarray(R, dtype=float)
        self.Q = np.diag(Q) if Q.ndim == 1 else Q
        self.R = np.diag(R) if R.ndim == 1 else R
        if self.Q.shape != (self.nx, self.nx):
            raise ValueError(f"Q must have shape ({self.nx}, {self.nx}); got {self.Q.shape}.")
        if self.R.shape != (self.nu, self.nu):
            raise ValueError(f"R must have shape ({self.nu}, {self.nu}); got {self.R.shape}.")

        nx, nu, N = self.nx, self.nu, self.N
        self.nz_x = nx * (N + 1)
        self.nz_u = nu * N
        self.nz_s = nx * N
        self.nz = self.nz_x + self.nz_u + self.nz_s

        # Build constant upper-triangular sparse Hessian P once (exact match to 1/2 z^T P z).
        # Weight predicted states dlogx_1..dlogx_N (dlogx_0 is fixed to 0).
        Q_sp = sp.csc_matrix(2.0 * self.Q)
        P_x = sp.block_diag(
            [sp.csc_matrix((nx, nx)), sp.kron(sp.eye(N, format="csc"), Q_sp, format="csc")],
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
        # Soft x_min applies to predicted states k=1..N: dlogx_k + s_k >= log(x_min) - logx_init.
        self._slack_block = sp.hstack(
            [
                sp.csc_matrix((N * nx, nx)),
                sp.eye(N * nx, format="csc"),
                sp.csc_matrix((N * nx, self.nz_u)),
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
        q[nx : (N + 1) * nx] = np.tile(q_step, N)

        I_N = sp.eye(N, format="csc")
        if self.discretization == "implicit_euler":
            Ac_sp, Bc_sp, bc = self.system.linearize_continuous(x_now, u_now, w_now)
            lhs_next = sp.eye(nx, format="csc") - self.dt_pred * Ac_sp
            dyn_x = sp.hstack(
                [sp.csc_matrix((N * nx, nx)), sp.kron(I_N, lhs_next, format="csc")], format="csc"
            ) - sp.hstack([sp.eye(N * nx, format="csc"), self._dyn_pad_k], format="csc")
            dyn_u = -sp.kron(I_N, self.dt_pred * Bc_sp, format="csc")
            bb_rep = np.tile(self.dt_pred * bc, N)
        else:
            Ad, Bd, bb = self.system.linearize_discretize(self.dt_pred, x_now, u_now, w_now)
            dyn_x = self._dyn_eye_next - sp.hstack(
                [sp.kron(I_N, sp.csc_matrix(Ad), format="csc"), self._dyn_pad_k], format="csc"
            )
            dyn_u = -sp.kron(I_N, sp.csc_matrix(Bd), format="csc")
            bb_rep = np.tile(bb, N)
        dyn_block = sp.hstack([dyn_x, dyn_u, self._zero_s], format="csc")

        # Soft state lower bound for k=1..N: dlogx_k + s_k >= log(x_min) - logx_init
        l_slack_step = np.where(self._has_x_min, self._log_x_min - logx_init, -np.inf)
        l_slack = np.tile(l_slack_step, N)
        u_slack = np.full(N * nx, np.inf, dtype=float)

        # Box bounds on z; hard x_max applies to predicted states k=1..N (not k=0).
        lb = np.full(self.nz, -np.inf, dtype=float)
        ub = np.full(self.nz, np.inf, dtype=float)
        ub_x_step = np.where(self._has_x_max, self._log_x_max - logx_init, np.inf)
        ub[nx : (N + 1) * nx] = np.tile(ub_x_step, N)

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
        solver.setup(P=self.P, q=q, A=A, l=l, u=u, **self.osqp_settings)
        try:
            res = solver.solve(raise_error=False)
        except TypeError:
            res = solver.solve()
        if res.info.status_val not in (1, 2) or res.x is None:
            return np.zeros_like(u_now), True, float("nan")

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


_LOG_Z_MIN = -30.0
_LOG_Z_MAX = 14.0
_LOG_EXP_MAX = 50.0


def _log_rk4_step(
    system: FECSystem,
    t: float,
    z: np.ndarray,
    hb_lu: np.ndarray,
    dt: float,
) -> np.ndarray | None:
    """Two-substep RK4 in log-concentration coordinates z = log(x)."""
    h = 0.5 * dt
    cur = z
    tau = t

    def _f(tt: float, zz: np.ndarray) -> np.ndarray | None:
        if np.any(~np.isfinite(zz)) or np.any(zz < _LOG_Z_MIN) or np.any(zz > _LOG_Z_MAX):
            return None
        expo = system.HA @ zz + hb_lu
        if np.any(~np.isfinite(expo)) or np.any(expo > _LOG_EXP_MAX):
            return None
        v = system.v_std * np.exp(expo)
        return np.exp(-zz) * (system.S @ v + system.Sw @ system.eval_w(tt))

    for _ in range(2):
        k1 = _f(tau, cur)
        if k1 is None:
            return None
        k2 = _f(tau + 0.5 * h, cur + 0.5 * h * k1)
        if k2 is None:
            return None
        k3 = _f(tau + 0.5 * h, cur + 0.5 * h * k2)
        if k3 is None:
            return None
        k4 = _f(tau + h, cur + h * k3)
        if k4 is None:
            return None
        cur = cur + (h / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4)
        tau += h
    return cur


def _integrate_step_log(
    system: FECSystem,
    t: float,
    t_next: float,
    x_now: np.ndarray,
    u_now: np.ndarray,
    S_sp: sp.csc_matrix,
    HA_sp: sp.csc_matrix,
) -> np.ndarray | None:
    """Integrate [t, t_next] in log-space (RK4 fast path + exact sparse-Jacobian Radau fallback)."""
    z0 = np.log(np.maximum(x_now, 1e-12))
    hb_lu = system.HB @ np.log(np.maximum(u_now, 1e-12))
    z_cand = _log_rk4_step(system, t, z0, hb_lu, t_next - t)
    if (
        z_cand is not None
        and np.all(np.isfinite(z_cand))
        and np.all((z_cand >= _LOG_Z_MIN) & (z_cand <= _LOG_Z_MAX))
        and float(np.max(np.abs(z_cand - z0))) <= 1.5
    ):
        return np.exp(z_cand)

    n_evals = 0
    max_evals = max(4000, 20 * system.nx)

    def _guarded_log_rhs(tau: float, z: np.ndarray) -> np.ndarray:
        nonlocal n_evals
        n_evals += 1
        if (
            n_evals > max_evals
            or np.any(~np.isfinite(z))
            or np.any(z < _LOG_Z_MIN)
            or np.any(z > _LOG_Z_MAX)
        ):
            raise _IntegrationAbort()
        expo = system.HA @ z + hb_lu
        if np.any(~np.isfinite(expo)) or np.any(expo > _LOG_EXP_MAX):
            raise _IntegrationAbort()
        v = system.v_std * np.exp(expo)
        return np.exp(-z) * (system.S @ v + system.Sw @ system.eval_w(tau))

    def _guarded_log_jac(tau: float, z: np.ndarray) -> sp.csc_matrix:
        if np.any(~np.isfinite(z)) or np.any(z < _LOG_Z_MIN) or np.any(z > _LOG_Z_MAX):
            raise _IntegrationAbort()
        expo = system.HA @ z + hb_lu
        if np.any(~np.isfinite(expo)) or np.any(expo > _LOG_EXP_MAX):
            raise _IntegrationAbort()
        inv_x = np.exp(-z)
        v = system.v_std * np.exp(expo)
        bc = inv_x * (system.S @ v + system.Sw @ system.eval_w(tau))
        return (sp.diags(inv_x, format="csc") @ S_sp) @ (sp.diags(v, format="csc") @ HA_sp) - sp.diags(bc, format="csc")

    try:
        sol = solve_ivp(
            _guarded_log_rhs,
            (t, t_next),
            z0,
            method="Radau",
            jac=_guarded_log_jac,
            rtol=1e-6,
            atol=1e-8,
        )
    except _IntegrationAbort:
        return None
    if (
        not sol.success
        or np.any(~np.isfinite(sol.y[:, -1]))
        or np.any(sol.y[:, -1] < _LOG_Z_MIN)
        or np.any(sol.y[:, -1] > _LOG_Z_MAX)
    ):
        return None
    return np.exp(sol.y[:, -1])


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
    osqp_settings: Mapping[str, Any] | None = None,
    ode_space: str = "linear",
) -> dict[str, Any]:
    """Run closed-loop FEC-MPC simulation and compute dynamic metrics.

    Parameters
    ----------
    system:
        :class:`FECSystem` defining stoichiometry, kinetics, bounds, and disturbance ``w(t)``.
    Q, R:
        State-tracking and control-rate weights (1D diagonal vectors or 2D PSD/PD matrices)
        of sizes ``system.nx`` and ``system.nu``.
    t_init, t_end:
        Simulation start and end times (must satisfy ``t_end > t_init``).
    dt:
        Control and integration step size (must satisfy ``dt > 0``).
    T_horizon:
        Receding MPC prediction horizon (must satisfy ``T_horizon > 0``).
    t_disturb:
        Disturbance onset time used to slice the post-disturbance metrics window
        (``t >= t_disturb``).
    key_state_idx:
        Index into ``system.state_names`` (``0 <= key_state_idx < system.nx``) tracked for
        ``key_state_min_post``, ``key_state_p2p_post``, and ``settling_time_2pct``.
    max_step_dlogu:
        Optional per-step trust-region bound on ``|Delta log u|``.
    dt_pred:
        Optional MPC internal prediction step size; defaults to ``dt``.
    discretization:
        MPC prediction discretization: ``"van_loan"`` (default, exact dense matrix exponential)
        or ``"implicit_euler"`` (sparse, recommended for genome-scale models / GEMs with
        ``nx, nv >= 50``).
    osqp_settings:
        Optional overrides merged into :data:`DEFAULT_OSQP_SETTINGS`.
    ode_space:
        ``"linear"`` (default) integrates ``dx/dt = S v(x, u) + Sw w`` with RK4 + Radau fallback.
        ``"log"`` integrates ``dz/dt = exp(-z) * (S v(exp(z), u) + Sw w)`` in log-concentration
        coordinates using log-RK4 + exact sparse-Jacobian Radau fallback, removing fractional-HA
        derivative singularities as ``x -> 0+`` and preserving strict positivity.
        For stiff GEMs with sub-unity Michaelis-Menten elasticities, prefer
        ``discretization="implicit_euler"`` together with ``ode_space="log"``.

    Returns
    -------
    dict[str, Any]
        Dictionary with top-level keys:
        ``"t"`` (time grid), ``"x"`` (state trajectories, ``nx x (nsim+1)``),
        ``"u"`` (control trajectories, ``nu x (nsim+1)``), ``"v"`` (flux trajectories),
        ``"w"`` (disturbance trajectories), ``"converged"`` (bool), and ``"metrics"``.

        ``res["metrics"]`` contains exact keys:
        - ``"converged"``: bool, whether all MPC and ODE steps succeeded.
        - ``"max_slack"``: float, peak soft state-constraint slack over the rollout.
        - ``"max_x_min_violation"``: float, max ``max(0, x_min - x)`` across valid steps.
        - ``"key_state_min_post"``: float, minimum of ``x[key_state_idx]`` for ``t >= t_disturb``.
        - ``"key_state_p2p_post"``: float, peak-to-peak excursion of ``x[key_state_idx]`` post-disturbance.
        - ``"settling_time_2pct"``: float, time after ``t_disturb`` to remain within 2% of ``xr(t_end)``.
        - ``"control_effort"``: float, unweighted ``sum((Delta log u / dt)^2) * dt`` over valid steps.
    """
    if ode_space not in ("linear", "log"):
        raise ValueError(f"Unknown ode_space '{ode_space}'; expected 'linear' or 'log'.")
    if not np.isfinite(dt) or float(dt) <= 0.0:
        raise ValueError(f"dt must be finite and positive; got {dt!r}.")
    if not (np.isfinite(t_init) and np.isfinite(t_end)) or float(t_end) <= float(t_init):
        raise ValueError(f"Expected finite t_end > t_init; got t_init={t_init!r}, t_end={t_end!r}.")
    if not np.isfinite(T_horizon) or float(T_horizon) <= 0.0:
        raise ValueError(f"T_horizon must be finite and positive; got {T_horizon!r}.")
    if dt_pred is not None and (not np.isfinite(dt_pred) or float(dt_pred) <= 0.0):
        raise ValueError(f"dt_pred must be finite and positive when provided; got {dt_pred!r}.")
    if isinstance(key_state_idx, bool) or not isinstance(key_state_idx, (int, np.integer)):
        raise ValueError(
            f"key_state_idx must be an integer in [0, {system.nx}); got {key_state_idx!r}."
        )
    key_state_idx = int(key_state_idx)
    if not (0 <= key_state_idx < system.nx):
        raise ValueError(
            f"key_state_idx={key_state_idx} is out of range for system '{system.name}' (nx={system.nx})."
        )
    ctrl = FECMPCController(
        system, Q, R,
        dt_pred=dt if dt_pred is None else dt_pred,
        T_horizon=T_horizon,
        max_step_dlogu=max_step_dlogu,
        discretization=discretization,
        osqp_settings=osqp_settings,
    )
    nsim = int(round((t_end - t_init) / dt))
    t_arr = t_init + dt * np.arange(nsim + 1)
    S_sp = sp.csc_matrix(system.S) if ode_space == "log" else None
    HA_sp = sp.csc_matrix(system.HA) if ode_space == "log" else None

    x_traj = np.full((system.nx, nsim + 1), np.nan, dtype=float)
    u_traj = np.full((system.nu, nsim + 1), np.nan, dtype=float)
    v_traj = np.full((system.nv, nsim + 1), np.nan, dtype=float)
    nw = system.Sw.shape[1]
    w_traj = np.full((nw, nsim + 1), np.nan, dtype=float)

    x_now = system.x0.copy()
    u_now = system.u0.copy()
    x_traj[:, 0] = x_now
    u_traj[:, 0] = u_now
    v_traj[:, 0] = system.flux(x_now, u_now)
    w_traj[:, 0] = system.eval_w(t_arr[0])

    converged = True
    max_slack = 0.0
    last_idx = 0
    for i in range(nsim):
        t = float(t_arr[i])
        du, stop_flag, slack = ctrl.step(t, x_now, u_now)
        if stop_flag:
            converged = False
            if np.isnan(slack):
                max_slack = float("nan")
            else:
                max_slack = max(max_slack, slack)
            break
        max_slack = max(max_slack, slack)
        u_next = np.maximum(u_now + du, 1e-12)
        if system.u_min is not None:
            u_next = np.maximum(u_next, system.u_min)
        if system.u_max is not None:
            u_next = np.minimum(u_next, system.u_max)
        u_now = u_next

        if ode_space == "log":
            assert S_sp is not None and HA_sp is not None
            x_cand = _integrate_step_log(system, t, float(t_arr[i + 1]), x_now, u_now, S_sp, HA_sp)
            if x_cand is None or np.any(~np.isfinite(x_cand)) or np.any(x_cand <= 0):
                converged = False
                break
        else:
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
        last_idx = i + 1
        x_traj[:, last_idx] = x_now
        u_traj[:, last_idx] = u_now
        v_traj[:, last_idx] = system.flux(x_now, u_now)
        w_traj[:, last_idx] = system.eval_w(float(t_arr[last_idx]))

    x_valid = x_traj[:, : last_idx + 1]
    u_valid = u_traj[:, : last_idx + 1]
    t_valid = t_arr[: last_idx + 1]

    post = t_valid >= t_disturb
    xr_end = float(np.asarray(system.xr_func(t_end), dtype=float)[key_state_idx])
    if u_valid.shape[1] >= 2:
        dlogu_diff = np.diff(np.log(np.maximum(u_valid, 1e-12)), axis=1) / dt
        effort = float(np.sum(dlogu_diff**2) * dt)
    else:
        effort = 0.0 if converged else float("nan")

    if np.any(post):
        key_post = x_valid[key_state_idx, post]
        t_post = t_valid[post]
        key_state_min_post = float(np.min(key_post))
        key_state_p2p_post = float(np.max(key_post) - np.min(key_post))
        outside = np.where(np.abs(key_post - xr_end) > 0.02 * max(abs(xr_end), 1e-6))[0]
        if not converged:
            settling_time = float("nan")
        elif outside.size == 0:
            settling_time = 0.0
        elif outside[-1] == len(t_post) - 1:
            settling_time = float("nan")
        else:
            settling_time = float(t_post[outside[-1]] - t_disturb)
    else:
        key_state_min_post = float("nan")
        key_state_p2p_post = float("nan")
        settling_time = float("nan")

    max_bound_viol = float(
        np.max(
            np.maximum(
                0.0,
                np.where(np.isfinite(system.x_min)[:, None], system.x_min[:, None] - x_valid, 0.0),
            )
        )
    )

    metrics = {
        "converged": converged,
        "max_slack": max_slack,
        "max_x_min_violation": max_bound_viol,
        "key_state_min_post": key_state_min_post,
        "key_state_p2p_post": key_state_p2p_post,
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
