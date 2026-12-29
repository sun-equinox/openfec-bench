"""Four benchmark biological systems for OpenFEC-Bench Phase 0."""

from __future__ import annotations

import numpy as np

from .core import FECSystem


def verify_steady_state(system: FECSystem, t_before: float = -1.0, tol: float = 1e-10) -> float:
    """Verify dx/dt == 0 at (x0, u0, t_before) within tolerance, raising ValueError on failure."""
    res = float(np.linalg.norm(system.rhs(t_before, system.x0, system.u0)))
    if res >= tol:
        raise ValueError(
            f"Steady-state check failed for {system.name}: ||dx/dt|| = {res:.3e} >= {tol:.1e}"
        )
    return res


def build_glycolysis_paper(t_disturb: float = 0.0) -> FECSystem:
    """Exact 2-state glycolysis model from Xiao et al. (ACC 2023), Fig. 5."""
    k_param = 1.1
    q = 1.0
    S = np.array([[1.0, -1.0], [-q, 1.0 + q]])
    Sw = np.array([[0.0], [-1.0]])
    HA = np.array([[0.0, 1.0], [1.0, 0.0]])
    HB = np.eye(2)
    v_std = np.array([2.0, 2.0 * k_param])
    x0 = np.array([1.0 / k_param, 1.0])
    u0 = np.array([0.5, 0.5])

    return FECSystem(
        name="Glycolysis (Xiao 2023 Fig. 5)",
        S=S,
        Sw=Sw,
        HA=HA,
        HB=HB,
        v_std=v_std,
        w_func=lambda t: np.array([1.0 + (0.1 if t > t_disturb else 0.0)]),
        state_names=["FBP (x1)", "ATP (x2)"],
        flux_names=["PFK (v1)", "PK (v2)"],
        x0=x0,
        u0=u0,
        xr_func=lambda t: np.array([0.93, 0.98]) if t > t_disturb else x0.copy(),
        x_min=np.array([1e-3, 0.6]),
        x_max=np.array([np.inf, np.inf]),
    )


def build_overflow_metabolism(t_disturb: float = 0.0) -> FECSystem:
    """System 1: Core carbon metabolism & Crabtree/Warburg overflow.

    States: [FBP, Pyr, ATP, NADH]
    Reactions:
      v1 (PFK):      ATP -> FBP
      v2 (PK):       FBP -> Pyr + 2 ATP + NADH
      v3 (TCA):      Pyr -> ATP + 2 NADH
      v4 (Overflow): Pyr + NADH -> (lactate/ethanol, regenerates NAD+)
      v5 (OxPhos):   NADH -> ATP  (capped via u5 <= 0.55 => v5 <= 3.3)
    Steady state at t < 0: v = [1.4, 1.4, 1.0, 0.4, 3.0], w_ATP = 5.4
    Disturbance at t > 0: w_ATP jumps 5.4 -> 6.2 (+14.8%); static FBA must raise v4 to 0.7.
    """
    S = np.array(
        [
            [1.0, -1.0, 0.0, 0.0, 0.0],   # FBP
            [0.0, 1.0, -1.0, -1.0, 0.0],  # Pyr
            [-1.0, 2.0, 1.0, 0.0, 1.0],   # ATP
            [0.0, 1.0, 2.0, -1.0, -1.0],  # NADH
        ]
    )
    Sw = np.array([[0.0], [0.0], [-1.0], [0.0]])
    HA = np.array(
        [
            [0.0, 0.0, 1.0, 0.0],  # v1 depends on ATP
            [1.0, 0.0, 0.0, 0.0],  # v2 depends on FBP
            [0.0, 1.0, 0.0, 0.0],  # v3 depends on Pyr
            [0.0, 1.0, 0.0, 1.0],  # v4 depends on Pyr & NADH
            [0.0, 0.0, 0.0, 1.0],  # v5 depends on NADH
        ]
    )
    HB = np.eye(5)
    v_std = np.array([2.8, 2.8, 2.0, 0.8, 6.0])
    x0 = np.ones(4)
    u0 = np.full(5, 0.5)

    return FECSystem(
        name="Overflow Metabolism (Crabtree/Warburg)",
        S=S,
        Sw=Sw,
        HA=HA,
        HB=HB,
        v_std=v_std,
        w_func=lambda t: np.array([5.4 + (0.8 if t > t_disturb else 0.0)]),
        state_names=["FBP", "Pyr", "ATP", "NADH"],
        flux_names=["PFK (v1)", "PK (v2)", "TCA (v3)", "Overflow (v4)", "OxPhos (v5)"],
        x0=x0,
        u0=u0,
        xr_func=lambda t: np.array([1.0, 1.0, 0.98, 1.02]) if t > t_disturb else x0.copy(),
        x_min=np.array([0.1, 0.1, 0.6, 0.2]),
        x_max=np.array([np.inf, np.inf, np.inf, np.inf]),
        u_min=np.full(5, 0.05),
        u_max=np.array([2.5, 2.5, 2.5, 2.5, 0.55]),
    )


def build_microbial_crossfeeding(
    t_disturb: float = 0.0, shock_sp1: float = 0.25, shock_sp2: float = 0.0
) -> FECSystem:
    """System 2: Two-species microbial cross-feeding community.

    States: [Met_A, Met_B, Energy_Sp1, Energy_Sp2]
    Reactions:
      v1 (Sp1 export A):     E1 -> A
      v2 (Sp1 harvest B):    B  -> 2 E1
      v3 (Sp2 export B):     E2 -> B
      v4 (Sp2 harvest A):    A  -> 2 E2
    Steady state at t < 0: v = [1, 1, 1, 1], w = [1.0, 1.0]
    Asymmetric shock at t > 0: w = [1.25, 1.0] (only Sp1 maintenance increases).
    Static community FBA solution: v1 = v4 = 13/12, v2 = v3 = 14/12.
    """
    S = np.array(
        [
            [1.0, 0.0, 0.0, -1.0],   # Met_A
            [0.0, -1.0, 1.0, 0.0],   # Met_B
            [-1.0, 2.0, 0.0, 0.0],   # Energy_Sp1
            [0.0, 0.0, -1.0, 2.0],   # Energy_Sp2
        ]
    )
    Sw = np.array(
        [
            [0.0, 0.0],
            [0.0, 0.0],
            [-1.0, 0.0],
            [0.0, -1.0],
        ]
    )
    HA = np.array(
        [
            [0.0, 0.0, 1.0, 0.0],  # v1 depends on E1
            [0.0, 1.0, 0.0, 0.0],  # v2 depends on B
            [0.0, 0.0, 0.0, 1.0],  # v3 depends on E2
            [1.0, 0.0, 0.0, 0.0],  # v4 depends on A
        ]
    )
    HB = np.eye(4)
    v_std = np.array([2.0, 2.0, 2.0, 2.0])
    x0 = np.ones(4)
    u0 = np.full(4, 0.5)

    return FECSystem(
        name="Microbial Cross-Feeding Community",
        S=S,
        Sw=Sw,
        HA=HA,
        HB=HB,
        v_std=v_std,
        w_func=lambda t, s1=float(shock_sp1), s2=float(shock_sp2), td=float(t_disturb): np.array(
            [1.0 + (s1 if t > td else 0.0), 1.0 + (s2 if t > td else 0.0)]
        ),
        state_names=["Met_A", "Met_B", "Energy_Sp1", "Energy_Sp2"],
        flux_names=["Sp1_expA (v1)", "Sp1_harvB (v2)", "Sp2_expB (v3)", "Sp2_harvA (v4)"],
        x0=x0,
        u0=u0,
        xr_func=lambda t: np.array([1.0, 1.0, 0.96, 1.0]) if t > t_disturb else x0.copy(),
        x_min=np.array([0.2, 0.2, 0.6, 0.6]),
        x_max=np.array([np.inf, np.inf, np.inf, np.inf]),
    )


def build_mito_energy_coupling(
    t_disturb: float = 0.0, shock_frac: float = 0.20, oxphos_u_max: float | None = None
) -> FECSystem:
    """System 3: Physiological glycolysis-mitochondria energy cascade.

    States: [FBP, Pyr, Mito_NADH, Cyt_ATP]
    Reactions:
      v1 (PFK):    ATP  -> FBP
      v2 (PK):     FBP  -> Pyr + 2 ATP
      v3 (TCA):    Pyr  -> Mito_NADH
      v4 (OxPhos): Mito_NADH -> 3 ATP
    Steady state at t < 0: v = [1, 1, 1, 1], w_ATP = 4.0
    Shock at t > 0: w_ATP jumps 4.0 -> 4.8 (+20%); static FBA jumps v = [1.2]*4.
    """
    S = np.array(
        [
            [1.0, -1.0, 0.0, 0.0],   # FBP
            [0.0, 1.0, -1.0, 0.0],   # Pyr
            [0.0, 0.0, 1.0, -1.0],   # Mito_NADH
            [-1.0, 2.0, 0.0, 3.0],   # Cyt_ATP
        ]
    )
    Sw = np.array([[0.0], [0.0], [0.0], [-1.0]])
    HA = np.array(
        [
            [0.0, 0.0, 0.0, 1.0],  # v1 depends on ATP
            [1.0, 0.0, 0.0, 0.0],  # v2 depends on FBP
            [0.0, 1.0, 0.0, 0.0],  # v3 depends on Pyr
            [0.0, 0.0, 1.0, 0.0],  # v4 depends on Mito_NADH
        ]
    )
    HB = np.eye(4)
    v_std = np.array([2.0, 2.0, 2.0, 2.0])
    x0 = np.ones(4)
    u0 = np.full(4, 0.5)

    u_min = np.full(4, 0.05) if oxphos_u_max is not None else None
    u_max = (
        np.array([2.5, 2.5, 2.5, float(oxphos_u_max)], dtype=float)
        if oxphos_u_max is not None
        else None
    )

    return FECSystem(
        name="Glycolysis-Mitochondria Energy Coupling",
        S=S,
        Sw=Sw,
        HA=HA,
        HB=HB,
        v_std=v_std,
        w_func=lambda t, sf=float(shock_frac), td=float(t_disturb): np.array(
            [4.0 + (4.0 * sf if t > td else 0.0)]
        ),
        state_names=["FBP", "Pyr", "Mito_NADH", "Cyt_ATP"],
        flux_names=["PFK (v1)", "PK (v2)", "TCA (v3)", "OxPhos (v4)"],
        x0=x0,
        u0=u0,
        xr_func=lambda t: np.array([1.0, 1.0, 1.0, 0.97]) if t > t_disturb else x0.copy(),
        x_min=np.array([0.1, 0.1, 0.2, 0.6]),
        x_max=np.array([np.inf, np.inf, np.inf, np.inf]),
        u_min=u_min,
        u_max=u_max,
    )
