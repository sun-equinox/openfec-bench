"""Minimal quickstart: compile a custom COBRApy model (or SBML/JSON file) into FEC-MPC."""

from __future__ import annotations

import argparse
from pathlib import Path
import sys

import cobra
import numpy as np

try:
    from openfec.cobra_adapter import from_cobra
    from openfec.core import simulate_fec
except ImportError:
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
    from openfec.cobra_adapter import from_cobra
    from openfec.core import simulate_fec


def build_synthetic_model() -> cobra.Model:
    """Build a self-contained 3-reaction toy pathway plus an ATP-like demand disturbance."""
    model = cobra.Model("toy_pathway")
    s_e = cobra.Metabolite("s_e", compartment="e")
    p_e = cobra.Metabolite("p_e", compartment="e")
    d_e = cobra.Metabolite("d_e", compartment="e")
    a_c = cobra.Metabolite("a_c", compartment="c")
    b_c = cobra.Metabolite("b_c", compartment="c")

    for rid, met, lb, ub in [
        ("EX_s_e", s_e, -10.0, 0.0),
        ("EX_p_e", p_e, 0.0, 100.0),
        ("EX_d_e", d_e, 0.0, 100.0),
    ]:
        rxn = cobra.Reaction(rid, lower_bound=lb, upper_bound=ub)
        rxn.add_metabolites({met: -1.0})
        model.add_reactions([rxn])

    for rid, stoich, lb, ub in [
        ("R_uptake", {s_e: -1.0, a_c: 1.0}, 0.0, 100.0),
        ("R_convert", {a_c: -1.0, b_c: 1.0}, 0.0, 100.0),
        ("R_product", {b_c: -1.0, p_e: 1.0}, 0.0, 100.0),
        ("R_demand", {b_c: -1.0, d_e: 1.0}, 2.0, 2.0),
    ]:
        rxn = cobra.Reaction(rid, lower_bound=lb, upper_bound=ub)
        rxn.add_metabolites(stoich)
        model.add_reactions([rxn])

    model.objective = "R_product"
    return model


def main() -> None:
    parser = argparse.ArgumentParser(description="Run OpenFEC-Bench FEC-MPC on a synthetic or custom GEM.")
    parser.add_argument("--model", type=Path, default=None, help="Optional SBML (.xml) or JSON COBRA model path.")
    parser.add_argument("--disturbance", default="R_demand", help="Active reaction ID to perturb (e.g. ATPM).")
    parser.add_argument("--key-state", default="b_c", help="Cytosolic metabolite ID tracked for settling metrics.")
    parser.add_argument("--shock", type=float, default=0.5, help="Fractional disturbance step (default: 0.5).")
    args = parser.parse_args()

    model = build_synthetic_model() if args.model is None else args.model
    sys_obj = from_cobra(
        model,
        name=args.model.stem if args.model else "toy_pathway",
        disturbance_reactions=(args.disturbance,),
        disturbance_step=args.shock,
    )
    key_idx = sys_obj.metadata["state_index"].get(args.key_state, 0)
    res = simulate_fec(
        sys_obj,
        Q=np.full(sys_obj.nx, 0.1),
        R=np.full(sys_obj.nu, 1.0),
        t_init=-0.2,
        t_end=1.3,
        dt=0.05,
        T_horizon=0.3,
        key_state_idx=key_idx,
        discretization="implicit_euler",
    )
    m = res["metrics"]
    print(f"Model: {sys_obj.name} (nx={sys_obj.nx}, nv={sys_obj.nv}, nu={sys_obj.nu})")
    print(
        f"converged={m['converged']}  control_effort={m['control_effort']:.4f}  "
        f"settling_time_2pct={m['settling_time_2pct']}  max_slack={m['max_slack']:.2e}"
    )


if __name__ == "__main__":
    main()
