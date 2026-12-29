# OpenFEC-Bench

Status: `v0.1.0-alpha`, under active development and validation. Interfaces, data schemas and results may change. Provisional license: All Rights Reserved (see [LICENSE](LICENSE)).

OpenFEC-Bench extends Flux Exponent Control (FEC; Xiao, Li & Doyle, ACC 2023) from small hand-built networks to COBRApy / BiGG genome-scale metabolic models. It provides:

- a compiler from a COBRApy model to a FEC system centered on a pFBA reference state;
- a sparse implicit-Euler OSQP model predictive controller (`openfec/core.py`) as an alternative to dense Van Loan discretization;
- a comparison of steady-state solvers (pFBA, COBRA-k LP/NLP) against closed-loop FEC-MPC dynamics;
- closed-loop sweeps over kinetic parameter sources, 14 BiGG species and ATP-demand shocks, with the resulting tables.

## Formulation

Metabolite states `x` and enzyme control inputs `u` evolve as `dx/dt = S v(x, u) + S_w w(t)`, with fluxes `v = v_std * exp(H_A log x + H_B log u)`. `H_A` holds the flux exponents with respect to metabolites (`H_A = 1` for the topology-only baseline) and `H_B` those with respect to the controls. With Michaelis-Menten kinetics, the exponent for a substrate at concentration `x` is the elasticity `eps = 1 / (1 + x / K_m)`, so `H_A < 1` for partially saturated enzymes.

The controller minimizes a quadratic tracking cost `Q` on `log x` plus `R * ||du||^2` over a finite horizon, subject to bounds `u_min <= u <= u_max` and `x >= x_min`. Reported metrics:

| Metric | Definition |
|---|---|
| `control_effort` | Accumulated weighted control cost over the post-disturbance window |
| `atp_undershoot` | `1 - min(x_ATP / x_ATP,ref)` after the disturbance |
| `settling_time_2pct` | Time after the disturbance until the key state stays within 2% of its reference |
| `converged` | QP feasible at every step and no integration abort |
| `max_slack` | Largest constraint slack used by the QP |

`R_scale` scales the control-cost weight `R`; `shock_frac` is the fractional step in the disturbance (ATP maintenance or similar).

## Installation

```bash
pip install -e .                    # core: numpy, scipy, cobra, osqp
pip install -e ".[plot,data,cobrak,dev]"   # optional extras
```

Extras: `plot` (matplotlib), `data` (pandas and fetch helpers), `cobrak` (COBRA-k and IPOPT for the nonlinear thermodynamic runs), `dev` (test tools). COBRA-k runs reported below used IPOPT 3.14.20 with MUMPS.

## Quickstart

```python
import cobra, numpy as np
from openfec import from_cobra, simulate_fec

model = cobra.io.load_model("e_coli_core")
sys_ = from_cobra(model, name="e_coli_core", disturbance_reactions=("ATPM",), disturbance_step=0.5)
i_atp = sys_.metadata["state_index"]["atp_c"]
res = simulate_fec(sys_, Q=np.full(sys_.nx, 0.05), R=np.full(sys_.nu, 1.0), t_init=-0.2, t_end=1.3,
                   dt=0.05, T_horizon=0.3, key_state_idx=i_atp, discretization="implicit_euler")
print(res["metrics"]["converged"], res["metrics"]["control_effort"], res["metrics"]["settling_time_2pct"])
```

A runnable version is in `examples/quickstart_custom_gem.py`. `simulate_fec` returns trajectories (`t`, `x`, `u`, `v`, `w`) and a `metrics` dict with the columns defined above.

Output columns of the benchmark CSVs (`results/phase3/`): model or species id, kinetics mode or source, sweep parameters (`o2_cap`, `shock_frac`, `R_scale`, ...), `converged`, `control_effort`, `atp_undershoot`, `settling_time_2pct`, `max_slack`, `elapsed_sec`. Per-file schemas are listed in the [dataset card](results/phase3/dataset_card_OpenFEC_Bench.md).

## Summary results

All numbers come from the archived `v0.1.0-alpha` snapshot (see Errata below). Detailed tables, figures and caveats are in [docs/RESULTS.md](docs/RESULTS.md).

| Experiment | Result |
|---|---|
| Scalability (`phase3_scalability`) | `iIT341`: 1,518 ms to 70.3 ms per step (21.6x), peak RAM 119.5 MB to 11.0 MB (10.9x). `iJN1463_rich` (`n_v` = 1,026): 116.3 ms/step, 38.2 MB. Fitted exponents 2.52 (Van Loan, 4 points) and 0.77 (implicit Euler, all rows) |
| COBRA-k on `iCH360` (126 points) | Mean/max biomass: pFBA 0.5745/0.8380, LP 0.5725/0.8351, NLP 0.3378/0.6848 (-41.0% mean vs LP). 126/126 `optimal_kappa_gamma`. FEC-MPC converged on 92.86% |
| COBRA-k on `e_coli_core` (486 points) | NLP status `failed` in 486/486 rows; results fall back to the native LP, so this is effectively a pFBA/LP vs FEC-MPC comparison (biomass 0.5657/0.8614, FEC converged 95.68%) |
| Five-way kinetics, `e_coli_core` with `iCH360` K_m | All-row median effort: `ich360_exp_ref` 0.3245, `catpred_mean` 0.3203 (-1.3%), `gotenzymes2` 0.1481 (-54.4%), `ideal_ha1` 0.1889 (converged-only: 0.2730, 0.2701 [-1.1%], 0.1481 [-45.8%], 0.1889). n = 25 per deterministic source, 1,050 for `catpred_uq`; descriptive medians only |
| 14-species dual track (2,240 jobs) | 83.13% converged overall; per-model rates range from 0.006 to 1.000 |
| *E. coli* anchoring | Ishii 2007 (n = 33 fluxes): `iCH360` r = 0.990, MAE 6.43%. Yao 2011 chemostat: pFBA growth vs D r = 0.999 |

Run counts: the archived tables contain 55,883 unique Phase 3 rows plus 350 Track 2 Pareto rows, i.e. 56,233 unique runs, plus 42 stored SciML trajectories. The 486 `phase3_cobrak_threeway` rows appear in both `phase3_summary.json` and `phase3_stage2_summary.json`; summing the two files double counts them.

## Scope, limitations and snapshot errata

- Dual-track convergence is uneven: `iSB619` 0.006, `iIT341` 0.538, `iYO844` 0.619, `iNF517` 0.819, `e_coli_core` 0.812; other models reach 0.90 to 1.000. The overall 83.13% is an average across these. Low convergence on `iSB619` comes from stiff dynamics when `H_A < 1` and metabolites approach zero; the integration guard aborts those runs rather than reporting them.
- Wet-lab anchoring (Ishii, Yao, Millard) covers *E. coli* only. No experimental validation exists for the other 13 species.
- `e_coli_core` has no precomputed COBRA-k variability bounds or standard Gibbs energies here, so only the LP fallback is reported for it.
- Five-way comparisons vary K_m elasticity with `u_max` fixed. Kinetic sources are compared by descriptive medians without confidence intervals or tests; the n = 25 groups are small.
- Cross-species effort ratios (`GotEnzymes2 / topology` median effort over converged runs) are 0.47 for `iMM904` (0.0047 vs 0.0100; topology is 2.11x higher) and 0.68 for `iAB_RBC_283` (1.784 vs 2.629; topology is 1.47x higher). Median absolute effort across models spans roughly 0.002 to 12, while bacterial models vary in both directions (e.g., `iIT341` 1.15, `iAF692` 1.20), so the data do not support a clean bacterial/eukaryotic split.
- The implicit-Euler exponent is fitted on all rows of `phase3_scalability.csv`, including the non-converged `iSB619` and the rich models; the Van Loan exponent rests on 4 points (`n_v` 40 to 289). Treat both as rough.
- This is not an enzyme-parameter leaderboard; CatPred, GotEnzymes2 and iCH360 are used as inputs only.

**v0.1.0-alpha snapshot errata.** The archived `results/phase3/*.csv` tables were generated before the fixes to the core Jacobian (`-diag(bc)`) and the MPC horizon indexing that are now merged in `openfec/core.py`. Dynamic metrics (control effort, undershoot, settling time, convergence) in the archived tables may therefore differ from what current code produces. The tables will be regenerated for v0.2; steady-state results (pFBA, COBRA-k) are unaffected.

## Reproducibility

| Task | Command |
|---|---|
| Unit tests | `python -m unittest discover -s tests -v` |
| Toy prototype check | `python run_phase0_demo.py` |
| Fetch / build external tables | `python scripts/fetch_external_benchmarks.py`, `python scripts/build_external_tables.py` |
| Experimental validation (Ishii, Yao, Millard) | `python scripts/validate_exp_ecoli.py` |
| Stage dataset package | `python scripts/pack_hf_release.py [--out-dir hf_release/OpenFEC-Bench]` |

Sweep drivers are in `openfec/phase3_extra.py` and `openfec/multispecies.py`; the full sweeps were run on multiple local workers.

## Repository layout

```text
openfec/    FEC-MPC engine, COBRApy adapter, COBRA-k bridge, data loaders, plotting
scripts/    external data fetch/build, experimental validation, release packer
track2/     GPR/UniProt/PubChem mapping helpers
data/       external curated tables (see data/README.md)
results/    CSV/JSON/NPZ/PNG outputs and dataset card
docs/       detailed results, draft community posts
tests/      unit tests
```

## Third-party data

Curated tables in `data/external/` derive from published datasets (Park 2016, Bennett 2009, iCH360, GotEnzymes2, Ishii 2007, Yao 2011, Millard 2021). Sources and licensing are listed in [data/README.md](data/README.md).

## Citation and license

```bibtex
@misc{openfecbench2026,
  title = {OpenFEC-Bench: Flux Exponent Control Benchmark for Genome-Scale Metabolic Models},
  year  = {2026},
  note  = {Version 0.1.0-alpha}
}
```

Primary references: Xiao, Li & Doyle (2023), *Flux exponent control predicts metabolic dynamics from network structure*, ACC 2023 (`chemaoxfz/FEC-ACC-202303`); Ebrahim et al. (2013), COBRApy, BMC Systems Biology; Klamt lab, COBRA-k (`klamt-lab/COBRA-k`); Boorla & Maranas, CatPred (`maranasgroup/CatPred`). Remaining references are in [data/README.md](data/README.md) and [docs/RESULTS.md](docs/RESULTS.md).

License: All Rights Reserved, non-commercial academic evaluation only. Third-party datasets keep their original licenses.
