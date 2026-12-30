# OpenFEC-Bench

**Language / 语言**: **English** | [简体中文](README.zh-CN.md)

Status: `v0.2.0`, under active development and ongoing validation (regenerated full benchmark suite with fixed Jacobian/MPC, log-space ODE, genuine `e_coli_core` COBRA-k IPOPT NLP, and NADH-patched CatPred inputs). Interfaces, schemas, and results may continue to change. Provisional license: All Rights Reserved (see [LICENSE](LICENSE)); a more permissive open-source license is planned once the project matures.

OpenFEC-Bench extends Flux Exponent Control (FEC; Xiao, Li & Doyle, ACC 2023) from small hand-built networks to COBRApy / BiGG genome-scale metabolic models. It provides:

- a compiler from a COBRApy model to a FEC system centered on a pFBA reference state;
- a sparse implicit-Euler OSQP model predictive controller (`openfec/core.py`) as an alternative to dense Van Loan discretization, with an opt-in log-space ODE integrator (`ode_space="log"`) enforcing strict positivity `x = exp(z) > 0`;
- a comparison of steady-state solvers (pFBA, COBRA-k LP/NLP) against closed-loop FEC-MPC dynamics;
- closed-loop sweeps over kinetic parameter sources, 14 BiGG species and ATP-demand shocks, paired with bootstrap/FDR statistical analysis (`openfec/stats.py`) and biochemical data QA (`openfec/biochem_qa.py`).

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

All numbers come from the regenerated `v0.2.0` suite (`ode_space="log"`, fixed `-diag(bc)` Jacobian & MPC horizon indexing, NADH-patched CatPred predictions, and genuine `e_coli_core` IPOPT NLP). Detailed tables, figures, statistical CIs/tests, biochemical QA findings, and verified literature grounding are in [docs/RESULTS.md](docs/RESULTS.md), [docs/STATISTICAL_ANALYSIS.md](docs/STATISTICAL_ANALYSIS.md), [docs/BIOCHEM_QA_AUDIT.md](docs/BIOCHEM_QA_AUDIT.md), and [docs/LITERATURE_AND_BENCHMARK_GROUNDING.md](docs/LITERATURE_AND_BENCHMARK_GROUNDING.md).

| Experiment | Result |
|---|---|
| Scalability (`phase3_scalability`, 20 rows) | `iIT341`: 1,494.0 ms (Van Loan) to 93.7 ms (`linear`) / 93.3 ms (`log`) per step (16.0x), peak RAM 119.5 MB to 14.5 MB (8.3x). `iJN1463_rich` (`n_v` = 1,026, `nz_qp` = 8,188): 141.9 ms (`linear`) / 142.9 ms (`log`), 38.2 MB. Converged implicit Euler vs `nz_qp` (`n = 14`): near-linear `b = 1.034` (`[0.88, 1.19]`, `R^2 = 0.946`) |
| Log-space ODE (`ode_space="log"`) | Exact sparse analytical log-Jacobian preserves `x > 0`, recovers 3/3 stiff near-zero fractional-`H_A` pathways (0/3 linear), achieves 4.83x avg speedup on converged `iSB619` cases, and drives 14-species dual-track convergence from 83.12% to 91.96% |
| COBRA-k on `iCH360` (126 points) | Mean/max biomass: pFBA 0.5745/0.8380, LP 0.5725/0.8351, NLP 0.3378/0.6848 (NLP/LP ratio `0.5901 [0.5354, 0.6411]`, `-41.0%`, Wilcoxon `p = 5.90e-22`). 126/126 `optimal_kappa_gamma`. FEC-MPC converged on **100.0%** `[97.04%, 100.00%]` |
| COBRA-k on `e_coli_core` (486 points) | **486/486 `optimal_kappa_gamma`** (`cobrak_native_nlp`, using `ecoli_core_drg0.json` + `ecoli_core_variability_dict.json`): mean biomass pFBA 0.5657, LP 0.5644, NLP 0.5644. FEC-MPC converged on **100.0%** `[99.22%, 100.00%]` |
| Five-way kinetics, `e_coli_core` & `iML1515` (`iCH360` K_m) | **100.0% converged** across all 1,175 runs (`n = 25` per det, `1,050` `catpred_uq`). Pooled median effort: `ich360_exp_ref` 0.2711, `catpred_mean` 0.2669 (paired ratio `0.985 [0.981, 1.081]`, BH `q = 0.0046`; stratified `e_coli_core` `-1.6%` `q = 0.0001`, `iML1515` `+13.1%` `q = 0.0024`), `gotenzymes2` 0.1678 (paired ratio `0.619 [0.547, 0.923]`, `q = 1.49e-7`), `ideal_ha1` 0.2076 |
| 14-species dual track (2,240 jobs) | **91.96%** `[90.77%, 93.02%]` converged overall (2,060/2,240); 12/14 models at 98.1%–100.0% (`iIT341` 98.1%, `iYO844` 100.0%, `e_coli_core` 100.0%, `iNF517` 86.9%, `iSB619` 2.5%) |
| *E. coli* anchoring | Ishii 2007 (n = 33 fluxes): `iCH360` r = 0.990, MAE 6.43%. Yao 2011 chemostat: pFBA growth vs D r = 0.999 |

Run counts (`v0.2.0`): `53,627` unique Phase 3 structured sweep rows (`5,600` uniform cross-species + `2,240` dual-track + `18,000` 4D cube + `6,000` CatPred + `20,000` aux + `126` iCH360 + `486` e_coli_core COBRA-k + `1,175` five-way) plus `350` Track 2 Pareto rows = **`53,977` unique runs**, plus `20` scalability timing rows and `42` stored SciML trajectories.

## Scope and limitations

- Dual-track convergence reaches 98.1%–100.0% on 12/14 species (`iNF517` 86.9%, `iSB619` 2.5%). On `iSB619`, larger ATPM shocks (`shock_frac >= 0.08`) physically deplete `f6p_c` in finite time under constant-drain `Sw @ w` (`PFK` flux 846), so integration aborts reflect physical infeasibility rather than solver failure.
- Wet-lab anchoring (Ishii, Yao, Millard) covers *E. coli* only. No experimental validation exists for the other 13 species yet; a curated multi-species validation blueprint (*S. cerevisiae*, *B. subtilis*, *P. putida*, human RBC) is in [docs/LITERATURE_AND_BENCHMARK_GROUNDING.md](docs/LITERATURE_AND_BENCHMARK_GROUNDING.md).
- Five-way comparisons vary K_m elasticity with `u_max` fixed across small deterministic groups (`n = 25` pooled: 15 `e_coli_core`, 10 `iML1515`; 1,050 `catpred_uq`). Model-stratified 95% bootstrap CIs and BH-FDR tests are in [docs/STATISTICAL_ANALYSIS.md](docs/STATISTICAL_ANALYSIS.md).
- Cross-species effort ratios (`GotEnzymes2 / topology`, matched converged pairs) are `0.495 [0.372, 0.684]` for `iMM904` and `0.711 [0.580, 0.872]` for `iAB_RBC_283`, while bacterial models vary in both directions (`0.595`–`1.095`). A species-level Eukaryota vs Bacteria Mann-Whitney U test gives `p = 0.0606` (`n_Euk = 2`, underpowered), so domain-level separation is not established.
- Biochemical QA ([docs/BIOCHEM_QA_AUDIT.md](docs/BIOCHEM_QA_AUDIT.md)): the `v0.1.0-alpha` `nadh_c` redox bug and Yeast9 `substrate_bare="s"` collapse have been fixed in `track2/`, inputs regenerated, and CatPred predictions patched (`7+7` Track 2 + `156+146` OpenBiGG delta). One audited `GotEnzymes2` `kcat` outlier (`STM_v1_0` `TKT2` `104,000 s^-1`, unused in $K_m$-only sweeps) is guarded via opt-in `--max-kcat-s1`.
- This is not an enzyme-parameter leaderboard; CatPred, GotEnzymes2 and iCH360 are used as inputs only.

## Reproducibility

| Task | Command |
|---|---|
| Unit tests | `python -W default -m unittest discover -s tests -v` |
| Toy prototype check | `python run_phase0_demo.py` |
| Fetch / build external tables | `python scripts/fetch_external_benchmarks.py`, `python scripts/build_external_tables.py` |
| Experimental validation (Ishii, Yao, Millard) | `python scripts/validate_exp_ecoli.py` |
| Statistical rigor CIs & FDR report | `python scripts/compute_benchmark_stats.py` |
| Biochemical data QA audit (`--live` optional) | `python scripts/audit_biochem_data.py` |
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
  note  = {Version 0.2.0}
}
```

Primary references: Xiao, Li & Doyle (2023), *Flux exponent control predicts metabolic dynamics from network structure*, ACC 2023 (`10.23919/ACC55779.2023.10156281`); Ebrahim et al. (2013), COBRApy, *BMC Systems Biology* 7:74 (`10.1186/1752-0509-7-74`); Bekiaris & Klamt (2026), COBRA-k, *Science Advances* 12(4):eaeb3022 (`10.1126/sciadv.aeb3022`); Corrao et al. (2025), `iCH360`, *PLOS Computational Biology* 21(10):e1013564 (`10.1371/journal.pcbi.1013564`); Boorla & Maranas (2025), CatPred, *Nature Communications* 16:2072 (`10.1038/s41467-025-57215-9`); Lyu et al. (2026), GotEnzymes2, *Nucleic Acids Research* 54(D1):D583–D592 (`10.1093/nar/gkaf1053`). Complete verified DOIs/PMIDs are in [CITATION.cff](CITATION.cff), [data/README.md](data/README.md), and [docs/LITERATURE_AND_BENCHMARK_GROUNDING.md](docs/LITERATURE_AND_BENCHMARK_GROUNDING.md).

License: All Rights Reserved, non-commercial academic evaluation only (provisional while under active development; a more permissive license is planned once the project matures). Third-party datasets keep their original licenses.
