# OpenFEC-Bench

**Language / 语言**: **English** | [简体中文](README.zh-CN.md)

Status: `v0.2.0` — under active development and ongoing validation (full benchmark suite regenerated with fixed Jacobian/MPC, log-space ODE integration, genuine `e_coli_core` COBRA-k IPOPT NLP, and NADH-patched CatPred inputs). Interfaces, schemas, and results may continue to change. Provisional license: All Rights Reserved (see [LICENSE](LICENSE)); a more permissive open-source license is planned once the project matures.

OpenFEC-Bench extends Flux Exponent Control (FEC; Xiao, Li & Doyle, ACC 2023) from small hand-built networks to COBRApy/BiGG genome-scale metabolic models. It provides:

- a compiler from COBRApy models to FEC systems centered on a pFBA reference state;
- a sparse implicit-Euler OSQP model predictive controller (`openfec/core.py`) as an alternative to dense Van Loan discretization, with an opt-in log-space ODE integrator (`ode_space="log"`) enforcing strict positivity (`x = exp(z) > 0`);
- a comparison of steady-state solvers (pFBA, COBRA-k LP/NLP) against closed-loop FEC-MPC dynamics;
- closed-loop sweeps across kinetic parameter sources, 14 BiGG species, and ATP-demand shocks, paired with bootstrap/FDR statistical analysis (`openfec/stats.py`) and biochemical data QA (`openfec/biochem_qa.py`).

## Where to start

| Goal | Start here |
|---|---|
| Run `FEC-MPC` on your own COBRApy GEM | [Installation](#installation) → [Quickstart](#quickstart) → [Use OpenFEC on your own GEM](#use-openfec-on-your-own-gem) (`examples/quickstart_custom_gem.py`) |
| Inspect precomputed benchmark tables and SciML trajectories | `results/phase3/` and the [dataset card](results/phase3/dataset_card_OpenFEC_Bench.md) |
| Read `v0.2.0` findings, statistical CIs, and biochemical QA | [docs/RESULTS.md](docs/RESULTS.md), [docs/STATISTICAL_ANALYSIS.md](docs/STATISTICAL_ANALYSIS.md), [docs/BIOCHEM_QA_AUDIT.md](docs/BIOCHEM_QA_AUDIT.md) |
| Reproduce validation, stats, or full sweeps (including COBRA-k IPOPT) | [Reproducibility](#reproducibility) and `scripts/run_gcp_v02_rerun.sh` |

## Formulation

Metabolite states `x` and enzyme control inputs `u` evolve according to `dx/dt = S v(x, u) + S_w w(t)`, with fluxes `v = v_std * exp(H_A log x + H_B log u)`. Here, `H_A` holds the flux exponents with respect to metabolites (`H_A = 1` for the topology-only baseline) and `H_B` holds those with respect to enzyme controls. Under Michaelis-Menten kinetics, the exponent for a substrate at concentration `x` is the elasticity `eps = 1 / (1 + x / K_m)`, yielding `H_A < 1` for partially saturated enzymes.

The controller minimizes a quadratic tracking cost `Q` on `log x` plus `R * ||du||^2` over a finite horizon, subject to bounds `u_min <= u <= u_max` and `x >= x_min`.

Metrics returned in `res["metrics"]` by `simulate_fec`:

| Metric key | Definition |
|---|---|
| `converged` | `True` if every MPC QP step is feasible and ODE integration completes without aborting (also exposed at top-level `res["converged"]`) |
| `control_effort` | Integrated squared log-control rate $\sum (\Delta \log u / \Delta t)^2 \Delta t$ over all valid simulation steps |
| `key_state_min_post` | Minimum key-state value $\min(x_{\text{key}})$ over the post-disturbance window (normalized when `x_ref = 1`, as in `from_cobra` models) |
| `key_state_p2p_post` | Post-disturbance peak-to-peak excursion $\max(x_{\text{key}}) - \min(x_{\text{key}})$ |
| `settling_time_2pct` | Time after the disturbance until the key state stays within 2% of its reference |
| `max_slack` | Maximum constraint slack used by the QP |
| `max_x_min_violation` | Maximum lower-bound violation $\max(0, x_{\min} - x)$ across states and valid time steps |

In benchmark sweep CSVs (`results/phase3/`), `atp_undershoot` (or `key_undershoot`) is derived as `1 - key_state_min_post` (i.e., `1 - min(x_ATP / x_ATP,ref)`). `R_scale` scales the control-cost weight `R`; `shock_frac` is the fractional step change in the disturbance (ATP maintenance or an equivalent target reaction).

## Installation

OpenFEC-Bench is distributed from GitHub (not published on PyPI):

```bash
git clone https://github.com/sun-equinox/openfec-bench.git
cd openfec-bench
pip install -e .                                   # core: numpy, scipy, osqp, cobra, pandas
pip install -e ".[plot,data,biochem,dev]"          # optional extras (add cobrak when IPOPT is available)
```

`pip install -e .` installs the `openfec` Python library (`openfec*`); repository-level drivers (`scripts/`, `track2/`, `run_phase0_demo.py`, `sweep_phase*.py`, `bridge_track2_fec.py`) should be run from the cloned repository root.

Optional extras (matching `pyproject.toml`):
- `[plot]`: `matplotlib` (figure generation and `run_phase0_demo.py` / `validate_exp_ecoli.py`)
- `[data]`: `requests` (downloading BiGG models and upstream external tables)
- `[biochem]`: `rdkit` (optional; enables full SMILES sanitization, InChIKey verification, and pH 7.4 checks in `openfec/biochem_qa.py`)
- `[cobrak]`: `cobrak`, `pyomo` (nonlinear thermodynamic/enzyme-constrained `COBRA-k` runs)
- `[dev]`: `pytest`, `ruff`

> **COBRA-k + IPOPT setup note**: Installing `[cobrak]` does **not** install the native `IPOPT` (+ MUMPS) solver binaries required for nonlinear `COBRA-k` NLP runs (`v0.2.0` used `IPOPT 3.14.20` with MUMPS). Provision `IPOPT` via `conda-forge` / `micromamba` first:
> ```bash
> micromamba create -n openfec -c conda-forge python=3.11 ipopt=3.14.20
> micromamba activate openfec
> pip install -e ".[plot,data,biochem,cobrak,dev]"
> ```
> **Gurobi solver caveat**: `cobrak` pulls in `gurobipy`, which can override COBRApy's default LP solver and fail without a Gurobi license. `openfec` automatically falls back to `glpk`/`scipy` inside `load_cobra_model` and `from_cobra`; if you call COBRApy directly in the same environment, set `cobra.Configuration().solver = "glpk"`.

## Quickstart

This snippet runs **100% offline** (`from_cobra("e_coli_core", ...)` automatically resolves to COBRApy's bundled `"textbook"` model; you may also pass `cobra.io.load_model("textbook")` directly):

```python
import numpy as np
from openfec import from_cobra, simulate_fec

sys_ = from_cobra("e_coli_core", name="e_coli_core", disturbance_reactions=("ATPM",), disturbance_step=0.5)
i_atp = sys_.metadata["state_index"]["atp_c"]
res = simulate_fec(
    sys_,
    Q=np.full(sys_.nx, 0.05),
    R=np.full(sys_.nu, 1.0),
    t_init=-0.2,
    t_end=1.3,
    dt=0.05,
    T_horizon=0.3,
    key_state_idx=i_atp,
    discretization="implicit_euler",
    ode_space="log",
)
m = res["metrics"]
print(m["converged"], m["control_effort"], 1.0 - m["key_state_min_post"], m["settling_time_2pct"])
```

A runnable CLI version is in `examples/quickstart_custom_gem.py`. `simulate_fec` returns a dict with keys `t`, `x`, `u`, `v`, `w`, `converged`, and `metrics` (the exact `metrics` keys are listed in [Formulation](#formulation)).

### Use OpenFEC on your own GEM

Compile any local COBRApy JSON/SBML model with `from_cobra`, optionally overlay enzyme $K_m$, $V_{\max}$, or allosteric data via `apply_kinetic_table`, and simulate with the sparse implicit-Euler log-space controller:

```python
import numpy as np
from openfec import apply_kinetic_table, from_cobra, simulate_fec

# 1. Load your SBML (.xml) or JSON (.json) model and compile to a pFBA-centered FEC system
base_sys = from_cobra(
    "data/external/ich360_model.json",
    disturbance_reactions=("ATPM",),
    disturbance_step=0.3,
)

# 2. Optional: apply Michaelis-Menten K_m (mM) and reference concentration x_mM
kinetics = [
    {"reaction_id": "PFK", "substrate_id": "f6p_c", "km_mM": 0.16, "x_mM": 0.60},
    {"reaction_id": "PYK", "substrate_id": "pep_c", "km_mM": 0.31, "x_mM": 0.18},
]
sys_kin = apply_kinetic_table(base_sys, kinetics, default_x_mM=0.188)

# 3. Simulate closed-loop response (implicit_euler + log-space ODE recommended for GEMs)
i_key = sys_kin.metadata["state_index"]["atp_c"]
res = simulate_fec(
    sys_kin,
    Q=np.full(sys_kin.nx, 0.05),
    R=np.full(sys_kin.nu, 1.0),
    t_init=-0.2,
    t_end=1.3,
    dt=0.05,
    T_horizon=0.3,
    key_state_idx=i_key,
    discretization="implicit_euler",
    ode_space="log",
)
print(res["metrics"])
```

Output columns of the benchmark CSVs (`results/phase3/`): model or species ID, kinetics mode or source, sweep parameters (`o2_cap`, `shock_frac`, `R_scale`, ...), `converged`, `control_effort`, `atp_undershoot` (`= 1 - key_state_min_post`), `settling_time_2pct`, `max_slack`, and `elapsed_sec`. Per-file schemas are listed in the [dataset card](results/phase3/dataset_card_OpenFEC_Bench.md).

## Summary results

All numbers come from the regenerated `v0.2.0` suite (`ode_space="log"`, fixed `-diag(bc)` Jacobian and MPC horizon indexing, NADH-patched CatPred predictions, and genuine `e_coli_core` IPOPT NLP). Detailed tables, figures, statistical CIs/tests, biochemical QA findings, and verified literature grounding are in [docs/RESULTS.md](docs/RESULTS.md), [docs/STATISTICAL_ANALYSIS.md](docs/STATISTICAL_ANALYSIS.md), [docs/BIOCHEM_QA_AUDIT.md](docs/BIOCHEM_QA_AUDIT.md), and [docs/LITERATURE_AND_BENCHMARK_GROUNDING.md](docs/LITERATURE_AND_BENCHMARK_GROUNDING.md).

| Experiment | Result |
|---|---|
| Scalability (`phase3_scalability`, 20 rows) | `iIT341`: step time drops from 1,494.0 ms (Van Loan) to 93.7 ms (`linear`) / 93.3 ms (`log`) (16.0x speedup), and peak RAM drops from 119.5 MB to 14.5 MB (8.3x reduction). `iJN1463_rich` (`n_v` = 1,026, `nz_qp` = 8,188): 141.9 ms (`linear`) / 142.9 ms (`log`), 38.2 MB. Converged implicit-Euler scaling vs `nz_qp` (`n = 14`): near-linear `b = 1.034` (`[0.88, 1.19]`, `R^2 = 0.946`) |
| Log-space ODE (`ode_space="log"`) | Exact sparse analytical log-Jacobian preserves `x > 0`, recovers 3/3 stiff near-zero fractional-`H_A` pathways (0/3 linear), achieves a 4.83x mean speedup on converged `iSB619` cases, and raises 14-species dual-track convergence from 83.12% to 91.96% |
| COBRA-k on `iCH360` (126 points) | Mean/max biomass: pFBA 0.5745/0.8380, LP 0.5725/0.8351, NLP 0.3378/0.6848 (NLP/LP ratio `0.5901 [0.5354, 0.6411]`, `-41.0%`, Wilcoxon `p = 5.90e-22`). 126/126 `optimal_kappa_gamma`. FEC-MPC converged on **100.0%** `[97.04%, 100.00%]` |
| COBRA-k on `e_coli_core` (486 points) | **486/486 `optimal_kappa_gamma`** (`cobrak_native_nlp`, using `ecoli_core_drg0.json` + `ecoli_core_variability_dict.json`): mean biomass pFBA 0.5657, LP 0.5644, NLP 0.5644. FEC-MPC converged on **100.0%** `[99.22%, 100.00%]` |
| Five-way kinetics, `e_coli_core` & `iML1515` (`iCH360` $K_m$) | **100.0% converged** across all 1,175 runs (`n = 25` per deterministic source, `1,050` `catpred_uq`). Pooled median effort: `ich360_exp_ref` 0.2711, `catpred_mean` 0.2669 (paired ratio `0.985 [0.981, 1.081]`, BH `q = 0.0046`; stratified `e_coli_core` `-1.6%` `q = 0.0001`, `iML1515` `+13.1%` `q = 0.0024`), `gotenzymes2` 0.1678 (paired ratio `0.619 [0.547, 0.923]`, `q = 1.49e-7`), `ideal_ha1` 0.2076 |
| 14-species dual track (2,240 jobs) | **91.96%** `[90.77%, 93.02%]` converged overall (2,060/2,240); 12/14 models at 98.1%–100.0% (`iIT341` 98.1%, `iYO844` 100.0%, `e_coli_core` 100.0%, `iNF517` 86.9%, `iSB619` 2.5%) |
| *E. coli* anchoring | Ishii 2007 (n = 33 fluxes): `iCH360` r = 0.990, MAE 6.43%. Yao 2011 chemostat: pFBA growth rate vs dilution rate D, r = 0.999 |

Run counts (`v0.2.0`): `53,627` unique Phase 3 structured sweep rows (`5,600` uniform cross-species + `2,240` dual-track + `18,000` 4D cube + `6,000` CatPred + `20,000` aux + `126` iCH360 + `486` e_coli_core COBRA-k + `1,175` five-way) plus `350` Track 2 Pareto rows = **`53,977` unique runs**, plus `20` scalability timing rows and `42` stored SciML trajectories.

## Scope and limitations

- Dual-track convergence reaches 98.1%–100.0% on 12/14 species (`iNF517` 86.9%, `iSB619` 2.5%). On `iSB619`, larger ATPM shocks (`shock_frac >= 0.08`) physically deplete `f6p_c` in finite time under constant-drain `Sw @ w` (`PFK` flux 846), so integration aborts reflect physical infeasibility rather than solver failure.
- Wet-lab anchoring (Ishii, Yao, Millard) covers *E. coli* only. Experimental validation for the remaining 13 species is not yet included; a curated multi-species validation blueprint (*S. cerevisiae*, *B. subtilis*, *P. putida*, human RBC) is in [docs/LITERATURE_AND_BENCHMARK_GROUNDING.md](docs/LITERATURE_AND_BENCHMARK_GROUNDING.md).
- Five-way comparisons vary $K_m$ elasticity with `u_max` fixed across small deterministic groups (`n = 25` pooled: 15 `e_coli_core`, 10 `iML1515`; 1,050 `catpred_uq`). Model-stratified 95% bootstrap CIs and BH-FDR tests are in [docs/STATISTICAL_ANALYSIS.md](docs/STATISTICAL_ANALYSIS.md).
- Cross-species effort ratios (`GotEnzymes2 / topology`, matched converged pairs) are `0.495 [0.372, 0.684]` for `iMM904` and `0.711 [0.580, 0.872]` for `iAB_RBC_283`, while bacterial models vary in both directions (`0.595`–`1.095`). A species-level Eukaryota vs Bacteria Mann-Whitney U test gives `p = 0.0606` (`n_Euk = 2`, underpowered), so domain-level separation is not established.
- Biochemical QA ([docs/BIOCHEM_QA_AUDIT.md](docs/BIOCHEM_QA_AUDIT.md)): the `v0.1.0-alpha` `nadh_c` redox bug and Yeast9 `substrate_bare="s"` collapse have been fixed in `track2/`, with inputs regenerated and CatPred predictions patched (`7+7` Track 2 + `156+146` OpenBiGG delta). One audited `GotEnzymes2` `kcat` outlier (`STM_v1_0` `TKT2` `104,000 s^-1`, unused in $K_m$-only sweeps) is guarded via opt-in `--max-kcat-s1`.
- This is not an enzyme-parameter leaderboard; CatPred, GotEnzymes2, and iCH360 are used strictly as upstream inputs.

## Reproducibility

Normalized external tables in `data/external/` are **precomputed and committed** in this repository, so unit tests, validation, statistical analysis, offline QA, and release staging run without network access.

| Task | Command | Prerequisites | Main Outputs |
|---|---|---|---|
| Unit tests | `python -W default -m unittest discover -s tests -v` | Core, offline (`[dev]` for `pytest`/`ruff`) | Test pass/fail report |
| Toy prototype check | `python run_phase0_demo.py` | `[plot]`, offline | `results/phase0_*.{png,json}` |
| Fetch / rebuild external tables | `python scripts/fetch_external_benchmarks.py`, `python scripts/build_external_tables.py` | `[data]` + network (prebuilt in `data/external/`; full rebuild also needs Park 2016 `.mat` & MetaNetX `chem_xref.tsv` in `data/cache/`, or pass `--skip-missing-cache`) | `data/external/*` |
| Experimental validation (Ishii, Yao, Millard) | `python scripts/validate_exp_ecoli.py` | `[plot]`, offline | `results/phase3/exp_validation_{summary.json,anchoring.png}` (`--out-dir`) |
| Statistical rigor CIs & FDR report | `python scripts/compute_benchmark_stats.py` | Core, offline | `results/phase3/statistical_rigor_summary.json`, `docs/STATISTICAL_ANALYSIS{,.zh-CN}.md` |
| Biochemical data QA audit | `python scripts/audit_biochem_data.py [--live]` | Core, offline (`[biochem]`/`rdkit` enables full SMILES/InChIKey & pH 7.4 checks; optional `--live` queries PubChem PUG-REST & UniProtKB REST directly over HTTPS) | `results/biochem_qa_report.json` (`--output`) |
| Stage dataset package | `python scripts/pack_hf_release.py [--out-dir hf_release/OpenFEC-Bench]` | Core, offline | `hf_release/OpenFEC-Bench/` + `manifest.json` |

Benchmark sweep drivers are `sweep_phase1.py`, `sweep_phase2.py`, `sweep_phase3.py`, `bridge_track2_fec.py`, and the end-to-end automation script `scripts/run_gcp_v02_rerun.sh` (backed by library helpers in `openfec/phase3_extra.py` and `openfec/multispecies.py`). The `v0.2.0` full benchmark suite was regenerated on a 16-vCPU Debian 12 Linux VM (`IPOPT 3.14.20 + MUMPS`, `GLPK`, `ode_space="log"`); see [docs/RESULTS.md](docs/RESULTS.md) and `scripts/run_gcp_v02_rerun.sh`.

## Repository layout

```text
openfec/               FEC-MPC engine, COBRApy adapter, COBRA-k bridge, kinetics, stats, QA, plotting
examples/              standalone custom-GEM quickstart CLI (quickstart_custom_gem.py)
scripts/               external data fetch/build, experimental validation, stats, QA audit, release packer, GCP runner
track2/                GPR/UniProt/PubChem mapping helpers & OpenBiGG kinetics pipeline
data/                  committed external curated tables (see data/README.md) and Track 2 / OpenBiGG inputs
results/               CSV/JSON/NPZ/PNG outputs and HuggingFace dataset cards
docs/                  detailed results, statistical analysis, biochemical QA, literature grounding
tests/                 unit, regression, and bilingual-doc tests
run_phase0_demo.py     Phase 0 toy prototype verification script
sweep_phase1.py        Phase 1 COBRApy steady-state & control sweep driver
sweep_phase2.py        Phase 2 O2 atlas & kinetic sensitivity sweep driver
sweep_phase3.py        Phase 3 multi-species, COBRA-k, five-way & scalability sweep driver
bridge_track2_fec.py   Track 2 Pareto frontier & five-way FEC bridge driver
```

## Third-party data

Curated tables in `data/external/` are derived from published datasets (Park 2016, Bennett 2009, iCH360, GotEnzymes2, Ishii 2007, Yao 2011, Millard 2021). Sources and licensing are listed in [data/README.md](data/README.md).

## Citation and license

```bibtex
@misc{openfecbench2026,
  author = {Sun, Rui},
  title  = {OpenFEC-Bench: Closed-Loop Flux Exponent Control Benchmark for Genome-Scale Metabolic Models},
  year   = {2026},
  url    = {https://github.com/sun-equinox/openfec-bench},
  note   = {Version 0.2.0; under active development and validation.}
}
```

Primary references: Xiao, Li & Doyle (2023), *Flux exponent control predicts metabolic dynamics from network structure*, ACC 2023 (`10.23919/ACC55779.2023.10156281`); Ebrahim et al. (2013), COBRApy, *BMC Systems Biology* 7:74 (`10.1186/1752-0509-7-74`); Bekiaris & Klamt (2026), COBRA-k, *Science Advances* 12(4):eaeb3022 (`10.1126/sciadv.aeb3022`); Corrao et al. (2025), `iCH360`, *PLOS Computational Biology* 21(10):e1013564 (`10.1371/journal.pcbi.1013564`); Boorla & Maranas (2025), CatPred, *Nature Communications* 16:2072 (`10.1038/s41467-025-57215-9`); Lyu et al. (2026), GotEnzymes2, *Nucleic Acids Research* 54(D1):D583–D592 (`10.1093/nar/gkaf1053`). Complete verified DOIs/PMIDs are in [CITATION.cff](CITATION.cff), [data/README.md](data/README.md), and [docs/LITERATURE_AND_BENCHMARK_GROUNDING.md](docs/LITERATURE_AND_BENCHMARK_GROUNDING.md).

License: All Rights Reserved, non-commercial academic evaluation only (provisional while under active development; a more permissive license is planned once the project matures). Third-party datasets keep their original licenses.
