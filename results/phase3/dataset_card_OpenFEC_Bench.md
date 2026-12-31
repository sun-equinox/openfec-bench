---
license: other
license_name: all-rights-reserved-academic-eval
license_link: LICENSE
task_categories:
- time-series-forecasting
- tabular-regression
tags:
- biology
- systems-biology
- metabolic-control
- mpc
- sciml
- flux-exponent-control
- cobrak
- bigg
version: 0.2.0
---

# OpenFEC-Bench (`v0.2.0`)

**Language / 语言**: **English** | [简体中文](dataset_card_OpenFEC_Bench.zh-CN.md)

Status: `v0.2.0` — under active development and ongoing validation (full benchmark suite regenerated with `ode_space="log"`, fixed `-diag(bc)` Jacobian and MPC horizon indexing, genuine `e_coli_core` IPOPT NLP, and NADH-patched CatPred inputs). File schemas and results may continue to evolve; the provisional license is All Rights Reserved pending a more permissive license once the project matures.

**OpenFEC-Bench** extends Flux Exponent Control (FEC; Xiao, Li & Doyle, *ACC* 2023) to `COBRApy`/BiGG genome-scale metabolic models. This package provides tabular benchmark sweeps, closed-loop SciML trajectories, summary JSONs, and figures covering:

1. Cross-species closed-loop dynamic control across 14 BiGG species (Bacteria, Archaea, and Eukaryota);
2. Steady-state vs dynamic comparisons (`COBRApy pFBA`, `COBRA-k` LP/NLP via `IPOPT 3.14.20`, and `FEC-MPC`);
3. Closed-loop sensitivity to upstream $K_m$ sources on `e_coli_core` and `iML1515` (`ideal_ha1`, `ich360_exp_ref`, `ich360_exp_all`, `catpred_mean`, `catpred_uq`, `gotenzymes2`);
4. Implicit-Euler (`linear` and `log`) vs Van Loan discretization scaling up to `iJN1463_rich` ($n_v = 1,026$, $n_{z,\text{QP}} = 8,188$).

---

## Dataset Inventory (`v0.2.0`)

All files listed below are staged by `scripts/pack_hf_release.py` and verified in `manifest.json`.

### 1. Structured Tables (`data/`)

| File | Rows | Description |
|---|---:|---|
| `phase3_cross_species.csv` | 5,600 | 14-species topology baseline sweep (uniform 400-job grid/species; `91.93%` converged) |
| `phase3_cross_species_dual.csv` | 2,240 | 14-species dual-track sweep (`topology` vs `gotenzymes2` + Park 2016 / Bennett 2009; `91.96%` converged) |
| `phase3_ecoli_4d_cube.csv` | 18,000 | 4D `e_coli_core` perturbation and control sweep (`99.98%` converged) |
| `phase3_catpred_closedloop.csv` | 6,000 | CatPred UQ ensemble closed-loop sweep (`100.0%` converged) |
| `phase3_aux_ultra.csv` | 20,000 | Auxiliary system parameter sweeps (`80.62%` converged) |
| `phase3_cobrak_ich360.csv` | 126 | `iCH360` `pFBA` vs `COBRA-k` LP/NLP (`126/126` `optimal_kappa_gamma`, enzyme pool `0.224 g/gDW`) vs `FEC-MPC` (`100.0%` converged) |
| `phase3_cobrak_threeway.csv` | 486 | `e_coli_core` three-way comparison (`486/486` `optimal_kappa_gamma` IPOPT NLP vs `pFBA` vs `FEC-MPC`, `100.0%` converged) |
| `phase3_fiveway_closedloop.csv` | 1,175 | Five-way kinetics sweep on `e_coli_core` & `iML1515` (`n=25` per deterministic source, `1,050` `catpred_uq`; `100.0%` converged) |
| `phase3_scalability.csv` | 20 | Van Loan vs sparse implicit-Euler (`linear` and `log`) timing and peak RAM up to `iJN1463_rich` ($n_v = 1,026$) |
| `track2_fiveway_metrics.csv` | 350 | Five-way Pareto frontier metrics ($K_m$-elasticity decoupling, `100.0%` converged) |
| `track2_threeway_metrics.csv` | 330 | Earlier three-way Pareto frontier metrics (kept for provenance) |
| `ecoli_core_catpred_kinetics.csv` | 94 | Upstream CatPred zero-shot predictions mapped onto `e_coli_core` (NADH-patched) |

**Unique benchmark runs**: `53,627` unique Phase 3 structured sweep rows (`5,600 + 2,240 + 18,000 + 6,000 + 20,000 + 126 + 486 + 1,175`) plus `350` Track 2 five-way Pareto rows = **`53,977` unique runs** (excluding the 20 scalability timing rows, 330 legacy three-way Pareto rows, and 94 static kinetics mapping rows).

### 2. SciML Trajectory Archives (`data/`)
- `sciml_trajectories.npz` — `14` representative closed-loop state/control trajectories (Phase 3 topology track).
- `sciml_trajectories_dual.npz` — `28` representative dual-track closed-loop trajectories (`14` species × `{topology, gotenzymes2}`).

### 3. Summaries, Validation & Figures (`data/`, `figures/`)
- JSON summaries (`data/`): `phase3_summary.json`, `phase3_stage2_summary.json`, `track2_summary.json`, `track2_fiveway_summary.json`, `exp_validation_summary.json`, `statistical_rigor_summary.json`.
- Figures (`figures/`): `phase3_scalability.png`, `phase3_cobrak_ich360.png`, `phase3_cobrak_threeway.png`, `phase3_cross_species.png`, `phase3_cross_species_dual.png`, `track2_fiveway_pareto.png`, `track2_threeway_pareto.png`, `exp_validation_anchoring.png`.
- Integrity manifest: `manifest.json` records `version`, `status`, byte sizes, CSV row counts, and SHA-256 checksums for every staged file.

---

## Column Glossary

Core columns shared across dynamic sweep tables (derived from `simulate_fec`'s `res["metrics"]` dict, whose raw keys are `converged`, `max_slack`, `max_x_min_violation`, `key_state_min_post`, `key_state_p2p_post`, `settling_time_2pct`, `control_effort`):
- `converged` / `fec_converged`: boolean; `True` if every MPC QP step is feasible and ODE integration completes without aborting.
- `control_effort` / `fec_control_effort`: integrated squared log-control rate $\sum (\Delta \log u / \Delta t)^2 \Delta t$ over all valid simulation steps.
- `atp_undershoot` / `key_undershoot`: derived as `1 - key_state_min_post` over the post-disturbance window (equals `1 - min(x_key / x_key,ref)` when `x_ref = 1`, as in `from_cobra` models).
- `settling_time_2pct` / `fec_settling_time`: post-disturbance time until the key state remains within `2%` of its reference.
- `max_slack` / `fec_max_slack`: maximum QP constraint slack used during simulation.
- `R_scale`: scalar weight multiplying the control-cost matrix `R`.
- `shock_frac` / `atpm_shock_frac`: fractional step disturbance applied to ATP maintenance (or the species-specific disturbance reaction).
- `mean_eps`: mean Michaelis-Menten elasticity $\varepsilon = 1 / (1 + x / K_m)$ across applied reaction-substrate pairs.

---

## Quick Loading Example

```python
import numpy as np
import pandas as pd

df_ich = pd.read_csv("data/phase3_cobrak_ich360.csv")
print(df_ich["cobrak_nlp_status"].value_counts())

df_dual = pd.read_csv("data/phase3_cross_species_dual.csv")
print(df_dual.groupby("kinetics_mode")["converged"].mean())

df_5w = pd.read_csv("data/phase3_fiveway_closedloop.csv")
print(df_5w.groupby("kinetics_source")[["control_effort", "atp_undershoot"]].median())

traj = np.load("data/sciml_trajectories_dual.npz", allow_pickle=True)
print("Trajectory keys:", len(traj.files), traj.files[:5])
```

---

## Known Limitations (`v0.2.0`)

- **Remaining `iSB619` convergence limit**: 12/14 species converge at `98.1%–100.0%` (`iNF517` `86.9%`), whereas `iSB619` remains at `2.5%` because larger ATPM shocks (`shock_frac >= 0.08`) physically deplete `f6p_c` in finite time under constant-drain `Sw @ w`.
- **Wet-lab anchoring scope**: Experimental flux/chemostat anchoring (Ishii 2007, Yao 2011, Millard 2021) covers *E. coli* only.
- **Single-parameter $K_m$ decoupling**: Five-way closed-loop comparisons vary $K_m$ elasticity while holding `u_max` fixed.
- **Not a standalone enzyme leaderboard**: Upstream enzyme kinetics (`CatPred`, `GotEnzymes2`, `iCH360`) are used strictly as inputs to evaluate downstream dynamic control; consult and cite the upstream repositories directly for enzyme-parameter benchmarks.

---

## Citation & License

```bibtex
@misc{openfecbench2026,
  author = {Sun, Rui},
  title  = {OpenFEC-Bench: Closed-Loop Flux Exponent Control Benchmark for Genome-Scale Metabolic Models},
  year   = {2026},
  url    = {https://github.com/sun-equinox/openfec-bench},
  note   = {Version 0.2.0; under active development and validation.}
}
```

**License**: Original OpenFEC-Bench code and benchmark outputs are **All Rights Reserved** — non-commercial academic viewing and evaluation only (see [`LICENSE`](LICENSE)). Third-party upstream datasets and models (Park 2016, Bennett 2009, iCH360, GotEnzymes2, CatPred, Ishii 2007, Yao 2011, Millard 2021) remain governed by their respective original licenses; see `data/README.md` in the repository for provenance details.
