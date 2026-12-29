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
version: 0.1.0-alpha
---

# OpenFEC-Bench (`v0.1.0-alpha`)

Status: `v0.1.0-alpha`, under active development and validation. File schemas, parameterizations, and benchmark numbers may change in future releases.

**OpenFEC-Bench** extends Flux Exponent Control (FEC; Xiao, Li & Doyle, *ACC* 2023) to `COBRApy`/BiGG genome-scale metabolic models. This package provides tabular benchmark sweeps, closed-loop SciML trajectories, summary JSONs, and figures covering:

1. Cross-species closed-loop dynamic control across 14 BiGG species (Bacteria, Archaea, Eukaryota);
2. Steady-state vs dynamic comparisons (`COBRApy pFBA`, `COBRA-k` LP/NLP via `IPOPT 3.14.20`, and `FEC-MPC`);
3. Closed-loop sensitivity to upstream $K_m$ sources on `e_coli_core` (`ideal_ha1`, `ich360_exp_ref`, `ich360_exp_all`, `catpred_mean`, `catpred_uq`, `gotenzymes2`);
4. Implicit-Euler vs Van Loan discretization scaling up to `iJN1463_rich` ($n_v = 1,026$).

> **v0.1.0-alpha snapshot errata**: The archived `phase3_*.csv` tables were generated prior to the core Jacobian (`-diag(bc)`) and MPC horizon-indexing fixes now merged in `openfec/core.py`. Dynamic metrics (`control_effort`, `atp_undershoot`, `settling_time_2pct`, `converged`) may differ from current code output and will be regenerated in `v0.2`. Steady-state results (`pFBA`, `COBRA-k`) are unaffected.

---

## Dataset Inventory (`v0.1.0-alpha`)

All files listed below are staged by `scripts/pack_hf_release.py` and verified in `manifest.json`.

### 1. Structured Tables (`data/`)

| File | Rows | Description |
|---|---:|---|
| `phase3_cross_species.csv` | 7,856 | 14-species topology baseline sweep (`82.1%` converged) |
| `phase3_cross_species_dual.csv` | 2,240 | 14-species dual-track sweep (`topology` vs `gotenzymes2` + Park 2016 / Bennett 2009; `83.13%` converged) |
| `phase3_ecoli_4d_cube.csv` | 18,000 | 4D `e_coli_core` perturbation and control sweep (`70.0%` converged) |
| `phase3_catpred_closedloop.csv` | 6,000 | CatPred UQ ensemble closed-loop sweep (`94.9%` converged) |
| `phase3_aux_ultra.csv` | 20,000 | Auxiliary system parameter sweeps (`80.2%` converged) |
| `phase3_cobrak_ich360.csv` | 126 | `iCH360` `pFBA` vs `COBRA-k` LP/NLP (`126/126` `optimal_kappa_gamma`, enzyme pool `0.224 g/gDW`) vs `FEC-MPC` (`92.86%` converged) |
| `phase3_cobrak_threeway.csv` | 486 | `e_coli_core` comparison (`486/486` `cobrak_nlp_status='failed'`, falling back to `cobrak_native_lp`; effectively two-way `pFBA/LP` vs `FEC-MPC`, `95.68%` converged) |
| `phase3_fiveway_closedloop.csv` | 1,175 | Five-way kinetics sweep on `e_coli_core` with `iCH360`-derived $K_m$ values (`n=25` per deterministic mode, `1,050` for `catpred_uq`; `94.4%` converged) |
| `phase3_scalability.csv` | 12 | Van Loan vs sparse implicit-Euler timing and peak RAM up to `iJN1463_rich` ($n_v = 1,026$) |
| `track2_fiveway_metrics.csv` | 350 | Five-way Pareto frontier metrics ($K_m$-elasticity decoupling, `100.0%` converged) |
| `track2_threeway_metrics.csv` | 330 | Earlier three-way Pareto frontier metrics (kept for provenance) |
| `ecoli_core_catpred_kinetics.csv` | 94 | Upstream CatPred zero-shot predictions mapped onto `e_coli_core` |

**Unique benchmark runs**: `55,883` unique Phase 3 structured sweep rows (`7,856 + 2,240 + 18,000 + 6,000 + 20,000 + 126 + 486 + 1,175`) plus `350` Track 2 five-way Pareto rows = **`56,233` unique runs** (excluding the 12 scalability timing rows, 330 legacy three-way Pareto rows, and 94 static kinetics mapping rows). Note that `phase3_cobrak_threeway.csv` (`486` rows) is included in both `phase3_summary.json` and `phase3_stage2_summary.json`.

### 2. SciML Trajectory Archives (`data/`)
- `sciml_trajectories.npz` — `14` representative closed-loop state/control trajectories (Phase 3 topology track).
- `sciml_trajectories_dual.npz` — `28` representative dual-track closed-loop trajectories (`14` species × `{topology, gotenzymes2}`).

### 3. Summaries, Validation & Figures (`data/`, `figures/`)
- JSON summaries (`data/`): `phase3_summary.json`, `phase3_stage2_summary.json`, `track2_summary.json`, `track2_fiveway_summary.json`, `exp_validation_summary.json`.
- Figures (`figures/`): `phase3_scalability.png`, `phase3_cobrak_ich360.png`, `phase3_cobrak_threeway.png`, `phase3_cross_species.png`, `phase3_cross_species_dual.png`, `track2_fiveway_pareto.png`, `track2_threeway_pareto.png`, `exp_validation_anchoring.png`.
- Integrity manifest: `manifest.json` records `version`, `status`, byte sizes, CSV row counts, and SHA-256 checksums for every staged file.

---

## Column Glossary

Core columns shared across dynamic sweep tables:
- `converged` / `fec_converged`: boolean; `True` if every MPC QP step was feasible and ODE integration completed without abort.
- `control_effort` / `fec_control_effort`: accumulated weighted control cost over the post-disturbance window.
- `atp_undershoot` / `key_undershoot`: `1 - min(x_key / x_key,ref)` over the post-disturbance window.
- `settling_time_2pct` / `fec_settling_time`: post-disturbance time until the key state stays within `2%` of its reference.
- `max_slack` / `fec_max_slack`: maximum QP constraint slack used during simulation.
- `R_scale`: scalar weight multiplying the control-cost matrix `R`.
- `shock_frac` / `atpm_shock_frac`: fractional step disturbance applied to ATP maintenance (or species disturbance reaction).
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

## Known Limitations (`v0.1.0-alpha`)

- **Uneven dual-track convergence**: Beyond `iSB619` (`0.006`, stiff singularities near $x \to 0^+$ when $H_A < 1$), `iIT341` (`0.538`) and `iYO844` (`0.619`) also exhibit low convergence rates.
- **`e_coli_core` COBRA-k NLP failure**: All `486/486` `e_coli_core` rows report `cobrak_nlp_status='failed'` and fall back to `cobrak_native_lp`.
- **Wet-lab anchoring scope**: Experimental flux/chemostat anchoring (Ishii 2007, Yao 2011, Millard 2021) covers *E. coli* only.
- **Descriptive statistics only**: Five-way deterministic modes use `n = 25` runs each (`catpred_uq` uses `n = 1,050`); reported differences are descriptive medians without confidence intervals or hypothesis tests.
- **Single-parameter $K_m$ decoupling**: Five-way closed-loop comparisons vary $K_m$ elasticity while holding `u_max` fixed.
- **Not a standalone enzyme leaderboard**: Upstream enzyme kinetics (`CatPred`, `GotEnzymes2`, `iCH360`) are used strictly as inputs to evaluate downstream dynamic control; cite and use upstream repositories directly for enzyme-parameter benchmarks.

---

## Citation & License

```bibtex
@misc{openfecbench2026v01,
  title  = {OpenFEC-Bench (v0.1.0-alpha): Dynamic Flux Exponent Control Benchmark for Genome-Scale Metabolic Models},
  year   = {2026},
  note   = {First release; under active development and validation.}
}
```

**License**: Original OpenFEC-Bench code and benchmark outputs are **All Rights Reserved** — non-commercial academic viewing and evaluation only (see [`LICENSE`](LICENSE)). Third-party upstream datasets and models (Park 2016, Bennett 2009, iCH360, GotEnzymes2, CatPred, Ishii 2007, Yao 2011, Millard 2021) remain governed by their respective original licenses; see `data/README.md` in the repository for provenance details.
