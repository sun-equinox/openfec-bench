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

# OpenFEC-Bench (`v0.1.0-alpha` — First Release, Under Active Development & Validation)

> 🚧 **First Version (`v0.1`) — Development & Validation in Progress / 第一版（开发与验证中）**  
> This dataset card describes the **first public staging release (`v0.1.0-alpha`)** of **OpenFEC-Bench**. The benchmark is still under active development and ongoing validation; file schemas, parameterizations, and conclusions may be refined in subsequent versions.

**OpenFEC-Bench** extends **Flux Exponent Control (FEC)** (Fangzhou Xiao, Jing Shuang (Lisa) Li & John C. Doyle, *ACC* 2023) to real `COBRApy`/BiGG genome-scale metabolic models, providing a **single flagship** dataset for:
1. **Closed-loop dynamic metabolic control & SciML trajectories** across **14 BiGG species** spanning Bacteria, Archaea, and Eukaryota;
2. **Three-generation steady-state vs dynamic comparison** (`COBRApy pFBA` vs true nonlinear `COBRA-k` `IPOPT` NLP+Thermodynamics vs `FEC-MPC`);
3. **Downstream whole-cell closed-loop validation** of AI-predicted vs experimental enzyme kinetics (`Ideal HA=1`, `iCH360 Exp`, `CatPred ± UQ`, `GotEnzymes2`, and `Phase 2` MC ensemble);
4. **Scalability benchmarks** from toy/core models up to `iJN1463_rich` ($n_v = 1,026$).

---

## Dataset Inventory (`v0.1.0-alpha`)

### 1. Structured Sweep Tables (`data/`)
| File | Rows / Jobs | Description |
|---|---:|---|
| `phase3_cross_species.csv` | 7,856 | Phase 3 14-species topology baseline sweep (`82.1%` converged) |
| `phase3_cross_species_dual.csv` | 2,240 | Stage 2 dual-track (`topology` vs `GotEnzymes2` + Park 2016 / Bennett 2009) across 14 species (`83.1%` converged) |
| `phase3_ecoli_4d_cube.csv` | 18,000 | Dense 4D *E. coli* core control & perturbation cube (`70.0%` converged) |
| `phase3_catpred_closedloop.csv` | 6,000 | CatPred UQ ensemble closed-loop sweep (`94.9%` converged) |
| `phase3_aux_ultra.csv` | 20,000 | Ultra-dense auxiliary system sweeps (`80.2%` converged) |
| `phase3_cobrak_ich360.csv` | 126 | True nonlinear `COBRA-k` (`IPOPT 3.14.20`, `126/126` `optimal_kappa_gamma`, enzyme pool `0.224 g/gDW`) vs `pFBA` vs `FEC-MPC` (`92.9%` converged) |
| `phase3_cobrak_threeway.csv` | 486 | `e_coli_core` three-generation comparison (`486/486` `cobrak_native_lp` fallback; `95.7%` FEC converged) |
| `phase3_fiveway_closedloop.csv` | 1,175 | Five-way kinetics sweep (`ideal_ha1`, `ich360_exp_ref`, `ich360_exp_all`, `catpred_mean`, `catpred_uq`, `gotenzymes2`; `94.4%` converged) |
| `phase3_scalability.csv` | 12 | Van Loan vs Sparse Implicit-Euler scaling up to `iJN1463_rich` ($n_v=1,026$) |
| `track2_fiveway_metrics.csv` | 350 | Five-way Pareto frontier metrics (`Km`-elasticity decoupling, `100.0%` converged) |
| `track2_threeway_metrics.csv` | — | Earlier three-way Step 1 Pareto frontier metrics (kept for provenance) |
| `ecoli_core_catpred_kinetics.csv` | — | Upstream CatPred zero-shot predictions mapped onto `e_coli_core` |

**Total structured benchmark runs**: **56,719** (`52,342` Phase 3 + `4,377` Stage 2).

### 2. SciML Trajectory Archives (`data/`)
- `sciml_trajectories.npz` — **14** representative closed-loop state/control trajectories (Phase 3 topology track).
- `sciml_trajectories_dual.npz` — **28** representative dual-track closed-loop trajectories (14 species × `{topology, gotenzymes2}`).

### 3. Summaries, Validation & Figures (`data/`, `figures/`)
- `phase3_summary.json`, `phase3_stage2_summary.json`, `track2_summary.json`, `track2_fiveway_summary.json`, `exp_validation_summary.json`.
- Figures: `phase3_scalability.png`, `phase3_cobrak_ich360.png`, `phase3_cobrak_threeway.png`, `phase3_cross_species.png`, `phase3_cross_species_dual.png`, `track2_fiveway_pareto.png`, `track2_threeway_pareto.png`, `exp_validation_anchoring.png`.

### 4. Integrity Manifest
- `manifest.json` records `version`, `status`, byte sizes, CSV row counts, and SHA-256 checksums for every staged file.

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
- **`iSB619` GotEnzymes2 stiffness**: Fractional elasticities ($H_A < 1$) on `iSB619` hit stiff singularities near `x → 0+` and are intercepted cleanly by `_IntegrationAbort` (converged rate `0.006` on `iSB619`).
- **`e_coli_core` COBRA-k fallback**: Without precomputed variability bounds or `dG0` analogous to `iCH360`, all `486/486` `e_coli_core` points cleanly fall back from `cobrak_native_nlp` to `cobrak_native_lp`.
- **Single-parameter $K_m$ decoupling**: Five-way kinetics comparisons currently vary $K_m$ elasticity while holding $u_{\max}$ fixed.
- **Not a standalone enzyme leaderboard**: Upstream enzyme kinetics (`CatPred`, `GotEnzymes2`, `iCH360`) are used strictly as inputs to evaluate downstream dynamic metabolic control; please cite and use upstream repositories directly for standalone enzyme-parameter benchmarks.

---

## Citation & Attribution

```bibtex
@misc{openfecbench2026v01,
  title  = {OpenFEC-Bench (v0.1.0-alpha): Dynamic Flux Exponent Control Benchmark for Genome-Scale Metabolic Models},
  year   = {2026},
  note   = {First release; under active development and validation.}
}
```

Key upstream foundations:
- Xiao, F., Li, J. S., & Doyle, J. C. (2023). *Flux exponent control predicts metabolic dynamics from network structure*. ACC 2023.
- Klamt Lab (2026). *COBRA-k*. Science Advances.
- Boorla, V. S., & Maranas, C. D. (2025). *CatPred*. Nature Communications.
- Li Lab / Tsinghua (2026). *GotEnzymes2*. Nucleic Acids Research.
- Park, J. O., et al. (2016) & Bennett, B. D., et al. (2009) metabolite concentrations; Ishii et al. (2007), Yao et al. (2011), and Millard et al. (2021) wet-lab validation anchors.

---

## License

**All Rights Reserved** — Non-Commercial Academic Viewing & Evaluation Only (see [`LICENSE`](LICENSE)). This first release (`v0.1.0-alpha`) does not grant commercial, redistribution, or derivative rights without prior written permission; a more permissive license may be adopted in future releases. Third-party upstream datasets and models remain governed by their own respective licenses.
