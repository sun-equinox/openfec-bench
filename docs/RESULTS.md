# OpenFEC-Bench Results (`v0.1.0-alpha`)

> **Snapshot errata**: The archived CSV tables in `results/phase3/` were generated prior to the core Jacobian (`-diag(bc)`) and MPC horizon-indexing fixes now merged in `openfec/core.py`. Dynamic metrics (`control_effort`, `atp_undershoot`, `settling_time_2pct`, `converged`) may differ from current code output and will be regenerated in `v0.2`. Steady-state results (`pFBA`, `COBRA-k`) are unaffected.

Total unique runs in the archived snapshot: `55,883` Phase 3 structured sweep rows plus `350` Track 2 Pareto rows (`56,233` unique runs), plus `42` stored SciML trajectories (`14` single-track + `28` dual-track). Note that `phase3_cobrak_threeway.csv` (`486` rows) is counted in both `phase3_summary.json` and `phase3_stage2_summary.json`; summing those two summary files double-counts those `486` rows.

---

## 1. Sparse Implicit-Euler Discretization Scaling

Replacing dense Van Loan matrix-exponential discretization with a sparse implicit-Euler `OSQP` MPC formulation (`openfec/core.py`) reduces per-step solve time and memory footprint across BiGG models (`results/phase3/phase3_scalability.csv`, 12 rows):

- On `iIT341` ($n_x = 280, n_v = 289$), average step time drops from `1,518.1 ms` (Van Loan) to `70.3 ms` (implicit Euler; `21.6x` speedup), and peak RAM drops from `119.5 MB` to `11.0 MB` (`10.9x` reduction).
- On `iJN1463_rich` ($n_x = 730, n_v = 1,026, n_z^{\text{QP}} = 8,188$), implicit Euler runs at `116.27 ms/step` and `38.17 MB` peak RAM.
- Empirical power-law fits to average step time yield exponents of `2.52` for Van Loan and `0.77` for implicit Euler. Caveat: the Van Loan fit uses only `4` data points ($n_v \in [40, 289]$), and the implicit-Euler all-row fit includes the non-converged `iSB619` row and rich-medium models. Treat both exponents as approximate.

![Phase 3 Scalability](../results/phase3/phase3_scalability.png)

---

## 2. Steady-State vs Dynamic Comparison (`pFBA`, `COBRA-k`, `FEC-MPC`)

Steady-state baselines (`COBRApy pFBA` and `COBRA-k` via `IPOPT 3.14.20` with `MUMPS`, single enzyme pool `0.224 g/gDW`) are compared against closed-loop `FEC-MPC` across `(O2, ATPM)` grids:

| Model | Jobs | Gen 2 Backend | Mean / Max Biomass (`pFBA` / `LP` / `NLP`) | FEC Conv. |
|---|---:|---|---|---:|
| `iCH360` | 126 | `cobrak_native_nlp` (`126/126` `optimal_kappa_gamma`) | `0.5745/0.8380` · `0.5725/0.8351` · `0.3378/0.6848` | 92.86% |
| `e_coli_core` | 486 | `cobrak_native_lp` (`486/486` NLP `failed` -> LP fallback) | `0.5657/0.8614` · `0.5657/0.8614` · *(LP fallback)* | 95.68% |

- **`iCH360` (`phase3_cobrak_ich360.csv`)**: Uses official precomputed variability bounds (`data/external/ich360_variability_dict.json`) with both enzyme saturation ($\kappa$) and thermodynamic driving-force ($\gamma$) constraints active (`126/126` `optimal_kappa_gamma`). Nonlinear `COBRA-k` NLP reduces mean steady-state biomass by `41.0%` relative to `COBRA-k` LP (`max(NLP - LP) = 8.7e-9`), with a steep drop near `O2 <= 13 mmol/gDW/h`. `FEC-MPC` converges on `92.86%` of grid points and identifies dynamic ATP collapse boundaries inside the steady-state feasible region (`O2 <= 10`, `ATPM >= 1.2`).
- **`e_coli_core` (`phase3_cobrak_threeway.csv`)**: Because no precomputed variability bounds or $\Delta G^\circ$ table are available for `e_coli_core`, all `486/486` rows report `cobrak_nlp_status='failed'` and fall back to `cobrak_native_lp` (which matches `pFBA`). This table is therefore a two-way comparison of `pFBA/LP` vs `FEC-MPC` rather than a three-way comparison.

![COBRA-k iCH360 Comparison](../results/phase3/phase3_cobrak_ich360.png)

![COBRA-k e_coli_core Comparison](../results/phase3/phase3_cobrak_threeway.png)

---

## 3. Closed-Loop Sensitivity to Kinetic Parameter Sources

To evaluate how upstream $K_m$ sources affect closed-loop ATP regulation, `phase3_fiveway_closedloop.csv` (`1,175` sweep jobs) and `track2_fiveway_metrics.csv` (`350` Pareto jobs) run `FEC-MPC` on the `e_coli_core` network using `iCH360`-derived experimental $K_m$ values and predicted/database alternatives, holding `u_max` fixed (decoupling $K_m$ elasticity only).

| Kinetics Source (`phase3_fiveway_closedloop`) | Jobs | Conv. | Median Control Effort | Median ATP Undershoot |
|---|---:|---:|---:|---:|
| `ich360_exp_ref` (curated wet-lab, referenced $K_m$) | 25 | 92.0% | 0.3245 | 0.2825 |
| `ich360_exp_all` (curated wet-lab, all $K_m$) | 25 | 92.0% | 0.3241 | 0.2825 |
| `catpred_mean` (zero-shot AI mean) | 25 | 92.0% | 0.3203 (-1.3% vs ref) | 0.2809 |
| `catpred_uq` (AI uncertainty ensemble) | 1,050 | 94.3% | 0.3836 | 0.2820 |
| `gotenzymes2` (precomputed database) | 25 | 100.0% | 0.1481 (-54.4% vs ref) | 0.2396 |
| `ideal_ha1` (topology baseline, $H_A = 1$) | 25 | 100.0% | 0.1889 | 0.2424 |

Notes:
- Deterministic sources have `n = 25` runs each (`23/25` converged at `92.0%`), whereas `catpred_uq` has `n = 1,050` draws. Table values are descriptive all-row medians (including unconverged runs, matching the archived CSV); over converged runs only, median control effort is `ich360_exp_ref = 0.2730`, `ich360_exp_all = 0.2729`, `catpred_mean = 0.2701` (`-1.1%` vs ref), `catpred_uq = 0.3284`, `gotenzymes2 = 0.1481` (`-45.8%` vs ref), and `ideal_ha1 = 0.1889`. No confidence intervals or hypothesis tests are reported.
- Under both all-row and converged-only medians, `catpred_mean` stays within `1.1%`–`1.3%` of `ich360_exp_ref` in control effort, whereas `gotenzymes2` yields `45.8%`–`54.4%` lower median control effort due to higher central-carbon $K_m$ estimates (higher elasticity, lower saturation).
- Joint $k_{\text{cat}}$ and proteome-allocation coupling is not yet included.

![Five-Way Downstream Kinetics Pareto](../results/track2/track2_fiveway_pareto.png)

---

## 4. 14-Species Dual-Track Benchmark and *E. coli* Wet-Lab Anchoring

`phase3_cross_species_dual.csv` (`2,240` jobs across `14` BiGG species spanning Bacteria, Archaea, and Eukaryota, plus `28` dual-track SciML trajectories) compares `topology` ($H_A = 1$) against `gotenzymes2` kinetics paired with Park 2016 + Bennett 2009 metabolite concentrations (domain-median fallbacks: `ecoli = 0.188 mM`, `yeast = 0.277 mM`, `mammalian = 0.307 mM`).

- **Convergence rates**: Overall dual-track convergence is `83.13%`, with wide variation across models. Models with low or moderate convergence include `iSB619` (`0.006`), `iIT341` (`0.538`), `iYO844` (`0.619`), `e_coli_core` (`0.812`), and `iNF517` (`0.819`); `STM_v1_0` (`0.900`), `iAB_RBC_283` (`0.956`), `iAF692` (`0.988`), and `iML1515` / `iJN1463` / `iMM904` / `iHN637` / `iNJ661` / `iYL1228` (`1.000`) converge more reliably. On `iSB619`, fractional elasticities ($H_A < 1$) create stiff singularities as metabolites approach `0+`, triggering `_IntegrationAbort`.
- **GotEnzymes2 vs topology effort ratio**: Defining the effort ratio as `median_effort(gotenzymes2) / median_effort(topology)` over converged runs gives `0.47` for `iMM904` (`0.0047` vs `0.0100`; topology requires `2.11x` higher median effort) and `0.68` for `iAB_RBC_283` (`1.7844` vs `2.6293`; topology requires `1.47x` higher median effort; `gotenzymes2` mean Michaelis-Menten elasticity `0.543`). Bacterial models vary in both directions (e.g., `iIT341` `1.15` and `iAF692` `1.20`, where GotEnzymes2 is higher), and median absolute effort spans roughly `0.002` to `12` across species; the data do not establish a clean bacterial vs eukaryotic separation.
- ***E. coli* wet-lab anchoring (`exp_validation_anchoring.png`)**: Experimental anchoring is limited to *E. coli* (no wet-lab validation is performed for the other 13 species):
  - **Ishii 2007** ($D = 0.2\text{ h}^{-1}$, $n = 33$ matched fluxes): `iCH360` Pearson $r = 0.990$ (Spearman $\rho = 0.916$, MAE `6.43%`); `e_coli_core` $r = 0.988$ ($\rho = 0.892$, MAE `7.38%`).
  - **Yao 2011** chemostat ($D = 0.2\text{--}0.7\text{ h}^{-1}$): `pFBA` growth rate $\mu$ vs $D$ $r = 0.999$ ($\rho = 1.0$); acetate overflow $q_{\text{ac}}$ $r = 0.862$ ($\rho = 1.0$); FEC control effort decreases monotonically with $q_{\text{ac}}$ ($\rho = -1.0$).
  - **Millard 2021** acetate switch (`1 / 10 / 30 mM`): reproduces overflow secretion, switch threshold, and co-consumption regimes.
  - **Phase 2 $O_2$ Atlas**: `640` converged runs; low-oxygen (`O2 = 4`) requires `4.72x` higher median control effort than aerobic (`O2 = 22`).

![Cross-Species Dual-Track Benchmark](../results/phase3/phase3_cross_species_dual.png)

![Experimental Validation Anchoring](../results/phase3/exp_validation_anchoring.png)

---

## References

- Xiao, F., Li, J. S., & Doyle, J. C. (2023). *Flux exponent control predicts metabolic dynamics from network structure*. ACC 2023 (`chemaoxfz/FEC-ACC-202303`).
- Ebrahim, A., et al. (2013). *COBRApy: COnstraints-Based Reconstruction and Analysis for Python*. BMC Systems Biology, 7:74.
- Klamt Lab. *COBRA-k: Unified constraint-based kinetic and thermodynamic modeling* (`klamt-lab/COBRA-k`).
- Corrao, M., et al. (2024). *iCH360: A streamlined, high-fidelity core metabolic model of E. coli*.
- Boorla, V. S., & Maranas, C. D. (2025). *CatPred: A comprehensive framework for deep learning in vitro enzyme kinetic parameters*. Nature Communications (`maranasgroup/CatPred`).
- GotEnzymes2: Precomputed enzyme kinetic parameters across the tree of life (see `data/README.md`).
- Park, J. O., et al. (2016). *Metabolite concentrations, fluxes and free energies imply efficient enzyme usage*. Nature Chemical Biology, 12:482-489.
- Bennett, B. D., et al. (2009). *Absolute metabolite concentrations and implied enzyme active site occupancy in Escherichia coli*. Nature Chemical Biology, 5:593-599.
- Ishii, N., et al. (2007). *Multiple high-throughput analyses monitor the response of E. coli to perturbations*. Science, 316(5824):593-597.
- Yao, R., et al. (2011). *Effects of growth rate on metabolism of E. coli BW25113*.
- Millard, P., et al. (2021). *Control and regulation of acetate overflow in Escherichia coli*. eLife, 10:e63661.
