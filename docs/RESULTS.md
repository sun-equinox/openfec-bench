# OpenFEC-Bench Results (`v0.2.0`)

**Language / 语言**: **English** | [简体中文](RESULTS.zh-CN.md)

> **v0.2.0 Status**: `v0.2.0` remains under active development and ongoing validation (provisional All Rights Reserved license; a more permissive license is planned once the project matures). All Phase 3 dynamic tables and Track 2 / OpenBiGG NADH-patched predictions were regenerated on a 16-vCPU Debian 12 Linux VM (`IPOPT 3.14.20 + MUMPS`, `GLPK`, `ode_space="log"`, fixed `-diag(bc)` Jacobian and MPC horizon indexing), resolving the `v0.1.0-alpha` snapshot errata.

Total unique runs in `v0.2.0`: `53,627` Phase 3 structured sweep rows (clean uniform `400`-job grid per species in `phase3_cross_species.csv`) plus `350` Track 2 five-way Pareto rows (**`53,977` unique runs**), plus `20` scalability timing rows and `42` stored SciML trajectories (`14` single-track + `28` dual-track).

---

## 1. Sparse Implicit-Euler Discretization Scaling

Replacing dense Van Loan matrix-exponential discretization with a sparse implicit-Euler `OSQP` MPC formulation (`openfec/core.py`) reduces per-step solve time and memory footprint across BiGG models (`results/phase3/phase3_scalability.csv`, 20 rows covering both `ode_space="linear"` and `ode_space="log"`):

- On `iIT341` ($n_x = 280, n_v = 289$), average step time drops from `1,494.0 ms` (Van Loan) to `93.7 ms` (implicit Euler `linear`) / `93.3 ms` (`log`; `16.0x` speedup), and peak RAM drops from `119.5 MB` to `14.5 MB` (`8.3x` reduction).
- On `iJN1463_rich` ($n_x = 730, n_v = 1,026, n_z^{\text{QP}} = 8,188$), implicit Euler runs at `141.9 ms/step` (`linear`) and `142.9 ms/step` (`log`) with `38.2 MB` peak RAM (negligible overhead for log-space ODE integration).
- Fitting converged implicit-Euler runs (`n = 14`) against QP decision dimension `nz_qp` accounts for the shorter horizon (`N = 3` vs `5`) on rich-medium models and yields near-linear scaling: `b = 1.034` (95% Student-t CI `[0.88, 1.19]`, `R^2 = 0.946`; full sensitivity table in [STATISTICAL_ANALYSIS.md](STATISTICAL_ANALYSIS.md)).
- **Log-space ODE integrator (`ode_space="log"`)**: Exact sparse analytical log-Jacobian `diag(e^-z) S diag(v) HA - diag(dz/dt)` enforces strict positivity `x > 0` while preserving default `ode_space="linear"` bit-for-bit. On stiff near-zero fractional-`H_A` pathways (`H_A in {0.10, 0.12, 0.15}`), `log` converges on `3/3` cases versus `0/3` for `linear`; across the 14-species dual-track suite, it raises overall convergence from `83.12%` to **`91.96%`**.

![Phase 3 Scalability](../results/phase3/phase3_scalability.png)

---

## 2. Steady-State vs Dynamic Comparison (`pFBA`, `COBRA-k`, `FEC-MPC`)

Steady-state baselines (`COBRApy pFBA` and `COBRA-k` via `IPOPT 3.14.20` with `MUMPS`) are compared against closed-loop `FEC-MPC` (`ode_space="log"`) across `(O2, ATPM)` grids:

| Model | Jobs | Gen 2 Backend | Mean Biomass (`pFBA` / `LP` / `NLP`) | FEC Conv. |
|---|---:|---|---|---:|
| `iCH360` | 126 | `cobrak_native_nlp` (`126/126` `optimal_kappa_gamma`) | `0.5745` · `0.5725` · `0.3378` | **100.0%** |
| `e_coli_core` | 486 | `cobrak_native_nlp` (`486/486` `optimal_kappa_gamma`) | `0.5657` · `0.5644` · `0.5644` | **100.0%** |

- **`iCH360` (`phase3_cobrak_ich360.csv`)**: Reuses verified `126/126` `optimal_kappa_gamma` IPOPT steady states (`data/external/ich360_variability_dict.json`, enzyme pool `0.224 g/gDW`). Nonlinear `COBRA-k` NLP reduces mean steady-state biomass by `41.0%` relative to LP (paired NLP/LP ratio `0.5901 [0.5354, 0.6411]`, Wilcoxon `p = 5.90e-22`, `max(NLP - LP) = 8.7e-9`). Regenerated `FEC-MPC` (`ode_space="log"`) converges on **`100.0%`** of grid points (`95%` Wilson CI `[97.04%, 100.00%]`), with `3.25x` higher control effort under low O2 (`<=12` vs `>12`, Mann-Whitney U `p = 7.00e-6`).
- **`e_coli_core` (`phase3_cobrak_threeway.csv`)**: Upgraded in `v0.2.0` with precomputed `data/external/ecoli_core_drg0.json` (68/74 metabolic reactions, 91.9%) and `data/external/ecoli_core_variability_dict.json` (414 keys). All **`486/486`** rows now solve to genuine `optimal_kappa_gamma` (replacing the `v0.1.0-alpha` LP fallback), and `FEC-MPC` converges on **`100.0%`** of grid points (`[99.22%, 100.00%]`, `2.99x` low- vs high-O2 effort ratio, Mann-Whitney U `p = 1.13e-14`).

![COBRA-k iCH360 Comparison](../results/phase3/phase3_cobrak_ich360.png)

![COBRA-k e_coli_core Comparison](../results/phase3/phase3_cobrak_threeway.png)

---

## 3. Closed-Loop Sensitivity to Kinetic Parameter Sources

`phase3_fiveway_closedloop.csv` (`1,175` sweep jobs, **`100.0%` converged**) and `track2_fiveway_metrics.csv` (`350` Pareto jobs) evaluate `FEC-MPC` on `e_coli_core` and `iML1515` using `iCH360`-derived experimental $K_m$ values and NADH-patched CatPred / GotEnzymes2 alternatives, holding `u_max` fixed.

| Kinetics Source (`phase3_fiveway_closedloop`, pooled) | Jobs | Conv. | Median Control Effort `[95% Boot CI]` | Median ATP Undershoot |
|---|---:|---:|---:|---:|
| `ich360_exp_ref` (curated wet-lab, referenced $K_m$) | 25 | 100.0% | `0.2711 [0.0312, 0.5714]` | 0.2791 |
| `ich360_exp_all` (curated wet-lab, all $K_m$) | 25 | 100.0% | `0.2710 [0.0322, 0.5706]` | 0.2792 |
| `catpred_mean` (zero-shot AI mean, NADH-patched) | 25 | 100.0% | `0.2669 [0.0337, 0.5625]` | 0.2776 |
| `catpred_uq` (AI uncertainty ensemble, NADH-patched) | 1,050 | 100.0% | `0.3464 [0.3125, 0.3769]` | 0.2762 |
| `gotenzymes2` (precomputed database) | 25 | 100.0% | `0.1678 [0.0249, 0.4257]` | 0.2382 |
| `ideal_ha1` (topology baseline, $H_A = 1$) | 25 | 100.0% | `0.2076 [0.0244, 0.4612]` | 0.2407 |

Notes:
- **Statistical rigor ([STATISTICAL_ANALYSIS.md](STATISTICAL_ANALYSIS.md))**: Across matched converged pairs (`n = 25` pooled), `gotenzymes2` vs `ich360_exp_ref` yields an effort ratio of `0.619 [0.547, 0.923]` (Wilcoxon BH `q = 1.49e-7`, `r_rb = -1.000`). `catpred_mean` vs `ich360_exp_ref` yields `0.985 [0.981, 1.081]` pooled (`q = 0.0046`), stratifying to `-1.6%` on `e_coli_core` (`0.984 [0.981, 0.991]`, `q = 0.0001`) and `+13.1%` on `iML1515` (`1.131 [1.081, 1.169]`, `q = 0.0024`).
- **Biochemical data QA ([BIOCHEM_QA_AUDIT.md](BIOCHEM_QA_AUDIT.md))**: Both the `v0.1.0-alpha` `nadh_c` redox bug and Yeast9 `substrate_bare="s"` collapse were fixed in `track2/`, with inputs regenerated and CatPred NADH deltas (`7+7` Track 2 + `156+146` OpenBiGG) patched prior to the `v0.2.0` rerun.
- Joint $k_{\text{cat}}$ and proteome-allocation coupling is planned for future work.

![Five-Way Downstream Kinetics Pareto](../results/track2/track2_fiveway_pareto.png)

---

## 4. 14-Species Dual-Track Benchmark and *E. coli* Wet-Lab Anchoring

`phase3_cross_species_dual.csv` (`2,240` jobs across `14` BiGG species spanning Bacteria, Archaea, and Eukaryota, plus `28` dual-track SciML trajectories) compares `topology` ($H_A = 1$) against `gotenzymes2` kinetics paired with Park 2016 + Bennett 2009 metabolite concentrations (domain-median fallbacks: `ecoli = 0.188 mM`, `yeast = 0.277 mM`, `mammalian = 0.307 mM`).

- **Convergence rates**: Overall dual-track convergence rose from `83.12%` (`v0.1.0-alpha`) to **`91.96%`** (`2,060/2,240`, 95% Wilson CI `[90.77%, 93.02%]`). Twelve of 14 models converge at `98.1%–100.0%` (`e_coli_core` `100.0%`, `iYO844` `100.0%`, `iIT341` `98.1%`, plus 9 other models at `100.0%`), whereas `iNF517` reaches `86.9%` and `iSB619` reaches `2.5%` (where larger shocks, `shock_frac >= 0.08`, physically deplete `f6p_c` in finite time under constant-drain `Sw @ w`).
- **GotEnzymes2 vs topology effort ratio**: Over matched converged pairs ([STATISTICAL_ANALYSIS.md](STATISTICAL_ANALYSIS.md)), ratios are `0.495 [0.372, 0.684]` for `iMM904` and `0.711 [0.580, 0.872]` for `iAB_RBC_283`, while bacterial models span `0.595–1.095` (`iNF517` `0.595`, `iNJ661` `0.848`, `iHN637` `0.876`, `e_coli_core` `0.903`, `iIT341` `0.931`, `iML1515` `1.008`, `iYO844` `1.025`, `STM_v1_0` `1.044`, `iJN1463` `1.094`, `iYL1228` `1.095`). A species-level Eukaryota vs Bacteria Mann-Whitney U test gives `p = 0.0606` (`n_Euk = 2`, underpowered), so domain-level separation remains tentative.
- ***E. coli* wet-lab anchoring (`exp_validation_anchoring.png`)**: Experimental anchoring currently covers *E. coli* only (a curated multi-species validation blueprint for *S. cerevisiae*, *B. subtilis*, *P. putida*, and human RBC is provided in [LITERATURE_AND_BENCHMARK_GROUNDING.md](LITERATURE_AND_BENCHMARK_GROUNDING.md)):
  - **Ishii 2007** ($D = 0.2\text{ h}^{-1}$, $n = 33$ matched fluxes): `iCH360` Pearson $r = 0.990$ (Spearman $\rho = 0.916$, MAE `6.43%`); `e_coli_core` $r = 0.988$ ($\rho = 0.892$, MAE `7.38%`).
  - **Yao 2011** chemostat ($D = 0.2\text{--}0.7\text{ h}^{-1}$): `pFBA` growth rate $\mu$ vs $D$ achieves $r = 0.999$ ($\rho = 1.0$); acetate overflow $q_{\text{ac}}$ achieves $r = 0.862$ ($\rho = 1.0$); FEC control effort decreases monotonically with $q_{\text{ac}}$ ($\rho = -1.0$).
  - **Millard 2021** acetate switch (`1 / 10 / 30 mM`): reproduces overflow secretion, switch threshold, and co-consumption regimes.
  - **Phase 2 $O_2$ Atlas**: `640` converged runs; low-oxygen conditions (`O2 = 4`) require `4.72x` higher median control effort than aerobic conditions (`O2 = 22`).

![Cross-Species Dual-Track Benchmark](../results/phase3/phase3_cross_species_dual.png)

![Experimental Validation Anchoring](../results/phase3/exp_validation_anchoring.png)

---

## References

All identifiers below are verified against PubMed, Europe PMC, and OpenAlex; see [LITERATURE_AND_BENCHMARK_GROUNDING.md](LITERATURE_AND_BENCHMARK_GROUNDING.md) for full bibliography and 2023–2026 positioning.

- Xiao, F., Li, J. S., & Doyle, J. C. (2023). *Flux exponent control predicts metabolic dynamics from network structure*. 2023 American Control Conference (ACC), pp. 1189–1194. DOI: `10.23919/ACC55779.2023.10156281`.
- Ebrahim, A., Lerman, J. A., Palsson, B. Ø., & Hyduke, D. R. (2013). *COBRApy: COnstraints-Based Reconstruction and Analysis for Python*. BMC Systems Biology, 7:74. DOI: `10.1186/1752-0509-7-74` | PMID: `23927696`.
- Bekiaris, P. S., & Klamt, S. (2026). *COBRA-k: A powerful framework bridging constraint-based and kinetic metabolic modeling*. Science Advances, 12(4):eaeb3022. DOI: `10.1126/sciadv.aeb3022` | PMID: `41564185`.
- Corrao, M., He, H., Liebermeister, W., Noor, E., & Bar-Even, A. (2025). *A compact model of Escherichia coli core and biosynthetic metabolism*. PLOS Computational Biology, 21(10):e1013564. DOI: `10.1371/journal.pcbi.1013564` | PMID: `41082574`.
- Boorla, V. S., & Maranas, C. D. (2025). *CatPred: a comprehensive framework for deep learning in vitro enzyme kinetic parameters*. Nature Communications, 16(1):2072. DOI: `10.1038/s41467-025-57215-9` | PMID: `40021618`.
- Lyu, B., Wu, K., Huang, Y., Anton, M., Li, X., Viknander, S., et al. (2026). *GotEnzymes2: expanding coverage of enzyme kinetics and thermal properties*. Nucleic Acids Research, 54(D1):D583–D592. DOI: `10.1093/nar/gkaf1053` | PMID: `41171142`.
- Park, J. O., Rubin, S. A., Xu, Y.-F., Amador-Noguez, D., Fan, J., Shlomi, T., & Rabinowitz, J. D. (2016). *Metabolite concentrations, fluxes and free energies imply efficient enzyme usage*. Nature Chemical Biology, 12(7):482–489. DOI: `10.1038/nchembio.2077` | PMID: `27159581`.
- Bennett, B. D., Kimball, E. H., Gao, M., Osterhout, R., Van Dien, S. J., & Rabinowitz, J. D. (2009). *Absolute metabolite concentrations and implied enzyme active site occupancy in Escherichia coli*. Nature Chemical Biology, 5(8):593–599. DOI: `10.1038/nchembio.186` | PMID: `19561621`.
- Ishii, N., Nakahigashi, K., Baba, T., Robert, M., Soga, T., et al. (2007). *Multiple high-throughput analyses monitor the response of E. coli to perturbations*. Science, 316(5824):593–597. DOI: `10.1126/science.1132067` | PMID: `17379776`.
- Yao, R., Hirose, Y., Sarkar, D., Nakahigashi, K., Ye, Q., & Shimizu, K. (2011). *Catabolic regulation analysis of Escherichia coli and its crp, mlc, mgsA, pgi and ptsG mutants*. Microbial Cell Factories, 10:67. DOI: `10.1186/1475-2859-10-67` | PMID: `21831320`.
- Millard, P., Enjalbert, B., Uttenweiler-Joseph, S., Portais, J.-C., & Létisse, F. (2021). *Control and regulation of acetate overflow in Escherichia coli*. eLife, 10:e63661. DOI: `10.7554/eLife.63661` | PMID: `33720011`.
