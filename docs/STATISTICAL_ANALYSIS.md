# OpenFEC-Bench Statistical Rigor Analysis (`results/phase3/`)

**Language / 语言**: **English** | [简体中文](STATISTICAL_ANALYSIS.zh-CN.md)

> **Methodology**: Computed deterministically (`seed=42`, `n_boot=10,000`, Wilson 95% CIs, paired Wilcoxon signed-rank / Mann-Whitney U tests, Cliff's delta / rank-biserial effect sizes, and Benjamini-Hochberg FDR correction) over the regenerated `v0.2.0` CSVs in `results/phase3/` (`ode_space='log'`, fixed `-diag(bc)` Jacobian and MPC horizon indexing, NADH-patched CatPred inputs, and genuine `e_coli_core` IPOPT NLP).

## 1. Benchmark Run Inventory & Overlap Audit

- Unique Phase 3 sweep rows: **53,627** (`phase3_scalability.csv` adds 20 timing rows separately).
- Track 2 five-way Pareto rows: **350**; total unique benchmark runs: **53,977**.
- Overlap audit: phase3_cobrak_threeway.csv (486 rows) appears in both phase3_summary.json and phase3_stage2_summary.json; summing those two JSON totals double-counts 486 rows.

## 2. Five-Way Kinetics Sensitivity (`phase3_fiveway_closedloop.csv`, n=1,175)

Because `phase3_fiveway_closedloop.csv` pools two networks whose control efforts differ by ~30x (`e_coli_core`: n=15/det, 750 UQ; `iML1515`: n=10/det, 300 UQ), both **pooled** and **model-stratified** results are reported below (converged runs only; all-row statistics are included in `results/phase3/statistical_rigor_summary.json`). Deterministic comparisons use **matched converged pairs** across identical `(model, R_scale)` grids.

### 2.1 Stratum: `pooled` (Converged Only)

| Source | n (conv/tot) | Conv. Rate [95% Wilson CI] | Median Effort [95% Boot CI] | Median ATP Undershoot [95% Boot CI] |
|---|---:|---:|---:|---:|
| `ich360_exp_ref` | 25/25 | 100.0% [86.7%, 100.0%] | 0.2711 [0.0312, 0.5714] | 0.2791 [0.2114, 0.2791] |
| `ich360_exp_all` | 25/25 | 100.0% [86.7%, 100.0%] | 0.2710 [0.0322, 0.5706] | 0.2792 [0.2219, 0.2792] |
| `catpred_mean` | 25/25 | 100.0% [86.7%, 100.0%] | 0.2669 [0.0337, 0.5625] | 0.2776 [0.2323, 0.2776] |
| `catpred_uq` | 1050/1050 | 100.0% [99.6%, 100.0%] | 0.3464 [0.3125, 0.3769] | 0.2762 [0.2750, 0.2765] |
| `gotenzymes2` | 25/25 | 100.0% [86.7%, 100.0%] | 0.1678 [0.0249, 0.4257] | 0.2382 [0.1410, 0.2382] |
| `ideal_ha1` | 25/25 | 100.0% [86.7%, 100.0%] | 0.2076 [0.0244, 0.4612] | 0.2407 [0.1363, 0.2407] |

| Comparison vs `ich360_exp_ref` | Test | Effort Ratio [95% Boot CI] | Effort p (BH q) | Effect Size (r_rb / delta) | FDR<0.05 |
|---|---|---:|---:|---:|:---:|
| `ich360_exp_all` | wilcoxon_signed_rank | 1.000 [0.998, 1.032] | 0.7915 (0.7915) | -0.065 | No |
| `catpred_mean` | wilcoxon_signed_rank | 0.985 [0.981, 1.081] | 0.0028 (0.0046) | -0.662 | Yes |
| `catpred_uq` | mann_whitney_u | 1.278 [0.626, 10.757] | 0.3734 (0.4668) | 0.104 | No |
| `gotenzymes2` | wilcoxon_signed_rank | 0.619 [0.547, 0.923] | 5.96e-08 (1.49e-07) | -1.000 | Yes |
| `ideal_ha1` | wilcoxon_signed_rank | 0.766 [0.709, 0.859] | 5.96e-08 (1.49e-07) | -1.000 | Yes |

### 2.2 Stratum: `e_coli_core` (Converged Only)

| Source | n (conv/tot) | Conv. Rate [95% Wilson CI] | Median Effort [95% Boot CI] | Median ATP Undershoot [95% Boot CI] |
|---|---:|---:|---:|---:|
| `ich360_exp_ref` | 15/15 | 100.0% [79.6%, 100.0%] | 0.5714 [0.3631, 0.9506] | 0.2791 [0.2791, 0.3069] |
| `ich360_exp_all` | 15/15 | 100.0% [79.6%, 100.0%] | 0.5706 [0.3627, 0.9499] | 0.2792 [0.2792, 0.3061] |
| `catpred_mean` | 15/15 | 100.0% [79.6%, 100.0%] | 0.5625 [0.3565, 0.9419] | 0.2776 [0.2776, 0.3051] |
| `catpred_uq` | 750/750 | 100.0% [99.5%, 100.0%] | 0.5544 [0.4927, 0.5747] | 0.2787 [0.2784, 0.2788] |
| `gotenzymes2` | 15/15 | 100.0% [79.6%, 100.0%] | 0.4257 [0.2428, 0.8343] | 0.2382 [0.2382, 0.2650] |
| `ideal_ha1` | 15/15 | 100.0% [79.6%, 100.0%] | 0.4612 [0.2813, 0.8586] | 0.2407 [0.2407, 0.2621] |

| Comparison vs `ich360_exp_ref` | Test | Effort Ratio [95% Boot CI] | Effort p (BH q) | Effect Size (r_rb / delta) | FDR<0.05 |
|---|---|---:|---:|---:|:---:|
| `ich360_exp_all` | wilcoxon_signed_rank | 0.999 [0.998, 0.999] | 0.0012 (0.0014) | -0.883 | Yes |
| `catpred_mean` | wilcoxon_signed_rank | 0.984 [0.981, 0.991] | 6.10e-05 (0.0001) | -1.000 | Yes |
| `catpred_uq` | mann_whitney_u | 0.970 [0.591, 1.585] | 0.7424 (0.7424) | -0.050 | No |
| `gotenzymes2` | wilcoxon_signed_rank | 0.745 [0.646, 0.878] | 6.10e-05 (0.0001) | -1.000 | Yes |
| `ideal_ha1` | wilcoxon_signed_rank | 0.807 [0.772, 0.903] | 6.10e-05 (0.0001) | -1.000 | Yes |

### 2.3 Stratum: `iML1515` (Converged Only)

| Source | n (conv/tot) | Conv. Rate [95% Wilson CI] | Median Effort [95% Boot CI] | Median ATP Undershoot [95% Boot CI] |
|---|---:|---:|---:|---:|
| `ich360_exp_ref` | 10/10 | 100.0% [72.2%, 100.0%] | 0.0204 [0.0109, 0.0312] | 0.2114 [0.2114, 0.2114] |
| `ich360_exp_all` | 10/10 | 100.0% [72.2%, 100.0%] | 0.0215 [0.0117, 0.0322] | 0.2219 [0.2219, 0.2219] |
| `catpred_mean` | 10/10 | 100.0% [72.2%, 100.0%] | 0.0231 [0.0128, 0.0337] | 0.2323 [0.2323, 0.2323] |
| `catpred_uq` | 300/300 | 100.0% [98.7%, 100.0%] | 0.0218 [0.0204, 0.0252] | 0.2294 [0.2289, 0.2301] |
| `gotenzymes2` | 10/10 | 100.0% [72.2%, 100.0%] | 0.0143 [0.0069, 0.0249] | 0.1410 [0.1410, 0.1410] |
| `ideal_ha1` | 10/10 | 100.0% [72.2%, 100.0%] | 0.0146 [0.0074, 0.0244] | 0.1363 [0.1363, 0.1363] |

| Comparison vs `ich360_exp_ref` | Test | Effort Ratio [95% Boot CI] | Effort p (BH q) | Effect Size (r_rb / delta) | FDR<0.05 |
|---|---|---:|---:|---:|:---:|
| `ich360_exp_all` | wilcoxon_signed_rank | 1.054 [1.032, 1.067] | 0.0020 (0.0024) | 1.000 | Yes |
| `catpred_mean` | wilcoxon_signed_rank | 1.131 [1.081, 1.169] | 0.0020 (0.0024) | 1.000 | Yes |
| `catpred_uq` | mann_whitney_u | 1.068 [0.672, 2.205] | 0.6043 (0.6043) | 0.097 | No |
| `gotenzymes2` | wilcoxon_signed_rank | 0.700 [0.636, 0.810] | 0.0020 (0.0024) | -1.000 | Yes |
| `ideal_ha1` | wilcoxon_signed_rank | 0.714 [0.673, 0.789] | 0.0020 (0.0024) | -1.000 | Yes |

## 3. 14-Species Dual-Track Benchmark (`phase3_cross_species_dual.csv`, n=2,240)

- Overall convergence: **91.96%** (2060/2240, 95% Wilson CI [90.77%, 93.02%]).
- Eukaryota vs Bacteria species-level effort-ratio Mann-Whitney U (`n_Euk=2`, `n_Bact=10` testable; `iSB619` excluded with 0 converged pairs): `p = 0.0606`, Cliff's delta = `-0.900`. Although the two eukaryotic GEMs (`iMM904` 0.495, `iAB_RBC_283` 0.711) lie at the lower tail, the test is underpowered (`n_Euk=2`) and bacterial ratios span both `< 1` and `> 1` (`0.595`–`1.095`), so domain-level generalization remains tentative.

| Model | Domain | Conv. [95% Wilson CI] | Paired n | Effort Ratio (GE2/Top) [95% Boot CI] | Wilcoxon p (BH q) | r_rb | FDR<0.05 |
|---|---|---:|---:|---:|---:|---:|:---:|
| `STM_v1_0` | Bacteria | 100.0% [97.7%, 100.0%] | 80 | 1.044 [1.018, 1.125] | 4.90e-13 (7.96e-13) | 0.930 | Yes |
| `e_coli_core` | Bacteria | 100.0% [97.7%, 100.0%] | 80 | 0.903 [0.837, 0.972] | 7.71e-09 (1.11e-08) | -0.743 | Yes |
| `iAB_RBC_283` | Eukaryota | 100.0% [97.7%, 100.0%] | 80 | 0.711 [0.580, 0.872] | 7.85e-15 (1.46e-14) | -1.000 | Yes |
| `iAF692` | Archaea | 100.0% [97.7%, 100.0%] | 80 | 1.096 [1.025, 1.170] | 7.85e-15 (1.46e-14) | 1.000 | Yes |
| `iHN637` | Bacteria | 100.0% [97.7%, 100.0%] | 80 | 0.876 [0.806, 0.959] | 7.85e-15 (1.46e-14) | -1.000 | Yes |
| `iIT341` | Bacteria | 98.1% [94.6%, 99.4%] | 77 | 0.931 [0.558, 1.428] | 0.0933 (0.0933) | 0.220 | No |
| `iJN1463` | Bacteria | 100.0% [97.7%, 100.0%] | 80 | 1.094 [1.066, 1.136] | 7.85e-15 (1.46e-14) | 1.000 | Yes |
| `iML1515` | Bacteria | 100.0% [97.7%, 100.0%] | 80 | 1.008 [0.957, 1.047] | 6.53e-06 (7.72e-06) | 0.580 | Yes |
| `iMM904` | Eukaryota | 100.0% [97.7%, 100.0%] | 80 | 0.495 [0.372, 0.684] | 7.85e-15 (1.46e-14) | -1.000 | Yes |
| `iNF517` | Bacteria | 86.9% [80.8%, 91.3%] | 68 | 0.595 [0.547, 0.945] | 1.02e-06 (1.32e-06) | -0.682 | Yes |
| `iNJ661` | Bacteria | 100.0% [97.7%, 100.0%] | 80 | 0.848 [0.826, 1.050] | 0.0018 (0.0020) | -0.401 | Yes |
| `iSB619` | Bacteria | 2.5% [1.0%, 6.3%] | 0 | N/A [N/A, N/A] | N/A (N/A) | N/A | No |
| `iYL1228` | Bacteria | 100.0% [97.7%, 100.0%] | 80 | 1.095 [1.067, 1.113] | 7.85e-15 (1.46e-14) | 1.000 | Yes |
| `iYO844` | Bacteria | 100.0% [97.7%, 100.0%] | 80 | 1.025 [1.011, 1.058] | 7.85e-15 (1.46e-14) | 1.000 | Yes |

## 4. Steady-State vs Dynamic Comparison (`COBRA-k` and `FEC-MPC`)

- **`iCH360` (`phase3_cobrak_ich360.csv`, n=126)**: `126/126` `optimal_kappa_gamma`. NLP/LP mean biomass ratio = **0.5901** (95% paired bootstrap CI [0.5354, 0.6411], change **-40.99%**; Wilcoxon `p = 5.90e-22`, `r_rb = -0.989`). FEC convergence = **100.00%** (95% Wilson CI [97.04%, 100.00%]). Low vs high O2 (`<=12` vs `>12`) FEC effort ratio = **3.25x** (MWU `p = 7.00e-06`, Cliff's delta = `0.464`).
- **`e_coli_core` (`phase3_cobrak_threeway.csv`, n=486)**: `486/486` `optimal_kappa_gamma` (`0/486` LP fallback; `max|LP - pFBA| = 1.69e-02`). FEC convergence = **100.00%** (95% Wilson CI [99.22%, 100.00%]). Low vs high O2 FEC effort ratio = **2.99x** (MWU `p = 1.13e-14`, Cliff's delta = `0.405`).

## 5. Scalability Power-Law Sensitivity (`phase3_scalability.csv`, n=20)

| Method | Subset (vs `nv`) | n | Exponent `b` | R^2 | 95% Student-t CI | 95% Boot CI | LOO Range |
|---|---|---:|---:|---:|---|---|---|
| `implicit_euler` | `all_rows` | 16 | 0.801 | 0.731 | [0.52, 1.08] | [0.62, 0.94] | [0.77, 0.82] |
| `implicit_euler` | `converged_only` | 14 | 0.803 | 0.797 | [0.55, 1.06] | [0.61, 0.95] | [0.77, 0.83] |
| `implicit_euler` | `converged_standard_medium` | 8 | 1.199 | 0.976 | [1.01, 1.39] | [1.08, 1.37] | [1.16, 1.25] |
| `implicit_euler` | `converged_rich_medium` | 6 | 1.857 | 0.988 | [1.57, 2.14] | [1.57, 2.31] | [1.80, 1.90] |
| `van_loan` | `all_rows` | 4 | 1.930 | 0.795 | [-1.05, 4.91] | [0.45, 144.22] | [1.24, 2.58] |
| `van_loan` | `converged_only` | 3 | 2.580 | 0.985 | [-1.52, 6.68] | [0.45, 2.84] | [0.45, 2.84] |
| `van_loan` | `converged_standard_medium` | 3 | 2.580 | 0.985 | [-1.52, 6.68] | [0.45, 2.84] | [0.45, 2.84] |

Note: Rich-medium models (`nv >= 485`) use a shorter MPC horizon (`N = 3`, `dt = 0.1`, `T = 0.3`) than standard-medium models (`N = 5`, `dt = 0.05`, `T = 0.25`), which confounds `avg_step_ms` vs `nv`. Fitting against the QP decision dimension `nz_qp` resolves this confounding (`R^2 = 0.946` on converged `implicit_euler`, `b = 1.034`, near-linear `O(nz_qp)` scaling):

| Metric | Method | Subset | n | Exponent `b` | R^2 | 95% Student-t CI | LOO Range |
|---|---|---|---:|---:|---:|---|---|
| avg_step_ms vs nz_qp | `implicit_euler` | `all_rows` | 16 | 0.998 | 0.834 | [0.74, 1.25] | [0.98, 1.04] |
| avg_step_ms vs nz_qp | `implicit_euler` | `converged_only` | 14 | 1.034 | 0.946 | [0.88, 1.19] | [1.01, 1.07] |
| avg_step_ms vs nz_qp | `implicit_euler` | `converged_standard_medium` | 8 | 1.119 | 0.983 | [0.97, 1.27] | [1.09, 1.16] |
| avg_step_ms vs nz_qp | `van_loan` | `all_rows` | 4 | 1.792 | 0.798 | [-0.95, 4.54] | [1.15, 2.40] |
| avg_step_ms vs nz_qp | `van_loan` | `converged_only` | 3 | 2.403 | 0.991 | [-0.47, 5.28] | [0.53, 2.57] |
| avg_step_ms vs nz_qp | `van_loan` | `converged_standard_medium` | 3 | 2.403 | 0.991 | [-0.47, 5.28] | [0.53, 2.57] |
| peak_ram_mb vs nv | `implicit_euler` | `all_rows` | 16 | 1.057 | 0.913 | [0.87, 1.24] | [1.02, 1.08] |
| peak_ram_mb vs nv | `implicit_euler` | `converged_only` | 14 | 1.053 | 0.929 | [0.87, 1.24] | [1.03, 1.07] |
| peak_ram_mb vs nv | `implicit_euler` | `converged_standard_medium` | 8 | 1.331 | 0.988 | [1.18, 1.48] | [1.30, 1.37] |
| peak_ram_mb vs nv | `van_loan` | `all_rows` | 4 | 2.114 | 0.993 | [1.59, 2.64] | [2.02, 2.27] |
| peak_ram_mb vs nv | `van_loan` | `converged_only` | 3 | 2.101 | 0.990 | [-0.53, 4.73] | [0.73, 2.27] |
| peak_ram_mb vs nv | `van_loan` | `converged_standard_medium` | 3 | 2.101 | 0.990 | [-0.53, 4.73] | [0.73, 2.27] |
