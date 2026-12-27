# OpenFEC-Bench

> 🚧 **v0.1.0-alpha — First Public Release (Under Active Development & Validation) / 第一版（开发与验证中）**  
> This is the **first version (`v0.1`)** of OpenFEC-Bench. It is **still under active development and ongoing validation**: APIs, dataset schemas, kinetic/thermodynamic configurations, and benchmark findings may evolve as additional checks and external validations are completed. Feedback and issue reports are warmly welcome.  
> 本仓库目前为 **第一版（v0.1）**，仍处于**积极开发与持续验证中**；接口、数据 schema、动力学/热力学设置与基准结论可能会在后续验证中迭代调整。

**OpenFEC-Bench** is a lightweight, open-source benchmark extending **Flux Exponent Control (FEC)** (Fangzhou Xiao, Jing Shuang (Lisa) Li & John C. Doyle, *ACC* 2023) from toy glycolysis to real **`COBRApy`/BiGG genome-scale metabolic models (GEMs)**, integrating:
- Automated `COBRApy`/BiGG-to-FEC compilation with **sparse implicit-Euler `OSQP` MPC** scaling up to **1,026 active reactions**;
- A **three-generation steady-state vs dynamic comparison** (`COBRApy pFBA` vs true nonlinear **`COBRA-k` `IPOPT` NLP+Thermodynamics** vs **`FEC-MPC`**);
- **Downstream closed-loop validation** of AI-predicted vs experimental enzyme kinetics (`Ideal HA=1` vs `iCH360 Exp` vs `CatPred ± UQ` vs `GotEnzymes2` vs `MC Ensemble`);
- A **14-species, 3-domain (Bacteria / Archaea / Eukaryota) dual-track benchmark** (`56,719` total runs + `42` SciML trajectories) anchored against classical *E. coli* wet-lab datasets.

---

## Four Core Research Pillars (v0.1 Results)

### 1. Automated BiGG-to-FEC Compiler & Sparse Implicit-Euler Scaling
To address the open scalability problem noted in Xiao, Li & Doyle (*ACC* 2023, Sec. IV), OpenFEC-Bench replaces dense Van Loan matrix-exponential discretization with a **sparse implicit-Euler `OSQP` MPC** formulation (`openfec/core.py`).
- Empirically reduces step-time scaling from $O(n_v^{2.52})$ (Van Loan) to **$O(n_v^{0.77})$** (Implicit Euler).
- On `iIT341` ($n_x=280, n_v=289$), step time drops **21.6×** (`1,518.1 ms` → `70.3 ms`) and peak RAM drops **10.9×** (`119.5 MB` → `11.0 MB`).
- Scales cleanly to **`iJN1463_rich`** ($n_x=730, n_v=1,026, n_z^{\text{QP}}=8,188$) at **`116.27 ms/step`** and `38.17 MB` peak RAM.

![Phase 3 Scalability](results/phase3/phase3_scalability.png)

### 2. Three-Generation Comparison: `pFBA` vs True Nonlinear `COBRA-k` (`IPOPT`) vs `FEC-MPC`
Using `klamt-lab/COBRA-k` (*Science Advances* 2026) with its official precomputed `iCH360` variability bounds (`data/external/ich360_variability_dict.json`) and `IPOPT 3.14.20 (MUMPS)` under the canonical single enzyme pool (`0.224 g/gDW`):
- **`iCH360` (`phase3_cobrak_ich360`, 126/126 = 100% `optimal_kappa_gamma`)**: enables both enzyme saturation ($\kappa$) and thermodynamic driving-force ($\gamma$) constraints simultaneously.
  - Mean / max steady-state biomass: **`pFBA = 0.5745 / 0.8380`**, **`COBRA-k LP = 0.5725 / 0.8351`**, and **true nonlinear `COBRA-k NLP = 0.3378 / 0.6848`** (**−41.0%** mean growth vs LP, sharp phase transition near `O2 ≈ 13 mmol/gDW/h`, `max(NLP - LP) = 8.7e-9`).
  - `FEC-MPC` achieves **92.86%** convergence and exposes dynamic ATP collapse boundaries **inside** the steady-state feasible region (`O2 ≤ 10, ATPM ≥ 1.2`).
- **`e_coli_core` (`phase3_cobrak_threeway`, 486 jobs)**: `486/486` `cobrak_native_lp` fallback points (`pFBA`/`LP` mean/max `0.5657 / 0.8614`, **`95.68%`** FEC convergence) since no precomputed variability bounds or `dG0` table exist for `e_coli_core`.

| Model | Jobs | Gen 2 Backend | Mean / Max Biomass (`pFBA` / `LP` / `NLP`) | FEC Conv. |
|---|---:|---|---|---:|
| `iCH360` | 126 | `cobrak_native_nlp` (`126/126` `optimal_kappa_gamma`) | `0.5745/0.8380` · `0.5725/0.8351` · **`0.3378/0.6848`** | 92.86% |
| `e_coli_core` | 486 | `cobrak_native_lp` (`486/486` fallback) | `0.5657/0.8614` · `0.5657/0.8614` · *(LP fallback)* | 95.68% |

![COBRA-k iCH360 Three-Generation Comparison](results/phase3/phase3_cobrak_ich360.png)

![COBRA-k e_coli_core Three-Generation Comparison](results/phase3/phase3_cobrak_threeway.png)

### 3. Downstream Whole-Cell Closed-Loop Validation of AI vs Experimental Kinetics
Rather than publishing another static enzyme-parameter leaderboard (already well covered by `GotEnzymes2`, `CatPred-DB`, `openKinetics`, `KinBench`, `kinGEMs`), OpenFEC-Bench tests how upstream $K_m$ / $k_{\text{cat}}$ sources propagate into **closed-loop dynamic ATP regulation** (`u_max` held fixed, decoupling $K_m$ elasticity only; `1,175` sweep jobs + `350` Pareto jobs):

| Kinetics Source (`phase3_fiveway_closedloop`) | Jobs | Conv. | Median Control Effort | Median ATP Undershoot |
|---|---:|---:|---:|---:|
| `ich360_exp_ref` (curated wet-lab, referenced $K_m$) | 25 | 92.0% | **0.3245** | **0.2825** |
| `ich360_exp_all` (curated wet-lab, all $K_m$) | 25 | 92.0% | **0.3241** | **0.2825** |
| `catpred_mean` (zero-shot AI mean) | 25 | 92.0% | **0.3203** (−1.3% vs exp) | **0.2809** |
| `catpred_uq` (AI uncertainty ensemble) | 1,050 | 94.3% | 0.3836 | 0.2820 |
| `gotenzymes2` (bulk precomputed database) | 25 | 100.0% | **0.1481** (−54.4% vs exp) | **0.2396** |
| `ideal_ha1` (topology baseline, $H_A=1$) | 25 | 100.0% | 0.1889 | 0.2424 |

- **Key v0.1 observation**: `CatPred Mean` closely reproduces curated `iCH360` wet-lab closed-loop dynamics (within **1.3%** in median control effort), whereas `GotEnzymes2` systematically overestimates key central-carbon $K_m$ values (underestimating saturation and control effort by **~54%**, appearing more optimistic than `Ideal HA=1`). The `Phase 2` Monte Carlo ensemble conservatively envelopes all trajectories.

![Five-Way Downstream Kinetics Pareto](results/track2/track2_fiveway_pareto.png)

### 4. Cross-Domain 14-Species Dual-Track Benchmark & Wet-Lab Anchoring
Across **14 BiGG species** spanning Bacteria, Archaea, and Eukaryota (`phase3_cross_species_dual`, 2,240 jobs, `83.13%` converged + `28` dual-track SciML trajectories), using **Park 2016 + Bennett 2009** curated metabolite concentrations with dynamically computed domain-median fallbacks (`ecoli=0.188`, `yeast=0.277`, `mammalian=0.307 mM`):
- **Cross-domain separation**: Yeast (`iMM904`, effort ratio `~0.47`) and human erythrocyte (`iAB_RBC_283`, effort ratio `~0.68`, mean MM elasticity `~0.54`) clearly separate from bacterial networks when transitioning from `topology` ($H_A=1$) to `GotEnzymes2` kinetics.
- **Classical wet-lab anchoring (`exp_validation_anchoring.png`)**:
  - **Ishii 2007** ($D=0.2\text{ h}^{-1}$, $n=33$ matched fluxes): `iCH360` `r=0.990` ($\rho=0.916$, MAE `6.43%`); `e_coli_core` `r=0.988` ($\rho=0.892$, MAE `7.38%`).
  - **Yao 2011** chemostat ($D=0.2\text{–}0.7\text{ h}^{-1}$): `pFBA` $\mu$ vs $D$ `r=0.999` ($\rho=1.0$); acetate overflow $q_{\text{ac}}$ `r=0.862` ($\rho=1.0$); FEC control effort decreases monotonically with $q_{\text{ac}}$ ($\rho=-1.0$).
  - **Millard 2021** acetate switch (`1 / 10 / 30 mM`): captures overflow secretion $\to$ threshold switch $\to$ co-consumption regimes.
  - **Phase 2 O2 Atlas**: `640` converged runs; low-oxygen (`O2=4`) requires **4.72×** higher median control effort than aerobic (`O2=22`).

![Cross-Species Dual-Track Benchmark](results/phase3/phase3_cross_species_dual.png)

![Experimental Validation Anchoring](results/phase3/exp_validation_anchoring.png)

---

## Known Limitations & Ongoing Validation (v0.1)

Because this is the **first release (`v0.1`) under active development**, please note the following current limitations:
- **`iSB619` GotEnzymes2 stiffness**: Fractional elasticities ($H_A < 1$) on `iSB619` cause extreme stiff singularities when metabolites approach `0+`. Our `_IntegrationAbort` guard in `openfec/core.py` cleanly catches these (`iSB619` converged rate `0.006` in dual-track vs `1.000` on `iML1515`, `iJN1463`, `iMM904`, `iHN637`, `iNJ661`, `iYL1228`).
- **`e_coli_core` COBRA-k NLP fallback**: Without official precomputed variability bounds or `dG0` analogous to `iCH360`, all `486/486` `e_coli_core` points cleanly fall back from `cobrak_native_nlp` to `cobrak_native_lp`.
- **Single-parameter $K_m$ decoupling**: Five-way closed-loop comparisons currently vary $K_m$ elasticity while holding $u_{\max}$ fixed; joint $k_{\text{cat}}$ + proteome-allocation coupling is planned for future versions.
- **No external upload yet**: The Hugging Face dataset release is currently staged locally via `scripts/pack_hf_release.py` (see `results/phase3/dataset_card_OpenFEC_Bench.md`).

---

## Quick Start

```bash
pip install -r requirements.txt

# Run unit tests (46 tests; 2 optional smoke checks skipped when smoke dirs are absent)
python -m unittest discover -s tests -v

# Phase 0 prototype verification
python run_phase0_demo.py

# Stage the single-flagship OpenFEC-Bench v0.1 dataset package locally (outputs to hf_release/)
python scripts/pack_hf_release.py
```

---

## Repository Layout

```text
openfec/         Core FEC-MPC engine, COBRApy adapter, COBRA-k bridge, external data loaders, plotting
scripts/         External benchmark fetchers, curated table builders, exp validation, HF release packer
track2/          GPR/UniProt/PubChem mapping and zero-leakage evaluation helpers (appendix/calibration)
notebooks/       Colab Pro GPU notebooks for CatPred inference
data/external/   Curated iCH360, Park 2016 + Bennett 2009 concentrations, GotEnzymes2 BiGG tables
results/         Committed Phase 0–3 & Stage 2 CSVs, JSON summaries, SciML NPZs, and PNG figures
docs/            Draft community discussions
tests/           46 unit tests covering adapter, COBRA-k bridge, external data, and dual-track pipelines
```

---

## References

- **Xiao, F., Li, J. S., & Doyle, J. C.** (2023). *Flux exponent control predicts metabolic dynamics from network structure*. ACC 2023 (`chemaoxfz/FEC-ACC-202303`).
- **Ebrahim, A., et al.** (2013). *COBRApy: COnstraints-Based Reconstruction and Analysis for Python*. BMC Systems Biology.
- **Klamt Lab** (2026). *COBRA-k: Unified constraint-based kinetic and thermodynamic modeling*. Science Advances (`klamt-lab/COBRA-k`).
- **Corrao, M., et al.** (2024). *iCH360: A streamlined, high-fidelity core metabolic model of E. coli*.
- **Boorla, V. S., & Maranas, C. D.** (2025). *CatPred: A comprehensive framework for deep learning in vitro enzyme kinetic parameters*. Nature Communications (`maranasgroup/CatPred`).
- **Li Lab / Tsinghua** (2026). *GotEnzymes2: Precomputed enzyme kinetic parameters across the tree of life*. Nucleic Acids Research.
- **Park, J. O., et al.** (2016). *Metabolite concentrations, fluxes and free energies imply efficient enzyme usage*. Nature Chemical Biology.
- **Bennett, B. D., et al.** (2009). *Absolute metabolite concentrations and implied enzyme active site occupancy in Escherichia coli*. Nature Chemical Biology.
- **Ishii, N., et al.** (2007). *Multiple high-throughput analyses monitor the response of E. coli to perturbations*. Science.
- **Yao, R., et al.** (2011). *Effects of growth rate on metabolism of E. coli BW25113*.
- **Millard, P., et al.** (2021). *Control and regulation of acetate overflow in Escherichia coli*. eLife.

---

## License

**All Rights Reserved** — Non-Commercial Academic Viewing & Evaluation Only (see [LICENSE](LICENSE)). This first release (`v0.1.0-alpha`) does not grant commercial, redistribution, or derivative rights without prior written permission; a more permissive license may be adopted in future releases. See individual upstream repositories (`FEC-ACC-202303`, `COBRA-k`, `CatPred`, `GotEnzymes2`, BiGG Models) for their respective dataset and model licenses.
