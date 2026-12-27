# Community Discussion Drafts (`OpenFEC-Bench v0.1.0-alpha`)

> **Note**: These are local **drafts** only (nothing has been posted externally). Each draft explicitly notes that `OpenFEC-Bench v0.1` is a **first release still under active development and validation**.

---

## 1. Draft for `chemaoxfz/FEC-ACC-202303`

**Title**: Extending Flux Exponent Control (FEC) to BiGG Genome-Scale Models — OpenFEC-Bench v0.1 (WIP)

Hi Fangzhou and contributors,

Thank you for open-sourcing `FEC-ACC-202303` — your ACC 2023 paper (Xiao, Li & Doyle) directly inspired our work. We are sharing an early **first release (`v0.1.0-alpha`, still under active development and validation)** of **OpenFEC-Bench**, a lightweight benchmark extending FEC to real `COBRApy`/BiGG genome-scale metabolic models.

A few highlights we would love your feedback on:
- **Addressing Sec. IV scalability**: Replacing dense Van Loan discretization with a sparse implicit-Euler `OSQP` MPC reduces empirical step-time scaling from $O(n_v^{2.52})$ to **$O(n_v^{0.77})$**, running `iJN1463_rich` ($n_x=730, n_v=1,026$) at ~`116 ms/step` (`38 MB` peak RAM).
- **Cross-domain benchmark**: `56,719` structured runs + `42` SciML trajectories across **14 BiGG species** (Bacteria / Archaea / Eukaryota), anchored against Ishii 2007 (`iCH360` `r=0.990`), Yao 2011 (`q_ac` $\rho=1.0$), and Millard 2021.
- **Steady-state vs dynamic boundaries**: Coupling FEC-MPC with true nonlinear `COBRA-k` (`iCH360`, `126/126` `optimal_kappa_gamma`) exposes dynamic ATP collapse regions inside steady-state feasible `(O2, ATPM)` regimes.

Since this is `v0.1` and still undergoing validation (e.g., stiffness handling for fractional $H_A < 1$ on `iSB619`, joint $k_{\text{cat}}$ + proteome coupling), any thoughts on the sparse implicit-Euler formulation, elasticity conventions, or additional benchmark models would be greatly appreciated!

---

## 2. Draft for `klamt-lab/COBRA-k`

**Title**: Benchmarking COBRA-k (`iCH360` NLP+Thermo) Alongside Dynamic FEC-MPC — OpenFEC-Bench v0.1 (WIP)

Hi Klamt Lab team,

Thank you for releasing `COBRA-k` and the curated `iCH360` model and variability bounds — they made our steady-state vs dynamic comparison possible without re-implementing thermodynamic/enzyme constraints from scratch.

We are sharing **OpenFEC-Bench (`v0.1.0-alpha`, first release — still under active development and validation)**, which benchmarks three modeling generations side-by-side on `iCH360` (`O2 × ATPM` grid, `126` points, single enzyme pool `0.224 g/gDW`):
1. `COBRApy pFBA` (mean / max biomass: `0.5745 / 0.8380`)
2. `COBRA-k` LP (`0.5725 / 0.8351`) & **true nonlinear `COBRA-k` NLP (`IPOPT 3.14.20 + MUMPS`, `126/126` `optimal_kappa_gamma`, `0.3378 / 0.6848`, −41.0% mean growth vs LP, `max(NLP - LP) = 8.7e-9`)**
3. Dynamic closed-loop **`FEC-MPC`** (`92.86%` convergence), revealing ATP collapse boundaries inside steady-state feasible regimes (`O2 ≤ 10, ATPM ≥ 1.2`).

We also encountered a small practical detail worth sharing: using your precomputed `variability_dict__1_maxglc10.0.json` together with `MA57`-style options (`mu_strategy="adaptive"`, `corrector_type="primal-dual"`, `nlp_scaling_method="none"`) enabled `100%` clean `IPOPT/MUMPS` convergence (~`3.8 s` per NLP) on Debian 12 without needing commercial `MA57`.

This is our first version and still being actively validated (including extending precomputed variability bounds and `dG0` to `e_coli_core`, where all `486/486` points currently fall back cleanly to LP). We welcome any suggestions on best practices for `COBRA-k` NLP settings!

---

## 3. Draft for `maranasgroup/CatPred`

**Title**: Downstream Whole-Cell Closed-Loop Validation of CatPred Kinetics — OpenFEC-Bench v0.1 (WIP)

Hi Maranas Lab team,

Thank you for `CatPred` and the clean open-source release. Rather than creating another static enzyme-parameter leaderboard, we built **OpenFEC-Bench (`v0.1.0-alpha`, first release — under active development and validation)** to test how upstream $K_m$ predictions propagate into **whole-cell closed-loop dynamic ATP regulation** (`FEC-MPC` on `e_coli_core`, decoupling $K_m$ elasticity with $u_{\max}$ held fixed).

On our initial five-way comparison (`1,175` sweep jobs + `350` Pareto jobs):
- **`CatPred Mean`**: median control effort **`0.3203`**, ATP undershoot **`0.2809`**
- **Curated `iCH360` wet-lab (`ref / all`)**: **`0.3245 / 0.3241`**, ATP undershoot **`0.2825`** (**only 1.3% difference** in closed-loop control effort!)
- **`GotEnzymes2` bulk precomputed**: **`0.1481`**, ATP undershoot **`0.2396`** (~54% lower control effort due to higher central-carbon $K_m$ estimates)
- **`Ideal (HA=1)` topology baseline**: **`0.1889`**, ATP undershoot **`0.2424`**

We also noted a caveat for reproducibility in our docs: `CatPred`'s uncertainty intervals (`catpred_uq`, `1,050` draws) provide informative spread around the experimental Pareto curve, while the few `10^5 s^-1` `kcat` outliers (`PPC`/`TKT1`/`TKT2`) motivate careful holoenzyme vs subunit handling when moving beyond $K_m$-only decoupling.

As `v0.1` is still under active validation, we would love to hear any feedback on how we used `CatPred` predictions and uncertainty outputs downstream!
