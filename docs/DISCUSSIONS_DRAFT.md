# Community Discussion Drafts (`OpenFEC-Bench v0.1.0-alpha`)

> Local drafts only; nothing has been posted externally.

---

## 1. Draft for `chemaoxfz/FEC-ACC-202303`

**Title**: Extending Flux Exponent Control to BiGG Genome-Scale Models (OpenFEC-Bench v0.1.0-alpha)

Hi Fangzhou and contributors,

Thank you for releasing `FEC-ACC-202303`. We are developing an early benchmark (`OpenFEC-Bench v0.1.0-alpha`, under active validation) that compiles `COBRApy`/BiGG models into FEC systems and replaces dense Van Loan discretization with a sparse implicit-Euler `OSQP` MPC formulation to address the scalability bottleneck noted in Sec. IV. On `iIT341` ($n_v = 289$), per-step time drops from `1,518 ms` to `70 ms`, and `iJN1463_rich` ($n_v = 1,026$) runs at `~116 ms/step` (`38 MB` peak RAM). We also evaluate 14 BiGG species (`56,233` unique runs + `42` SciML trajectories) and compare FEC-MPC against `COBRA-k` on `iCH360`. Note that we are regenerating the v0.1 CSV snapshot for v0.2 after fixing a Jacobian/horizon-indexing bug; feedback on the implicit-Euler formulation and stiffness handling for $H_A < 1$ (e.g. `iSB619`) would be helpful.

---

## 2. Draft for `klamt-lab/COBRA-k`

**Title**: Comparing COBRA-k (`iCH360` NLP+Thermo) with Dynamic FEC-MPC (OpenFEC-Bench v0.1.0-alpha)

Hi Klamt Lab team,

Thank you for open-sourcing `COBRA-k` and the `iCH360` model with precomputed variability bounds. In `OpenFEC-Bench v0.1.0-alpha` (early release, under active validation), we compare `COBRApy pFBA`, `COBRA-k` LP/NLP (`IPOPT 3.14.20 + MUMPS`, enzyme pool `0.224 g/gDW`), and closed-loop `FEC-MPC` across a 126-point `(O2, ATPM)` grid on `iCH360`. All `126/126` NLP solves reach `optimal_kappa_gamma` (mean biomass `0.3378` vs `0.5725` for LP, `max(NLP - LP) = 8.7e-9`), while `FEC-MPC` (`92.86%` converged) highlights dynamic ATP collapse boundaries inside the steady-state feasible region. On `e_coli_core`, lacking variability bounds and $\Delta G^\circ$ tables, all `486/486` NLP attempts failed and fell back to `cobrak_native_lp`; any recommendations on minimal `COBRA-k` NLP setup for smaller core models would be appreciated.

---

## 3. Draft for `maranasgroup/CatPred`

**Title**: Downstream Closed-Loop Dynamic Evaluation of CatPred Kinetics (OpenFEC-Bench v0.1.0-alpha)

Hi Maranas Lab team,

Thank you for releasing `CatPred`. In `OpenFEC-Bench v0.1.0-alpha` (early release, under active validation), we test how upstream $K_m$ predictions propagate into closed-loop metabolic control (`FEC-MPC` on `e_coli_core` with `iCH360`-derived $K_m$ reference values and fixed `u_max`; `1,175` sweep jobs + `350` Pareto jobs). On descriptive medians (`n = 25` per deterministic mode, `n = 1,050` for `catpred_uq`), `catpred_mean` yields a median control effort of `0.3203` vs `0.3245` for `ich360_exp_ref` (`-1.3%`), whereas `gotenzymes2` yields `0.1481` (`-54.4%`). We also noted a few `10^5 s^-1` `kcat` outliers (`PPC`, `TKT1`, `TKT2`) that motivate careful holoenzyme vs subunit handling when we add joint $k_{\text{cat}}$ + proteome coupling in v0.2. Any feedback on how we use `CatPred` uncertainty outputs downstream is welcome.
