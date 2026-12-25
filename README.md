# OpenFEC-Bench

> 🚧 **Work in Progress / 正在开发中** — This repository is under active development. APIs, benchmark scripts, and dataset schemas may change before the first stable release.

**OpenFEC-Bench** is a lightweight research benchmark that extends **Flux Exponent Control (FEC)** (Xiao, Li & Doyle, *ACC* 2023) from toy 2-variable glycolysis to real `COBRApy`/SBML metabolic networks, coupled with zero-shot enzyme kinetics AI (`CatPred` / `UniKP` / `CataPro`) and planned `COBRA-k` (*Science Advances* 2026) steady-state comparisons.

本项目将代谢网络通量指数控制（FEC）拓展至真实 `COBRApy`/SBML 模型，并联动开源酶动力学预测模型（`CatPred` 等）构建闭环动态控制基准；当前处于早期积极开发阶段。

---

## Status / Roadmap

- [x] **Phase 0**: General `FECSystem`, Van Loan block-matrix discretization, sparse `OSQP` MPC solver, and 3 prototype systems (`openfec/core.py`, `openfec/systems.py`)
- [x] **Phase 1**: `COBRApy`/SBML adapter (`FECSystem.from_cobra`) and *E. coli* core overflow Pareto / 2D stability sweeps (419 runs)
- [x] **Phase 2**: 2,936-run benchmark suite — O2 gradient atlas, Michaelis-Menten & allosteric kinetics, 120-draw Monte Carlo polyhedron ensemble, microbial cross-feeding & mitochondrial coupling sweeps
- [ ] **Track 2 · Step 1**: Colab Pro `CatPred` zero-shot kinetics closed-loop validation on *E. coli* core (pipeline & input CSVs ready; GPU inference in progress)
- [ ] **Track 2 · Step 2**: Multi-species BiGG enzyme kinetics benchmark (`OpenBiGG-Kinetics`)
- [ ] **Track 1 · Step 3**: 10–15 species / large-network FEC scaling & `COBRA-k` MINLP three-way comparison (`COBRApy pFBA` vs `COBRA-k` vs `FEC-MPC`)

---

## Quick Start

```bash
pip install -r requirements.txt

# Phase 0 prototype verification
python run_phase0_demo.py

# Run unit tests (14 tests)
python -m unittest discover -s tests -v
```

For Track 2 Step 1 (*E. coli* core enzyme kinetics via `CatPred`), open `notebooks/OpenFEC_Track2_CatPred_Colab.ipynb` on Google Colab GPU with `data/track2/ecoli_core_km_input.csv` and `data/track2/ecoli_core_kcat_input.csv`, then feed the exported CSV into `bridge_track2_fec.py`.

---

## Repository Layout

```text
openfec/         Core FEC engine, COBRApy adapter, kinetics bridge, prototype systems, plotting
track2/          GPR/UniProt/PubChem mapping scripts for enzyme kinetics benchmarks
notebooks/       Colab Pro GPU notebook for zero-shot CatPred inference
data/track2/     Prepared e_coli_core enzyme-substrate input CSVs & mapping summary
results/         Committed Phase 0 / Phase 1 / Phase 2 benchmark CSVs, JSONs, and figures
tests/           Unit tests covering adapter invariants, kinetics bridge, and Track 2 pipeline
```

---

## References

- Xiao, F., Li, J. S., & Doyle, J. C. (2023). *Flux exponent control predicts metabolic dynamics from network structure*. ACC 2023 (`chemaoxfz/FEC-ACC-202303`).
- Ebrahim, A., et al. (2013). *COBRApy: COnstraints-Based Reconstruction and Analysis for Python*. BMC Systems Biology.
- Boorla, V. S., & Maranas, C. D. (2025). *CatPred: A comprehensive framework for deep learning in vitro enzyme kinetic parameters*. Nature Communications (`maranasgroup/CatPred`).
- Klamt Lab. *COBRA-k* (`klamt-lab/COBRA-k`, *Science Advances* 2026).
