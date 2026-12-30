# OpenFEC-Bench

**Language / 语言**: [English](README.md) | **简体中文**

状态：`v0.2.0`，目前**处于积极开发与持续验证阶段**（已使用修复后的 Jacobian/MPC、对数空间 ODE、真实的 `e_coli_core` COBRA-k IPOPT NLP 及 NADH 修补后的 CatPred 输入重新生成完整基准套件）。接口、数据模式与结果仍可能继续调整。临时许可：保留所有权利（All Rights Reserved），仅限非商业学术查看与评估（以英文原版 [LICENSE](LICENSE) 为准）；项目成熟后计划放宽为更宽松的开源许可。

OpenFEC-Bench 将通量指数控制（Flux Exponent Control，FEC；Xiao, Li & Doyle, ACC 2023）从手工构建的小型网络扩展到 COBRApy / BiGG 基因组规模代谢模型（GEM）。本项目提供：

- 将 COBRApy 模型编译为以 pFBA 参考态为中心的 FEC 系统的编译器；
- 稀疏隐式欧拉（implicit-Euler）OSQP 模型预测控制（MPC）求解器（`openfec/core.py`），作为稠密 Van Loan 离散化的高效替代方案，并提供可选的对数空间 ODE 积分器（`ode_space="log"`）以严格保证正值性 `x = exp(z) > 0`；
- 稳态求解器（pFBA、COBRA-k LP/NLP）与闭环 FEC-MPC 动力学的系统对比；
- 覆盖多种动力学参数来源、14 个 BiGG 物种及 ATP 需求扰动的闭环扫描，并配套 bootstrap/FDR 统计分析（`openfec/stats.py`）与生化数据质量审计（`openfec/biochem_qa.py`）。

## 从哪里开始

| 目标 | 建议入口 |
|---|---|
| 在自定义 COBRApy GEM 上运行 `FEC-MPC` | [安装](#安装) → [快速开始](#快速开始) → [在自定义 GEM 上使用 OpenFEC](#在自定义-gem-上使用-openfec)（`examples/quickstart_custom_gem.py`） |
| 浏览预计算的基准测试表格与 SciML 轨迹 | `results/phase3/` 及[数据集卡片](results/phase3/dataset_card_OpenFEC_Bench.zh-CN.md) |
| 阅读 `v0.2.0` 完整结果、统计置信区间与生化 QA | [docs/RESULTS.zh-CN.md](docs/RESULTS.zh-CN.md)、[docs/STATISTICAL_ANALYSIS.zh-CN.md](docs/STATISTICAL_ANALYSIS.zh-CN.md)、[docs/BIOCHEM_QA_AUDIT.zh-CN.md](docs/BIOCHEM_QA_AUDIT.zh-CN.md) |
| 复现验证、统计报告或完整扫描（含 COBRA-k IPOPT） | [可复现性](#可复现性) 及 [docs/GCP_V02_RERUN_PLAN.zh-CN.md](docs/GCP_V02_RERUN_PLAN.zh-CN.md) |

## 数学表述

代谢物状态 `x` 与酶控制输入 `u` 按 `dx/dt = S v(x, u) + S_w w(t)` 演化，其中通量 `v = v_std * exp(H_A log x + H_B log u)`。`H_A` 保存通量对代谢物的指数（仅拓扑基线中 `H_A = 1`），`H_B` 保存对控制输入的指数。在米氏动力学下，浓度为 `x` 的底物对应的指数即米氏弹性系数（Michaelis-Menten elasticity）`eps = 1 / (1 + x / K_m)`，因此对于部分饱和的酶有 `H_A < 1`。

控制器在有限预测时域内最小化 `log x` 的二次跟踪代价 `Q` 与 `R * ||du||^2`，受约束于 `u_min <= u <= u_max` 及 `x >= x_min`。

`simulate_fec` 在 `res["metrics"]` 中返回的指标键如下：

| 指标键 | 定义 |
|---|---|
| `converged` | 若每一步 MPC QP 均可行且 ODE 积分未中止则为 `True`（同时在顶层 `res["converged"]` 中提供） |
| `control_effort` | 所有有效时间步上积分的对数控制速率平方和 $\sum (\Delta \log u / \Delta t)^2 \Delta t$ |
| `key_state_min_post` | 扰动后窗口内关键状态的最小值 $\min(x_{\text{key}})$（当 `x_ref = 1` 时为归一化值，例如 `from_cobra` 模型） |
| `key_state_p2p_post` | 扰动后关键状态的峰谷波动幅度 $\max(x_{\text{key}}) - \min(x_{\text{key}})$ |
| `settling_time_2pct` | 扰动后关键状态持续保持在参考值 2% 误差带内的 2% 调节时间 |
| `max_slack` | QP 使用的最大约束松弛量 |
| `max_x_min_violation` | 所有状态与有效时间步中的最大下界违背量 $\max(0, x_{\min} - x)$ |

在基准扫描 CSV（`results/phase3/`）中，`atp_undershoot`（或 `key_undershoot`）由 `1 - key_state_min_post` 导出（即 `1 - min(x_ATP / x_ATP,ref)`）。`R_scale` 用于缩放控制代价权重 `R`；`shock_frac` 表示扰动（如 ATP 维持消耗）的阶跃比例。

## 安装

OpenFEC-Bench 通过 GitHub 分发（尚未发布至 PyPI）：

```bash
git clone https://github.com/sun-equinox/openfec-bench.git
cd openfec-bench
pip install -e .                                   # 核心依赖: numpy, scipy, osqp, cobra, pandas
pip install -e ".[plot,data,biochem,dev]"          # 可选扩展（配置好 IPOPT 后可追加 cobrak）
```

`pip install -e .` 仅安装 `openfec` Python 库（`openfec*`）；仓库级驱动脚本（`scripts/`、`track2/`、`run_phase0_demo.py`、`sweep_phase*.py`、`bridge_track2_fec.py`）需在克隆后的仓库根目录下运行。

可选依赖分组（与 `pyproject.toml` 一致）：
- `[plot]`：`matplotlib`（绘图以及 `run_phase0_demo.py`、`validate_exp_ecoli.py`）
- `[data]`：`requests`（下载 BiGG 模型与上游外部数据表）
- `[biochem]`：`rdkit`（可选；在 `openfec/biochem_qa.py` 中启用完整 SMILES 校验、InChIKey 核验与 pH 7.4 检查）
- `[cobrak]`：`cobrak`、`pyomo`（非线性热力学/酶约束 `COBRA-k` 运行）
- `[dev]`：`pytest`、`ruff`

> **COBRA-k + IPOPT 配置说明**：安装 `[cobrak]` **不会**自动安装非线性 `COBRA-k` NLP 所需的原生 `IPOPT`（+ MUMPS）二进制求解器（`v0.2.0` 使用 `IPOPT 3.14.20 + MUMPS`）。请先通过 `conda-forge` / `micromamba` 安装 `IPOPT`：
> ```bash
> micromamba create -n openfec -c conda-forge python=3.11 ipopt=3.14.20
> micromamba activate openfec
> pip install -e ".[plot,data,biochem,cobrak,dev]"
> ```
> **Gurobi 求解器注意事项**：`cobrak` 会连带安装 `gurobipy`，在没有 Gurobi 许可证的机器上可能劫持 COBRApy 的默认 LP 求解器并导致报错。`openfec` 已在 `load_cobra_model` 和 `from_cobra` 中自动防护并回退至 `glpk`/`scipy`；若在同一环境中直接调用 COBRApy，请显式设置 `cobra.Configuration().solver = "glpk"`。

## 快速开始

以下代码可 **100% 离线运行**（`from_cobra("e_coli_core", ...)` 会离线自动解析为 COBRApy 内置的 `"textbook"` 模型；也可直接传入 `cobra.io.load_model("textbook")`）：

```python
import numpy as np
from openfec import from_cobra, simulate_fec

sys_ = from_cobra("e_coli_core", name="e_coli_core", disturbance_reactions=("ATPM",), disturbance_step=0.5)
i_atp = sys_.metadata["state_index"]["atp_c"]
res = simulate_fec(
    sys_,
    Q=np.full(sys_.nx, 0.05),
    R=np.full(sys_.nu, 1.0),
    t_init=-0.2,
    t_end=1.3,
    dt=0.05,
    T_horizon=0.3,
    key_state_idx=i_atp,
    discretization="implicit_euler",
    ode_space="log",
)
m = res["metrics"]
print(m["converged"], m["control_effort"], 1.0 - m["key_state_min_post"], m["settling_time_2pct"])
```

可运行的命令行示例见 `examples/quickstart_custom_gem.py`。`simulate_fec` 返回包含 `t`、`x`、`u`、`v`、`w`、`converged` 与 `metrics` 的字典（`metrics` 的完整键名见[数学表述](#数学表述)）。

### 在自定义 GEM 上使用 OpenFEC

可使用 `from_cobra` 编译任意本地 COBRApy JSON/SBML 模型，按需通过 `apply_kinetic_table` 叠加酶动力学参数（$K_m$ / $V_{\max}$ / 变构调控），再用稀疏隐式欧拉对数空间控制器执行闭环仿真：

```python
import numpy as np
from openfec import apply_kinetic_table, from_cobra, simulate_fec

# 1. 加载本地 SBML (.xml) 或 JSON (.json) 模型并编译为以 pFBA 为参考态的 FEC 系统
base_sys = from_cobra(
    "data/external/ich360_model.json",
    disturbance_reactions=("ATPM",),
    disturbance_step=0.3,
)

# 2. 可选：应用米氏 K_m (mM) 与参考代谢物浓度 x_mM
kinetics = [
    {"reaction_id": "PFK", "substrate_id": "f6p_c", "km_mM": 0.16, "x_mM": 0.60},
    {"reaction_id": "PYK", "substrate_id": "pep_c", "km_mM": 0.31, "x_mM": 0.18},
]
sys_kin = apply_kinetic_table(base_sys, kinetics, default_x_mM=0.188)

# 3. 执行闭环仿真（GEM 推荐使用 implicit_euler + log 空间 ODE）
i_key = sys_kin.metadata["state_index"]["atp_c"]
res = simulate_fec(
    sys_kin,
    Q=np.full(sys_kin.nx, 0.05),
    R=np.full(sys_kin.nu, 1.0),
    t_init=-0.2,
    t_end=1.3,
    dt=0.05,
    T_horizon=0.3,
    key_state_idx=i_key,
    discretization="implicit_euler",
    ode_space="log",
)
print(res["metrics"])
```

基准测试 CSV（`results/phase3/`）的输出列包括：模型或物种 ID、动力学模式或来源、扫描参数（`o2_cap`、`shock_frac`、`R_scale` 等）、`converged`、`control_effort`、`atp_undershoot`（`= 1 - key_state_min_post`）、`settling_time_2pct`、`max_slack`、`elapsed_sec`。各文件的详细字段说明见[数据集卡片](results/phase3/dataset_card_OpenFEC_Bench.zh-CN.md)。

## 结果摘要

所有数值均来自重新生成的 `v0.2.0` 套件（`ode_space="log"`、修复后的 `-diag(bc)` Jacobian 与 MPC 预测时域索引、NADH 修补后的 CatPred 预测以及真实的 `e_coli_core` IPOPT NLP）。详细表格、图表、统计置信区间/检验、生化 QA 发现以及已核验的文献依据见 [docs/RESULTS.zh-CN.md](docs/RESULTS.zh-CN.md)、[docs/STATISTICAL_ANALYSIS.zh-CN.md](docs/STATISTICAL_ANALYSIS.zh-CN.md)、[docs/BIOCHEM_QA_AUDIT.zh-CN.md](docs/BIOCHEM_QA_AUDIT.zh-CN.md) 与 [docs/LITERATURE_AND_BENCHMARK_GROUNDING.zh-CN.md](docs/LITERATURE_AND_BENCHMARK_GROUNDING.zh-CN.md)。

| 实验 | 结果 |
|---|---|
| 可扩展性（`phase3_scalability`，20 行） | `iIT341`：单步耗时从 `1,494.0 ms`（Van Loan）降至 `93.7 ms`（`linear`）/ `93.3 ms`（`log`）（`16.0x`），峰值内存从 `119.5 MB` 降至 `14.5 MB`（`8.3x`）。`iJN1463_rich`（`n_v` = 1,026，`nz_qp` = 8,188）：`141.9 ms`（`linear`）/ `142.9 ms`（`log`），`38.2 MB`。收敛的隐式欧拉运行相对于 `nz_qp`（`n = 14`）呈近似线性扩展：`b = 1.034`（`[0.88, 1.19]`，`R^2 = 0.946`） |
| 对数空间 ODE（`ode_space="log"`） | 精确稀疏解析对数 Jacobian 严格保持 `x > 0`，在刚性近零分数 `H_A` 通路上恢复 `3/3` 收敛（线性空间 `0/3`），在收敛的 `iSB619` 算例上实现 `4.83x` 平均加速，并将 14 物种双轨总收敛率从 `83.12%` 提升至 `91.96%` |
| `iCH360` 上的 COBRA-k（126 点） | 平均/最大生物量：pFBA `0.5745/0.8380`、LP `0.5725/0.8351`、NLP `0.3378/0.6848`（NLP/LP 比值 `0.5901 [0.5354, 0.6411]`，`-41.0%`，Wilcoxon `p = 5.90e-22`）。`126/126` 达到 `optimal_kappa_gamma`。FEC-MPC 收敛率 **100.0%** `[97.04%, 100.00%]` |
| `e_coli_core` 上的 COBRA-k（486 点） | **486/486 达到 `optimal_kappa_gamma`**（`cobrak_native_nlp`，使用 `ecoli_core_drg0.json` 与 `ecoli_core_variability_dict.json`）：平均生物量 pFBA `0.5657`、LP `0.5644`、NLP `0.5644`。FEC-MPC 收敛率 **100.0%** `[99.22%, 100.00%]` |
| 五路动力学敏感性对比，`e_coli_core` 与 `iML1515`（`iCH360` $K_m$） | 全部 `1,175` 次运行 **100.0% 收敛**（确定性每组 `n = 25`，`catpred_uq` `1,050`）。汇总中位控制代价：`ich360_exp_ref` `0.2711`、`catpred_mean` `0.2669`（配对比例 `0.985 [0.981, 1.081]`，BH `q = 0.0046`；分层 `e_coli_core` `-1.6%` `q = 0.0001`，`iML1515` `+13.1%` `q = 0.0024`）、`gotenzymes2` `0.1678`（配对比例 `0.619 [0.547, 0.923]`，`q = 1.49e-7`）、`ideal_ha1` `0.2076` |
| 14 物种双轨基准测试（2,240 任务） | 总体收敛率 **91.96%** `[90.77%, 93.02%]`（`2,060/2,240`）；12/14 模型达到 `98.1%–100.0%`（`iIT341` `98.1%`、`iYO844` `100.0%`、`e_coli_core` `100.0%`、`iNF517` `86.9%`、`iSB619` `2.5%`） |
| *E. coli* 湿实验锚定 | Ishii 2007（`n = 33` 条通量）：`iCH360` `r = 0.990`，MAE `6.43%`。Yao 2011 恒化器：pFBA 生长速率 vs 稀释率 `D` `r = 0.999` |

运行规模（`v0.2.0`）：`53,627` 条唯一的 Phase 3 结构化扫描行（`5,600` 均匀跨物种 + `2,240` 双轨 + `18,000` 4D 立方体 + `6,000` CatPred + `20,000` 辅助 + `126` iCH360 + `486` e_coli_core COBRA-k + `1,175` 五路）加上 `350` 条 Track 2 Pareto 行 = **`53,977` 次唯一运行**，另有 `20` 条可扩展性计时行与 `42` 条 SciML 闭环轨迹。

## 适用范围与局限性

- 12/14 物种的双轨收敛率达到 `98.1%–100.0%`（`iNF517` `86.9%`，`iSB619` `2.5%`）。在 `iSB619` 上，较大的 ATPM 冲击（`shock_frac >= 0.08`）在恒定消耗项 `Sw @ w` 下会于有限时间内耗尽 `f6p_c`（`PFK` 通量 846），因此积分中止反映物理不可行性而非求解器故障。
- 湿实验锚定（Ishii、Yao、Millard）目前仅覆盖 *E. coli*，尚无其余 13 个物种的实验验证；面向 *S. cerevisiae*、*B. subtilis*、*P. putida* 与人红细胞的多物种湿实验验证蓝图见 [docs/LITERATURE_AND_BENCHMARK_GROUNDING.zh-CN.md](docs/LITERATURE_AND_BENCHMARK_GROUNDING.zh-CN.md)。
- 五路动力学对比在固定 `u_max` 的前提下仅改变 $K_m$ 弹性系数，且确定性分组样本量较小（汇总 `n = 25`：`e_coli_core` 15、`iML1515` 10；`catpred_uq` 1,050）。按模型分层的 95% bootstrap 置信区间与 BH-FDR 检验见 [docs/STATISTICAL_ANALYSIS.zh-CN.md](docs/STATISTICAL_ANALYSIS.zh-CN.md)。
- 跨物种控制代价比例（`GotEnzymes2 / topology`，配对收敛样本）在 `iMM904` 为 `0.495 [0.372, 0.684]`、在 `iAB_RBC_283` 为 `0.711 [0.580, 0.872]`，而细菌模型则双向分布（`0.595`–`1.095`）。物种级真核生物 vs 细菌 Mann-Whitney U 检验给出 `p = 0.0606`（`n_Euk = 2`，统计效能不足），因此域间差异尚不具备确定性结论。
- 生化 QA（[docs/BIOCHEM_QA_AUDIT.zh-CN.md](docs/BIOCHEM_QA_AUDIT.zh-CN.md)）：`v0.1.0-alpha` 中的 `nadh_c` 氧化还原错配与 Yeast9 `substrate_bare="s"` 折叠问题已在 `track2/` 中修复、重新生成输入并修补了 CatPred 预测（Track 2 `7+7` + OpenBiGG `156+146` 增量）。一个已审计的 `GotEnzymes2` `kcat` 离群值（`STM_v1_0` `TKT2` `104,000 s^-1`，未用于仅 $K_m$ 扫描）已通过可选参数 `--max-kcat-s1` 进行防护。
- 本项目不是酶参数预测排行榜；CatPred、GotEnzymes2 与 iCH360 仅作为下游动力学输入使用。

## 可复现性

`data/external/` 中的标准化外部数据表**已预构建并提交至仓库**，因此单元测试、湿实验验证、统计分析、离线 QA 与发布打包均可完全离线运行。

| 任务 | 命令 | 前置依赖 | 主要产物 |
|---|---|---|---|
| 单元测试 | `python -W default -m unittest discover -s tests -v` | 核心依赖，离线（`pytest`/`ruff` 需 `[dev]`） | 测试通过/失败报告 |
| 小型原型检查 | `python run_phase0_demo.py` | `[plot]`，离线 | `results/phase0_*.{png,json}` |
| 获取 / 重建外部数据表 | `python scripts/fetch_external_benchmarks.py`, `python scripts/build_external_tables.py` | `[data]` + 联网（`data/external/` 已预构建；从原始缓存完整重建还需 `data/cache/` 中的 Park 2016 `.mat` 与 MetaNetX `chem_xref.tsv`，或传入 `--skip-missing-cache`） | `data/external/*` |
| 湿实验验证（Ishii、Yao、Millard） | `python scripts/validate_exp_ecoli.py` | `[plot]`，离线 | `results/phase3/exp_validation_{summary.json,anchoring.png}`（支持 `--out-dir`） |
| 统计置信区间与 FDR 报告 | `python scripts/compute_benchmark_stats.py` | 核心依赖，离线 | `results/phase3/statistical_rigor_summary.json`、`docs/STATISTICAL_ANALYSIS{,.zh-CN}.md` |
| 生化数据 QA 审计 | `python scripts/audit_biochem_data.py [--live]` | 核心依赖，离线（安装 `[biochem]`/`rdkit` 可启用完整 SMILES/InChIKey 与 pH 7.4 检查；可选 `--live` 通过 HTTPS 直接查询 PubChem PUG-REST 与 UniProtKB REST） | `results/biochem_qa_report.json`（支持 `--output`） |
| 打包数据集发布目录 | `python scripts/pack_hf_release.py [--out-dir hf_release/OpenFEC-Bench]` | 核心依赖，离线 | `hf_release/OpenFEC-Bench/` 与 `manifest.json` |

基准扫描驱动脚本包括 `sweep_phase1.py`、`sweep_phase2.py`、`sweep_phase3.py`、`bridge_track2_fec.py` 以及端到端自动化脚本 `scripts/run_gcp_v02_rerun.sh`（底层辅助函数位于 `openfec/phase3_extra.py` 与 `openfec/multispecies.py`）。`v0.2.0` 完整基准套件在 16-vCPU Debian 12 GCP 虚拟机上重新生成（`IPOPT 3.14.20 + MUMPS`、`GLPK`、`ode_space="log"`）；详见 [docs/RESULTS.zh-CN.md](docs/RESULTS.zh-CN.md) 与 [docs/GCP_V02_RERUN_PLAN.zh-CN.md](docs/GCP_V02_RERUN_PLAN.zh-CN.md)。

## 仓库结构

```text
openfec/               FEC-MPC 求解引擎、COBRApy 适配器、COBRA-k 桥接、动力学、统计、QA 与绘图模块
examples/              独立的自定义 GEM 快速开始命令行示例（quickstart_custom_gem.py）
scripts/               外部数据获取/构建、湿实验验证、统计分析、生化 QA 审计、发布打包与 GCP 自动化脚本
track2/                GPR / UniProt / PubChem 映射工具与 OpenBiGG 动力学流水线
data/                  已提交的外部整理数据表（见 data/README.zh-CN.md）与 Track 2 / OpenBiGG 输入
results/               CSV/JSON/NPZ/PNG 基准输出与 HuggingFace 数据集卡片
docs/                  详细结果报告、统计分析、生化 QA 审计、文献依据与 GCP 重跑手册
tests/                 单元测试、回归测试与双语文档测试
run_phase0_demo.py     Phase 0 小型原型验证脚本
sweep_phase1.py        Phase 1 COBRApy 稳态与控制扫描驱动
sweep_phase2.py        Phase 2 O2 图谱与动力学敏感性扫描驱动
sweep_phase3.py        Phase 3 跨物种、COBRA-k、五路与可扩展性扫描驱动
bridge_track2_fec.py   Track 2 Pareto 前沿与五路 FEC 桥接驱动
```

## 第三方数据

`data/external/` 中的整理表源自已公开发表的数据集（Park 2016、Bennett 2009、iCH360、GotEnzymes2、Ishii 2007、Yao 2011、Millard 2021）。来源与许可说明见 [data/README.zh-CN.md](data/README.zh-CN.md)。

## 引用与许可

```bibtex
@misc{openfecbench2026,
  author = {Sun, Rui},
  title  = {OpenFEC-Bench: Closed-Loop Flux Exponent Control Benchmark for Genome-Scale Metabolic Models},
  year   = {2026},
  url    = {https://github.com/sun-equinox/openfec-bench},
  note   = {Version 0.2.0; under active development and validation.}
}
```

核心参考文献：Xiao, Li & Doyle (2023), *Flux exponent control predicts metabolic dynamics from network structure*, ACC 2023 (`10.23919/ACC55779.2023.10156281`); Ebrahim et al. (2013), COBRApy, *BMC Systems Biology* 7:74 (`10.1186/1752-0509-7-74`); Bekiaris & Klamt (2026), COBRA-k, *Science Advances* 12(4):eaeb3022 (`10.1126/sciadv.aeb3022`); Corrao et al. (2025), `iCH360`, *PLOS Computational Biology* 21(10):e1013564 (`10.1371/journal.pcbi.1013564`); Boorla & Maranas (2025), CatPred, *Nature Communications* 16:2072 (`10.1038/s41467-025-57215-9`); Lyu et al. (2026), GotEnzymes2, *Nucleic Acids Research* 54(D1):D583–D592 (`10.1093/nar/gkaf1053`)。完整已核验的 DOI/PMID 见 [CITATION.cff](CITATION.cff)、[data/README.zh-CN.md](data/README.zh-CN.md) 与 [docs/LITERATURE_AND_BENCHMARK_GROUNDING.zh-CN.md](docs/LITERATURE_AND_BENCHMARK_GROUNDING.zh-CN.md)。

许可：保留所有权利（All Rights Reserved），仅限非商业学术查看与评估（以英文原版 [LICENSE](LICENSE) 为准；当前版本处于积极开发阶段，项目成熟后计划放宽为更宽松的开源许可）。第三方数据集保留其各自原有的许可协议。
