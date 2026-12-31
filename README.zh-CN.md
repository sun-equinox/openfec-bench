# OpenFEC-Bench

**Language / 语言**: [English](README.md) | **简体中文**

状态：`v0.2.0`，仍处于持续开发与验证阶段。本版本已基于修复后的 Jacobian 与 MPC 实现、对数空间 ODE 积分器、真实的 `e_coli_core` COBRA-k IPOPT NLP 求解结果以及 NADH 修补后的 CatPred 输入，重新生成了完整基准套件；接口、数据模式与结果仍可能随迭代调整。临时许可：保留所有权利（All Rights Reserved），仅限非商业学术查看与评估（以英文原版 [LICENSE](LICENSE) 为准）；项目成熟后计划转为更宽松的开源许可。

OpenFEC-Bench 将通量指数控制（FEC；Xiao, Li & Doyle, ACC 2023）从手工构建的小型网络扩展至 COBRApy / BiGG 基因组规模代谢模型（GEM），核心能力包括：

- **模型编译器**：将任意 COBRApy 模型转化为以 pFBA 稳态为参考点的 FEC 动态系统；
- **高效稀疏控制器**：在 `openfec/core.py` 中实现基于稀疏隐式欧拉离散化的 OSQP 模型预测控制（MPC）求解器，以替代稠密 Van Loan 离散化，并提供可选的对数空间常微分方程（ODE）积分器（`ode_space="log"`），严格保持代谢物浓度正值性（`x = exp(z) > 0`）；
- **稳态与闭环动态对比**：系统对比稳态求解器（pFBA、COBRA-k LP/NLP）与闭环 FEC-MPC 动态响应；
- **多维度闭环评测与质量保障**：涵盖多种动力学参数来源、14 个 BiGG 物种及 ATP 需求扰动扫描，配套 bootstrap / FDR 统计分析（`openfec/stats.py`）与生化数据质量审计（`openfec/biochem_qa.py`）。

## 从哪里开始

| 目标 | 建议入口 |
|---|---|
| 在自定义 COBRApy GEM 上运行 `FEC-MPC` | [安装](#安装) → [快速开始](#快速开始) → [在自定义 GEM 上使用 OpenFEC](#在自定义-gem-上使用-openfec)（`examples/quickstart_custom_gem.py`） |
| 浏览预计算基准数据表与 SciML 轨迹 | `results/phase3/` 及[数据集卡片](results/phase3/dataset_card_OpenFEC_Bench.zh-CN.md) |
| 阅读 `v0.2.0` 核心发现、统计置信区间与生化 QA 审计 | [docs/RESULTS.zh-CN.md](docs/RESULTS.zh-CN.md)、[docs/STATISTICAL_ANALYSIS.zh-CN.md](docs/STATISTICAL_ANALYSIS.zh-CN.md)、[docs/BIOCHEM_QA_AUDIT.zh-CN.md](docs/BIOCHEM_QA_AUDIT.zh-CN.md) |
| 复现验证实验、统计分析或完整扫描（含 COBRA-k IPOPT） | [可复现性](#可复现性) 及 `scripts/run_gcp_v02_rerun.sh` |

## 数学表述

代谢物状态 `x` 与酶控制输入 `u` 遵循动力学方程 `dx/dt = S v(x, u) + S_w w(t)`，其中反应通量为 `v = v_std * exp(H_A log x + H_B log u)`。矩阵 `H_A` 表示通量对代谢物浓度的弹性指数（仅拓扑基线中取 `H_A = 1`），`H_B` 表示通量对控制输入的弹性指数。引入米氏动力学后，浓度为 `x` 的底物对应的通量指数即米氏动力学弹性系数（Michaelis-Menten elasticity）`eps = 1 / (1 + x / K_m)`；对于处于部分饱和状态的酶，满足 `H_A < 1`。

控制器在有限预测时域内最小化由 `log x` 二次跟踪代价（权重 `Q`）与控制增量惩罚 `R * ||du||^2` 组成的目标函数，同时满足控制量与状态量约束 `u_min <= u <= u_max`、`x >= x_min`。

`simulate_fec` 在 `res["metrics"]` 中返回以下评价指标：

| 指标键 | 定义 |
|---|---|
| `converged` | 若每一步 MPC QP 均可行且 ODE 积分未中途终止，则为 `True`（同时暴露于顶层 `res["converged"]`） |
| `control_effort` | 控制代价：所有有效时间步上对数控制变化率平方的时间积分 $\sum (\Delta \log u / \Delta t)^2 \Delta t$ |
| `key_state_min_post` | 扰动后窗口内关键状态的最小值 $\min(x_{\text{key}})$（对于 `from_cobra` 编译的模型，参考态归一化为 `x_ref = 1`） |
| `key_state_p2p_post` | 扰动后关键状态的峰谷波动幅度 $\max(x_{\text{key}}) - \min(x_{\text{key}})$ |
| `settling_time_2pct` | 2% 调节时间：扰动发生后，关键状态进入并持续保持在参考值 2% 误差带内所需的时间 |
| `max_slack` | 最大约束松弛量：QP 求解过程中使用的最大松弛变量值 |
| `max_x_min_violation` | 所有状态与有效时间步中的最大下界违背量 $\max(0, x_{\min} - x)$ |

在基准扫描 CSV（`results/phase3/`）中，ATP 跌落幅度（`atp_undershoot`，亦称 `key_undershoot`）定义为 `1 - key_state_min_post`（即 `1 - min(x_ATP / x_ATP,ref)`）。`R_scale` 为控制代价权重 `R` 的缩放因子；`shock_frac` 为外部扰动（如 ATP 维持消耗）的相对阶跃幅度。

## 安装

OpenFEC-Bench 目前通过 GitHub 分发，尚未发布至 PyPI：

```bash
git clone https://github.com/sun-equinox/openfec-bench.git
cd openfec-bench
pip install -e .                                   # 核心依赖: numpy, scipy, osqp, cobra, pandas
pip install -e ".[plot,data,biochem,dev]"          # 可选扩展（配置好 IPOPT 后可追加 cobrak）
```

`pip install -e .` 仅安装 `openfec` Python 库（`openfec*`）；仓库级驱动脚本（`scripts/`、`track2/`、`run_phase0_demo.py`、`sweep_phase*.py`、`bridge_track2_fec.py`）需在克隆后的仓库根目录运行。

可选依赖分组（与 `pyproject.toml` 保持一致）：
- `[plot]`：`matplotlib`（用于绘图及运行 `run_phase0_demo.py`、`validate_exp_ecoli.py`）
- `[data]`：`requests`（用于下载 BiGG 模型与上游外部数据表）
- `[biochem]`：`rdkit`（可选；在 `openfec/biochem_qa.py` 中启用完整 SMILES 标准化、InChIKey 核验与 pH 7.4 质子化检查）
- `[cobrak]`：`cobrak`、`pyomo`（用于非线性热力学与酶约束 `COBRA-k` 求解）
- `[dev]`：`pytest`、`ruff`

> **COBRA-k + IPOPT 配置说明**：安装 `[cobrak]` **不会**附带非线性 `COBRA-k` NLP 所需的原生 `IPOPT`（含 MUMPS）二进制求解器（`v0.2.0` 采用 `IPOPT 3.14.20 + MUMPS`）。请先通过 `conda-forge` 或 `micromamba` 配置 `IPOPT`：
> ```bash
> micromamba create -n openfec -c conda-forge python=3.11 ipopt=3.14.20
> micromamba activate openfec
> pip install -e ".[plot,data,biochem,cobrak,dev]"
> ```
> **Gurobi 求解器注意事项**：`cobrak` 会引入 `gurobipy` 依赖，在无 Gurobi 许可证的环境中可能接管 COBRApy 默认 LP 求解器并引发报错。`openfec` 已在 `load_cobra_model` 与 `from_cobra` 中内置自动回退至 `glpk`/`scipy` 的逻辑；若在同一环境中直接调用 COBRApy，请手动指定 `cobra.Configuration().solver = "glpk"`。

## 快速开始

以下示例可 **100% 离线运行**（`from_cobra("e_coli_core", ...)` 会自动解析为 COBRApy 内置的 `"textbook"` 模型，也可直接传入 `cobra.io.load_model("textbook")`）：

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

命令行版本见 `examples/quickstart_custom_gem.py`。`simulate_fec` 返回包含 `t`、`x`、`u`、`v`、`w`、`converged` 与 `metrics` 的字典，各指标含义详见[数学表述](#数学表述)。

### 在自定义 GEM 上使用 OpenFEC

用户可通过 `from_cobra` 编译任意本地 COBRApy JSON/SBML 模型，按需利用 `apply_kinetic_table` 注入酶动力学参数（$K_m$ / $V_{\max}$ / 变构调控），再使用稀疏隐式欧拉对数空间控制器执行闭环仿真：

```python
import numpy as np
from openfec import apply_kinetic_table, from_cobra, simulate_fec

# 1. 加载本地 SBML (.xml) 或 JSON (.json) 模型，并编译为以 pFBA 稳态为参考点的 FEC 系统
base_sys = from_cobra(
    "data/external/ich360_model.json",
    disturbance_reactions=("ATPM",),
    disturbance_step=0.3,
)

# 2. 可选：注入米氏常数 K_m (mM) 与参考代谢物浓度 x_mM
kinetics = [
    {"reaction_id": "PFK", "substrate_id": "f6p_c", "km_mM": 0.16, "x_mM": 0.60},
    {"reaction_id": "PYK", "substrate_id": "pep_c", "km_mM": 0.31, "x_mM": 0.18},
]
sys_kin = apply_kinetic_table(base_sys, kinetics, default_x_mM=0.188)

# 3. 执行闭环动态仿真（针对 GEM 推荐使用 implicit_euler 与对数空间 ODE）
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

基准测试 CSV（`results/phase3/`）的输出字段涵盖：模型或物种 ID、动力学模式或来源、扫描参数（`o2_cap`、`shock_frac`、`R_scale` 等）、`converged`、`control_effort`、`atp_undershoot`（`= 1 - key_state_min_post`）、`settling_time_2pct`、`max_slack` 以及 `elapsed_sec`。各文件的完整字段模式见[数据集卡片](results/phase3/dataset_card_OpenFEC_Bench.zh-CN.md)。

## 结果摘要

下表汇总了重新生成的 `v0.2.0` 完整基准结果（启用 `ode_space="log"`、修复 `-diag(bc)` Jacobian 与 MPC 预测时域索引、采用 NADH 修补后的 CatPred 预测与真实的 `e_coli_core` IPOPT NLP 求解）。详细数据表、图表、统计置信区间与检验、生化 QA 审计结果及文献依据分别见 [docs/RESULTS.zh-CN.md](docs/RESULTS.zh-CN.md)、[docs/STATISTICAL_ANALYSIS.zh-CN.md](docs/STATISTICAL_ANALYSIS.zh-CN.md)、[docs/BIOCHEM_QA_AUDIT.zh-CN.md](docs/BIOCHEM_QA_AUDIT.zh-CN.md) 与 [docs/LITERATURE_AND_BENCHMARK_GROUNDING.zh-CN.md](docs/LITERATURE_AND_BENCHMARK_GROUNDING.zh-CN.md)。

| 实验 | 核心结果 |
|---|---|
| 可扩展性（`phase3_scalability`，20 行） | `iIT341`：单步耗时由 `1,494.0 ms`（Van Loan）降至 `93.7 ms`（`linear`）/ `93.3 ms`（`log`），提速 `16.0x`；峰值内存由 `119.5 MB` 降至 `14.5 MB`（降低 `8.3x`）。`iJN1463_rich`（`n_v` = 1,026，`nz_qp` = 8,188）：单步 `141.9 ms`（`linear`）/ `142.9 ms`（`log`），峰值内存 `38.2 MB`。收敛的隐式欧拉算例相对于 `nz_qp`（`n = 14`）呈近线性扩展：`b = 1.034`（`[0.88, 1.19]`，`R^2 = 0.946`） |
| 对数空间 ODE 积分器（`ode_space="log"`） | 精确稀疏解析对数 Jacobian 严格保持 `x > 0`；在刚性近零分数 `H_A` 通路上收敛 `3/3`（线性空间为 `0/3`）；在收敛的 `iSB619` 算例上平均提速 `4.83x`；将 14 物种双轨基准评测总收敛率由 `83.12%` 提升至 `91.96%` |
| `iCH360` COBRA-k 对比（126 点） | 平均/最大生物量：pFBA `0.5745/0.8380`、LP `0.5725/0.8351`、NLP `0.3378/0.6848`（NLP/LP 比值 `0.5901 [0.5354, 0.6411]`，下降 `41.0%`，Wilcoxon `p = 5.90e-22`）。`126/126` 均达 `optimal_kappa_gamma`；FEC-MPC 收敛率 **100.0%** `[97.04%, 100.00%]` |
| `e_coli_core` COBRA-k 对比（486 点） | **486/486 全部达到 `optimal_kappa_gamma`**（`cobrak_native_nlp`，结合 `ecoli_core_drg0.json` 与 `ecoli_core_variability_dict.json`）：平均生物量 pFBA `0.5657`、LP `0.5644`、NLP `0.5644`；FEC-MPC 收敛率 **100.0%** `[99.22%, 100.00%]` |
| 五种动力学参数来源对比，`e_coli_core` 与 `iML1515`（`iCH360` $K_m$） | 全部 `1,175` 次运行 **100.0% 收敛**（确定性各组 `n = 25`，`catpred_uq` 为 `1,050`）。汇总中位控制代价：`ich360_exp_ref` `0.2711`、`catpred_mean` `0.2669`（配对比值 `0.985 [0.981, 1.081]`，BH `q = 0.0046`；按模型分层后 `e_coli_core` `-1.6%`、`q = 0.0001`，`iML1515` `+13.1%`、`q = 0.0024`）、`gotenzymes2` `0.1678`（配对比值 `0.619 [0.547, 0.923]`，`q = 1.49e-7`）、`ideal_ha1` `0.2076` |
| 14 物种双轨基准评测（2,240 任务） | 总收敛率 **91.96%** `[90.77%, 93.02%]`（`2,060/2,240`）；12/14 模型达 `98.1%–100.0%`（`iIT341` `98.1%`、`iYO844` `100.0%`、`e_coli_core` `100.0%`、`iNF517` `86.9%`、`iSB619` `2.5%`） |
| *E. coli* 湿实验数据锚定 | Ishii 2007（`n = 33` 条通量）：`iCH360` `r = 0.990`，MAE `6.43%`。Yao 2011 恒化器：pFBA 生长速率对稀释率 `D` 的相关系数 `r = 0.999` |

`v0.2.0` 运行规模总计：`53,627` 条 Phase 3 结构化扫描唯一记录（含 `5,600` 均匀跨物种 + `2,240` 双轨 + `18,000` 4D 立方体 + `6,000` CatPred + `20,000` 辅助 + `126` `iCH360` 与 `486` `e_coli_core` COBRA-k + `1,175` 五种动力学参数来源对比），加上 `350` 条 Track 2 Pareto 记录，共 **`53,977` 次唯一运行**；另含 `20` 条可扩展性计时记录与 `42` 条 SciML 闭环轨迹。

## 适用范围与局限性

- **双轨收敛边界**：12/14 物种的双轨收敛率达 `98.1%–100.0%`（`iNF517` 为 `86.9%`，`iSB619` 为 `2.5%`）。在 `iSB619` 中，较大的 ATPM 冲击（`shock_frac >= 0.08`）在恒定消耗项 `Sw @ w` 驱动下会在有限时间内耗尽 `f6p_c`（`PFK` 通量达 846），此时积分中止反映的是物理不可行性，而非求解器故障。
- **湿实验数据锚定范围**：目前的湿实验锚定（Ishii、Yao、Millard）仅覆盖 *E. coli*，尚未对其余 13 个物种开展实验验证；面向 *S. cerevisiae*、*B. subtilis*、*P. putida* 与人红细胞的人工校审多物种验证蓝图见 [docs/LITERATURE_AND_BENCHMARK_GROUNDING.zh-CN.md](docs/LITERATURE_AND_BENCHMARK_GROUNDING.zh-CN.md)。
- **五种动力学参数来源对比的样本量与约束**：该对比在固定 `u_max` 的条件下仅改变 $K_m$ 弹性系数，确定性分组样本量较小（汇总 `n = 25`，其中 `e_coli_core` 15、`iML1515` 10；`catpred_uq` 为 1,050）。按模型分层的 95% bootstrap 置信区间与 BH-FDR 检验详见 [docs/STATISTICAL_ANALYSIS.zh-CN.md](docs/STATISTICAL_ANALYSIS.zh-CN.md)。
- **跨物种域间对比**：在配对收敛样本上，`GotEnzymes2 / topology` 控制代价比例在 `iMM904` 为 `0.495 [0.372, 0.684]`、在 `iAB_RBC_283` 为 `0.711 [0.580, 0.872]`，而细菌模型则呈双向分布（`0.595`–`1.095`）。物种级真核生物 vs 细菌 Mann-Whitney U 检验给出 `p = 0.0606`（`n_Euk = 2`，统计效能不足），尚不足以确立域间差异。
- **生化数据 QA 审计**（[docs/BIOCHEM_QA_AUDIT.zh-CN.md](docs/BIOCHEM_QA_AUDIT.zh-CN.md)）：`v0.1.0-alpha` 中的 `nadh_c` 氧化还原错配与 Yeast9 `substrate_bare="s"` 折叠问题已在 `track2/` 中修复，相关输入已重新生成，CatPred 预测也已完成增量修补（Track 2 `7+7` + OpenBiGG `156+146`）。对于审计发现的 1 例 `GotEnzymes2` `kcat` 离群值（`STM_v1_0` `TKT2` `104,000 s^-1`，未参与仅 $K_m$ 扫描），已提供可选参数 `--max-kcat-s1` 进行阈值过滤。
- **非预测模型榜单**：本项目并非酶动力学参数预测排行榜；CatPred、GotEnzymes2 与 `iCH360` 仅作为下游闭环仿真的参数输入。

## 可复现性

`data/external/` 中的标准化外部数据表**已预构建并提交至仓库**，因此单元测试、湿实验验证、统计分析、离线 QA 审计与发布打包均可完全离线运行。

| 任务 | 命令 | 前置依赖 | 主要产物 |
|---|---|---|---|
| 单元测试 | `python -W default -m unittest discover -s tests -v` | 核心依赖，离线（`pytest`/`ruff` 需 `[dev]`） | 测试通过/失败报告 |
| 小型原型验证 | `python run_phase0_demo.py` | `[plot]`，离线 | `results/phase0_*.{png,json}` |
| 获取 / 重建外部数据表 | `python scripts/fetch_external_benchmarks.py`, `python scripts/build_external_tables.py` | `[data]` + 联网（`data/external/` 已预构建；完整重建还需 `data/cache/` 中的 Park 2016 `.mat` 与 MetaNetX `chem_xref.tsv`，或传入 `--skip-missing-cache`） | `data/external/*` |
| 湿实验数据验证（Ishii、Yao、Millard） | `python scripts/validate_exp_ecoli.py` | `[plot]`，离线 | `results/phase3/exp_validation_{summary.json,anchoring.png}`（支持 `--out-dir`） |
| 统计置信区间与 FDR 报告 | `python scripts/compute_benchmark_stats.py` | 核心依赖，离线 | `results/phase3/statistical_rigor_summary.json`、`docs/STATISTICAL_ANALYSIS{,.zh-CN}.md` |
| 生化数据 QA 审计 | `python scripts/audit_biochem_data.py [--live]` | 核心依赖，离线（安装 `[biochem]`/`rdkit` 可启用完整 SMILES/InChIKey 与 pH 7.4 检查；可选 `--live` 通过 HTTPS 直连 PubChem PUG-REST 与 UniProtKB REST） | `results/biochem_qa_report.json`（支持 `--output`） |
| 打包数据集发布目录 | `python scripts/pack_hf_release.py [--out-dir hf_release/OpenFEC-Bench]` | 核心依赖，离线 | `hf_release/OpenFEC-Bench/` 与 `manifest.json` |

基准扫描驱动脚本包括 `sweep_phase1.py`、`sweep_phase2.py`、`sweep_phase3.py`、`bridge_track2_fec.py`，以及端到端自动化脚本 `scripts/run_gcp_v02_rerun.sh`（底层辅助模块位于 `openfec/phase3_extra.py` 与 `openfec/multispecies.py`）。`v0.2.0` 完整基准套件在 16-vCPU Debian 12 Linux 虚拟机上重新生成（`IPOPT 3.14.20 + MUMPS`、`GLPK`、`ode_space="log"`）；详见 [docs/RESULTS.zh-CN.md](docs/RESULTS.zh-CN.md) 与 `scripts/run_gcp_v02_rerun.sh`。

## 仓库结构

```text
openfec/               FEC-MPC 求解引擎、COBRApy 适配器、COBRA-k 桥接、动力学、统计、QA 与绘图模块
examples/              独立的自定义 GEM 快速开始命令行示例（quickstart_custom_gem.py）
scripts/               外部数据获取/构建、湿实验验证、统计分析、生化 QA 审计、发布打包与 GCP 自动化脚本
track2/                GPR / UniProt / PubChem 映射工具与 OpenBiGG 动力学流水线
data/                  已提交的外部人工校审数据表（见 data/README.zh-CN.md）与 Track 2 / OpenBiGG 输入
results/               CSV/JSON/NPZ/PNG 基准输出与 HuggingFace 数据集卡片
docs/                  详细结果报告、统计分析、生化 QA 审计与文献依据
tests/                 单元测试、回归测试与双语文档测试
run_phase0_demo.py     Phase 0 小型原型验证脚本
sweep_phase1.py        Phase 1 COBRApy 稳态与控制扫描驱动
sweep_phase2.py        Phase 2 O2 图谱与动力学敏感性扫描驱动
sweep_phase3.py        Phase 3 跨物种、COBRA-k、五种动力学来源与可扩展性扫描驱动
bridge_track2_fec.py   Track 2 Pareto 前沿与五种动力学来源 FEC 桥接驱动
```

## 第三方数据

`data/external/` 中的人工校审数据表源自公开发表的数据集（Park 2016、Bennett 2009、iCH360、GotEnzymes2、Ishii 2007、Yao 2011、Millard 2021）。各数据集的来源与许可协议详见 [data/README.zh-CN.md](data/README.zh-CN.md)。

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

核心参考文献：Xiao, Li & Doyle (2023), *Flux exponent control predicts metabolic dynamics from network structure*, ACC 2023 (`10.23919/ACC55779.2023.10156281`); Ebrahim et al. (2013), COBRApy, *BMC Systems Biology* 7:74 (`10.1186/1752-0509-7-74`); Bekiaris & Klamt (2026), COBRA-k, *Science Advances* 12(4):eaeb3022 (`10.1126/sciadv.aeb3022`); Corrao et al. (2025), `iCH360`, *PLOS Computational Biology* 21(10):e1013564 (`10.1371/journal.pcbi.1013564`); Boorla & Maranas (2025), CatPred, *Nature Communications* 16:2072 (`10.1038/s41467-025-57215-9`); Lyu et al. (2026), GotEnzymes2, *Nucleic Acids Research* 54(D1):D583–D592 (`10.1093/nar/gkaf1053`)。完整已核验的 DOI/PMID 列表见 [CITATION.cff](CITATION.cff)、[data/README.zh-CN.md](data/README.zh-CN.md) 与 [docs/LITERATURE_AND_BENCHMARK_GROUNDING.zh-CN.md](docs/LITERATURE_AND_BENCHMARK_GROUNDING.zh-CN.md)。

临时许可：保留所有权利（All Rights Reserved），仅限非商业学术查看与评估（以英文原版 [LICENSE](LICENSE) 为准）；项目成熟后计划转为更宽松的开源许可。第三方数据集均保留其各自原有的许可协议。
