# OpenFEC-Bench

**Language / 语言**: [English](README.md) | **简体中文**

状态：`v0.2.0`，目前**处于积极开发与持续验证阶段**（已使用修复后的 Jacobian/MPC、对数空间 ODE、真实的 `e_coli_core` COBRA-k IPOPT NLP 及 NADH 修补后的 CatPred 输入重新生成完整基准套件）。接口、数据模式与结果仍可能继续调整。临时许可：保留所有权利（All Rights Reserved），仅限非商业学术查看与评估（以英文原版 [LICENSE](LICENSE) 为准）；项目成熟后计划放宽为更宽松的开源许可。

OpenFEC-Bench 将通量指数控制（Flux Exponent Control，FEC；Xiao, Li & Doyle, ACC 2023）从手工构建的小型网络扩展到 COBRApy / BiGG 基因组规模代谢模型（GEM）。本项目提供：

- 将 COBRApy 模型编译为以 pFBA 参考态为中心的 FEC 系统的编译器；
- 稀疏隐式欧拉（implicit-Euler）OSQP 模型预测控制（MPC）求解器（`openfec/core.py`），作为稠密 Van Loan 离散化的高效替代方案，并提供可选的对数空间 ODE 积分器（`ode_space="log"`）以严格保证正值性 `x = exp(z) > 0`；
- 稳态求解器（pFBA、COBRA-k LP/NLP）与闭环 FEC-MPC 动力学的系统对比；
- 覆盖多种动力学参数来源、14 个 BiGG 物种及 ATP 需求扰动的闭环扫描，并配套 bootstrap/FDR 统计分析（`openfec/stats.py`）与生化数据质量审计（`openfec/biochem_qa.py`）。

## 数学表述

代谢物状态 `x` 与酶控制输入 `u` 按 `dx/dt = S v(x, u) + S_w w(t)` 演化，其中通量 `v = v_std * exp(H_A log x + H_B log u)`。`H_A` 保存通量对代谢物的指数（仅拓扑基线中 `H_A = 1`），`H_B` 保存对控制输入的指数。在米氏动力学下，浓度为 `x` 的底物对应的指数即米氏弹性系数（Michaelis-Menten elasticity）`eps = 1 / (1 + x / K_m)`，因此对于部分饱和的酶有 `H_A < 1`。

控制器在有限预测时域内最小化 `log x` 的二次跟踪代价 `Q` 与 `R * ||du||^2`，受约束于 `u_min <= u <= u_max` 及 `x >= x_min`。报告的指标如下：

| 指标 | 定义 |
|---|---|
| `control_effort` | 扰动后窗口内累计的加权控制代价（control effort） |
| `atp_undershoot` | 扰动后的 ATP 下冲幅度 `1 - min(x_ATP / x_ATP,ref)` |
| `settling_time_2pct` | 扰动后关键状态持续保持在参考值 2% 误差带内的 2% 调节时间 |
| `converged` | 每一步 QP 均可行且积分未发生中止 |
| `max_slack` | QP 使用的最大约束松弛量 |

`R_scale` 用于缩放控制代价权重 `R`；`shock_frac` 表示扰动（如 ATP 维持消耗）的阶跃比例。

## 安装

```bash
pip install -e .                    # core: numpy, scipy, cobra, osqp
pip install -e ".[plot,data,cobrak,dev]"   # optional extras
```

可选依赖：`plot`（matplotlib）、`data`（pandas 及数据获取工具）、`cobrak`（用于非线性热力学求解的 COBRA-k 与 IPOPT）、`dev`（测试工具）。下文报告的 COBRA-k 运行使用 IPOPT 3.14.20 + MUMPS。

## 快速开始

```python
import cobra, numpy as np
from openfec import from_cobra, simulate_fec

model = cobra.io.load_model("e_coli_core")
sys_ = from_cobra(model, name="e_coli_core", disturbance_reactions=("ATPM",), disturbance_step=0.5)
i_atp = sys_.metadata["state_index"]["atp_c"]
res = simulate_fec(sys_, Q=np.full(sys_.nx, 0.05), R=np.full(sys_.nu, 1.0), t_init=-0.2, t_end=1.3,
                   dt=0.05, T_horizon=0.3, key_state_idx=i_atp, discretization="implicit_euler")
print(res["metrics"]["converged"], res["metrics"]["control_effort"], res["metrics"]["settling_time_2pct"])
```

可运行示例见 `examples/quickstart_custom_gem.py`。`simulate_fec` 返回轨迹数据（`t`、`x`、`u`、`v`、`w`）以及包含上述指标列的 `metrics` 字典。

基准测试 CSV（`results/phase3/`）的输出列包括：模型或物种 ID、动力学模式或来源、扫描参数（`o2_cap`、`shock_frac`、`R_scale` 等）、`converged`、`control_effort`、`atp_undershoot`、`settling_time_2pct`、`max_slack`、`elapsed_sec`。各文件的详细字段说明见[数据集卡片](results/phase3/dataset_card_OpenFEC_Bench.zh-CN.md)。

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

| 任务 | 命令 |
|---|---|
| 单元测试 | `python -W default -m unittest discover -s tests -v` |
| 小型原型检查 | `python run_phase0_demo.py` |
| 获取 / 构建外部数据表 | `python scripts/fetch_external_benchmarks.py`, `python scripts/build_external_tables.py` |
| 湿实验验证（Ishii、Yao、Millard） | `python scripts/validate_exp_ecoli.py` |
| 统计置信区间与 FDR 报告 | `python scripts/compute_benchmark_stats.py` |
| 生化数据 QA 审计（可选 `--live`） | `python scripts/audit_biochem_data.py` |
| 打包数据集发布目录 | `python scripts/pack_hf_release.py [--out-dir hf_release/OpenFEC-Bench]` |

扫描驱动脚本位于 `openfec/phase3_extra.py` 与 `openfec/multispecies.py`；完整扫描在多核并行工作进程上完成。

## 仓库结构

```text
openfec/    FEC-MPC engine, COBRApy adapter, COBRA-k bridge, data loaders, plotting
scripts/    external data fetch/build, experimental validation, release packer
track2/     GPR/UniProt/PubChem mapping helpers
data/       external curated tables (see data/README.zh-CN.md)
results/    CSV/JSON/NPZ/PNG outputs and dataset card
docs/       detailed results, draft community posts
tests/      unit tests
```

## 第三方数据

`data/external/` 中的整理表源自已公开发表的数据集（Park 2016、Bennett 2009、iCH360、GotEnzymes2、Ishii 2007、Yao 2011、Millard 2021）。来源与许可说明见 [data/README.zh-CN.md](data/README.zh-CN.md)。

## 引用与许可

```bibtex
@misc{openfecbench2026,
  title = {OpenFEC-Bench: Flux Exponent Control Benchmark for Genome-Scale Metabolic Models},
  year  = {2026},
  note  = {Version 0.2.0}
}
```

核心参考文献：Xiao, Li & Doyle (2023), *Flux exponent control predicts metabolic dynamics from network structure*, ACC 2023 (`10.23919/ACC55779.2023.10156281`); Ebrahim et al. (2013), COBRApy, *BMC Systems Biology* 7:74 (`10.1186/1752-0509-7-74`); Bekiaris & Klamt (2026), COBRA-k, *Science Advances* 12(4):eaeb3022 (`10.1126/sciadv.aeb3022`); Corrao et al. (2025), `iCH360`, *PLOS Computational Biology* 21(10):e1013564 (`10.1371/journal.pcbi.1013564`); Boorla & Maranas (2025), CatPred, *Nature Communications* 16:2072 (`10.1038/s41467-025-57215-9`); Lyu et al. (2026), GotEnzymes2, *Nucleic Acids Research* 54(D1):D583–D592 (`10.1093/nar/gkaf1053`)。完整已核验的 DOI/PMID 见 [CITATION.cff](CITATION.cff)、[data/README.zh-CN.md](data/README.zh-CN.md) 与 [docs/LITERATURE_AND_BENCHMARK_GROUNDING.zh-CN.md](docs/LITERATURE_AND_BENCHMARK_GROUNDING.zh-CN.md)。

许可：保留所有权利（All Rights Reserved），仅限非商业学术查看与评估（以英文原版 [LICENSE](LICENSE) 为准；当前版本处于积极开发阶段，项目成熟后计划放宽为更宽松的开源许可）。第三方数据集保留其各自原有的许可协议。
