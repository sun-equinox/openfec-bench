---
license: other
license_name: all-rights-reserved-academic-eval
license_link: LICENSE
task_categories:
- time-series-forecasting
- tabular-regression
tags:
- biology
- systems-biology
- metabolic-control
- mpc
- sciml
- flux-exponent-control
- cobrak
- bigg
version: 0.2.0
---

# OpenFEC-Bench（`v0.2.0`）

**Language / 语言**: [English](dataset_card_OpenFEC_Bench.md) | **简体中文**

状态：`v0.2.0`，仍处于持续开发与验证阶段。本版本基于 `ode_space="log"`、修复后的 `-diag(bc)` Jacobian 与 MPC 预测时域索引、真实的 `e_coli_core` IPOPT NLP 求解结果以及 NADH 修补后的 CatPred 输入，重新生成了完整基准套件。文件模式与结果仍可能随版本迭代演进。临时许可：保留所有权利（All Rights Reserved），仅限非商业学术查看与评估（以英文原版 [LICENSE](LICENSE) 为准）；项目成熟后计划转为更宽松的开源许可。

**OpenFEC-Bench** 将通量指数控制（FEC；Xiao, Li & Doyle, *ACC* 2023）扩展至 `COBRApy`/BiGG 基因组规模代谢模型（GEM）。本数据包汇集了结构化基准扫描表、闭环 SciML 轨迹、汇总 JSON 与可视化图表，涵盖四大核心维度：

1. 跨越 14 个 BiGG 物种（涵盖细菌、古菌与真核生物）的跨物种闭环动态控制；
2. 稳态与闭环动态响应对比（`COBRApy pFBA`、基于 `IPOPT 3.14.20` 的 `COBRA-k` LP/NLP 以及 `FEC-MPC`）；
3. `e_coli_core` 与 `iML1515` 上针对上游 $K_m$ 参数来源的闭环敏感性评测（`ideal_ha1`、`ich360_exp_ref`、`ich360_exp_all`、`catpred_mean`、`catpred_uq`、`gotenzymes2`）；
4. 稀疏隐式欧拉离散化（`linear` 与 `log`）与稠密 Van Loan 离散化在最高至 `iJN1463_rich`（$n_v = 1,026$，$n_{z,\text{QP}} = 8,188$）规模下的扩展性对比。

---

## 数据集清单（`v0.2.0`）

以下全部文件均由 `scripts/pack_hf_release.py` 打包生成，并在 `manifest.json` 中完成完整性校验。

### 1. 结构化数据表（`data/`）

| 文件 | 行数 | 说明 |
|---|---:|---|
| `phase3_cross_species.csv` | 5,600 | 14 物种拓扑基线扫描（每物种均匀 400 任务网格；收敛率 `91.93%`） |
| `phase3_cross_species_dual.csv` | 2,240 | 14 物种双轨基准评测扫描（`topology` vs `gotenzymes2` + Park 2016 / Bennett 2009；收敛率 `91.96%`） |
| `phase3_ecoli_4d_cube.csv` | 18,000 | 4D `e_coli_core` 扰动与控制参数扫描（收敛率 `99.98%`） |
| `phase3_catpred_closedloop.csv` | 6,000 | CatPred UQ 集成闭环扫描（收敛率 `100.0%`） |
| `phase3_aux_ultra.csv` | 20,000 | 辅助系统参数扫描（收敛率 `80.62%`） |
| `phase3_cobrak_ich360.csv` | 126 | `iCH360` 对比：`pFBA` vs `COBRA-k` LP/NLP（`126/126` `optimal_kappa_gamma`，总酶池 `0.224 g/gDW`）vs `FEC-MPC`（收敛率 `100.0%`） |
| `phase3_cobrak_threeway.csv` | 486 | `e_coli_core` 三方对比（`486/486` `optimal_kappa_gamma` IPOPT NLP vs `pFBA` vs `FEC-MPC`，收敛率 `100.0%`） |
| `phase3_fiveway_closedloop.csv` | 1,175 | `e_coli_core` 与 `iML1515` 五种动力学参数来源闭环敏感性扫描（确定性各组 `n=25`，`catpred_uq` 为 `1,050`；收敛率 `100.0%`） |
| `phase3_scalability.csv` | 20 | 稠密 Van Loan 与稀疏隐式欧拉（`linear` 与 `log`）单步耗时及峰值内存对比，最高至 `iJN1463_rich`（$n_v = 1,026$） |
| `track2_fiveway_metrics.csv` | 350 | 五种动力学来源 Pareto 前沿指标（$K_m$ 弹性解耦，收敛率 `100.0%`） |
| `track2_threeway_metrics.csv` | 330 | 早期三方 Pareto 前沿指标（保留作版本溯源） |
| `ecoli_core_catpred_kinetics.csv` | 94 | 映射至 `e_coli_core` 的上游 CatPred 零样本预测表（已完成 NADH 修补） |

**唯一基准运行数**：`53,627` 条 Phase 3 结构化扫描唯一记录（`5,600 + 2,240 + 18,000 + 6,000 + 20,000 + 126 + 486 + 1,175`）加上 `350` 条 Track 2 五种动力学来源 Pareto 记录，共 **`53,977` 次唯一运行**（不计入 20 条可扩展性计时行、330 条旧版三方 Pareto 行及 94 条静态动力学映射行）。

### 2. SciML 轨迹归档（`data/`）
- `sciml_trajectories.npz` — `14` 条代表性闭环状态与控制轨迹（Phase 3 拓扑基线轨）。
- `sciml_trajectories_dual.npz` — `28` 条代表性双轨闭环轨迹（`14` 物种 × `{topology, gotenzymes2}`）。

### 3. 汇总、验证与图表（`data/`、`figures/`）
- JSON 汇总（`data/`）：`phase3_summary.json`、`phase3_stage2_summary.json`、`track2_summary.json`、`track2_fiveway_summary.json`、`exp_validation_summary.json`、`statistical_rigor_summary.json`。
- 图表（`figures/`）：`phase3_scalability.png`、`phase3_cobrak_ich360.png`、`phase3_cobrak_threeway.png`、`phase3_cross_species.png`、`phase3_cross_species_dual.png`、`track2_fiveway_pareto.png`、`track2_threeway_pareto.png`、`exp_validation_anchoring.png`。
- 完整性清单：`manifest.json` 记录了每个打包文件的 `version`、`status`、字节大小、CSV 行数与 SHA-256 校验和。

---

## 字段说明

各动态扫描表共享的核心指标列均源自 `simulate_fec` 返回的 `res["metrics"]` 字典（原始键包括 `converged`、`max_slack`、`max_x_min_violation`、`key_state_min_post`、`key_state_p2p_post`、`settling_time_2pct`、`control_effort`）：
- `converged` / `fec_converged`：布尔值；若每一步 MPC QP 均可行且 ODE 积分未中途终止，则为 `True`。
- `control_effort` / `fec_control_effort`：控制代价，即所有有效仿真步上对数控制变化率平方的时间积分 $\sum (\Delta \log u / \Delta t)^2 \Delta t$。
- `atp_undershoot` / `key_undershoot`：ATP 跌落幅度，由扰动后窗口内的 `1 - key_state_min_post` 导出（对于 `from_cobra` 模型，`x_ref = 1`，即等价于 `1 - min(x_key / x_key,ref)`）。
- `settling_time_2pct` / `fec_settling_time`：2% 调节时间，即扰动发生后关键状态进入并持续保持在参考值 `2%` 误差带内所需的时间。
- `max_slack` / `fec_max_slack`：最大约束松弛量，即仿真过程中 QP 使用的最大松弛变量值。
- `R_scale`：控制代价矩阵 `R` 的标量缩放权重。
- `shock_frac` / `atpm_shock_frac`：施加于 ATP 维持反应（或对应物种扰动反应）的相对阶跃扰动幅度。
- `mean_eps`：各反应-底物对上的平均米氏动力学弹性系数（Michaelis-Menten elasticity）$\varepsilon = 1 / (1 + x / K_m)$。

---

## 快速加载示例

```python
import numpy as np
import pandas as pd

df_ich = pd.read_csv("data/phase3_cobrak_ich360.csv")
print(df_ich["cobrak_nlp_status"].value_counts())

df_dual = pd.read_csv("data/phase3_cross_species_dual.csv")
print(df_dual.groupby("kinetics_mode")["converged"].mean())

df_5w = pd.read_csv("data/phase3_fiveway_closedloop.csv")
print(df_5w.groupby("kinetics_source")[["control_effort", "atp_undershoot"]].median())

traj = np.load("data/sciml_trajectories_dual.npz", allow_pickle=True)
print("Trajectory keys:", len(traj.files), traj.files[:5])
```

---

## 已知局限性（`v0.2.0`）

- **`iSB619` 收敛边界**：目前 12/14 物种收敛率已达 `98.1%–100.0%`（`iNF517` 为 `86.9%`），而 `iSB619` 仍为 `2.5%`；原因在于较大 ATPM 冲击（`shock_frac >= 0.08`）在恒定消耗项 `Sw @ w` 下会在有限时间内物理耗尽 `f6p_c`。
- **湿实验数据锚定范围**：目前的实验通量与恒化器锚定（Ishii 2007、Yao 2011、Millard 2021）仅覆盖 *E. coli*。
- **单参数 $K_m$ 解耦**：五种动力学参数来源的闭环对比在固定 `u_max` 的条件下仅改变 $K_m$ 弹性系数。
- **非独立酶参数榜单**：上游酶动力学参数（`CatPred`、`GotEnzymes2`、`iCH360`）仅作为下游闭环动态控制的评测输入；如需酶参数预测基准，请直接引用并使用对应上游仓库。

---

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

**许可**：OpenFEC-Bench 原创代码与基准输出采用临时许可：保留所有权利（All Rights Reserved），仅限非商业学术查看与评估（以英文原版 [LICENSE](LICENSE) 为准）；项目成熟后计划转为更宽松的开源许可。第三方上游数据集与模型（Park 2016、Bennett 2009、iCH360、GotEnzymes2、CatPred、Ishii 2007、Yao 2011、Millard 2021）继续受其各自原始许可协议约束；溯源详情见仓库中的 `data/README.zh-CN.md`（英文版：`data/README.md`）。
