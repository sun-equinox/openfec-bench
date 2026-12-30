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

状态：`v0.2.0`，目前**处于积极开发与持续验证阶段**（已使用 `ode_space="log"`、修复 `-diag(bc)` Jacobian 与 MPC 预测时域索引、真实的 `e_coli_core` IPOPT NLP 以及 NADH 修补后的 CatPred 输入重新生成完整基准套件）。文件模式与结果仍可能演进；临时许可：保留所有权利（All Rights Reserved），仅限非商业学术查看与评估（以英文原版 [LICENSE](LICENSE) 为准）；项目成熟后计划放宽为更宽松的开源许可。

**OpenFEC-Bench** 将通量指数控制（Flux Exponent Control，FEC；Xiao, Li & Doyle, *ACC* 2023）扩展至 `COBRApy`/BiGG 基因组规模代谢模型（GEM）。本数据包提供表格化的基准扫描、闭环 SciML 轨迹、汇总 JSON 与图表，涵盖：

1. 跨越 14 个 BiGG 物种（细菌、古菌、真核生物）的跨物种闭环动态控制；
2. 稳态与闭环动力学对比（`COBRApy pFBA`、基于 `IPOPT 3.14.20` 的 `COBRA-k` LP/NLP 与 `FEC-MPC`）；
3. 在 `e_coli_core` 与 `iML1515` 上对上游 $K_m$ 来源的闭环敏感性（`ideal_ha1`、`ich360_exp_ref`、`ich360_exp_all`、`catpred_mean`、`catpred_uq`、`gotenzymes2`）；
4. 稀疏隐式欧拉（`linear` 与 `log`）相对稠密 Van Loan 离散化在最高至 `iJN1463_rich`（$n_v = 1,026$，$n_{z,\text{QP}} = 8,188$）上的扩展性对比。

---

## 数据集清单（`v0.2.0`）

以下文件均由 `scripts/pack_hf_release.py` 打包并在 `manifest.json` 中记录校验信息。

### 1. 结构化数据表（`data/`）

| 文件 | 行数 | 说明 |
|---|---:|---|
| `phase3_cross_species.csv` | 5,600 | 14 物种拓扑基线扫描（每物种均匀 400 任务网格；收敛率 `91.93%`） |
| `phase3_cross_species_dual.csv` | 2,240 | 14 物种双轨基准测试扫描（`topology` vs `gotenzymes2` + Park 2016 / Bennett 2009；收敛率 `91.96%`） |
| `phase3_ecoli_4d_cube.csv` | 18,000 | 4D `e_coli_core` 扰动与控制扫描（收敛率 `99.98%`） |
| `phase3_catpred_closedloop.csv` | 6,000 | CatPred UQ 集成闭环扫描（收敛率 `100.0%`） |
| `phase3_aux_ultra.csv` | 20,000 | 辅助系统参数扫描（收敛率 `80.62%`） |
| `phase3_cobrak_ich360.csv` | 126 | `iCH360` `pFBA` vs `COBRA-k` LP/NLP（`126/126` `optimal_kappa_gamma`，酶池 `0.224 g/gDW`）vs `FEC-MPC`（收敛率 `100.0%`） |
| `phase3_cobrak_threeway.csv` | 486 | `e_coli_core` 三方对比（`486/486` `optimal_kappa_gamma` IPOPT NLP vs `pFBA` vs `FEC-MPC`，收敛率 `100.0%`） |
| `phase3_fiveway_closedloop.csv` | 1,175 | `e_coli_core` 与 `iML1515` 五路动力学敏感性对比扫描（确定性每组 `n=25`，`catpred_uq` `1,050`；收敛率 `100.0%`） |
| `phase3_scalability.csv` | 20 | Van Loan vs 稀疏隐式欧拉（`linear` 与 `log`）耗时及峰值内存，最高至 `iJN1463_rich`（$n_v = 1,026$） |
| `track2_fiveway_metrics.csv` | 350 | 五路 Pareto 前沿指标（$K_m$ 弹性解耦，收敛率 `100.0%`） |
| `track2_threeway_metrics.csv` | 330 | 早期三路 Pareto 前沿指标（保留作溯源） |
| `ecoli_core_catpred_kinetics.csv` | 94 | 映射至 `e_coli_core` 的上游 CatPred 零样本预测（NADH 修补后） |

**唯一基准运行数**：`53,627` 条唯一的 Phase 3 结构化扫描行（`5,600 + 2,240 + 18,000 + 6,000 + 20,000 + 126 + 486 + 1,175`）加上 `350` 条 Track 2 五路 Pareto 行 = **`53,977` 次唯一运行**（不含 20 条可扩展性计时行、330 条旧版三路 Pareto 行及 94 条静态动力学映射行）。

### 2. SciML 轨迹归档（`data/`）
- `sciml_trajectories.npz` — `14` 条代表性闭环状态/控制轨迹（Phase 3 拓扑轨）。
- `sciml_trajectories_dual.npz` — `28` 条代表性双轨闭环轨迹（`14` 物种 × `{topology, gotenzymes2}`）。

### 3. 汇总、验证与图表（`data/`、`figures/`）
- JSON 汇总（`data/`）：`phase3_summary.json`、`phase3_stage2_summary.json`、`track2_summary.json`、`track2_fiveway_summary.json`、`exp_validation_summary.json`、`statistical_rigor_summary.json`。
- 图表（`figures/`）：`phase3_scalability.png`、`phase3_cobrak_ich360.png`、`phase3_cobrak_threeway.png`、`phase3_cross_species.png`、`phase3_cross_species_dual.png`、`track2_fiveway_pareto.png`、`track2_threeway_pareto.png`、`exp_validation_anchoring.png`。
- 完整性清单：`manifest.json` 记录每个打包文件的 `version`、`status`、字节大小、CSV 行数与 SHA-256 校验和。

---

## 列名说明

各动态扫描表共享的核心列（由 `simulate_fec` 的 `res["metrics"]` 字典导出，其原始键为 `converged`、`max_slack`、`max_x_min_violation`、`key_state_min_post`、`key_state_p2p_post`、`settling_time_2pct`、`control_effort`）：
- `converged` / `fec_converged`：布尔值；若每一步 MPC QP 均可行且 ODE 积分未中止则为 `True`。
- `control_effort` / `fec_control_effort`：所有有效时间步上积分的对数控制速率平方和 $\sum (\Delta \log u / \Delta t)^2 \Delta t$。
- `atp_undershoot` / `key_undershoot`：由扰动后窗口内的 `1 - key_state_min_post` 导出（当 `x_ref = 1` 时即 `1 - min(x_key / x_key,ref)`，例如 `from_cobra` 模型）。
- `settling_time_2pct` / `fec_settling_time`：扰动后关键状态持续保持在参考值 `2%` 误差带内的 2% 调节时间。
- `max_slack` / `fec_max_slack`：仿真期间 QP 使用的最大约束松弛量。
- `R_scale`：乘以控制代价矩阵 `R` 的标量权重。
- `shock_frac` / `atpm_shock_frac`：施加于 ATP 维持反应（或物种扰动反应）的阶跃扰动比例。
- `mean_eps`：各反应-底物对的平均米氏弹性系数（Michaelis-Menten elasticity）$\varepsilon = 1 / (1 + x / K_m)$。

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

- **`iSB619` 收敛限制**：12/14 物种现已收敛至 `98.1%–100.0%`（`iNF517` `86.9%`），而 `iSB619` 仍为 `2.5%`，原因是较大 ATPM 冲击（`shock_frac >= 0.08`）在恒定消耗项 `Sw @ w` 下会于有限时间内物理耗尽 `f6p_c`。
- **湿实验锚定范围**：实验通量/恒化器锚定（Ishii 2007、Yao 2011、Millard 2021）目前仅覆盖 *E. coli*。
- **单参数 $K_m$ 解耦**：五路闭环对比在固定 `u_max` 的前提下仅改变 $K_m$ 弹性系数。
- **非独立酶参数排行榜**：上游酶动力学（`CatPred`、`GotEnzymes2`、`iCH360`）仅作为评估下游动态控制的输入使用；若需酶参数基准，请直接引用并使用上游仓库。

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

**许可**：OpenFEC-Bench 原创代码与基准输出保留所有权利（**All Rights Reserved**），仅限非商业学术查看与评估（以英文原版 [LICENSE](LICENSE) 为准；项目成熟后计划放宽）。第三方上游数据集与模型（Park 2016、Bennett 2009、iCH360、GotEnzymes2、CatPred、Ishii 2007、Yao 2011、Millard 2021）受其各自原始许可协议约束；溯源详情见仓库内的 `data/README.zh-CN.md`（英文版：`data/README.md`）。
