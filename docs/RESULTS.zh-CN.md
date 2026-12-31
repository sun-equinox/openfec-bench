# OpenFEC-Bench 结果报告（`v0.2.0`）

**Language / 语言**: [English](RESULTS.md) | **简体中文**

> **v0.2.0 状态**：`v0.2.0` 仍处于持续开发与验证阶段（临时许可：保留所有权利（All Rights Reserved），仅限非商业学术查看与评估（以英文原版 [LICENSE](../LICENSE) 为准）；项目成熟后计划转为更宽松的开源许可）。全部 Phase 3 闭环动态结果表，以及 Track 2 与 OpenBiGG 的 NADH 修补预测，均已在 16-vCPU Debian 12 Linux 虚拟机上重新生成。重跑环境采用 `IPOPT 3.14.20 + MUMPS`、`GLPK` 与 `ode_space="log"`，并修复了 `-diag(bc)` Jacobian 及 MPC 预测时域索引问题，彻底消除了 `v0.1.0-alpha` 快照中的勘误。

`v0.2.0` 唯一运行规模总计：`53,627` 条 Phase 3 结构化扫描记录（其中 `phase3_cross_species.csv` 为每个物种采用规整的 `400` 任务网格）加上 `350` 条 Track 2 五种动力学来源 Pareto 记录，共计 **`53,977` 次唯一运行**；另包含 `20` 条可扩展性计时记录与 `42` 条 SciML 闭环轨迹（`14` 条单轨 + `28` 条双轨）。

---

## 1. 稀疏隐式欧拉离散化可扩展性

在 `openfec/core.py` 中，采用稀疏隐式欧拉离散化的 `OSQP` 模型预测控制（MPC）公式替代稠密 Van Loan 矩阵指数离散化，可显著压缩跨 BiGG 模型的单步求解耗时与内存占用（`results/phase3/phase3_scalability.csv`，共 20 行，同时涵盖 `ode_space="linear"` 与 `ode_space="log"`）：

- 在 `iIT341`（$n_x = 280, n_v = 289$）上，单步平均耗时由 `1,494.0 ms`（Van Loan）降至 `93.7 ms`（稀疏隐式欧拉 `linear`）/ `93.3 ms`（`log`），提速 `16.0x`；峰值内存由 `119.5 MB` 降至 `14.5 MB`（降低 `8.3x`）。
- 在 `iJN1463_rich`（$n_x = 730, n_v = 1,026, n_z^{\text{QP}} = 8,188$）上，稀疏隐式欧拉单步耗时为 `141.9 ms/step`（`linear`）与 `142.9 ms/step`（`log`），峰值内存 `38.2 MB`，表明对数空间 ODE 积分几乎不引入额外计算开销。
- 将收敛的隐式欧拉运行（`n = 14`）相对于 QP 决策变量维度 `nz_qp` 进行幂律拟合，可消除富营养培养基模型采用较短预测时域（`N = 3` vs `5`）带来的混淆，结果呈近线性扩展：`b = 1.034`（95% Student-t CI `[0.88, 1.19]`，`R^2 = 0.946`；完整敏感性分析表见 [STATISTICAL_ANALYSIS.zh-CN.md](STATISTICAL_ANALYSIS.zh-CN.md)）。
- **对数空间常微分方程（ODE）积分器（`ode_space="log"`）**：借助精确稀疏解析对数 Jacobian `diag(e^-z) S diag(v) HA - diag(dz/dt)`，该积分器严格保持代谢物浓度正值性（`x > 0`），同时与默认 `ode_space="linear"` 的行为保持比特级一致。在刚性近零分数 `H_A` 通路（`H_A in {0.10, 0.12, 0.15}`）上，`log` 模式收敛 `3/3`（线性空间为 `0/3`）；在 14 物种双轨基准评测中，它将总收敛率由 `83.12%` 提升至 **`91.96%`**。

![Phase 3 Scalability](../results/phase3/phase3_scalability.png)

---

## 2. 稳态与闭环动态响应对比（`pFBA`、`COBRA-k`、`FEC-MPC`）

我们在 `(O2, ATPM)` 网格上对比了稳态求解基线（`COBRApy pFBA` 与基于 `IPOPT 3.14.20 + MUMPS` 的 `COBRA-k`）与闭环 `FEC-MPC`（`ode_space="log"`）：

| 模型 | 任务数 | 第二代后端 | 平均生物量（`pFBA` / `LP` / `NLP`） | FEC 收敛率 |
|---|---:|---|---|---:|
| `iCH360` | 126 | `cobrak_native_nlp`（`126/126` `optimal_kappa_gamma`） | `0.5745` · `0.5725` · `0.3378` | **100.0%** |
| `e_coli_core` | 486 | `cobrak_native_nlp`（`486/486` `optimal_kappa_gamma`） | `0.5657` · `0.5644` · `0.5644` | **100.0%** |

- **`iCH360`（`phase3_cobrak_ich360.csv`）**：复用已核验的 `126/126` `optimal_kappa_gamma` IPOPT 稳态解（`data/external/ich360_variability_dict.json`，总酶池 `0.224 g/gDW`）。非线性 `COBRA-k` NLP 相对 LP 使平均稳态生物量下降 `41.0%`（配对 NLP/LP 比值 `0.5901 [0.5354, 0.6411]`，Wilcoxon `p = 5.90e-22`，`max(NLP - LP) = 8.7e-9`）。重新生成的 `FEC-MPC`（`ode_space="log"`）收敛率达 **`100.0%`**（95% Wilson CI `[97.04%, 100.00%]`），且低氧条件下（`<=12` vs `>12`）的控制代价高出 `3.25x`（MWU `p = 7.00e-6`）。
- **`e_coli_core`（`phase3_cobrak_threeway.csv`）**：在 `v0.2.0` 中升级为预计算的 `data/external/ecoli_core_drg0.json`（覆盖 68/74 条代谢反应，91.9%）与 `data/external/ecoli_core_variability_dict.json`（414 个键）。全部 **`486/486`** 行均收敛至真实的 `optimal_kappa_gamma`（取代了 `v0.1.0-alpha` 中的 LP 回退），`FEC-MPC` 收敛率达 **`100.0%`**（`[99.22%, 100.00%]`），低氧 vs 高氧控制代价比例为 `2.99x`（MWU `p = 1.13e-14`）。

![COBRA-k iCH360 Comparison](../results/phase3/phase3_cobrak_ich360.png)

![COBRA-k e_coli_core Comparison](../results/phase3/phase3_cobrak_threeway.png)

---

## 3. 五种动力学参数来源的闭环敏感性对比

`phase3_fiveway_closedloop.csv`（`1,175` 个扫描任务，**`100.0%` 收敛**）与 `track2_fiveway_metrics.csv`（`350` 个 Pareto 任务）在固定 `u_max` 的前提下，基于 `iCH360` 导出的实验 $K_m$ 以及 NADH 修补后的 CatPred / GotEnzymes2 参数源，评估 `e_coli_core` 与 `iML1515` 上的 `FEC-MPC` 闭环表现。

| 动力学来源（`phase3_fiveway_closedloop`，汇总） | 任务数 | 收敛率 | 中位控制代价 `[95% Boot CI]` | 中位 ATP 跌落幅度 |
|---|---:|---:|---:|---:|
| `ich360_exp_ref`（人工校审湿实验，带文献引用的 $K_m$） | 25 | 100.0% | `0.2711 [0.0312, 0.5714]` | 0.2791 |
| `ich360_exp_all`（人工校审湿实验，全部 $K_m$） | 25 | 100.0% | `0.2710 [0.0322, 0.5706]` | 0.2792 |
| `catpred_mean`（零样本 AI 均值，NADH 修补） | 25 | 100.0% | `0.2669 [0.0337, 0.5625]` | 0.2776 |
| `catpred_uq`（AI 不确定性集成，NADH 修补） | 1,050 | 100.0% | `0.3464 [0.3125, 0.3769]` | 0.2762 |
| `gotenzymes2`（预计算数据库） | 25 | 100.0% | `0.1678 [0.0249, 0.4257]` | 0.2382 |
| `ideal_ha1`（拓扑基线，$H_A = 1$） | 25 | 100.0% | `0.2076 [0.0244, 0.4612]` | 0.2407 |

说明：
- **统计分析（[STATISTICAL_ANALYSIS.zh-CN.md](STATISTICAL_ANALYSIS.zh-CN.md)）**：在配对收敛样本（汇总 `n = 25`）上，`gotenzymes2` 相对 `ich360_exp_ref` 的控制代价比例为 `0.619 [0.547, 0.923]`（Wilcoxon BH `q = 1.49e-7`，`r_rb = -1.000`）。`catpred_mean` 相对 `ich360_exp_ref` 的汇总比例为 `0.985 [0.981, 1.081]`（`q = 0.0046`）；按模型分层后，在 `e_coli_core` 上为 `-1.6%`（`0.984 [0.981, 0.991]`，`q = 0.0001`），在 `iML1515` 上为 `+13.1%`（`1.131 [1.081, 1.169]`，`q = 0.0024`）。
- **生化数据 QA（[BIOCHEM_QA_AUDIT.zh-CN.md](BIOCHEM_QA_AUDIT.zh-CN.md)）**：`v0.1.0-alpha` 中的 `nadh_c` 氧化还原缺陷与 Yeast9 `substrate_bare="s"` 折叠问题已在 `track2/` 中修复，相关输入已重新生成，并在 `v0.2.0` 重跑前完成了 CatPred NADH 增量修补（Track 2 `7+7` + OpenBiGG `156+146`）。
- 联合 $k_{\text{cat}}$ 与蛋白质组分配耦合计划在后续版本中实现。

![Five-Way Downstream Kinetics Pareto](../results/track2/track2_fiveway_pareto.png)

---

## 4. 14 物种双轨基准评测与 *E. coli* 湿实验数据锚定

`phase3_cross_species_dual.csv`（覆盖细菌、古菌与真核生物 14 个 BiGG 物种，共 `2,240` 个任务，配套 `28` 条双轨 SciML 轨迹）系统对比了 `topology`（$H_A = 1$）与 `gotenzymes2` 动力学（结合 Park 2016 + Bennett 2009 代谢物浓度，域中位数回退值为 `ecoli = 0.188 mM`、`yeast = 0.277 mM`、`mammalian = 0.307 mM`）。

- **收敛率表现**：双轨总体收敛率由 `83.12%`（`v0.1.0-alpha`）提升至 **`91.96%`**（`2,060/2,240`，95% Wilson CI `[90.77%, 93.02%]`）。12/14 模型收敛率达 `98.1%–100.0%`（`e_coli_core` `100.0%`、`iYO844` `100.0%`、`iIT341` `98.1%`，其余 9 个模型均为 `100.0%`）；`iNF517` 为 `86.9%`，`iSB619` 为 `2.5%`（在较大冲击 `shock_frac >= 0.08` 下，恒定消耗项 `Sw @ w` 会在有限时间内耗尽 `f6p_c`）。
- **GotEnzymes2 vs topology 控制代价比例**：在配对收敛样本（[STATISTICAL_ANALYSIS.zh-CN.md](STATISTICAL_ANALYSIS.zh-CN.md)）上，`iMM904` 为 `0.495 [0.372, 0.684]`，`iAB_RBC_283` 为 `0.711 [0.580, 0.872]`，而细菌模型分布于 `0.595–1.095`（`iNF517` `0.595`、`iNJ661` `0.848`、`iHN637` `0.876`、`e_coli_core` `0.903`、`iIT341` `0.931`、`iML1515` `1.008`、`iYO844` `1.025`、`STM_v1_0` `1.044`、`iJN1463` `1.094`、`iYL1228` `1.095`）。物种级真核生物 vs 细菌 Mann-Whitney U 检验给出 `p = 0.0606`（`n_Euk = 2`，统计效能不足），域间差异尚不具确定性。
- ***E. coli* 湿实验数据锚定（`exp_validation_anchoring.png`）**：当前实验锚定仅覆盖 *E. coli*（面向 *S. cerevisiae*、*B. subtilis*、*P. putida* 与人红细胞的人工校审多物种验证蓝图见 [LITERATURE_AND_BENCHMARK_GROUNDING.zh-CN.md](LITERATURE_AND_BENCHMARK_GROUNDING.zh-CN.md)）：
  - **Ishii 2007**（$D = 0.2\text{ h}^{-1}$，$n = 33$ 条匹配通量）：`iCH360` Pearson $r = 0.990$（Spearman $\rho = 0.916$，MAE `6.43%`）；`e_coli_core` $r = 0.988$（$\rho = 0.892$，MAE `7.38%`）。
  - **Yao 2011** 恒化器（$D = 0.2\text{--}0.7\text{ h}^{-1}$）：`pFBA` 生长速率 $\mu$ 对稀释率 $D$ 的相关系数 $r = 0.999$（$\rho = 1.0$）；乙酸溢流 $q_{\text{ac}}$ 相关系数 $r = 0.862$（$\rho = 1.0$）；FEC 控制代价随 $q_{\text{ac}}$ 单调递减（$\rho = -1.0$）。
  - **Millard 2021** 乙酸代谢切换（`1 / 10 / 30 mM`）：准确再现溢流分泌、切换阈值与共消耗阶段。
  - **Phase 2 $O_2$ 图谱**：`640` 次收敛运行中，低氧条件（`O2 = 4`）的中位控制代价为好氧条件（`O2 = 22`）的 `4.72x`。

![Cross-Species Dual-Track Benchmark](../results/phase3/phase3_cross_species_dual.png)

![Experimental Validation Anchoring](../results/phase3/exp_validation_anchoring.png)

---

## 参考文献

以下文献标识符均已通过 PubMed、Europe PMC 与 OpenAlex 核验；完整书目与 2023–2026 文献定位见 [LITERATURE_AND_BENCHMARK_GROUNDING.zh-CN.md](LITERATURE_AND_BENCHMARK_GROUNDING.zh-CN.md)。

- Xiao, F., Li, J. S., & Doyle, J. C. (2023). *Flux exponent control predicts metabolic dynamics from network structure*. 2023 American Control Conference (ACC), pp. 1189–1194. DOI: `10.23919/ACC55779.2023.10156281`.
- Ebrahim, A., Lerman, J. A., Palsson, B. Ø., & Hyduke, D. R. (2013). *COBRApy: COnstraints-Based Reconstruction and Analysis for Python*. BMC Systems Biology, 7:74. DOI: `10.1186/1752-0509-7-74` | PMID: `23927696`.
- Bekiaris, P. S., & Klamt, S. (2026). *COBRA-k: A powerful framework bridging constraint-based and kinetic metabolic modeling*. Science Advances, 12(4):eaeb3022. DOI: `10.1126/sciadv.aeb3022` | PMID: `41564185`.
- Corrao, M., He, H., Liebermeister, W., Noor, E., & Bar-Even, A. (2025). *A compact model of Escherichia coli core and biosynthetic metabolism*. PLOS Computational Biology, 21(10):e1013564. DOI: `10.1371/journal.pcbi.1013564` | PMID: `41082574`.
- Boorla, V. S., & Maranas, C. D. (2025). *CatPred: a comprehensive framework for deep learning in vitro enzyme kinetic parameters*. Nature Communications, 16(1):2072. DOI: `10.1038/s41467-025-57215-9` | PMID: `40021618`.
- Lyu, B., Wu, K., Huang, Y., Anton, M., Li, X., Viknander, S., et al. (2026). *GotEnzymes2: expanding coverage of enzyme kinetics and thermal properties*. Nucleic Acids Research, 54(D1):D583–D592. DOI: `10.1093/nar/gkaf1053` | PMID: `41171142`.
- Park, J. O., Rubin, S. A., Xu, Y.-F., Amador-Noguez, D., Fan, J., Shlomi, T., & Rabinowitz, J. D. (2016). *Metabolite concentrations, fluxes and free energies imply efficient enzyme usage*. Nature Chemical Biology, 12(7):482–489. DOI: `10.1038/nchembio.2077` | PMID: `27159581`.
- Bennett, B. D., Kimball, E. H., Gao, M., Osterhout, R., Van Dien, S. J., & Rabinowitz, J. D. (2009). *Absolute metabolite concentrations and implied enzyme active site occupancy in Escherichia coli*. Nature Chemical Biology, 5(8):593–599. DOI: `10.1038/nchembio.186` | PMID: `19561621`.
- Ishii, N., Nakahigashi, K., Baba, T., Robert, M., Soga, T., et al. (2007). *Multiple high-throughput analyses monitor the response of E. coli to perturbations*. Science, 316(5824):593–597. DOI: `10.1126/science.1132067` | PMID: `17379776`.
- Yao, R., Hirose, Y., Sarkar, D., Nakahigashi, K., Ye, Q., & Shimizu, K. (2011). *Catabolic regulation analysis of Escherichia coli and its crp, mlc, mgsA, pgi and ptsG mutants*. Microbial Cell Factories, 10:67. DOI: `10.1186/1475-2859-10-67` | PMID: `21831320`.
- Millard, P., Enjalbert, B., Uttenweiler-Joseph, S., Portais, J.-C., & Létisse, F. (2021). *Control and regulation of acetate overflow in Escherichia coli*. eLife, 10:e63661. DOI: `10.7554/eLife.63661` | PMID: `33720011`.
