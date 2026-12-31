# 文献依据、引文审计与多物种验证路线图

**Language / 语言**: [English](LITERATURE_AND_BENCHMARK_GROUNDING.md) | **简体中文**

本文档对 OpenFEC-Bench（`v0.1.0-alpha`）所涉及的全部上游方法、求解器、代谢模型与实验数据集提供原始书目核验，阐明 OpenFEC-Bench 在 2023–2026 年酶约束及动力学代谢建模基准文献中的定位，并提出一套经人工校审、以文献为依据的实验验证蓝图，以期在 `v0.2` 中将湿实验数据锚定从 *Escherichia coli* 拓展至更多物种。

> **书目数据库来源与使用条款说明**：下文中的所有 DOI、PMID、PMCID、作者名单、期刊元数据与出版年份均已通过官方公开书目 API（NCBI E-utilities / PubMed、Europe PMC、OpenAlex 与 arXiv API）直接核验。如需复用所检索的元数据或全文文献，请查阅上游数据库的使用条款及各篇文章的独立许可协议：
> - NCBI / PubMed: <https://pubmed.ncbi.nlm.nih.gov/disclaimer/> 与 <https://www.ncbi.nlm.nih.gov/home/about/policies/>
> - Europe PMC: <https://europepmc.org/>
> - OpenAlex: <https://help.openalex.org/>
> - arXiv API: <https://info.arxiv.org/help/api/index.html>

---

## 1. OpenFEC-Bench 输入与基础设施的已核验核心书目

### 1.1 核心方法、求解器与框架

| 简称 | 已核验引用 | DOI | PMID / PMCID | 在 OpenFEC-Bench 中的作用 |
|---|---|---|---|---|
| **Xiao 2023 (FEC)** | Xiao, F., Li, J. S., & Doyle, J. C. (2023). *Flux exponent control predicts metabolic dynamics from network structure*. 2023 American Control Conference (ACC), pp. 1189–1194. | `10.23919/ACC55779.2023.10156281` | — | 通量指数控制（FEC-MPC）的理论基础，在本基准中拓展至基因组规模代谢模型（GEM）。 |
| **Ebrahim 2013 (COBRApy)** | Ebrahim, A., Lerman, J. A., Palsson, B. Ø., & Hyduke, D. R. (2013). *COBRApy: COnstraints-Based Reconstruction and Analysis for Python*. BMC Systems Biology, 7:74. | `10.1186/1752-0509-7-74` | PMID `23927696` | 基因组规模代谢模型（GEM）加载、化学计量矩阵提取与 pFBA 稳态基线构建（`openfec/cobra_adapter.py`）。 |
| **Bekiaris & Klamt 2026 (COBRA-k)** | Bekiaris, P. S., & Klamt, S. (2026). *COBRA-k: A powerful framework bridging constraint-based and kinetic metabolic modeling*. Science Advances, 12(4):eaeb3022. | `10.1126/sciadv.aeb3022` | PMID `41564185` / `PMC12822651` | 第二代稳态 LP/NLP 热力学与酶饱和度对照基准（`openfec/cobrak_bridge.py`）。 |
| **Stellato 2020 (OSQP)** | Stellato, B., Banjac, G., Goulart, P., Bemporad, A., & Boyd, S. (2020). *OSQP: an operator splitting solver for quadratic programs*. Mathematical Programming Computation, 12(4):637–672. | `10.1007/s12532-020-00179-2` | — | 隐式欧拉 FEC-MPC 所依赖的底层稀疏二次规划（QP）求解器（`openfec/core.py`）。 |
| **Wächter & Biegler 2006 (IPOPT)** | Wächter, A., & Biegler, L. T. (2006; online 2005). *On the implementation of an interior-point filter line-search algorithm for large-scale nonlinear programming*. Mathematical Programming, 106(1):25–57. | `10.1007/s10107-004-0559-y` | — | 用于 `COBRA-k` `optimal_kappa_gamma` 求解的非线性内点法求解器（v3.14.20 + MUMPS）。 |
| **Norsigian 2020 (BiGG Models)** | Norsigian, C. J., Pusarla, N., McConn, J. L., Yurkovich, J. T., Dräger, A., Palsson, B. Ø., & King, Z. (2020; online 2019). *BiGG Models 2020: multi-strain genome-scale models and expansion across the phylogenetic tree*. Nucleic Acids Research, 48(D1):D402–D406. | `10.1093/nar/gkz1054` | PMID `31696234` | 14 个跨物种基因组规模代谢模型（GEM）的标准化来源（`openfec/multispecies.py`）。 |
| **Moretti 2026 (MetaNetX)** | Moretti, S., Niknejad, A., Pagni, M., & Mehl, F. (2026; online 2025). *MetaNetX: a bridge between metabolic resources for enhanced curation and multi-omics data harmonization*. Nucleic Acids Research, 54(D1):D617–D622. | `10.1093/nar/gkaf1286` | PMID `41296556` | BiGG 反应/代谢物 ID 与 KEGG/GotEnzymes2 标识符之间的跨库映射桥梁。 |

### 1.2 动力学数据库、代谢组学、蛋白质组学与 *E. coli* 实验锚点

| 简称 | 已核验引用 | DOI | PMID / PMCID | 在 OpenFEC-Bench 中的作用 |
|---|---|---|---|---|
| **Corrao 2025 (`iCH360`)** | Corrao, M., He, H., Liebermeister, W., Noor, E., & Bar-Even, A. (2025). *A compact model of Escherichia coli core and biosynthetic metabolism*. PLOS Computational Biology, 21(10):e1013564. | `10.1371/journal.pcbi.1013564` | PMID `41082574` / `PMC12533975` | 经人工校审的 *E. coli* 代谢网络、1,293 条动力学记录（含 336 条带文献出处的 $K_m$ 参数）及湿实验通量锚点。 |
| **Boorla & Maranas 2025 (`CatPred`)** | Boorla, V. S., & Maranas, C. D. (2025). *CatPred: a comprehensive framework for deep learning in vitro enzyme kinetic parameters*. Nature Communications, 16(1):2072. | `10.1038/s41467-025-57215-9` | PMID `40021618` | 零样本深度学习 $K_m$/$k_{\text{cat}}$ 均值与不确定性集成估计（`catpred_mean`、`catpred_uq`）。 |
| **Lyu 2026 (`GotEnzymes2`)** | Lyu, B., Wu, K., Huang, Y., Anton, M., Li, X., Viknander, S., et al. (2026). *GotEnzymes2: expanding coverage of enzyme kinetics and thermal properties*. Nucleic Acids Research, 54(D1):D583–D592. | `10.1093/nar/gkaf1053` | PMID `41171142` / `PMC12807647` | 预计算跨物种 $K_m$ 数据表（覆盖 14 个 BiGG 物种，共 22,550 行）。 |
| **Li 2023 (`GotEnzymes`)** | Li, F., Chen, Y., Anton, M., & Nielsen, J. (2023; online 2022). *GotEnzymes: an extensive database of enzyme parameter predictions*. Nucleic Acids Research, 51(D1):D583–D586. | `10.1093/nar/gkac831` | PMID `36169223` | GotEnzymes2 之前的初代 GotEnzymes 发布版本。 |
| **Park 2016** | Park, J. O., Rubin, S. A., Xu, Y.-F., Amador-Noguez, D., Fan, J., Shlomi, T., & Rabinowitz, J. D. (2016). *Metabolite concentrations, fluxes and free energies imply efficient enzyme usage*. Nature Chemical Biology, 12(7):482–489. | `10.1038/nchembio.2077` | PMID `27159581` | 实测胞内代谢物浓度（`ecoli`、`yeast`、`mammalian`），用于计算米氏动力学弹性系数 $\varepsilon = 1/(1 + x/K_m)$。 |
| **Bennett 2009** | Bennett, B. D., Kimball, E. H., Gao, M., Osterhout, R., Van Dien, S. J., & Rabinowitz, J. D. (2009). *Absolute metabolite concentrations and implied enzyme active site occupancy in Escherichia coli*. Nature Chemical Biology, 5(8):593–599. | `10.1038/nchembio.186` | PMID `19561621` | 整合至 `metabolite_conc_curated.csv` 的 *E. coli* 绝对胞内代谢物浓度数据。 |
| **Ishii 2007** | Ishii, N., Nakahigashi, K., Baba, T., Robert, M., Soga, T., et al. (2007). *Multiple high-throughput analyses monitor the response of E. coli to perturbations*. Science, 316(5824):593–597. | `10.1126/science.1132067` | PMID `17379776` | `validate_exp_ecoli.py` 中的稳态 $^{13}\text{C}$ 中心碳代谢通量（$D = 0.2\text{ h}^{-1}$，匹配 $n = 33$ 条反应）。 |
| **Yao 2011** | Yao, R., Hirose, Y., Sarkar, D., Nakahigashi, K., Ye, Q., & Shimizu, K. (2011). *Catabolic regulation analysis of Escherichia coli and its crp, mlc, mgsA, pgi and ptsG mutants*. Microbial Cell Factories, 10:67. | `10.1186/1475-2859-10-67` | PMID `21831320` | *E. coli* BW25113 葡萄糖恒化器通量（$D = 0.2$–$0.7\text{ h}^{-1}$）及乙酸溢流代谢锚点。 |
| **Millard 2021** | Millard, P., Enjalbert, B., Uttenweiler-Joseph, S., Portais, J.-C., & Létisse, F. (2021). *Control and regulation of acetate overflow in Escherichia coli*. eLife, 10:e63661. | `10.7554/eLife.63661` | PMID `33720011` | 乙酸溢流、乙酸代谢切换及共消耗时间序列数据（`1/10/30 mM`）。 |
| **Schmidt 2016** | Schmidt, A., Kochanowski, K., Vedelaar, S., Ahrné, E., Volkmer, B., et al. (2016). *The quantitative and condition-dependent Escherichia coli proteome*. Nature Biotechnology, 34(1):104–110. | `10.1038/nbt.3418` | PMID `26641532` | 定量 *E. coli* 蛋白质组数据（`3,878` 行；葡萄糖条件下总酶池 `0.2777 g/gDW`），供 `v0.2` 联合 $k_{\text{cat}}$ 耦合使用。 |

### 1.3 核心 BiGG 参考 GEM 文献（主要基准物种）

| 模型 ID | 物种 | 已核验原始重建文献 | DOI | PMID |
|---|---|---|---|---|
| `e_coli_core` | *E. coli* K-12 (core) | Orth, J. D., Fleming, R. M. T., & Palsson, B. Ø. (2010). *Reconstruction and Use of Microbial Metabolic Networks: the Core Escherichia coli Metabolic Model as an Educational Guide*. EcoSal Plus, 4(1). | `10.1128/ecosalplus.10.2.1` | `26443778` |
| `iML1515` | *E. coli* K-12 MG1655 | Monk, J. M., Lloyd, C. J., Brunk, E., Mih, N., Sastry, A., et al. (2017). *iML1515, a knowledgebase that computes Escherichia coli traits*. Nature Biotechnology, 35(10):904–908. | `10.1038/nbt.3956` | `29020004` |
| `iMM904` | *S. cerevisiae* S288C | Mo, M. L., Palsson, B. Ø., & Herrgård, M. J. (2009). *Connecting extracellular metabolomic measurements to intracellular flux states in yeast*. BMC Systems Biology, 3:37. | `10.1186/1752-0509-3-37` | `19321003` |
| `iYO844` | *B. subtilis* 168 | Oh, Y.-K., Palsson, B. Ø., Park, S. M., Schilling, C. H., & Mahadevan, R. (2007). *Genome-scale reconstruction of metabolic network in Bacillus subtilis based on high-throughput phenotyping and gene essentiality data*. J. Biol. Chem., 282(39):28791–28799. | `10.1074/jbc.M703759200` | `17573341` |
| `iJN1463` | *P. putida* KT2440 | Nogales, J., Mueller, J., Gudmundsson, S., Canalejo, F. J., Duque, E., et al. (2020; online 2019). *High-quality genome-scale metabolic modelling of Pseudomonas putida highlights its broad metabolic capabilities*. Environmental Microbiology, 22(1):255–269. | `10.1111/1462-2920.14843` | `31657101` |
| `iAB_RBC_283` | *Homo sapiens* RBC | Bordbar, A., Jamshidi, N., & Palsson, B. Ø. (2011). *iAB-RBC-283: A proteomically derived knowledge-base of erythrocyte metabolism that can be used to simulate its physiological and patho-physiological states*. BMC Systems Biology, 5:110. | `10.1186/1752-0509-5-110` | `21749716` |

---

## 2. 引文审计与已修正偏差

经 PubMed、Europe PMC 与 OpenAlex 交叉核验，我们识别并修正了早期 `v0.1.0-alpha` 文档（`data/README.md`、`docs/RESULTS.md`、`CITATION.cff`）中的五处书目偏差：

1. **`iCH360` (Corrao et al.)**：此前写作 `"Corrao, M., et al. (2024). iCH360: A streamlined, high-fidelity core metabolic model of E. coli."`（预印本年份与改写标题）。现已修正为同行评审正式发表版本：Corrao et al. (2025), *A compact model of Escherichia coli core and biosynthetic metabolism*, **PLOS Computational Biology** 21(10):e1013564 (`10.1371/journal.pcbi.1013564`, PMID `41082574`)。
2. **`COBRA-k` (Bekiaris & Klamt)**：此前仅以 GitHub 仓库标识（`klamt-lab/COBRA-k`）引用。现已更新为正式论文：Bekiaris & Klamt (2026), *COBRA-k: A powerful framework bridging constraint-based and kinetic metabolic modeling*, **Science Advances** 12(4):eaeb3022 (`10.1126/sciadv.aeb3022`, PMID `41564185`)。
3. **`GotEnzymes2` (Lyu et al.)**：此前缺少作者、期刊与标识符信息。现已更新为正式论文：Lyu et al. (2026), *GotEnzymes2: expanding coverage of enzyme kinetics and thermal properties*, **Nucleic Acids Research** 54(D1):D583–D592 (`10.1093/nar/gkaf1053`, PMID `41171142`)，并列初代 GotEnzymes（Li et al., 2023, `10.1093/nar/gkac831`）。
4. **`Yao 2011`**：此前采用了改写标题（`"Effects of growth rate on metabolism of E. coli BW25113"`）。现已修正为原题：Yao et al. (2011), *Catabolic regulation analysis of Escherichia coli and its crp, mlc, mgsA, pgi and ptsG mutants*, **Microbial Cell Factories** 10:67 (`10.1186/1475-2859-10-67`, PMID `21831320`)，与 `biosustain/EcoliKineticBenchmark` 中的 `yao2011_tidy.csv` 保持一致。
5. **补齐持久标识符**：已在 `CITATION.cff`（含 14 篇核心文献的 `references:` 字段）与 `data/README.md` 中补全已核验的 DOI 与 PMID，涵盖 Xiao et al. ACC 2023（`10.23919/ACC55779.2023.10156281`）、CatPred（`10.1038/s41467-025-57215-9`, PMID `40021618`）以及 Ishii 2007（`10.1126/science.1132067`, PMID `17379776`）。

---

## 3. 与 2023–2026 年动态、酶约束及动力学 GEM 文献的定位对比

2023 至 2026 年间，酶动力学参数深度学习与酶约束代谢建模沿三条主线快速发展。OpenFEC-Bench 有意避免重复建设静态参数预测排行榜，而是专注于评估基因组规模代谢模型（GEM）上的**闭环动态扰动抑制能力**：

| 框架 / 研究 | 年份 | 发表期刊与标识符 | 主要建模范式 | 与 OpenFEC-Bench 的关系 |
|---|---|---|---|---|
| **UniKP** (Yu et al.) | 2023 | *Nature Communications* 14:8211 · `10.1038/s41467-023-44113-1` · PMID `38081905` | 预训练语言模型预测 $k_{\text{cat}}$、$K_m$、$k_{\text{cat}}/K_m$ | 上游静态动力学估计器；作为输入来源与 `CatPred` 互补。 |
| **GECKO Toolbox 3.0** (Chen et al.) | 2024 | *Nature Protocols* 19(3):629–667 · `10.1038/s41596-023-00931-7` · PMID `38238583` | 稳态酶约束 GEM（`ecModels`，线性酶质量守恒） | 建立了标准化的稳态酶池约束流程，但未涉及闭环代谢物动力学。 |
| **dFBA-MPC Bioreactor Reformulation** (Fredriksen et al.) | 2024 | *Computer Aided Chemical Engineering*, pp. 1585–1590 · `10.1016/B978-0-443-28824-1.50265-9` | 通过重构动态 FBA 实现反应器级 MPC（胞外状态控制） | 作用于胞外生物反应器层面；OpenFEC-Bench 则借助 FEC 弹性系数调控胞内代谢物稳态。 |
| **CatPred** (Boorla & Maranas) | 2025 | *Nature Communications* 16:2072 · `10.1038/s41467-025-57215-9` · PMID `40021618` | 带不确定性量化的 $k_{\text{cat}}$、$K_m$、$K_i$ 深度学习预测 | 直接接入 OpenFEC-Bench 五种动力学来源的闭环敏感性扫描（`catpred_mean`、`catpred_uq`）。 |
| **CataPro** (Wang et al.) | 2025 | *Nature Communications* 16:2736 · `10.1038/s41467-025-58038-4` · PMID `40108140` | 面向酶发现的深度学习 $k_{\text{cat}}$ / $K_m$ 预测 | 上游静态预测器；可与 `CatPred`、`UniKP` 并列作为 `v0.2` 候选输入源。 |
| **COBRA-k** (Bekiaris & Klamt) | 2026 | *Science Advances* 12(4):eaeb3022 · `10.1126/sciadv.aeb3022` · PMID `41564185` | 耦合酶饱和度（$\kappa$）与热力学（$\gamma$）的统一稳态 LP/NLP | 直接作为第二代稳态基线在 `iCH360` 上开展基准对比（`phase3_cobrak_ich360.csv`）。 |
| **GotEnzymes2** (Lyu et al.) | 2026 | *Nucleic Acids Research* 54(D1):D583–D592 · `10.1093/nar/gkaf1053` · PMID `41171142` | 跨生命树预计算酶动力学与热性质数据库 | 直接接入 OpenFEC-Bench 14 物种双轨与五种动力学来源参数扫描。 |
| **kinGEMs** (Barghout et al.) | 2026 | *PLOS Computational Biology* 22(11):e1014881 · `10.1371/journal.pcbi.1014881` · PMID `42993804` | 基于深度学习预测动力学参数随机微调的资源约束 GEM | 聚焦稳态资源分配；与 OpenFEC-Bench 的闭环动态误差传播测试形成互补。 |
| **EINN** (Steven et al.) | 2026 | *Synthetic and Systems Biotechnology* 17:66–84 · `10.1016/j.synbio.2026.07.009` · PMID `42602370` | 由 ecGEM 引导的酶信息神经网络 | 与 OpenFEC-Bench 归档的 42 条闭环轨迹（`sciml_trajectories*.npz`）的 SciML 代理建模方向直接契合。 |
| **Evolutionary $k_{\text{cat}}$ Parametrization** (van den Bogaard et al.) | 2026 | *npj Systems Biology and Applications* 12:171 · `10.1038/s41540-026-00844-7` · PMID `43058168` | 细胞目标驱动的酶转换数参数化 | 与 `v0.2` 中 FEC 联合 $k_{\text{cat}}$ 及蛋白质组资源分配耦合直接相关。 |
| **OpenKinetics** (Alwer et al.) | 2026 | bioRxiv preprint · `10.64898/2026.09.25.751968` (Zenodo `10.5281/zenodo.21361460`) | 酶动力学数据与预测模型的统一访问接口 | 印证上游静态动力学聚合已有专门工具承接；OpenFEC-Bench 专注下游控制性能评估。 |
| **Generative Kinetic Benchmark** (Xenios et al.) | 2026 | bioRxiv preprint · `10.64898/2026.11.25.769162` | 高维动力学参数生成建模基准 | 评估动力学参数空间的采样质量；OpenFEC-Bench 则评估闭环控制代价与 ATP 稳态维持能力。 |

**核心结论**：综观 2023–2026 年文献，稳态约束动力学/热力学建模（`GECKO 3.0`、`COBRA-k`、`kinGEMs`）与静态酶动力学预测器（`UniKP`、`CatPred`、`CataPro`、`GotEnzymes2`、`OpenKinetics`）均已形成较为完善的生态，而**针对 ATP/氧气扰动下闭环动态代谢调控的开放、跨物种基准**仍属空白——这正是 OpenFEC-Bench 的核心定位。

---

## 4. 面向 `v0.2` 的多物种湿实验验证蓝图（超越 *E. coli*）

在 `v0.1.0-alpha` 中，湿实验通量与代谢物数据锚定（`scripts/validate_exp_ecoli.py`）仅覆盖 *E. coli*（Ishii 2007、Yao 2011、Millard 2021）。为在 `v0.2` 中将湿实验验证拓展至更多生物域，下表精选校订了经过同行评审的 $^{13}\text{C}$-MFA 通量组学、绝对代谢组学及扰动实验数据集，并与 OpenFEC-Bench 14 物种目录（`openfec/multispecies.py`）中现有的五个非 *E. coli* 基因组规模代谢模型（GEM）一一对应。

| 目标模型（`openfec`） | 物种与生物域 | 已核验候选数据集 | DOI 与 PMID | 实验覆盖范围与 `v0.2` 锚定规划 |
|---|---|---|---|---|
| **`iMM904`** | *Saccharomyces cerevisiae*（真核生物） | **Hackett et al. (2016)**, *Science* 354(6311):aaf2786 — *Systems-level analysis of mechanisms regulating yeast metabolic flux* | `10.1126/science.aaf2786` · PMID `27789812` | 涵盖 25 种稳态恒化器条件（5 种营养限制 × 5 个稀释率），提供配对的代谢通量、绝对代谢物浓度与蛋白质组数据，作为 *S. cerevisiae* 稳态通量及经验弹性系数 $\varepsilon = 1/(1+x/K_m)$ 的核心锚点。 |
| **`iMM904`** | *Saccharomyces cerevisiae*（真核生物） | **Xia et al. (2022)**, *Nature Communications* 13:2784 — *Proteome allocations change linearly with the specific growth rate of Saccharomyces cerevisiae under glucose limitation*; **Xie et al. (2022)**, *FEMS Yeast Research* 22(1):foac030; **Kajihata et al. (2015)**, *J. Biosci. Bioeng.* 120(2):162–168 | `10.1038/s41467-022-30513-2` (PMID `35595797`); `10.1093/femsyr/foac030` (PMID `35595470`); `10.1016/j.jbiosc.2014.12.014` (PMID `25634548`) | 跨越 Crabtree 乙醇溢流转变的葡萄糖限制恒化器及蛋白质组资源分配数据；作为对应 Yao 2011 / Millard 2021 的酵母溢流代谢锚点。 |
| **`iMM904`** | *Saccharomyces cerevisiae*（真核生物） | **Bergdahl et al. (2012)**, *Biotechnology for Biofuels* 5:34 — *Dynamic metabolomics differentiates between carbon and energy starvation in recombinant Saccharomyces cerevisiae fermenting xylose* | `10.1186/1754-6834-5-34` · PMID `22587303` | 饥饿扰动下的时间分辨胞内能荷、ATP 及糖酵解代谢物动态数据，用于检验动态 `atp_undershoot` 与稳态恢复特性。 |
| **`iYO844`** | *Bacillus subtilis* 168（细菌，革兰氏阳性） | **Chubukov et al. (2013)**, *Molecular Systems Biology* 9:709 — *Transcriptional regulation is insufficient to explain substrate-induced flux changes in Bacillus subtilis* | `10.1038/msb.2013.66` · PMID `24281055` | 8 种碳源下的配对 $^{13}\text{C}$-MFA 通量、定量蛋白质组与代谢组数据，可直接区分并检验转录后调控（代谢物弹性 / FEC）与酶水平调控的相对贡献。 |
| **`iYO844`** | *Bacillus subtilis* 168（细菌，革兰氏阳性） | **Buescher et al. (2012)**, *Science* 335(6072):1099–1103 — *Global network reorganization during dynamic adaptations of Bacillus subtilis metabolism*; **Dauner et al. (2001)**, *J. Bacteriol.* 183(24):7308–7317 & *Biotechnol. Bioeng.* 76(2):144–156 | `10.1126/science.1206871` (PMID `22383848`); `10.1128/jb.183.24.7308-7317.2001` (PMID `11717290`); `10.1002/bit.1154` (PMID `11505384`) | 时间分辨动态营养切换（葡萄糖 $\leftrightarrow$ 苹果酸）以及碳限制对比过量碳恒化器的能量学与溢流通量数据，优先服务于 `iYO844` 的收敛性与动态轨迹锚定。 |
| **`iJN1463`** | *Pseudomonas putida* KT2440（细菌，革兰氏阴性） | **Kohlstedt & Wittmann (2019)**, *Metabolic Engineering* 54:35–53 — *GC-MS-based 13C metabolic flux analysis resolves the parallel and cyclic glucose metabolism of Pseudomonas putida KT2440 and Pseudomonas aeruginosa PAO1*; **Nikel et al. (2015)**, *J. Biol. Chem.* 290(43):25920–25932 | `10.1016/j.ymben.2019.01.008` (PMID `30831266`); `10.1074/jbc.M115.687749` (PMID `26350459`) | 解析葡萄糖代谢中环状 EDEMP 通路（Entner-Doudoroff / EMP / PPP）的高分辨 $^{13}\text{C}$-MFA 数据，用于检验 `iJN1463` 下 pFBA/COBRA-k/FEC 能否准确刻画非 EMP 环状通量拓扑。 |
| **`iJN1463`** | *Pseudomonas putida* KT2440（细菌，革兰氏阴性） | **Nikel et al. (2021)**, *The ISME Journal* 15(6):1751–1766 — *Reconfiguration of metabolic fluxes in Pseudomonas putida as a response to sub-lethal oxidative stress*; **Kukurugya et al. (2019)**, *J. Biol. Chem.* 294(21):8464–8479 | `10.1038/s41396-020-00884-9` (PMID `33432138`); `10.1074/jbc.RA119.007885` (PMID `30936206`) | 氧化应激下的 NADPH/ATP 通量重构及糖/芳烃共利用数据，适合作为本基准中最大模型（`n_v = 1,026`）的应激扰动测试基准。 |
| **`iAB_RBC_283`** | *Homo sapiens* RBC（真核生物） | **Bordbar et al. (2015)**, *Cell Systems* 1(4):283–292 — *Personalized Whole-Cell Kinetic Models of Metabolism for Discovery in Genomics and Pharmacodynamics*; **Yurkovich et al. (2017)**, *J. Biol. Chem.* 292(48):19556–19564 | `10.1016/j.cels.2015.10.003` (PMID `27136057`); `10.1074/jbc.m117.804914` (PMID `29030425`) | 定量人红细胞时间序列代谢组（ATP、2,3-BPG、谷胱甘肽与糖酵解）及个体化动力学模型，支持在 `iAB_RBC_283` 上直接开展动态 ATP/2,3-BPG 验证。 |
| **`iAB_RBC_283`** | *Homo sapiens* RBC（真核生物） | **Paglia et al. (2016)**, *Blood* 128(13):e43–e50 — *Biomarkers defining the metabolic age of red blood cells during cold storage*; **Nemkov et al. (2017)**, *Frontiers in Medicine* 4:175 | `10.1182/blood-2016-06-721688` (PMID `27554084`); `10.3389/fmed.2017.00175` (PMID `29090212`) | 人红细胞冷藏代谢老化轨迹及氧饱和度依赖的羧酸通量数据。 |
| **`STM_v1_0`** *（附加）* | *Salmonella enterica* serovar Typhimurium（细菌） | **Correia et al. (2019)**, *Metabolic Engineering* 52:303–314 — *Mapping Salmonella typhimurium pathways using 13C metabolic flux analysis* | `10.1016/j.ymben.2018.11.011` · PMID `30529284` | 与 `STM_v1_0` 直接对应的 $^{13}\text{C}$-MFA 中心碳代谢通量图谱，提供 *E. coli* 之外的第二套肠杆菌湿实验锚点。 |

### 推荐的 `v0.2` 多物种验证方案
1. **稳态通量锚定（Tier 1）**：将 **Hackett 2016**（`iMM904`）、**Chubukov 2013**（`iYO844`）、**Kohlstedt & Wittmann 2019**（`iJN1463`）与 **Correia 2019**（`STM_v1_0`）的 $^{13}\text{C}$-MFA 中心碳代谢通量标准化整合至 `data/external/exp_validation_multispecies.csv`，并评估 `pFBA` 与 `COBRA-k` 的 Pearson $r$、Spearman $\rho$ 及 MAE（附自助法 95% 置信区间）。
2. **溢流代谢与应激机制锚定（Tier 2）**：将 **Xia 2022 / Xie 2022**（酵母 Crabtree 效应切换）、**Dauner 2001**（*B. subtilis* 恒化器）与 **Nikel 2021**（*P. putida* 氧化应激）与类似 Yao 2011 的 FEC-MPC 控制代价-溢流/应激单调性检验配对。
3. **时间序列代谢组锚定（Tier 3）**：基于对数空间 ODE 积分器，将闭环 `FEC-MPC` 轨迹与 **Yurkovich 2017 / Bordbar 2015** 的人红细胞 ATP/2,3-BPG 动态轨迹及 **Buescher 2012** 的 *B. subtilis* 动态营养切换时间序列直接对比。

---

## 5. 已核验论文 URL 索引

本文档中的所有书目事实均通过官方公开 API 从 PubMed、Europe PMC、OpenAlex 与 arXiv 检索核验。以下为每篇引用文献的原始主链接：

- Xiao et al. (2023): <https://doi.org/10.23919/ACC55779.2023.10156281>
- Ebrahim et al. (2013): <https://doi.org/10.1186/1752-0509-7-74> | <https://pubmed.ncbi.nlm.nih.gov/23927696/>
- Bekiaris & Klamt (2026): <https://doi.org/10.1126/sciadv.aeb3022> | <https://pubmed.ncbi.nlm.nih.gov/41564185/>
- Corrao et al. (2025): <https://doi.org/10.1371/journal.pcbi.1013564> | <https://pubmed.ncbi.nlm.nih.gov/41082574/>
- Boorla & Maranas (2025): <https://doi.org/10.1038/s41467-025-57215-9> | <https://pubmed.ncbi.nlm.nih.gov/40021618/>
- Lyu et al. (2026): <https://doi.org/10.1093/nar/gkaf1053> | <https://pubmed.ncbi.nlm.nih.gov/41171142/>
- Li et al. (2023): <https://doi.org/10.1093/nar/gkac831> | <https://pubmed.ncbi.nlm.nih.gov/36169223/>
- Stellato et al. (2020): <https://doi.org/10.1007/s12532-020-00179-2>
- Wächter & Biegler (2006): <https://doi.org/10.1007/s10107-004-0559-y>
- Norsigian et al. (2020): <https://doi.org/10.1093/nar/gkz1054> | <https://pubmed.ncbi.nlm.nih.gov/31696234/>
- Moretti et al. (2026): <https://doi.org/10.1093/nar/gkaf1286> | <https://pubmed.ncbi.nlm.nih.gov/41296556/>
- Park et al. (2016): <https://doi.org/10.1038/nchembio.2077> | <https://pubmed.ncbi.nlm.nih.gov/27159581/>
- Bennett et al. (2009): <https://doi.org/10.1038/nchembio.186> | <https://pubmed.ncbi.nlm.nih.gov/19561621/>
- Ishii et al. (2007): <https://doi.org/10.1126/science.1132067> | <https://pubmed.ncbi.nlm.nih.gov/17379776/>
- Yao et al. (2011): <https://doi.org/10.1186/1475-2859-10-67> | <https://pubmed.ncbi.nlm.nih.gov/21831320/>
- Millard et al. (2021): <https://doi.org/10.7554/eLife.63661> | <https://pubmed.ncbi.nlm.nih.gov/33720011/>
- Schmidt et al. (2016): <https://doi.org/10.1038/nbt.3418> | <https://pubmed.ncbi.nlm.nih.gov/26641532/>
- Orth et al. (2010): <https://doi.org/10.1128/ecosalplus.10.2.1> | <https://pubmed.ncbi.nlm.nih.gov/26443778/>
- Monk et al. (2017): <https://doi.org/10.1038/nbt.3956> | <https://pubmed.ncbi.nlm.nih.gov/29020004/>
- Mo et al. (2009): <https://doi.org/10.1186/1752-0509-3-37> | <https://pubmed.ncbi.nlm.nih.gov/19321003/>
- Oh et al. (2007): <https://doi.org/10.1074/jbc.M703759200> | <https://pubmed.ncbi.nlm.nih.gov/17573341/>
- Nogales et al. (2020): <https://doi.org/10.1111/1462-2920.14843> | <https://pubmed.ncbi.nlm.nih.gov/31657101/>
- Bordbar et al. (2011): <https://doi.org/10.1186/1752-0509-5-110> | <https://pubmed.ncbi.nlm.nih.gov/21749716/>
- Yu et al. (2023): <https://doi.org/10.1038/s41467-023-44113-1> | <https://pubmed.ncbi.nlm.nih.gov/38081905/>
- Chen et al. (2024): <https://doi.org/10.1038/s41596-023-00931-7> | <https://pubmed.ncbi.nlm.nih.gov/38238583/>
- Fredriksen et al. (2024): <https://doi.org/10.1016/B978-0-443-28824-1.50265-9>
- Wang et al. (2025): <https://doi.org/10.1038/s41467-025-58038-4> | <https://pubmed.ncbi.nlm.nih.gov/40108140/>
- Barghout et al. (2026): <https://doi.org/10.1371/journal.pcbi.1014881> | <https://pubmed.ncbi.nlm.nih.gov/42993804/>
- Steven et al. (2026): <https://doi.org/10.1016/j.synbio.2026.07.009> | <https://pubmed.ncbi.nlm.nih.gov/42602370/>
- van den Bogaard et al. (2026): <https://doi.org/10.1038/s41540-026-00844-7> | <https://pubmed.ncbi.nlm.nih.gov/43058168/>
- Alwer et al. (2026): <https://doi.org/10.64898/2026.09.25.751968> | <https://doi.org/10.5281/zenodo.21361460>
- Xenios et al. (2026): <https://doi.org/10.64898/2026.11.25.769162>
- Hackett et al. (2016): <https://doi.org/10.1126/science.aaf2786> | <https://pubmed.ncbi.nlm.nih.gov/27789812/>
- Xia et al. (2022): <https://doi.org/10.1038/s41467-022-30513-2> | <https://pubmed.ncbi.nlm.nih.gov/35595797/>
- Xie et al. (2022): <https://doi.org/10.1093/femsyr/foac030> | <https://pubmed.ncbi.nlm.nih.gov/35595470/>
- Kajihata et al. (2015): <https://doi.org/10.1016/j.jbiosc.2014.12.014> | <https://pubmed.ncbi.nlm.nih.gov/25634548/>
- Bergdahl et al. (2012): <https://doi.org/10.1186/1754-6834-5-34> | <https://pubmed.ncbi.nlm.nih.gov/22587303/>
- Chubukov et al. (2013): <https://doi.org/10.1038/msb.2013.66> | <https://pubmed.ncbi.nlm.nih.gov/24281055/>
- Buescher et al. (2012): <https://doi.org/10.1126/science.1206871> | <https://pubmed.ncbi.nlm.nih.gov/22383848/>
- Dauner et al. (2001, J. Bacteriol.): <https://doi.org/10.1128/jb.183.24.7308-7317.2001> | <https://pubmed.ncbi.nlm.nih.gov/11717290/>
- Dauner et al. (2001, Biotechnol. Bioeng.): <https://doi.org/10.1002/bit.1154> | <https://pubmed.ncbi.nlm.nih.gov/11505384/>
- Kohlstedt & Wittmann (2019): <https://doi.org/10.1016/j.ymben.2019.01.008> | <https://pubmed.ncbi.nlm.nih.gov/30831266/>
- Nikel et al. (2015): <https://doi.org/10.1074/jbc.M115.687749> | <https://pubmed.ncbi.nlm.nih.gov/26350459/>
- Nikel et al. (2021): <https://doi.org/10.1038/s41396-020-00884-9> | <https://pubmed.ncbi.nlm.nih.gov/33432138/>
- Kukurugya et al. (2019): <https://doi.org/10.1074/jbc.RA119.007885> | <https://pubmed.ncbi.nlm.nih.gov/30936206/>
- Bordbar et al. (2015): <https://doi.org/10.1016/j.cels.2015.10.003> | <https://pubmed.ncbi.nlm.nih.gov/27136057/>
- Yurkovich et al. (2017): <https://doi.org/10.1074/jbc.m117.804914> | <https://pubmed.ncbi.nlm.nih.gov/29030425/>
- Paglia et al. (2016): <https://doi.org/10.1182/blood-2016-06-721688> | <https://pubmed.ncbi.nlm.nih.gov/27554084/>
- Nemkov et al. (2017): <https://doi.org/10.3389/fmed.2017.00175> | <https://pubmed.ncbi.nlm.nih.gov/29090212/>
- Correia et al. (2019): <https://doi.org/10.1016/j.ymben.2018.11.011> | <https://pubmed.ncbi.nlm.nih.gov/30529284/>
