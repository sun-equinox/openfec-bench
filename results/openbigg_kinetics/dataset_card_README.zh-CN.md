---
license: cc-by-4.0
task_categories:
- tabular-regression
tags:
- biology
- metabolism
- enzyme-kinetics
- cobrapy
- bigg
---

# OpenBiGG-Kinetics

**Language / 语言**: [English](dataset_card_README.md) | **简体中文**

本数据集面向 **E. coli iML1515**、**S. cerevisiae Yeast9** 与 **Human RECON1 (core)** 构建了多物种基因组规模酶动力学（`Km`、`kcat`）基准，整合了多模型预测结果（`CatPred`、`UniKP`、`CataPro`、`EITLEM`）及防数据泄漏的 BRENDA/SABIO-RK 分布外（OOD）评测划分。

- **纳入分析的 OpenBiGG Km 总行数**：5808
- **高分歧离群比例（`max_spread > 1.5 log10`）**：0.0%
- **不确定性校准（CatPred `sd_epistemic` 与 `|error|` 的 Spearman 相关系数）**：0.1688
- **不确定性与跨模型分歧相关性（Spearman）**：nan
