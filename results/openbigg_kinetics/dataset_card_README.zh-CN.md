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

跨 **E. coli iML1515**、**S. cerevisiae Yeast9** 和 **Human RECON1 (core)** 构建的多物种基因组规模酶动力学（`Km`、`kcat`）基准数据集，包含多模型预测（`CatPred`、`UniKP`、`CataPro`、`EITLEM`）及防泄漏的 BRENDA/SABIO-RK OOD 评估划分。

- **分析的 OpenBiGG Km 总行数**：5808
- **高分歧离群率（`max_spread > 1.5 log10`）**：0.0%
- **不确定性校准（CatPred `sd_epistemic` vs `|error|`，Spearman）**：0.1688
- **不确定性 vs 跨模型分歧（Spearman）**：nan
