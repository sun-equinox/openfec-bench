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

**Language / 语言**: **English** | [简体中文](dataset_card_README.zh-CN.md)

A multi-species genome-scale enzyme kinetics (`Km`, `kcat`) benchmark spanning ***E. coli* iML1515**, ***S. cerevisiae* Yeast9**, and **Human RECON1 (core)**, combining multi-model predictions (`CatPred`, `UniKP`, `CataPro`, `EITLEM`) with anti-leakage BRENDA/SABIO-RK out-of-distribution (OOD) evaluation splits.

- **Total OpenBiGG Km rows analyzed**: 5808
- **High-disagreement outlier rate (`max_spread > 1.5 log10`)**: 0.0%
- **Uncertainty calibration (CatPred `sd_epistemic` vs `|error|`, Spearman)**: 0.1688
- **Uncertainty vs cross-model disagreement (Spearman)**: nan
