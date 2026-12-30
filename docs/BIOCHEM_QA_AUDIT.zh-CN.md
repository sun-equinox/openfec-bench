# OpenFEC-Bench 生化数据完整性审计

**Language / 语言**: [English](BIOCHEM_QA_AUDIT.md) | **简体中文**

> **审计日期（UTC）：** 2026-12-29  
> **机器可读报告：** [`results/biochem_qa_report.json`](../results/biochem_qa_report.json)  
> **可复用 QA 模块与 CLI：** [`openfec/biochem_qa.py`](../openfec/biochem_qa.py)、[`scripts/audit_biochem_data.py`](../scripts/audit_biochem_data.py)  
> **离线回归测试套件：** [`tests/test_biochem_qa.py`](../tests/test_biochem_qa.py)  
> **工具与数据源署名：** 本次审计使用了 **RDKit**（`2026.09.3`，BSD 3-Clause 许可，<https://www.rdkit.org/>）、**PubChem PUG-REST**（`pubchem-database` 插件，<https://pubchem.ncbi.nlm.nih.gov/docs/citation-guidelines>）以及 **UniProtKB REST API**（`uniprot-database` 插件，CC BY 4.0，<https://www.uniprot.org/help/license>）。复用相关数据库输出时请查阅上游许可条款。

---

## 1. 执行摘要

我们使用 RDKit 消毒校验、InChIKey 标准化、pH 7.4 电离状态 SMARTS 检查，以及与 PubChem PUG-REST（15 个关键/异常代谢物）和 UniProtKB（跨 *E. coli*、*S. cerevisiae* 与 *H. sapiens* 的 26 个关键/异常酶）的在线交叉核验，全面审计了 `data/external/`、`data/track2/` 与 `data/openbigg_kinetics/` 中所有整理后的代谢物 SMILES、胞内浓度、酶序列/UniProt 映射、蛋白质组分配及动力学参数表。

**主要结果：**
- **在 `track2/` 中确认并精准修复了两个真实代码缺陷**（归档 CSV 快照原样保留并作为 `v0.1.0-alpha` 勘误记录如下）：
  1. **严重（`nadh` -> 氧化态 `NAD+` 氧化还原碰撞）：** `track2/prepare_ecoli_core_inputs.py` 在 PubChem 名称回退检索时剥离了 `- reduced` / `- oxidized` 后缀，导致 `nadh_c`（*"Nicotinamide adenine dinucleotide - reduced"*）被错误解析为氧化态 **NAD+**（`CID 5892`，`BAWFJGJZGIEFAR-NNYOXOHSSA-N`），而非还原态 **NADH**（`CID 439153`，`BOPGDPNILDQYTO-NNYOXOHSSA-N`）。随后 `track2/openbigg_sources.py` 覆盖了 `mnx_idx["bigg:nadh"]`，将氧化态 `NAD+` SMILES 传播至全部 3 个物种的 `openbigg_km_input.csv` 与 `openbigg_kcat_input.csv`。
  2. **高危（Yeast9 `substrate_bare == "s"` 折叠）：** `track2/build_openbigg_kinetics.py::_bare_met_id()` 将 105 个缺少注释的 Yeast9 SBML ID（`s_0834`、`s_0279`、`s_1371` 等，在 `openbigg_km_input.csv` 中占 **149 行**）的 `_XXXX` 后缀剥离，折叠为 `substrate_bare = "s"`。
- 仓库内全部 **11,080** 条 SMILES 记录中**零语法/RDKit 解析错误**。
- **26/26 条在线 UniProtKB 核验零漂移通过**（100% 经审阅 Swiss-Prot、0 长度不匹配、`0.000 kDa` 分子量漂移、0 EC 编号不匹配），`openbigg_unique_proteins.csv` 全部 **1,746** 个唯一蛋白质中**零**登录号/分子量/EC/`pdbpath` 异常。
- 已定量编目 **7 个天然硒代蛋白（`U` = 硒代半胱氨酸）** 和 **555 条伪原子/通配符（`*`）SMILES 行**（CatPred 会静默跳过 `*`）供 v0.2 修复。

---

## 2. 已在 `track2/` 中修复的真实代码缺陷

| # | 严重度 | 文件与函数 | 根本原因 | 归档数据影响（`v0.1.0-alpha` 勘误） | 已应用修复 |
|---|---|---|---|---|---|
| 1 | **严重** | `track2/prepare_ecoli_core_inputs.py`（`resolve_metabolite_smiles`）+ `track2/openbigg_sources.py`（`build_metanetx_smiles_index`） | PubChem 未命中时剥离了代谢物名称中的 `- reduced` / `- oxidized`，将 `nadh_c` 解析为氧化态 `NAD+`；随后 `openbigg_sources.py` 通过直接赋值覆盖了 `mnx_idx["bigg:nadh"]`。 | `nadh` 在 `ecoli_core_mapping_summary.json`、`ecoli_core_km/kcat_input.csv` 及全部 3 个物种的 `openbigg_km/kcat_input.csv` 中与 `nad` 共享了相同的氧化态 `NAD+` SMILES（`BAWFJGJZGIEFAR-NNYOXOHSSA-N`）。 | 移除氧化还原后缀剥离（回退至 PubChem SID / 预设 `FALLBACK_SMILES["nadh"]`）；`openbigg_sources.py` 改为 `index.setdefault(...)`。 |
| 2 | **高危** | `track2/build_openbigg_kinetics.py`（`_bare_met_id`） | 正则 `re.sub(r"_[a-zA-Z0-9]+$", "", met.id)` 剥离了缺乏 `bigg.metabolite` 注释的通用 Yeast9 SBML ID 的数字后缀。 | `openbigg_km_input.csv` 中 **149 行**（**105 个唯一 Yeast9 ID**，如 `s_0146`、`s_0834`、`s_1371`）被折叠为 `substrate_bare = "s"`，造成 6 组虚假的 `substrate_bare` 碰撞。 | 在 `_bare_met_id()` 中保护通用 `^[a-z]_\d+$` ID，保留其完整 SBML 标识符。 |

---

## 3. 离线 RDKit SMILES、通配符、手性与 pH 7.4 审计

| 数据表 | 行数 | 唯一 SMILES | 无效 / 空 | 通配符（`*`）行（唯一） | 未指认手性（唯一） | 非 pH 7.4 可电离（唯一） | 带电 / 中性（唯一） | ID-结构碰撞 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `data/track2/ecoli_core_km_input.csv` | 94 | 35 | 0 / 0 | 0 (0) | 9 | 27 | 7 / 28 | 0 |
| `data/track2/ecoli_core_kcat_input.csv` | 63 | 39 | 0 / 0 | 0 (0) | 24 | 34 | 16 / 23 | 1（`RPE`/`RPI` 共享反应物 `ru5p__D_c`，属正常） |
| `data/track2/ecoli_core_mapping_summary.json` | 45 | 44 | 0 / 0 | 0 (0) | 13 | 29 | 10 / 34 | **1**（`nad_c`、`nadh_c` 氧化还原缺陷） |
| `data/openbigg_kinetics/openbigg_km_input.csv` | 5,808 | 1,197 | 0 / 0 | **273** (76) | 491 | 170 | 759 / 438 | **14**（3× `nad`/`nadh`、6× Yeast9 `s`、`dsb*`、tRNA、`lneldccoa`/`lnlccoa`、`fru`/`fru_B`、`gal`/`a_gal__D`） |
| `data/openbigg_kinetics/openbigg_kcat_input.csv` | 3,543 | 1,822 | 0 / 0 | **250** (173) | 1,280 | 937 | 1,255 / 567 | — |
| `data/openbigg_kinetics/eval_brenda_km_ood.csv` | 800 | 380 | 0 / 0 | **17** (6) | 128 | 257 | 28 / 352 | — |
| `data/openbigg_kinetics/eval_brenda_kcat_ood.csv` | 772 | 391 | 0 / 0 | **15** (6) | 232 | 328 | 93 / 298 | — |

**关键化学信息学观察：**
- **通配符/伪原子 SMILES（`*`）：** `openbigg_km_input.csv` 中有 273 行、`openbigg_kcat_input.csv` 中有 250 行代表聚合物/载体底物（acyl-ACP `[*]SC(=O)...`、tRNA 3'-CCA `[*]OP(=O)([O-])...`，以及被映射为 `[H][*]([H])([H])[H]` 的 *E. coli* 周质二硫键异构酶 `dsbcox`/`dsbdox`/`dsbgox`）。CatPred 会静默丢弃伪原子 SMILES；下游评估应显式过滤或报告通配符覆盖率。
- **混合质子化状态：** `track2` 与 `openbigg` 混合了中性酸（`akg_c`、`atp_c`、`pep_c`）与去质子化阴离子（`cit_c` −3、`fum_c` −2、`mal__L_c` −2、`pyr_c` −1、`nadp_c` −3）。建议在后续建模前统一标准化至生理 pH 7.4（通过 `cheminformatics_core/scripts/standardize_physiological_ionization.py`）。
- **立体化学折叠：** 在 `human_RECON1_core` 中，`lneldccoa`（反式亚油酰-CoA）与 `lnlccoa`（顺式亚油酰-CoA）共享了完全相同的 SMILES（`YECLLIMZHNYFCK-RRNJGNTNSA-J`）。在 `e_coli_core` 中，`g3p_c` 与 `icit_c` 缺少手性中心指认。

---

## 4. PubChem PUG-REST 在线交叉核验（15 个代谢物）

| BiGG ID | 查询名称 | PubChem CID | 本地 InChIKey | PubChem InChIKey | 电荷（本地） | 审计状态 |
|---|---|---:|---|---|---:|---|
| `nad_c` | NAD+ | 5892 | `BAWFJGJZGIEFAR-NNYOXOHSSA-N` | `BAWFJGJZGIEFAR-NNYOXOHSSA-N` | 0 | 完全一致 |
| `nadh_c` | NADH | 439153 | `BAWFJGJZGIEFAR-NNYOXOHSSA-N` | `BOPGDPNILDQYTO-NNYOXOHSSA-N` | 0 | **不匹配（氧化态 NAD+ 缺陷）** |
| `nadp_c` | NADP+ | 5885 | `XJLXINKUBYWONI-NNYOXOHSSA-K` | `XJLXINKUBYWONI-NNYOXOHSSA-N` | −3 | 仅质子化差异 |
| `nadph_c` | NADPH | 5884 | `ACFIXJIJDZMPPO-NNYOXOHSSA-N` | `ACFIXJIJDZMPPO-NNYOXOHSSA-N` | 0 | 完全一致 |
| `atp_c` | ATP | 5957 | `ZKHQWZAMYRWXGA-KQYNXXCUSA-N` | `ZKHQWZAMYRWXGA-KQYNXXCUSA-N` | 0 | 完全一致 |
| `adp_c` | ADP | 6022 | `XTWYTFMLZFPYCI-KQYNXXCUSA-N` | `XTWYTFMLZFPYCI-KQYNXXCUSA-N` | 0 | 完全一致 |
| `pyr_c` | pyruvic acid | 1060 | `LCTONWCANYUPML-UHFFFAOYSA-M` | `LCTONWCANYUPML-UHFFFAOYSA-N` | −1 | 仅质子化差异 |
| `akg_c` | alpha-ketoglutaric acid | 51 | `KPGXRSRHYNQIFN-UHFFFAOYSA-N` | `KPGXRSRHYNQIFN-UHFFFAOYSA-N` | 0 | 完全一致 |
| `cit_c` | citric acid | 311 | `KRKNYBCHXYNGOX-UHFFFAOYSA-K` | `KRKNYBCHXYNGOX-UHFFFAOYSA-N` | −3 | 仅质子化差异 |
| `icit_c` | isocitric acid | 1198 | `ODBLHEXUDAPZAU-UHFFFAOYSA-N` | `ODBLHEXUDAPZAU-UHFFFAOYSA-N` | 0 | 完全一致（均为外消旋） |
| `g3p_c` | D-glyceraldehyde 3-phosphate | 439168 | `LXJXRIRHZLFYRP-UHFFFAOYSA-N` | `LXJXRIRHZLFYRP-VKHMYHEASA-N` | 0 | **仅立体构型差异（本地外消旋）** |
| `pep_c` | phosphoenolpyruvate | 1005 | `DTBNBXWJWCWCIK-UHFFFAOYSA-N` | `DTBNBXWJWCWCIK-UHFFFAOYSA-N` | 0 | 完全一致 |
| `g6p_c` | D-glucose 6-phosphate | 439958 | `VFRROHXSMXFLSN-SLPGGIOYSA-N` | `VFRROHXSMXFLSN-SLPGGIOYSA-N` | 0 | 完全一致 |
| `fum_c` | fumaric acid | 444972 | `VZCYOOQTPOCHFL-OWOJBTEDSA-L` | `VZCYOOQTPOCHFL-OWOJBTEDSA-N` | −2 | 仅质子化差异 |
| `accoa_c` | acetyl-CoA | 444493 | `ZSLZBFCDCINBPY-ZSJPKINUSA-N` | `ZSLZBFCDCINBPY-ZSJPKINUSA-N` | 0 | 完全一致 |

---

## 5. 蛋白质序列、UniProtKB、EC 与分子量审计

### 5.1 离线语料完整性（`openbigg_unique_proteins.csv`, $n = 1,746$ 及 `ecoli_core_kcat_input.csv`, $n = 58$）
- **无效 UniProt 登录号：** `0`
- **无效序列字符（除 `U`/`O` 外的非 20 种标准氨基酸）：** `0`
- **序列长度（`seq_len`）不匹配 / 超出 PLM 窗口 `[30, 1022]`：** `0` / `0`
- **单体 MW/AA 异常（`< 0.085` 或 `> 0.145` kDa/aa）：** `0`
- **无效 EC 字符串：** `0`
- **`pdbpath` <-> `sequence` 双射违反：** `0`（4 行序列完全相同的酵母旁系同源蛋白——`DDI2`/`DDI3` `P0CH63`/`P0CH64` 与 `DSF1`/`MAN2` `P0CX08`/`P0CX09`——正确地共享了标准 `pdbpath`：`AF-P0CH63-F1-model_v4.pdb` 与 `AF-P0CX08-F1-model_v4.pdb`）。
- **7 个天然硒代蛋白（`U` = 硒代半胱氨酸）：** *E. coli* `P07658`（`fdhF`，715 aa）以及人类 `P07203`（`GPX1`）、`P18283`（`GPX2`）、`P36969`（`GPX4`）、`Q16881`（`TXNRD1`）、`Q86VQ6`（`TXNRD3`）、`Q9NNW7`（`TXNRD2`）。全部 7 个均为真实的 Swiss-Prot 硒代蛋白；需注意蛋白质语言模型（ESM-2 / CatPred）可能将 `U` 映射为 `<unk>`/`X`。

### 5.2 UniProtKB 在线核验（26 个关键与标记酶）
通过 `uniprot-database`（`uniprot_tools.py search`）跨 *E. coli* K-12（`83333`，11 条）、*S. cerevisiae*（`559292`，6 条）和 *H. sapiens*（`9606`，9 条）查询：
- **成功匹配且经审阅（Swiss-Prot）：** `26 / 26`（100%）
- **序列长度不匹配：** `0 / 26`
- **分子量漂移（`> 0.1 kDa`）：** `0 / 26`（`max |ΔMW| = 0.000 kDa`）
- **EC 编号不匹配：** `0 / 26`

---

## 6. 外部整理动力学、浓度与蛋白质组数据表

| 数据表 | 行数 | 缺失 / 非正值 | 边界与领域发现 |
|---|---:|---:|---|
| `data/external/metabolite_conc_curated.csv` | 257 | 0 / 0 | 3 类生物（`ecoli`=119、`mammalian`=74、`yeast`=64）；范围 `1.30e-4`–`96.0` mM；**0** 条超出 `[x_min, x_max]`；**0** 组重复 `(organism, bigg_id)` 键。 |
| `data/external/ich360_curated_kinetics.csv` | 1,293 | `km_mM`: 1 NaN（`PIt2rpp_fw`）；0 非正值 | `kcat` `2.67e-3`–`5,794` s⁻¹；`Km` `3.40e-4`–`445.2` mM；`MW` `18.0`–`4,586.6` kDa（58 行 `> 500 kDa` 均为真实全酶复合物：`PDH` 4,586.6 kDa、`AdhE` 螺旋体 3,845.1 kDa、`AKGDH` 2,418.4 kDa、`GLNS` 十二聚体 622.8 kDa）。 |
| `data/external/gotenzymes2_bigg_kinetics.csv` | 22,550 | 0 / 0 | 14 个 BiGG 模型；`Topt` 与 `Tm` 100% 位于 `[0, 120]` / `[10, 130]` °C。**9 行 `kcat > 1e5 s⁻¹`：** 7 个过氧化氢酶（`CAT`/`CATpp`，EC `1.11.1.6`，最高 `5.87e5` s⁻¹）和 1 个碳酸酐酶（`HCO3E`，EC `4.2.1.1`，`1.99e5` s⁻¹）属于扩散极限酶；**1 个可疑离群值**（`STM_v1_0` `TKT2` `STM3076`，EC `2.2.1.1`，`kcat = 104,000 s⁻¹`，约为生理转酮醇酶的 1,000 倍）。**3 行 `Km > 100 mM`：** 均为 `ACNML`（EC `4.1.3.3`，`acmana_c`，103.5–180.0 mM）。 |
| `data/external/proteome_ecoli_schmidt.csv` | 3,878 | 0 / 0 | 14 个条件；映射的代谢酶质量分数在生理生长条件下总计 `0.232`–`0.341 g/gDW`（`paxDB` 基线 `0.053`）。 |

---

## 7. v0.2 修复清单

1. 使用修补后的 `track2/` 脚本重新生成 `data/track2/ecoli_core_*.csv` 与 `data/openbigg_kinetics/openbigg_*.csv`，消除 `nadh` -> `NAD+` 氧化还原碰撞与 Yeast9 `substrate_bare == "s"` 折叠问题。
2. 在 Track 2 CatPred 流水线中通过 `openfec.biochem_qa.validate_smiles()` 增加推理前过滤器，显式隔离通配符（`*`）SMILES，而非依赖 CatPred 静默跳过。
3. 在后续 ML 动力学重训前，将代谢物 SMILES 标准化至生理 pH 7.4 及立体特异 D/L 异构体（`g3p_c`、`icit_c`、`lneldccoa`/`lnlccoa`）。
4. 若将 `kcat` 边界耦合进多物种酶约束扫描，需对 `GotEnzymes2` 中 `STM_v1_0` `TKT2` `kcat = 104,000 s⁻¹` 这一单一离群值进行封顶或审计（现已通过可选参数 `--max-kcat-s1` 提供防护）。
