# OpenFEC-Bench 生化数据完整性审计

**Language / 语言**: [English](BIOCHEM_QA_AUDIT.md) | **简体中文**

> **审计日期（UTC）：** 2026-12-29  
> **机器可读报告：** [`results/biochem_qa_report.json`](../results/biochem_qa_report.json)  
> **可复用 QA 模块与 CLI：** [`openfec/biochem_qa.py`](../openfec/biochem_qa.py)、[`scripts/audit_biochem_data.py`](../scripts/audit_biochem_data.py)  
> **离线回归测试套件：** [`tests/test_biochem_qa.py`](../tests/test_biochem_qa.py)  
> **工具与数据源署名：** 本次审计使用了 **RDKit**（`2026.09.3`，BSD 3-Clause 许可，<https://www.rdkit.org/>）、**PubChem PUG-REST API**（<https://pubchem.ncbi.nlm.nih.gov/docs/citation-guidelines>）以及 **UniProtKB REST API**（CC BY 4.0，<https://www.uniprot.org/help/license>）。复用数据库输出时，请查阅上游许可条款。

---

## 1. 执行摘要

针对 `data/external/`、`data/track2/` 与 `data/openbigg_kinetics/` 中的全部人工校审代谢物 SMILES、胞内浓度、酶序列与 UniProt 映射、蛋白质组资源分配及动力学参数表，我们开展了系统性数据完整性审计。审计流程涵盖 RDKit 化学结构合法性校验（sanitization）、InChIKey 规范化、pH 7.4 电离状态 SMARTS 检查，以及基于 PubChem PUG-REST（15 个关键/存疑代谢物）和 UniProtKB（跨 *E. coli*、*S. cerevisiae* 与 *H. sapiens* 的 26 个关键/存疑酶）的在线交叉核验。

**主要结论：**
- **在 `track2/` 中定位并精准修复了两处真实代码缺陷**（归档 CSV 快照原样保留，并作为 `v0.1.0-alpha` 勘误记录如下）：
  1. **严重（`nadh` 误映射为氧化态 `NAD+` 的氧化还原态错配）：** `track2/prepare_ecoli_core_inputs.py` 在 PubChem 名称回退检索时移除了 `- reduced` / `- oxidized` 后缀，导致 `nadh_c`（*"Nicotinamide adenine dinucleotide - reduced"*）被错误解析为氧化态 **NAD+**（`CID 5892`，`BAWFJGJZGIEFAR-NNYOXOHSSA-N`），而非还原态 **NADH**（`CID 439153`，`BOPGDPNILDQYTO-NNYOXOHSSA-N`）。随后 `track2/openbigg_sources.py` 覆写了 `mnx_idx["bigg:nadh"]`，将该氧化态 `NAD+` SMILES 传播至全部 3 个物种的 `openbigg_km_input.csv` 与 `openbigg_kcat_input.csv`。
  2. **高危（Yeast9 `substrate_bare == "s"` 标识坍缩）：** `track2/build_openbigg_kinetics.py::_bare_met_id()` 剥离了 105 个缺乏注释的 Yeast9 SBML ID（`s_0834`、`s_0279`、`s_1371` 等，在 `openbigg_km_input.csv` 中涉及 **149 行**）的 `_XXXX` 后缀，致使这些代谢物全部坍缩为 `substrate_bare = "s"`。
- 仓库内全部 **11,080** 条 SMILES 记录均通过解析，**零语法/RDKit 校验错误**。
- **26/26 条在线 UniProtKB 核验零漂移通过**（全部命中且均为人工审阅的 Swiss-Prot 条目、0 处长度不匹配、`0.000 kDa` 分子量漂移、0 处 EC 编号不匹配）；`openbigg_unique_proteins.csv` 中的全部 **1,746** 个唯一蛋白质均**无**登录号、分子量、EC 编号或 `pdbpath` 异常。
- 已定量编目 **7 个天然硒蛋白（`U` = 硒代半胱氨酸）** 及 **555 条伪原子/通配符（`*`）SMILES 记录**（CatPred 会静默跳过 `*`），为 v0.2 后续修复提供依据。

---

## 2. 已在 `track2/` 中修复的真实代码缺陷

| # | 严重度 | 文件与函数 | 根本原因 | 归档数据影响（`v0.1.0-alpha` 勘误） | 已实施修复 |
|---|---|---|---|---|---|
| 1 | **严重** | `track2/prepare_ecoli_core_inputs.py`（`resolve_metabolite_smiles`）+ `track2/openbigg_sources.py`（`build_metanetx_smiles_index`） | PubChem 检索未命中时剥离了代谢物名称中的 `- reduced` / `- oxidized` 后缀，将 `nadh_c` 误解析为氧化态 `NAD+`；随后 `openbigg_sources.py` 通过直接赋值覆写了 `mnx_idx["bigg:nadh"]`。 | 在 `ecoli_core_mapping_summary.json`、`ecoli_core_km/kcat_input.csv` 及全部 3 个物种的 `openbigg_km/kcat_input.csv` 中，`nadh` 与 `nad` 共用了同一氧化态 `NAD+` SMILES（`BAWFJGJZGIEFAR-NNYOXOHSSA-N`）。 | 移除氧化还原后缀剥离逻辑（未命中时回退至 PubChem SID 或人工校审的 `FALLBACK_SMILES["nadh"]`）；将 `openbigg_sources.py` 中的直接赋值改为 `index.setdefault(...)`。 |
| 2 | **高危** | `track2/build_openbigg_kinetics.py`（`_bare_met_id`） | 正则表达式 `re.sub(r"_[a-zA-Z0-9]+$", "", met.id)` 误删了缺乏 `bigg.metabolite` 注释的通用 Yeast9 SBML ID 的数字后缀。 | `openbigg_km_input.csv` 中 **149 行**（涉及 **105 个唯一 Yeast9 ID**，如 `s_0146`、`s_0834`、`s_1371`）坍缩为 `substrate_bare = "s"`，引发 6 组虚假的 `substrate_bare` 映射冲突。 | 在 `_bare_met_id()` 中对 `^[a-z]_\d+$` 格式的通用 ID 增加保护，保留完整 SBML 标识符。 |

---

## 3. 离线 RDKit SMILES、通配符、手性与 pH 7.4 审计

| 数据表 | 行数 | 唯一 SMILES | 无效 / 空 | 通配符（`*`）行（唯一） | 未指认手性中心（唯一） | 非 pH 7.4 可电离（唯一） | 带电 / 中性（唯一） | ID-结构冲突 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `data/track2/ecoli_core_km_input.csv` | 94 | 35 | 0 / 0 | 0 (0) | 9 | 27 | 7 / 28 | 0 |
| `data/track2/ecoli_core_kcat_input.csv` | 63 | 39 | 0 / 0 | 0 (0) | 24 | 34 | 16 / 23 | 1（`RPE`/`RPI` 共用反应物 `ru5p__D_c`，属预期行为） |
| `data/track2/ecoli_core_mapping_summary.json` | 45 | 44 | 0 / 0 | 0 (0) | 13 | 29 | 10 / 34 | **1**（`nad_c`、`nadh_c` 氧化还原态错配缺陷） |
| `data/openbigg_kinetics/openbigg_km_input.csv` | 5,808 | 1,197 | 0 / 0 | **273** (76) | 491 | 170 | 759 / 438 | **14**（3× `nad`/`nadh`、6× Yeast9 `s`、`dsb*`、tRNA、`lneldccoa`/`lnlccoa`、`fru`/`fru_B`、`gal`/`a_gal__D`） |
| `data/openbigg_kinetics/openbigg_kcat_input.csv` | 3,543 | 1,822 | 0 / 0 | **250** (173) | 1,280 | 937 | 1,255 / 567 | — |
| `data/openbigg_kinetics/eval_brenda_km_ood.csv` | 800 | 380 | 0 / 0 | **17** (6) | 128 | 257 | 28 / 352 | — |
| `data/openbigg_kinetics/eval_brenda_kcat_ood.csv` | 772 | 391 | 0 / 0 | **15** (6) | 232 | 328 | 93 / 298 | — |

**关键化学信息学发现：**
- **通配符/伪原子 SMILES（`*`）：** `openbigg_km_input.csv` 中的 273 行与 `openbigg_kcat_input.csv` 中的 250 行对应聚合物或载体类底物（如 acyl-ACP `[*]SC(=O)...`、tRNA 3'-CCA `[*]OP(=O)([O-])...`，以及被映射为 `[H][*]([H])([H])[H]` 的 *E. coli* 周质二硫键异构酶 `dsbcox`/`dsbdox`/`dsbgox`）。CatPred 会静默丢弃含伪原子的 SMILES，因此下游评估应显式过滤或单独报告通配符覆盖率。
- **质子化状态混杂：** `track2` 与 `openbigg` 数据集中混杂了中性酸形式（`akg_c`、`atp_c`、`pep_c`）与去质子化阴离子形式（`cit_c` −3、`fum_c` −2、`mal__L_c` −2、`pyr_c` −1、`nadp_c` −3）。建议在 v0.2 中采用标准 RDKit 生理 pH（7.4）电离态标准化流程统一处理。
- **立体构型混淆：** 在 `human_RECON1_core` 中，`lneldccoa`（反式亚油酰-CoA，linoelaidoyl-CoA）与 `lnlccoa`（顺式亚油酰-CoA，linoleoyl-CoA）共用了完全相同的 SMILES（`YECLLIMZHNYFCK-RRNJGNTNSA-J`）。在 `e_coli_core` 中，`g3p_c` 与 `icit_c` 存在未指认手性中心。

---

## 4. PubChem PUG-REST 在线交叉核验（15 个代谢物）

| BiGG ID | 查询名称 | PubChem CID | 本地 InChIKey | PubChem InChIKey | 电荷（本地） | 审计状态 |
|---|---|---:|---|---|---:|---|
| `nad_c` | NAD+ | 5892 | `BAWFJGJZGIEFAR-NNYOXOHSSA-N` | `BAWFJGJZGIEFAR-NNYOXOHSSA-N` | 0 | 完全一致 |
| `nadh_c` | NADH | 439153 | `BAWFJGJZGIEFAR-NNYOXOHSSA-N` | `BOPGDPNILDQYTO-NNYOXOHSSA-N` | 0 | **不匹配（氧化态 NAD+ 错配缺陷）** |
| `nadp_c` | NADP+ | 5885 | `XJLXINKUBYWONI-NNYOXOHSSA-K` | `XJLXINKUBYWONI-NNYOXOHSSA-N` | −3 | 仅质子化状态差异 |
| `nadph_c` | NADPH | 5884 | `ACFIXJIJDZMPPO-NNYOXOHSSA-N` | `ACFIXJIJDZMPPO-NNYOXOHSSA-N` | 0 | 完全一致 |
| `atp_c` | ATP | 5957 | `ZKHQWZAMYRWXGA-KQYNXXCUSA-N` | `ZKHQWZAMYRWXGA-KQYNXXCUSA-N` | 0 | 完全一致 |
| `adp_c` | ADP | 6022 | `XTWYTFMLZFPYCI-KQYNXXCUSA-N` | `XTWYTFMLZFPYCI-KQYNXXCUSA-N` | 0 | 完全一致 |
| `pyr_c` | pyruvic acid | 1060 | `LCTONWCANYUPML-UHFFFAOYSA-M` | `LCTONWCANYUPML-UHFFFAOYSA-N` | −1 | 仅质子化状态差异 |
| `akg_c` | alpha-ketoglutaric acid | 51 | `KPGXRSRHYNQIFN-UHFFFAOYSA-N` | `KPGXRSRHYNQIFN-UHFFFAOYSA-N` | 0 | 完全一致 |
| `cit_c` | citric acid | 311 | `KRKNYBCHXYNGOX-UHFFFAOYSA-K` | `KRKNYBCHXYNGOX-UHFFFAOYSA-N` | −3 | 仅质子化状态差异 |
| `icit_c` | isocitric acid | 1198 | `ODBLHEXUDAPZAU-UHFFFAOYSA-N` | `ODBLHEXUDAPZAU-UHFFFAOYSA-N` | 0 | 完全一致（均为外消旋体） |
| `g3p_c` | D-glyceraldehyde 3-phosphate | 439168 | `LXJXRIRHZLFYRP-UHFFFAOYSA-N` | `LXJXRIRHZLFYRP-VKHMYHEASA-N` | 0 | **仅立体构型差异（本地为外消旋体）** |
| `pep_c` | phosphoenolpyruvate | 1005 | `DTBNBXWJWCWCIK-UHFFFAOYSA-N` | `DTBNBXWJWCWCIK-UHFFFAOYSA-N` | 0 | 完全一致 |
| `g6p_c` | D-glucose 6-phosphate | 439958 | `VFRROHXSMXFLSN-SLPGGIOYSA-N` | `VFRROHXSMXFLSN-SLPGGIOYSA-N` | 0 | 完全一致 |
| `fum_c` | fumaric acid | 444972 | `VZCYOOQTPOCHFL-OWOJBTEDSA-L` | `VZCYOOQTPOCHFL-OWOJBTEDSA-N` | −2 | 仅质子化状态差异 |
| `accoa_c` | acetyl-CoA | 444493 | `ZSLZBFCDCINBPY-ZSJPKINUSA-N` | `ZSLZBFCDCINBPY-ZSJPKINUSA-N` | 0 | 完全一致 |

---

## 5. 蛋白质序列、UniProtKB、EC 编号与分子量审计

### 5.1 离线序列集完整性（`openbigg_unique_proteins.csv`, $n = 1,746$；`ecoli_core_kcat_input.csv`, $n = 58$）
- **无效 UniProt 登录号：** `0`
- **非法序列字符（除 `U`/`O` 外的非 20 种标准氨基酸）：** `0`
- **序列长度（`seq_len`）不匹配 / 超出 PLM 窗口 `[30, 1022]`：** `0` / `0`
- **单体平均残基分子量异常（`< 0.085` 或 `> 0.145` kDa/aa）：** `0`
- **无效 EC 编号字符串：** `0`
- **`pdbpath` 与 `sequence` 一一对应冲突：** `0`（4 行序列完全一致的酵母旁系同源蛋白——`DDI2`/`DDI3` `P0CH63`/`P0CH64` 与 `DSF1`/`MAN2` `P0CX08`/`P0CX09`——均正确共用了规范 `pdbpath`：`AF-P0CH63-F1-model_v4.pdb` 与 `AF-P0CX08-F1-model_v4.pdb`）。
- **7 个天然硒蛋白（`U` = 硒代半胱氨酸）：** *E. coli* `P07658`（`fdhF`，715 aa）以及人类 `P07203`（`GPX1`）、`P18283`（`GPX2`）、`P36969`（`GPX4`）、`Q16881`（`TXNRD1`）、`Q86VQ6`（`TXNRD3`）、`Q9NNW7`（`TXNRD2`）。这 7 个条目均为真实的 Swiss-Prot 硒蛋白；需注意蛋白质语言模型（ESM-2 / CatPred）在编码时可能将 `U` 映射为 `<unk>` 或 `X`。

### 5.2 UniProtKB 在线核验（26 个关键与存疑酶）
通过 UniProtKB REST API 对 *E. coli* K-12（`83333`，11 条）、*S. cerevisiae*（`559292`，6 条）与 *H. sapiens*（`9606`，9 条）进行了在线检索核验：
- **全部命中且均为人工审阅的 Swiss-Prot 条目：** `26 / 26`（100%）
- **序列长度不匹配：** `0 / 26`
- **分子量漂移（`> 0.1 kDa`）：** `0 / 26`（`max |ΔMW| = 0.000 kDa`）
- **EC 编号不匹配：** `0 / 26`

---

## 6. 外部人工校审动力学、浓度与蛋白质组数据表

| 数据表 | 行数 | 缺失 / 非正值 | 数值范围与领域核查发现 |
|---|---:|---:|---|
| `data/external/metabolite_conc_curated.csv` | 257 | 0 / 0 | 涵盖 3 类生物（`ecoli`=119、`mammalian`=74、`yeast`=64）；浓度范围 `1.30e-4`–`96.0` mM；**0** 条超出 `[x_min, x_max]`；**0** 组重复 `(organism, bigg_id)` 主键。 |
| `data/external/ich360_curated_kinetics.csv` | 1,293 | `km_mM`: 1 NaN（`PIt2rpp_fw`）；0 非正值 | `kcat` 范围 `2.67e-3`–`5,794` s⁻¹；`Km` 范围 `3.40e-4`–`445.2` mM；`MW` 范围 `18.0`–`4,586.6` kDa（58 行 `> 500 kDa` 均为真实全酶复合物，包括 `PDH` 4,586.6 kDa、`AdhE` 螺旋丝复合物（spirosome）3,845.1 kDa、`AKGDH` 2,418.4 kDa、`GLNS` 十二聚体 622.8 kDa）。 |
| `data/external/gotenzymes2_bigg_kinetics.csv` | 22,550 | 0 / 0 | 覆盖 14 个 BiGG 模型；`Topt` 与 `Tm` 100% 落于 `[0, 120]` / `[10, 130]` °C 区间。**9 行 `kcat > 1e5 s⁻¹`：** 其中 7 个过氧化氢酶（`CAT`/`CATpp`，EC `1.11.1.6`，最高 `5.87e5` s⁻¹）和 1 个碳酸酐酶（`HCO3E`，EC `4.2.1.1`，`1.99e5` s⁻¹）属于扩散控制极限酶；**1 个可疑离群值**为 `STM_v1_0` `TKT2` `STM3076`（EC `2.2.1.1`，`kcat = 104,000 s⁻¹`，约为生理转酮醇酶活性的 1,000 倍）。**3 行 `Km > 100 mM`：** 均为 `ACNML`（EC `4.1.3.3`，`acmana_c`，103.5–180.0 mM）。 |
| `data/external/proteome_ecoli_schmidt.csv` | 3,878 | 0 / 0 | 涵盖 14 种培养条件；已映射代谢酶的质量分数在生理生长条件下合计 `0.232`–`0.341 g/gDW`（`paxDB` 基线为 `0.053`）。 |

---

## 7. v0.2 修复清单

1. 使用修补后的 `track2/` 脚本重新生成 `data/track2/ecoli_core_*.csv` 与 `data/openbigg_kinetics/openbigg_*.csv`，彻底消除 `nadh` -> `NAD+` 氧化还原态错配与 Yeast9 `substrate_bare == "s"` 标识坍缩问题。
2. 在 Track 2 CatPred 流水线中引入 `openfec.biochem_qa.validate_smiles()` 作为推理前过滤器，显式隔离含通配符（`*`）的 SMILES，避免依赖 CatPred 的静默跳过行为。
3. 在 v0.2 机器学习动力学模型重训前，将代谢物 SMILES 统一标准化至生理 pH 7.4 及立体特异 D/L 异构体（`g3p_c`、`icit_c`、`lneldccoa`/`lnlccoa`）。
4. 若在 v0.2 多物种酶约束扫描中耦合 `kcat` 上下界，应对 `GotEnzymes2` 中 `STM_v1_0` `TKT2` `kcat = 104,000 s⁻¹` 这一单一离群值进行上限截断或专项核查。
