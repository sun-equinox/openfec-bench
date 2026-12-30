# OpenFEC-Bench Biochemical Data Integrity Audit

**Language / 语言**: **English** | [简体中文](BIOCHEM_QA_AUDIT.zh-CN.md)

> **Audit Date (UTC):** 2026-12-29  
> **Machine-Readable Report:** [`results/biochem_qa_report.json`](../results/biochem_qa_report.json)  
> **Reusable QA Module & CLI:** [`openfec/biochem_qa.py`](../openfec/biochem_qa.py), [`scripts/audit_biochem_data.py`](../scripts/audit_biochem_data.py)  
> **Offline Regression Suite:** [`tests/test_biochem_qa.py`](../tests/test_biochem_qa.py)  
> **Tools & Data Sources Attribution:** This audit used **RDKit** (`2026.09.3`, BSD 3-Clause License, https://www.rdkit.org/), **PubChem PUG-REST** (`pubchem-database` science plugin, https://pubchem.ncbi.nlm.nih.gov/docs/citation-guidelines), and **UniProtKB REST API** (`uniprot-database` science plugin, CC BY 4.0, https://www.uniprot.org/help/license). Please review upstream licensing terms when reusing database outputs.

---

## 1. Executive Summary

We audited all curated metabolite SMILES, intracellular concentrations, enzyme sequences/UniProt mappings, proteome allocations, and kinetic parameter tables across `data/external/`, `data/track2/`, and `data/openbigg_kinetics/` using RDKit sanitization, InChIKey canonicalization, pH 7.4 ionization SMARTS checks, and live cross-verification against PubChem PUG-REST (15 key/flagged metabolites) and UniProtKB (26 key/flagged enzymes across *E. coli*, *S. cerevisiae*, and *H. sapiens*).

**Key Outcomes:**
- **Two genuine code bugs verified and fixed surgically in `track2/`** (with archived CSV snapshots preserved untouched and documented below as v0.1.0-alpha errata):
  1. **Critical (`nadh` -> oxidized `NAD+` redox collision):** `track2/prepare_ecoli_core_inputs.py` stripped `- reduced` / `- oxidized` suffixes during PubChem name fallback, causing `nadh_c` (*"Nicotinamide adenine dinucleotide - reduced"*) to resolve to oxidized **NAD+** (`CID 5892`, `BAWFJGJZGIEFAR-NNYOXOHSSA-N`) instead of reduced **NADH** (`CID 439153`, `BOPGDPNILDQYTO-NNYOXOHSSA-N`). `track2/openbigg_sources.py` then overwrote `mnx_idx["bigg:nadh"]`, propagating the oxidized `NAD+` SMILES into `openbigg_km_input.csv` and `openbigg_kcat_input.csv` across all 3 species.
  2. **High (Yeast9 `substrate_bare == "s"` collapse):** `track2/build_openbigg_kinetics.py::_bare_met_id()` stripped `_XXXX` from 105 unannotated Yeast9 SBML IDs (`s_0834`, `s_0279`, `s_1371`, etc., **149 rows** in `openbigg_km_input.csv`), collapsing them to `substrate_bare = "s"`.
- **Zero syntax/RDKit parse errors** across all **11,080** SMILES rows in the repository.
- **26/26 live UniProtKB checks passed with zero drift** (100% reviewed Swiss-Prot, 0 length mismatches, `0.000 kDa` MW drift, 0 EC mismatches), and **0** accession/MW/EC/`pdbpath` violations across all **1,746** unique proteins in `openbigg_unique_proteins.csv`.
- **7 biological selenoproteins (`U` = selenocysteine)** and **555 pseudo-atom/wildcard (`*`) SMILES rows** (CatPred silently skips `*`) are quantitatively catalogued for v0.2 remediation.

---

## 2. Verified Code Bugs Fixed in `track2/`

| # | Severity | File & Function | Root Cause | Archived Data Impact (v0.1.0-alpha Errata) | Fix Applied |
|---|---|---|---|---|---|
| 1 | **Critical** | `track2/prepare_ecoli_core_inputs.py` (`resolve_metabolite_smiles`) + `track2/openbigg_sources.py` (`build_metanetx_smiles_index`) | Stripped `- reduced` / `- oxidized` from metabolite names on PubChem miss, resolving `nadh_c` to oxidized `NAD+`; `openbigg_sources.py` then clobbered `mnx_idx["bigg:nadh"]` via direct assignment. | `nadh` shares identical oxidized `NAD+` SMILES (`BAWFJGJZGIEFAR-NNYOXOHSSA-N`) with `nad` in `ecoli_core_mapping_summary.json`, `ecoli_core_km/kcat_input.csv`, and all 3 species of `openbigg_km/kcat_input.csv`. | Removed redox-suffix stripping (falls back to PubChem SID / curated `FALLBACK_SMILES["nadh"]`); switched `openbigg_sources.py` to `index.setdefault(...)`. |
| 2 | **High** | `track2/build_openbigg_kinetics.py` (`_bare_met_id`) | Regex `re.sub(r"_[a-zA-Z0-9]+$", "", met.id)` stripped numeric suffixes from generic Yeast9 SBML IDs lacking `bigg.metabolite` annotations. | **149 rows** (**105 unique Yeast9 IDs**, e.g., `s_0146`, `s_0834`, `s_1371`) collapsed to `substrate_bare = "s"` in `openbigg_km_input.csv`, creating 6 false `substrate_bare` collisions. | Guarded generic `^[a-z]_\d+$` IDs in `_bare_met_id()` so they preserve their full SBML identifier. |

---

## 3. Offline RDKit SMILES, Wildcard, Chirality & pH 7.4 Audit

| Table | Rows | Unique SMILES | Invalid / Empty | Wildcard (`*`) Rows (Unique) | Unassigned Chiral (Unique) | Non-pH 7.4 Ionizable (Unique) | Charged / Neutral (Unique) | ID-Structure Collisions |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `data/track2/ecoli_core_km_input.csv` | 94 | 35 | 0 / 0 | 0 (0) | 9 | 27 | 7 / 28 | 0 |
| `data/track2/ecoli_core_kcat_input.csv` | 63 | 39 | 0 / 0 | 0 (0) | 24 | 34 | 16 / 23 | 1 (`RPE`/`RPI` same reactant `ru5p__D_c`, expected) |
| `data/track2/ecoli_core_mapping_summary.json` | 45 | 44 | 0 / 0 | 0 (0) | 13 | 29 | 10 / 34 | **1** (`nad_c`, `nadh_c` redox bug) |
| `data/openbigg_kinetics/openbigg_km_input.csv` | 5,808 | 1,197 | 0 / 0 | **273** (76) | 491 | 170 | 759 / 438 | **14** (3× `nad`/`nadh`, 6× Yeast9 `s`, `dsb*`, tRNA, `lneldccoa`/`lnlccoa`, `fru`/`fru_B`, `gal`/`a_gal__D`) |
| `data/openbigg_kinetics/openbigg_kcat_input.csv` | 3,543 | 1,822 | 0 / 0 | **250** (173) | 1,280 | 937 | 1,255 / 567 | — |
| `data/openbigg_kinetics/eval_brenda_km_ood.csv` | 800 | 380 | 0 / 0 | **17** (6) | 128 | 257 | 28 / 352 | — |
| `data/openbigg_kinetics/eval_brenda_kcat_ood.csv` | 772 | 391 | 0 / 0 | **15** (6) | 232 | 328 | 93 / 298 | — |

**Key Cheminformatics Observations:**
- **Wildcard/pseudo-atom SMILES (`*`):** 273 rows in `openbigg_km_input.csv` and 250 rows in `openbigg_kcat_input.csv` represent polymeric/carrier substrates (acyl-ACP `[*]SC(=O)...`, tRNA 3'-CCA `[*]OP(=O)([O-])...`, and *E. coli* periplasmic disulfide isomerases `dsbcox`/`dsbdox`/`dsbgox` mapped to `[H][*]([H])([H])[H]`). CatPred silently drops pseudo-atom SMILES; downstream evaluation should explicitly filter or report wildcard coverage.
- **Mixed Protonation States:** `track2` and `openbigg` mix neutral acids (`akg_c`, `atp_c`, `pep_c`) with deprotonated anions (`cit_c` −3, `fum_c` −2, `mal__L_c` −2, `pyr_c` −1, `nadp_c` −3). Standardizing to physiological pH 7.4 (via `cheminformatics_core/scripts/standardize_physiological_ionization.py`) is recommended for v0.2.
- **Stereochemical Collapses:** In `human_RECON1_core`, `lneldccoa` (linoelaidoyl-CoA, *trans*) and `lnlccoa` (linoleoyl-CoA, *cis*) share identical SMILES (`YECLLIMZHNYFCK-RRNJGNTNSA-J`). In `e_coli_core`, `g3p_c` and `icit_c` lack assigned stereocenters.

---

## 4. Live PubChem PUG-REST Cross-Verification (15 Metabolites)

| BiGG ID | Query Name | PubChem CID | Local InChIKey | PubChem InChIKey | Charge (Local) | Audit Status |
|---|---|---:|---|---|---:|---|
| `nad_c` | NAD+ | 5892 | `BAWFJGJZGIEFAR-NNYOXOHSSA-N` | `BAWFJGJZGIEFAR-NNYOXOHSSA-N` | 0 | Exact match |
| `nadh_c` | NADH | 439153 | `BAWFJGJZGIEFAR-NNYOXOHSSA-N` | `BOPGDPNILDQYTO-NNYOXOHSSA-N` | 0 | **MISMATCH (oxidized NAD+ bug)** |
| `nadp_c` | NADP+ | 5885 | `XJLXINKUBYWONI-NNYOXOHSSA-K` | `XJLXINKUBYWONI-NNYOXOHSSA-N` | −3 | Protonation-only diff |
| `nadph_c` | NADPH | 5884 | `ACFIXJIJDZMPPO-NNYOXOHSSA-N` | `ACFIXJIJDZMPPO-NNYOXOHSSA-N` | 0 | Exact match |
| `atp_c` | ATP | 5957 | `ZKHQWZAMYRWXGA-KQYNXXCUSA-N` | `ZKHQWZAMYRWXGA-KQYNXXCUSA-N` | 0 | Exact match |
| `adp_c` | ADP | 6022 | `XTWYTFMLZFPYCI-KQYNXXCUSA-N` | `XTWYTFMLZFPYCI-KQYNXXCUSA-N` | 0 | Exact match |
| `pyr_c` | pyruvic acid | 1060 | `LCTONWCANYUPML-UHFFFAOYSA-M` | `LCTONWCANYUPML-UHFFFAOYSA-N` | −1 | Protonation-only diff |
| `akg_c` | alpha-ketoglutaric acid | 51 | `KPGXRSRHYNQIFN-UHFFFAOYSA-N` | `KPGXRSRHYNQIFN-UHFFFAOYSA-N` | 0 | Exact match |
| `cit_c` | citric acid | 311 | `KRKNYBCHXYNGOX-UHFFFAOYSA-K` | `KRKNYBCHXYNGOX-UHFFFAOYSA-N` | −3 | Protonation-only diff |
| `icit_c` | isocitric acid | 1198 | `ODBLHEXUDAPZAU-UHFFFAOYSA-N` | `ODBLHEXUDAPZAU-UHFFFAOYSA-N` | 0 | Exact match (both racemic) |
| `g3p_c` | D-glyceraldehyde 3-phosphate | 439168 | `LXJXRIRHZLFYRP-UHFFFAOYSA-N` | `LXJXRIRHZLFYRP-VKHMYHEASA-N` | 0 | **Stereo-only diff (racemic local)** |
| `pep_c` | phosphoenolpyruvate | 1005 | `DTBNBXWJWCWCIK-UHFFFAOYSA-N` | `DTBNBXWJWCWCIK-UHFFFAOYSA-N` | 0 | Exact match |
| `g6p_c` | D-glucose 6-phosphate | 439958 | `VFRROHXSMXFLSN-SLPGGIOYSA-N` | `VFRROHXSMXFLSN-SLPGGIOYSA-N` | 0 | Exact match |
| `fum_c` | fumaric acid | 444972 | `VZCYOOQTPOCHFL-OWOJBTEDSA-L` | `VZCYOOQTPOCHFL-OWOJBTEDSA-N` | −2 | Protonation-only diff |
| `accoa_c` | acetyl-CoA | 444493 | `ZSLZBFCDCINBPY-ZSJPKINUSA-N` | `ZSLZBFCDCINBPY-ZSJPKINUSA-N` | 0 | Exact match |

---

## 5. Protein Sequence, UniProtKB, EC & MW Audit

### 5.1 Offline Corpus Integrity (`openbigg_unique_proteins.csv`, $n = 1,746$, and `ecoli_core_kcat_input.csv`, $n = 58$)
- **Invalid UniProt accessions:** `0`
- **Invalid sequence characters (non-20-AA excluding `U`/`O`):** `0`
- **Sequence length (`seq_len`) mismatches / outside PLM window `[30, 1022]`:** `0` / `0`
- **Monomeric MW/AA anomalies (`< 0.085` or `> 0.145` kDa/aa):** `0`
- **Invalid EC strings:** `0`
- **`pdbpath` <-> `sequence` bijection violations:** `0` (the 4 identical-sequence yeast paralog rows — `DDI2`/`DDI3` `P0CH63`/`P0CH64` and `DSF1`/`MAN2` `P0CX08`/`P0CX09` — correctly share canonical `pdbpath`s `AF-P0CH63-F1-model_v4.pdb` and `AF-P0CX08-F1-model_v4.pdb`).
- **7 Biological Selenoproteins (`U` = selenocysteine):** *E. coli* `P07658` (`fdhF`, 715 aa) and human `P07203` (`GPX1`), `P18283` (`GPX2`), `P36969` (`GPX4`), `Q16881` (`TXNRD1`), `Q86VQ6` (`TXNRD3`), `Q9NNW7` (`TXNRD2`). All 7 are genuine Swiss-Prot selenoproteins; note that protein language models (ESM-2 / CatPred) may map `U` to `<unk>`/`X`.

### 5.2 Live UniProtKB Verification (26 Key & Flagged Enzymes)
Queried via `uniprot-database` (`uniprot_tools.py search`) across *E. coli* K-12 (`83333`, 11 entries), *S. cerevisiae* (`559292`, 6 entries), and *H. sapiens* (`9606`, 9 entries):
- **Found & Reviewed (Swiss-Prot):** `26 / 26` (100%)
- **Sequence Length Mismatches:** `0 / 26`
- **Molecular Weight Drift (`> 0.1 kDa`):** `0 / 26` (`max |ΔMW| = 0.000 kDa`)
- **EC Number Mismatches:** `0 / 26`

---

## 6. External Curated Kinetics, Concentrations & Proteome Tables

| Table | Rows | Missing / Nonpositive | Bounds & Domain Findings |
|---|---:|---:|---|
| `data/external/metabolite_conc_curated.csv` | 257 | 0 / 0 | 3 organisms (`ecoli`=119, `mammalian`=74, `yeast`=64); range `1.30e-4`–`96.0` mM; **0** out-of-bounds `[x_min, x_max]`; **0** duplicate `(organism, bigg_id)` keys. |
| `data/external/ich360_curated_kinetics.csv` | 1,293 | `km_mM`: 1 NaN (`PIt2rpp_fw`); 0 nonpositive | `kcat` `2.67e-3`–`5,794` s⁻¹; `Km` `3.40e-4`–`445.2` mM; `MW` `18.0`–`4,586.6` kDa (58 rows `> 500 kDa` are valid holoenzyme complexes: `PDH` 4,586.6 kDa, `AdhE` spirosome 3,845.1 kDa, `AKGDH` 2,418.4 kDa, `GLNS` dodecamer 622.8 kDa). |
| `data/external/gotenzymes2_bigg_kinetics.csv` | 22,550 | 0 / 0 | 14 BiGG models; `Topt` & `Tm` 100% within `[0, 120]` / `[10, 130]` °C. **9 rows with `kcat > 1e5 s⁻¹`:** 7 catalases (`CAT`/`CATpp`, EC `1.11.1.6`, up to `5.87e5` s⁻¹) and 1 carbonic anhydrase (`HCO3E`, EC `4.2.1.1`, `1.99e5` s⁻¹) are diffusion-limited; **1 suspicious outlier** (`STM_v1_0` `TKT2` `STM3076`, EC `2.2.1.1`, `kcat = 104,000 s⁻¹`, ~1,000× above physiological transketolase). **3 rows with `Km > 100 mM`:** all `ACNML` (EC `4.1.3.3`, `acmana_c`, 103.5–180.0 mM). |
| `data/external/proteome_ecoli_schmidt.csv` | 3,878 | 0 / 0 | 14 conditions; mapped metabolic enzyme mass fraction totals `0.232`–`0.341 g/gDW` across physiological growth conditions (`paxDB` baseline `0.053`). |

---

## 7. v0.2 Remediation Checklist

1. Regenerate `data/track2/ecoli_core_*.csv` and `data/openbigg_kinetics/openbigg_*.csv` using the patched `track2/` scripts to eliminate the `nadh` -> `NAD+` redox collision and Yeast9 `substrate_bare == "s"` collapse.
2. Add a pre-inference filter in Track 2 CatPred pipelines using `openfec.biochem_qa.validate_smiles()` to quarantine wildcard (`*`) SMILES explicitly rather than relying on CatPred silent skipping.
3. Standardize metabolite SMILES to physiological pH 7.4 and stereospecific D/L isomers (`g3p_c`, `icit_c`, `lneldccoa`/`lnlccoa`) before v0.2 ML kinetic retraining.
4. Cap or audit the single `GotEnzymes2` `STM_v1_0` `TKT2` `kcat = 104,000 s⁻¹` outlier if `kcat` bounds are coupled into v0.2 multi-species enzyme-constrained sweeps.
