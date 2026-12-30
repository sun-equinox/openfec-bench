# Literature Grounding, Citation Audit, and Multi-Species Validation Roadmap

**Language / 语言**: **English** | [简体中文](LITERATURE_AND_BENCHMARK_GROUNDING.zh-CN.md)

This document provides the primary bibliographic verification for all upstream methods, solvers, metabolic models, and experimental datasets used in OpenFEC-Bench (`v0.1.0-alpha`), positions OpenFEC-Bench relative to 2023–2026 enzyme-constrained and kinetic metabolic modeling benchmarks, and defines a curated, literature-grounded experimental validation blueprint to expand wet-lab anchoring beyond *Escherichia coli* in `v0.2`.

> **Bibliographic Database Provenance & Terms Notice**: All DOIs, PMIDs, PMCIDs, author rosters, journal metadata, and publication years below were verified directly via the installed `science` plugin database wrappers (`pubmed-database` / NCBI E-utilities, `literature-search-europepmc`, `literature-search-openalex`, and `literature-search-arxiv`). Users reusing retrieved metadata or full-text articles should review the upstream database terms and individual article licenses:
> - NCBI / PubMed: <https://pubmed.ncbi.nlm.nih.gov/disclaimer/> and <https://www.ncbi.nlm.nih.gov/home/about/policies/>
> - Europe PMC: <https://europepmc.org/>
> - OpenAlex: <https://help.openalex.org/>
> - arXiv API: <https://info.arxiv.org/help/api/index.html>

---

## 1. Verified Primary Bibliography of OpenFEC-Bench Inputs & Infrastructure

### 1.1 Core Methods, Solvers, and Frameworks

| Short Key | Verified Citation | DOI | PMID / PMCID | Role in OpenFEC-Bench |
|---|---|---|---|---|
| **Xiao 2023 (FEC)** | Xiao, F., Li, J. S., & Doyle, J. C. (2023). *Flux exponent control predicts metabolic dynamics from network structure*. 2023 American Control Conference (ACC), pp. 1189–1194. | `10.23919/ACC55779.2023.10156281` | — | Theoretical formulation of Flux Exponent Control (FEC-MPC) extended to GEMs. |
| **Ebrahim 2013 (COBRApy)** | Ebrahim, A., Lerman, J. A., Palsson, B. Ø., & Hyduke, D. R. (2013). *COBRApy: COnstraints-Based Reconstruction and Analysis for Python*. BMC Systems Biology, 7:74. | `10.1186/1752-0509-7-74` | PMID `23927696` | GEM loading, stoichiometric matrices, and pFBA steady-state baselines (`openfec/cobra_adapter.py`). |
| **Bekiaris & Klamt 2026 (COBRA-k)** | Bekiaris, P. S., & Klamt, S. (2026). *COBRA-k: A powerful framework bridging constraint-based and kinetic metabolic modeling*. Science Advances, 12(4):eaeb3022. | `10.1126/sciadv.aeb3022` | PMID `41564185` / `PMC12822651` | Gen-2 steady-state LP/NLP thermodynamic & enzyme-saturation benchmark (`openfec/cobrak_bridge.py`). |
| **Stellato 2020 (OSQP)** | Stellato, B., Banjac, G., Goulart, P., Bemporad, A., & Boyd, S. (2020). *OSQP: an operator splitting solver for quadratic programs*. Mathematical Programming Computation, 12(4):637–672. | `10.1007/s12532-020-00179-2` | — | Sparse QP solver underlying implicit-Euler FEC-MPC (`openfec/core.py`). |
| **Wächter & Biegler 2006 (IPOPT)** | Wächter, A., & Biegler, L. T. (2006; online 2005). *On the implementation of an interior-point filter line-search algorithm for large-scale nonlinear programming*. Mathematical Programming, 106(1):25–57. | `10.1007/s10107-004-0559-y` | — | Nonlinear interior-point solver (v3.14.20 + MUMPS) for `COBRA-k` `optimal_kappa_gamma` runs. |
| **Norsigian 2020 (BiGG Models)** | Norsigian, C. J., Pusarla, N., McConn, J. L., Yurkovich, J. T., Dräger, A., Palsson, B. Ø., & King, Z. (2020; online 2019). *BiGG Models 2020: multi-strain genome-scale models and expansion across the phylogenetic tree*. Nucleic Acids Research, 48(D1):D402–D406. | `10.1093/nar/gkz1054` | PMID `31696234` | Standardized source of the 14 cross-species GEMs (`openfec/multispecies.py`). |
| **Moretti 2026 (MetaNetX)** | Moretti, S., Niknejad, A., Pagni, M., & Mehl, F. (2026; online 2025). *MetaNetX: a bridge between metabolic resources for enhanced curation and multi-omics data harmonization*. Nucleic Acids Research, 54(D1):D617–D622. | `10.1093/nar/gkaf1286` | PMID `41296556` | Cross-referencing between BiGG reaction/metabolite IDs and KEGG/GotEnzymes2 identifiers. |

### 1.2 Kinetic Databases, Metabolomics, Proteomics, and *E. coli* Experimental Anchors

| Short Key | Verified Citation | DOI | PMID / PMCID | Role in OpenFEC-Bench |
|---|---|---|---|---|
| **Corrao 2025 (`iCH360`)** | Corrao, M., He, H., Liebermeister, W., Noor, E., & Bar-Even, A. (2025). *A compact model of Escherichia coli core and biosynthetic metabolism*. PLOS Computational Biology, 21(10):e1013564. | `10.1371/journal.pcbi.1013564` | PMID `41082574` / `PMC12533975` | Curated *E. coli* network, 1,293 kinetic rows (336 referenced $K_m$), and wet-lab flux anchor. |
| **Boorla & Maranas 2025 (`CatPred`)** | Boorla, V. S., & Maranas, C. D. (2025). *CatPred: a comprehensive framework for deep learning in vitro enzyme kinetic parameters*. Nature Communications, 16(1):2072. | `10.1038/s41467-025-57215-9` | PMID `40021618` | Zero-shot deep-learning $K_m$/$k_{\text{cat}}$ mean and uncertainty ensemble (`catpred_mean`, `catpred_uq`). |
| **Lyu 2026 (`GotEnzymes2`)** | Lyu, B., Wu, K., Huang, Y., Anton, M., Li, X., Viknander, S., et al. (2026). *GotEnzymes2: expanding coverage of enzyme kinetics and thermal properties*. Nucleic Acids Research, 54(D1):D583–D592. | `10.1093/nar/gkaf1053` | PMID `41171142` / `PMC12807647` | Precomputed cross-species $K_m$ table (22,550 rows across 14 BiGG species). |
| **Li 2023 (`GotEnzymes`)** | Li, F., Chen, Y., Anton, M., & Nielsen, J. (2023; online 2022). *GotEnzymes: an extensive database of enzyme parameter predictions*. Nucleic Acids Research, 51(D1):D583–D586. | `10.1093/nar/gkac831` | PMID `36169223` | Original GotEnzymes release predating GotEnzymes2. |
| **Park 2016** | Park, J. O., Rubin, S. A., Xu, Y.-F., Amador-Noguez, D., Fan, J., Shlomi, T., & Rabinowitz, J. D. (2016). *Metabolite concentrations, fluxes and free energies imply efficient enzyme usage*. Nature Chemical Biology, 12(7):482–489. | `10.1038/nchembio.2077` | PMID `27159581` | Measured intracellular concentrations (`ecoli`, `yeast`, `mammalian`) for elasticity $\varepsilon = 1/(1 + x/K_m)$. |
| **Bennett 2009** | Bennett, B. D., Kimball, E. H., Gao, M., Osterhout, R., Van Dien, S. J., & Rabinowitz, J. D. (2009). *Absolute metabolite concentrations and implied enzyme active site occupancy in Escherichia coli*. Nature Chemical Biology, 5(8):593–599. | `10.1038/nchembio.186` | PMID `19561621` | Absolute *E. coli* metabolite concentrations overlaid onto `metabolite_conc_curated.csv`. |
| **Ishii 2007** | Ishii, N., Nakahigashi, K., Baba, T., Robert, M., Soga, T., et al. (2007). *Multiple high-throughput analyses monitor the response of E. coli to perturbations*. Science, 316(5824):593–597. | `10.1126/science.1132067` | PMID `17379776` | Steady-state $^{13}\text{C}$ central-carbon fluxes ($D = 0.2\text{ h}^{-1}$, $n = 33$ matched) in `validate_exp_ecoli.py`. |
| **Yao 2011** | Yao, R., Hirose, Y., Sarkar, D., Nakahigashi, K., Ye, Q., & Shimizu, K. (2011). *Catabolic regulation analysis of Escherichia coli and its crp, mlc, mgsA, pgi and ptsG mutants*. Microbial Cell Factories, 10:67. | `10.1186/1475-2859-10-67` | PMID `21831320` | *E. coli* BW25113 glucose chemostat fluxes ($D = 0.2$–$0.7\text{ h}^{-1}$) & acetate overflow anchoring. |
| **Millard 2021** | Millard, P., Enjalbert, B., Uttenweiler-Joseph, S., Portais, J.-C., & Létisse, F. (2021). *Control and regulation of acetate overflow in Escherichia coli*. eLife, 10:e63661. | `10.7554/eLife.63661` | PMID `33720011` | Acetate overflow/switch/co-consumption time-courses (`1/10/30 mM`). |
| **Schmidt 2016** | Schmidt, A., Kochanowski, K., Vedelaar, S., Ahrné, E., Volkmer, B., et al. (2016). *The quantitative and condition-dependent Escherichia coli proteome*. Nature Biotechnology, 34(1):104–110. | `10.1038/nbt.3418` | PMID `26641532` | Quantitative *E. coli* proteome (`3,878` rows; `0.2777 g/gDW` glucose pool) for v0.2 $k_{\text{cat}}$ coupling. |

### 1.3 Core BiGG Reference GEM Publications (Primary Benchmark Organisms)

| Model ID | Organism | Verified Primary Reconstruction Reference | DOI | PMID |
|---|---|---|---|---|
| `e_coli_core` | *E. coli* K-12 (core) | Orth, J. D., Fleming, R. M. T., & Palsson, B. Ø. (2010). *Reconstruction and Use of Microbial Metabolic Networks: the Core Escherichia coli Metabolic Model as an Educational Guide*. EcoSal Plus, 4(1). | `10.1128/ecosalplus.10.2.1` | `26443778` |
| `iML1515` | *E. coli* K-12 MG1655 | Monk, J. M., Lloyd, C. J., Brunk, E., Mih, N., Sastry, A., et al. (2017). *iML1515, a knowledgebase that computes Escherichia coli traits*. Nature Biotechnology, 35(10):904–908. | `10.1038/nbt.3956` | `29020004` |
| `iMM904` | *S. cerevisiae* S288C | Mo, M. L., Palsson, B. Ø., & Herrgård, M. J. (2009). *Connecting extracellular metabolomic measurements to intracellular flux states in yeast*. BMC Systems Biology, 3:37. | `10.1186/1752-0509-3-37` | `19321003` |
| `iYO844` | *B. subtilis* 168 | Oh, Y.-K., Palsson, B. Ø., Park, S. M., Schilling, C. H., & Mahadevan, R. (2007). *Genome-scale reconstruction of metabolic network in Bacillus subtilis based on high-throughput phenotyping and gene essentiality data*. J. Biol. Chem., 282(39):28791–28799. | `10.1074/jbc.M703759200` | `17573341` |
| `iJN1463` | *P. putida* KT2440 | Nogales, J., Mueller, J., Gudmundsson, S., Canalejo, F. J., Duque, E., et al. (2020; online 2019). *High-quality genome-scale metabolic modelling of Pseudomonas putida highlights its broad metabolic capabilities*. Environmental Microbiology, 22(1):255–269. | `10.1111/1462-2920.14843` | `31657101` |
| `iAB_RBC_283` | *Homo sapiens* RBC | Bordbar, A., Jamshidi, N., & Palsson, B. Ø. (2011). *iAB-RBC-283: A proteomically derived knowledge-base of erythrocyte metabolism that can be used to simulate its physiological and patho-physiological states*. BMC Systems Biology, 5:110. | `10.1186/1752-0509-5-110` | `21749716` |

---

## 2. Citation Audit & Discrepancies Corrected

Verification against PubMed, Europe PMC, and OpenAlex identified six bibliographic discrepancies in earlier `v0.1.0-alpha` documentation (`data/README.md`, `docs/RESULTS.md`, `CITATION.cff`, `docs/RESEARCH_REPORT_v0.1.md`):

1. **`iCH360` (Corrao et al.)**: Previously listed as `"Corrao, M., et al. (2024). iCH360: A streamlined, high-fidelity core metabolic model of E. coli."` (preprint-era year and paraphrased title). Corrected to the peer-reviewed publication: Corrao et al. (2025), *A compact model of Escherichia coli core and biosynthetic metabolism*, **PLOS Computational Biology** 21(10):e1013564 (`10.1371/journal.pcbi.1013564`, PMID `41082574`).
2. **`COBRA-k` (Bekiaris & Klamt)**: Previously cited only by GitHub handle (`klamt-lab/COBRA-k`). Upgraded to Bekiaris & Klamt (2026), *COBRA-k: A powerful framework bridging constraint-based and kinetic metabolic modeling*, **Science Advances** 12(4):eaeb3022 (`10.1126/sciadv.aeb3022`, PMID `41564185`).
3. **`GotEnzymes2` (Lyu et al.)**: Previously cited without authors, journal, or identifiers. Upgraded to Lyu et al. (2026), *GotEnzymes2: expanding coverage of enzyme kinetics and thermal properties*, **Nucleic Acids Research** 54(D1):D583–D592 (`10.1093/nar/gkaf1053`, PMID `41171142`), alongside original GotEnzymes (Li et al., 2023, `10.1093/nar/gkac831`).
4. **`Yao 2011`**: Previously listed with a paraphrased title (`"Effects of growth rate on metabolism of E. coli BW25113"`). Corrected to Yao et al. (2011), *Catabolic regulation analysis of Escherichia coli and its crp, mlc, mgsA, pgi and ptsG mutants*, **Microbial Cell Factories** 10:67 (`10.1186/1475-2859-10-67`, PMID `21831320`), matching `biosustain/EcoliKineticBenchmark`'s `yao2011_tidy.csv`.
5. **Missing persistent identifiers**: Added verified DOIs and PMIDs across `CITATION.cff` (`references:` block with 14 primary works) and `data/README.md`, including Xiao et al. ACC 2023 (`10.23919/ACC55779.2023.10156281`), CatPred (`10.1038/s41467-025-57215-9`, PMID `40021618`), and Ishii 2007 (`10.1126/science.1132067`, PMID `17379776`).
6. **Local report deduplication & elasticity sync (`docs/RESEARCH_REPORT_v0.1.md`)**: Replaced unverified 2026 benchmark nicknames with verified DOIs/PMIDs, corrected the `iML1515` elasticity shift fraction (`48.47%` per `external_coverage_report.json` rather than `47.47%`), and synced all counts/caveats (`56,233` unique runs, `486/486` `e_coli_core` LP fallback, Snapshot Errata, `52/52` baseline tests, corrected `GotEnzymes2 / topology` ratios).

---

## 3. Positioning vs. 2023–2026 Dynamic, Enzyme-Constrained, and Kinetic GEM Literature

Between 2023 and 2026, enzyme-parameter deep learning and enzyme-constrained metabolic modeling matured rapidly along three distinct axes. OpenFEC-Bench intentionally avoids duplicating static parameter prediction leaderboards and instead evaluates **closed-loop dynamic disturbance rejection** on genome-scale metabolic models:

| Framework / Study | Year | Venue & Identifier | Primary Modeling Paradigm | Relation to OpenFEC-Bench |
|---|---|---|---|---|
| **UniKP** (Yu et al.) | 2023 | *Nature Communications* 14:8211 · `10.1038/s41467-023-44113-1` · PMID `38081905` | Pretrained language-model prediction of $k_{\text{cat}}$, $K_m$, $k_{\text{cat}}/K_m$ | Upstream static kinetic estimator; complementary to `CatPred` as an input source. |
| **GECKO Toolbox 3.0** (Chen et al.) | 2024 | *Nature Protocols* 19(3):629–667 · `10.1038/s41596-023-00931-7` · PMID `38238583` | Steady-state enzyme-constrained GEMs (`ecModels`, linear enzyme mass balance) | Standardizes steady-state enzyme-pool constraints; lacks closed-loop metabolite dynamics. |
| **dFBA-MPC Bioreactor Reformulation** (Fredriksen et al.) | 2024 | *Computer Aided Chemical Engineering*, pp. 1585–1590 · `10.1016/B978-0-443-28824-1.50265-9` | Bioreactor-level MPC via reformulated dynamic FBA (extracellular state control) | Operates at extracellular bioreactor level; OpenFEC-Bench controls intracellular metabolite homeostasis via FEC elasticities. |
| **CatPred** (Boorla & Maranas) | 2025 | *Nature Communications* 16:2072 · `10.1038/s41467-025-57215-9` · PMID `40021618` | Uncertainty-quantified deep learning for $k_{\text{cat}}$, $K_m$, $K_i$ | Directly consumed in OpenFEC-Bench five-way closed-loop sensitivity sweeps (`catpred_mean`, `catpred_uq`). |
| **CataPro** (Wang et al.) | 2025 | *Nature Communications* 16:2736 · `10.1038/s41467-025-58038-4` · PMID `40108140` | Deep-learning $k_{\text{cat}}$ / $K_m$ prediction for enzyme discovery | Upstream static predictor; candidate v0.2 input alongside `CatPred` and `UniKP`. |
| **COBRA-k** (Bekiaris & Klamt) | 2026 | *Science Advances* 12(4):eaeb3022 · `10.1126/sciadv.aeb3022` · PMID `41564185` | Unified steady-state LP/NLP with enzyme saturation ($\kappa$) & thermodynamics ($\gamma$) | Directly benchmarked as Generation-2 steady-state baseline on `iCH360` (`phase3_cobrak_ich360.csv`). |
| **GotEnzymes2** (Lyu et al.) | 2026 | *Nucleic Acids Research* 54(D1):D583–D592 · `10.1093/nar/gkaf1053` · PMID `41171142` | Tree-of-life precomputed enzyme kinetics & thermal properties database | Directly consumed in OpenFEC-Bench 14-species dual-track and five-way sweeps. |
| **kinGEMs** (Barghout et al.) | 2026 | *PLOS Computational Biology* 22(11):e1014881 · `10.1371/journal.pcbi.1014881` · PMID `42993804` | Resource-constrained GEMs via stochastic tuning of DL-predicted kinetics | Focuses on steady-state resource allocation; complements OpenFEC-Bench's closed-loop dynamic error propagation tests. |
| **EINN** (Steven et al.) | 2026 | *Synthetic and Systems Biotechnology* 17:66–84 · `10.1016/j.synbio.2026.07.009` · PMID `42602370` | Enzyme-informed neural network guided by an ecGEM | SciML surrogate modeling direction directly aligned with OpenFEC-Bench's 42 stored closed-loop trajectories (`sciml_trajectories*.npz`). |
| **Evolutionary $k_{\text{cat}}$ Parametrization** (van den Bogaard et al.) | 2026 | *npj Systems Biology and Applications* 12:171 · `10.1038/s41540-026-00844-7` · PMID `43058168` | Cellular-objective-driven parameterization of enzyme turnover numbers | Relevant to v0.2 joint $k_{\text{cat}}$ + proteome-allocation coupling in FEC. |
| **OpenKinetics** (Alwer et al.) | 2026 | bioRxiv preprint · `10.64898/2026.09.25.751968` (Zenodo `10.5281/zenodo.21361460`) | Unified access interface to enzyme kinetic data and prediction models | Confirms that unified static kinetic aggregation is actively served upstream; OpenFEC-Bench stays downstream. |
| **Generative Kinetic Benchmark** (Xenios et al.) | 2026 | bioRxiv preprint · `10.64898/2026.11.25.769162` | Benchmark for generative modeling of high-dimensional kinetic parameters | Evaluates parameter-space sampling of kinetic ensembles; OpenFEC-Bench evaluates closed-loop control effort & ATP homeostasis. |

**Key takeaway**: Across 2023–2026 literature, steady-state constraint-based kinetic/thermodynamic modeling (`GECKO 3.0`, `COBRA-k`, `kinGEMs`) and static enzyme kinetic predictors (`UniKP`, `CatPred`, `CataPro`, `GotEnzymes2`, `OpenKinetics`) are well established, whereas **open, multi-species benchmarks for closed-loop dynamic metabolite regulation under ATP/oxygen perturbations** remain scarce—this is OpenFEC-Bench's specific niche.

---

## 4. Curated Multi-Species Wet-Lab Blueprint for `v0.2` (Beyond *E. coli*)

In `v0.1.0-alpha`, experimental flux/metabolite anchoring (`scripts/validate_exp_ecoli.py`) covers *E. coli* only (Ishii 2007, Yao 2011, Millard 2021). To extend wet-lab validation across domains in `v0.2`, the table below curates peer-reviewed $^{13}\text{C}$-MFA fluxomics, absolute metabolomics, and perturbation datasets directly matched to five non-*E. coli* GEMs already present in OpenFEC-Bench's 14-species catalog (`openfec/multispecies.py`).

| Target Model (`openfec`) | Organism & Domain | Verified Candidate Dataset(s) | DOI & PMID | Experimental Coverage & Planned `v0.2` Anchor |
|---|---|---|---|---|
| **`iMM904`** | *Saccharomyces cerevisiae* (Eukaryota) | **Hackett et al. (2016)**, *Science* 354(6311):aaf2786 — *Systems-level analysis of mechanisms regulating yeast metabolic flux* | `10.1126/science.aaf2786` · PMID `27789812` | 25 steady-state chemostat conditions (5 nutrients × 5 dilution rates) with paired fluxes, absolute metabolite concentrations, and proteomics. Primary anchor for *S. cerevisiae* steady-state fluxes + empirical elasticities $\varepsilon = 1/(1+x/K_m)$. |
| **`iMM904`** | *Saccharomyces cerevisiae* (Eukaryota) | **Xia et al. (2022)**, *Nature Communications* 13:2784 — *Proteome allocations change linearly with the specific growth rate of Saccharomyces cerevisiae under glucose limitation*; **Xie et al. (2022)**, *FEMS Yeast Research* 22(1):foac030; **Kajihata et al. (2015)**, *J. Biosci. Bioeng.* 120(2):162–168 | `10.1038/s41467-022-30513-2` (PMID `35595797`); `10.1093/femsyr/foac030` (PMID `35595470`); `10.1016/j.jbiosc.2014.12.014` (PMID `25634548`) | Glucose-limited chemostats spanning Crabtree ethanol overflow transition + proteome allocation; yeast counterpart to Yao 2011 / Millard 2021 overflow anchoring. |
| **`iMM904`** | *Saccharomyces cerevisiae* (Eukaryota) | **Bergdahl et al. (2012)**, *Biotechnology for Biofuels* 5:34 — *Dynamic metabolomics differentiates between carbon and energy starvation in recombinant Saccharomyces cerevisiae fermenting xylose* | `10.1186/1754-6834-5-34` · PMID `22587303` | Time-resolved intracellular energy-charge / ATP / glycolytic metabolite dynamics under starvation perturbations; tests dynamic `atp_undershoot` & recovery behavior. |
| **`iYO844`** | *Bacillus subtilis* 168 (Bacteria, Gram+) | **Chubukov et al. (2013)**, *Molecular Systems Biology* 9:709 — *Transcriptional regulation is insufficient to explain substrate-induced flux changes in Bacillus subtilis* | `10.1038/msb.2013.66` · PMID `24281055` | Paired $^{13}\text{C}$-MFA fluxes, quantitative proteomics, and metabolomics across 8 carbon sources; directly tests post-transcriptional (metabolite-elasticity / FEC) vs enzyme-level control. |
| **`iYO844`** | *Bacillus subtilis* 168 (Bacteria, Gram+) | **Buescher et al. (2012)**, *Science* 335(6072):1099–1103 — *Global network reorganization during dynamic adaptations of Bacillus subtilis metabolism*; **Dauner et al. (2001)**, *J. Bacteriol.* 183(24):7308–7317 & *Biotechnol. Bioeng.* 76(2):144–156 | `10.1126/science.1206871` (PMID `22383848`); `10.1128/jb.183.24.7308-7317.2001` (PMID `11717290`); `10.1002/bit.1154` (PMID `11505384`) | Time-resolved dynamic nutrient shifts (glucose $\leftrightarrow$ malate) plus carbon-limited vs excess-carbon chemostat energetics & overflow fluxes; prioritizes `iYO844` convergence & dynamic trajectory anchoring. |
| **`iJN1463`** | *Pseudomonas putida* KT2440 (Bacteria, Gram−) | **Kohlstedt & Wittmann (2019)**, *Metabolic Engineering* 54:35–53 — *GC-MS-based 13C metabolic flux analysis resolves the parallel and cyclic glucose metabolism of Pseudomonas putida KT2440 and Pseudomonas aeruginosa PAO1*; **Nikel et al. (2015)**, *J. Biol. Chem.* 290(43):25920–25932 | `10.1016/j.ymben.2019.01.008` (PMID `30831266`); `10.1074/jbc.M115.687749` (PMID `26350459`) | High-resolution $^{13}\text{C}$-MFA resolving the cyclic EDEMP pathway (Entner-Doudoroff / EMP / PPP) on glucose; tests whether `iJN1463` pFBA/COBRA-k/FEC captures non-EMP cyclic flux topology. |
| **`iJN1463`** | *Pseudomonas putida* KT2440 (Bacteria, Gram−) | **Nikel et al. (2021)**, *The ISME Journal* 15(6):1751–1766 — *Reconfiguration of metabolic fluxes in Pseudomonas putida as a response to sub-lethal oxidative stress*; **Kukurugya et al. (2019)**, *J. Biol. Chem.* 294(21):8464–8479 | `10.1038/s41396-020-00884-9` (PMID `33432138`); `10.1074/jbc.RA119.007885` (PMID `30936206`) | Oxidative-stress NADPH/ATP flux reconfiguration & sugar/aromatic co-utilization; ideal stress-perturbation benchmark for our largest (`n_v = 1,026`) model. |
| **`iAB_RBC_283`** | *Homo sapiens* RBC (Eukaryota) | **Bordbar et al. (2015)**, *Cell Systems* 1(4):283–292 — *Personalized Whole-Cell Kinetic Models of Metabolism for Discovery in Genomics and Pharmacodynamics*; **Yurkovich et al. (2017)**, *J. Biol. Chem.* 292(48):19556–19564 | `10.1016/j.cels.2015.10.003` (PMID `27136057`); `10.1074/jbc.m117.804914` (PMID `29030425`) | Quantitative human RBC time-course metabolomics (ATP, 2,3-BPG, glutathione, glycolysis) and personalized kinetic models; enables direct dynamic ATP/2,3-BPG validation on `iAB_RBC_283`. |
| **`iAB_RBC_283`** | *Homo sapiens* RBC (Eukaryota) | **Paglia et al. (2016)**, *Blood* 128(13):e43–e50 — *Biomarkers defining the metabolic age of red blood cells during cold storage*; **Nemkov et al. (2017)**, *Frontiers in Medicine* 4:175 | `10.1182/blood-2016-06-721688` (PMID `27554084`); `10.3389/fmed.2017.00175` (PMID `29090212`) | Cold-storage metabolic aging trajectories & oxygen-saturation-dependent carboxylic acid fluxes in human erythrocytes. |
| **`STM_v1_0`** *(bonus)* | *Salmonella enterica* serovar Typhimurium (Bacteria) | **Correia et al. (2019)**, *Metabolic Engineering* 52:303–314 — *Mapping Salmonella typhimurium pathways using 13C metabolic flux analysis* | `10.1016/j.ymben.2018.11.011` · PMID `30529284` | $^{13}\text{C}$-MFA central-carbon flux map directly aligned with `STM_v1_0` for a second enterobacterial anchor beyond *E. coli*. |

### Recommended `v0.2` Multi-Species Validation Protocol
1. **Steady-state flux anchoring (Tier 1)**: Normalize $^{13}\text{C}$-MFA central-carbon fluxes from **Hackett 2016** (`iMM904`), **Chubukov 2013** (`iYO844`), **Kohlstedt & Wittmann 2019** (`iJN1463`), and **Correia 2019** (`STM_v1_0`) into `data/external/exp_validation_multispecies.csv`, scoring `pFBA` and `COBRA-k` Pearson $r$, Spearman $\rho$, and MAE with bootstrap 95% CIs.
2. **Overflow & stress-regime anchoring (Tier 2)**: Pair **Xia 2022 / Xie 2022** (yeast Crabtree shift), **Dauner 2001** (*B. subtilis* chemostats), and **Nikel 2021** (*P. putida* oxidative stress) with FEC-MPC effort vs overflow/stress monotonicity tests analogous to Yao 2011.
3. **Time-course metabolomics anchoring (Tier 3)**: Compare closed-loop `FEC-MPC` trajectories (using the log-space ODE integrator) against **Yurkovich 2017 / Bordbar 2015** human RBC ATP/2,3-BPG trajectories and **Buescher 2012** *B. subtilis* dynamic shift time-courses.

---

## 5. Verified Paper URL Index (Science Skills Provenance)

All bibliographic facts in this document were retrieved from PubMed, Europe PMC, OpenAlex, and arXiv using the `science` plugin wrappers. Direct primary URLs for every cited work:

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
