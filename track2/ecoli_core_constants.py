"""Curated GPR, physiological concentration, and SMILES fallbacks for e_coli_core."""

from __future__ import annotations

# Canonical dominant isozyme under aerobic glucose growth (E. coli K-12 MG1655)
PRIMARY_ISOZYMES: dict[str, str] = {
    "ACALD": "b1241",   # adhE
    "ACKr": "b2296",    # ackA
    "ACONTa": "b0118",  # acnB
    "ACONTb": "b0118",  # acnB
    "ALCD2x": "b1241",  # adhE
    "FBA": "b2925",     # fbaA
    "FORti": "b0904",   # focA
    "FUM": "b1612",     # fumA
    "GLNS": "b3870",    # glnA
    "PFK": "b3916",     # pfkA
    "PGM": "b0755",     # gpmA
    "PTAr": "b2297",    # pta
    "PYK": "b1676",     # pykF
    "RPE": "b3386",     # rpe
    "RPI": "b2914",     # rpiA
    "TALA": "b0008",    # talB
    "TKT1": "b2935",    # tktA
    "TKT2": "b2935",    # tktA
}

# Single catalytic subunit for multi-subunit complexes (single-chain PLM inputs)
COMPLEX_CATALYTIC_SUBUNIT: dict[str, str] = {
    "PDH": "b0114",     # aceE (E1)
    "AKGDH": "b0726",   # sucA (E1)
    "SUCOAS": "b0729",  # sucD (alpha)
    "SUCDi": "b0723",   # sdhA (flavoprotein)
    "PFL": "b0903",     # pflB (catalytic)
    "CYTBD": "b0733",   # cydA
    "NADH16": "b2284",  # nuoF
    "GLCpts": "b1101",  # ptsG
    "THD2": "b1603",    # pntA
}

# Reactions whose transport/respiratory caps must stay untouched when applying Track 2 kinetics
MEMBRANE_OR_CAP_RXNS: frozenset[str] = frozenset(
    {"CYTBD", "NADH16", "GLCpts", "THD2", "FORti"}
)

# Excluded from CatPred kcat reactant SMILES concatenation (water & protons)
EXCLUDED_REACTANT_IDS: frozenset[str] = frozenset({"h_c", "h_e", "h2o_c", "h2o_e"})

# Physiological intracellular metabolite concentrations in glucose-grown E. coli (mM)
# Sources: Bennett et al., Nat Chem Biol 2009; Park et al., Nat Chem Biol 2016
ECOLI_GLUCOSE_CONC_MM: dict[str, float] = {
    "atp_c": 9.63,
    "g6p_c": 7.88,
    "f6p_c": 2.52,
    "fdp_c": 15.2,
    "dhap_c": 3.06,
    "g3p_c": 0.27,
    "13dpg_c": 0.016,
    "3pg_c": 1.54,
    "2pg_c": 0.35,
    "pep_c": 0.184,
    "pyr_c": 3.66,
    "accoa_c": 0.606,
    "cit_c": 1.96,
    "acon_C_c": 0.016,
    "icit_c": 0.05,
    "akg_c": 0.443,
    "succ_c": 0.569,
    "fum_c": 0.115,
    "mal__L_c": 1.68,
    "oaa_c": 0.01,
    "6pgl_c": 0.10,
    "6pgc_c": 3.77,
    "ru5p__D_c": 0.112,
    "xu5p__D_c": 0.181,
    "r5p_c": 0.787,
    "s7p_c": 0.882,
    "e4p_c": 0.049,
    "glu__L_c": 96.0,
    "gln__L_c": 3.81,
    "nadh_c": 0.083,
    "nadph_c": 0.12,
    "ac_c": 1.0,
    "actp_c": 0.30,
    "for_c": 1.0,
    "succoa_c": 0.233,
    "q8h2_c": 0.5,
}

# Curated canonical SMILES fallback (neutralized/standard forms) for BiGG IDs
# Used only when PubChem PUG-REST misses a metabolite ID/name.
FALLBACK_SMILES: dict[str, str] = {
    "13dpg": "O=C(O[P](=O)(O)O)[C@H](O)COP(=O)(O)O",
    "2pg": "O=C(O)[C@H](CO)OP(=O)(O)O",
    "3pg": "O=C(O)[C@H](O)COP(=O)(O)O",
    "6pgc": "O=C(O)[C@H](O)[C@@H](O)[C@H](O)[C@H](O)COP(=O)(O)O",
    "6pgl": "O=C1O[C@H](COP(=O)(O)O)[C@@H](O)[C@H](O)[C@H]1O",
    "ac": "CC(=O)O",
    "acald": "CC=O",
    "accoa": "CC(=O)SCCNC(=O)CCNC(=O)[C@H](O)C(C)(C)COP(=O)(O)OP(=O)(O)OC[C@H]1O[C@@H](n2cnc3c(N)ncnc32)[C@H](O)[C@@H]1OP(=O)(O)O",
    "acon_C": "O=C(O)CC(=CC(=O)O)C(=O)O",
    "actp": "CC(=O)OP(=O)(O)O",
    "adp": "Nc1ncnc2c1ncn2[C@@H]1O[C@H](COP(=O)(O)OP(=O)(O)O)[C@@H](O)[C@H]1O",
    "akg": "O=C(O)CCC(=O)C(=O)O",
    "atp": "Nc1ncnc2c1ncn2[C@@H]1O[C@H](COP(=O)(O)OP(=O)(O)OP(=O)(O)O)[C@@H](O)[C@H]1O",
    "cit": "O=C(O)CC(O)(CC(=O)O)C(=O)O",
    "co2": "O=C=O",
    "coa": "CC(C)(COP(=O)(O)OP(=O)(O)OC[C@H]1O[C@@H](n2cnc3c(N)ncnc32)[C@H](O)[C@@H]1OP(=O)(O)O)[C@@H](O)C(=O)NCCC(=O)NCCS",
    "dhap": "O=C(CO)COP(=O)(O)O",
    "e4p": "O=C[C@H](O)[C@H](O)COP(=O)(O)O",
    "etoh": "CCO",
    "f6p": "O=C(CO)[C@@H](O)[C@H](O)[C@H](O)COP(=O)(O)O",
    "fdp": "O=C(COP(=O)(O)O)[C@@H](O)[C@H](O)[C@H](O)COP(=O)(O)O",
    "for": "O=CO",
    "fum": "O=C(O)/C=C/C(=O)O",
    "g3p": "O=C[C@H](O)COP(=O)(O)O",
    "g6p": "O=C[C@H](O)[C@@H](O)[C@H](O)[C@H](O)COP(=O)(O)O",
    "glc__D": "OC[C@H]1OC(O)[C@H](O)[C@@H](O)[C@@H]1O",
    "gln__L": "NC(=O)CC[C@H](N)C(=O)O",
    "glu__L": "N[C@@H](CCC(=O)O)C(=O)O",
    "icit": "O=C(O)CC(C(=O)O)[C@H](O)C(=O)O",
    "mal__L": "O=C(O)C[C@H](O)C(=O)O",
    "nad": "NC(=O)c1ccc[n+]([C@@H]2O[C@H](COP(=O)(O)OP(=O)(O)OC[C@H]3O[C@@H](n4cnc5c(N)ncnc54)[C@H](O)[C@@H]3O)[C@@H](O)[C@H]2O)c1",
    "nadh": "NC(=O)C1=CN([C@@H]2O[C@H](COP(=O)(O)OP(=O)(O)OC[C@H]3O[C@@H](n4cnc5c(N)ncnc54)[C@H](O)[C@@H]3O)[C@@H](O)[C@H]2O)C=CC1",
    "nadp": "NC(=O)c1ccc[n+]([C@@H]2O[C@H](COP(=O)(O)OP(=O)(O)OC[C@H]3O[C@@H](n4cnc5c(N)ncnc54)[C@H](OP(=O)(O)O)[C@@H]3O)[C@@H](O)[C@H]2O)c1",
    "nadph": "NC(=O)C1=CN([C@@H]2O[C@H](COP(=O)(O)OP(=O)(O)OC[C@H]3O[C@@H](n4cnc5c(N)ncnc54)[C@H](OP(=O)(O)O)[C@@H]3O)[C@@H](O)[C@H]2O)C=CC1",
    "nh4": "[NH4+]",
    "o2": "O=O",
    "oaa": "O=C(O)CC(=O)C(=O)O",
    "pep": "C=C(OP(=O)(O)O)C(=O)O",
    "pi": "O=P(O)(O)O",
    "pyr": "CC(=O)C(=O)O",
    "q8": "COC1=C(OC)C(=O)C(CC=C(C)CCC=C(C)CCC=C(C)CCC=C(C)CCC=C(C)CCC=C(C)CCC=C(C)CCC=C(C)C)=C(C)C1=O",
    "q8h2": "COc1c(OC)c(O)c(CC=C(C)CCC=C(C)CCC=C(C)CCC=C(C)CCC=C(C)CCC=C(C)CCC=C(C)CCC=C(C)C)c(C)c1O",
    "r5p": "O=C[C@H](O)[C@H](O)[C@H](O)COP(=O)(O)O",
    "ru5p__D": "O=C(CO)[C@H](O)[C@H](O)COP(=O)(O)O",
    "s7p": "O=C(CO)[C@@H](O)[C@H](O)[C@H](O)[C@H](O)COP(=O)(O)O",
    "succ": "O=C(O)CCC(=O)O",
    "succoa": "CC(C)(COP(=O)(O)OP(=O)(O)OC[C@H]1O[C@@H](n2cnc3c(N)ncnc32)[C@H](O)[C@@H]1OP(=O)(O)O)[C@@H](O)C(=O)NCCC(=O)NCCSC(=O)CCC(=O)O",
    "xu5p__D": "O=C(CO)[C@@H](O)[C@H](O)COP(=O)(O)O",
}
