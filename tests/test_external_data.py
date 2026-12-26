"""Unit tests for Stage 1A/1B authoritative external datasets and loaders."""

from __future__ import annotations

import unittest

import numpy as np
import pandas as pd

from openfec.external_data import (
    CONC_CSV,
    COVERAGE_JSON,
    EXTERNAL_DIR,
    ROOT,
    load_coverage_report,
    load_curated_concentrations,
    load_exp_validation_data,
    load_gotenzymes2_kinetics,
    load_ich360_kinetics,
    load_schmidt_proteome,
    lookup_concentration,
)

FORBIDDEN_SOURCES = ("biomodels", "rbcgem", "rbc_gem", "ymdb", "paxdb")


class TestExternalData(unittest.TestCase):
    def test_curated_concentrations_three_species_sanity(self) -> None:
        df = pd.read_csv(CONC_CSV)
        self.assertEqual(set(df["organism"].unique()), {"ecoli", "yeast", "mammalian"})
        sources_lower = " ".join(df["source"].astype(str).str.lower().unique())
        for bad in FORBIDDEN_SOURCES:
            self.assertNotIn(bad, sources_lower)

        # E. coli: Bennett 2009 + Park 2016 + central-carbon fallback
        ecoli = load_curated_concentrations("ecoli")
        self.assertGreaterEqual(len(ecoli), 100)
        self.assertTrue(3.0 <= ecoli["atp_c"] <= 15.0)
        self.assertTrue(5.0 <= ecoli["fdp_c"] <= 30.0)
        self.assertAlmostEqual(lookup_concentration("atp_m", ecoli), ecoli["atp_c"])

        # Yeast (iMM904): Park 2016
        yeast = load_curated_concentrations("yeast")
        self.assertGreaterEqual(len(yeast), 50)
        self.assertTrue(1.0 <= yeast["atp_c"] <= 10.0)
        self.assertTrue(1.0 <= yeast["fdp_c"] <= 15.0)

        # Mammalian (iAB_RBC_283): Park 2016
        mamm = load_curated_concentrations("mammalian")
        self.assertGreaterEqual(len(mamm), 60)
        self.assertTrue(1.0 <= mamm["atp_c"] <= 15.0)
        self.assertTrue(0.2 <= mamm["fdp_c"] <= 10.0)

        for org_map in (ecoli, yeast, mamm):
            self.assertTrue(all(v > 0.0 and np.isfinite(v) for v in org_map.values()))
            self.assertTrue(all(v < 500.0 for v in org_map.values()))  # no 1000 mM H2O/H+ constants

        all_conc = load_curated_concentrations("all")
        self.assertGreaterEqual(len(all_conc), len(ecoli))

    def test_no_unwanted_external_artifacts(self) -> None:
        self.assertFalse((EXTERNAL_DIR / "proteome_paxdb_14species.csv").exists())
        species_dir = ROOT / "data" / "cache" / "external" / "species_omics"
        if species_dir.exists():
            kept = {p.name for p in species_dir.iterdir()}
            self.assertEqual(
                kept,
                {
                    "park2016_ecoli_ecoli_integrate.mat",
                    "park2016_scerevisiae_yeast_integrate.mat",
                    "park2016_mammalia_mammalia_integrate.mat",
                },
            )

    def test_ich360_kinetics_units_and_completeness(self) -> None:
        df = load_ich360_kinetics()
        self.assertGreater(len(df), 500)
        kcat = df["kcat_s1"].dropna()
        km = df["km_mM"].dropna()
        self.assertTrue((kcat > 0.0).all() and np.isfinite(kcat).all())
        self.assertTrue((km > 0.0).all() and np.isfinite(km).all())
        self.assertTrue(0.5 <= float(kcat.median()) <= 200.0)
        self.assertTrue(0.01 <= float(km.median()) <= 5.0)
        self.assertTrue((EXTERNAL_DIR / "ich360_cobrak_model.json").exists())
        self.assertTrue((EXTERNAL_DIR / "ich360_model.json").exists())

    def test_gotenzymes2_bigg_coverage_and_units(self) -> None:
        df = load_gotenzymes2_kinetics()
        self.assertGreater(len(df), 5000)
        covered = set(df["model_id"].unique())
        self.assertGreaterEqual(len(covered), 10)
        kcat = df["kcat_s1"].dropna()
        km = df["km_mM"].dropna()
        self.assertTrue((kcat > 0.0).all() and (km > 0.0).all())
        self.assertTrue(0.5 <= float(kcat.median()) <= 200.0)
        self.assertTrue(0.01 <= float(km.median()) <= 5.0)

        core = load_gotenzymes2_kinetics("e_coli_core")
        self.assertGreater(len(core), 50)

    def test_schmidt_and_exp_validation(self) -> None:
        sch = load_schmidt_proteome("glucose_MG1655")
        self.assertGreater(len(sch), 100)
        self.assertTrue((sch["mass_fraction_g_gdw"] >= 0.0).all())

        exp_all = load_exp_validation_data()
        self.assertIn("Millard2021", set(exp_all["dataset"].unique()))
        self.assertIn("Yao2011", set(exp_all["dataset"].unique()))
        self.assertIn("Ishii2007", set(exp_all["dataset"].unique()))

    def test_coverage_report_valid(self) -> None:
        self.assertTrue(COVERAGE_JSON.exists())
        rep = load_coverage_report()
        self.assertGreaterEqual(rep["gotenzymes2_models_covered"], 10)
        self.assertEqual(set(rep["metabolite_conc_by_organism"].keys()), {"ecoli", "yeast", "mammalian"})
        self.assertIn("iml1515_elasticity_shift_1mM_vs_real", rep)
        self.assertIn("kinetics_head_to_head", rep)


if __name__ == "__main__":
    unittest.main()
