"""Unit tests for Step 2 OpenBiGG-Kinetics dataset, notebooks, and analyzer."""

from __future__ import annotations

import json
import unittest
from pathlib import Path

import numpy as np
import pandas as pd

from track2.analyze_openbigg_kinetics import compute_consensus_table, compute_regression_metrics

ROOT = Path(__file__).resolve().parent.parent


class TestOpenBiGGStep2(unittest.TestCase):
    def test_openbigg_dataset_integrity(self) -> None:
        base = ROOT / "data" / "openbigg_kinetics"
        km_path = base / "openbigg_km_input.csv"
        kc_path = base / "openbigg_kcat_input.csv"
        prot_path = base / "openbigg_unique_proteins.csv"
        self.assertTrue(km_path.exists() and kc_path.exists() and prot_path.exists())

        df_km = pd.read_csv(km_path)
        df_prot = pd.read_csv(prot_path)
        self.assertEqual(set(df_km["species_key"].unique()), {"ecoli_iML1515", "yeast_Yeast9", "human_RECON1_core"})
        self.assertGreater(len(df_km), 3000)
        for col in ("pair_id", "SMILES", "sequence", "pdbpath", "uniprot_id"):
            self.assertFalse(df_km[col].isna().any(), f"NA in {col}")
        self.assertTrue((df_prot["seq_len"] <= 1022).all())
        self.assertTrue((df_prot["seq_len"] >= 30).all())
        seq_to_pdb = df_prot.groupby("sequence")["pdbpath"].nunique()
        self.assertTrue((seq_to_pdb == 1).all())

    def test_step2_notebooks_valid_json(self) -> None:
        for name in ("OpenBiGG_Step2_CatPred_Colab.ipynb", "OpenBiGG_Step2_MultiModel_Colab.ipynb"):
            p = ROOT / "notebooks" / name
            self.assertTrue(p.exists(), f"{name} missing")
            nb = json.loads(p.read_text(encoding="utf-8"))
            self.assertEqual(nb["nbformat"], 4)
            self.assertGreaterEqual(len(nb["cells"]), 5)

    def test_consensus_and_metrics(self) -> None:
        base = pd.DataFrame({"pair_id": ["p1", "p2"], "species_key": ["a", "b"]})
        preds = pd.DataFrame(
            [
                {"pair_id": "p1", "model_name": "CatPred", "pred_log10": 0.0, "sd_aleatoric": 0.2, "sd_epistemic": 0.3, "sd_total": 0.36},
                {"pair_id": "p1", "model_name": "UniKP", "pred_log10": 0.2, "sd_aleatoric": np.nan, "sd_epistemic": np.nan, "sd_total": np.nan},
                {"pair_id": "p2", "model_name": "CatPred", "pred_log10": -1.0, "sd_aleatoric": 0.2, "sd_epistemic": 0.8, "sd_total": 0.82},
                {"pair_id": "p2", "model_name": "UniKP", "pred_log10": 1.0, "sd_aleatoric": np.nan, "sd_epistemic": np.nan, "sd_total": np.nan},
            ]
        )
        cons = compute_consensus_table(base, preds, outlier_spread=1.5)
        self.assertFalse(bool(cons.loc[cons["pair_id"] == "p1", "outlier_flag"].iloc[0]))
        self.assertTrue(bool(cons.loc[cons["pair_id"] == "p2", "outlier_flag"].iloc[0]))

        m = compute_regression_metrics(np.array([0.0, 1.0, 2.0, 3.0]), np.array([0.0, 1.0, 2.0, 3.0]))
        self.assertAlmostEqual(m["rmse"], 0.0)
        self.assertAlmostEqual(m["r2"], 1.0)


if __name__ == "__main__":
    unittest.main()
