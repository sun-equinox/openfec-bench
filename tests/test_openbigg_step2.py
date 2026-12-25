"""Unit tests for Step 2 OpenBiGG-Kinetics dataset, notebooks, and analyzer."""

from __future__ import annotations

import json
import tempfile
import unittest
from pathlib import Path

import numpy as np
import pandas as pd

from track2 import build_antileakage_eval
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

    def test_antileakage_s3_local_mode_and_zero_leakage(self) -> None:
        seq_leak = "M" + "ACDEFGHIKLMNPQRSTVWY" * 2
        seq_clean_a = "G" + "ACDEFGHIKLMNPQRSTVWY" * 2
        seq_clean_b = "A" + "ACDEFGHIKLMNPQRSTVWY" * 2
        seq_km_dup = "V" + "ACDEFGHIKLMNPQRSTVWY" * 2

        with tempfile.TemporaryDirectory() as tmp:
            s3_dir = Path(tmp) / "s3_splits"
            out_dir = Path(tmp) / "out"
            s3_dir.mkdir()

            pd.DataFrame(
                [
                    {"uniprot": "P00001", "sequence": seq_leak, "SMILES": "CCO", "log10kcat_mean": 1.0},
                ]
            ).to_csv(s3_dir / "kcat-random_trainval.csv", index=False)
            pd.DataFrame(
                [
                    {"uniprot": "P00002", "sequence": seq_clean_a, "SMILES": "CC(=O)O", "log10kcat_mean": 0.5},
                ]
            ).to_csv(s3_dir / "kcat-random_test.csv", index=False)
            pd.DataFrame(
                [
                    # Deliberate exact (sequence, SMILES) leak matching trainval
                    {"uniprot": "P00001", "sequence": seq_leak, "SMILES": "CCO", "log10kcat_mean": 1.0},
                    # Clean held-out row
                    {"uniprot": "P00003", "sequence": seq_clean_b, "SMILES": "C(C(=O)O)O", "log10kcat_mean": -0.2},
                ]
            ).to_csv(s3_dir / "kcat-seq_test_sequence_40cluster.csv", index=False)

            pd.DataFrame(
                [
                    {"uniprot": "P00010", "sequence": seq_clean_a, "SMILES": "O", "log10km_mean": -0.5},
                ]
            ).to_csv(s3_dir / "km-random_trainval.csv", index=False)
            pd.DataFrame(
                [
                    # Duplicate sequence with two different UniProt IDs -> must share one canonical pdbpath
                    {"uniprot": "P00020", "sequence": seq_km_dup, "SMILES": "CCO", "log10km_mean": -0.8},
                    {"uniprot": "P00021", "sequence": seq_km_dup, "SMILES": "CC(=O)O", "log10km_mean": -0.3},
                ]
            ).to_csv(s3_dir / "km-random_test.csv", index=False)

            build_antileakage_eval.main(
                [
                    "--s3-data-dir",
                    str(s3_dir),
                    "--out-dir",
                    str(out_dir),
                    "--n-per-bin",
                    "10",
                    "--seed",
                    "42",
                ]
            )

            kc_path = out_dir / "eval_brenda_kcat_ood.csv"
            km_path = out_dir / "eval_brenda_km_ood.csv"
            summary_path = out_dir / "eval_manifest_summary.json"
            self.assertTrue(kc_path.exists() and km_path.exists() and summary_path.exists())

            df_kc = pd.read_csv(kc_path)
            df_km = pd.read_csv(km_path)
            summary = json.loads(summary_path.read_text(encoding="utf-8"))

            leaked_pairs = set(zip(df_kc["sequence"], df_kc["SMILES"]))
            self.assertNotIn((seq_leak, "CCO"), leaked_pairs)
            self.assertEqual(len(df_kc), 2)
            self.assertEqual(summary["data_source"], "local_s3_capsule_data_update")
            self.assertEqual(summary["kcat_leakage_check"]["exact_pair_overlap_before_filter"], 1)
            self.assertEqual(summary["kcat_leakage_check"]["exact_pair_overlap_after_filter"], 0)
            self.assertTrue((df_km.groupby("sequence")["pdbpath"].nunique() == 1).all())


if __name__ == "__main__":
    unittest.main()
