"""Offline unit tests for Track 2 / OpenBiGG NADH regeneration and CatPred delta tooling."""

from __future__ import annotations

import json
import shutil
import tempfile
import unittest
from pathlib import Path

import pandas as pd

from openfec.biochem_qa import HAS_RDKIT, validate_smiles
from scripts.build_nadh_catpred_delta import (
    extract_openbigg_delta,
    extract_track2_delta,
    merge_openbigg_delta,
    merge_track2_delta,
)
from scripts.run_catpred_cpu_delta import main as run_catpred_cpu_delta_main, prepare_catpred_input

ROOT = Path(__file__).resolve().parent.parent
TRACK2_DIR = ROOT / "data" / "track2"
OPENBIGG_DIR = ROOT / "data" / "openbigg_kinetics"
TARGET_KINETICS = ROOT / "results" / "track2" / "ecoli_core_catpred_kinetics.csv"
QA_REPORT = ROOT / "results" / "biochem_qa_report.json"


class TestRegeneratedBiochemInvariants(unittest.TestCase):
    def test_track2_nadh_is_reduced_not_oxidized(self) -> None:
        ms = json.loads((TRACK2_DIR / "ecoli_core_mapping_summary.json").read_text(encoding="utf-8"))
        m = ms["metabolite_smiles_map"]
        nad_smi = m["nad_c"]["smiles"]
        nadh_smi = m["nadh_c"]["smiles"]

        self.assertNotEqual(nad_smi, nadh_smi)
        self.assertIn("[N+]", nad_smi)
        self.assertNotIn("[N+]", nadh_smi)

        if HAS_RDKIT:
            nad_ik = validate_smiles(nad_smi).inchikey
            nadh_ik = validate_smiles(nadh_smi).inchikey
            self.assertEqual(nad_ik, "BAWFJGJZGIEFAR-NNYOXOHSSA-N")
            self.assertEqual(nadh_ik, "BOPGDPNILDQYTO-NNYOXOHSSA-N")

        df_km = pd.read_csv(TRACK2_DIR / "ecoli_core_km_input.csv")
        nadh_rows = df_km[df_km["substrate_id"] == "nadh_c"]
        self.assertEqual(len(nadh_rows), 7)
        self.assertTrue((nadh_rows["SMILES"] == nadh_smi).all())

    def test_openbigg_nadh_reduced_and_zero_yeast9_s_collapse(self) -> None:
        df_km = pd.read_csv(OPENBIGG_DIR / "openbigg_km_input.csv")
        self.assertEqual(int((df_km["substrate_bare"] == "s").sum()), 0)

        nadh_smis = set(df_km.loc[df_km["substrate_bare"] == "nadh", "SMILES"].unique())
        nad_smis = set(df_km.loc[df_km["substrate_bare"] == "nad", "SMILES"].unique())
        self.assertEqual(len(nadh_smis), 1)
        self.assertTrue(nadh_smis.isdisjoint(nad_smis))
        nadh_smi = next(iter(nadh_smis))
        self.assertNotIn("[N+]", nadh_smi)
        if HAS_RDKIT:
            ik = validate_smiles(nadh_smi).inchikey
            self.assertIsNotNone(ik)
            self.assertTrue(ik.startswith("BOPGDPNILDQYTO-NNYOXOHSSA-"), f"Unexpected NADH InChIKey: {ik}")

    def test_biochem_qa_report_confirms_zero_nadh_and_yeast9_defects(self) -> None:
        report = json.loads(QA_REPORT.read_text(encoding="utf-8"))
        t2_map = report["tables"]["track2_mapping_summary"]
        self.assertEqual(t2_map["n_id_structure_collisions"], 0)

        ob_km = report["tables"]["openbigg_km_input"]
        self.assertEqual(ob_km["bare_id_collapse"]["n_collapsed_rows"], 0)
        nadh_cols = [
            c for c in ob_km["id_structure_collisions"]
            if "nad" in c["ids"] and "nadh" in c["ids"]
        ]
        self.assertEqual(nadh_cols, [])

    def test_delta_csvs_present_and_minimal(self) -> None:
        dkm = pd.read_csv(TRACK2_DIR / "catpred_nadh_delta_km.csv")
        dkc = pd.read_csv(TRACK2_DIR / "catpred_nadh_delta_kcat.csv")
        self.assertEqual(len(dkm), 7)
        self.assertEqual(len(dkc), 7)
        self.assertTrue((dkm["substrate_id"] == "nadh_c").all())
        self.assertTrue(dkc["substrate_id"].str.contains("nadh_c").all())
        self.assertFalse(dkm["SMILES"].str.contains(r"\[N\+\]", regex=True).any())


class TestCatPredDeltaTooling(unittest.TestCase):
    def test_extract_and_merge_roundtrip(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            tmp_dir = Path(tmp)
            ext = extract_track2_delta(
                TRACK2_DIR / "ecoli_core_km_input.csv",
                TRACK2_DIR / "ecoli_core_kcat_input.csv",
                tmp_dir,
            )
            self.assertEqual(ext["n_km_rows"], 7)
            self.assertEqual(ext["n_kcat_rows"], 7)

            # Build synthetic raw CatPred demo_run.py delta predictions
            dkm = pd.read_csv(tmp_dir / "catpred_nadh_delta_km.csv")
            dkc = pd.read_csv(tmp_dir / "catpred_nadh_delta_kcat.csv")
            dkm["Prediction_log10"] = -1.0
            dkm["SD_aleatoric"] = 0.25
            dkm["SD_epistemic"] = 0.15
            dkc["Prediction_log10"] = 2.0
            dkc["SD_aleatoric"] = 0.30
            dkc["SD_epistemic"] = 0.20

            pred_km = tmp_dir / "pred_km.csv"
            pred_kc = tmp_dir / "pred_kcat.csv"
            dkm.to_csv(pred_km, index=False)
            dkc.to_csv(pred_kc, index=False)

            target_copy = tmp_dir / "ecoli_core_catpred_kinetics.csv"
            shutil.copy2(TARGET_KINETICS, target_copy)
            orig = pd.read_csv(target_copy)

            res = merge_track2_delta(pred_km, pred_kc, target_copy, backup=True)
            self.assertTrue(target_copy.with_suffix(".csv.bak").exists())
            self.assertEqual(res["km_rows_patched"], 7)
            self.assertEqual(res["kcat_keys_applied"], 7)
            self.assertEqual(res["target_rows"], len(orig))

            patched = pd.read_csv(target_copy)
            self.assertEqual(list(patched.columns), list(orig.columns))
            self.assertEqual(len(patched), len(orig))

            # Km updated ONLY on nadh_c rows
            nadh_mask = patched["substrate_id"] == "nadh_c"
            self.assertTrue((patched.loc[nadh_mask, "km_mM"].round(6) == 0.1).all())
            acald_accoa_orig = orig.loc[(orig["reaction_id"] == "ACALD") & (orig["gene_id"] == "b1241") & (orig["substrate_id"] == "accoa_c"), "km_mM"].iloc[0]
            acald_accoa_new = patched.loc[(patched["reaction_id"] == "ACALD") & (patched["gene_id"] == "b1241") & (patched["substrate_id"] == "accoa_c"), "km_mM"].iloc[0]
            self.assertAlmostEqual(acald_accoa_orig, acald_accoa_new, places=12)

            # kcat updated on BOTH accoa_c and nadh_c rows of (ACALD, b1241)
            acald_b1241 = patched[(patched["reaction_id"] == "ACALD") & (patched["gene_id"] == "b1241")]
            self.assertEqual(len(acald_b1241), 2)
            self.assertTrue((acald_b1241["kcat_s1"].round(6) == 100.0).all())

            # Untouched reaction (ENO) unchanged
            eno_orig = orig[orig["reaction_id"] == "ENO"].reset_index(drop=True)
            eno_new = patched[patched["reaction_id"] == "ENO"].reset_index(drop=True)
            pd.testing.assert_frame_equal(eno_orig, eno_new)

    def test_merge_rejects_unknown_and_duplicate_keys(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            tmp_dir = Path(tmp)
            target_copy = tmp_dir / "target.csv"
            shutil.copy2(TARGET_KINETICS, target_copy)

            bad_km = pd.DataFrame([{"pair_id": "FAKE__b9999__nadh_c", "km_log10": -1.0, "km_sd_aleatoric": 0.1, "km_sd_epistemic": 0.1, "km_sd_total": 0.14}])
            ok_kc = pd.DataFrame([{"pair_id": "ACALD__b1241", "kcat_log10": 1.5, "kcat_sd_aleatoric": 0.1, "kcat_sd_epistemic": 0.1, "kcat_sd_total": 0.14}])
            p_km, p_kc = tmp_dir / "bad_km.csv", tmp_dir / "ok_kc.csv"
            bad_km.to_csv(p_km, index=False)
            ok_kc.to_csv(p_kc, index=False)
            with self.assertRaises(ValueError):
                merge_track2_delta(p_km, p_kc, target_copy, backup=False)

            dup_km = pd.DataFrame([
                {"pair_id": "ACALD__b1241__nadh_c", "km_log10": -1.0},
                {"pair_id": "ACALD__b1241__nadh_c", "km_log10": -0.5},
            ])
            dup_km.to_csv(p_km, index=False)
            with self.assertRaises(ValueError):
                merge_track2_delta(p_km, p_kc, target_copy, backup=False)

    def test_extract_openbigg_delta(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            res = extract_openbigg_delta(OPENBIGG_DIR, Path(tmp))
            self.assertEqual(res["n_km_rows"], 156)
            self.assertEqual(res["n_kcat_rows"], 156)

    def test_merge_openbigg_delta_update_append_and_reject(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            tmp_dir = Path(tmp)
            target_km = tmp_dir / "preds_catpred_openbigg_km.csv"
            target_kc = tmp_dir / "preds_catpred_openbigg_kcat.csv"
            cols = ["pair_id", "model_name", "pred_log10", "pred_value", "sd_aleatoric", "sd_epistemic", "sd_total"]
            pd.DataFrame(
                [
                    ["p_km_1", "CatPred", -1.0, 0.1, 0.2, 0.1, 0.22],
                    ["p_km_2", "CatPred", 0.0, 1.0, 0.2, 0.1, 0.22],
                ],
                columns=cols,
            ).to_csv(target_km, index=False)
            pd.DataFrame(
                [["p_kc_1", "CatPred", 1.0, 10.0, 0.3, 0.2, 0.36]],
                columns=cols,
            ).to_csv(target_kc, index=False)

            delta_km = tmp_dir / "delta_km.csv"
            delta_kc = tmp_dir / "delta_kc.csv"
            pd.DataFrame(
                [
                    {"pair_id": "p_km_1", "Prediction_log10": -0.5, "SD_aleatoric": 0.1, "SD_epistemic": 0.2},
                    {"pair_id": "p_km_3", "Prediction_log10": 0.3, "SD_aleatoric": 0.15, "SD_epistemic": 0.1},
                ]
            ).to_csv(delta_km, index=False)
            pd.DataFrame(
                [{"pair_id": "p_kc_1", "pred_log10": 2.0, "sd_aleatoric": 0.2, "sd_epistemic": 0.1}]
            ).to_csv(delta_kc, index=False)

            res = merge_openbigg_delta(delta_km, delta_kc, target_km, target_kc, make_backup=True)
            self.assertTrue(target_km.with_suffix(".csv.bak").exists())
            self.assertEqual(res["km"]["n_updated"], 1)
            self.assertEqual(res["km"]["n_appended"], 1)
            self.assertEqual(res["km"]["target_rows_after"], 3)
            self.assertEqual(res["kcat"]["n_updated"], 1)
            self.assertEqual(res["kcat"]["n_appended"], 0)

            patched_km = pd.read_csv(target_km)
            self.assertEqual(list(patched_km.columns), cols)
            self.assertAlmostEqual(
                float(patched_km.loc[patched_km["pair_id"] == "p_km_1", "pred_value"].iloc[0]),
                10.0 ** -0.5,
                places=10,
            )
            self.assertAlmostEqual(
                float(patched_km.loc[patched_km["pair_id"] == "p_km_2", "pred_value"].iloc[0]),
                1.0,
                places=10,
            )

            dup_km = tmp_dir / "dup_km.csv"
            pd.DataFrame(
                [
                    {"pair_id": "p_km_1", "pred_log10": -0.5},
                    {"pair_id": "p_km_1", "pred_log10": -0.4},
                ]
            ).to_csv(dup_km, index=False)
            with self.assertRaises(ValueError):
                merge_openbigg_delta(dup_km, delta_kc, target_km, target_kc, make_backup=False)

    def test_run_catpred_cpu_delta_dry_run_and_filtering(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            tmp_dir = Path(tmp)
            ob_kc = OPENBIGG_DIR / "catpred_nadh_delta_openbigg_kcat.csv"
            info = prepare_catpred_input(ob_kc, tmp_dir / "clean_kc.csv")
            self.assertEqual(info["input_rows"], 156)
            self.assertEqual(info["skipped_wildcard"], 10)
            self.assertEqual(info["kept_rows"], 146 - info["skipped_nonstandard_aa"] - info["skipped_empty"])
            clean = pd.read_csv(tmp_dir / "clean_kc.csv")
            self.assertFalse(clean["SMILES"].str.contains(r"\*", regex=True).any())

            run_catpred_cpu_delta_main(["--dry-run", "--work-dir", str(tmp_dir / "dry")])
            self.assertTrue((tmp_dir / "dry" / "inputs" / "track2_km_clean.csv").exists())
            self.assertTrue((tmp_dir / "dry" / "inputs" / "openbigg_kcat_clean.csv").exists())


if __name__ == "__main__":
    unittest.main()
