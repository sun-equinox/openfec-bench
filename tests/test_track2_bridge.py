"""Unit tests for Track 2 Step 1 inputs, notebook integrity, and FEC bridge."""

from __future__ import annotations

import json
import unittest
from pathlib import Path

import numpy as np
import pandas as pd

from bridge_track2_fec import _burden_to_vmax_ratio, aggregate_kinetics_table
from openfec.cobra_adapter import build_ecoli_core_overflow
from openfec.kinetics import apply_kinetic_table

ROOT = Path(__file__).resolve().parent.parent


class TestTrack2Bridge(unittest.TestCase):
    def test_input_csvs_complete_and_unique_pdbpath(self) -> None:
        km_path = ROOT / "data" / "track2" / "ecoli_core_km_input.csv"
        kc_path = ROOT / "data" / "track2" / "ecoli_core_kcat_input.csv"
        self.assertTrue(km_path.exists(), "ecoli_core_km_input.csv missing")
        self.assertTrue(kc_path.exists(), "ecoli_core_kcat_input.csv missing")

        df_km = pd.read_csv(km_path)
        df_kc = pd.read_csv(kc_path)
        for df in (df_km, df_kc):
            for col in ("SMILES", "sequence", "pdbpath", "uniprot_id", "reaction_id", "gene_id"):
                self.assertIn(col, df.columns)
                self.assertFalse(df[col].isna().any(), f"NA found in {col}")
                self.assertTrue((df[col].astype(str).str.len() > 0).all(), f"Empty string in {col}")
            # CatPred requires 1 unique pdbpath per unique protein sequence
            seq_to_pdb = df.groupby("sequence")["pdbpath"].nunique()
            self.assertTrue((seq_to_pdb == 1).all(), "Sequence mapped to multiple pdbpaths")

        # Check flipped reaction forward substrates
        ackr_subs = set(df_km[df_km["reaction_id"] == "ACKr"]["substrate_id"])
        pgk_subs = set(df_km[df_km["reaction_id"] == "PGK"]["substrate_id"])
        pgm_subs = set(df_km[df_km["reaction_id"] == "PGM"]["substrate_id"])
        self.assertEqual(ackr_subs, {"actp_c"})
        self.assertEqual(pgk_subs, {"13dpg_c"})
        self.assertEqual(pgm_subs, {"3pg_c"})

    def test_colab_notebook_valid_json(self) -> None:
        nb_path = ROOT / "notebooks" / "OpenFEC_Track2_CatPred_Colab.ipynb"
        self.assertTrue(nb_path.exists())
        nb = json.loads(nb_path.read_text(encoding="utf-8"))
        self.assertEqual(nb["nbformat"], 4)
        self.assertGreaterEqual(len(nb["cells"]), 5)
        for cell in nb["cells"]:
            self.assertIn(cell["cell_type"], ("markdown", "code"))
            self.assertIn("source", cell)

    def test_burden_to_vmax_ratio_bounds(self) -> None:
        raw = {
            "R1": {"burden": -1.0},
            "R2": {"burden": 0.0},
            "R3": {"burden": 2.5},
        }
        out = _burden_to_vmax_ratio(raw, lo=1.2, hi=3.0)
        self.assertAlmostEqual(out["R1"], 3.0)
        self.assertAlmostEqual(out["R3"], 1.2)
        for v in out.values():
            self.assertGreaterEqual(v, 1.2)
            self.assertLessEqual(v, 3.0)

    def test_aggregate_and_apply_preserves_respiratory_caps_and_ss(self) -> None:
        base = build_ecoli_core_overflow(o2_uptake_cap=12.0, atpm_shock_frac=0.8)
        v_ref_map = {r: float(base.metadata["v_ref"][j]) for j, r in enumerate(base.flux_names)}
        idx_map = base.metadata["flux_index"]
        caps_before = {rid: float(base.u_max[idx_map[rid]]) for rid in ("O2t", "CYTBD", "NADH16", "GLCpts")}

        df_kin = pd.DataFrame(
            [
                {
                    "reaction_id": "PFK",
                    "is_primary": True,
                    "is_membrane_or_cap": False,
                    "substrate_id": "f6p_c",
                    "x_mM_phys": 2.52,
                    "km_mM": 0.5,
                    "km_log10": float(np.log10(0.5)),
                    "km_sd_total": 0.4,
                    "kcat_s1": 80.0,
                    "kcat_log10": float(np.log10(80.0)),
                    "kcat_sd_total": 0.4,
                    "mw_kda": 35.0,
                },
                {
                    "reaction_id": "CYTBD",
                    "is_primary": True,
                    "is_membrane_or_cap": True,
                    "substrate_id": "q8h2_c",
                    "x_mM_phys": 0.5,
                    "km_mM": 0.1,
                    "km_log10": -1.0,
                    "km_sd_total": 0.4,
                    "kcat_s1": 50.0,
                    "kcat_log10": float(np.log10(50.0)),
                    "kcat_sd_total": 0.4,
                    "mw_kda": 58.0,
                },
            ]
        )
        rows, df_km_agg = aggregate_kinetics_table(df_kin, v_ref_map, isozyme_agg="primary", x_mode="phys")
        self.assertEqual(len(df_km_agg), 1)
        self.assertEqual(df_km_agg.iloc[0]["reaction_id"], "PFK")

        new_sys = apply_kinetic_table(base, rows)
        for rid, cap_val in caps_before.items():
            self.assertAlmostEqual(float(new_sys.u_max[idx_map[rid]]), cap_val)

        # Steady-state balance preserved exactly
        v0 = new_sys.v_std * new_sys.u0
        ss_res = float(np.linalg.norm(new_sys.S @ v0 + new_sys.Sw @ new_sys.w_func(0.0)))
        self.assertLess(ss_res, 1e-10)


if __name__ == "__main__":
    unittest.main()
