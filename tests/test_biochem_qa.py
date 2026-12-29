"""Offline unit tests for openfec.biochem_qa and Track 2 biochemical QA fixes."""

from __future__ import annotations

import types
import unittest
from pathlib import Path
from unittest.mock import MagicMock

import pandas as pd

from openfec.biochem_qa import (
    audit_concentration_table,
    audit_kinetics_table,
    audit_protein_table,
    audit_smiles_table,
    detect_bare_id_collisions,
    validate_ec_string,
    validate_protein_sequence,
    validate_smiles,
    validate_uniprot_accession,
)
from track2.build_openbigg_kinetics import _bare_met_id
from track2.ecoli_core_constants import FALLBACK_SMILES
from track2.prepare_ecoli_core_inputs import resolve_metabolite_smiles

ROOT = Path(__file__).resolve().parent.parent


class TestBiochemQAValidators(unittest.TestCase):
    def test_smiles_validation_basic_and_wildcards(self) -> None:
        ok = validate_smiles("CC(=O)O")
        self.assertTrue(ok.valid)
        self.assertFalse(ok.has_wildcard)
        self.assertEqual(ok.n_components, 1)

        empty = validate_smiles("")
        self.assertFalse(empty.valid)
        self.assertTrue(empty.is_empty)

        unbalanced = validate_smiles("CC(=O)O)")
        self.assertFalse(unbalanced.valid)

        wild = validate_smiles("[*]SC(=O)CC(O)CCCCCCC")
        self.assertTrue(wild.has_wildcard)
        self.assertIn("contains_wildcard_pseudoatom", wild.issues)

    def test_uniprot_ec_and_sequence_validators(self) -> None:
        self.assertTrue(validate_uniprot_accession("P0A9Q7"))
        self.assertTrue(validate_uniprot_accession("A0A024RBG1"))
        self.assertTrue(validate_uniprot_accession("P0A9Q7-2"))
        self.assertFalse(validate_uniprot_accession("NOT_A_UNIPROT"))
        self.assertFalse(validate_uniprot_accession(""))

        ok_ec, bad_ec = validate_ec_string("1.1.1.1; 1.2.1.10")
        self.assertTrue(ok_ec)
        self.assertEqual(bad_ec, [])
        ok_ec2, bad_ec2 = validate_ec_string("1.1.1.bad")
        self.assertFalse(ok_ec2)
        self.assertEqual(bad_ec2, ["1.1.1.bad"])

        s_std = validate_protein_sequence("M" * 50)
        self.assertTrue(s_std["valid"])
        self.assertEqual(s_std["rare_aa"], [])
        self.assertTrue(s_std["in_plm_window"])

        s_sec = validate_protein_sequence("M" * 40 + "U" + "A" * 10)
        self.assertTrue(s_sec["valid"])
        self.assertEqual(s_sec["rare_aa"], ["U"])

        s_bad = validate_protein_sequence("M" * 40 + "X")
        self.assertFalse(s_bad["valid"])
        self.assertEqual(s_bad["invalid_chars"], ["X"])

    def test_smiles_collision_and_bare_id_collapse_detection(self) -> None:
        df = pd.DataFrame(
            [
                {"substrate_id": "nad_c", "substrate_bare": "nad", "SMILES": "CC(=O)O"},
                {"substrate_id": "nadh_c", "substrate_bare": "nadh", "SMILES": "CC(=O)O"},
            ]
        )
        res = audit_smiles_table(df, id_col="substrate_bare")
        self.assertEqual(res["n_id_structure_collisions"], 1)
        self.assertEqual(res["id_structure_collisions"][0]["ids"], ["nad", "nadh"])

        df_y = pd.DataFrame(
            [
                {"substrate_id": "s_0834", "substrate_bare": "s"},
                {"substrate_id": "s_0279", "substrate_bare": "s"},
            ]
        )
        col = detect_bare_id_collisions(df_y)
        self.assertEqual(col["n_collapsed_rows"], 2)
        self.assertEqual(col["collapsed_bare_ids"][0]["substrate_bare"], "s")


class TestTrack2BugfixRegressions(unittest.TestCase):
    def test_bare_met_id_preserves_yeast9_sbml_ids(self) -> None:
        met_unannotated = types.SimpleNamespace(id="s_0834", annotation={})
        self.assertEqual(_bare_met_id(met_unannotated), "s_0834")

        met_annotated = types.SimpleNamespace(id="s_0359", annotation={"bigg.metabolite": "acald"})
        self.assertEqual(_bare_met_id(met_annotated), "acald")

        met_bigg = types.SimpleNamespace(id="g6p_c", annotation={})
        self.assertEqual(_bare_met_id(met_bigg), "g6p")

    def test_resolve_metabolite_smiles_does_not_strip_reduced_suffix(self) -> None:
        # Simulate PubChem returning 404 for "Nicotinamide adenine dinucleotide - reduced"
        # and verify it falls back to curated NADH SMILES rather than querying oxidized NAD+.
        met_nadh = types.SimpleNamespace(
            id="nadh_c",
            name="Nicotinamide adenine dinucleotide - reduced",
            annotation={},
        )
        session = MagicMock()
        resp_404 = MagicMock()
        resp_404.status_code = 404
        session.get.return_value = resp_404

        smi, src = resolve_metabolite_smiles(met_nadh, session)
        self.assertEqual(src, "curated_fallback")
        self.assertEqual(smi, FALLBACK_SMILES["nadh"])
        # Confirm session.get was called ONLY once (for the exact name, never stripped to NAD+)
        self.assertEqual(session.get.call_count, 1)
        called_url = session.get.call_args[0][0]
        self.assertIn("reduced", called_url.lower())


class TestRepoDataTableInvariants(unittest.TestCase):
    def test_metabolite_conc_curated_invariants(self) -> None:
        df = pd.read_csv(ROOT / "data/external/metabolite_conc_curated.csv")
        res = audit_concentration_table(df)
        self.assertEqual(res["na_count"], 0)
        self.assertEqual(res["nonpositive_count"], 0)
        self.assertEqual(res["out_of_bounds_count"], 0)
        self.assertEqual(res["duplicate_organism_bigg_keys"], 0)

    def test_openbigg_unique_proteins_invariants(self) -> None:
        df = pd.read_csv(ROOT / "data/openbigg_kinetics/openbigg_unique_proteins.csv")
        res = audit_protein_table(df)
        self.assertEqual(res["invalid_uniprot_accessions"], 0)
        self.assertEqual(res["invalid_sequences"], 0)
        self.assertEqual(res["seq_len_mismatch"], 0)
        self.assertEqual(res["out_of_plm_window"], 0)
        self.assertEqual(res["mw_anomalies"], [])
        self.assertEqual(res["invalid_ec_entries"], [])
        self.assertEqual(res["seq_to_multiple_pdbpath"], 0)
        self.assertEqual(res["pdbpath_to_multiple_seq"], 0)
        # 7 known biological selenoproteins (Sec = U)
        self.assertEqual(len(res["rare_aa_selenoproteins"]), 7)

    def test_kinetics_tables_physical_bounds(self) -> None:
        ich = pd.read_csv(ROOT / "data/external/ich360_curated_kinetics.csv")
        r_ich = audit_kinetics_table(ich)
        self.assertEqual(r_ich["kcat"]["na_count"], 0)
        self.assertEqual(r_ich["kcat"]["nonpositive_count"], 0)
        self.assertEqual(r_ich["km_mM"]["nonpositive_count"], 0)
        self.assertEqual(r_ich["mw_kda"]["nonpositive_count"], 0)

        ge2 = pd.read_csv(ROOT / "data/external/gotenzymes2_bigg_kinetics.csv")
        r_ge2 = audit_kinetics_table(ge2, mw_col=None)
        self.assertEqual(r_ge2["kcat"]["na_count"], 0)
        self.assertEqual(r_ge2["kcat"]["nonpositive_count"], 0)
        self.assertEqual(r_ge2["km_mM"]["na_count"], 0)
        self.assertEqual(r_ge2["km_mM"]["nonpositive_count"], 0)
        self.assertEqual(r_ge2["topt_c_out_of_range"], 0)
        self.assertEqual(r_ge2["tm_c_out_of_range"], 0)


if __name__ == "__main__":
    unittest.main()
