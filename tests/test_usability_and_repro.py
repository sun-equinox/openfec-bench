"""Usability, solver-safety, API validation, and reproducibility regression tests."""

from __future__ import annotations

import json
import os
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path
from types import SimpleNamespace
from unittest import mock

import numpy as np

ROOT = Path(__file__).resolve().parent.parent
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

import openfec
import openfec.cobra_adapter as cobra_adapter
import openfec.external_data as external_data
from openfec.core import simulate_fec
from openfec.kinetics import apply_kinetic_table
from openfec.systems import build_glycolysis_paper
import sweep_phase3
import scripts.pack_hf_release as pack_hf_release
import track2.analyze_openbigg_kinetics as analyze_openbigg


class _FakeUnlicensedGurobiInterface:
    __name__ = "optlang.gurobi_interface"


class _FakeUnlicensedGurobiModel:
    """Minimal COBRA-like model stub with an unlicensed Gurobi solver."""

    def __init__(self) -> None:
        self.reactions = []
        self.metabolites = []
        self.solver_history: list[str] = []
        self._solver: object = SimpleNamespace(interface=_FakeUnlicensedGurobiInterface)

    @property
    def solver(self) -> object:
        return self._solver

    @solver.setter
    def solver(self, val: object) -> None:
        self.solver_history.append(str(val))
        self._solver = SimpleNamespace(interface=SimpleNamespace(__name__=f"optlang.{val}_interface"))

    def copy(self) -> "_FakeUnlicensedGurobiModel":
        if cobra_adapter._is_gurobi_solver(self._solver):
            raise RuntimeError("GurobiError: Model too large for size-limited license")
        cloned = _FakeUnlicensedGurobiModel()
        cloned._solver = self._solver
        cloned.solver_history = list(self.solver_history)
        return cloned


class TestUsabilityAndRepro(unittest.TestCase):
    def test_unlicensed_gurobi_fallback_before_copy(self) -> None:
        fake_model = _FakeUnlicensedGurobiModel()
        with mock.patch.object(cobra_adapter, "_is_gurobi_usable", return_value=False):
            loaded = cobra_adapter.load_cobra_model(fake_model)
        self.assertIn("glpk", loaded.solver_history)
        self.assertFalse(cobra_adapter._is_gurobi_solver(loaded.solver))

    def test_apply_kinetic_table_ignores_nan_without_poisoning(self) -> None:
        base_sys = build_glycolysis_paper()
        rows = [
            {
                "reaction_id": base_sys.flux_names[0],
                "substrate_id": base_sys.state_names[0],
                "km_mM": float("nan"),
                "x_mM": float("nan"),
                "vmax_ratio": float("nan"),
                "allosteric_met": base_sys.state_names[0],
                "allosteric_elasticity": float("nan"),
            },
            {
                "reaction_id": base_sys.flux_names[1],
                "substrate_id": base_sys.state_names[1],
                "km_mM": 0.5,
                "x_mM": 1.0,
            },
        ]
        updated = apply_kinetic_table(base_sys, rows)
        self.assertTrue(np.all(np.isfinite(updated.HA)))
        self.assertTrue(np.all(np.isfinite(updated.v_std)))
        self.assertTrue(np.all(np.isfinite(updated.u_max)))
        # Valid second row was applied while NaN row was safely skipped
        meta = updated.metadata.get("kinetic_table_report", {})
        self.assertEqual(meta.get("n_applied_km"), 1)
        self.assertGreaterEqual(meta.get("n_skipped_nonfinite", 0), 3)

    def test_simulate_fec_upfront_argument_validation(self) -> None:
        sys_obj = build_glycolysis_paper()
        Q = np.eye(sys_obj.nx)
        R = np.eye(sys_obj.nu)
        base = dict(t_init=0.0, t_end=1.0, dt=0.1, T_horizon=0.3)
        with self.assertRaises(ValueError):
            simulate_fec(sys_obj, Q=Q, R=R, **{**base, "dt": 0.0})
        with self.assertRaises(ValueError):
            simulate_fec(sys_obj, Q=Q, R=R, **{**base, "t_init": 1.0, "t_end": 1.0})
        with self.assertRaises(ValueError):
            simulate_fec(sys_obj, Q=Q, R=R, **{**base, "T_horizon": -0.5})
        with self.assertRaises(ValueError):
            simulate_fec(sys_obj, Q=Q, R=R, **base, key_state_idx=sys_obj.nx)
        with self.assertRaises(ValueError):
            simulate_fec(sys_obj, Q=Q, R=R, **base, key_state_idx=-1)
        with self.assertRaises(ValueError):
            simulate_fec(sys_obj, Q=Q, R=R, **base, ode_space="bogus")

    def test_dataset_card_not_overwritten_by_default_and_summary_merges(self) -> None:
        with tempfile.TemporaryDirectory() as tmpdir:
            out_dir = Path(tmpdir)
            sentinel = "# Curated Dataset Card\nDO NOT OVERWRITE\n"
            card_path = out_dir / "dataset_card_OpenFEC_Bench.md"
            card_path.write_text(sentinel, encoding="utf-8")
            # Pre-seed an existing partial phase3_summary.json to verify merge behavior
            (out_dir / "phase3_summary.json").write_text(
                json.dumps({"cross_species_jobs": 123, "mode": "smoke"}),
                encoding="utf-8",
            )
            sweep_phase3.main(
                [
                    "--mode", "smoke",
                    "--tasks", "aux_ultra",
                    "--workers", "1",
                    "--no-plot",
                    "--out-dir", str(out_dir),
                ]
            )
            self.assertEqual(card_path.read_text(encoding="utf-8"), sentinel)
            merged = json.loads((out_dir / "phase3_summary.json").read_text(encoding="utf-8"))
            self.assertEqual(merged["cross_species_jobs"], 123)
            self.assertEqual(merged["aux_ultra_jobs"], 4)
            self.assertEqual(merged["total_jobs"], 127)

            # Opt-in --write-card updates the stub with aligned `license: other`
            sweep_phase3._write_hf_card(out_dir, merged)
            self.assertIn("license: other", card_path.read_text(encoding="utf-8"))

        # Track 2 analyzer also keeps --write-card off by default and sanitizes NaN -> None
        self.assertIsNone(analyze_openbigg._sanitize_json({"x": float("nan")})["x"])

    def test_openfec_data_dir_override(self) -> None:
        with tempfile.TemporaryDirectory() as tmpdir:
            custom_data = Path(tmpdir) / "custom_data"
            ext_dir = custom_data / "external"
            ext_dir.mkdir(parents=True)
            (ext_dir / "metabolite_conc_curated.csv").write_text(
                "organism,bigg_id,met_id_c,x_mM\necoli,atp,atp_c,9.63\n",
                encoding="utf-8",
            )
            with mock.patch.dict(os.environ, {"OPENFEC_DATA_DIR": str(custom_data)}):
                self.assertEqual(external_data.resolve_data_dir(), custom_data.resolve())
                conc = external_data.load_curated_concentrations("ecoli")
                self.assertAlmostEqual(conc["atp_c"], 9.63, places=4)

            missing_dir = Path(tmpdir) / "does_not_exist"
            with mock.patch.dict(os.environ, {"OPENFEC_DATA_DIR": str(missing_dir)}):
                with self.assertRaises(FileNotFoundError) as ctx:
                    external_data.load_curated_concentrations("ecoli")
                self.assertIn("OPENFEC_DATA_DIR", str(ctx.exception))

    def test_quickstart_custom_gem_smoke(self) -> None:
        script = ROOT / "examples" / "quickstart_custom_gem.py"
        proc = subprocess.run(
            [sys.executable, str(script), "--ode-space", "log"],
            cwd=str(ROOT),
            capture_output=True,
            text=True,
            timeout=60,
        )
        self.assertEqual(proc.returncode, 0, msg=proc.stderr or proc.stdout)
        self.assertIn("converged=True", proc.stdout)
        self.assertIn("ode_space=log", proc.stdout)

        # Missing --key-state emits a clear warning to stderr instead of silent fallback
        proc_warn = subprocess.run(
            [sys.executable, str(script), "--key-state", "nonexistent_met_c"],
            cwd=str(ROOT),
            capture_output=True,
            text=True,
            timeout=60,
        )
        self.assertEqual(proc_warn.returncode, 0, msg=proc_warn.stderr or proc_warn.stdout)
        self.assertIn("[WARN]", proc_warn.stderr)
        self.assertIn("nonexistent_met_c", proc_warn.stderr)

    def test_pack_hf_release_version_parity_and_stats_included(self) -> None:
        args = pack_hf_release.parse_args([])
        self.assertEqual(args.version, openfec.__version__)
        self.assertNotIn("0.1.0-alpha", args.version)
        data_names = {p.name for p in pack_hf_release.DATA_FILES}
        self.assertIn("statistical_rigor_summary.json", data_names)

        with tempfile.TemporaryDirectory() as tmpdir:
            out_root = Path(tmpdir) / "hf_stage"
            pack_hf_release.main(["--out-dir", str(out_root)])
            manifest = json.loads((out_root / "manifest.json").read_text(encoding="utf-8"))
            self.assertEqual(manifest["version"], openfec.__version__)
            staged_paths = {e["path"] for e in manifest["files"]}
            self.assertIn("data/statistical_rigor_summary.json", staged_paths)

    def test_result_summary_jsons_have_no_personal_absolute_paths(self) -> None:
        ignored_dirs = {
            "raw",
            "phase1_smoke",
            "phase2_smoke",
            "track2_dryrun",
            "openbigg_dryrun",
            "phase3_smoke",
            "phase3_stage1b_smoke",
        }
        forbidden_tokens = ("/home/", "D:\\", "d:\\", "C:\\Users\\", "c:\\users\\", "D:\\\\", "C:\\\\Users\\\\")
        results_dir = ROOT / "results"
        checked = 0
        for json_path in sorted(results_dir.rglob("*.json")):
            rel_parts = json_path.relative_to(results_dir).parts
            if rel_parts and rel_parts[0] in ignored_dirs:
                continue
            checked += 1
            raw_text = json_path.read_text(encoding="utf-8")
            for token in forbidden_tokens:
                self.assertNotIn(
                    token,
                    raw_text,
                    f"Personal absolute path token {token!r} found in {json_path.relative_to(ROOT)}",
                )
        self.assertGreater(checked, 0, "Expected at least one tracked JSON under results/")


if __name__ == "__main__":
    unittest.main()
