"""Unit and smoke tests for v0.2 Tier B + P2 rerun drivers, CLI flags, and GCP runbook."""

from __future__ import annotations

import json
import os
import re
import shutil
import subprocess
import tempfile
import unittest
from pathlib import Path

import numpy as np
import pandas as pd

import sweep_phase3
from openfec.multispecies import apply_gotenzymes2_to_species, build_species_fec_system
from openfec.phase3_extra import (
    build_aux_ultra_jobs,
    build_catpred_closedloop_jobs,
    build_ecoli_4d_jobs,
    build_fiveway_closedloop_jobs,
    load_gotenzymes2_kinetics,
    run_aux_ultra_job,
    run_ecoli_4d_job,
    run_fiveway_closedloop_job,
)

ROOT = Path(__file__).resolve().parent.parent


class TestV02RerunDrivers(unittest.TestCase):
    def test_phase3_extra_ode_space_plumbing(self) -> None:
        # Default ode_space is "linear"
        j_def = build_aux_ultra_jobs("smoke")[0]
        self.assertEqual(j_def["ode_space"], "linear")

        # Opt-in ode_space="log" threads cleanly through builders and runners
        j_log = build_aux_ultra_jobs("smoke", ode_space="log")[0]
        self.assertEqual(j_log["ode_space"], "log")
        res_aux = run_aux_ultra_job(j_log)
        self.assertEqual(res_aux["ode_space"], "log")
        self.assertTrue(res_aux["converged"])
        self.assertTrue(np.isfinite(res_aux["control_effort"]))

        j_4d = build_ecoli_4d_jobs("smoke", ode_space="log")[0]
        res_4d = run_ecoli_4d_job(j_4d)
        self.assertEqual(res_4d["ode_space"], "log")
        self.assertTrue(res_4d["converged"])
        self.assertTrue(np.isfinite(res_4d["atp_min"]))

        j_fw = build_fiveway_closedloop_jobs("smoke", ode_space="log")[0]
        res_fw = run_fiveway_closedloop_job(j_fw)
        self.assertEqual(res_fw["ode_space"], "log")
        self.assertTrue(res_fw["converged"])

        j_cp = build_catpred_closedloop_jobs("smoke", ode_space="log")[0]
        self.assertEqual(j_cp["ode_space"], "log")

        with self.assertRaises(ValueError):
            build_aux_ultra_jobs("smoke", ode_space="invalid")

    def test_gotenzymes2_max_kcat_s1_guard(self) -> None:
        # Backward compatible default (None) vs opt-in outlier ceiling on STM_v1_0 (TKT2 104,000 s^-1)
        rows_all = load_gotenzymes2_kinetics("STM_v1_0")
        rows_capped = load_gotenzymes2_kinetics("STM_v1_0", max_kcat_s1=1e4)
        self.assertGreater(len(rows_all), 0)
        self.assertGreater(len(rows_capped), 0)
        self.assertLessEqual(len(rows_capped), len(rows_all))

        base_sys, _, _ = build_species_fec_system("e_coli_core", shock_frac=0.5)
        _, meta_none = apply_gotenzymes2_to_species(base_sys, "e_coli_core")
        _, meta_cap = apply_gotenzymes2_to_species(base_sys, "e_coli_core", max_kcat_s1=1e4)
        self.assertEqual(meta_none["n_filtered_kcat_outliers"], 0)
        self.assertIsNone(meta_none["max_kcat_s1"])
        # e_coli_core has TKT1 (32,379 s^-1) and TKT2 (15,916 s^-1) above 1e4 s^-1
        self.assertGreater(meta_cap["n_filtered_kcat_outliers"], 0)
        self.assertEqual(meta_cap["max_kcat_s1"], 1e4)

        with self.assertRaises(ValueError):
            load_gotenzymes2_kinetics("e_coli_core", max_kcat_s1=0.0)
        with self.assertRaises(ValueError):
            apply_gotenzymes2_to_species(base_sys, "e_coli_core", max_kcat_s1=-1.0)

    def test_sweep_phase3_cli_parsing_and_task_resolution(self) -> None:
        parser = sweep_phase3.build_arg_parser()
        args = parser.parse_args(
            [
                "--mode", "full",
                "--ode-space", "log",
                "--tasks", "cross_species_dual,cobrak_threeway,cobrak_ich360",
                "--reuse-ich360-steady", "results/phase3/phase3_cobrak_ich360.csv",
                "--include-phase12",
                "--scalability-include-log",
                "--max-kcat-s1", "10000",
                "--workers", "4",
            ]
        )
        self.assertEqual(args.mode, "full")
        self.assertEqual(args.ode_space, "log")
        self.assertEqual(
            sweep_phase3.resolve_tasks(args),
            ("cross_species_dual", "cobrak_threeway", "cobrak_ich360"),
        )
        self.assertEqual(args.reuse_ich360_steady, Path("results/phase3/phase3_cobrak_ich360.csv"))
        self.assertTrue(args.include_phase12)
        self.assertTrue(args.scalability_include_log)
        self.assertEqual(args.max_kcat_s1, 10000.0)

        # Default parser gives linear ode_space and all tasks
        args_def = parser.parse_args([])
        self.assertEqual(args_def.ode_space, "linear")
        self.assertEqual(sweep_phase3.resolve_tasks(args_def), sweep_phase3.ALL_PHASE3_TASKS)

        # Invalid task name fails loudly
        args_bad = parser.parse_args(["--tasks", "nonexistent_task"])
        with self.assertRaises(ValueError):
            sweep_phase3.resolve_tasks(args_bad)

    def test_sweep_phase3_smoke_aux_and_scalability_log(self) -> None:
        with tempfile.TemporaryDirectory() as tmpdir:
            out_dir = Path(tmpdir)
            sweep_phase3.main(
                [
                    "--mode", "smoke",
                    "--tasks", "aux_ultra,scalability",
                    "--ode-space", "log",
                    "--scalability-include-log",
                    "--workers", "1",
                    "--out-dir", str(out_dir),
                ]
            )
            aux_csv = out_dir / "phase3_aux_ultra.csv"
            sc_csv = out_dir / "phase3_scalability.csv"
            sum_json = out_dir / "phase3_summary.json"
            self.assertTrue(aux_csv.exists())
            self.assertTrue(sc_csv.exists())
            self.assertTrue(sum_json.exists())

            df_aux = pd.read_csv(aux_csv)
            self.assertEqual(len(df_aux), 4)
            self.assertTrue((df_aux["ode_space"] == "log").all())

            df_sc = pd.read_csv(sc_csv)
            self.assertIn("nz_qp", df_sc.columns)
            self.assertIn("nv", df_sc.columns)
            self.assertIn("ode_space", df_sc.columns)
            self.assertEqual(set(df_sc["ode_space"].unique()), {"linear", "log"})
            self.assertTrue((df_sc["nz_qp"] > 0).all())

            summary = json.loads(sum_json.read_text(encoding="utf-8"))
            self.assertEqual(summary["ode_space"], "log")
            self.assertEqual(summary["aux_ultra_jobs"], 4)

    def test_sweep_phase3_smoke_ich360_reuse_steady(self) -> None:
        archived_ich360 = ROOT / "results" / "phase3" / "phase3_cobrak_ich360.csv"
        if not archived_ich360.exists():
            self.skipTest("Archived phase3_cobrak_ich360.csv not present")
        with tempfile.TemporaryDirectory() as tmpdir:
            out_dir = Path(tmpdir)
            sweep_phase3.main(
                [
                    "--mode", "smoke",
                    "--tasks", "cobrak_ich360",
                    "--ode-space", "log",
                    "--reuse-ich360-steady", str(archived_ich360),
                    "--workers", "1",
                    "--out-dir", str(out_dir),
                ]
            )
            df = pd.read_csv(out_dir / "phase3_cobrak_ich360.csv")
            self.assertEqual(len(df), 6)
            self.assertTrue((df["cobrak_backend"] == "cobrak_native_nlp").all())
            self.assertTrue((df["cobrak_nlp_status"] == "optimal_kappa_gamma").all())
            summary = json.loads((out_dir / "phase3_summary.json").read_text(encoding="utf-8"))
            self.assertEqual(summary["cobrak_ich360_reused_steady"], 6)

    def test_gcp_script_and_runbook_integrity(self) -> None:
        sh_path = ROOT / "scripts" / "run_gcp_v02_rerun.sh"
        md_path = ROOT / "docs" / "GCP_V02_RERUN_PLAN.md"
        self.assertTrue(sh_path.exists())
        self.assertTrue(md_path.exists())

        sh_text = sh_path.read_text(encoding="utf-8")
        for token in (
            "set -euo pipefail",
            "bzip2",
            "micromamba",
            "ipopt=3.14.20",
            "--run-catpred-delta",
            "run_catpred_cpu_delta.py",
            "analyze_openbigg_kinetics.py",
            "bridge_track2_fec.py",
            "has_native_ipopt",
            "ecoli_core_variability_dict.json",
            "BOPGDPNILDQYTO-NNYOXOHSSA-N",
            "sweep_phase3.py",
            "compute_benchmark_stats.py",
            "/tmp/openfec_v02_results.tar.gz",
        ):
            self.assertIn(token, sh_text, f"Missing expected token {token!r} in run_gcp_v02_rerun.sh")

        # Verify every sweep_phase3.py CLI flag used in run_gcp_v02_rerun.sh is supported by build_arg_parser()
        parser = sweep_phase3.build_arg_parser()
        valid_flags = {opt for action in parser._actions for opt in action.option_strings}
        sweep_block_match = re.search(r"SWEEP_ARGS=\((.*?)\)\n(.*?)echo \"\[v0\.2:sweep\]", sh_text, re.S)
        self.assertIsNotNone(sweep_block_match)
        used_flags = set(re.findall(r"--[a-z0-9-]+", sweep_block_match.group(0)))
        self.assertTrue(used_flags.issubset(valid_flags), f"Mismatched flags: {used_flags - valid_flags}")

        # Ensure pure LF line endings (no CRLF) so Debian 12 bash never hits ^M errors
        self.assertNotIn(b"\r\n", sh_path.read_bytes(), "run_gcp_v02_rerun.sh must use LF line endings")
        self.assertTrue(sh_text.startswith("#!/usr/bin/env bash\n"))
        sh_no_heredoc = re.sub(r"<<'([A-Z]+)'\n.*?\n\1\b", "", sh_text, flags=re.S)
        self.assertEqual(
            len(re.findall(r"(?m)^\s*if\b", sh_no_heredoc)),
            len(re.findall(r"(?m)^\s*fi\b", sh_no_heredoc)),
        )
        self.assertEqual(
            len(re.findall(r"(?m)^\s*case\b", sh_no_heredoc)),
            len(re.findall(r"(?m)^\s*esac\b", sh_no_heredoc)),
        )

        # Run native bash -n on POSIX hosts (Windows sandbox blocks MSYS2 shared-memory init)
        if os.name != "nt":
            bash_bin = shutil.which("bash")
            if bash_bin:
                proc = subprocess.run(
                    [bash_bin, "-n", str(sh_path)],
                    capture_output=True,
                    text=True,
                    encoding="utf-8",
                    errors="replace",
                )
                self.assertEqual(proc.returncode, 0, f"bash -n failed: {proc.stderr or proc.stdout}")

        md_text = md_path.read_text(encoding="utf-8")
        for token in (
            "c2d-standard-16",
            "--run-catpred-delta",
            "--max-run-duration=5h",
            "--instance-termination-action=DELETE",
            "127.0.0.1:10808",
            "scp -O",
            "setsid -f",
            "gcloud compute instances delete",
            "gcp-us-west1",
        ):
            self.assertIn(token, md_text, f"Missing guardrail token {token!r} in GCP_V02_RERUN_PLAN.md")


if __name__ == "__main__":
    unittest.main()
