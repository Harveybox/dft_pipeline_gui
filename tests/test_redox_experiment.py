"""Scientific and scheduler regressions for the independent redox experiments."""

import argparse
import csv
import io
import json
import sys
import tempfile
import unittest
from contextlib import redirect_stdout
from pathlib import Path
from unittest.mock import patch

APP = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(APP))
import pipeline as p
import redox_experiment as redox
import cluster_access


def response(stdout="", code=0):
    return cluster_access.CommandResult(code, stdout, "", [])


class RedoxTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.root = Path(self.temp.name)
        self.config = p.load_config(APP / "config.example.json")
        self.config.update(_work_root=self.root, work_root=str(self.root))
        self.config["remote"].update(host="fake-host", root="/fake/runs", auth_method="password", _password="do-not-save")
        self.csv = self.root / "molecules.csv"
        self.csv.write_text("id,smiles,charge,multiplicity\nneutral,C,0,1\ncation,[NH4+],1,1\n", encoding="utf-8")
        self.args = argparse.Namespace(batch_id="experiment_01", csv=self.csv, ids=["neutral"], routes=list(redox.ROUTES), source="new", source_dir=None, source_batch=None)

    def prepare(self):
        with redirect_stdout(io.StringIO()):
            redox.prepare(self.args, self.config)
        return redox._load(self.config, self.args.batch_id)

    def test_three_routes_share_geometry_and_fair_reference_cost(self):
        self.config["quantum_chemistry"]["optimization_recalc"] = 5
        root, manifest, _ = self.prepare()
        self.assertEqual(len(manifest["tasks"]), 8)
        self.assertEqual(len([task for task in manifest["tasks"] if task["state"] == "reference_frequency"]), 1)
        for task in manifest["tasks"]:
            directory = root / task["directory"]
            text = (directory / (task["stem"] + ".gjf")).read_text(encoding="utf-8")
            self.assertNotIn("TD=", text)
            if task["route"] == "vertical":
                self.assertNotIn("Opt=", text)
                self.assertNotIn("Freq", text)
                self.assertIn("%oldchk=../../reference/neutral_reference.chk", text)
                self.assertIn("UM062X/def2TZVP", text)
            elif task["route"] == "relaxed":
                self.assertIn("Opt=(CalcFC,Recalc=5,Cartesian)", text)
                self.assertNotIn("Freq", text)
                self.assertIn("%oldchk=../../reference/neutral_reference.chk", text)
                self.assertIn("Geom=Check", text)
            elif task["route"] == "free_energy":
                self.assertIn("Freq", text)
                self.assertIn("Recalc=5", text)
            if task["state"] == "reference_frequency":
                self.assertNotIn("Recalc=5", text)
            if task["state"] == "reference":
                self.assertNotIn("Freq", text)
                self.assertEqual(task["expected_terminations"], 2)
            if task["state"] in {"oxidized", "reduced"}:
                self.assertIn("\n1 2\n" if task["state"] == "oxidized" else "\n-1 2\n", text)
            lsf = (directory / (task["stem"] + ".lsf")).read_bytes()
            self.assertNotIn(b"\r", lsf)
            self.assertIn(b"formchk", lsf)
        self.assertNotIn("do-not-save", (root / "experiment.json").read_text(encoding="utf-8"))
        with self.assertRaises(p.PipelineError):
            redox.prepare(self.args, self.config)

    def orbital_output(self, directory, name="sp.out", charge=0, error=False):
        directory.mkdir(parents=True, exist_ok=True)
        path = directory / name
        path.write_text(f" # CAM-B3LYP/def2TZVPP SP\n --------\n Charge = {charge} Multiplicity = 1\n"
                        " SCF Done: E(RCAM-B3LYP) = -100.000000 A.U.\n"
                        " Alpha  occ. eigenvalues -- -0.50000 -0.20000\n"
                        " Alpha virt. eigenvalues -- -0.05000 0.10000\n"
                        " Normal termination of Gaussian\n" + (" Error termination\n" if error else ""), encoding="utf-8")
        return path

    def test_orbital_only_explicit_output_skips_geometry_jobs_and_network(self):
        self.args.routes = ["orbital"]
        self.config["quantum_chemistry"]["single_point_solvent"] = "acetonitrile"
        source = self.orbital_output(self.root / "neutral")
        self.args.orbital_output = ["neutral=" + str(source)]
        self.orbital_output(self.root / "neutral", "s0.out")
        with patch.object(p, "_build_3d_artifacts", side_effect=AssertionError("no geometry generation")), \
             patch.object(p, "run_remote", side_effect=AssertionError("no network")), \
             patch.object(p, "require_transport", side_effect=AssertionError("no login")):
            root, manifest, state = self.prepare()
            with redirect_stdout(io.StringIO()):
                redox.submit(self.args, self.config)
                redox.refresh(self.args, self.config)
        self.assertEqual(manifest["tasks"], [])
        self.assertEqual(state["jobs"], {})
        self.assertFalse(list(root.rglob("*.gjf")))
        self.assertFalse(list(root.rglob("*.lsf")))
        data = redox._read(root / "results.json")["comparison"][0]
        self.assertTrue(data["complete"])
        self.assertEqual(data["orbital_source"], str(source.resolve()))
        self.assertAlmostEqual(data["HOMO_eV"], -0.2 * p.HARTREE_TO_EV)
        self.assertAlmostEqual(data["LUMO_eV"], -0.05 * p.HARTREE_TO_EV)
        self.assertAlmostEqual(data["HOMO_LUMO_gap_eV"], 0.15 * p.HARTREE_TO_EV)
        self.assertAlmostEqual(data["minus_HOMO_eV"], 0.2 * p.HARTREE_TO_EV)
        self.assertIsNone(data["IP_electronic_eV"])
        self.assertEqual(data["incremental_lsf_seconds"], 0)
        self.assertEqual(data["total_lsf_seconds"], 0)
        source.unlink()
        self.assertTrue(redox.summarize(self.config, self.args.batch_id)["comparison"][0]["complete"])

    def test_orbital_only_refuses_missing_failed_and_wrong_charge_outputs(self):
        self.args.routes = ["orbital"]
        self.orbital_output(self.root / "neutral", "sp.out", error=True)
        self.args.orbital_output = ["neutral=" + str(self.root / "neutral" / "sp.out")]
        self.orbital_output(self.root / "neutral", "s0.out", charge=1)
        (self.root / "neutral" / "opt.out").write_text("Job <123> Normal termination of Gaussian")
        with self.assertRaisesRegex(p.PipelineError, "HOMO/LUMO"):
            self.prepare()
        root = redox.batch_root(self.config, self.args.batch_id)
        self.assertFalse(list(root.rglob("*.gjf")))

    def test_orbital_default_calculates_s0_even_when_old_outputs_exist(self):
        self.args.routes = ["orbital"]
        self.orbital_output(self.root / "neutral")
        with patch.object(p, "run_remote", side_effect=AssertionError("generation is local")):
            root, manifest, _ = self.prepare()
        self.assertEqual(manifest["orbital_sources"], {})
        self.assertEqual(len(manifest["tasks"]), 1)
        task = manifest["tasks"][0]
        self.assertEqual(task["state"], "reference")
        text = (root / task["directory"] / (task["stem"] + ".gjf")).read_text(encoding="utf-8")
        self.assertIn("Opt=", text)
        self.assertRegex(text, r"SP\s+Geom=AllCheck")
        self.assertNotIn("Freq", text)
        self.assertNotIn("TD=", text)
        self.assertEqual(task["expected_terminations"], 2)
        self.assertFalse(redox._read(root / "results.json")["comparison"][0]["complete"])
        output = self.orbital_output(root / task["directory"], task["stem"] + ".out")
        output.write_text(output.read_text() + " Optimization completed.\n Normal termination of Gaussian\n")
        state = redox._read(root / "state.json")
        state["jobs"][task["key"]] = {"job_id": "101", "status": "DONE"}
        p.write_json_atomic(root / "state.json", state)
        (root / task["directory"] / "101.out").write_text("Started at Mon Nov 09 10:00:00 2026.\nTerminated at Mon Nov 09 10:01:00 2026.\n")
        row = redox.summarize(self.config, self.args.batch_id)["comparison"][0]
        self.assertTrue(row["complete"])
        self.assertFalse(row["orbital_output_reused"])
        self.assertEqual(row["total_lsf_seconds"], 60)

    def test_orbital_partial_overrides_calculate_remaining_molecules(self):
        self.args.routes = ["orbital"]
        self.args.ids = ["neutral", "cation"]
        source = self.orbital_output(self.root / "neutral")
        self.args.orbital_output = ["neutral=" + str(source)]
        root, manifest, _ = self.prepare()
        self.assertEqual([task["molecule_id"] for task in manifest["tasks"]], ["cation"])
        self.assertEqual(list(manifest["orbital_sources"]), ["neutral"])
        rows = {row["molecule_id"]: row for row in redox._read(root / "results.json")["comparison"]}
        self.assertTrue(rows["neutral"]["complete"])
        self.assertFalse(rows["cation"]["complete"])

    def test_bad_explicit_output_never_falls_back_to_other_existing_file(self):
        self.args.routes = ["orbital"]
        self.orbital_output(self.root / "neutral")
        self.args.orbital_output = ["neutral=" + str(self.root / "missing.out")]
        with self.assertRaisesRegex(p.PipelineError, "不存在"):
            self.prepare()

    def test_duplicate_output_mapping_is_rejected_before_batch_creation(self):
        self.args.orbital_output = ["neutral=a.out", "neutral=b.out"]
        with self.assertRaises(p.PipelineError):
            self.prepare()
        self.assertFalse(redox.batch_root(self.config, self.args.batch_id).exists())

    def test_mixed_routes_orbital_baseline_uses_reference_without_adding_jobs(self):
        root, manifest, _ = self.prepare()
        self.assertEqual(len(manifest["tasks"]), 8)
        ref = manifest["tasks"][0]
        path = self.orbital_output(root / ref["directory"], ref["stem"] + ".out")
        path.write_text(path.read_text() + "Optimization completed.\nNormal termination of Gaussian\n")
        row = next(row for row in redox.summarize(self.config, self.args.batch_id)["comparison"] if row["route"] == "orbital")
        self.assertTrue(row["complete"])
        self.assertEqual(row["incremental_lsf_seconds"], 0)
        self.assertIsNone(row["total_lsf_seconds"])

    def test_remote_orbital_transfer_failure_stops_without_candidate_retry(self):
        self.args.routes = ["orbital"]
        remote = "/fake/runs/batches/old_batch/neutral/sp.out"
        self.args.orbital_output = ["neutral=" + remote]
        self.args.orbital_output_remote = True
        failure = cluster_access.CommandResult(cluster_access.CONNECTION_PAUSED_EXIT, "", "SSH session interrupted", [])
        with patch.object(p, "selected_remote_root", return_value="/fake/runs/batches/old_batch"), \
             patch.object(p, "run_remote", return_value=response(remote)) as command, \
             patch.object(cluster_access, "download_file", return_value=failure) as download:
            with self.assertRaisesRegex(p.PipelineError, "SSH session interrupted"):
                self.prepare()
        command.assert_not_called()
        download.assert_called_once()

    def test_remote_orbital_failure_stops_before_next_molecule(self):
        self.args.routes = ["orbital"]
        self.args.ids = ["neutral", "cation"]
        self.args.orbital_output = ["neutral=/neutral.out", "cation=/cation.out"]
        self.args.orbital_output_remote = True
        failure = cluster_access.CommandResult(cluster_access.CONNECTION_PAUSED_EXIT, "", "SSH banner failure", [])
        with patch.object(p, "run_remote") as command, \
             patch.object(cluster_access, "download_file", return_value=failure) as download:
            with self.assertRaises(p.PipelineError):
                self.prepare()
        command.assert_not_called()
        download.assert_called_once()

    def test_charged_reference_uses_relative_charge_not_absolute_plus_minus_one(self):
        self.args.ids = ["cation"]
        root, manifest, _ = self.prepare()
        for task in manifest["tasks"]:
            expected = {"reference": 1, "reference_frequency": 1, "oxidized": 2, "reduced": 0}[task["state"]]
            self.assertEqual(task["charge"], expected)

    def test_input_reuse_skips_reference_optimization_and_separates_frequency(self):
        record = {"id": "M", "charge": 0, "multiplicity": 1}
        text, expected = redox.render_input(record, "1\nM\nHe 0 0 0\n", self.config, "reference", "reference", "M_reference", "M_reference", "local")
        self.assertNotIn("Opt=", text)
        self.assertNotIn("Freq", text)
        self.assertIn("M062X/def2TZVP", text)
        self.assertEqual(expected, 1)
        text, expected = redox.render_input(record, "", self.config, "reference_frequency", "reference_frequency", "M_reference_frequency", "M_reference", "local")
        self.assertIn("Freq Geom=Check", text)
        self.assertIn("%oldchk=../reference/M_reference.chk", text)
        self.assertEqual(expected, 1)

    def test_submission_dependencies_and_resume_without_duplicates(self):
        root, manifest, _ = self.prepare()
        commands = []
        counter = [100]
        def remote(_config, command, timeout=60):
            commands.append(command)
            if "bsub" in command:
                counter[0] += 1
                return response(f"Job <{counter[0]}> is submitted to queue <short>.\n")
            return response()
        with patch.object(p, "resolved_remote_root", return_value="/fake/runs"), patch.object(p, "run_remote", side_effect=remote), patch.object(cluster_access, "upload_file", return_value=response()), redirect_stdout(io.StringIO()):
            redox.submit(self.args, self.config)
            redox.submit(self.args, self.config)
        submissions = [command for command in commands if "bsub" in command]
        self.assertEqual(len(submissions), 8)
        self.assertNotIn("bsub -w", submissions[0])
        self.assertTrue(all("bsub -w 'done(101)'" in command for command in submissions[1:]))
        self.assertEqual(len(redox._read(root / "state.json")["jobs"]), 8)

    def test_partial_submission_is_persisted_and_modified_input_refused(self):
        root, manifest, _ = self.prepare()
        calls = [0]
        def remote(_config, command, timeout=60):
            if "bsub" in command:
                calls[0] += 1
                return response("Job <111> is submitted") if calls[0] == 1 else response("scheduler down", 1)
            return response()
        with patch.object(p, "resolved_remote_root", return_value="/fake/runs"), patch.object(p, "run_remote", side_effect=remote), patch.object(cluster_access, "upload_file", return_value=response()), redirect_stdout(io.StringIO()), self.assertRaises(p.PipelineError):
            redox.submit(self.args, self.config)
        self.assertEqual(len(redox._read(root / "state.json")["jobs"]), 1)
        task = manifest["tasks"][1]
        path = root / task["directory"] / (task["stem"] + ".gjf")
        path.write_text("modified", encoding="utf-8")
        with patch.object(p, "resolved_remote_root", return_value="/fake/runs"), self.assertRaises(p.PipelineError):
            redox.submit(self.args, self.config)

    def fake_outputs(self, root, manifest):
        state = redox._read(root / "state.json")
        for index, task in enumerate(manifest["tasks"], 100):
            directory = root / task["directory"]
            energy = {"reference": -100, "reference_frequency": -99, "oxidized": -99.8, "reduced": -100.1}[task["state"]]
            text = f" # M062X/def2TZVP SP\n --------\n SCF Done: E(RM062X) = {energy:.9f} A.U.\n"
            if task["state"] == "reference" or task["route"] in {"relaxed", "free_energy"}:
                text += " Optimization completed.\n"
            if task["route"] in {"reference_frequency", "free_energy"}:
                correction = {"reference_frequency": 0.01, "oxidized": 0.02, "reduced": 0.03}[task["state"]]
                text += f" Thermal correction to Gibbs Free Energy= {correction}\n Frequencies -- 10.0 20.0 30.0\n"
            text += " Normal termination of Gaussian\n" * task["expected_terminations"]
            (directory / (task["stem"] + ".out")).write_text(text, encoding="utf-8")
            state["jobs"][task["key"]] = {"job_id": str(index), "status": "DONE"}
            (directory / f"{index}.out").write_text("Started at Mon Nov 09 10:00:00 2026.\nTerminated at Mon Nov 09 10:01:00 2026.\n", encoding="utf-8")
        p.write_json_atomic(root / "state.json", state)

    def test_energy_signs_composite_thermal_corrections_and_route_cost(self):
        root, manifest, _ = self.prepare()
        self.fake_outputs(root, manifest)
        result = redox.summarize(self.config, self.args.batch_id)
        rows = {row["route"]: row for row in result["comparison"]}
        self.assertAlmostEqual(rows["vertical"]["IP_electronic_eV"], 0.2 * p.HARTREE_TO_EV)
        self.assertAlmostEqual(rows["vertical"]["EA_electronic_eV"], 0.1 * p.HARTREE_TO_EV)
        self.assertAlmostEqual(rows["free_energy"]["oxidation_delta_G_eV"], 0.21 * p.HARTREE_TO_EV)
        self.assertAlmostEqual(rows["free_energy"]["electron_attachment_minus_delta_G_eV"], 0.08 * p.HARTREE_TO_EV)
        self.assertEqual(rows["vertical"]["total_lsf_seconds"], 180)
        self.assertEqual(rows["free_energy"]["total_lsf_seconds"], 240)
        self.assertEqual(rows["free_energy"]["cost_ratio_to_vertical"], 4 / 3)
        self.assertIsNone(rows["relaxed"]["oxidation_delta_G_eV"])

    def test_selected_molecule_brief_report_includes_route_results_step_times_and_methods(self):
        data = {
            "batch_id": "brief_test",
            "comparison": [
                {"molecule_id": "D1", "route": "vertical", "IP_electronic_eV": 1.23456,
                 "EA_electronic_eV": 2.34567, "total_run_time": "2h 0m 0s"},
                {"molecule_id": "D1", "route": "relaxed", "IP_electronic_eV": None,
                 "EA_electronic_eV": 2.5, "total_run_time": None},
            ],
            "tasks": [
                {"molecule_id": "D1", "route": "reference", "state": "reference", "lsf_run_time": "1h 0m 0s"},
                {"molecule_id": "D1", "route": "vertical", "state": "oxidized", "lsf_run_time": "20m 0s"},
                {"molecule_id": "D1", "route": "vertical", "state": "reduced", "lsf_run_time": "30m 0s"},
            ],
        }
        manifest = {
            "batch_id": "brief_test", "routes": ["vertical", "relaxed"],
            "config": {"quantum_chemistry": {
                "optimization_method": "B3LYP", "optimization_basis": "def2SVP",
                "single_point_method": "CAM-B3LYP", "single_point_basis": "def2TZVPP",
            }, "resources": {"cores": 40, "memory": "150GB"}},
        }
        report = redox.build_brief_report(data, manifest, ["D1"])
        self.assertIn("分子 ID：D1", report)
        self.assertIn("垂直路线\t1.2346\t2.3457\t2h 0m 0s", report)
        self.assertIn("带电态弛豫路线\t\t2.5000\t", report)
        self.assertIn("共享中性参考态优化+单点：1h 0m 0s", report)
        self.assertIn("垂直路线 氧化态单点：20m 0s", report)
        self.assertIn("垂直路线 还原态单点：30m 0s", report)
        self.assertIn("高精度单点：CAM-B3LYP/def2TZVPP", report)
        self.assertTrue(report.rstrip().endswith("注：轨道路线为 −HOMO/−LUMO 趋势代理；其余路线为对应能量差，未做参比电极换算。"))
        self.assertNotIn("分子 ID：D2", report)

    def test_missing_timing_is_blank_and_imaginary_modes_block_free_energy(self):
        root, manifest, _ = self.prepare()
        self.fake_outputs(root, manifest)
        task = next(task for task in manifest["tasks"] if task["route"] == "free_energy")
        output = root / task["directory"] / (task["stem"] + ".out")
        output.write_text(output.read_text().replace("10.0 20.0", "-10.0 20.0"))
        (root / manifest["tasks"][0]["directory"] / "100.out").unlink()
        rows = redox.summarize(self.config, self.args.batch_id)["comparison"]
        self.assertTrue(all(row["total_lsf_seconds"] is None for row in rows))
        self.assertIsNone(next(row for row in rows if row["route"] == "free_energy")["oxidation_delta_G_eV"])

    def test_incomplete_link1_or_error_does_not_produce_energy(self):
        root, manifest, _ = self.prepare()
        task = manifest["tasks"][0]
        path = root / task["directory"] / "incomplete.out"
        path.write_text("SCF Done: E(RB3LYP) = -100.0\nOptimization completed.\nNormal termination of Gaussian\n")
        self.assertIsNone(redox.parse_task(path, task)["energy_hartree"])
        path.write_text(path.read_text() + "Normal termination of Gaussian\nError termination\n")
        self.assertFalse(redox.parse_task(path, task)["gaussian_complete"])

    def test_mismatched_solvents_are_allowed_and_reported_as_composite_protocol(self):
        self.config["quantum_chemistry"]["single_point_solvent"] = "acetonitrile"
        root, manifest, _ = self.prepare()
        self.assertTrue(root.is_dir())
        self.assertFalse(manifest["optimization_single_point_solvent_same"])
        self.assertNotEqual(manifest["optimization_scrf"], manifest["single_point_scrf"])
        self.assertTrue(manifest["solvent_protocol_note"])
        row = redox.summarize(self.config, self.args.batch_id)["comparison"][0]
        self.assertFalse(row["optimization_single_point_solvent_same"])
        self.assertEqual(row["optimization_scrf"], manifest["optimization_scrf"])
        self.assertEqual(row["single_point_scrf"], manifest["single_point_scrf"])
    def test_refresh_matches_scheduler_logs_and_collects_atomically(self):
        root, manifest, state = self.prepare()
        task = manifest["tasks"][0]
        state.update(remote_root="/fake/runs/redox_experiments/experiment_01", target={key: self.config["remote"].get(key, "") for key in ("host", "user", "port")})
        state["jobs"][task["key"]] = {"job_id": "121", "status": "SUBMITTED", "remote_dir": state["remote_root"] + "/" + task["directory"]}
        p.write_json_atomic(root / "state.json", state)
        def download(_config, remote, local):
            local = Path(local)
            if remote.endswith("/121.out"):
                local.write_text("Started at Mon Nov 09 10:00:00 2026.\nTerminated at Mon Nov 09 10:01:00 2026.\n")
            elif remote.endswith(task["stem"] + ".out"):
                local.write_text(" SCF Done: E(RB3LYP) = -100.0\n Optimization completed.\n" + " Normal termination of Gaussian\n" * task["expected_terminations"])
            else:
                local.write_text("")
            return response()
        with patch.object(p, "resolved_remote_root", return_value="/fake/runs"), patch.object(p, "run_remote", return_value=response("121 DONE\n")), patch.object(cluster_access, "download_file", side_effect=download), redirect_stdout(io.StringIO()):
            redox.refresh(self.args, self.config)
        data = redox._read(root / "results.json")
        self.assertEqual(data["tasks"][0]["status"], "DONE")
        self.assertEqual(data["tasks"][0]["lsf_run_seconds"], 60)
        self.assertFalse(list(root.rglob("*.download")))
        self.assertIsNone(data["comparison"][0]["IP_electronic_eV"])

    def test_resume_rejects_another_cluster(self):
        root, _, state = self.prepare()
        state.update(remote_root="/different/directory", target={})
        p.write_json_atomic(root / "state.json", state)
        with patch.object(p, "resolved_remote_root", return_value="/fake/runs"), self.assertRaises(p.PipelineError):
            redox.submit(self.args, self.config)

    def test_refresh_connection_failure_stops_after_first_transfer(self):
        root, manifest, state = self.prepare()
        task = manifest["tasks"][0]
        state.update(remote_root="/fake/runs/redox_experiments/experiment_01", target={key: self.config["remote"].get(key, "") for key in ("host", "user", "port")})
        state["jobs"][task["key"]] = {"job_id": "121", "status": "SUBMITTED", "remote_dir": state["remote_root"] + "/" + task["directory"]}
        p.write_json_atomic(root / "state.json", state)
        failure = cluster_access.CommandResult(cluster_access.CONNECTION_PAUSED_EXIT, "", "SSH session interrupted", [])
        with patch.object(p, "resolved_remote_root", return_value="/fake/runs"), patch.object(p, "run_remote", return_value=response("121 DONE\n")), patch.object(cluster_access, "download_file", return_value=failure) as download:
            with self.assertRaisesRegex(p.PipelineError, "SSH session interrupted"):
                redox.refresh(self.args, self.config)
        download.assert_called_once()
        saved = redox._read(root / "state.json")["jobs"][task["key"]]
        self.assertFalse(saved["collected"])
        self.assertEqual(saved["job_id"], "121")
        self.assertTrue(saved["collection_missing"])


if __name__ == "__main__":
    unittest.main()
