"""Local regression checks. All SSH/LSF operations here are simulated."""

from __future__ import annotations

import argparse
import csv
import io
import json
import math
import re
import sys
import subprocess
import tarfile
import tempfile
import threading
import time
import unittest
import shutil
from datetime import datetime, timedelta
from contextlib import nullcontext, redirect_stdout
from pathlib import Path
from unittest.mock import patch

APP = Path(__file__).resolve().parents[1]
PT5_CSV = APP / "pt_first_batch_inputs" / "molecules_pt_save.csv"
sys.path.insert(0, str(APP))
import pipeline as p
import cluster_access
import dft_gui


GAUSSIAN_OUTPUT = """ SCF Done:  E(RB3LYP) = -100.000000 A.U.
 Alpha  occ. eigenvalues -- -0.80000 -0.30000
 Alpha virt. eigenvalues --  0.10000  0.20000
 Frequencies -- -12.5000 20.0000 31.0000
 Normal termination of Gaussian
 SCF Done:  E(RM062X) = -101.000000 A.U.
 Alpha  occ. eigenvalues -- -0.90000 -0.25000
 Alpha virt. eigenvalues -- -0.05000  0.20000
 Normal termination of Gaussian
 SCF Done:  E(RM062X) = -101.000001 A.U.
 Excited State   1:      Triplet-A      1.2500 eV  991.87 nm  f=0.0000
 Excited State   2:      Triplet-A      2.7000 eV  459.20 nm  f=0.0000
 Normal termination of Gaussian
"""


def result(stdout="", stderr="", code=0):
    return cluster_access.CommandResult(code, stdout, stderr, [])


def multiwfn_metrics(delta=1.82, sr=0.61):
    return {
        "hole_integral": 1.000343, "electron_integral": 0.999793,
        "Sr": sr, "hole_electron_overlap": sr, "D_angstrom": 0.522,
        "H_angstrom": 1.938, "t_angstrom": -0.998,
        "delta_sigma_angstrom": 0.072, "ghost_hunter_eV": -18.831,
        "delta_r_angstrom": delta, "lambda_index": 0.422254,
    }


def multiwfn_root_result(metrics=None, elapsed=0.01):
    values = metrics or multiwfn_metrics()
    return ({state: values for state in range(1, 21)}, elapsed)


class WorkflowTests(unittest.TestCase):
    def setUp(self):
        self.temporary = tempfile.TemporaryDirectory(prefix="dft_workflow_test_")
        self.addCleanup(self.temporary.cleanup)
        self.root = Path(self.temporary.name)
        self.config = p.load_config(APP / "config.example.json")
        self.config["multiwfn"]["run_on_cluster"] = False
        self.config["_work_root"] = self.root
        self.config["work_root"] = str(self.root)
        self.config["remote"].update(host="simulated-cluster", root="/simulated/dft", auth_method="password")

    def test_result_scan_command_is_limited_to_selected_batches_and_types(self):
        command = dft_gui.result_scan_command("/remote/work", ["run_01", "batch with space"], [".out", ".fchk"])
        self.assertIn("/remote/work/batches/run_01", command)
        self.assertIn("'/remote/work/batches/batch with space'", command)
        self.assertIn("-iname '*.out'", command)
        self.assertIn("-iname '*.fchk'", command)
        self.assertNotIn("*.err", command)
        self.assertNotIn("/remote/work -type", command)
        with self.assertRaises(ValueError):
            dft_gui.result_scan_command("/remote/work", [], [".out"])
        with self.assertRaises(ValueError):
            dft_gui.result_scan_command("/remote/work", ["run_01"], [".log"])

    def make_state(self, batch="test_batch", statuses=None):
        statuses = statuses or {"PT-5": "DONE"}
        state = {"molecules": {}, "jobs": {}, "remote_root": "/simulated/dft/batches/" + batch}
        directory = p.batch_directory(self.config, batch)
        for index, (molecule, status) in enumerate(statuses.items(), 1001):
            manifest = {"id": molecule, "source_id": molecule, "smiles": "C", "formula": "CH4",
                        "charge": 0, "multiplicity": 1, "calculation_settings": self.config["quantum_chemistry"]}
            local = directory / molecule
            local.mkdir(parents=True, exist_ok=True)
            (local / "manifest.json").write_text(json.dumps(manifest), encoding="utf-8")
            (local / "s0.gjf").write_text("input\n", encoding="utf-8")
            (local / "s0.lsf").write_text("#!/bin/bash\n", encoding="utf-8")
            state["molecules"][molecule] = {"smiles": "C", "directory": str(local)}
            state["jobs"][molecule] = {"s0": {
                "job_id": str(index), "last_status": status,
                "remote_dir": state["remote_root"] + "/" + molecule,
            }}
        p.write_state(directory / ".pipeline_state.json", state)
        return directory

    def test_benchmark_same_coordinates_resources_and_basis(self):
        record = next(row for row in p.read_molecules(PT5_CSV) if row["id"] == "PT-5")
        source = self.root / "PT-5"
        source.mkdir()
        for name in ("initial.xyz", "manifest.json"):
            (source / name).write_bytes((APP / "runs" / "PT-5" / name).read_bytes())
        args = argparse.Namespace(csv=PT5_CSV, molecule_id="PT-5", methods=["B3LYP", "PBE0", "M062X", "CAM-B3LYP"], basis="def2TZVP", dispersion="GD3", nstates=6)
        with redirect_stdout(io.StringIO()):
            p.prepare_benchmark(args, self.config)
        common_coordinates = (source / "initial.xyz").read_text(encoding="utf-8").splitlines()[2:]
        for method in args.methods:
            folder = self.root / "benchmarks" / "PT-5" / method
            gjf = (folder / "benchmark.gjf").read_text(encoding="utf-8")
            self.assertEqual(gjf.count("--Link1--"), 2)
            self.assertEqual(gjf.count("/def2TZVP"), 4)  # 3 routes + the initial title
            self.assertEqual(gjf.count("%nprocshared=40"), 3)
            self.assertEqual(gjf.count("%mem=150GB"), 3)
            self.assertEqual(gjf.count("em=gd3"), 3)
            td_keyword = "TDA" if self.config["quantum_chemistry"].get("td_approximation") == "TDA" else "TD"
            self.assertIn(f"{td_keyword}=(Triplets,NStates=6)", gjf)
            self.assertIn("IOp(9/40=4)", gjf)
            self.assertNotIn("TDA=(" if td_keyword == "TD" else "TD=(", gjf)
            self.assertIn("\n".join(common_coordinates), gjf)
            if method == "B3LYP":
                self.assertIn("em=gd3bj", gjf.split("--Link1--", maxsplit=1)[0])
            self.assertNotIn("T1 geometry", gjf)
            for link in gjf.split("--Link1--")[1:]:
                self.assertEqual(len(link.strip().split("\n\n")), 1, "Geom=AllCheck must not be followed by title/charge/coordinates")
            expected_lsf = p.CUSTOM_LSF_TEMPLATE.read_bytes().decode("utf-8")
            expected_lsf = expected_lsf.replace(
                "#BSUB -J azide-COOMet2-T", f"#BSUB -J PT-5_{method}_benchmark"
            ).replace("INPUTFILE=azide-COOMet2-T.gjf", "INPUTFILE=benchmark.gjf")
            benchmark_lsf = (folder / "benchmark.lsf").read_text(encoding="utf-8")
            self.assertTrue(benchmark_lsf.startswith(expected_lsf.split("INPUTFILE=", 1)[0]))
            self.assertIn("formchk \"$CHK\" \"$FCHK\"", benchmark_lsf)
            self.assertLess(benchmark_lsf.index("g16 < $INPUTFILE"), benchmark_lsf.index('formchk "$CHK"'))
        self.assertIn("PBE1PBE/def2TZVP", (self.root / "benchmarks/PT-5/PBE0/benchmark.gjf").read_text())
        with self.assertRaises(p.PipelineError):
            p.render_benchmark_gjf(record, "1\nref\nH 0 0 0\n", self.config, "M062X", "def2TZVP", "GD3BJ", 6)

    def test_benchmark_reuses_remote_completed_optimized_geometry(self):
        from rdkit import Chem

        record = next(row for row in p.read_molecules(PT5_CSV) if row["id"] == "PT-5")
        source = self.root / "PT-5"
        source.mkdir()
        for name in ("initial.xyz", "initial.sdf", "manifest.json"):
            (source / name).write_bytes((APP / "runs" / "PT-5" / name).read_bytes())
        molecule = Chem.SDMolSupplier(str(source / "initial.sdf"), removeHs=False)[0]
        atoms = [atom.GetAtomicNum() for atom in molecule.GetAtoms()]
        rows = [
            f"{index} {atomic_number} 0 {index * 0.01:.6f} 0.100000 -0.200000"
            for index, atomic_number in enumerate(atoms, start=1)
        ]
        gaussian_out = "\n".join([
            "Standard orientation:",
            " ---------------------------------------------------------------------",
            " Center     Atomic      Atomic             Coordinates (Angstroms)",
            " Number     Number       Type             X           Y           Z",
            " ---------------------------------------------------------------------",
            *rows,
            " ---------------------------------------------------------------------",
            "Optimization completed.",
            "Normal termination of Gaussian",
        ]) + "\n"
        remote_path = "/simulated/dft/PT-5/opt.out"
        args = argparse.Namespace(
            csv=APP / "molecules.csv",
            molecule_id="PT-5",
            methods=["B3LYP"],
            basis="def2TZVP",
            dispersion="GD3",
            nstates=6,
            use_remote_optimized_geometry=True,
            batch_id=None,
        )

        def download(_config, remote, local):
            self.assertEqual(remote, remote_path)
            local.write_text(gaussian_out, encoding="utf-8")
            return result()

        with patch.object(p, "require_transport"), patch.object(
            p, "run_remote", return_value=result(remote_path + "\n")
        ) as run_remote, patch.object(cluster_access, "download_file", side_effect=download):
            with redirect_stdout(io.StringIO()):
                p.prepare_benchmark(args, self.config)

        self.assertIn("opt.out", run_remote.call_args.args[1])
        folder = self.root / "benchmarks" / "PT-5"
        self.assertTrue((folder / "remote_geometry_source.out").is_file())
        self.assertIn("0.0100000000", (folder / "reference.xyz").read_text(encoding="utf-8"))
        gjf = (folder / "B3LYP" / "benchmark.gjf").read_text(encoding="utf-8")
        self.assertEqual(gjf.count("--Link1--"), 1)
        self.assertNotIn("Opt=", gjf)
        self.assertNotIn("Freq", gjf)
        self.assertIn("SP on reused optimized geometry", gjf)
        self.assertIn("em=gd3", gjf.split("--Link1--", maxsplit=1)[0])
        manifest = json.loads((folder / "B3LYP" / "manifest.json").read_text(encoding="utf-8"))
        self.assertTrue(manifest["optimization_skipped"])
        self.assertEqual(manifest["reference_geometry_source"], remote_path)
        incomplete = self.root / "incomplete.out"
        incomplete.write_text(gaussian_out.replace("Optimization completed.\n", ""), encoding="utf-8")
        with self.assertRaises(p.PipelineError):
            p.parse_gaussian_optimized_geometry(incomplete)

    def test_rdkit_preparation_creates_gaussian_and_lsf_inputs(self):
        args = argparse.Namespace(csv=PT5_CSV, ids=["PT-5"], limit=None, batch_id="prepare_test")
        with redirect_stdout(io.StringIO()):
            p.prepare(args, self.config)
        molecule_dir = p.batch_directory(self.config, "prepare_test") / "PT-5"
        opt_gjf = (molecule_dir / "s0_opt.gjf").read_text(encoding="utf-8")
        sp_gjf = (molecule_dir / "s0_sp.gjf").read_text(encoding="utf-8")
        td_gjf = (molecule_dir / "td.gjf").read_text(encoding="utf-8")
        lsf = (molecule_dir / "s0_opt.lsf").read_text(encoding="utf-8")
        self.assertTrue((molecule_dir / "initial.xyz").is_file())
        for stage in p.FREE_ENERGY_STAGES:
            self.assertTrue((molecule_dir / f"{stage}.gjf").is_file())
            self.assertTrue((molecule_dir / f"{stage}.lsf").is_file())
        self.assertIn("Opt=(CalcFC,Cartesian)", opt_gjf)
        self.assertIn("Freq", opt_gjf)
        self.assertIn("em=gd3bj", opt_gjf)
        self.assertIn("M062X/def2TZVP", sp_gjf)
        td_keyword = "TDA" if self.config["quantum_chemistry"].get("td_approximation") == "TDA" else "TD"
        self.assertIn(f"{td_keyword}=(Triplets,NStates=6)", td_gjf)
        self.assertIn("IOp(9/40=4)", td_gjf)
        expected_lsf = p.CUSTOM_LSF_TEMPLATE.read_bytes().decode("utf-8")
        expected_lsf = expected_lsf.replace(
            "#BSUB -J azide-COOMet2-T", "#BSUB -J PT-5_s0_opt"
        ).replace("INPUTFILE=azide-COOMet2-T.gjf", "INPUTFILE=s0_opt.gjf")
        self.assertTrue(lsf.startswith(expected_lsf.split("INPUTFILE=", 1)[0]))
        self.assertNotIn("set -e", lsf)
        self.assertIn('SCR="/tmp/$USER/$LSB_JOBID"', lsf)
        self.assertIn('formchk "$CHK" "$FCHK" || exit 1', lsf)
        self.assertLess(lsf.index("g16 < $INPUTFILE"), lsf.index('formchk "$CHK" "$FCHK"'))
        self.assertNotIn("formchk s0.chk s0.fchk", lsf)
        self.assertNotIn("t1.gjf", lsf)

        manifest = json.loads((molecule_dir / "manifest.json").read_text(encoding="utf-8"))
        self.assertEqual(manifest["structure_format"], p.STRUCTURE_FORMAT)
        atom_count = int((molecule_dir / "initial.xyz").read_text(encoding="utf-8").splitlines()[0])
        connectivity = manifest["gaussian_connectivity"].splitlines()
        self.assertEqual(len(connectivity), atom_count)
        self.assertEqual([int(line.split()[0]) for line in connectivity], list(range(1, atom_count + 1)))
        self.assertNotIn("1.5", manifest["gaussian_connectivity"])

        from rdkit import Chem
        sdf = Chem.SDMolSupplier(str(molecule_dir / "initial.sdf"), removeHs=False)[0]
        expected = Chem.MolFromSmiles(next(row["smiles"] for row in p.read_molecules(PT5_CSV) if row["id"] == "PT-5"))
        self.assertEqual(
            Chem.MolToSmiles(Chem.RemoveHs(sdf), isomericSmiles=True),
            Chem.MolToSmiles(expected, isomericSmiles=True),
        )

        sdf_bonds = {
            tuple(sorted((bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()))): bond.GetBondTypeAsDouble()
            for bond in sdf.GetBonds()
        }
        connectivity_bonds = {}
        for line in connectivity:
            fields = line.split()
            atom_index = int(fields[0]) - 1
            for index in range(1, len(fields), 2):
                neighbor = int(fields[index]) - 1
                key = tuple(sorted((atom_index, neighbor)))
                self.assertNotIn(key, connectivity_bonds)
                connectivity_bonds[key] = float(fields[index + 1])
        self.assertEqual(set(connectivity_bonds), set(sdf_bonds))
        for bond, order in sdf_bonds.items():
            if order != 1.5:
                self.assertEqual(connectivity_bonds[bond], order)
        self.assertEqual(self._edot_alpha_vinyl_counts(expected), [1, 2])

    def test_stage_specific_solvent_and_dispersion_routes(self):
        record = next(row for row in p.read_molecules(PT5_CSV) if row["id"] == "PT-5")
        source = APP / "runs" / "PT-5"
        xyz = (source / "initial.xyz").read_text(encoding="utf-8")
        manifest = json.loads((source / "manifest.json").read_text(encoding="utf-8"))
        qc = self.config["quantum_chemistry"]
        qc.update({
            "optimization_solvent_model": "SMD",
            "optimization_solvent": "ethanol",
            "optimization_dispersion": "GD3BJ",
            "single_point_solvent_model": "CPCM",
            "single_point_solvent": "methanol",
            "single_point_dispersion": "GD3",
            "td_solvent_model": "PCM",
            "td_solvent": "acetonitrile",
            "td_dispersion": None,
        })

        combined = p.render_s0_gjf(record, xyz, self.config, manifest["gaussian_connectivity"])
        opt, sp, td = combined.split("--Link1--")
        self.assertIn("SCRF=(SMD,Solvent=ethanol)", opt)
        self.assertIn("em=gd3bj", opt)
        self.assertIn("SCRF=(CPCM,Solvent=methanol)", sp)
        self.assertIn("em=gd3", sp)
        self.assertIn("SCRF=(PCM,Solvent=acetonitrile)", td)
        self.assertNotIn(" em=", td.lower())

        independent = {
            stage: p.render_step_gjf(stage, record, xyz, self.config, manifest["gaussian_connectivity"])
            for stage in ("opt", "sp", "td")
        }
        self.assertIn("SCRF=(SMD,Solvent=ethanol)", independent["opt"])
        self.assertIn("SCRF=(CPCM,Solvent=methanol)", independent["sp"])
        self.assertIn("SCRF=(PCM,Solvent=acetonitrile)", independent["td"])
        self.assertNotIn(" em=", independent["td"].lower())

        legacy_qc = dict(qc)
        for prefix in ("optimization_", "single_point_", "td_"):
            for field in ("solvent_model", "solvent", "dispersion"):
                legacy_qc.pop(prefix + field, None)
        legacy_qc.update({"solvent_model": "IEFPCM", "solvent": "water", "dispersion": "GD3"})
        legacy_opt = p.stage_quantum_chemistry(legacy_qc, "optimization", "B3LYP")
        legacy_sp = p.stage_quantum_chemistry(legacy_qc, "single_point", "M062X")
        self.assertEqual(legacy_opt["dispersion"], "GD3BJ")
        self.assertEqual(legacy_sp["solvent_model"], "IEFPCM")
        self.assertEqual(legacy_sp["solvent"], "water")
        self.assertEqual(legacy_sp["dispersion"], "GD3")

    def test_three_state_free_energy_inputs_follow_checkpoint_dependencies(self):
        record = {"id": "Dye", "charge": 0, "multiplicity": 1}
        xyz = "2\nDye\nC 0 0 0\nH 0 0 1\n"
        generated = {
            stage: p.render_stage_gjf(stage, record, xyz, self.config)
            for stage in p.FREE_ENERGY_STAGES
        }
        for stage in ("s0_opt", "ox_opt", "red_opt"):
            self.assertIn("Opt=(CalcFC", generated[stage])
            self.assertIn("Freq", generated[stage])
            self.assertIn("6-311G(d)", generated[stage])
        self.assertIn("0 1", generated["s0_opt"])
        self.assertIn("1 2", generated["ox_opt"])
        self.assertIn("-1 2", generated["red_opt"])
        self.assertIn("%oldchk=s0_opt.chk", generated["ox_opt"])
        self.assertIn("%oldchk=s0_opt.chk", generated["red_opt"])
        self.assertIn("Geom=Check", generated["ox_opt"])
        self.assertIn("Geom=Check", generated["red_opt"])
        self.assertNotIn("Geom=AllCheck", generated["ox_opt"])
        self.assertNotIn("Geom=AllCheck", generated["red_opt"])
        self.assertNotIn("Geom=Connectivity", generated["ox_opt"])
        self.assertNotIn("Geom=Connectivity", generated["red_opt"])
        self.assertIn("%oldchk=s0_opt.chk", generated["s0_sp"])
        self.assertIn("%oldchk=ox_opt.chk", generated["ox_sp"])
        self.assertIn("%oldchk=red_opt.chk", generated["red_sp"])
        self.assertIn("%oldchk=s0_opt.chk", generated["td"])
        self.assertIn("TD=(Triplets,NStates=6)", generated["td"])
        self.assertNotIn("%oldchk", generated["s0_opt"])
        self.assertIn('PARENT_CHK=$(awk', p.render_lsf("ox_opt", "Dye", self.config))
        self.assertIn('PARENT_CHK=$(awk', p.render_lsf("red_opt", "Dye", self.config))
        self.assertIn('formchk "$CHK" "$FCHK" || exit 1', p.render_lsf("ox_sp", "Dye", self.config))
        td_lsf = p.render_lsf("td", "Dye", self.config, dependency_job_id="1234")
        self.assertIn('#BSUB -w "done(1234)"', td_lsf)
        integrated = p.render_stage_gjf(p.FREE_ENERGY_INTEGRATED_STAGE, record, xyz, self.config)
        self.assertEqual(integrated.count("--Link1--"), 6)
        self.assertIn("%oldchk=s0_opt.chk", integrated.rsplit("--Link1--", 1)[-1])
        self.config["quantum_chemistry"]["redox_optimization_no_calcfc"] = True
        redox_inputs = {
            stage: p.render_stage_gjf(stage, record, xyz, self.config)
            for stage in ("s0_opt", "ox_opt", "red_opt")
        }
        self.assertIn("Opt=(CalcFC", redox_inputs["s0_opt"])
        self.assertNotIn("CalcFC", redox_inputs["ox_opt"])
        self.assertNotIn("CalcAll", redox_inputs["ox_opt"])
        self.assertNotIn("Recalc", redox_inputs["ox_opt"])
        self.assertNotIn("CalcFC", redox_inputs["red_opt"])

    def test_dependent_lsf_checks_parent_checkpoint_before_gaussian(self):
        rendered = p.render_lsf("s0_sp", "Dye", self.config)
        self.assertIn('PARENT_CHK=$(awk', rendered)
        self.assertIn('tolower($1) ~ /^%oldchk', rendered)
        self.assertIn('required parent checkpoint is missing', rendered)
        integrated = p.render_lsf(p.FREE_ENERGY_INTEGRATED_STAGE, "Dye", self.config)
        self.assertNotIn("PARENT_CHK=", integrated)

    def test_forced_stage_submission_archives_replaced_local_files(self):
        directory = self.make_state(batch="legacy_update")
        molecule = directory / "PT-5"
        for name in ("s0_opt.gjf", "s0_opt.lsf", "s0_opt.out", "s0_opt.chk", "s0_opt.fchk", "3210.out", "3210.err"):
            (molecule / name).write_text(name, encoding="utf-8")
        archive = p.archive_local_stage_files(directory, "PT-5", "s0_opt", "3210")
        self.assertIsNotNone(archive)
        self.assertTrue((archive / "s0_opt.gjf").is_file())
        self.assertTrue((archive / "3210.err").is_file())
        self.assertTrue((archive / "legacy_manifest.json").is_file())
        self.assertTrue((molecule / "s0_opt.gjf").is_file())

    def test_stage_refresh_rewrites_batch_input_with_current_settings(self):
        directory = self.make_state(batch="stage_refresh")
        molecule = directory / "PT-5"
        manifest = {
            "id": "PT-5", "charge": 0, "multiplicity": 1, "gaussian_connectivity": "1 2 1\n2 1 1",
        }
        (molecule / "manifest.json").write_text(json.dumps(manifest), encoding="utf-8")
        (molecule / "initial.xyz").write_text("2\nPT-5\nH 0 0 0\nH 0 0 0.74\n", encoding="utf-8")
        record = {"id": "PT-5", "charge": 0, "multiplicity": 1}
        (molecule / "s0_opt.gjf").write_text(
            p.render_stage_gjf("s0_opt", record, (molecule / "initial.xyz").read_text(encoding="utf-8"), self.config,
                               manifest["gaussian_connectivity"]),
            encoding="utf-8",
        )
        original = (molecule / "s0_opt.gjf").read_text(encoding="utf-8")
        self.config["quantum_chemistry"]["optimization_basis"] = "def2SVP"
        p.regenerate_stage_input_for_submission(directory, "PT-5", "s0_opt", self.config)
        updated = (molecule / "s0_opt.gjf").read_text(encoding="utf-8")
        self.assertNotEqual(updated, original)
        self.assertIn("/def2SVP", updated)
        integrated_lsf = p.render_lsf(
            p.FREE_ENERGY_INTEGRATED_STAGE, "Dye", self.config
        )
        self.assertIn("for CHK in s0_opt.chk s0_sp.chk ox_opt.chk ox_sp.chk red_opt.chk red_sp.chk td.chk", integrated_lsf)
        self.assertNotIn("multiwfn", integrated_lsf.lower())

    def test_gaussian_parser_reads_thermal_gibbs_correction_for_composite_route(self):
        output = self.root / "opt.out"
        output.write_text(
            "SCF Done: E(RB3LYP) = -10.000000 A.U.\n"
            "Thermal correction to Gibbs Free Energy= 0.012345\n"
            "Sum of electronic and thermal Free Energies= -9.987655\n"
            "Normal termination of Gaussian\n", encoding="utf-8",
        )
        parsed = p.parse_gaussian_output(output)
        self.assertAlmostEqual(parsed["thermal_gibbs_correction_hartree"], 0.012345)
        self.assertAlmostEqual(parsed["electronic_plus_thermal_gibbs_hartree"], -9.987655)

    def test_free_energy_batch_summary_uses_sp_energy_plus_each_state_gibbs_correction(self):
        directory = self.make_state(batch="three_state_free_energy")
        molecule_dir = directory / "PT-5"
        state_path = directory / ".pipeline_state.json"
        state = p.read_state(state_path)
        outputs = {
            "s0_opt": "SCF Done: E(RB3LYP) = -10.000000 A.U.\nOptimization completed.\nThermal correction to Gibbs Free Energy= 0.010000\n",
            "ox_opt": "SCF Done: E(UB3LYP) = -9.000000 A.U.\nOptimization completed.\nThermal correction to Gibbs Free Energy= 0.020000\n",
            "red_opt": "SCF Done: E(UB3LYP) = -11.000000 A.U.\nOptimization completed.\nThermal correction to Gibbs Free Energy= 0.030000\n",
            "s0_sp": "SCF Done: E(RPBE1PBE) = -10.100000 A.U.\nAlpha occ. eigenvalues -- -0.30000\nAlpha virt. eigenvalues -- -0.05000\n",
            "ox_sp": "SCF Done: E(UPBE1PBE) = -9.080000 A.U.\n",
            "red_sp": "SCF Done: E(UPBE1PBE) = -11.130000 A.U.\n",
            "td": "Excited State 1: Triplet-A 1.7000 eV 729.32 nm f=0.0000\n",
        }
        for index, stage in enumerate(p.FREE_ENERGY_STAGES, start=3001):
            for extension in ("out", "chk", "fchk"):
                target = molecule_dir / f"{stage}.{extension}"
                target.write_text(outputs.get(stage, "") + "Normal termination of Gaussian\n" if extension == "out" else "test", encoding="utf-8")
            state["jobs"]["PT-5"][stage] = {
                "job_id": str(index), "last_status": "DONE", "collection_complete": True,
                "remote_dir": state["remote_root"] + "/PT-5",
            }
        p.write_state(state_path, state)
        p.summarize_batch(argparse.Namespace(batch_id="three_state_free_energy"), self.config)
        with (directory / "results_merged.csv").open(encoding="utf-8-sig", newline="") as handle:
            row = next(csv.DictReader(handle))
        self.assertEqual(row["calculation_path"], "three_state_free_energy")
        self.assertEqual(row["calculation_status"], "complete")
        self.assertAlmostEqual(float(row["S0_composite_G_hartree"]), -10.09)
        self.assertAlmostEqual(float(row["oxidized_composite_G_hartree"]), -9.06)
        self.assertAlmostEqual(float(row["reduced_composite_G_hartree"]), -11.10)
        self.assertAlmostEqual(float(row["oxidation_delta_g_eV"]), 1.03 * p.HARTREE_TO_EV)
        self.assertAlmostEqual(float(row["reduction_delta_g_eV"]), 1.01 * p.HARTREE_TO_EV)
        self.assertAlmostEqual(float(row["HOMO_LUMO_gap_eV"]), 0.25 * p.HARTREE_TO_EV)

    def test_integrated_batch_summary_uses_batch_stage_and_t1_results(self):
        directory = self.make_state(batch="integrated_summary")
        molecule_dir = directory / "PT-5"
        state_path = directory / ".pipeline_state.json"
        state = p.read_state(state_path)
        outputs = [
            "SCF Done: E(RB3LYP) = -10.0 A.U.\nOptimization completed.\n"
            "Thermal correction to Gibbs Free Energy= 0.01\n",
            "SCF Done: E(UPBE1PBE) = -9.0 A.U.\n",
            "SCF Done: E(UPBE1PBE) = -11.0 A.U.\n",
            "SCF Done: E(RPBE1PBE) = -10.1 A.U.\n"
            "Alpha occ. eigenvalues -- -0.30\nAlpha virt. eigenvalues -- -0.05\n",
            "SCF Done: E(UPBE1PBE) = -9.08 A.U.\n",
            "SCF Done: E(UPBE1PBE) = -11.13 A.U.\n",
            "Excited State 1: Singlet-A 3.1000 eV 400.0 nm f=0.1\n"
            "Excited State 2: Triplet-A 1.7000 eV 729.0 nm f=0.0\n",
        ]
        integrated_out = "\n--Link1--\n".join(outputs) + "\n" + "Normal termination of Gaussian\n" * 7
        (molecule_dir / f"{p.FREE_ENERGY_INTEGRATED_STAGE}.out").write_text(integrated_out, encoding="utf-8")
        state["jobs"]["PT-5"] = {p.FREE_ENERGY_INTEGRATED_STAGE: {
            "job_id": "4401", "last_status": "DONE", "collection_complete": True,
            "remote_dir": state["remote_root"] + "/PT-5",
        }}
        for stage in p.FREE_ENERGY_STAGES:
            for extension in ("chk", "fchk"):
                (molecule_dir / f"{stage}.{extension}").write_text("checkpoint", encoding="utf-8")
        p.write_state(state_path, state)
        with redirect_stdout(io.StringIO()):
            p.summarize_batch(argparse.Namespace(batch_id="integrated_summary"), self.config)
        with (directory / "results_merged.csv").open(encoding="utf-8-sig", newline="") as handle:
            row = next(csv.DictReader(handle))
        self.assertEqual(row["calculation_path"], "integrated_three_state_free_energy")
        self.assertEqual(row["job_id"], "4401")
        self.assertEqual(row["triplet_1_eV"], "1.7")
        self.assertEqual(row["singlet_1_eV"], "3.1")
        self.assertIn("T1:", row["Eox_eV"])
        self.assertIn("S1:", row["Ered_eV"])
        self.assertEqual(row["free_energy_all_lsf_status"], "DONE")

    def test_prepare_reports_protected_submitted_inputs_and_generates_new_batch(self):
        first_args = argparse.Namespace(csv=PT5_CSV, ids=["PT-5"], limit=None, batch_id="locked")
        first_output = io.StringIO()
        with redirect_stdout(first_output):
            p.prepare(first_args, self.config)
        original_folder = p.batch_directory(self.config, "locked") / "PT-5"
        original_input = original_folder / "s0_opt.gjf"
        original_text = original_input.read_text(encoding="utf-8")
        state_path = p.batch_directory(self.config, "locked") / ".pipeline_state.json"
        state = p.read_state(state_path)
        state["jobs"]["PT-5"] = {"s0_opt": {"job_id": "12345"}}
        p.write_state(state_path, state)

        self.config["quantum_chemistry"]["optimization_solvent"] = "ethanol"
        protected_args = argparse.Namespace(csv=PT5_CSV, ids=["PT-5"], limit=None, batch_id="locked")
        protected_output = io.StringIO()
        with redirect_stdout(protected_output):
            p.prepare(protected_args, self.config)
        self.assertEqual(original_input.read_text(encoding="utf-8"), original_text)
        self.assertIn("skipped 1 molecule(s) with submitted jobs", protected_output.getvalue())
        self.assertIn(f"output: {p.batch_directory(self.config, 'locked')}", protected_output.getvalue())

        fresh_args = argparse.Namespace(csv=PT5_CSV, ids=["PT-5"], limit=None, batch_id="replacement")
        fresh_output = io.StringIO()
        with redirect_stdout(fresh_output):
            p.prepare(fresh_args, self.config)
        new_input = p.batch_directory(self.config, "replacement") / "PT-5" / "s0_opt.gjf"
        self.assertIn("SCRF=(IEFPCM,Solvent=ethanol)", new_input.read_text(encoding="utf-8"))
        self.assertIn(f"output: {p.batch_directory(self.config, 'replacement')}", fresh_output.getvalue())

    def test_optimization_force_constants_option_is_used_by_all_input_builders(self):
        record = next(row for row in p.read_molecules(PT5_CSV) if row["id"] == "PT-5")
        xyz = (APP / "runs" / "PT-5" / "initial.xyz").read_text(encoding="utf-8")
        manifest = json.loads((APP / "runs" / "PT-5" / "manifest.json").read_text(encoding="utf-8"))

        for setting, expected in (("CalcFC", "CalcFC"), ("CalcAll", "CalcAll")):
            self.config["quantum_chemistry"]["optimization_force_constants"] = setting
            self.assertEqual(p.optimization_force_constants(self.config), expected)
            for cartesian in (True, False):
                self.config["quantum_chemistry"]["optimization_cartesian"] = cartesian
                opt_keyword = f"Opt=({expected},Cartesian)" if cartesian else f"Opt=({expected})"
                generated = (
                    p.render_s0_gjf(record, xyz, self.config, manifest["gaussian_connectivity"]),
                    p.render_step_gjf("opt", record, xyz, self.config, manifest["gaussian_connectivity"]),
                    p.render_benchmark_gjf(
                        record, xyz, self.config, "M062X", "def2TZVP", "GD3", 6,
                        manifest["gaussian_connectivity"],
                    ),
                )
                for gjf in generated:
                    self.assertIn(f"{opt_keyword} Freq", gjf)

        self.config["quantum_chemistry"]["optimization_force_constants"] = "CalcFC"
        self.config["quantum_chemistry"]["optimization_cartesian"] = True
        for recalc, expected in (("", "Opt=(CalcFC,Cartesian)"), (7, "Opt=(CalcFC,Recalc=7,Cartesian)")):
            self.config["quantum_chemistry"]["optimization_recalc"] = recalc or None
            self.assertEqual(p.optimization_recalc_steps(self.config), int(recalc) if recalc else None)
            generated = (
                p.render_s0_gjf(record, xyz, self.config, manifest["gaussian_connectivity"]),
                p.render_step_gjf("opt", record, xyz, self.config, manifest["gaussian_connectivity"]),
                p.render_benchmark_gjf(
                    record, xyz, self.config, "M062X", "def2TZVP", "GD3", 6,
                    manifest["gaussian_connectivity"],
                ),
            )
            for gjf in generated:
                self.assertIn(expected, gjf)

        self.config["quantum_chemistry"]["optimization_recalc"] = 0
        with self.assertRaises(p.PipelineError):
            p.optimization_option(self.config)
        self.config["quantum_chemistry"]["optimization_recalc"] = "2.5"
        with self.assertRaises(p.PipelineError):
            p.optimization_option(self.config)
        self.config["quantum_chemistry"]["optimization_recalc"] = 5
        self.config["quantum_chemistry"]["optimization_force_constants"] = "CalcAll"
        with self.assertRaises(p.PipelineError):
            p.optimization_option(self.config)

        self.config["quantum_chemistry"]["optimization_force_constants"] = "other"
        self.config["quantum_chemistry"]["optimization_recalc"] = None
        with self.assertRaises(p.PipelineError):
            p.render_step_gjf("opt", record, xyz, self.config, manifest["gaussian_connectivity"])

    def test_first_batch_3d_structures_match_all_smiles_and_connectivity(self):
        from rdkit import Chem
        from rdkit.Chem import rdMolDescriptors

        args = argparse.Namespace(
            csv=APP / "molecules.csv", ids=None, limit=None, batch_id="structure_audit"
        )
        with redirect_stdout(io.StringIO()):
            p.prepare(args, self.config)
        batch = p.batch_directory(self.config, args.batch_id)

        for record in p.read_molecules(args.csv):
            with self.subTest(molecule=record["id"]):
                folder = batch / record["id"]
                sdf = Chem.SDMolSupplier(str(folder / "initial.sdf"), removeHs=False)[0]
                expected = Chem.MolFromSmiles(record["smiles"])
                self.assertIsNotNone(sdf)
                # Six identical F ligands are achiral even if the 3D reader
                # adds an octahedral permutation tag to phosphorus.
                for atom in sdf.GetAtoms():
                    if atom.GetSymbol() == "P" and atom.GetDegree() == 6:
                        atom.SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
                self.assertEqual(
                    Chem.MolToSmiles(Chem.RemoveHs(sdf), isomericSmiles=True),
                    Chem.MolToSmiles(expected, isomericSmiles=True),
                )
                self.assertEqual(rdMolDescriptors.CalcMolFormula(sdf), record["expected_formula"])

                xyz_lines = (folder / "initial.xyz").read_text(encoding="utf-8").splitlines()
                self.assertEqual(int(xyz_lines[0]), sdf.GetNumAtoms())
                self.assertEqual(len(xyz_lines) - 2, sdf.GetNumAtoms())
                self.assertTrue(
                    all(math.isfinite(float(value)) for line in xyz_lines[2:] for value in line.split()[1:])
                )

                manifest = json.loads((folder / "manifest.json").read_text(encoding="utf-8"))
                connectivity_bonds = {}
                for line in manifest["gaussian_connectivity"].splitlines():
                    fields = line.split()
                    atom = int(fields[0]) - 1
                    self.assertEqual(len(fields) % 2, 1)
                    for index in range(1, len(fields), 2):
                        other = int(fields[index]) - 1
                        key = tuple(sorted((atom, other)))
                        self.assertNotIn(key, connectivity_bonds)
                        connectivity_bonds[key] = float(fields[index + 1])
                # Inspect the actual written bond orders. Sanitizing and
                # Kekulizing again may select a different resonance form.
                kekulized = Chem.SDMolSupplier(
                    str(folder / "initial.sdf"), removeHs=False, sanitize=False
                )[0]
                sdf_bonds = {
                    tuple(sorted((bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()))): bond.GetBondTypeAsDouble()
                    for bond in kekulized.GetBonds()
                }
                self.assertEqual(connectivity_bonds, sdf_bonds)

    @staticmethod
    def _edot_alpha_vinyl_counts(molecule):
        """Count conjugated vinyl substituents at the two alpha carbons of each EDOT sulfur."""
        counts = []
        for sulfur in molecule.GetAtoms():
            if sulfur.GetSymbol() != "S" or not sulfur.GetIsAromatic():
                continue
            substituted_alpha_carbons = 0
            for alpha in sulfur.GetNeighbors():
                has_vinyl = False
                for vinyl_carbon in alpha.GetNeighbors():
                    if vinyl_carbon.GetIdx() == sulfur.GetIdx() or vinyl_carbon.GetIsAromatic():
                        continue
                    if vinyl_carbon.GetSymbol() != "C":
                        continue
                    for partner in vinyl_carbon.GetNeighbors():
                        if partner.GetIdx() == alpha.GetIdx() or partner.GetSymbol() != "C":
                            continue
                        if molecule.GetBondBetweenAtoms(vinyl_carbon.GetIdx(), partner.GetIdx()).GetBondTypeAsDouble() == 2:
                            has_vinyl = True
                substituted_alpha_carbons += int(has_vinyl)
            counts.append(substituted_alpha_carbons)
        return sorted(counts)

    def test_pt1_pt5_edot_substitution_is_on_alpha_positions(self):
        from rdkit import Chem

        records = {row["id"]: row for row in p.read_molecules(PT5_CSV)}
        self.assertEqual(self._edot_alpha_vinyl_counts(Chem.MolFromSmiles(records["PT-1"]["smiles"])), [1])
        self.assertEqual(self._edot_alpha_vinyl_counts(Chem.MolFromSmiles(records["PT-5"]["smiles"])), [1, 2])

    def test_tda_and_iop_options_apply_to_all_generated_td_routes(self):
        record = next(row for row in p.read_molecules(PT5_CSV) if row["id"] == "PT-5")
        xyz = (APP / "runs" / "PT-5" / "initial.xyz").read_text(encoding="utf-8")
        config = {
            **self.config,
            "quantum_chemistry": {
                **self.config["quantum_chemistry"],
                "td_approximation": "TDA",
                "td_iop_9_40": 7,
                "td_method": "CAM-B3LYP",
                "td_basis": "def2SVP",
            },
        }
        combined = p.render_s0_gjf(record, xyz, config)
        stepwise_td = p.render_step_gjf("td", record, xyz, config)
        benchmark = p.render_benchmark_gjf(
            record, xyz, config, "PBE0", "def2TZVP", "GD3", 6
        )
        self.assertIn("M062X/def2TZVP", combined.split("--Link1--")[1])
        self.assertIn("CAM-B3LYP/def2SVP", combined.split("--Link1--")[2])
        self.assertIn("CAM-B3LYP/def2SVP", stepwise_td)
        for gjf in (combined, stepwise_td, benchmark):
            self.assertIn("TDA=(Triplets,NStates=6)", gjf)
            self.assertNotIn("TD=(", gjf)
            self.assertIn("IOp(9/40=7)", gjf)
        for spin_mode, gaussian_keyword in (("singlet", "Singlets"), ("triplet", "Triplets"), ("50-50", "50-50")):
            spin_config = {
                **config,
                "quantum_chemistry": {**config["quantum_chemistry"], "td_spin_mode": spin_mode},
            }
            spin_gjf = p.render_step_gjf("td", record, xyz, spin_config)
            self.assertIn(f"TDA=({gaussian_keyword},NStates=6)", spin_gjf)
            self.assertNotIn("TD=(", spin_gjf)
        invalid_approximation = {
            **config,
            "quantum_chemistry": {**config["quantum_chemistry"], "td_approximation": "CIS"},
        }
        with self.assertRaisesRegex(p.PipelineError, "td_approximation"):
            p.render_step_gjf("td", record, xyz, invalid_approximation)
        invalid_threshold = {
            **config,
            "quantum_chemistry": {**config["quantum_chemistry"], "td_iop_9_40": 0},
        }
        with self.assertRaisesRegex(p.PipelineError, "td_iop_9_40"):
            p.render_s0_gjf(record, xyz, invalid_threshold)

    def test_stepwise_inputs_reference_checkpoints_and_use_template_lsf(self):
        record = next(row for row in p.read_molecules(PT5_CSV) if row["id"] == "PT-5")
        xyz = (APP / "runs" / "PT-5" / "initial.xyz").read_text(encoding="utf-8")
        manifest = json.loads((APP / "runs" / "PT-5" / "manifest.json").read_text(encoding="utf-8"))
        opt = p.render_step_gjf("opt", record, xyz, self.config, manifest["gaussian_connectivity"])
        sp = p.render_step_gjf("sp", record, xyz, self.config)
        td = p.render_step_gjf("td", record, xyz, self.config)
        self.assertIn("# B3LYP/6-311G(d)", opt)
        self.assertIn("em=gd3bj", opt)
        self.assertIn("%chk=opt.chk", opt)
        self.assertIn("%oldchk=opt.chk", sp)
        self.assertIn("%chk=sp.chk", sp)
        self.assertIn("M062X/def2TZVP", sp)
        self.assertIn("Geom=AllCheck", sp)
        self.assertNotIn("Guess=", sp)
        self.assertIn("%oldchk=sp.chk", td)
        self.assertIn("%chk=td.chk", td)
        td_keyword = "TDA" if self.config["quantum_chemistry"].get("td_approximation") == "TDA" else "TD"
        self.assertIn(f"{td_keyword}=(Triplets,NStates=6)", td)
        self.assertIn("IOp(9/40=4)", td)
        self.assertIn("Geom=AllCheck", td)
        self.assertNotIn("Guess=", td)
        for stage in ("opt", "sp", "td"):
            generated = p.render_lsf(stage, "PT-5", self.config)
            expected = p.CUSTOM_LSF_TEMPLATE.read_bytes().decode("utf-8")
            expected = expected.replace(
                "#BSUB -J azide-COOMet2-T", f"#BSUB -J PT-5_{stage}"
            ).replace("INPUTFILE=azide-COOMet2-T.gjf", f"INPUTFILE={stage}.gjf")
            self.assertTrue(generated.startswith(expected.split("INPUTFILE=", 1)[0]))
            self.assertIn('formchk "$CHK" "$FCHK" || exit 1', generated)
            self.assertLess(generated.index("g16 < $INPUTFILE"), generated.index('formchk "$CHK" "$FCHK"'))
            self.assertNotIn("test -s", generated)

    def test_stepwise_submit_uses_lsf_dependency_without_waiting_for_checkpoint(self):
        directory = self.make_state(statuses={"PT-5": "RUN"})
        state_path = directory / ".pipeline_state.json"
        local = directory / "PT-5"
        state = p.read_state(state_path)
        state["jobs"]["PT-5"]["opt"] = {
            "job_id": "1101", "last_status": "RUN",
            "remote_dir": state["remote_root"] + "/PT-5",
        }
        (local / "sp.gjf").write_text("stepwise SP input\n", encoding="utf-8")
        (local / "sp.lsf").write_text("stepwise SP submit script\n", encoding="utf-8")
        p.write_state(state_path, state)
        args = argparse.Namespace(batch_id="test_batch", stage="sp", ids=None, force=False)
        commands = []
        upload_members = []
        uploaded_lsf = ""

        def remote(config, command, timeout=60):
            commands.append(command)
            if command == 'printf %s "$HOME"':
                return result("/simulated/home")
            if command.startswith("set -u"):
                return result("@@START PT-5\nJob <2101> is submitted to queue <short>.\n@@END PT-5 0\n")
            return result()

        def upload(config, local_path, remote_path):
            nonlocal uploaded_lsf
            with tarfile.open(local_path, "r:gz") as archive:
                upload_members.extend(archive.getnames())
                uploaded_lsf = archive.extractfile("PT-5/sp.lsf").read().decode("utf-8")
            return result()

        with patch.object(p, "run_remote", side_effect=remote), patch.object(
            cluster_access, "upload_file", side_effect=upload
        ), redirect_stdout(io.StringIO()):
            p.submit(args, self.config)

        self.assertEqual(upload_members, ["PT-5/sp.gjf", "PT-5/sp.lsf"])
        self.assertIn('#BSUB -w "done(1101)"', uploaded_lsf)
        self.assertEqual(p.read_state(state_path)["jobs"]["PT-5"]["sp"]["job_id"], "2101")
        self.assertEqual(sum(command.startswith("set -u") for command in commands), 1)

    def test_completed_parent_uses_checkpoint_without_lsf_history_dependency(self):
        directory = self.make_state(statuses={"PT-5": "RUN"})
        state_path = directory / ".pipeline_state.json"
        state = p.read_state(state_path)
        state["jobs"]["PT-5"]["s0_opt"] = {
            "job_id": "1102", "last_status": "DONE",
            "remote_dir": state["remote_root"] + "/PT-5",
        }
        molecule = directory / "PT-5"
        (molecule / "s0_sp.gjf").write_text("%oldchk=s0_opt.chk\n", encoding="utf-8")
        p.write_state(state_path, state)
        args = argparse.Namespace(batch_id="test_batch", stage="s0_sp", ids=["PT-5"], force=False)
        uploaded_lsf = ""

        def remote(_config, command, timeout=60):
            if command == 'printf %s "$HOME"':
                return result("/simulated/home")
            return result("@@START PT-5\nJob <2712> is submitted to queue <short>.\n@@END PT-5 0\n")

        def upload(_config, local_path, _remote_path):
            nonlocal uploaded_lsf
            with tarfile.open(local_path, "r:gz") as archive:
                uploaded_lsf = archive.extractfile("PT-5/s0_sp.lsf").read().decode("utf-8")
            return result()

        with patch.object(p, "run_remote", side_effect=remote), patch.object(
            cluster_access, "upload_file", side_effect=upload
        ), redirect_stdout(io.StringIO()):
            p.submit(args, self.config)
        self.assertNotIn('#BSUB -w "done(1102)"', uploaded_lsf)
        self.assertIn("required parent checkpoint is missing", uploaded_lsf)

    def test_force_retry_allows_bjobs_no_matching_jobs_reply(self):
        from tkinter import Tk

        root = Tk()
        root.withdraw()
        gui = dft_gui.DFTGui(root)
        self.addCleanup(root.destroy)
        previous_jobs = {"PT-5": {"job_id": "1234", "last_status": "UNKNOWN"}}
        with patch.object(gui, "_cluster_command", return_value=result(
            stderr="No matching job found.", code=255
        )), patch.object(gui, "_run_pipeline", return_value=(0, "submitted")) as run_pipeline:
            code, output = gui._submit_stage_worker(self.config, "s0", [], ["--ids", "PT-5"], previous_jobs)
        self.assertEqual(code, 0, output)
        run_pipeline.assert_called_once()

    def test_dependent_stage_can_submit_without_local_parent_job_record(self):
        directory = self.make_state(statuses={"PT-5": "RUN"})
        molecule = directory / "PT-5"
        state_path = directory / ".pipeline_state.json"
        state = p.read_state(state_path)
        state["jobs"]["PT-5"].pop("s0_opt", None)
        (molecule / "s0_sp.gjf").write_text("%oldchk=s0_opt.chk\n", encoding="utf-8")
        p.write_state(state_path, state)
        args = argparse.Namespace(batch_id="test_batch", stage="s0_sp", ids=["PT-5"], force=False)
        uploaded_lsf = ""

        def remote(_config, command, timeout=60):
            if command == 'printf %s "$HOME"':
                return result("/simulated/home")
            return result("@@START PT-5\nJob <2711> is submitted to queue <short>.\n@@END PT-5 0\n")

        def upload(_config, local_path, _remote_path):
            nonlocal uploaded_lsf
            with tarfile.open(local_path, "r:gz") as archive:
                uploaded_lsf = archive.extractfile("PT-5/s0_sp.lsf").read().decode("utf-8")
            return result()

        with patch.object(p, "run_remote", side_effect=remote), patch.object(
            cluster_access, "upload_file", side_effect=upload
        ), redirect_stdout(io.StringIO()):
            p.submit(args, self.config)
        self.assertIn("required parent checkpoint is missing", uploaded_lsf)
        self.assertNotIn('#BSUB -w "done(', uploaded_lsf)
        self.assertEqual(p.read_state(state_path)["jobs"]["PT-5"]["s0_sp"]["job_id"], "2711")

    def test_integrated_workflow_submission_is_recorded_in_batch_stage(self):
        directory = self.make_state(batch="integrated_batch")
        molecule = directory / "PT-5"
        (molecule / f"{p.FREE_ENERGY_INTEGRATED_STAGE}.gjf").write_text(
            "%chk=s0_opt.chk\n--Link1--\n", encoding="utf-8"
        )
        (molecule / f"{p.FREE_ENERGY_INTEGRATED_STAGE}.lsf").write_text(
            "#!/bin/bash\n# integrated stage\n", encoding="utf-8"
        )
        args = argparse.Namespace(
            stage=p.FREE_ENERGY_INTEGRATED_STAGE, ids=None, force=False, batch_id="integrated_batch"
        )
        remote_commands, uploaded_members = [], []

        def remote(_config, command, timeout=60):
            remote_commands.append(command)
            if command == 'printf %s "$HOME"':
                return result("/simulated/home")
            if command.startswith("set -u"):
                return result("@@START PT-5\nJob <4321> is submitted to queue <short>.\n@@END PT-5 0\n")
            return result()

        def upload(_config, local_path, _remote_path):
            with tarfile.open(local_path, "r:gz") as archive:
                uploaded_members.extend(archive.getnames())
            return result()

        with patch.object(p, "run_remote", side_effect=remote), patch.object(
            cluster_access, "upload_file", side_effect=upload
        ), redirect_stdout(io.StringIO()):
            p.submit(args, self.config)

        self.assertEqual(uploaded_members, [
            f"PT-5/{p.FREE_ENERGY_INTEGRATED_STAGE}.gjf",
            f"PT-5/{p.FREE_ENERGY_INTEGRATED_STAGE}.lsf",
        ])
        self.assertEqual(
            p.read_state(directory / ".pipeline_state.json")["jobs"]["PT-5"][p.FREE_ENERGY_INTEGRATED_STAGE]["job_id"],
            "4321",
        )
        self.assertFalse(any("custom_jobs" in command for command in remote_commands))

    def test_custom_gjf_submission_preserves_input_and_generates_generic_lsf(self):
        gjf = self.root / "custom-molecule.gjf"
        original = (
            b"%nprocshared=4\r\n%mem=8GB\r\n# PBE0/def2TZVP Geom=Connectivity\r\n\r\n"
            b"Custom basis/connectivity input\r\n\r\n0 1\r\nC 0 0 0\r\nH 0 0 1\r\n\r\n1 2 1.0\r\n2\r\n"
        )
        gjf.write_bytes(original)
        commands, uploads = [], []

        def remote(config, command, timeout=60):
            commands.append(command)
            if command.startswith("mkdir -p"):
                return result()
            if command.startswith("cd --"):
                return result("Job <3210> is submitted to queue <short>.\n")
            return result(code=1, stderr="unexpected command")

        def upload(config, local_path, remote_path):
            uploads.append((Path(local_path).name, remote_path, Path(local_path).read_bytes()))
            return result()

        args = argparse.Namespace(gjf=gjf, lsf=None)
        with patch.object(p, "run_remote", side_effect=remote), patch.object(
            cluster_access, "upload_file", side_effect=upload
        ), redirect_stdout(io.StringIO()) as output:
            p.submit_custom_gjf(args, self.config)

        self.assertEqual(len(uploads), 2)
        self.assertEqual(uploads[0][0], gjf.name)
        self.assertEqual(uploads[0][2], original)
        self.assertEqual(Path(gjf).read_bytes(), original)
        lsf_text = uploads[1][2].decode("utf-8")
        expected_lsf = p.CUSTOM_LSF_TEMPLATE.read_bytes().decode("utf-8")
        expected_lsf = expected_lsf.replace(
            "#BSUB -J azide-COOMet2-T", "#BSUB -J custom-molecule"
        ).replace("INPUTFILE=azide-COOMet2-T.gjf", "INPUTFILE=custom-molecule.gjf")
        self.assertTrue(lsf_text.startswith(expected_lsf.rstrip("\r\n")))
        self.assertIn('formchk "$CHK" "$FCHK" || exit 1', lsf_text)
        self.assertIn("INPUTFILE=custom-molecule.gjf", lsf_text)
        self.assertTrue(uploads[0][1].startswith("/simulated/dft/custom_jobs/"))
        self.assertEqual(uploads[0][1].rsplit("/", 1)[0], uploads[1][1].rsplit("/", 1)[0])
        self.assertTrue(any("bsub < custom-molecule.lsf" in command for command in commands), commands)
        manifest_path = next((self.root / "custom_jobs").glob("*/submission.json"))
        manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
        self.assertEqual(manifest["job_id"], "3210")
        self.assertEqual(manifest["gjf_file"], gjf.name)
        self.assertIn("LSF job ID: 3210", output.getvalue())

    def test_custom_gjf_submission_uses_selected_companion_lsf(self):
        gjf = self.root / "input.gjf"
        lsf = self.root / "special.lsf"
        checkpoint = self.root / "guess.chk"
        gjf.write_bytes(b"# custom Gaussian input\n")
        lsf.write_bytes(b"#!/bin/bash\n#BSUB -q custom_queue\n")
        checkpoint.write_bytes(b"checkpoint bytes")
        uploaded = []

        def remote(config, command, timeout=60):
            return result("Job <3211> is submitted to queue <custom_queue>.\n") if command.startswith("cd --") else result()

        def upload(config, local_path, remote_path):
            uploaded.append((Path(local_path).name, Path(local_path).read_bytes()))
            return result()

        with patch.object(p, "run_remote", side_effect=remote), patch.object(
            cluster_access, "upload_file", side_effect=upload
        ), redirect_stdout(io.StringIO()):
            p.submit_custom_gjf(argparse.Namespace(gjf=gjf, lsf=lsf, support_files=[checkpoint]), self.config)

        self.assertEqual(uploaded, [
            ("input.gjf", b"# custom Gaussian input\n"),
            ("special.lsf", b"#!/bin/bash\n#BSUB -q custom_queue\n"),
            ("guess.chk", b"checkpoint bytes"),
        ])
        manifest = json.loads(next((self.root / "custom_jobs").glob("*/submission.json")).read_text(encoding="utf-8"))
        self.assertEqual(manifest["lsf_source"], str(lsf.resolve()))
        self.assertEqual(manifest["support_files"], ["guess.chk"])

    def test_custom_gjf_submission_rejects_missing_or_wrong_extension(self):
        with self.assertRaisesRegex(p.PipelineError, "existing .gjf"):
            p.submit_custom_gjf(argparse.Namespace(gjf=self.root / "missing.gjf", lsf=None), self.config)
        wrong = self.root / "input.com"
        wrong.write_text("Gaussian input\n", encoding="utf-8")
        with self.assertRaisesRegex(p.PipelineError, "existing .gjf"):
            p.submit_custom_gjf(argparse.Namespace(gjf=wrong, lsf=None), self.config)

    def test_render_lsf_changes_only_template_job_and_input_lines(self):
        template = p.CUSTOM_LSF_TEMPLATE.read_bytes().decode("utf-8")
        for stage in p.CALCULATION_STAGES:
            expected = template.replace(
                "#BSUB -J azide-COOMet2-T", f"#BSUB -J PT-5_{stage}"
            ).replace("INPUTFILE=azide-COOMet2-T.gjf", f"INPUTFILE={stage}.gjf")
            generated = p.render_lsf(stage, "PT-5", self.config)
            self.assertTrue(generated.startswith(expected.split("INPUTFILE=", 1)[0]))
            if stage == p.FREE_ENERGY_INTEGRATED_STAGE:
                self.assertIn("for CHK in s0_opt.chk", generated)
            else:
                self.assertIn('formchk "$CHK" "$FCHK" || exit 1', generated)

        benchmark = template.replace(
            "#BSUB -J azide-COOMet2-T", "#BSUB -J PT-5_PBE0_benchmark"
        ).replace("INPUTFILE=azide-COOMet2-T.gjf", "INPUTFILE=benchmark.gjf")
        generated = p.render_lsf("benchmark", "PT-5_PBE0", self.config, input_stem="benchmark")
        self.assertTrue(generated.startswith(benchmark.split("INPUTFILE=", 1)[0]))
        self.assertIn('formchk "$CHK" "$FCHK" || exit 1', generated)

    def test_workflow_controller_encodes_seven_jobs_and_lsf_dependencies(self):
        generated = p.render_dependency_workflow_lsf(["PT-5"])
        self.assertIn("#BSUB -n 1", generated)
        self.assertNotIn("#BSUB -n 40", generated)
        self.assertNotIn("ptile=40", generated)
        self.assertEqual(generated.count("submit_stage "), 7)
        self.assertIn('ox_opt=$(submit_stage ox_opt "$s0_opt")', generated)
        self.assertIn('red_opt=$(submit_stage red_opt "$s0_opt")', generated)
        self.assertIn('submit_stage s0_sp "$s0_opt"', generated)
        self.assertIn('submit_stage ox_sp "$ox_opt"', generated)
        self.assertIn('submit_stage red_sp "$red_opt"', generated)
        self.assertIn('submit_stage td "$s0_opt"', generated)
        self.assertIn('-w "done($dependency)"', generated)
        self.assertIn('bsub -J "$task_job_name"', generated)
        self.assertIn('workflow_jobs_${LSB_JOBID}.tsv', generated)
        self.assertIn('submitted_epoch=$(date +%s)', generated)
        self.assertIn('"$job_id" "$submitted_epoch" >> "$WORKFLOW_MANIFEST"', generated)
        self.assertIn('task_job_name="wf${LSB_JOBID}_${molecule}_${stage}"', generated)
        self.assertIn('bsub -J "$task_job_name" -w "done($dependency)"', generated)

    def test_workflow_submission_uploads_all_stages_and_submits_one_controller(self):
        directory = self.make_state(batch="dag_batch")
        molecule = directory / "PT-5"
        for stage in p.FREE_ENERGY_STAGES:
            (molecule / f"{stage}.gjf").write_text(f"{stage} input\n", encoding="utf-8")
            (molecule / f"{stage}.lsf").write_text(f"{stage} LSF\n", encoding="utf-8")
        args = argparse.Namespace(batch_id="dag_batch", ids=None, force=False)
        commands, archive_names = [], []

        def remote(_config, command, timeout=60):
            commands.append(command)
            if command == 'printf %s "$HOME"':
                return result("/simulated/home")
            return result("@@START PT-5\nJob <9001> is submitted to queue <short>.\n@@END PT-5 0\n")

        def upload(_config, local_path, _remote_path):
            with tarfile.open(local_path, "r:gz") as archive:
                archive_names.extend(archive.getnames())
                controller = archive.extractfile("workflow.lsf").read().decode("utf-8")
            self.assertEqual(controller.count("submit_stage "), 7)
            return result()

        with patch.object(p, "run_remote", side_effect=remote), patch.object(
            cluster_access, "upload_file", side_effect=upload
        ), redirect_stdout(io.StringIO()):
            p.submit_free_energy_workflow(args, self.config)

        self.assertIn("workflow.lsf", archive_names)
        for stage in p.FREE_ENERGY_STAGES:
            self.assertIn(f"PT-5/{stage}.gjf", archive_names)
            self.assertIn(f"PT-5/{stage}.lsf", archive_names)
        self.assertEqual(sum(command.count("bsub < workflow.lsf") for command in commands), 1)
        saved = p.read_state(directory / ".pipeline_state.json")
        self.assertEqual(saved["jobs"]["PT-5"]["workflow"]["job_id"], "9001")
        self.assertEqual(saved["jobs"]["PT-5"]["workflow"]["remote_dir"], saved["remote_root"])

    def test_workflow_status_discovers_child_job_ids_from_batch_manifest(self):
        directory = self.make_state(batch="manifest_batch")
        state_path = directory / ".pipeline_state.json"
        state = p.read_state(state_path)
        state["jobs"]["PT-5"].pop("s0", None)
        state["jobs"]["PT-5"]["workflow"] = {
            "job_id": "9900", "submitted_at": "now", "remote_dir": state["remote_root"],
        }
        p.write_state(state_path, state)
        manifest_lines = [f"PT-5 {stage} {9000 + index}" for index, stage in enumerate(p.FREE_ENERGY_STAGES)]
        calls = []

        def remote(_config, command, timeout=60):
            calls.append(command)
            if command.startswith("set +e"):
                return result("\n".join(manifest_lines) + "\n")
            return result("".join(f"{9000 + index} DONE job\n" for index in range(len(p.FREE_ENERGY_STAGES))))

        with patch.object(p, "run_remote", side_effect=remote):
            rows = p.query_job_statuses(self.config, state_path)
        self.assertEqual(len(rows), 7)
        self.assertEqual({row["stage"] for row in rows}, set(p.FREE_ENERGY_STAGES))
        self.assertTrue(all(row["status"] == "DONE" for row in rows))
        self.assertEqual(len(calls), 2)
        saved = p.read_state(state_path)
        self.assertEqual(saved["jobs"]["PT-5"]["td"]["parent_job_id"], "9900")

    def test_workflow_status_falls_back_to_task_scoped_lsf_job_names(self):
        directory = self.make_state(batch="task_lookup_batch")
        state_path = directory / ".pipeline_state.json"
        state = p.read_state(state_path)
        state["jobs"]["PT-5"].pop("s0", None)
        state["jobs"]["PT-5"]["workflow"] = {
            "job_id": "9911", "task_id": "9911", "submitted_at": "now",
            "remote_dir": state["remote_root"],
        }
        p.write_state(state_path, state)
        child_names = "".join(
            f"{7000 + index} {'RUN' if index == 0 else 'PEND'} wf9911_PT-5_{stage}\n"
            for index, stage in enumerate(p.FREE_ENERGY_STAGES)
        )

        def remote(_config, command, timeout=60):
            if command.startswith("set +e"):
                self.assertIn("bjobs -a", command)
                self.assertIn("wf9911_*", command)
                return result(
                    "PT-5 s0_opt 7000 0\n" + "".join(
                        f"PT-5 {stage} {7000 + index} 0\n"
                        for index, stage in enumerate(p.FREE_ENERGY_STAGES[1:], start=1)
                    )
                )
            return result("".join(
                f"{7000 + index} {'RUN' if index == 0 else 'PEND'} wf9911_PT-5_{stage}\n"
                for index, stage in enumerate(p.FREE_ENERGY_STAGES)
            ))

        with patch.object(p, "run_remote", side_effect=remote):
            rows = p.query_job_statuses(self.config, state_path)
        self.assertEqual({row["stage"] for row in rows}, set(p.FREE_ENERGY_STAGES))
        self.assertEqual(next(row["status"] for row in rows if row["stage"] == "s0_opt"), "RUN")
        self.assertNotIn("workflow", {row["stage"] for row in rows})

    def test_workflow_status_explains_missing_remote_task_record(self):
        directory = self.make_state(batch="missing_task_record")
        state_path = directory / ".pipeline_state.json"
        state = p.read_state(state_path)
        state["jobs"]["PT-5"].pop("s0", None)
        state["jobs"]["PT-5"]["workflow"] = {
            "job_id": "9912", "task_id": "9912", "submitted_at": "now",
            "remote_dir": state["remote_root"],
        }
        p.write_state(state_path, state)

        def remote(_config, command, timeout=60):
            if command.startswith("set +e"):
                return result("__TASK_RECORD_MISSING__ 9912\n")
            return result(stderr="Job <9912> is not found", code=255)

        with patch.object(p, "run_remote", side_effect=remote):
            rows = p.query_job_statuses(self.config, state_path)
        self.assertTrue(all(row["status"] == "REMOTE_RECORD_MISSING" for row in rows))
        saved = p.read_state(state_path)
        self.assertEqual(saved["jobs"]["PT-5"]["workflow"]["task_record_status"], "missing")

    def test_finished_controller_without_child_records_is_not_reported_as_submission_failure(self):
        directory = self.make_state(batch="finished_controller_missing_records")
        state_path = directory / ".pipeline_state.json"
        state = p.read_state(state_path)
        state["jobs"]["PT-5"].pop("s0", None)
        state["jobs"]["PT-5"]["workflow"] = {
            "job_id": "9914", "task_id": "9914", "submitted_at": "now",
            "remote_dir": state["remote_root"],
        }
        p.write_state(state_path, state)

        def remote(_config, command, timeout=60):
            if command.startswith("set +e"):
                return result("__TASK_RECORD_MISSING__ 9914\n")
            return result("9914 DONE dft_batch_workflow\n")

        with patch.object(p, "run_remote", side_effect=remote):
            rows = p.query_job_statuses(self.config, state_path)
        self.assertTrue(all(row["status"] == "REMOTE_RECORD_MISSING" for row in rows))

    def test_brief_summary_collects_remote_outputs_without_local_job_ids(self):
        directory = self.make_state(batch="remote_truth")
        state_path = directory / ".pipeline_state.json"
        state = p.read_state(state_path)
        state["jobs"]["PT-5"].pop("s0", None)
        state["jobs"]["PT-5"]["workflow"] = {
            "job_id": "9913", "task_id": "9913", "submitted_at": "now",
            "remote_dir": state["remote_root"],
        }
        p.write_state(state_path, state)
        remote_home = self.root / "remote_home"
        remote_home.mkdir()
        source_root = self.root / "remote_batch" / "PT-5"
        source_root.mkdir(parents=True)
        source_output = source_root / "s0_opt.out"
        source_output.write_text(
            "#p B3LYP/def2SVP Opt=CalcFC Freq\n\nS0 opt\n\n0 1\n"
            "SCF Done: E(RB3LYP) = -10.0 A.U.\nOptimization completed.\n"
            "Frequencies -- -15.0 30.0\n"
            "Thermal correction to Gibbs Free Energy= 0.01\n"
            "Normal termination of Gaussian\n",
            encoding="utf-8",
        )

        def remote(_config, command, timeout=60):
            if "dft_pipeline_brief_" in command and "tar -czf" in command:
                archive_name = re.search(r'\.dft_pipeline_brief_[0-9a-f]+\.tar\.gz', command).group(0)
                archive_path = remote_home / archive_name
                with tarfile.open(archive_path, "w:gz") as archive:
                    archive.add(source_output, arcname="PT-5/s0_opt.out")
                return result()
            return result()

        def download(_config, remote_path, local_path):
            shutil.copy2(remote_home / Path(remote_path).name, local_path)
            return result()

        with patch.object(p, "run_remote", side_effect=remote), patch.object(
            p, "remote_home", return_value=str(remote_home)
        ), patch.object(cluster_access, "download_file", side_effect=download):
            count = p.collect_finished_workflow_outputs_remotely("remote_truth", self.config, state)
        self.assertEqual(count, 1)
        local_output = directory / "PT-5" / "s0_opt.out"
        self.assertTrue(local_output.is_file())
        saved = p.read_state(state_path)
        self.assertTrue(saved["jobs"]["PT-5"]["s0_opt"]["remote_scan_collected"])
        report = p.summarize_batch_brief("remote_truth", self.config)
        with report.open(encoding="utf-8-sig", newline="") as handle:
            rows = list(csv.DictReader(handle))
        self.assertEqual(rows[0]["optimization_converged"], "Yes")

    def test_brief_collection_excludes_large_checkpoints_by_default(self):
        directory = self.make_state(batch="brief_text_only")
        state = p.read_state(directory / ".pipeline_state.json")
        commands = []

        def remote(_config, command, timeout=60):
            commands.append(command)
            return result("NO_RESULT_FILES\n")

        with patch.object(p, "run_remote", side_effect=remote):
            count = p.collect_finished_workflow_outputs_remotely("brief_text_only", self.config, state)
        self.assertEqual(count, 0)
        self.assertTrue(commands)
        self.assertNotIn('for extension in chk fchk', commands[0])

    def test_brief_collection_keeps_failed_stage_outputs_and_empty_batch_is_not_summarized(self):
        directory = self.make_state(batch="failed_remote_output")
        state = p.read_state(directory / ".pipeline_state.json")
        failed_output = self.root / "remote_batch" / "PT-5" / "s0_opt.out"
        failed_output.parent.mkdir(parents=True)
        failed_output.write_text("Error termination\n", encoding="utf-8")
        remote_home = self.root / "remote_home"
        remote_home.mkdir()

        def remote(_config, command, timeout=60):
            if "dft_pipeline_brief_" in command and "tar -czf" in command:
                self.assertNotIn("awk '/Normal termination", command)
                archive_name = re.search(r'\.dft_pipeline_brief_[0-9a-f]+\.tar\.gz', command).group(0)
                with tarfile.open(remote_home / archive_name, "w:gz") as archive:
                    archive.add(failed_output, arcname="PT-5/s0_opt.out")
                return result()
            return result()

        def download(_config, remote_path, local_path):
            shutil.copy2(remote_home / Path(remote_path).name, local_path)
            return result()

        with patch.object(p, "run_remote", side_effect=remote), patch.object(
            p, "remote_home", return_value=str(remote_home)
        ), patch.object(cluster_access, "download_file", side_effect=download):
            count = p.collect_finished_workflow_outputs_remotely("failed_remote_output", self.config, state)
        self.assertEqual(count, 1)
        self.assertEqual(
            (directory / "PT-5" / "s0_opt.out").read_text(encoding="utf-8"),
            "Error termination\n",
        )

        empty_directory = self.make_state(batch="empty_remote_output")
        with self.assertRaisesRegex(p.PipelineError, "No Gaussian stage outputs"):
            p.summarize_batch_brief("empty_remote_output", self.config)

    def test_workflow_status_reports_every_phase_while_controller_is_running(self):
        directory = self.make_state(batch="dispatching_batch")
        state_path = directory / ".pipeline_state.json"
        state = p.read_state(state_path)
        state["jobs"]["PT-5"].pop("s0", None)
        state["jobs"]["PT-5"]["workflow"] = {
            "job_id": "9900", "submitted_at": "now", "remote_dir": state["remote_root"],
        }
        p.write_state(state_path, state)

        def dispatching(_config, command, timeout=60):
            if command.startswith("set +e"):
                return result()
            return result("9900 RUN dft_batch_workflow\n")

        with patch.object(p, "run_remote", side_effect=dispatching):
            rows = p.query_job_statuses(self.config, state_path)
        self.assertEqual({row["stage"] for row in rows}, set(p.FREE_ENERGY_STAGES))
        self.assertEqual(len(rows), len(p.FREE_ENERGY_STAGES))
        self.assertTrue(all(row["status"] == "WAITING_SUBMISSION" for row in rows))
        self.assertNotIn("workflow", {row["stage"] for row in rows})
        saved = p.read_state(state_path)
        self.assertTrue(all(
            saved["jobs"]["PT-5"][stage]["last_status"] == "WAITING_SUBMISSION"
            for stage in p.FREE_ENERGY_STAGES
        ))

    def test_workflow_status_uses_stage_jobs_not_finished_controller(self):
        directory = self.make_state(batch="controller_done_batch")
        state_path = directory / ".pipeline_state.json"
        state = p.read_state(state_path)
        state["jobs"]["PT-5"].pop("s0", None)
        state["jobs"]["PT-5"]["workflow"] = {
            "job_id": "9900", "submitted_at": "now", "remote_dir": state["remote_root"],
        }
        p.write_state(state_path, state)
        manifest = "\n".join(
            f"PT-5 {stage} {9500 + index} 1800000000" for index, stage in enumerate(p.FREE_ENERGY_STAGES)
        )

        def remote(_config, command, timeout=60):
            if command.startswith("set +e"):
                return result(manifest + "\n")
            return result(
                "9900 DONE dft_batch_workflow\n"
                "9500 RUN PT-5_s0_opt\n"
                + "".join(f"{9500 + index} PEND PT-5_{stage}\n" for index, stage in enumerate(p.FREE_ENERGY_STAGES) if index)
            )

        with patch.object(p, "run_remote", side_effect=remote):
            rows = p.query_job_statuses(self.config, state_path)
        statuses = {row["stage"]: row["status"] for row in rows}
        self.assertEqual(statuses["s0_opt"], "RUN")
        self.assertTrue(all(statuses[stage] == "PEND" for stage in p.FREE_ENERGY_STAGES[1:]))
        self.assertNotIn("workflow", statuses)

    def test_gui_batch_list_shows_phases_and_hides_controller_job(self):
        from tkinter import Tk
        root = Tk()
        root.withdraw()
        gui = dft_gui.DFTGui(root)
        gui.work_root_var.set(str(self.root))
        self.addCleanup(root.destroy)
        directory = self.make_state(batch="phase_view")
        state_path = directory / ".pipeline_state.json"
        state = p.read_state(state_path)
        stages = state["jobs"]["PT-5"]
        stages.pop("s0", None)
        stages["workflow"] = {"job_id": "9900", "last_status": "DONE"}
        for stage in p.FREE_ENERGY_STAGES:
            stages[stage] = {"parent_job_id": "9900", "last_status": "WAITING_SUBMISSION"}
        p.write_state(state_path, state)
        gui.refresh_job_batches()
        gui.job_batches_tree.selection_set("phase_view")
        gui._show_selected_job_batch()
        stage_rows = [gui.jobs_tree.item(item, "values") for item in gui.jobs_tree.get_children()]
        self.assertEqual(len(stage_rows), len(p.FREE_ENERGY_STAGES))
        self.assertTrue(all(row[2] == "WAITING_SUBMISSION" for row in stage_rows))
        self.assertTrue(all(
            not gui.jobs_tree.item(item, "values")[4].endswith("_workflow")
            for item in gui.jobs_tree.get_children()
        ))
        batch_values = gui.job_batches_tree.item("phase_view", "values")
        self.assertEqual(batch_values[1], "9900")
        self.assertEqual(batch_values[3], "7")

    def test_gui_refresh_reports_remote_stage_status_counts_and_missing_records(self):
        from tkinter import Tk
        root = Tk()
        root.withdraw()
        gui = dft_gui.DFTGui(root)
        gui.work_root_var.set(str(self.root))
        self.addCleanup(root.destroy)
        self.make_state(batch="refresh_report")
        gui.refresh_job_batches()
        gui.job_batches_tree.selection_set("refresh_report")
        rows = [
            {"status": "RUN"}, {"status": "DONE"},
            {"status": "REMOTE_RECORD_MISSING"},
        ]
        with patch.object(gui, "_config_for_action", return_value=self.config), patch.object(
            p, "query_job_statuses", return_value=rows
        ), patch.object(gui, "_start_task", side_effect=lambda _label, worker, callback: callback(*worker())):
            gui.refresh_selected_job_batches()
        self.assertIn("RUN 1", gui.batch_status_var.get())
        self.assertIn("REMOTE_RECORD_MISSING 1", gui.batch_status_var.get())
        self.assertIn("workflow_jobs_<任务ID>.tsv", gui.batch_status_var.get())

    def test_results_view_maps_batch_stage_files_and_has_brief_report_action(self):
        from tkinter import Tk
        root = Tk()
        root.withdraw()
        gui = dft_gui.DFTGui(root)
        self.addCleanup(root.destroy)
        self.assertEqual(gui._result_location("batches/run_a/PT-5/ox_sp.out"), ("PT-5", "ox_sp"))
        self.assertEqual(gui._result_location("batches/run_a/collected/PT-5/td.out"), ("PT-5", "td"))
        self.assertTrue(gui.results_brief_button.winfo_exists())

    def test_workflow_status_wont_use_an_old_gaussian_output_as_done(self):
        directory = self.make_state(batch="stale_output_batch")
        state_path = directory / ".pipeline_state.json"
        state = p.read_state(state_path)
        state["jobs"]["PT-5"].pop("s0", None)
        state["jobs"]["PT-5"]["s0_opt"] = {
            "job_id": "9101", "remote_dir": state["remote_root"] + "/PT-5",
            "parent_job_id": "9100", "remote_submitted_epoch": 1800000000,
        }
        p.write_state(state_path, state)
        commands = []

        def missing_from_bjobs(_config, command, timeout=60):
            commands.append(command)
            if command.startswith("bjobs"):
                return result(stderr="Job <9101> is not found", code=255)
            return result()

        with patch.object(p, "run_remote", side_effect=missing_from_bjobs):
            rows = p.query_job_statuses(self.config, state_path, stage_filter="s0_opt")
        self.assertEqual(rows[0]["status"], "NOT IN bjobs")
        self.assertIn("stat -c %Y", commands[-1])
        self.assertIn("-ge 1800000000", commands[-1])

    def test_brief_batch_summary_has_three_states_potentials_and_lsf_wall_times(self):
        directory = self.make_state(batch="brief_batch")
        molecule = directory / "collected" / "PT-5"
        molecule.mkdir(parents=True)
        state_path = directory / ".pipeline_state.json"
        state = p.read_state(state_path)
        stages = state["jobs"]["PT-5"]
        stages.pop("s0", None)
        for index, stage in enumerate(p.FREE_ENERGY_STAGES):
            job_id = str(1200 + index)
            stages[stage] = {"job_id": job_id, "collected_job_id": job_id, "last_status": "DONE"}
            start_minute = index * 10
            end_minute = start_minute + 5
            (molecule / f"{job_id}.out").write_text(
                f"Started at Fri Nov 20 {2 + start_minute // 60:02}:{start_minute % 60:02}:00 2026\n"
                f"Terminated at Fri Nov 20 {2 + end_minute // 60:02}:{end_minute % 60:02}:00 2026\n",
                encoding="utf-8",
            )
        p.write_state(state_path, state)

        def opt_output(energy, correction):
            return (
                "#p B3LYP/def2SVP Opt=CalcFC Freq\n\nOpt test\n\n0 1\n"
                f" SCF Done: E(RB3LYP) = {energy:.6f} A.U.\n"
                " Optimization completed.\n Frequencies -- -25.0000 40.0000\n"
                f" Thermal correction to Gibbs Free Energy= {correction:.6f}\n"
                " Normal termination of Gaussian\n"
            )

        def sp_output(energy, homo, lumo):
            return (
                "#p PBE0/def2TZVP SP\n\nSP test\n\n0 1\n"
                f" SCF Done: E(RPBE0) = {energy:.6f} A.U.\n"
                f" Alpha  occ. eigenvalues -- -0.8 {homo:.6f}\n"
                f" Alpha virt. eigenvalues -- {lumo:.6f} 0.2\n"
                " Normal termination of Gaussian\n"
            )

        for stage, energy, correction in (
            ("s0_opt", -100.0, .01), ("ox_opt", -99.4, .02), ("red_opt", -100.2, .03),
        ):
            (molecule / f"{stage}.out").write_text(opt_output(energy, correction), encoding="utf-8")
        for stage, energy, homo, lumo in (
            ("s0_sp", -100.5, -.20, -.08), ("ox_sp", -99.8, -.30, -.04), ("red_sp", -100.6, -.18, -.12),
        ):
            (molecule / f"{stage}.out").write_text(sp_output(energy, homo, lumo), encoding="utf-8")
        (molecule / "td.out").write_text(
            "#p CAM-B3LYP/def2TZVP TD=(50-50,NStates=6)\n\nTD test\n\n0 1\n"
            " Excited State 1: Singlet-A 2.10 eV\n"
            " Excited State 1: Triplet-A 1.30 eV\n"
            " Normal termination of Gaussian\n",
            encoding="utf-8",
        )

        report = p.summarize_batch_brief("brief_batch", self.config)
        with report.open(encoding="utf-8-sig", newline="") as handle:
            rows = list(csv.DictReader(handle))
        self.assertEqual([row["state"] for row in rows], ["S0", "Ox", "Red", "电位结果"])
        self.assertEqual(rows[0]["optimization_converged"], "Yes")
        self.assertEqual(rows[0]["imaginary_frequency_count"], "1")
        self.assertAlmostEqual(float(rows[0]["single_point_energy_hartree"]), -100.5)
        self.assertAlmostEqual(float(rows[0]["corrected_free_energy_hartree"]), -100.49)
        self.assertEqual(rows[0]["S1_eV"], "2.1")
        self.assertEqual(rows[0]["T1_eV"], "1.3")
        self.assertEqual(rows[1]["S1_eV"], "")
        self.assertEqual(rows[0]["optimization_frequency_wall_time"], "00:05:00")
        self.assertEqual(rows[0]["single_point_wall_time"], "00:05:00")
        self.assertEqual(rows[0]["td_wall_time"], "00:05:00")
        self.assertEqual(rows[0]["TDDFT_wall_time"], "00:05:00")
        self.assertEqual(rows[3]["total_workflow_wall_time"], "00:15:00")
        self.assertNotEqual(rows[3]["Eox_DeltaG_eV"], "")
        self.assertNotEqual(rows[3]["Ered_DeltaG_eV"], "")
        values=rows[3]
        expected_ox=.71*p.HARTREE_TO_EV-4.429
        expected_red=.08*p.HARTREE_TO_EV-4.429
        self.assertAlmostEqual(float(values["Eox_S0_V"]), expected_ox)
        self.assertAlmostEqual(float(values["Ered_S0_V"]), expected_red)
        self.assertAlmostEqual(float(values["Eox_S1_V"]), expected_ox-2.1)
        self.assertAlmostEqual(float(values["Eox_T1_V"]), expected_ox-1.3)
        self.assertAlmostEqual(float(values["Ered_S1_V"]), expected_red+2.1)
        self.assertAlmostEqual(float(values["Ered_T1_V"]), expected_red+1.3)
        self.assertLess(float(values["Ered_S0_V"]),0)
        self.assertEqual(values["potential_reference"],"甘汞电极")
        self.assertEqual(list(values)[-6:],["Eox_S0_V","Eox_S1_V","Eox_T1_V","Ered_S0_V","Ered_S1_V","Ered_T1_V"])
        self.assertNotIn("Eox_S0_eV",values)
        self.assertTrue((directory/"results_brief_methods.txt").is_file())
        # Orbitals must have no effect, and an incomplete charged-state run
        # must never fall back to -LUMO to fill its missing potential.
        red_output=molecule/"red_sp.out"
        red_output.write_text(sp_output(-100.6,-9,-8)+"Error termination\n",encoding="utf-8")
        report=p.summarize_batch_brief("brief_batch",self.config)
        with report.open(encoding="utf-8-sig",newline="") as handle:
            incomplete=list(csv.DictReader(handle))[3]
        self.assertEqual(incomplete["Ered_S0_V"],"")
        self.assertEqual(incomplete["Ered_S1_V"],"")
        self.assertAlmostEqual(float(incomplete["Eox_S0_V"]),expected_ox)

    def test_free_energy_potential_sign_reference_and_missing_states(self):
        ev=p.HARTREE_TO_EV
        values=p.free_energy_redox_values(-100,-100+5/ev,-100-3/ev,2,1,4.429)
        self.assertAlmostEqual(values["Eox_S0_V"],.571)
        self.assertAlmostEqual(values["Ered_S0_V"],-1.429)
        self.assertAlmostEqual(values["Ered_S1_V"],.571)
        # Reduction can be positive for a sufficiently strong electron acceptor.
        strong=p.free_energy_redox_values(-100,None,-100-5/ev,None,1,4.429)
        self.assertAlmostEqual(strong["Ered_S0_V"],.571)
        self.assertIsNone(strong["Eox_S0_V"])
        self.assertIsNone(strong["Ered_S1_V"])
        changed=p.free_energy_redox_values(-100,-100+5/ev,-100-3/ev,2,1,4.0)
        self.assertAlmostEqual(changed["Ered_S0_V"]-values["Ered_S0_V"],.429)
        self.assertIsNone(p.free_energy_redox_values(None,-99,-101,2,1,4.429)["Ered_S0_V"])
        for invalid in ("NaN","inf",-1,True):
            with self.assertRaises(p.PipelineError):
                p.redox_reference({"redox_potentials":{"reference_absolute_potential_V":invalid}})

    def test_gui_potential_reference_settings_roundtrip(self):
        from tkinter import Tk
        root=Tk();root.withdraw();self.addCleanup(root.destroy)
        gui=dft_gui.DFTGui(root)
        self.assertEqual(gui.redox_reference_name_var.get(),"甘汞电极")
        self.assertEqual(float(gui.redox_reference_V_var.get()),4.429)
        gui.redox_reference_name_var.set("用户参比")
        gui.redox_reference_V_var.set("4.1")
        collected=gui._collect_config()
        self.assertEqual(collected["redox_potentials"],{
            "reference_electrode":"用户参比","reference_absolute_potential_V":4.1,
        })
        gui.config=collected
        gui._load_vars()
        self.assertEqual(gui.redox_reference_name_var.get(),"用户参比")
        self.assertEqual(float(gui.redox_reference_V_var.get()),4.1)

    def test_brief_summary_prefers_new_main_batch_outputs_over_legacy_collected_files(self):
        directory = self.make_state(batch="new_outputs_win")
        state_path = directory / ".pipeline_state.json"
        state = p.read_state(state_path)
        molecule = directory / "PT-5"
        legacy = directory / "collected" / "PT-5"
        legacy.mkdir(parents=True)
        # The old collection has a previous SP energy.
        (legacy / "s0_sp.out").write_text(
            "SCF Done: E(RPBE0) = -100.000000 A.U.\nNormal termination of Gaussian\n",
            encoding="utf-8",
        )
        # A newer result downloaded into the primary molecule folder must win.
        (molecule / "s0_sp.out").write_text(
            "SCF Done: E(RPBE0) = -101.000000 A.U.\nNormal termination of Gaussian\n",
            encoding="utf-8",
        )
        for stage in p.FREE_ENERGY_STAGES:
            if stage != "s0_sp":
                (molecule / f"{stage}.out").write_text("Normal termination of Gaussian\n", encoding="utf-8")
            state["jobs"]["PT-5"][stage] = {
                "job_id": str(5000 + p.FREE_ENERGY_STAGES.index(stage)),
                "collected_job_id": str(5000 + p.FREE_ENERGY_STAGES.index(stage)),
                "last_status": "DONE",
            }
        p.write_state(state_path, state)
        report = p.summarize_batch_brief("new_outputs_win", self.config)
        with report.open(encoding="utf-8-sig", newline="") as handle:
            rows = list(csv.DictReader(handle))
        self.assertEqual(rows[0]["single_point_energy_hartree"], "-101.0")

    def test_brief_time_ignores_stale_lsf_log_and_uses_current_gaussian_elapsed_time(self):
        directory = self.make_state(batch="new_time_wins")
        state_path = directory / ".pipeline_state.json"
        state = p.read_state(state_path)
        molecule = directory / "PT-5"
        for stage in p.FREE_ENERGY_STAGES:
            job_id = str(6000 + p.FREE_ENERGY_STAGES.index(stage))
            state["jobs"]["PT-5"][stage] = {
                "job_id": job_id, "collected_job_id": job_id, "last_status": "DONE",
            }
            if stage == "s0_sp":
                (molecule / f"{stage}.out").write_text(
                    "#p B3LYP/def2SVP SP\n\nSP\n\n0 1\n"
                    "SCF Done: E(RB3LYP) = -100.0 A.U.\n"
                    "Elapsed time:       0 days  0 hours  20 minutes 14.8 seconds.\n"
                    "Normal termination of Gaussian 16 at Sat Nov 21 13:45:39 2026.\n",
                    encoding="utf-8",
                )
                (molecule / f"{job_id}.out").write_text(
                    "Started at Fri Nov 20 21:47:28 2026.\n"
                    "Terminated at Fri Nov 20 21:51:46 2026.\n",
                    encoding="utf-8",
                )
            else:
                (molecule / f"{stage}.out").write_text("Normal termination of Gaussian\n", encoding="utf-8")
        p.write_state(state_path, state)
        report = p.summarize_batch_brief("new_time_wins", self.config)
        with report.open(encoding="utf-8-sig", newline="") as handle:
            rows = list(csv.DictReader(handle))
        self.assertEqual(rows[0]["single_point_wall_time"], "00:20:15")

    def test_brief_total_time_combines_current_gaussian_and_matching_lsf_intervals(self):
        directory = self.make_state(batch="mixed_time_sources")
        state_path = directory / ".pipeline_state.json"
        state = p.read_state(state_path)
        molecule = directory / "PT-5"
        start = datetime(2026, 11, 20, 2, 0, 0)
        durations_minutes = (5, 6, 10, 12, 15, 2, 8)
        for index, stage in enumerate(p.FREE_ENERGY_STAGES):
            job_id = str(7000 + index)
            state["jobs"]["PT-5"][stage] = {
                "job_id": job_id, "collected_job_id": job_id, "last_status": "DONE",
            }
            stage_start = start + timedelta(minutes=index * 10)
            duration = durations_minutes[index]
            stage_end = stage_start + timedelta(minutes=duration)
            end_text = stage_end.strftime("%a %b %d %H:%M:%S %Y")
            (molecule / f"{stage}.out").write_text(
                f"#p B3LYP/def2SVP SP\n\nStage\n\n0 1\n"
                "SCF Done: E(RB3LYP) = -100.000000 A.U.\n"
                f"Elapsed time:       0 days  0 hours  {duration} minutes 0.0 seconds.\n"
                f"Normal termination of Gaussian 16 at {end_text}.\n",
                encoding="utf-8",
            )
            lsf_end = stage_end + (timedelta(days=1) if index == 3 else timedelta())
            (molecule / f"{job_id}.out").write_text(
                f"Started at {stage_start.strftime('%a %b %d %H:%M:%S %Y')}.\n"
                f"Terminated at {lsf_end.strftime('%a %b %d %H:%M:%S %Y')}.\n",
                encoding="utf-8",
            )
        p.write_state(state_path, state)
        report = p.summarize_batch_brief("mixed_time_sources", self.config)
        with report.open(encoding="utf-8-sig", newline="") as handle:
            rows = list(csv.DictReader(handle))
        self.assertEqual(rows[3]["total_workflow_wall_time"], "00:27:00")

    def test_gaussian_lsf_never_runs_or_deploys_multiwfn(self):
        self.config["multiwfn"].update(run_on_cluster=True, remote_install_dir="$HOME/.mwfn")
        for stage in ("s0", "td"):
            generated = p.render_lsf(stage, "PT-5", self.config)
            self.assertNotIn("multiwfn", generated.lower())
            self.assertIn('formchk "$CHK" "$FCHK" || exit 1', generated)

    def test_remote_multiwfn_driver_selects_lowest_singlet_and_triplet(self):
        from multiwfn_remote import parse_gaussian

        output = self.root / "td.out"
        output.write_text(
            "Excited State 1: Singlet-A 3.10 eV\n"
            "Excited State 2: Singlet-A 2.70 eV\n"
            "Excited State 3: Triplet-A 1.40 eV\n"
            "Excited State 4: Triplet-A 1.20 eV\n"
            "Normal termination of Gaussian\n",
            encoding="utf-8",
        )
        selected = parse_gaussian(output)
        self.assertEqual(selected["singlet"][0]["state"], 2)
        self.assertEqual(selected["triplet"][0]["state"], 4)

    def test_collected_remote_multiwfn_sidecar_is_validated_against_inputs(self):
        folder = self.root / "collected" / "PT-5"
        folder.mkdir(parents=True)
        output, fchk = folder / "td.out", folder / "td.fchk"
        output.write_text("Gaussian output", encoding="utf-8")
        fchk.write_text("formatted checkpoint", encoding="utf-8")
        values = multiwfn_metrics()
        record = {
            "status": "complete", "schema_version": p.MULTIWFN_SCHEMA_VERSION,
            "analysis_spins": ["triplet"], "analysis_execution": "cluster",
            "grid_quality": 2, "load_order": "fchk_first",
            "td_output_signature": {"path": "/remote/PT-5/td.out", "size": output.stat().st_size},
            "fchk_signature": {"path": "/remote/PT-5/td.fchk", "size": fchk.stat().st_size},
            "triplet_analysis_state": 1, "triplet_excitation_energy_eV": 1.2,
            **{f"triplet_{key}": value for key, value in values.items() if key in p.MULTIWFN_METRIC_FIELDS},
        }
        (folder / "multiwfn_analysis.json").write_text(json.dumps(record), encoding="utf-8")
        cached = p._current_multiwfn_record(folder, output, fchk, None)
        self.assertEqual(cached["analysis_execution"], "cluster")
        self.assertAlmostEqual(cached["delta_r_angstrom"], values["delta_r_angstrom"])
        fchk.write_text("changed checkpoint content", encoding="utf-8")
        self.assertIsNone(p._current_multiwfn_record(folder, output, fchk, None))

    def test_remote_multiwfn_driver_writes_summary_schema_and_failure_log(self):
        import multiwfn_remote as remote

        output, fchk = self.root / "td.out", self.root / "td.fchk"
        output.write_text(
            "Excited State 1: Singlet-A 2.1 eV\n"
            "Excited State 2: Triplet-A 1.2 eV\n"
            "Normal termination of Gaussian\n",
            encoding="utf-8",
        )
        fchk.write_text("formatted checkpoint", encoding="utf-8")
        sidecar = self.root / "multiwfn_analysis.json"
        args = ["driver", str(output), str(fchk), "/fake/Multiwfn_noGUI", "2", "30",
                "fchk_first", str(self.root / "logs"), str(sidecar)]
        with patch.object(remote, "descriptors", return_value=({1: multiwfn_metrics(), 2: multiwfn_metrics()}, 0.5)) as run_descriptors:
            self.assertEqual(remote.main(args), 0)
        run_descriptors.assert_called_once()
        self.assertEqual(run_descriptors.call_args.args[3], [1, 2])
        record = json.loads(sidecar.read_text(encoding="utf-8"))
        self.assertEqual(record["analysis_execution"], "cluster")
        self.assertEqual(record["analysis_spins"], ["singlet", "triplet"])
        self.assertEqual(record["multiwfn_wavefunction_loads"], 1)
        self.assertEqual(record["multiwfn_wall_seconds"], 0.5)
        self.assertTrue(p._multiwfn_complete_metrics(record))

        output.write_text("Error termination of Gaussian\n", encoding="utf-8")
        self.assertEqual(remote.main(args), 1)
        failed = json.loads(sidecar.read_text(encoding="utf-8"))
        self.assertEqual(failed["status"], "failed")
        self.assertTrue((self.root / "multiwfn_remote.log").is_file())

    def test_remote_multiwfn_timeout_keeps_partial_process_output(self):
        import multiwfn_remote as remote

        log = self.root / "timed_out.log"
        with patch.object(remote.subprocess, "run", side_effect=subprocess.TimeoutExpired(
            ["Multiwfn"], 1, output=b"partial stdout", stderr=b"partial stderr"
        )):
            with self.assertRaisesRegex(RuntimeError, "timeout"):
                remote.run(Path("Multiwfn"), Path("td.fchk"), "18", self.root, log, 1)
        self.assertIn("partial stdout", log.read_text(encoding="utf-8"))
        self.assertIn("partial stderr", log.read_text(encoding="utf-8"))

    def test_cluster_status_does_not_depend_on_multiwfn_sidecar(self):
        directory = self.make_state(statuses={"PT-5": "RUN"})
        state_path = directory / ".pipeline_state.json"
        self.config["multiwfn"]["run_on_cluster"] = True
        commands = []

        def remote(_config, command, timeout=60):
            commands.append(command)
            if command.startswith("bjobs"):
                return result(stderr="Job <1001> is not found", code=255)
            return result("1001 GAUSSIAN_EXIT\n")

        with patch.object(p, "run_remote", side_effect=remote):
            rows = p.query_job_statuses(self.config, state_path, stage_filter="s0")
        self.assertNotIn("multiwfn_analysis.json", commands[-1])
        self.assertEqual(rows[0]["status"], "EXIT")

    def test_missing_jobs_are_unresolved_and_markers_restore_terminal_state(self):
        directory = self.make_state(statuses={"PT-5": "RUN"})
        state_path = directory / ".pipeline_state.json"

        def missing(config, command, timeout=60):
            if command.startswith("bjobs"):
                return result(stderr="Job <1001> is not found\n", code=255)
            return result()

        with patch.object(p, "run_remote", side_effect=missing):
            for _ in range(3):
                rows = p.query_job_statuses(self.config, state_path)
            self.assertEqual(rows[0]["status"], "STATUS_UNKNOWN")
        with patch.object(p, "run_remote", side_effect=[result(code=255, stderr="Job <1001> is not found"), result("1001 DONE_MARKER\n")]):
            rows = p.query_job_statuses(self.config, state_path)
            self.assertEqual(rows[0]["status"], "DONE")
        with patch.object(p, "run_remote", side_effect=missing):
            self.assertEqual(p.query_job_statuses(self.config, state_path)[0]["status"], "DONE")

    def test_template_jobs_use_gaussian_output_for_terminal_status_fallback(self):
        directory = self.make_state(statuses={"PT-5": "RUN"})
        state_path = directory / ".pipeline_state.json"
        commands = []

        def normal_output(config, command, timeout=60):
            commands.append(command)
            if command.startswith("bjobs"):
                return result(stderr="Job <1001> is not found\n", code=255)
            return result("1001 GAUSSIAN_DONE\n")

        with patch.object(p, "run_remote", side_effect=normal_output):
            rows = p.query_job_statuses(self.config, state_path)
        self.assertEqual(rows[0]["status"], "DONE")
        self.assertIn("grep -c 'Normal termination of Gaussian'", commands[1])

        directory = self.make_state(batch="running_batch", statuses={"PT-5": "RUN"})
        state_path = directory / ".pipeline_state.json"
        commands.clear()

        def still_queued(config, command, timeout=60):
            commands.append(command)
            return result("1001 RUN PT-5_s0\n") if command.startswith("bjobs") else result()

        with patch.object(p, "run_remote", side_effect=still_queued):
            rows = p.query_job_statuses(self.config, state_path)
        self.assertEqual(rows[0]["status"], "RUN")
        self.assertEqual(len(commands), 1, "do not inspect a possibly growing .out while LSF still lists the job")

    def test_collect_parse_and_merge_without_duplicate_rows(self):
        directory = self.make_state(statuses={"PT-5": "DONE", "failed": "EXIT", "unknown": "STATUS_UNKNOWN"})
        scripts = []

        def remote(config, command, timeout=60):
            scripts.append(command)
            if command == 'printf %s "$HOME"':
                return result("/simulated/home")
            return result()

        def download(config, remote_path, local_path):
            with tarfile.open(local_path, "w:gz") as archive:
                for name, data in {
                    "PT-5/s0.out": GAUSSIAN_OUTPUT,
                    "PT-5/s0.chk": "checkpoint",
                    "PT-5/s0.fchk": "formatted checkpoint",
                    "failed/1002.err": "failed Gaussian\n",
                }.items():
                    encoded = data.encode("utf-8")
                    entry = tarfile.TarInfo(name)
                    entry.size = len(encoded)
                    archive.addfile(entry, io.BytesIO(encoded))
            return result()

        args = argparse.Namespace(batch_id="test_batch", stage="s0", ids=None, finished_only=True, only_new=True)
        with patch.object(p, "run_remote", side_effect=remote), patch.object(cluster_access, "download_file", side_effect=download), redirect_stdout(io.StringIO()):
            p.collect(args, self.config)
            p.collect(args, self.config)  # must not download the same completed job again
            output = p.summarize_batch(args, self.config)
            p.summarize_batch(args, self.config)
        self.assertEqual(sum("tar -czf" in script for script in scripts), 1)
        collection_script = next(script for script in scripts if "tar -czf" in script)
        self.assertIn("PT-5/s0.fchk", collection_script)
        self.assertNotIn("formchk ", collection_script)
        self.assertFalse(any("unknown/s0.out" in script for script in scripts))
        with output.open(encoding="utf-8-sig", newline="") as handle:
            rows = {row["molecule_id"]: row for row in csv.DictReader(handle)}
        row = rows["PT-5"]
        self.assertEqual(row["vertical_t1_eV"], "1.25")
        self.assertAlmostEqual(float(row["HOMO_eV"]), -0.25 * 27.211386245988)
        self.assertAlmostEqual(float(row["LUMO_eV"]), -0.05 * 27.211386245988)
        self.assertEqual(row["calculation_status"], "complete_with_imaginary_frequencies")
        self.assertEqual(row["E00_eV"], "")
        self.assertEqual(rows["failed"]["calculation_status"], "failed")
        other = self.make_state(batch="second_batch")
        with redirect_stdout(io.StringIO()):
            p.summarize_batch(argparse.Namespace(batch_id="second_batch"), self.config)
        with (self.root / "results_merged_all_batches.csv").open(encoding="utf-8-sig", newline="") as handle:
            merged = list(csv.DictReader(handle))
        self.assertEqual(len(merged), 4)
        self.assertEqual(len({(row["batch_id"], row["molecule_id"]) for row in merged}), 4)

    def test_collect_formats_checkpoints_for_every_stage(self):
        directory = self.make_state(batch="all_stage_fchk")
        state_path = directory / ".pipeline_state.json"
        state = p.read_state(state_path)
        for index, stage in enumerate(p.FREE_ENERGY_STAGES, start=2001):
            state["jobs"]["PT-5"][stage] = {
                "job_id": str(index), "last_status": "DONE",
                "remote_dir": state["remote_root"] + "/PT-5",
            }
        p.write_state(state_path, state)
        scripts = []

        def remote(_config, command, timeout=60):
            scripts.append(command)
            return result("/simulated/home" if command == 'printf %s "$HOME"' else "")

        def download(_config, _remote_path, local_path):
            with tarfile.open(local_path, "w:gz") as archive:
                for stage in p.CALCULATION_STAGES:
                    for suffix, data in (
                        ("out", GAUSSIAN_OUTPUT), ("chk", "binary checkpoint"),
                        ("fchk", "formatted checkpoint"),
                    ):
                        name = f"PT-5/{stage}.{suffix}"
                        encoded = data.encode()
                        entry = tarfile.TarInfo(name)
                        entry.size = len(encoded)
                        archive.addfile(entry, io.BytesIO(encoded))
            return result()

        args = argparse.Namespace(batch_id="all_stage_fchk", stage="all", ids=None, finished_only=False, only_new=False)
        with patch.object(p, "run_remote", side_effect=remote), patch.object(
            cluster_access, "download_file", side_effect=download
        ), redirect_stdout(io.StringIO()):
            p.collect(args, self.config)
        collection_script = next(script for script in scripts if "tar -czf" in script)
        collected_state = p.read_state(state_path)
        self.assertNotIn("formchk ", collection_script)
        for stage in p.FREE_ENERGY_STAGES:
            self.assertIn(f"PT-5/{stage}.fchk", collection_script)
            self.assertTrue((directory / "collected" / "PT-5" / f"{stage}.fchk").is_file())
            self.assertTrue(collected_state["jobs"]["PT-5"][stage]["collection_complete"])

    def test_pt1_gaussian_output_summary_parses_link1_steps_and_six_triplets(self):
        output = APP / "runs" / "PT-1" / "s0.out"
        summary = p.parse_gaussian_summary(output)
        self.assertEqual(summary["molecule_name"], "PT-1")
        self.assertEqual(summary["optimization_method"], "B3LYP")
        self.assertEqual(summary["optimization_basis"], "6-311G(d)")
        self.assertEqual(summary["optimization_converged"], "Yes")
        self.assertEqual(summary["single_point_method"], "M062X")
        self.assertAlmostEqual(summary["single_point_energy_hartree"], -1811.99186866)
        self.assertEqual(summary["frequency_method"], "RB3LYP")
        self.assertEqual(len(summary["triplet_energies_ev"]), 6)
        self.assertEqual(summary["triplet_energies_ev"][0], 2.3122)
        self.assertEqual(summary["triplet_energies_ev"][-1], 4.0603)
        self.assertEqual(summary["normal_termination_count"], 4)
        self.assertEqual(summary["optimization_elapsed_seconds"], 1433.6)
        self.assertEqual(summary["frequency_elapsed_seconds"], 689.8)
        self.assertEqual(summary["single_point_elapsed_seconds"], 389.3)
        self.assertEqual(summary["td_elapsed_seconds"], 1630.6)
        self.assertAlmostEqual(summary["total_elapsed_seconds"], 4143.3)
        self.assertAlmostEqual(summary["total_cpu_time_seconds"], 162156.7)

        rows = dft_gui.gaussian_summary_rows([output])
        self.assertEqual(len(rows), 1)
        self.assertEqual(rows[0]["molecule_name"], "PT-1")
        self.assertEqual(rows[0]["triplet_6_eV"], 4.0603)
        self.assertAlmostEqual(rows[0]["total_elapsed_seconds"], 4143.3)
        self.assertNotIn("total_cpu_time_seconds", rows[0])
        self.assertNotEqual(rows[0]["HOMO_eV"], "")
        self.assertNotEqual(rows[0]["LUMO_eV"], "")
        self.assertNotEqual(rows[0]["HOMO_LUMO_gap_eV"], "")
        self.assertIn(f"S0: {-float(rows[0]['HOMO_eV']):.4f}", rows[0]["Eox_eV"])
        self.assertIn(f"S0: {-float(rows[0]['LUMO_eV']):.4f}", rows[0]["Ered_eV"])
        self.assertIn("T1:", rows[0]["Eox_eV"])
        self.assertIn("T1:", rows[0]["Ered_eV"])

    def test_multiwfn_descriptor_parsers_extract_delta_r_and_sr(self):
        delta_output = "Excited state    2:   Delta_r = 4.500000 Bohr, 2.381000 Angstrom\n"
        overlap_output = "Sm index (integral of Sm function): 0.27000 a.u.\nSr index (integral of Sr function): 0.51000 a.u.\n"
        self.assertEqual(p._parse_multiwfn_delta_r(delta_output, 2), 2.381)
        self.assertEqual(p._parse_multiwfn_sr_overlap(overlap_output), 0.51)

    def test_multiwfn_runs_against_bundled_excitation_example(self):
        executable = p.resolve_multiwfn_executable(self.config)
        example = APP.parent / "Multiwfn_3.8_dev_bin_Win64" / "examples" / "excit"
        values = p.calculate_multiwfn_t1_descriptors(
            executable,
            example / "D-pi-A.fchk",
            example / "D-pi-A.out",
            1,
            grid_quality=1,
            timeout=60,
        )
        self.assertAlmostEqual(values["delta_r_angstrom"], 2.438092, places=5)
        self.assertAlmostEqual(values["hole_electron_overlap"], 0.52361, places=4)
        self.assertEqual(set(p.MULTIWFN_METRIC_FIELDS) - values.keys(), set())
        self.assertAlmostEqual(values["lambda_index"], 0.422254, places=5)
        self.assertAlmostEqual(values["hole_integral"], 0.993309, places=5)
        self.assertAlmostEqual(values["electron_integral"], 1.007920, places=5)
        self.assertAlmostEqual(values["D_angstrom"], 0.514, places=3)
        self.assertAlmostEqual(values["H_angstrom"], 1.938, places=3)
        self.assertAlmostEqual(values["t_angstrom"], -1.005, places=3)
        self.assertAlmostEqual(values["delta_sigma_angstrom"], 0.064, places=3)
        self.assertAlmostEqual(values["ghost_hunter_eV"], -19.262, places=3)
        combined, elapsed = p._calculate_multiwfn_roots(
            executable, example / "D-pi-A.fchk", example / "D-pi-A.out", [1, 2],
            grid_quality=1, timeout=60, load_order="fchk_first",
        )
        self.assertLess(elapsed, 60)
        self.assertAlmostEqual(combined[1]["delta_r_angstrom"], values["delta_r_angstrom"], places=6)
        self.assertAlmostEqual(combined[1]["Sr"], values["Sr"], places=6)
        self.assertAlmostEqual(combined[2]["delta_r_angstrom"], 5.003988, places=5)
        self.assertAlmostEqual(combined[2]["Sr"], 0.65, places=4)
        self.assertAlmostEqual(combined[2]["lambda_index"], 0.466892, places=5)
        out_first = p.calculate_multiwfn_t1_descriptors(
            executable, example / "D-pi-A.fchk", example / "D-pi-A.out", 1,
            grid_quality=1, timeout=60, load_order="out_first",
        )
        self.assertEqual(out_first, values)

    def test_gui_exposes_multiwfn_path_grid_and_batch_action(self):
        from tkinter import Tk

        root = Tk()
        root.withdraw()
        gui = dft_gui.DFTGui(root)
        self.addCleanup(root.destroy)
        self.assertEqual(gui.td_method_var.get(), "M062X")
        self.assertEqual(gui.td_basis_var.get(), gui.config["quantum_chemistry"]["td_basis"])
        self.assertEqual(gui.nstates_var.get(), "6")
        self.assertEqual(gui.td_spin_mode_var.get(), gui.config["quantum_chemistry"]["td_spin_mode"])
        self.assertEqual(gui.td_tda_var.get(), gui.config["quantum_chemistry"].get("td_approximation") == "TDA")
        self.assertFalse(hasattr(gui, "batch_multiwfn_button"))
        self.assertTrue(gui.multiwfn_tab.winfo_exists())
        self.assertTrue(gui.multiwfn_analyze_all_button.winfo_exists())
        self.assertTrue(gui.multiwfn_workers_combo.winfo_exists())
        self.assertTrue(gui.multiwfn_load_order_combo.winfo_exists())
        self.assertEqual(gui.multiwfn_load_order_var.get(), "先 .fchk，再 .out（推荐）")
        self.assertEqual(gui.multiwfn_workers_var.get(), "4")
        self.assertTrue(gui.multiwfn_tree.winfo_exists())
        gui.multiwfn_grid_quality_var.set("3 - 高")
        gui.multiwfn_workers_var.set("6")
        gui.multiwfn_load_order_var.set("先 .out，再 .fchk")
        self.assertTrue(gui.td_tda_checkbox.winfo_exists())
        self.assertTrue(gui.td_spin_combo.winfo_exists())
        self.assertTrue(gui.td_nstates_entry.winfo_exists())
        self.assertTrue(gui.td_method_entry.winfo_exists())
        self.assertTrue(gui.td_iop_entry.winfo_exists())
        gui.td_tda_var.set(True)
        gui.td_spin_mode_var.set("50-50")
        gui.nstates_var.set("9")
        gui.td_method_var.set("CAM-B3LYP")
        gui.td_basis_var.set("def2SVP")
        gui.td_iop_9_40_var.set("6")
        executable = p.resolve_multiwfn_executable(self.config)
        gui.multiwfn_executable_var.set(str(executable))
        saved = gui._collect_config()
        self.assertEqual(saved["multiwfn"]["grid_quality"], 3)
        self.assertEqual(saved["multiwfn"]["workers"], 6)
        self.assertEqual(saved["multiwfn"]["load_order"], "out_first")
        self.assertFalse(saved["multiwfn"].get("run_on_cluster", False))
        self.assertEqual(Path(saved["multiwfn"]["executable"]), executable)
        self.assertEqual(saved["quantum_chemistry"]["td_approximation"], "TDA")
        self.assertEqual(saved["quantum_chemistry"]["td_spin_mode"], "50-50")
        self.assertEqual(saved["quantum_chemistry"]["td_nstates"], 9)
        self.assertEqual(saved["quantum_chemistry"]["td_method"], "CAM-B3LYP")
        self.assertEqual(saved["quantum_chemistry"]["td_basis"], "def2SVP")
        self.assertEqual(saved["quantum_chemistry"]["td_iop_9_40"], 6)
        gui.td_iop_9_40_var.set("100")
        with self.assertRaisesRegex(ValueError, "threshold exponent"):
            gui._collect_config()

    def test_standalone_multiwfn_pairs_files_and_writes_results(self):
        out_a = self.root / "PT-1" / "td.out"
        fchk_a = self.root / "PT-1" / "td.fchk"
        out_b = self.root / "PT-2" / "td.out"
        fchk_b = self.root / "PT-2" / "td.fchk"
        for path in (out_a, fchk_a, out_b, fchk_b):
            path.parent.mkdir(parents=True, exist_ok=True)
        out_a.write_text(GAUSSIAN_OUTPUT, encoding="utf-8")
        out_b.write_text(GAUSSIAN_OUTPUT.replace("1.2500", "1.4500"), encoding="utf-8")
        fchk_a.write_text("formatted checkpoint A", encoding="utf-8")
        fchk_b.write_text("formatted checkpoint B", encoding="utf-8")
        pairs, missing_out, missing_fchk = p.pair_multiwfn_files([out_a, out_b], [fchk_a, fchk_b])
        self.assertEqual(pairs, [(out_a.resolve(), fchk_a.resolve()), (out_b.resolve(), fchk_b.resolve())])
        self.assertEqual(missing_out, [])
        self.assertEqual(missing_fchk, [])
        with patch.object(
            p,
            "_calculate_multiwfn_roots",
            side_effect=[
                multiwfn_root_result(multiwfn_metrics(1.11, 0.21)),
                multiwfn_root_result(multiwfn_metrics(1.22, 0.32)),
            ],
        ) as calculate:
            progress = []
            result = p.analyze_multiwfn_files(
                pairs, self.config, output_dir=self.root / "multiwfn_results",
                workers=1, progress_callback=progress.append,
            )
        self.assertEqual(calculate.call_count, 2)
        self.assertEqual(result["counts"]["complete"], 2)
        self.assertEqual(progress[0]["processed"], 0)
        self.assertEqual(progress[-1]["processed"], 2)
        self.assertTrue(
            all(left["processed"] <= right["processed"] for left, right in zip(progress, progress[1:]))
        )
        self.assertEqual(progress[-1]["phase"], "complete")
        self.assertEqual(progress[-1]["counts"]["complete"], 2)
        self.assertTrue(Path(result["csv"]).is_file())
        with Path(result["csv"]).open(encoding="utf-8-sig", newline="") as handle:
            rows = list(csv.DictReader(handle))
        self.assertEqual(rows[0]["triplet_delta_r_angstrom"], "1.11")
        self.assertEqual(rows[1]["triplet_Sr"], "0.32")
        for key in ("HOMO_eV", "LUMO_eV", "HOMO_LUMO_gap_eV"):
            self.assertNotIn(key, rows[0])
            self.assertNotIn(key, result["rows"][0])
        with patch.object(p, "_calculate_multiwfn_roots") as calculate_cached:
            cached = p.analyze_multiwfn_files(pairs, self.config, output_dir=self.root / "multiwfn_results")
        calculate_cached.assert_not_called()
        self.assertEqual(cached["counts"]["cached"], 2)
        with patch.object(p, "_calculate_multiwfn_roots", return_value=multiwfn_root_result(multiwfn_metrics(1.31, 0.41))):
            selected = p.analyze_multiwfn_files(
                [pairs[0]], self.config, output_dir=self.root / "multiwfn_results", force=True
            )
        self.assertEqual(len(selected["rows"]), 1)
        self.assertEqual(selected["rows"][0]["triplet_delta_r_angstrom"], 1.31)
        with patch.object(p, "_calculate_multiwfn_roots", return_value=multiwfn_root_result()) as calculate:
            switched = p.analyze_multiwfn_files(
                pairs, self.config, output_dir=self.root / "multiwfn_results", load_order="out_first",
            )
        self.assertEqual(calculate.call_count, 2)
        self.assertEqual(switched["counts"]["cached"], 0)
        self.assertTrue(all(row["load_order"] == "out_first" for row in switched["rows"]))
        self.assertTrue(all(call.kwargs["load_order"] == "out_first" for call in calculate.call_args_list))

    def test_standalone_multiwfn_batches_separate_tables_and_reuse_only_matching_cache(self):
        pairs = []
        for name in ("first", "second"):
            out = self.root / name / "td.out"
            out.parent.mkdir()
            out.write_text(GAUSSIAN_OUTPUT, encoding="utf-8")
            fchk = out.with_suffix(".fchk")
            fchk.write_text("formatted checkpoint", encoding="utf-8")
            pairs.append((out, fchk))
        with patch.object(p, "_calculate_multiwfn_roots", return_value=multiwfn_root_result()) as calculate:
            first = p.analyze_multiwfn_files([pairs[0]], self.config)
            original_csv = Path(first["csv"]).read_bytes()
            second = p.analyze_multiwfn_files([pairs[1]], self.config)
            third = p.analyze_multiwfn_files([pairs[0]], self.config)
        self.assertEqual(calculate.call_count, 2)
        self.assertEqual(third["counts"]["cached"], 1)
        folders = {item["output_dir"] for item in (first, second, third)}
        self.assertEqual(len(folders), 3)
        self.assertEqual(Path(first["csv"]).read_bytes(), original_csv)
        for result, expected in ((first, "first"), (second, "second"), (third, "first")):
            with Path(result["csv"]).open(encoding="utf-8-sig") as handle:
                rows = list(csv.DictReader(handle))
            self.assertEqual(len(rows), 1)
            self.assertEqual(rows[0]["molecule_name"], expected)
            self.assertEqual(Path(result["output_dir"]).parent, self.root / "multiwfn_results")
            self.assertTrue(list(Path(result["output_dir"]).glob("*.multiwfn.json")))
        self.assertFalse((self.root / "multiwfn_results" / "multiwfn_results.csv").exists())

    def test_standalone_multiwfn_runs_pairs_concurrently_and_reports_active_workers(self):
        pairs = []
        for index in range(3):
            output = self.root / f"PT-{index + 1}" / "td.out"
            fchk = output.with_suffix(".fchk")
            output.parent.mkdir(parents=True)
            output.write_text(GAUSSIAN_OUTPUT, encoding="utf-8")
            fchk.write_text(f"checkpoint {index}", encoding="utf-8")
            pairs.append((output, fchk))

        guard = threading.Lock()
        barrier = threading.Barrier(3)
        running = 0
        peak_running = 0

        def slow_descriptors(*args, **kwargs):
            nonlocal running, peak_running
            with guard:
                running += 1
                peak_running = max(peak_running, running)
            try:
                barrier.wait(timeout=3)
                time.sleep(0.03)
                return multiwfn_root_result()
            finally:
                with guard:
                    running -= 1

        progress = []
        with patch.object(p, "_calculate_multiwfn_roots", side_effect=slow_descriptors):
            result = p.analyze_multiwfn_files(
                pairs, self.config, output_dir=self.root / "parallel_results",
                workers=3, progress_callback=progress.append,
            )
        self.assertEqual(peak_running, 3)
        self.assertEqual(result["counts"], {"complete": 3, "cached": 0, "failed": 0})
        self.assertTrue(any(len(event.get("active", [])) == 3 for event in progress))
        self.assertEqual(progress[-1]["phase"], "complete")

    def test_standalone_multiwfn_pair_matching_reports_unmatched_files(self):
        out = self.root / "td.out"
        fchk = self.root / "other.fchk"
        extra_fchk = self.root / "third.fchk"
        out.write_text("", encoding="utf-8")
        fchk.write_text("", encoding="utf-8")
        extra_fchk.write_text("", encoding="utf-8")
        pairs, unmatched_out, unmatched_fchk = p.pair_multiwfn_files([out], [fchk, extra_fchk])
        self.assertEqual(pairs, [])
        self.assertEqual(unmatched_out, [out.resolve()])
        self.assertEqual(unmatched_fchk, [fchk.resolve(), extra_fchk.resolve()])

    def test_standalone_multiwfn_keeps_partial_results_and_reports_pair_failures(self):
        bad_out = self.root / "PT-bad" / "td.out"
        bad_fchk = bad_out.with_suffix(".fchk")
        good_out = self.root / "PT-good" / "td.out"
        good_fchk = good_out.with_suffix(".fchk")
        for path in (bad_out, bad_fchk, good_out, good_fchk):
            path.parent.mkdir(parents=True, exist_ok=True)
        bad_out.write_text("Sender: LSF System <admin@cluster>\n", encoding="utf-8")
        bad_fchk.write_text("not empty", encoding="utf-8")
        good_out.write_text(GAUSSIAN_OUTPUT, encoding="utf-8")
        good_fchk.write_text("valid formatted checkpoint", encoding="utf-8")
        progress = []
        with patch.object(p, "_calculate_multiwfn_roots", return_value=multiwfn_root_result()):
            result = p.analyze_multiwfn_files(
                [(bad_out, bad_fchk), (good_out, good_fchk)],
                self.config,
                output_dir=self.root / "partial_results",
                progress_callback=progress.append,
            )
        self.assertEqual(result["counts"], {"complete": 1, "cached": 0, "failed": 1})
        self.assertEqual([row["status"] for row in result["rows"]], ["failed", "complete"])
        self.assertTrue(Path(result["csv"]).is_file())
        self.assertEqual(progress[-2]["processed"], 2)
        self.assertEqual(progress[-1]["phase"], "complete")
        self.assertIn("LSF scheduler report", result["rows"][0]["message"])

    def test_multiwfn_filters_lsf_reports_and_preserves_numeric_gaussian_names(self):
        scheduler = self.root / "123.out"
        scheduler.write_text("Sender: LSF System <admin@cluster>\nSubject: Job 123: <PT-1> Done\n", encoding="utf-8")
        gaussian = self.root / "456.out"
        gaussian.write_text(GAUSSIAN_OUTPUT, encoding="utf-8")
        fchk = gaussian.with_suffix(".fchk")
        fchk.write_text("checkpoint", encoding="utf-8")
        self.assertTrue(p.is_lsf_job_output(scheduler))
        self.assertFalse(p.is_lsf_job_output(gaussian))
        pairs, unmatched, _ = p.pair_multiwfn_files([scheduler, gaussian], [fchk])
        self.assertEqual(pairs, [(gaussian.resolve(), fchk.resolve())])
        self.assertEqual(unmatched, [])
        actual = APP / "runs" / "PT-1" / "12320316.out"
        self.assertTrue(p.is_lsf_job_output(actual))

    def test_multiwfn_mixed_spins_use_lowest_energy_actual_root_numbers(self):
        out = self.root / "mixed.out"
        fchk = out.with_suffix(".fchk")
        # No orbital energies are needed for electron-excitation analysis.
        out.write_text(
            "Excited State 1: Triplet-A 2.5000 eV\n"
            "Excited State 2: Singlet-A 3.2000 eV\n"
            "Excited State 3: Singlet-A 3.1000 eV\n"
            "Excited State 4: Triplet-A 2.1000 eV\n"
            "Normal termination of Gaussian\n", encoding="utf-8",
        )
        fchk.write_text("checkpoint", encoding="utf-8")
        output_dir = self.root / "mixed_results"
        with patch.object(p, "_calculate_multiwfn_roots", return_value=(
            {3: multiwfn_metrics(2.0, 0.4), 4: multiwfn_metrics(3.0, 0.5)}, 1.0
        )) as calc, patch.object(p, "_parse_multiwfn_delta_r", side_effect=lambda _text, state: float(state)):
            result = p.analyze_multiwfn_files([(out, fchk)], self.config, output_dir=output_dir)
        self.assertEqual([call.args[3] for call in calc.call_args_list], [[3, 4]])
        row = result["rows"][0]
        self.assertEqual(row["singlet_analysis_state"], 3)
        self.assertEqual(row["triplet_analysis_state"], 4)
        self.assertEqual(row["singlet_delta_r_angstrom"], 2.0)
        self.assertEqual(row["triplet_delta_r_angstrom"], 3.0)
        self.assertNotIn("analysis_spin", row)
        self.assertTrue(p._multiwfn_complete_metrics(row))
        with Path(result["csv"]).open(encoding="utf-8-sig", newline="") as handle:
            exported = next(csv.DictReader(handle))
        self.assertEqual(exported["singlet_Sr"], "0.4")
        self.assertEqual(exported["triplet_lambda_index"], "0.422254")
        self.assertFalse(p.MULTIWFN_ORBITAL_FIELDS.intersection(exported))

        # Old/incomplete caches must not suppress a new full descriptor run.
        sidecar = next(output_dir.glob("*.multiwfn.json"))
        old = json.loads(sidecar.read_text(encoding="utf-8"))
        old.pop("schema_version")
        old["HOMO_eV"] = -5.0
        sidecar.write_text(json.dumps(old), encoding="utf-8")
        Path(result["json"]).write_text(json.dumps([old]), encoding="utf-8")
        with patch.object(p, "_calculate_multiwfn_roots", return_value=multiwfn_root_result()) as calc:
            updated = p.analyze_multiwfn_files([(out, fchk)], self.config, output_dir=output_dir)
        self.assertEqual(calc.call_count, 1)
        self.assertFalse(p.MULTIWFN_ORBITAL_FIELDS.intersection(updated["rows"][0]))
        self.assertNotIn("HOMO_eV", json.loads(sidecar.read_text(encoding="utf-8")))

    def test_multiwfn_singlet_only_and_invalid_metrics(self):
        parsed = {"singlet_roots": [{"state": 2, "energy_ev": 3.0}], "triplet_roots": []}
        with patch.object(p, "_calculate_multiwfn_roots", return_value=multiwfn_root_result()):
            record = p._calculate_multiwfn_states(Path("exe"), Path("fchk"), Path("out"), parsed,
                                                 grid_quality=1, timeout=10)
        self.assertEqual(record["analysis_spin"], "singlet")
        self.assertEqual(record["analysis_state"], 2)
        self.assertNotIn("triplet_Sr", record)
        with patch.object(p, "_calculate_multiwfn_roots", return_value=multiwfn_root_result(multiwfn_metrics(sr=float("nan")))):
            with self.assertRaises(p.PipelineError):
                p._calculate_multiwfn_states(Path("exe"), Path("fchk"), Path("out"), parsed,
                                            grid_quality=1, timeout=10)

    def test_gui_standalone_multiwfn_import_and_batch_action(self):
        from tkinter import Tk

        root = Tk()
        root.withdraw()
        gui = dft_gui.DFTGui(root)
        self.addCleanup(root.destroy)
        out = self.root / "PT-9" / "td.out"
        fchk = self.root / "PT-9" / "td.fchk"
        out.parent.mkdir(parents=True)
        out.write_text(GAUSSIAN_OUTPUT, encoding="utf-8")
        fchk.write_text("formatted checkpoint", encoding="utf-8")
        gui._add_multiwfn_paths([out, fchk])
        lsf = out.parent / "123.out"
        lsf.write_text("Sender: LSF System <admin@cluster>\n", encoding="utf-8")
        gui._add_multiwfn_paths([lsf])
        self.assertNotIn(lsf, gui.multiwfn_imported_out)
        self.assertEqual(len(gui.multiwfn_pairs), 1)
        self.assertEqual(gui.multiwfn_tree.item("0", "values")[3], "ready")

        result_payload = {
            "rows": [{
                "out_file": str(out.resolve()), "status": "complete", "analysis_state": 1,
                "triplet_analysis_state": 1, "triplet_delta_r_angstrom": 1.4,
                "triplet_Sr": 0.55,
            }],
            "counts": {"complete": 1, "cached": 0, "failed": 0},
            "csv": str(self.root / "multiwfn_results.csv"),
        }
        class FinishedProcess:
            pid = 99001

            @staticmethod
            def poll():
                return 0

        gui.password_var.set("secret-that-must-not-be-copied")
        gui.multiwfn_output_dir_var.set(str(self.root / "multiwfn_results"))
        gui.multiwfn_load_order_var.set("先 .out，再 .fchk")
        with patch.object(dft_gui.subprocess, "Popen", return_value=FinishedProcess()) as spawn, patch.object(
            p, "analyze_multiwfn_files", side_effect=AssertionError("standalone calculations must use a worker process")
        ):
            gui._analyze_multiwfn_imports(False)
            self.assertFalse(gui.busy)
            self.assertEqual(str(gui.submit_button.cget("state")), "normal")
            task = gui.multiwfn_job
            self.assertIsNotNone(task)
            output_dir = Path(task["output_dir"])
            self.assertEqual(output_dir.parent, self.root / "multiwfn_results")
            self.assertTrue(output_dir.name.startswith("batch_"))
            self.assertEqual(output_dir, Path(task["task_dir"]))
            self.assertEqual(gui.multiwfn_last_output_dir, output_dir)
            config_path = Path(task["task_dir"]) / "config.json"
            child_config = json.loads(config_path.read_text(encoding="utf-8"))
            self.assertNotIn("_password", child_config["remote"])
            self.assertNotIn("password", child_config["remote"])
            self.assertEqual(child_config["multiwfn"]["load_order"], "out_first")
            command = spawn.call_args.args[0]
            options = spawn.call_args.kwargs
            self.assertIn("--pairs-json", command)
            self.assertIn("--progress-file", command)
            self.assertIn("--workers", command)
            self.assertEqual(command[command.index("--output-dir") + 1], str(output_dir))
            self.assertEqual(command[command.index("--cache-dir") + 1], str(self.root / "multiwfn_results" / ".cache"))
            self.assertEqual(command[command.index("--load-order") + 1], "out_first")
            self.assertNotIn("DFT_CLUSTER_PASSWORD", options["env"])
            self.assertTrue(gui.multiwfn_progress_window.winfo_exists())
            self.assertIsNone(gui.multiwfn_progress_window.grab_current())
            gui._update_multiwfn_progress_window({
                "processed": 0, "total": 1, "counts": {}, "active": ["PT-9"],
                "elapsed_seconds": 1,
            })
            active_row = gui.multiwfn_window_active_tree.get_children()[0]
            self.assertEqual(gui.multiwfn_window_active_tree.item(active_row, "values"), ("PT-9", "分析中"))
            p.write_json_atomic(Path(task["progress_path"]), {
                "phase": "complete", "processed": 1, "total": 1,
                "counts": {"complete": 1, "cached": 0, "failed": 0},
                "current": "PT-9", "current_status": "complete", "latest_row": result_payload["rows"][0],
                "elapsed_seconds": 1,
            })
            p.write_json_atomic(Path(task["output_dir"]) / "multiwfn_results.json", result_payload["rows"])
            gui._poll_multiwfn_analysis(task["id"])
        self.assertEqual(gui.multiwfn_tree.item("0", "values")[3], "complete")
        self.assertEqual(
            gui.multiwfn_tree.set("0", "triplet_delta_r_angstrom"), "1.4"
        )
        self.assertIsNone(gui.multiwfn_job)
        with patch.object(dft_gui.os, "startfile") as open_folder:
            gui._open_multiwfn_output_dir()
        open_folder.assert_called_once_with(output_dir)
        self.assertIn("已分析", gui.multiwfn_window_status_var.get())
        dual = {"out_file": str(out.resolve()), "status": "complete", "analysis_state": 1,
                "singlet_analysis_state": 3, "triplet_analysis_state": 1, "singlet_Sr": 0.4,
                "triplet_Sr": 0.5, "Sr": 0.5}
        gui._populate_multiwfn_results([dual])
        self.assertEqual(gui.multiwfn_tree.set("0", "singlet_Sr"), "0.4")
        self.assertEqual(gui.multiwfn_tree.set("0", "triplet_Sr"), "0.5")

    def test_multiwfn_cli_accepts_worker_count(self):
        args = p.build_parser().parse_args([
            "analyze-multiwfn-files", "--pairs-json", "pairs.json", "--workers", "6"
        ])
        self.assertEqual(args.workers, 6)
        args = p.build_parser().parse_args(["analyze-multiwfn-files", "--load-order", "out_first"])
        self.assertEqual(args.load_order, "out_first")
        with self.assertRaises(SystemExit):
            p.build_parser().parse_args(["analyze-multiwfn", "--load-order", "out_first"])

    def test_multiwfn_batch_updates_metrics_and_reuses_current_sidecar(self):
        directory = self.make_state(batch="multiwfn_batch")
        molecule_dir = directory / "collected" / "PT-5"
        molecule_dir.mkdir(parents=True)
        (molecule_dir / "s0.out").write_text(
            GAUSSIAN_OUTPUT + "Excited State 3: Singlet-A 3.2000 eV\n", encoding="utf-8"
        )
        (molecule_dir / "s0.chk").write_text("binary checkpoint", encoding="utf-8")
        (molecule_dir / "s0.fchk").write_text("formatted checkpoint", encoding="utf-8")
        state_path = directory / ".pipeline_state.json"
        state = p.read_state(state_path)
        state["jobs"]["PT-5"]["s0"].update(last_status="DONE", collection_complete=True)
        p.write_state(state_path, state)
        args = argparse.Namespace(
            batch_id="multiwfn_batch", ids=None, force=False,
            grid_quality=None, timeout=None, executable=None,
        )
        with patch.object(
            p,
            "_calculate_multiwfn_roots",
            return_value=multiwfn_root_result(),
        ) as calculate, redirect_stdout(io.StringIO()):
            first_counts = p.analyze_multiwfn_batch(args, self.config)
        self.assertEqual(first_counts["complete"], 1)
        self.assertEqual(calculate.call_count, 1)
        with (directory / "results_merged.csv").open(encoding="utf-8-sig", newline="") as handle:
            row = next(csv.DictReader(handle))
        self.assertAlmostEqual(float(row["HOMO_eV"]), -0.25 * p.HARTREE_TO_EV)
        self.assertAlmostEqual(float(row["LUMO_eV"]), -0.05 * p.HARTREE_TO_EV)
        self.assertEqual(float(row["triplet_delta_r_angstrom"]), 1.82)
        self.assertEqual(float(row["triplet_Sr"]), 0.61)
        self.assertIn("complete", row["multiwfn_status"])
        analysis = json.loads((molecule_dir / "multiwfn_analysis.json").read_text(encoding="utf-8"))
        self.assertTrue(p._multiwfn_complete_metrics(analysis))
        self.assertEqual(analysis["multiwfn_wavefunction_loads"], 1)
        self.assertGreater(analysis["multiwfn_wall_seconds"], 0)
        self.assertFalse(p.MULTIWFN_ORBITAL_FIELDS.intersection(analysis))
        self.assertEqual(float(row["triplet_lambda_index"]), 0.422254)
        self.assertEqual(float(row["singlet_lambda_index"]), 0.422254)
        selected_summary = dft_gui.gaussian_summary_rows([molecule_dir / "s0.out"], directory)
        self.assertEqual(selected_summary[0]["delta_r_angstrom"], 1.82)
        self.assertEqual(selected_summary[0]["hole_electron_overlap"], 0.61)
        self.assertEqual(selected_summary[0]["singlet_analysis_state"], 3)

        with patch.object(p, "_calculate_multiwfn_roots") as calculate, redirect_stdout(io.StringIO()):
            second_counts = p.analyze_multiwfn_batch(args, self.config)
        self.assertEqual(second_counts["cached"], 1)
        calculate.assert_not_called()

    def test_multiwfn_cache_depends_on_td_not_ground_state_orbitals(self):
        directory = self.make_state(batch="multiwfn_stepwise")
        molecule_dir = directory / "collected" / "PT-5"
        molecule_dir.mkdir(parents=True)
        (molecule_dir / "sp.out").write_text(GAUSSIAN_OUTPUT, encoding="utf-8")
        (molecule_dir / "td.out").write_text(GAUSSIAN_OUTPUT, encoding="utf-8")
        (molecule_dir / "td.chk").write_text("binary checkpoint", encoding="utf-8")
        (molecule_dir / "td.fchk").write_text("formatted checkpoint", encoding="utf-8")
        state_path = directory / ".pipeline_state.json"
        state = p.read_state(state_path)
        state["jobs"]["PT-5"]["s0"]["last_status"] = "EXIT"
        state["jobs"]["PT-5"].update({
            stage: {"job_id": str(index), "last_status": "DONE"}
            for index, stage in enumerate(("opt", "sp", "td"), start=1)
        })
        p.write_state(state_path, state)
        args = argparse.Namespace(
            batch_id="multiwfn_stepwise", ids=None, force=False,
            grid_quality=None, timeout=None, executable=None,
        )
        with patch.object(
            p,
            "_calculate_multiwfn_roots",
            return_value=multiwfn_root_result(),
        ) as calculate, redirect_stdout(io.StringIO()):
            p.analyze_multiwfn_batch(args, self.config)
        analysis_path = molecule_dir / "multiwfn_analysis.json"
        analysis = json.loads(analysis_path.read_text(encoding="utf-8"))
        self.assertFalse(p.MULTIWFN_ORBITAL_FIELDS.intersection(analysis))

        (molecule_dir / "sp.out").write_text(GAUSSIAN_OUTPUT + "\n", encoding="utf-8")
        with patch.object(
            p,
            "_calculate_multiwfn_roots",
            return_value=multiwfn_root_result(),
        ) as calculate, redirect_stdout(io.StringIO()):
            p.analyze_multiwfn_batch(args, self.config)
        calculate.assert_not_called()

        (molecule_dir / "td.out").write_text(GAUSSIAN_OUTPUT + "\n", encoding="utf-8")
        with patch.object(p, "_calculate_multiwfn_roots", return_value=multiwfn_root_result()) as calculate, redirect_stdout(io.StringIO()):
            p.analyze_multiwfn_batch(args, self.config)
        self.assertEqual(calculate.call_count, 1)

    def test_summary_sums_selected_jobs_without_counting_same_file_twice(self):
        combined = APP / "runs" / "PT-1" / "s0.out"
        separate = APP / "runs" / "PT-1" / "opt.out"
        rows = dft_gui.gaussian_summary_rows([combined, separate, combined])
        self.assertEqual(len(rows), 1)
        self.assertAlmostEqual(rows[0]["optimization_elapsed_seconds"], 6179.4 + 1433.6)
        self.assertAlmostEqual(rows[0]["frequency_elapsed_seconds"], 689.8 + 677.3)
        self.assertAlmostEqual(rows[0]["total_elapsed_seconds"], 4143.3 + 6856.7)

    def test_summary_missing_timing_is_blank_and_unclassified_timing_is_retained(self):
        output = self.root / "custom.out"
        output.write_text("Normal termination of Gaussian\n", encoding="utf-8")
        self.assertEqual(dft_gui.gaussian_summary_rows([output])[0]["total_elapsed_seconds"], "")
        output.write_text(
            "Job cpu time: 2 days 3 hours 4 minutes 5.6 seconds.\n"
            "Elapsed time: 1 days 2 hours 3 minutes 4.5 seconds.\n",
            encoding="utf-8",
        )
        row = dft_gui.gaussian_summary_rows([output])[0]
        self.assertEqual(row["total_elapsed_seconds"], 93784.5)
        self.assertNotIn("total_cpu_time_seconds", row)
        self.assertEqual(p.parse_gaussian_summary(output)["total_cpu_time_seconds"], 183845.6)

    def test_result_file_mapping_and_selected_remote_download(self):
        from tkinter import Tk

        root = Tk()
        root.withdraw()
        gui = dft_gui.DFTGui(root)
        gui.work_root_var.set(str(self.root))
        self.addCleanup(root.destroy)
        relative = "batches/screen_01/collected/PT-5/td.fchk"
        molecule_folder = dft_gui.molecule_folder_for_remote_result(relative, self.root)
        self.assertEqual(molecule_folder, self.root / "batches" / "screen_01" / "PT-5")

        def fake_download(_config, _remote_path, destination, progress_callback=None):
            destination.write_bytes(b"x" * 100)
            if progress_callback:
                progress_callback(20, 100)
                progress_callback(65, 100)
            return result()

        entry = {
            "remote": True,
            "relative": relative,
            "remote_path": "/cluster/runs/" + relative,
            "category": "Formatted checkpoint",
            "size_bytes": 100,
        }
        progress = []
        with patch.object(cluster_access, "download_file", side_effect=fake_download):
            paths = gui._download_entries([entry], self.config, lambda *event: progress.append(event))
        self.assertEqual(paths, [molecule_folder / "td.fchk"])
        self.assertEqual(paths[0].stat().st_size, 100)
        self.assertIn((20, 100, "td.fchk", 1, 1), progress)
        self.assertEqual(progress[-1], (100, 100, "td.fchk", 1, 1))
        gui._update_results_download_progress(*progress[1])
        self.assertEqual(float(gui.results_download_progressbar.cget("value")), 20.0)

    def test_gui_result_browser_scans_cluster_only_and_filters_file_type(self):
        from tkinter import Tk

        root = Tk()
        root.withdraw()
        gui = dft_gui.DFTGui(root)
        gui.work_root_var.set(str(self.root))
        self.addCleanup(root.destroy)
        batch_state = self.root / "batches" / "screen_01" / ".pipeline_state.json"
        batch_state.parent.mkdir(parents=True)
        batch_state.write_text("{}", encoding="utf-8")
        gui._refresh_result_batch_options()
        gui.results_batch_listbox.selection_set(0)
        gui.result_scan_type_vars[".err"].set(True)
        gui.result_scan_type_vars[".fchk"].set(True)
        local_molecule = self.root / "PT-5"
        local_molecule.mkdir()
        for name in ("s0.out", "s0.chk", "s0.fchk"):
            (local_molecule / name).write_text("artifact", encoding="utf-8")
        collected = self.root / "collected" / "PT-5"
        collected.mkdir(parents=True)
        (collected / "1234.out").write_text("scheduler log", encoding="utf-8")
        (collected / "1234.err").write_text("scheduler error", encoding="utf-8")

        def immediate_task(_label, worker, on_done=None):
            code, output = worker()
            if on_done:
                on_done(code, output)

        remote_output = (
            "/simulated/dft/batches/screen_01/PT-5/s0.out\t19\t1792512000.0\n"
            "/simulated/dft/batches/screen_01/PT-5/5678.err\t19\t1792512001.0\n"
            "/simulated/dft/batches/screen_01/PT-5/td.fchk\t19\t1792512002.0\n"
        )
        with patch.object(gui, "_config_for_action", return_value=self.config), patch.object(
            p, "run_remote", return_value=result(remote_output)
        ), patch.object(cluster_access, "connection_scope", return_value=nullcontext()), patch.object(
            gui, "_start_task", side_effect=immediate_task
        ):
            gui._scan_remote_results()
        self.assertEqual(
            set(gui.remote_result_entries),
            {
                "remote::batches/screen_01/PT-5/s0.out",
                "remote::batches/screen_01/PT-5/5678.err",
                "remote::batches/screen_01/PT-5/td.fchk",
            },
        )
        # Local artifacts are intentionally absent from the browser.
        self.assertNotIn(str((local_molecule / "s0.out").resolve()), gui.result_entries)
        self.assertEqual(len(gui.results_tree.get_children()), 3)
        s0_row = gui.results_tree.item("remote::batches/screen_01/PT-5/s0.out", "values")
        self.assertEqual(s0_row[0:3], ("PT-5", "s0", "s0.out"))
        td_row = gui.results_tree.item("remote::batches/screen_01/PT-5/td.fchk", "values")
        self.assertEqual(td_row[0:3], ("PT-5", "td", "td.fchk"))

        gui.result_type_var.set(next(label for label, suffix in dft_gui.RESULT_FILTERS.items() if suffix == ".err"))
        gui._refresh_results()
        visible = list(gui.result_entries)
        self.assertEqual(visible, ["remote::batches/screen_01/PT-5/5678.err"])
        self.assertEqual(gui.result_entries[visible[0]]["category"], "LSF Job stderr")

    def test_gaussview_opens_selected_output_and_summary_stays_in_batch_folder(self):
        from tkinter import Tk

        root = Tk()
        root.withdraw()
        gui = dft_gui.DFTGui(root)
        gui.work_root_var.set(str(self.root))
        self.addCleanup(root.destroy)
        executable = self.root / "gview.exe"
        executable.write_text("placeholder", encoding="utf-8")
        gui.gaussview_var.set(str(executable))
        output = self.root / "batches" / "screen_01" / "PT-1" / "s0.out"
        output.parent.mkdir(parents=True)
        source = APP / "runs" / "PT-1" / "s0.out"
        relative = "batches/screen_01/collected/PT-1/s0.out"
        remote_entry = {
            "remote": True,
            "relative": relative,
            "remote_path": "/simulated/dft/" + relative,
            "category": "Gaussian output",
            "size": "1.0 KB",
            "modified": "2026-10-21 12:00",
        }
        lsf_relative = "batches/screen_01/PT-1/5678.out"
        lsf_entry = {
            "remote": True,
            "relative": lsf_relative,
            "remote_path": "/simulated/dft/" + lsf_relative,
            "category": "LSF Job stdout",
            "size": "1.0 KB",
            "modified": "2026-10-21 12:00",
        }
        state_folder = self.root / "batches" / "screen_01"
        state_folder.mkdir(parents=True, exist_ok=True)
        (state_folder / ".pipeline_state.json").write_text(json.dumps({
            "jobs": {"PT-1": {"s0": {"job_id": "5678"}}}
        }), encoding="utf-8")
        remote_iid = "remote::" + relative
        gui.remote_result_entries = {
            remote_iid: remote_entry,
            "remote::" + lsf_relative: lsf_entry,
        }
        gui._refresh_results()
        gui.results_tree.selection_set(remote_iid)

        def fake_download(_config, remote_path, destination):
            if remote_path == remote_entry["remote_path"]:
                destination.write_bytes(source.read_bytes())
            elif remote_path == lsf_entry["remote_path"]:
                destination.write_text(
                    "Started at Mon Oct 19 16:59:40 2026.\n"
                    "Terminated at Mon Oct 19 17:04:44 2026.\n",
                    encoding="utf-8",
                )
            else:
                self.fail(f"Unexpected remote file download: {remote_path}")
            return result()

        def immediate_task(_label, worker, on_done=None):
            code, text = worker()
            if on_done:
                on_done(code, text)

        with patch.object(cluster_access, "download_file", side_effect=fake_download), patch.object(
            dft_gui.subprocess, "Popen"
        ) as popen, patch.object(gui, "_config_for_action", return_value=self.config), patch.object(
            gui, "_start_task", side_effect=immediate_task
        ):
            gui._open_selected_with_gaussview()
        popen.assert_called_once_with([str(executable.resolve()), str(output)], cwd=str(output.parent), close_fds=True)

        with patch.object(cluster_access, "download_file", side_effect=fake_download), patch.object(
            gui, "_config_for_action", return_value=self.config
        ), patch.object(gui, "_start_task", side_effect=immediate_task):
            gui._summarize_selected_outputs()
        summaries = list((self.root / "batches" / "screen_01").glob("results_summary_*.csv"))
        full_summary = next(path for path in summaries if "_terse_" not in path.name)
        terse_summary = next(path for path in summaries if "_terse_" in path.name)
        self.assertEqual(len(summaries), 2)
        with full_summary.open(encoding="utf-8-sig", newline="") as handle:
            row = next(csv.DictReader(handle))
        self.assertEqual(row["molecule_name"], "PT-1")
        self.assertEqual(row["triplet_6_eV"], "4.0603")
        self.assertEqual(row["lsf_job_count"], "1")
        self.assertEqual(row["lsf_run_to_done_duration"], "00:05:04")
        with terse_summary.open(encoding="utf-8-sig", newline="") as handle:
            terse = next(csv.DictReader(handle))
        self.assertEqual(terse["lsf_run_to_done_duration"], "00:05:04")
        self.assertNotIn("calculation_methods", terse)

    def test_batch_start_generates_new_timestamp_folder_even_if_old_batch_selected(self):
        from tkinter import Tk

        root = Tk()
        root.withdraw()
        gui = dft_gui.DFTGui(root)
        gui.work_root_var.set(str(self.root))
        self.addCleanup(root.destroy)
        gui.batch_id_var.set("curated_screen_01")
        batch_id = gui._batch_id(create=True)
        self.assertEqual(batch_id, "curated_screen_01")
        self.assertEqual(gui.batch_id_var.get(), "curated_screen_01")
        gui.batch_id_var.set("")
        generated = gui._batch_id(create=True)
        self.assertRegex(generated, r"^batch_\d{8}_\d{6}_[0-9a-f]{6}$")

    def test_stepwise_summary_uses_active_chain_and_ignores_old_failed_s0(self):
        directory = self.make_state(statuses={"PT-5": "EXIT"})
        state_path = directory / ".pipeline_state.json"
        state = p.read_state(state_path)
        local = directory / "PT-5"
        collected = directory / "collected" / "PT-5"
        collected.mkdir(parents=True)
        (collected / "s0.out").write_text("Error termination\n", encoding="utf-8")
        stage_outputs = {
            "opt": "SCF Done: E(RB3LYP) = -100.000000 A.U.\nFrequencies -- -8.0 10.0 25.0\nNormal termination of Gaussian\n",
            "sp": "SCF Done: E(RM062X) = -101.000000 A.U.\nAlpha occ. eigenvalues -- -0.80000 -0.24000\nAlpha virt. eigenvalues -- -0.04000 0.18000\nNormal termination of Gaussian\n",
            "td": "SCF Done: E(RM062X) = -101.000001 A.U.\nExcited State 1: Triplet-A 1.4000 eV 885.60 nm f=0.0000\nNormal termination of Gaussian\n",
        }
        for index, stage in enumerate(("opt", "sp", "td"), 1):
            job_id = str(1200 + index)
            required = {
                "opt": ("opt.out", "opt.chk", "opt.fchk"),
                "sp": ("sp.out", "sp.chk", "sp.fchk"),
                "td": ("td.out", "td.chk", "td.fchk"),
            }[stage]
            for name in required:
                (collected / name).write_text("checkpoint\n" if name.endswith((".chk", ".fchk")) else stage_outputs[stage], encoding="utf-8")
            state["jobs"]["PT-5"][stage] = {
                "job_id": job_id, "last_status": "DONE", "remote_dir": state["remote_root"] + "/PT-5",
                "collected_job_id": job_id, "collection_complete": True, "collected_at": "test",
            }
        p.write_state(state_path, state)
        with redirect_stdout(io.StringIO()):
            output = p.summarize_batch(argparse.Namespace(batch_id="test_batch"), self.config)
        with output.open(encoding="utf-8-sig", newline="") as handle:
            row = next(csv.DictReader(handle))

        self.assertEqual(row["calculation_status"], "complete_with_imaginary_frequencies")
        self.assertEqual(row["lsf_status"], "DONE")
        self.assertEqual(row["gaussian_error_termination"], "False")
        self.assertEqual(row["gaussian_termination_count"], "3")
        self.assertEqual(row["vertical_t1_eV"], "1.4")
        self.assertAlmostEqual(float(row["HOMO_eV"]), -0.24 * 27.211386245988)
        self.assertAlmostEqual(float(row["s0_last_scf_energy_hartree"]), -101.0)
        self.assertTrue(row["collection_complete"] == "True")
        self.assertTrue(row["output_file"].endswith("td.out"))
        self.assertTrue(row["fchk_file"].endswith("td.fchk"))
        self.assertEqual(row["imaginary_frequencies_cm-1"], "-8.0")

    def test_submit_records_ids_and_skips_previously_submitted_molecules(self):
        directory = self.make_state(statuses={"PT-5": "RUN", "new": "RUN"})
        state_path = directory / ".pipeline_state.json"
        state = p.read_state(state_path)
        state["jobs"].pop("new")
        p.write_state(state_path, state)
        args = argparse.Namespace(batch_id="test_batch", stage="s0", ids=None, force=False)
        script_holder = []

        def remote(config, command, timeout=60):
            if command == 'printf %s "$HOME"':
                return result("/simulated/home")
            script_holder.append(command)
            return result("@@START new\nJob <2099> is submitted to queue <short>.\n@@END new 0\n")

        with patch.object(p, "run_remote", side_effect=remote), patch.object(cluster_access, "upload_file", return_value=result()), redirect_stdout(io.StringIO()):
            p.submit(args, self.config)
            p.submit(args, self.config)
        self.assertEqual(len(script_holder), 1)
        self.assertNotIn("@@START PT-5", script_holder[0])
        self.assertIn("printf '%s %s\\n' '@@END new' \"$bsub_rc\"", script_holder[0])
        self.assertEqual(p.read_state(state_path)["jobs"]["new"]["s0"]["job_id"], "2099")
        expected_lsf = p.CUSTOM_LSF_TEMPLATE.read_bytes().decode("utf-8")
        expected_lsf = expected_lsf.replace(
            "#BSUB -J azide-COOMet2-T", "#BSUB -J new_s0"
        ).replace("INPUTFILE=azide-COOMet2-T.gjf", "INPUTFILE=s0.gjf")
        generated_lsf = (directory / "new" / "s0.lsf").read_text(encoding="utf-8")
        self.assertTrue(generated_lsf.startswith(expected_lsf.split("INPUTFILE=", 1)[0]))
        self.assertIn('formchk "$CHK" "$FCHK" || exit 1', generated_lsf)

    @unittest.skipUnless(Path("C:/Program Files/Git/bin/bash.exe").is_file(), "Git Bash is needed for shell integration")
    def test_submission_receipt_prevents_duplicate_bsub_after_lost_local_state(self):
        bash = "C:/Program Files/Git/bin/bash.exe"
        def posix_path(path):
            value = str(path.resolve()).replace("\\", "/")
            return "/" + value[0].lower() + value[2:]
        directory = self.root / "remote_job"
        directory.mkdir()
        (directory / "s0.lsf").write_text("# fake job\n", encoding="utf-8")
        (directory / "s0.gjf").write_text("initial input\n", encoding="utf-8")
        count_file = posix_path(directory / "bsub_count")
        fake_bsub = (
            "bsub() { count=0; [ ! -f " + count_file + " ] || count=$(cat " + count_file + "); "
            "count=$((count + 1)); printf '%s' \"$count\" > " + count_file + "; "
            "cat >/dev/null; printf 'Job <%s> is submitted to queue <short>.\\n' \"$((4240 + count))\"; }"
        )
        for index, force in enumerate((False, False, False, True)):
            if index == 2:
                (directory / "s0.gjf").write_text("edited input\n", encoding="utf-8")
            shell = "\n".join(["set -u", "had_error=0", fake_bsub,
                                  *p.submission_block(posix_path(directory), "PT-5", "s0", force=force),
                                  'exit "$had_error"'])
            run = subprocess.run([bash, "--noprofile", "--norc", "-c", shell], cwd=directory,
                                 encoding="utf-8", capture_output=True, timeout=10)
            self.assertEqual(run.returncode, 0, run.stdout + run.stderr)
            self.assertIn("@@END PT-5 0", run.stdout)
            self.assertEqual((directory / "bsub_count").read_text(), str(1 if index < 2 else index), run.stdout + run.stderr)
        self.assertEqual((directory / "bsub_count").read_text(), "3")
        self.assertIn("4243", (directory / ".dft_pipeline_s0_submission.receipt").read_text())

    def test_gui_batch_callbacks_and_unknown_status_stop(self):
        from tkinter import Tk
        root = Tk()
        root.withdraw()
        gui = dft_gui.DFTGui(root)
        gui.work_root_var.set(str(self.root))
        self.addCleanup(root.destroy)
        calls = []

        def fake_run(config, command, *args):
            calls.append((command, args))
            if command == "status":
                return 0, json.dumps([{"molecule_id": "PT-5", "job_id": "1234", "status": "DONE", "missing_checks": "0"}])
            return 0, "simulated " + command + "\n"

        with patch.object(gui, "_run_pipeline", side_effect=fake_run), patch.object(
            dft_gui.messagebox, "showerror", side_effect=lambda *args: print("GUI ERROR", *args, flush=True)
        ):
            gui._launch_batch_monitor(self.config, "gui_batch", APP / "molecules.csv", ["PT-5"], 0, 1, submit_first=True)
            deadline = time.monotonic() + 5
            while gui.busy and time.monotonic() < deadline:
                root.update()
                time.sleep(0.01)
            self.assertFalse(gui.busy)
        self.assertEqual([call[0] for call in calls], ["prepare", "submit", "status", "collect", "summarize"])
        self.assertEqual(calls[0][1].count("--ids"), 1)
        self.assertTrue((self.root / "batches/gui_batch/batch_config.json").is_file())
        self.assertNotIn("_password", (self.root / "batches/gui_batch/batch_config.json").read_text())

        calls.clear()
        self.make_state(batch="gui_unknown", statuses={"PT-5": "RUN"})
        def unknown(config, command, *args):
            calls.append(command)
            if command == "status":
                gui.batch_stop_event.set()
                return 0, json.dumps([{"molecule_id": "PT-5", "job_id": "1234", "status": "STATUS_UNKNOWN"}])
            return 0, ""

        with patch.object(gui, "_run_pipeline", side_effect=unknown), patch.object(
            dft_gui.messagebox, "showerror", side_effect=lambda *args: print("GUI ERROR", *args, flush=True)
        ):
            gui._launch_batch_monitor(self.config, "gui_unknown", None, [], 0, 1, submit_first=False)
            deadline = time.monotonic() + 5
            while gui.busy and time.monotonic() < deadline:
                root.update()
                time.sleep(0.01)
            self.assertFalse(gui.busy)
        self.assertNotIn("collect", calls)
        self.assertNotIn("summarize", calls)

    def test_gui_batch_selector_loads_saved_stage_statuses(self):
        from tkinter import Tk
        root = Tk()
        root.withdraw()
        gui = dft_gui.DFTGui(root)
        gui.work_root_var.set(str(self.root))
        self.addCleanup(root.destroy)
        self.make_state(batch="existing_batch", statuses={"PT-5": "RUN"})

        gui._refresh_batch_ids()
        self.assertIn("existing_batch", gui.job_batch_combo["values"])
        gui.batch_id_var.set("existing_batch")
        gui._on_batch_selected()
        values = gui.jobs_tree.item("existing_batch|PT-5|s0", "values")
        self.assertEqual(values[0], "1001")
        self.assertEqual(values[2], "RUN")
        self.assertIn("existing_batch", gui.batch_status_var.get())

    def test_gui_submit_button_uses_prepared_batch_without_regenerating(self):
        from tkinter import Tk
        root = Tk()
        root.withdraw()
        gui = dft_gui.DFTGui(root)
        gui.work_root_var.set(str(self.root))
        gui.batch_id_var.set("prepared_batch")
        self.addCleanup(root.destroy)
        self.make_state(batch="prepared_batch")
        launch = []
        with patch.object(gui, "_config_for_action", return_value=self.config), patch.object(
            gui, "_launch_free_energy_monitor", side_effect=lambda *args, **kwargs: launch.append((args, kwargs))
        ):
            gui.start_batch_workflow()
        args, kwargs = launch[0]
        self.assertEqual(args[1], "prepared_batch")
        self.assertIsNone(args[2])
        self.assertFalse(kwargs["submit_first"])
        self.assertEqual(gui.submit_button.cget("text"), "提交条件工作流")
        self.assertTrue(gui.batch_start_button.winfo_exists())

    def test_gui_deletes_only_selected_local_batch_after_confirmation(self):
        from tkinter import Tk
        root = Tk()
        root.withdraw()
        gui = dft_gui.DFTGui(root)
        gui.work_root_var.set(str(self.root))
        self.addCleanup(root.destroy)
        batch_dir = self.make_state(batch="delete_me")
        gui.refresh_job_batches()
        gui.job_batches_tree.selection_set("delete_me")
        with patch.object(dft_gui.messagebox, "askyesno", return_value=True) as confirm:
            gui.delete_local_batch()
        self.assertFalse(batch_dir.exists())
        confirm.assert_called_once()
        self.assertIn("不会取消或删除集群作业", confirm.call_args.args[1])

    def test_gui_scrollable_forms_accept_mousewheel_input(self):
        from tkinter import Tk, ttk

        root = Tk()
        gui = dft_gui.DFTGui(root)
        self.addCleanup(root.destroy)
        root.geometry("920x620+20+20")
        gui.notebook.select(gui.method_tab)
        root.update_idletasks()
        root.update()

        self.assertTrue(gui.method_tab.scrollbar.winfo_ismapped())
        entries = []

        def visit(parent):
            for child in parent.winfo_children():
                if isinstance(child, ttk.Entry):
                    entries.append(child)
                visit(child)

        visit(gui.method_tab.content)
        self.assertTrue(entries)
        before = gui.method_tab.canvas.yview()[0]
        entries[0].event_generate("<MouseWheel>", delta=-120)
        root.update()
        self.assertGreater(gui.method_tab.canvas.yview()[0], before)

    def test_gui_method_settings_collect_per_stage_solvent_and_dispersion(self):
        from tkinter import Tk

        root = Tk()
        root.withdraw()
        gui = dft_gui.DFTGui(root)
        self.addCleanup(root.destroy)
        gui.opt_solvent_model_var.set("SMD")
        gui.opt_solvent_var.set("ethanol")
        gui.opt_dispersion_var.set("GD3BJ")
        gui.sp_solvent_model_var.set("CPCM")
        gui.sp_solvent_var.set("methanol")
        gui.sp_dispersion_var.set("GD3")
        gui.td_solvent_model_var.set("PCM")
        gui.td_solvent_var.set("acetonitrile")
        gui.td_dispersion_var.set("")

        qc = gui._collect_config()["quantum_chemistry"]
        self.assertEqual(qc["optimization_solvent_model"], "SMD")
        self.assertEqual(qc["optimization_solvent"], "ethanol")
        self.assertEqual(qc["optimization_dispersion"], "GD3BJ")
        self.assertEqual(qc["single_point_solvent_model"], "CPCM")
        self.assertEqual(qc["single_point_solvent"], "methanol")
        self.assertEqual(qc["single_point_dispersion"], "GD3")
        self.assertEqual(qc["td_solvent_model"], "PCM")
        self.assertEqual(qc["td_solvent"], "acetonitrile")
        self.assertIsNone(qc["td_dispersion"])

    def test_gui_generate_changed_inputs_with_jobs_uses_new_batch_and_shows_path(self):
        from tkinter import Tk

        root = Tk()
        root.withdraw()
        gui = dft_gui.DFTGui(root)
        self.addCleanup(root.destroy)
        gui.work_root_var.set(str(self.root))
        gui.csv_var.set(str(PT5_CSV))
        gui.batch_id_var.set("old_batch")

        prepare_args = argparse.Namespace(csv=PT5_CSV, ids=["PT-5"], limit=None, batch_id="old_batch")
        with redirect_stdout(io.StringIO()):
            p.prepare(prepare_args, self.config)
        state_path = p.batch_directory(self.config, "old_batch") / ".pipeline_state.json"
        state = p.read_state(state_path)
        state["jobs"]["PT-5"] = {"s0": {"job_id": "12345"}}
        p.write_state(state_path, state)

        import copy
        changed = copy.deepcopy(self.config)
        changed["quantum_chemistry"]["td_solvent"] = "ethanol"
        calls = {}

        def immediate_task(_label, worker, callback=None):
            calls["result"] = worker()
            if callback:
                callback(*calls["result"])

        with patch.object(gui, "_config_for_action", return_value=changed), patch.object(
            gui, "_run_pipeline", return_value=(0, "Prepared 1 molecule(s); skipped 0 molecule(s) with submitted jobs; errors: 0")
        ) as run_pipeline, patch.object(gui, "_start_task", side_effect=immediate_task):
            gui.prepare_inputs()

        self.assertRegex(gui.batch_id_var.get(), r"^batch_\d{8}_\d{6}_[0-9a-f]{6}$")
        args = run_pipeline.call_args.args
        self.assertIn("--batch-id", args)
        self.assertIn(gui.batch_id_var.get(), args)
        self.assertIn(str(self.root / "batches" / gui.batch_id_var.get()), gui.prepare_output_var.get())

    @unittest.skip("the GUI redox experiment page was removed")
    def test_gui_redox_page_replaces_benchmark_and_passes_remote_source(self):
        from tkinter import Tk

        root = Tk()
        root.withdraw()
        gui = dft_gui.DFTGui(root)
        self.addCleanup(root.destroy)
        labels = [gui.notebook.tab(tab, "text") for tab in gui.notebook.tabs()]
        self.assertFalse(any("Benchmark" in label for label in labels))
        self.assertIn("电位路线测算", labels)
        page = gui.redox_page
        page.csv_var.set(str(PT5_CSV))
        page.source_var.set("复用集群优化输出")
        page.source_batch_var.set("screen_01")
        page.ids_var.set("PT-5 PT-1")
        with patch.object(page, "run") as run:
            page.generate()
        self.assertEqual(run.call_args.args, ("redox-prepare",))
        self.assertTrue(run.call_args.kwargs["require_auth"])
        arguments = run.call_args.kwargs["extra"]
        self.assertIn("--source-batch", arguments)
        self.assertIn("screen_01", arguments)
        self.assertIn("free_energy", arguments)
        self.assertIn("orbital", arguments)
        self.assertIn("PT-5", arguments)
        self.assertEqual(len(page.tabs.tabs()), 3)

    @unittest.skip("the GUI redox experiment page was removed")
    def test_gui_redox_orbital_baseline_generation_display_and_no_auth(self):
        from tkinter import Tk
        root = Tk()
        root.withdraw()
        gui = dft_gui.DFTGui(root)
        gui.work_root_var.set(str(self.root))
        self.addCleanup(root.destroy)
        page = gui.redox_page
        page.csv_var.set(str(PT5_CSV))
        page.batch_var.set("orbital_gui_test")
        page.source_dir_var.set(str(self.root))
        for key, variable in page.route_vars.items():
            variable.set(key == "orbital")
        with patch.object(page, "run") as run:
            page.generate()
        self.assertEqual(run.call_args.kwargs["extra"][2:4], ["--routes", "orbital"])
        self.assertNotIn("--orbital-output", run.call_args.kwargs["extra"])
        self.assertFalse(run.call_args.kwargs["require_auth"])
        self.assertFalse(page.orbital_reuse_var.get())
        page.ids_var.set("PT-5")
        page.orbital_reuse_var.set(True)
        page.orbital_outputs_var.set("PT-5=C:/saved/sp.out")
        with patch.object(page, "run") as run:
            page.generate()
        self.assertIn("--orbital-output", run.call_args.kwargs["extra"])
        self.assertIn("PT-5=C:/saved/sp.out", run.call_args.kwargs["extra"])
        self.assertFalse(run.call_args.kwargs["require_auth"])
        page.orbital_remote_var.set(True)
        page.orbital_outputs_var.set("PT-5=/saved/sp.out")
        with patch.object(page, "run") as run:
            page.generate()
        self.assertTrue(run.call_args.kwargs["require_auth"])
        self.assertIn("--orbital-output-remote", run.call_args.kwargs["extra"])
        page._populate({"tasks": [], "comparison": [{"molecule_id": "PT-5", "route": "orbital", "complete": True,
            "HOMO_eV": -5.2, "LUMO_eV": -3.1, "minus_HOMO_eV": 5.2, "minus_LUMO_eV": 3.1,
            "incremental_run_time": "0h 0m 0s", "total_run_time": "0h 0m 0s", "orbital_source": "saved/sp.out"}]})
        item = page.comparison_tree.get_children()[0]
        self.assertEqual(page.comparison_tree.set(item, "homo"), "-5.2000")
        self.assertEqual(page.comparison_tree.set(item, "gap"), "2.1000")
        self.assertEqual(page.comparison_tree.set(item, "source"), "saved/sp.out")
        batch = page.root()
        batch.mkdir(parents=True)
        (batch / "experiment.json").write_text(json.dumps({
            "tasks": [], "routes": ["orbital"],
            "config": {"quantum_chemistry": {"optimization_method": "B3LYP", "optimization_basis": "def2SVP"}},
        }), encoding="utf-8")
        (batch / "results.json").write_text(json.dumps({
            "batch_id": "orbital_gui_test", "tasks": [], "comparison": [{
                "molecule_id": "PT-5", "route": "orbital", "minus_HOMO_eV": 5.2,
                "minus_LUMO_eV": 3.1, "total_run_time": "0h 0m 0s", "orbital_output_reused": True,
            }],
        }), encoding="utf-8")
        page.comparison_tree.selection_set(item)
        page.generate_selected_brief_report()
        report_path = next(batch.glob("redox_brief_*.txt"))
        self.assertIn("分子 ID：PT-5", report_path.read_text(encoding="utf-8-sig"))
        self.assertIn("几何优化与频率：B3LYP/def2SVP", report_path.read_text(encoding="utf-8-sig"))
        with patch.object(gui, "_config_for_action", return_value=None) as config:
            page.run("redox-submit")
        config.assert_called_once_with(require_auth=False)

    def test_gui_has_no_redox_or_duplicate_batch_workflow_tabs(self):
        from tkinter import Tk
        root = Tk()
        root.withdraw()
        gui = dft_gui.DFTGui(root)
        self.addCleanup(root.destroy)
        labels = [gui.notebook.tab(tab, "text") for tab in gui.notebook.tabs()]
        self.assertFalse(any("电位路线测算" in label for label in labels))
        self.assertFalse(any("批次工作流" in label for label in labels))
        self.assertFalse(hasattr(gui, "redox_page"))
        self.assertTrue(gui.job_batch_combo.winfo_exists())
        self.assertTrue(gui.batch_delete_button.winfo_exists())
        for stage in p.FREE_ENERGY_STAGES:
            self.assertFalse(hasattr(gui, f"collect_{stage}_button"))

    def test_gui_workflow_buttons_and_result_summary_controls(self):
        from tkinter import Tk

        root = Tk()
        root.withdraw()
        gui = dft_gui.DFTGui(root)
        self.addCleanup(root.destroy)
        self.assertEqual(gui.integrated_submit_button.cget("style"), "Integrated.TButton")
        self.assertEqual(gui.collect_button.cget("style"), "Integrated.TButton")
        self.assertFalse(hasattr(gui, "batch_resume_button"))
        self.assertFalse(hasattr(gui, "results_local_summary_button"))
        self.assertTrue(gui.results_summary_button.winfo_exists())
        self.assertTrue(gui.summary_offline_var.get() is False)

    def test_gui_stage_collection_rebuilds_main_work_root_summary(self):
        from tkinter import Tk
        root = Tk()
        root.withdraw()
        gui = dft_gui.DFTGui(root)
        gui.work_root_var.set(str(self.root))
        self.addCleanup(root.destroy)
        calls = []

        def fake_run(config, command, *args):
            calls.append((command, args))
            if command == "status":
                return 0, "[]"
            return 0, "simulated " + command

        with patch.object(gui, "_config_for_action", return_value=self.config), patch.object(
            gui, "_run_pipeline", side_effect=fake_run
        ), patch.object(dft_gui.messagebox, "showerror", side_effect=lambda *args: None):
            gui.collect_stage("opt")
            deadline = time.monotonic() + 5
            while gui.busy and time.monotonic() < deadline:
                root.update()
                time.sleep(0.01)
            self.assertFalse(gui.busy)

        self.assertEqual([command for command, _ in calls], ["collect", "summarize"])
        self.assertIn("--refresh-status", calls[0][1])
        self.assertTrue(all("--batch-id" not in args for _, args in calls))

    def test_gui_stage_submission_forces_explicit_retry_of_recorded_job(self):
        from tkinter import Tk

        root = Tk()
        root.withdraw()
        gui = dft_gui.DFTGui(root)
        gui.work_root_var.set(str(self.root))
        self.addCleanup(root.destroy)
        self.make_state(batch="retry_batch", statuses={"PT-5": "EXIT"})
        gui.batch_id_var.set("retry_batch")
        gui.ids_var.set("PT-5")
        calls = []

        def immediate_task(_label, worker, callback=None):
            calls.append(worker())
            if callback:
                callback(*calls[-1])

        with patch.object(gui, "_config_for_action", return_value=self.config), patch.object(
            gui, "_run_pipeline", return_value=(0, "submitted PT-5 s0: LSF job 9001\n")
        ) as run_pipeline, patch.object(gui, "_cluster_command", return_value=result("No unfinished jobs found.\n")), patch.object(
            gui, "_start_task", side_effect=immediate_task
        ), patch.object(
            dft_gui.messagebox, "askyesno", return_value=True
        ), patch.object(gui, "refresh_jobs"):
            gui.submit_stage("s0")

        args = run_pipeline.call_args.args
        self.assertEqual(args[:3], (self.config, "submit", "--stage"))
        self.assertIn("--batch-id", args)
        self.assertIn("--ids", args)
        self.assertIn("PT-5", args)
        self.assertIn("--force", args)

    def test_gui_dependent_stage_prompt_warns_on_changed_parent_configuration(self):
        from tkinter import Tk

        root = Tk()
        root.withdraw()
        gui = dft_gui.DFTGui(root)
        gui.work_root_var.set(str(self.root))
        self.addCleanup(root.destroy)
        directory = self.make_state(batch="changed_parent")
        state = p.read_state(directory / ".pipeline_state.json")
        state["jobs"]["PT-5"]["s0_opt"] = {"job_id": "4567", "last_status": "DONE"}
        p.write_state(directory / ".pipeline_state.json", state)
        manifest_path = directory / "PT-5" / "manifest.json"
        manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
        manifest["calculation_settings"] = {"optimization_method": "OLD_METHOD"}
        manifest_path.write_text(json.dumps(manifest), encoding="utf-8")
        gui.batch_id_var.set("changed_parent")
        gui.ids_var.set("PT-5")
        prompts = []
        with patch.object(gui, "_config_for_action", return_value=self.config), patch.object(
            dft_gui.messagebox, "askyesno", side_effect=lambda _title, prompt: prompts.append(prompt) or False
        ):
            gui.submit_stage("td")
        self.assertTrue(prompts)
        self.assertIn("复用远端已有的父检查点", prompts[0])
        self.assertIn("父任务使用新设置", prompts[0])

    def test_gui_forced_retry_stops_if_matching_lsf_job_is_active(self):
        from tkinter import Tk

        root = Tk()
        root.withdraw()
        gui = dft_gui.DFTGui(root)
        self.addCleanup(root.destroy)
        previous_jobs = {"PT-5": {"job_id": "1234"}}
        with patch.object(gui, "_cluster_command", return_value=result(
            "JOBID USER STAT QUEUE FROM_HOST EXEC_HOST JOB_NAME SUBMIT_TIME\n"
            "1234 bme-yangjk RUN short login05 40*r06n12 PT-5_s0 Oct 20 13:11\n"
        )), patch.object(gui, "_run_pipeline") as run_pipeline:
            code, output = gui._submit_stage_worker(self.config, "s0", [], ["--ids", "PT-5"], previous_jobs)
        self.assertEqual(code, 3)
        self.assertIn("still active", output)
        self.assertIn("1234", output)
        run_pipeline.assert_not_called()

    def test_gui_forced_retry_stops_if_conditional_workflow_child_is_active(self):
        from tkinter import Tk

        root = Tk()
        root.withdraw()
        gui = dft_gui.DFTGui(root)
        self.addCleanup(root.destroy)
        previous_jobs = {"PT-5": {"job_id": "1234", "task_id": "9900", "parent_job_id": "9900"}}
        with patch.object(gui, "_cluster_command", return_value=result(
            "JOBID USER STAT QUEUE FROM_HOST EXEC_HOST JOB_NAME SUBMIT_TIME\n"
            "1234 bme-yangjk RUN short login05 40*r06n12 wf9900_PT-5_ox_opt Oct 20 13:11\n"
        )), patch.object(gui, "_run_pipeline") as run_pipeline:
            code, output = gui._submit_stage_worker(
                self.config, "ox_opt", [], ["--ids", "PT-5"], previous_jobs,
            )
        self.assertEqual(code, 3)
        self.assertIn("wf9900_PT-5_ox_opt", output)
        run_pipeline.assert_not_called()

    def test_gui_reports_failed_background_submission(self):
        from tkinter import Tk

        root = Tk()
        root.withdraw()
        gui = dft_gui.DFTGui(root)
        self.addCleanup(root.destroy)
        shown = []
        with patch.object(dft_gui.messagebox, "showerror", side_effect=lambda *args: shown.append(args)):
            gui.messages.put(("done", "Upload and submit S0 jobs", (2, "scp upload failed"), None, lambda *_: None))
            gui._drain_messages()
        self.assertTrue(shown)
        self.assertIn("scp upload failed", shown[0][1])

    def test_gui_custom_gjf_submission_uses_cluster_auth_and_optional_files(self):
        from tkinter import Tk

        root = Tk()
        root.withdraw()
        gui = dft_gui.DFTGui(root)
        gui.work_root_var.set(str(self.root))
        self.addCleanup(root.destroy)
        gjf = self.root / "personal.gjf"
        lsf = self.root / "personal.lsf"
        helper = self.root / "helper.sh"
        gjf.write_text("# custom\n", encoding="utf-8")
        lsf.write_text("#!/bin/bash\n", encoding="utf-8")
        helper.write_text("echo helper\n", encoding="utf-8")
        gui.custom_gjf_var.set(str(gjf))
        gui.custom_lsf_var.set(str(lsf))
        gui.custom_support_paths = [str(helper)]
        calls = []

        def fake_run(config, command, *args):
            calls.append((command, args))
            return 0, "Job <3212> submitted\n"

        with patch.object(gui, "_config_for_action", return_value=self.config) as config_for_action, patch.object(
            gui, "_run_pipeline", side_effect=fake_run
        ), patch.object(dft_gui.messagebox, "askyesno", return_value=True), patch.object(
            dft_gui.messagebox, "showerror", side_effect=lambda *args: None
        ), patch.object(gui, "refresh_jobs") as refresh_jobs:
            gui.submit_custom_gjf()
            config_for_action.assert_called_once_with(require_auth=True)
            deadline = time.monotonic() + 5
            while gui.busy and time.monotonic() < deadline:
                root.update()
                time.sleep(0.01)
            root.update()
            self.assertFalse(gui.busy)
            refresh_jobs.assert_called_once_with()

        self.assertEqual(calls[0][0], "submit-custom")
        self.assertIn("--gjf", calls[0][1])
        self.assertIn(str(gjf.resolve()), calls[0][1])
        self.assertIn("--lsf", calls[0][1])
        self.assertIn(str(lsf.resolve()), calls[0][1])
        self.assertIn("--support-files", calls[0][1])
        self.assertIn(str(helper.resolve()), calls[0][1])

    def test_gui_saves_cluster_password_only_as_protected_config_value(self):
        from tkinter import Tk
        root = Tk()
        root.withdraw()
        gui = dft_gui.DFTGui(root)
        self.addCleanup(root.destroy)
        gui.password_var.set("unit-test-password")
        gui.save_password_var.set(True)
        gui.auth_var.set("password")
        gui.opt_force_constants_var.set("CalcAll")
        gui.opt_cartesian_var.set(False)
        gui.opt_force_constants_var.set("CalcFC")
        gui.opt_recalc_var.set("8")
        path = self.root / "saved-config.json"
        with patch.object(cluster_access, "protect_password", return_value="dpapi:test-ciphertext") as protect:
            self.assertTrue(gui._save_config_path(path))
            protect.assert_called_once_with("unit-test-password")

        saved_text = path.read_text(encoding="utf-8")
        saved = json.loads(saved_text)
        self.assertEqual(saved["quantum_chemistry"]["optimization_force_constants"], "CalcFC")
        self.assertFalse(saved["quantum_chemistry"]["optimization_cartesian"])
        self.assertEqual(saved["quantum_chemistry"]["optimization_recalc"], 8)
        self.assertEqual(saved["remote"]["password"], "dpapi:test-ciphertext")
        self.assertNotIn("_password", saved["remote"])
        self.assertNotIn("unit-test-password", saved_text)
        with patch.object(cluster_access, "unprotect_password", return_value="unit-test-password"):
            loaded = p.load_config(path)
        self.assertEqual(loaded["remote"]["_password"], "unit-test-password")

    def test_multiwfn_pair_rejects_mismatched_stage_or_cross_molecule_generic_stem(self):
        mol_a = self.root / "MolA"
        mol_b = self.root / "MolB"
        mol_a.mkdir()
        mol_b.mkdir()
        td_out = mol_a / "td.out"
        s0_fchk = mol_a / "s0_opt.fchk"
        other_td_fchk = mol_b / "td.fchk"
        for f in (td_out, s0_fchk, other_td_fchk):
            f.write_text("placeholder", encoding="utf-8")
        # Must NOT pair td.out with s0_opt.fchk in same directory
        pairs, u_out, u_fchk = p.pair_multiwfn_files([td_out], [s0_fchk])
        self.assertEqual(pairs, [])
        self.assertEqual(u_out, [td_out.resolve()])
        self.assertEqual(u_fchk, [s0_fchk.resolve()])
        # Must NOT pair MolA/td.out with MolB/td.fchk
        pairs2, u_out2, u_fchk2 = p.pair_multiwfn_files([td_out], [other_td_fchk])
        self.assertEqual(pairs2, [])
        self.assertEqual(u_out2, [td_out.resolve()])
        self.assertEqual(u_fchk2, [other_td_fchk.resolve()])

    def test_summarize_batch_brief_supports_integrated_output_and_reports_issues(self):
        directory = self.make_state(batch="int_brief")
        mol = directory / "PT-5"
        mol.mkdir(parents=True, exist_ok=True)
        integrated = (
            " %chk=s0_opt.chk\n Optimization completed.\n"
            " Frequencies -- 100.0 200.0\n Thermal correction to Gibbs Free Energy= 0.10\n"
            " Elapsed time: 0 days 0 hours 10 minutes 0.0 seconds.\n"
            " Normal termination of Gaussian 16 at Mon Nov 30 10:00:00 2026.\n"
            " %chk=s0_sp.chk\n SCF Done:  E(RM062X) =  -100.5000\n"
            " Elapsed time: 0 days 0 hours 2 minutes 0.0 seconds.\n"
            " Normal termination of Gaussian 16 at Mon Nov 30 10:02:00 2026.\n"
            " %chk=ox_opt.chk\n Error termination via Lnk1e\n"
            " %chk=red_opt.chk\n Optimization completed.\n"
            " Frequencies -- 90.0 180.0\n Thermal correction to Gibbs Free Energy= 0.11\n"
            " Elapsed time: 0 days 0 hours 8 minutes 0.0 seconds.\n"
            " Normal termination of Gaussian 16 at Mon Nov 30 10:15:00 2026.\n"
            " %chk=red_sp.chk\n SCF Done:  E(UM062X) =  -100.6500\n"
            " Elapsed time: 0 days 0 hours 3 minutes 0.0 seconds.\n"
            " Normal termination of Gaussian 16 at Mon Nov 30 10:18:00 2026.\n"
            " %chk=td.chk\n Excited State   1: Singlet-A 2.5000 eV\n"
            " Excited State   2: Triplet-A 1.8000 eV\n"
            " Elapsed time: 0 days 0 hours 5 minutes 0.0 seconds.\n"
            " Normal termination of Gaussian 16 at Mon Nov 30 10:23:00 2026.\n"
        )
        (mol / "free_energy_all.out").write_text(integrated, encoding="utf-8")
        report = p.summarize_batch_brief("int_brief", self.config)
        with report.open(encoding="utf-8-sig", newline="") as handle:
            rows = list(csv.DictReader(handle))
        by_state = {row["state"]: row for row in rows}
        self.assertAlmostEqual(float(by_state["S0"]["corrected_free_energy_hartree"]), -100.40)
        self.assertEqual(by_state["S0"]["optimization_source"], "free_energy_all")
        self.assertEqual(by_state["S0"]["S1_eV"], "2.5")
        self.assertEqual(by_state["S0"]["T1_eV"], "1.8")
        self.assertIn("ox_opt", by_state["Ox"]["issue_note"])
        self.assertEqual(by_state["电位结果"]["Eox_S0_V"], "")
        self.assertNotEqual(by_state["电位结果"]["Ered_S0_V"], "")
        self.assertIn("ox_opt", by_state["电位结果"]["issue_note"])
        self.assertEqual(list(by_state["电位结果"])[-6:], ["Eox_S0_V", "Eox_S1_V", "Eox_T1_V", "Ered_S0_V", "Ered_S1_V", "Ered_T1_V"])

    def test_cancel_rejects_job_id_zero(self):
        directory = self.make_state(batch="cancel_guard")
        state_path = directory / ".pipeline_state.json"
        state = p.read_state(state_path)
        state["jobs"]["PT-5"] = {"s0_opt": {"job_id": "0"}}
        p.write_state(state_path, state)
        args = argparse.Namespace(batch_id="cancel_guard", ids=None, stage="all")
        with patch.object(p, "require_transport"), self.assertRaises(p.PipelineError):
            p.cancel(args, self.config)

    def test_unrestricted_preserves_r_functionals_and_parses_spin_contamination_and_beta_orbitals(self):
        import redox_experiment
        self.assertEqual(redox_experiment._unrestricted("revPBE"), "UrevPBE")
        self.assertEqual(redox_experiment._unrestricted("r2SCAN"), "Ur2SCAN")
        self.assertEqual(redox_experiment._unrestricted("rCAM-B3LYP"), "UrCAM-B3LYP")
        self.assertEqual(redox_experiment._unrestricted("RB3LYP"), "UB3LYP")
        self.assertEqual(redox_experiment._unrestricted("ROB3LYP"), "UB3LYP")
        self.assertEqual(redox_experiment._unrestricted("UB3LYP"), "UB3LYP")

        open_shell = self.root / "ox_sp.out"
        open_shell.write_text(
            " SCF Done:  E(UM062X) =  -100.2000\n"
            " Annihilation of the first spin contaminant:\n"
            " S**2 before annihilation     1.1200,   after     0.9600\n"
            " Alpha  occ. eigenvalues --  -0.30000 -0.25000\n"
            " Alpha virt. eigenvalues --  -0.02000  0.05000\n"
            " Beta   occ. eigenvalues --  -0.31000 -0.26000\n"
            " Beta  virt. eigenvalues --  -0.18000  0.04000\n"
            " Normal termination of Gaussian 16 at Mon Nov 30 12:00:00 2026.\n",
            encoding="utf-8",
        )
        parsed = p.parse_gaussian_output(open_shell)
        self.assertAlmostEqual(parsed["s2_after_annihilation"], 0.96)
        self.assertAlmostEqual(parsed["beta_lumo_hartree"], -0.18)
        self.assertAlmostEqual(parsed["lumo_hartree"], -0.18)
        warning = p._spin_contamination_warning("ox_sp", parsed)
        self.assertIn("自旋污染告警", warning)
        self.assertIn("0.960", warning)

    def test_read_molecules_accepts_charge_ground_and_mult_ground_columns(self):
        csv_path = self.root / "ground_cols.csv"
        csv_path.write_text(
            "id,smiles,charge_ground,mult_ground,mult_oxidized,mult_reduced\n"
            "M1,[NH4+],1,1,2,2\n",
            encoding="utf-8",
        )
        records = p.read_molecules(csv_path)
        self.assertEqual(len(records), 1)
        self.assertEqual(records[0]["charge"], 1)
        self.assertEqual(records[0]["multiplicity"], 1)


if __name__ == "__main__":
    unittest.main()
