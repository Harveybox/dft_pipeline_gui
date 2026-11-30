"""xTB batch regressions: fake cluster only, no live SSH."""
import json
from pathlib import Path
import sys
import tempfile
import threading
import unittest
from unittest.mock import MagicMock, patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import cluster_access as c
import pipeline as p
import xtb_workflow as x
import dft_gui


class XtbTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.root = Path(self.temp.name)
        self.config = p.load_config(p.SCRIPT_DIR / "config.example.json")
        self.config.update(work_root=str(self.root), _work_root=self.root)
        self.config["remote"].update(host="fake", user="fake", auth_method="password", _password="fake", root="/fake")
        self.exe = self.root / "xtb.exe"
        self.exe.write_bytes(b"fake")
        from rdkit import Chem
        mol = Chem.AddHs(Chem.MolFromSmiles("O"))
        conf = Chem.Conformer(3)
        for i, point in enumerate(((0, 0, 0), (.96, 0, 0), (-.24, .93, 0))):
            conf.SetAtomPosition(i, point)
        mol.AddConformer(conf)
        self.sdf = Chem.MolToMolBlock(mol) + "\n$$$$\n"
        self.xyz = "3\nwater\nO 0 0 0\nH .96 0 0\nH -.24 .93 0\n"
        self.folder = self.root / "batches/B/M"
        self.folder.mkdir(parents=True)
        (self.folder/"initial.xyz").write_text(self.xyz)
        (self.folder/"initial.sdf").write_text(self.sdf)
        manifest = dict(id="M", charge=0, multiplicity=1, smiles="O", gaussian_connectivity="1 2 1.0 3 1.0\n2\n3")
        (self.folder/"manifest.json").write_text(json.dumps(manifest))
        for stage in p.FREE_ENERGY_STAGES:
            (self.folder/f"{stage}.gjf").write_text("old input")
            (self.folder/f"{stage}.lsf").write_text("old lsf")
        self.state = {"molecules":{"M":{"directory":str(self.folder)}}, "jobs":{}, "remote_root":"/fake/batches/B"}
        self.state_path = self.folder.parent/".pipeline_state.json"
        p.write_state(self.state_path, self.state)
        self.logs = []

    def completed_output(self):
        return (
            "Optimization completed.\n Standard orientation:\n"
            " ---------------------------------------------------------------------\n"
            " Center Atomic Atomic Coordinates (Angstroms)\n"
            " Number Number Type X Y Z\n"
            " ---------------------------------------------------------------------\n"
            " 1 8 0 0.0 0.0 0.0\n 2 1 0 0.96 0.0 0.0\n 3 1 0 -0.24 0.93 0.0\n"
            " ---------------------------------------------------------------------\n"
            " Thermal correction to Gibbs Free Energy= 0.01\n"
            " Normal termination of Gaussian 16 at Wed Nov 25 12:00:00 2026.\n"
        )

    def fake_optimize(self, source, sdf, folder, charge, mult, exe, threads, solvent, emit, cancel):
        folder.mkdir(parents=True, exist_ok=True)
        return self.xyz, self.sdf

    def test_fresh_neutral_uses_xtb_s0_but_leaves_other_gjf_unchanged(self):
        before = {s:(self.folder/f"{s}.gjf").read_bytes() for s in p.FREE_ENERGY_STAGES}
        with patch.object(x, "optimize", side_effect=self.fake_optimize), patch.object(p, "submit_free_energy_workflow") as submit:
            x.run_batch(self.config, "B", [], "neutral", self.logs.append, executable=self.exe)
        branch=next(self.folder.parent.glob("xtb_s0_*"))
        self.assertIn("O", (branch/"M/s0_opt.gjf").read_text())
        self.assertTrue((branch/"M/s0_opt_start.xyz").is_file())
        for stage in p.FREE_ENERGY_STAGES:
            self.assertEqual(before[stage], (self.folder/f"{stage}.gjf").read_bytes())
            if stage != "s0_opt":
                self.assertEqual(before[stage], (branch/"M"/f"{stage}.gjf").read_bytes())
        submit.assert_called_once()

    def test_existing_neutral_results_create_child_and_preserve_original(self):
        self.state["jobs"]={"M":{"s0_opt":{"job_id":"101", "last_status":"DONE"}}}
        p.write_state(self.state_path, self.state)
        (self.folder/"s0_opt.out").write_text("original output")
        with patch.object(x, "optimize", side_effect=self.fake_optimize), patch.object(p, "submit_free_energy_workflow") as submit:
            x.run_batch(self.config, "B", [], "neutral", self.logs.append, executable=self.exe)
        branches=list(self.folder.parent.glob("xtb_s0_*"))
        self.assertEqual(len(branches),1)
        self.assertEqual((self.folder/"s0_opt.out").read_text(), "original output")
        self.assertEqual((self.folder/"s0_opt.gjf").read_text(), "old input")
        args, config=submit.call_args.args
        self.assertIsNone(args.batch_id)
        self.assertEqual(config["_work_root"], branches[0])
        self.assertIn("/xtb_s0_", args.remote_root)

    def test_redox_reuses_completed_local_s0_and_uses_doublets(self):
        self.state["jobs"]={"M":{"s0_opt":{"job_id":"101", "last_status":"DONE"}}}
        p.write_state(self.state_path,self.state)
        (self.folder/"s0_opt.out").write_text(self.completed_output())
        charges=[]
        def opt(*args):
            charges.append((args[3],args[4]))
            return self.fake_optimize(*args)
        with patch.object(x,"check_active"),patch.object(x,"optimize",side_effect=opt),patch.object(x,"submit_redox") as submit,patch.object(c,"download_file") as download:
            x.run_batch(self.config,"B",[],"redox",self.logs.append,executable=self.exe)
        download.assert_not_called()
        self.assertEqual(charges,[(1,2),(-1,2)])
        submit.assert_called_once()
        self.assertTrue(any("复用本地" in s for s in self.logs))
        branch=next(self.folder.parent.glob("xtb_redox_*"))
        ox_gjf = (branch/"M/ox_opt.gjf").read_text()
        red_gjf = (branch/"M/red_opt.gjf").read_text()
        self.assertIn("1 2", ox_gjf)
        self.assertIn("-1 2", red_gjf)
        self.assertIn("H .96 0 0", ox_gjf)
        self.assertIn("H .96 0 0", red_gjf)
        self.assertNotIn("%oldchk=s0_opt.chk", ox_gjf)
        self.assertNotIn("%oldchk=s0_opt.chk", red_gjf)
        self.assertIn("%oldchk=ox_opt.chk",(branch/"M/ox_sp.gjf").read_text())

    def test_invalid_local_s0_downloads_once_then_validates(self):
        (self.folder/"s0_opt.out").write_text("not finished")
        def download(config,remote,dest,progress):
            dest.write_text(self.completed_output())
            progress(100,100)
            return c.CommandResult(0,"","",[])
        with patch.object(x,"check_active"),patch.object(x,"optimize",side_effect=self.fake_optimize),patch.object(x,"submit_redox"),patch.object(c,"download_file",side_effect=download) as get:
            x.run_batch(self.config,"B",[],"redox",self.logs.append,executable=self.exe)
        get.assert_called_once()
        self.assertEqual(get.call_args.args[1],"/fake/batches/B/M/s0_opt.out")

    def test_collected_s0_is_reused_when_primary_output_is_incomplete(self):
        (self.folder/"s0_opt.out").write_text("not finished")
        collected=self.folder.parent/"collected/M"
        collected.mkdir(parents=True)
        (collected/"s0_opt.out").write_text(self.completed_output())
        with patch.object(x,"check_active"),patch.object(x,"optimize",side_effect=self.fake_optimize),patch.object(x,"submit_redox"),patch.object(c,"download_file") as download:
            x.run_batch(self.config,"B",[],"redox",self.logs.append,executable=self.exe)
        download.assert_not_called()
        self.assertTrue(any("collected" in line for line in self.logs))
        self.assertEqual((self.folder/"s0_opt.out").read_text(), "not finished")

    def test_checkpoint_only_results_also_create_isolated_child(self):
        (self.folder/"s0_opt.chk").write_bytes(b"original checkpoint")
        with patch.object(x,"optimize",side_effect=self.fake_optimize),patch.object(p,"submit_free_energy_workflow"):
            x.run_batch(self.config,"B",[],"neutral",self.logs.append,executable=self.exe)
        branch=next(self.folder.parent.glob("xtb_s0_*"))
        self.assertFalse((branch/"M/s0_opt.chk").exists())
        self.assertEqual((self.folder/"s0_opt.chk").read_bytes(), b"original checkpoint")

    def test_active_checks_do_not_confuse_another_batch_with_same_molecule(self):
        reply=c.CommandResult(0,"999 RUN M_ox_opt\n998 RUN wf888_M_ox_opt\n","",[])
        with patch.object(p,"run_remote",return_value=reply):
            x.check_active(self.config,self.state,["M"],x.REDOX_STAGES)
            state=dict(self.state,jobs={"M":{"ox_opt":{"job_id":"999"}}})
            with self.assertRaisesRegex(p.PipelineError,"活动任务"):
                x.check_active(self.config,state,["M"],x.REDOX_STAGES)

    def test_failed_xtb_stops_before_submission(self):
        with patch.object(x,"optimize",side_effect=p.PipelineError("SCC failed")),patch.object(p,"submit_free_energy_workflow") as submit:
            with self.assertRaisesRegex(p.PipelineError,"SCC failed"):
                x.run_batch(self.config,"B",[],"neutral",self.logs.append,executable=self.exe)
        submit.assert_not_called()

    def test_runner_failure_keeps_stderr_and_result(self):
        process=MagicMock(returncode=3)
        process.poll.return_value=3
        def launch(command,**kwargs):
            kwargs['stderr'].write(b"simulated segfault")
            return process
        with patch.object(x.subprocess,"Popen",side_effect=launch):
            with self.assertRaisesRegex(p.PipelineError,"simulated segfault"):
                x.optimize(self.folder/"initial.xyz",self.sdf,self.folder/"xtb_preopt/s0",0,1,self.exe,1,"acetonitrile",self.logs.append,threading.Event())
        result=json.loads((self.folder/"xtb_preopt/s0/result.json").read_text(encoding="utf-8"))
        self.assertEqual(result['status'],'failed')
        self.assertIn("simulated segfault",result['error'])

    def test_runner_convergence_cache_and_cancellation(self):
        calls=[]
        process=MagicMock(returncode=0)
        process.poll.return_value=0
        def launch(command,**kwargs):
            calls.append(command)
            kwargs['stdout'].write(b"GEOMETRY OPTIMIZATION CONVERGED AFTER 4 ITERATIONS\n")
            (kwargs['cwd']/"xtbopt.xyz").write_text(self.xyz)
            return process
        args=(self.folder/"initial.xyz",self.sdf,self.folder/"xtb_preopt/s0",0,1,self.exe,1,"acetonitrile",self.logs.append,threading.Event())
        with patch.object(x.subprocess,"Popen",side_effect=launch):
            x.optimize(*args)
            x.optimize(*args)
        self.assertEqual(len(calls),1)
        self.assertIn("tight", calls[0])
        cancel=threading.Event();cancel.set()
        with patch.object(p,"submit_free_energy_workflow") as submit:
            with self.assertRaisesRegex(p.PipelineError,"停止"):
                x.run_batch(self.config,"B",[],"neutral",self.logs.append,cancel,executable=self.exe)
        submit.assert_not_called()

    def test_redox_remote_submission_uses_one_connection_and_dependencies(self):
        (self.folder/"s0_opt.out").write_text(self.completed_output())
        self.state["jobs"]={"M":{"s0_opt":{"job_id":"101","last_status":"DONE"}}}
        p.write_state(self.state_path,self.state)
        client=MagicMock();commands=[];job=[400]
        def remote(command,timeout=60):
            commands.append(command)
            if 'printf %s' in command:
                data=b"/home/fake"
            elif 'submit_output=$(bsub' in command:
                job[0]+=1
                data=f"@@START M\nJob <{job[0]}> is submitted to queue <short>.\n@@END M 0\n".encode()
            else:
                data=b""
            channel=MagicMock()
            channel.exit_status_ready.return_value=True
            channel.recv_ready.side_effect=[True,False] if data else [False]
            channel.recv.return_value=data
            channel.recv_stderr_ready.return_value=False
            channel.recv_exit_status.return_value=0
            stdout=MagicMock();stdout.channel=channel
            return MagicMock(),stdout,MagicMock()
        client.exec_command.side_effect=remote
        with patch.object(c,"_connect_paramiko",return_value=client) as connect,patch.object(x,"optimize",side_effect=self.fake_optimize):
            x.run_batch(self.config,"B",[],"redox",self.logs.append,executable=self.exe)
        connect.assert_called_once()
        client.open_sftp.assert_called_once()
        client.open_sftp.return_value.get.assert_not_called() # local S0 reused
        self.assertEqual(client.open_sftp.return_value.put.call_count,1)
        self.assertEqual(sum('submit_output=$(bsub' in cmd for cmd in commands),4)
        self.assertTrue(any('done(401)' in cmd for cmd in commands))
        self.assertTrue(any('done(402)' in cmd for cmd in commands))
        update=next(cmd for cmd in commands if 'tar -xzf' in cmd)
        self.assertLess(update.index('mkdir -p -- /fake/batches/B/xtb_redox_'), update.index('cd -- /fake/batches/B/xtb_redox_'))
        branch=next(self.folder.parent.glob("xtb_redox_*"))
        saved=p.read_state(branch/".pipeline_state.json")
        self.assertEqual(saved['jobs']['M']['ox_sp']['dependency_job_id'],'401')
        self.assertEqual(saved['jobs']['M']['red_sp']['dependency_job_id'],'402')

    def test_connection_failure_stops_without_retry_or_upload(self):
        client=MagicMock()
        client.exec_command.side_effect=c.ConnectionPausedError("banner failure; paused")
        with patch.object(c,"_connect_paramiko",return_value=client) as connect,patch.object(x,"optimize") as opt:
            with self.assertRaisesRegex(p.PipelineError,"banner failure"):
                x.run_batch(self.config,"B",[],"redox",self.logs.append,executable=self.exe)
        connect.assert_called_once()
        client.exec_command.assert_called_once()
        client.open_sftp.assert_not_called()
        opt.assert_not_called()

    def test_nested_batch_paths_and_gui_buttons(self):
        from tkinter import Tk
        branch=self.folder.parent/"xtb_redox_test"
        branch.mkdir()
        p.write_state(branch/".pipeline_state.json",self.state)
        self.assertEqual(p.batch_directory(self.config,"B/xtb_redox_test"),branch)
        self.assertEqual(p.selected_remote_root(__import__('argparse').Namespace(batch_id="B/xtb_redox_test"),self.config),"/fake/batches/B/xtb_redox_test")
        for bad in ("../B","B/../../outside","B/not_xtb","B\\outside"):
            with self.assertRaises(p.PipelineError):p.batch_directory(self.config,bad)
        root=Tk();root.withdraw();self.addCleanup(root.destroy)
        gui=dft_gui.DFTGui(root);gui.work_root_var.set(str(self.root));gui.refresh_job_batches()
        self.assertTrue(gui.xtb_s0_button.winfo_exists())
        self.assertTrue(gui.xtb_redox_button.winfo_exists())
        self.assertTrue(gui.job_batches_tree.exists("B/xtb_redox_test"))
        gui._refresh_result_batch_options()
        self.assertEqual(gui.results_batch_listbox.get(0,"end"),("B",))
        command=dft_gui.result_scan_command("/fake",["B"],[".out"])
        self.assertIn("-name 'xtb_*' -prune", command)
        with self.assertRaises(ValueError):
            dft_gui.result_scan_command("/fake",["B/xtb_redox_test"],[".out"])
        relative="batches/B/xtb_redox_test/M/ox_opt.out"
        self.assertTrue(dft_gui.is_xtb_result(relative))
        self.assertFalse(dft_gui.is_xtb_result("batches/B/M/ox_opt.out"))
        gui.remote_result_entries={
            name:dict(relative=path,category="Gaussian",size="1 KB",modified="",remote_path="/fake/"+path)
            for name,path in (("normal","batches/B/M/ox_opt.out"),("xtb",relative))
        }
        gui._refresh_results()
        self.assertEqual(gui.results_tree.get_children(),("normal",))
        self.assertEqual(gui._result_location(relative),("M","ox_opt"))
        self.assertEqual(dft_gui.molecule_folder_for_remote_result(relative,self.root),branch/"M")
        gui.show_xtb_progress();gui._append_xtb_progress("CYCLE 4")
        self.assertIn("CYCLE 4",gui.xtb_progress_text.get("1.0","end"))
        output=branch/"M/ox_opt.out"
        output.parent.mkdir()
        output.write_text("Gaussian")
        lsf=output.parent/"42.out"
        lsf.write_text("LSF")
        p.write_state(branch/".pipeline_state.json",dict(self.state,jobs={"M":{"ox_opt":{"job_id":"42"}}}))
        self.assertEqual(dft_gui.associated_local_lsf_paths([output],self.root),[lsf.resolve()])


if __name__ == '__main__':
    unittest.main()
