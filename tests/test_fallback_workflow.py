"""Gaussian repair integration tests. Fake SSH/SFTP only; never a live cluster."""
import copy
import csv
import io
import json
from pathlib import Path
import re
import sys
import tarfile
import tempfile
import unittest
from unittest.mock import MagicMock, patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import cluster_access as c
import pipeline as p
import fallback_workflow as f
import dft_gui


class FallbackTests(unittest.TestCase):
    def setUp(self):
        self.temp=tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.base=Path(self.temp.name)
        self.config=p.load_config(p.SCRIPT_DIR/"config.example.json")
        self.config.update(_work_root=self.base,work_root=str(self.base))
        self.config["remote"].update(host="fake",user="fake",root="/fake",auth_method="password",_password="fake")
        self.root=self.base/"batches/B"
        state={"molecules":{},"jobs":{},"remote_root":"/fake/batches/B"}
        for mid in ("M","N"):
            folder=self.root/mid;folder.mkdir(parents=True)
            (folder/"initial.xyz").write_text("3\nwater\nO 0 0 0\nH 0 .96 0\nH .93 -.24 0\n",encoding="utf-8")
            (folder/"manifest.json").write_text(json.dumps(dict(id=mid,charge=0,multiplicity=1,gaussian_connectivity="1 2 1.0 3 1.0\n2\n3")),encoding="utf-8")
            state["molecules"][mid]={"directory":str(folder)}
            state["jobs"][mid]={}
            for i,stage in enumerate(p.FREE_ENERGY_STAGES,100):
                job=str(i+(100 if mid=="N" else 0))
                state["jobs"][mid][stage]={"job_id":job,"collected_job_id":job,"last_status":"DONE"}
                (folder/f"{stage}.out").write_text(self.output(stage),encoding="utf-8")
        p.write_state(self.root/".pipeline_state.json",state)
        self.config["resources"].update(cores=12,memory="24GB",span="span[ptile=12]",walltime="12:00")

    def output(self,stage,energy=-100.0,seconds=60):
        out=f"#p B3LYP/6-31G(d) {'Opt Freq' if stage.endswith('_opt') else ('TD=(50-50,NStates=6)' if stage=='td' else 'SP')}\n\n"
        out+=f"SCF Done: E(RB3LYP) = {energy:.8f} A.U.\n"
        if stage.endswith('_opt'):
            out+="Optimization completed.\nFrequencies -- 10.0 20.0\nThermal correction to Gibbs Free Energy= 0.010000\n"
        if stage=='td':
            out+="Excited State 1: Singlet-A 2.10 eV\nExcited State 2: Triplet-A 1.30 eV\n"
        out+=f"Elapsed time: 0 days 0 hours 0 minutes {seconds:.1f} seconds.\nNormal termination of Gaussian\n"
        return out

    def make(self,stages=("red_sp",),ids=("M",),descendants=False):
        return f.prepare(self.config,"B",ids,stages,descendants)

    def mark_collected(self,folder,molecule,stage,text,job="900",lsf=None):
        state=p.read_state(folder/".pipeline_state.json")
        path=folder/molecule/f"{stage}.out"
        path.write_text(text,encoding="utf-8")
        state.setdefault("jobs",{}).setdefault(molecule,{})[stage]={
            "job_id":job,"collected_job_id":job,"last_status":"DONE",
            "collected_remote_signature":f._signature(path),
        }
        if lsf:
            (folder/molecule/f"{job}.out").write_text(lsf,encoding="utf-8")
        p.write_state(folder/".pipeline_state.json",state)

    def summary(self):
        path=p.summarize_batch_brief("B",self.config)
        with path.open(encoding="utf-8-sig",newline="") as stream:
            return list(csv.DictReader(stream))

    def test_prepare_dependency_closure_and_explicit_redox_charge(self):
        original=(self.root/"M/initial.xyz").read_bytes()
        folder=self.make(("s0_opt",),("M","N"),True)
        state=p.read_state(folder/".pipeline_state.json")
        self.assertEqual(state["stages"],list(f.ORDER))
        self.assertEqual(set(state["molecules"]),{"M","N"})
        for stage,charge in (("ox_opt",1),("red_opt",-1)):
            text=(folder/"M"/f"{stage}.gjf").read_text(encoding="utf-8")
            self.assertIn("%oldchk=s0_opt.chk",text)
            self.assertIn("Geom=Check",text)
            self.assertNotIn("Geom=AllCheck",text)
            self.assertIn(f"\n{charge} 2\n",text)
            self.assertNotIn("Guess",text)
            f.validate_input(text,stage)
        script=(folder/"M/ox_opt.lsf").read_text(encoding="utf-8")
        self.assertIn("#BSUB -n 12",script)
        self.assertIn('#BSUB -R "span[ptile=12]"',script)
        self.assertIn("#BSUB -W 12:00",script)
        self.assertIn('g16 < $INPUTFILE>${INPUTFILE//gjf/out}',script)
        self.assertLess(script.index("parent s0_opt incomplete"),script.index('g16 <'))
        self.assertEqual((self.root/"M/initial.xyz").read_bytes(),original)
        self.assertFalse((self.root/"M/red_sp.gjf").exists())

    def test_main_good_wins_repair_only_failed_stage_and_keeps_wall_time(self):
        folder=self.make()
        self.mark_collected(folder,"M","red_sp",self.output("red_sp",-101,90))
        rows=self.summary()
        red=next(r for r in rows if r["molecule_id"]=="M" and r["state"]=="Red")
        self.assertEqual(float(red["single_point_energy_hartree"]),-100)
        self.assertEqual(red["single_point_source"],"main")
        (self.root/"M/red_sp.out").write_text(self.output("red_sp")+"Error termination\n",encoding="utf-8")
        rows=self.summary()
        red=next(r for r in rows if r["molecule_id"]=="M" and r["state"]=="Red")
        self.assertEqual(float(red["single_point_energy_hartree"]),-101)
        self.assertIn("fallback/",red["single_point_source"])
        self.assertEqual(red["single_point_wall_time"],"00:01:30")
        self.assertAlmostEqual(float(red["corrected_free_energy_hartree"]),-100.99)
        provenance=json.loads((self.root/"results_brief_sources.json").read_text(encoding="utf-8"))
        self.assertTrue(any(r["source"].startswith("fallback/") for r in provenance))
        self.assertTrue((self.root/"M/red_sp.out").read_text(encoding="utf-8").endswith("Error termination\n"))

    def test_failed_or_uncollected_repair_is_never_used(self):
        (self.root/"M/red_sp.out").unlink()
        folder=self.make()
        (folder/"M/red_sp.out").write_text(self.output("red_sp",-101),encoding="utf-8")
        red=next(r for r in self.summary() if r["molecule_id"]=="M" and r["state"]=="Red")
        self.assertEqual(red["single_point_energy_hartree"],"")
        self.mark_collected(folder,"M","red_sp",self.output("red_sp",-101)+"Error termination\n")
        red=next(r for r in self.summary() if r["molecule_id"]=="M" and r["state"]=="Red")
        self.assertEqual(red["single_point_energy_hartree"],"")

    def test_repaired_parent_child_pair_and_incompatible_parent_rejection(self):
        folder=self.make(("red_opt",),descendants=True)
        state=p.read_state(folder/".pipeline_state.json")
        self.assertEqual(state["stages"],["red_opt","red_sp"])
        self.mark_collected(folder,"M","red_opt",self.output("red_opt",-100.5),job="901")
        self.mark_collected(folder,"M","red_sp",self.output("red_sp",-101),job="902")
        # Main opt is valid: a SP with another optimized parent is not mixed in.
        (self.root/"M/red_sp.out").unlink()
        red=next(r for r in self.summary() if r["molecule_id"]=="M" and r["state"]=="Red")
        self.assertEqual(red["single_point_energy_hartree"],"")
        (self.root/"M/red_opt.out").unlink()
        red=next(r for r in self.summary() if r["molecule_id"]=="M" and r["state"]=="Red")
        self.assertEqual(float(red["single_point_energy_hartree"]),-101)
        self.assertIn("fallback/",red["optimization_source"])

    def test_repaired_opt_never_combines_with_successful_old_main_single_point(self):
        folder=self.make(("red_opt",),descendants=True)
        self.mark_collected(folder,"M","red_opt",self.output("red_opt",-100.5),job="901")
        (self.root/"M/red_opt.out").unlink()
        # Old main SP terminates normally, but cannot describe the repaired opt.
        red=next(r for r in self.summary() if r["molecule_id"]=="M" and r["state"]=="Red")
        self.assertEqual(red["single_point_energy_hartree"],"")
        self.mark_collected(folder,"M","red_sp",self.output("red_sp",-101),job="902")
        red=next(r for r in self.summary() if r["molecule_id"]=="M" and r["state"]=="Red")
        self.assertEqual(float(red["single_point_energy_hartree"]),-101)
        self.assertIn("fallback/",red["single_point_source"])
        self.assertEqual(p.parse_gaussian_output(self.root/"M/red_sp.out")["scf_energies"][-1]["energy_hartree"],-100)

    def fake_client(self):
        client=MagicMock()
        self.commands=[]
        self.counter=400
        def exec_command(command,timeout=60):
            self.commands.append(command)
            if "printf %s" in command:
                data=b"/home/fake"
            elif "submit_output=$(bsub" in command:
                self.counter+=1
                data=f"@@START M\nJob <{self.counter}> is submitted to queue <short>.\n@@END M 0\n".encode()
            else:data=b""
            channel=MagicMock()
            channel.exit_status_ready.return_value=True
            channel.recv_ready.side_effect=[True,False] if data else [False]
            channel.recv.return_value=data
            channel.recv_stderr_ready.return_value=False
            channel.recv_exit_status.return_value=0
            stdout=MagicMock();stdout.channel=channel
            return MagicMock(),stdout,MagicMock()
        client.exec_command.side_effect=exec_command
        return client

    def test_edited_input_submitted_unchanged_with_single_connection_and_resume(self):
        folder=self.make(("red_opt",),descendants=True)
        gjf=folder/"M/red_opt.gjf"
        edited=gjf.read_text(encoding="utf-8").replace("# B3LYP","# SCF=(XQC,MaxCycle=300) B3LYP")
        gjf.write_text(edited,encoding="utf-8")
        payloads=[]
        client=self.fake_client()
        def put(local,remote):
            with tarfile.open(local,"r:gz") as archive:
                payloads.append(archive.extractfile("M/red_opt.gjf").read().decode("utf-8"))
        client.open_sftp.return_value.put.side_effect=put
        with patch.object(c,"_connect_paramiko",return_value=client) as connect:
            with c.connection_scope(self.config):
                f.submit(self.config,"B",folder.name)
                f.submit(self.config,"B",folder.name) # accepted jobs are not duplicated
        connect.assert_called_once()
        client.open_sftp.assert_called_once()
        self.assertEqual(payloads,[gjf.read_bytes().decode("utf-8")])
        calls=[cmd for cmd in self.commands if "submit_output=$(bsub" in cmd]
        self.assertEqual(len(calls),2)
        self.assertIn('done(401)',calls[1])
        self.assertIn("s0_opt.chk",next(cmd for cmd in self.commands if "cp -p" in cmd))
        state=p.read_state(folder/".pipeline_state.json")
        self.assertEqual(state["jobs"]["M"]["red_sp"]["dependency_job_id"],"401")
        gjf.write_text(edited+"\n! changed\n",encoding="utf-8")
        with patch.object(p,"run_remote") as remote:
            with self.assertRaisesRegex(p.PipelineError,"GJF 已改变"):
                f.submit(self.config,"B",folder.name)
        remote.assert_not_called()

    def test_parent_missing_or_banner_failure_stops_no_retry_or_upload(self):
        folder=self.make()
        client=self.fake_client()
        client.exec_command.side_effect=c.ConnectionPausedError("banner timeout; paused")
        with patch.object(c,"_connect_paramiko",return_value=client) as connect:
            with self.assertRaisesRegex(p.PipelineError,"banner timeout"):f.submit(self.config,"B",folder.name)
        connect.assert_called_once();client.exec_command.assert_called_once();client.open_sftp.assert_not_called()
        with patch.object(p,"run_remote",return_value=c.CommandResult(86,"","parent missing",[])),patch.object(c,"upload_file") as upload:
            with self.assertRaisesRegex(p.PipelineError,"未提交"):
                f.submit(self.config,"B",folder.name)
        upload.assert_not_called()

    def test_running_external_parent_is_not_used_and_submission_failure_keeps_ids(self):
        folder=self.make(("red_opt",),descendants=True)
        with patch.object(p,"run_remote",return_value=c.CommandResult(0,"100 RUN\n","",[])),patch.object(c,"upload_file") as upload:
            with self.assertRaisesRegex(p.PipelineError,"仍在运行"):
                f.submit(self.config,"B",folder.name)
        upload.assert_not_called()
        client=self.fake_client()
        original=client.exec_command.side_effect
        def fail_second(command,timeout=60):
            result=original(command,timeout)
            if "submit_output=$(bsub" in command and self.counter==402:
                result[1].channel.recv_exit_status.return_value=1
            return result
        client.exec_command.side_effect=fail_second
        with patch.object(c,"_connect_paramiko",return_value=client):
            with self.assertRaisesRegex(p.PipelineError,"提交失败"):
                f.submit(self.config,"B",folder.name)
        saved=p.read_state(folder/".pipeline_state.json")
        self.assertEqual(saved["jobs"]["M"]["red_opt"]["job_id"],"401")
        self.assertNotIn("red_sp",saved["jobs"]["M"])
        self.assertEqual(sum("submit_output=$(bsub" in cmd for cmd in self.commands),2)

    def test_changed_external_geometry_prevents_summary_mixing(self):
        folder=self.make()
        self.mark_collected(folder,"M","red_sp",self.output("red_sp",-101))
        (self.root/"M/red_sp.out").unlink()
        (self.root/"M/red_opt.out").write_text(self.output("red_opt",-99.5),encoding="utf-8")
        red=next(r for r in self.summary() if r["molecule_id"]=="M" and r["state"]=="Red")
        self.assertEqual(red["single_point_energy_hartree"],"")

    def test_optimization_frequency_uses_final_termination_for_lsf_matching(self):
        folder=self.make(("red_opt",),descendants=True)
        (self.root/"M/red_opt.out").unlink()
        text=self.output("red_opt").replace("Normal termination of Gaussian\n","")
        text+="Normal termination of Gaussian 16 at Fri Nov 20 01:10:00 2026.\n"
        text+="Normal termination of Gaussian 16 at Fri Nov 20 02:00:00 2026.\n"
        log="Started at Fri Nov 20 01:00:00 2026.\nTerminated at Fri Nov 20 02:00:00 2026.\n"
        self.mark_collected(folder,"M","red_opt",text,lsf=log)
        red=next(r for r in self.summary() if r["molecule_id"]=="M" and r["state"]=="Red")
        self.assertEqual(red["optimization_frequency_wall_time"],"01:00:00")

    def test_collection_connection_loss_stops_without_cleanup_or_reconnect(self):
        folder=self.make()
        state=p.read_state(folder/".pipeline_state.json")
        state["jobs"]={"M":{"red_sp":{"job_id":"999"}}}
        p.write_state(folder/".pipeline_state.json",state)
        client=self.fake_client()
        client.open_sftp.return_value.get.side_effect=EOFError("connection lost")
        with patch.object(c,"_cooldown_file",self.base/"cooldown.json"),patch.object(c,"_cooldown_until",0.0),patch.object(c,"_connect_paramiko",return_value=client) as connect:
            with self.assertRaisesRegex(p.PipelineError,"未重试"):
                f.collect_runs(self.config,"B")
        connect.assert_called_once();client.open_sftp.assert_called_once()
        client.open_sftp.return_value.get.assert_called_once()
        self.assertFalse(any('rm -f -- /home/fake/' in cmd for cmd in self.commands))
        self.assertFalse((folder/"M/red_sp.out").exists())

    def test_key_authenticated_repair_batch_also_reuses_one_client(self):
        folder=self.make(("red_opt",),descendants=True)
        config=copy.deepcopy(self.config)
        config["remote"].update(auth_method="ssh_key",ssh_key=str(self.base/"identity"))
        config["remote"].pop("_password",None)
        client=self.fake_client()
        with patch.object(c,"_cooldown_file",self.base/"key_pause.json"),patch.object(c,"_cooldown_until",0.0),patch.object(c,"_last_connect",0.0),patch.object(c.paramiko,"SSHClient",return_value=client) as factory,patch.object(c,"_run_local") as shell:
            with c.connection_scope(config):
                f.submit(config,"B",folder.name)
        factory.assert_called_once();client.connect.assert_called_once();client.open_sftp.assert_called_once()
        shell.assert_not_called()
        self.assertEqual(client.connect.call_args.kwargs["key_filename"],[str(self.base/"identity")])
        self.assertNotIn("password",client.connect.call_args.kwargs)

    def test_newest_valid_repair_is_used_but_newer_failure_is_skipped(self):
        (self.root/"M/red_sp.out").unlink()
        older=self.make()
        self.mark_collected(older,"M","red_sp",self.output("red_sp",-101))
        newer=self.make()
        self.mark_collected(newer,"M","red_sp",self.output("red_sp",-102),job="901")
        newest=self.make()
        self.mark_collected(newest,"M","red_sp","Error termination\n",job="902")
        red=next(r for r in self.summary() if r["molecule_id"]=="M" and r["state"]=="Red")
        self.assertEqual(float(red["single_point_energy_hartree"]),-102)
        self.assertIn(newer.name,red["single_point_source"])

    def test_collection_archive_into_fallback_and_summary_is_offline(self):
        folder=self.make()
        state=p.read_state(folder/".pipeline_state.json")
        state["jobs"]={"M":{"red_sp":{"job_id":"999","remote_dir":state["remote_root"]+"/M"}}}
        p.write_state(folder/".pipeline_state.json",state)
        relative=f"fallback/{folder.name}/M/red_sp.out"
        payload=io.BytesIO()
        with tarfile.open(fileobj=payload,mode="w:gz") as archive:
            content=self.output("red_sp",-101).encode()
            info=tarfile.TarInfo(relative);info.size=len(content)
            archive.addfile(info,io.BytesIO(content))
        client=self.fake_client()
        def get(remote,local,callback=None):
            Path(local).write_bytes(payload.getvalue())
            if callback:callback(len(payload.getvalue()),len(payload.getvalue()))
        client.open_sftp.return_value.get.side_effect=get
        with patch.object(c,"_connect_paramiko",return_value=client) as connect:
            self.assertEqual(f.collect_runs(self.config,"B"),1)
        connect.assert_called_once();client.open_sftp.assert_called_once()
        self.assertTrue(f.collected_output(folder,p.read_state(folder/".pipeline_state.json"),"M","red_sp"))
        packaging=next(cmd for cmd in self.commands if 'list_file=$(mktemp)' in cmd)
        self.assertNotIn("red_sp.chk",packaging)
        (self.root/"M/red_sp.out").unlink()
        with patch.object(p,"run_remote") as remote:
            self.summary()
        remote.assert_not_called()

    def test_gui_compact_settings_editor_save_and_result_mapping(self):
        from tkinter import Tk
        root=Tk();root.withdraw();self.addCleanup(root.destroy)
        gui=dft_gui.DFTGui(root)
        gui.work_root_var.set(str(self.base))
        page=gui.fallback_page
        page.refresh_batches();page.batch.set("B");page.load_batch()
        self.assertEqual(page.batch_combo.cget("values"),("B",))
        labels=[gui.notebook.tab(tab,"text") for tab in gui.notebook.tabs()]
        self.assertEqual(labels[labels.index("结果浏览")+1],"任务重算")
        initial=gui.sp_method_var.get()
        page.vars[("quantum_chemistry","single_point_method")].set("CAM-B3LYP")
        self.assertEqual(gui.sp_method_var.get(),initial)
        folder=self.make()
        page.run_id.set(folder.name);page.load_run()
        page.tree.selection_set("M:red_sp")
        page.open_editor()
        self.addCleanup(lambda:page.editor.destroy() if page.editor and page.editor.winfo_exists() else None)
        text=page.editor_text.get("1.0","end-1c")
        page.editor_text.delete("1.0",'end')
        page.editor_text.insert("1.0",text.replace("# ","# SCF=XQC ",1))
        self.assertTrue(page.editor_save())
        self.assertIn("SCF=XQC",(folder/"M/red_sp.gjf").read_text(encoding="utf-8"))
        relative=f"batches/B/fallback/{folder.name}/M/red_sp.out"
        self.assertEqual(gui._result_location(relative),("M","red_sp"))
        self.assertEqual(dft_gui.molecule_folder_for_remote_result(relative,self.base),folder/"M")


if __name__=="__main__":unittest.main()
