"""Offline connection-count, failure, and summary regressions. No real network."""

import csv
import json
import sys
import tempfile
import threading
import unittest
from pathlib import Path
from unittest.mock import MagicMock, patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import cluster_access as c
import pipeline as p
import dft_gui


class ConnectionTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.root = Path(self.temp.name)
        self.config = {"remote": {"host": "fake-cluster", "user": "fake-user", "port": 22,
                                  "auth_method": "password", "_password": "test-only"}}
        self.patches = [patch.object(c, "_cooldown_file", self.root / "pause.json"),
                        patch.object(c, "_gate_file", self.root / "connect.lock"),
                        patch.object(c, "_cooldown_until", 0.0), patch.object(c, "_cooldown_reason", ""),
                        patch.object(c, "_last_connect", 0.0)]
        for item in self.patches:
            item.start()
            self.addCleanup(item.stop)

    def fake_client(self):
        client = MagicMock()
        def download(remote, local, callback=None):
            Path(local).write_text("downloaded " + remote, encoding="utf-8")
            if callback is not None:
                size = Path(local).stat().st_size
                callback(size, size)
        client.open_sftp.return_value.get.side_effect = download
        return client

    def test_hundred_downloads_and_nested_scope_use_one_handshake_and_sftp(self):
        client = self.fake_client()
        with patch.object(c.paramiko, "SSHClient", return_value=client) as factory:
            with c.connection_scope(self.config):
                for index in range(100):
                    with c.connection_scope(self.config):
                        result = c.download_file(self.config, f"/remote/{index}.out", self.root / f"{index}.out")
                        self.assertEqual(result.returncode, 0)
                client.close.assert_not_called()
            factory.assert_called_once()
        client.connect.assert_called_once()
        client.open_sftp.assert_called_once()
        client.close.assert_called_once()
        client.open_sftp.return_value.close.assert_called_once()
        self.assertEqual(client.open_sftp.return_value.get.call_count, 100)

    def test_remote_multiwfn_deployment_reuses_one_authenticated_connection(self):
        client = self.fake_client()
        commands = []

        def remote(command, timeout=60):
            commands.append(command)
            if 'printf %s "$HOME"' in command:
                payload = b"/home/fake-user"
            elif ".pipeline_binary_sha256" in command:
                payload = b"DEPLOY\n"
            else:
                payload = b""
            channel = MagicMock()
            channel.exit_status_ready.return_value = True
            channel.recv_ready.side_effect = [True, False]
            channel.recv.return_value = payload
            channel.recv_stderr_ready.return_value = False
            channel.recv_exit_status.return_value = 0
            stdout = MagicMock()
            stdout.channel = channel
            return (MagicMock(), stdout, MagicMock())

        def payload(_config, destination):
            Path(destination).write_bytes(b"fake package")
            return "fake-sha256", Path("multiwfn_remote.py")

        client.exec_command.side_effect = remote
        with patch.object(p, "_multiwfn_payload", side_effect=payload), \
                patch.object(c, "upload_file", return_value=c.CommandResult(0, "", "", [])) as upload, \
                patch.object(c.paramiko, "SSHClient", return_value=client) as factory:
            p.deploy_remote_multiwfn(self.config, self.root)

        factory.assert_called_once()
        client.connect.assert_called_once()
        self.assertEqual(client.exec_command.call_count, 3)
        upload.assert_called_once()
        self.assertIn("set -eu", commands[-1])
        self.assertIn("chmod 755", commands[-1])
        self.assertFalse(list(self.root.glob(".multiwfn_*.tar.gz")))

    def test_sftp_download_reports_incremental_byte_progress(self):
        client = self.fake_client()
        updates = []
        def download(remote, local, callback=None):
            Path(local).write_bytes(b"x" * 100)
            if callback is not None:
                callback(25, 100)
                callback(70, 100)
                callback(100, 100)
        client.open_sftp.return_value.get.side_effect = download
        with patch.object(c.paramiko, "SSHClient", return_value=client):
            with c.connection_scope(self.config):
                result = c.download_file(self.config, "/large.chk", self.root / "large.chk", lambda sent, total: updates.append((sent, total)))
        self.assertEqual(result.returncode, 0)
        self.assertEqual(updates[:3], [(25, 100), (70, 100), (100, 100)])
        self.assertEqual(updates[-1], (100, 100))

    def test_sftp_transfer_timeout_uses_remote_timeout_setting(self):
        client = self.fake_client()
        self.config["remote"]["timeout_seconds"] = 480
        with patch.object(c.paramiko, "SSHClient", return_value=client):
            with c.connection_scope(self.config):
                result = c.download_file(self.config, "/large.chk", self.root / "large.chk")
        self.assertEqual(result.returncode, 0)
        client.open_sftp.return_value.get_channel.return_value.settimeout.assert_called_once_with(480)

    def test_explicit_redox_orbital_batch_uses_one_connection(self):
        import redox_experiment
        client = self.fake_client()
        def download(remote, local):
            Path(local).write_text(" # B3LYP/def2SVP SP\n --------\n Charge = 0 Multiplicity = 1\n"
                                  " Alpha  occ. eigenvalues -- -0.20000\n"
                                  " Alpha virt. eigenvalues -- -0.05000\n"
                                  " Normal termination of Gaussian\n", encoding="utf-8")
        client.open_sftp.return_value.get.side_effect = download
        with patch.object(c.paramiko, "SSHClient", return_value=client) as factory:
            with c.connection_scope(self.config):
                for index in range(10):
                    result = redox_experiment._reuse_orbitals(f"/molecule{index}.out", True, self.config,
                        {"id": f"M{index}", "charge": 0, "multiplicity": 1}, self.root / f"M{index}.out")
                    self.assertIn("HOMO_eV", result)
        factory.assert_called_once()
        client.connect.assert_called_once()
        client.open_sftp.assert_called_once()
        self.assertEqual(client.open_sftp.return_value.get.call_count, 10)

    def test_refreshing_multiple_job_batches_reuses_one_authenticated_connection(self):
        from tkinter import Tk
        root = Tk()
        root.withdraw()
        gui = dft_gui.DFTGui(root)
        gui.work_root_var.set(str(self.root))
        self.addCleanup(root.destroy)
        for batch_id in ("batch_a", "batch_b"):
            state_path = self.root / "batches" / batch_id / ".pipeline_state.json"
            state_path.parent.mkdir(parents=True)
            state_path.write_text(json.dumps({
                "molecules": {"M": {}},
                "jobs": {"M": {"s0": {"job_id": "1001", "last_status": "RUN"}}},
            }), encoding="utf-8")
        gui.refresh_job_batches()
        self.assertEqual(gui.job_batches_tree.set("batch_a", "status"), "RUN 1")
        gui.job_batches_tree.selection_set(("batch_a", "batch_b"))
        gui._show_selected_job_batch()
        self.assertEqual(len(gui.jobs_tree.get_children()), 2)
        client = self.fake_client()
        channel = MagicMock()
        channel.exit_status_ready.return_value = True
        channel.recv_ready.return_value = False
        channel.recv_stderr_ready.return_value = False
        channel.recv_exit_status.return_value = 0
        stdout = MagicMock()
        stdout.channel = channel
        client.exec_command.return_value = (MagicMock(), stdout, MagicMock())

        def query(_config, _path):
            return c.run_remote(self.config, "true")

        def task(_label, worker, on_done=None):
            code, output = worker()
            self.assertEqual(code, 0, output)
            if on_done:
                on_done(code, output)

        with patch.object(gui, "_config_for_action", return_value=self.config), \
                patch.object(gui, "_start_task", side_effect=task), \
                patch.object(dft_gui.dft_pipeline, "query_job_statuses", side_effect=query), \
                patch.object(c.paramiko, "SSHClient", return_value=client) as factory:
            gui.refresh_selected_job_batches()
        factory.assert_called_once()
        client.connect.assert_called_once()
        self.assertEqual(client.exec_command.call_count, 2)

    def test_failure_closes_client_and_blocks_alternate_ip_without_new_handshake(self):
        client = self.fake_client()
        client.connect.side_effect = c.paramiko.SSHException("Error reading SSH protocol banner")
        with patch.object(c.paramiko, "SSHClient", return_value=client) as factory:
            first = c.download_file(self.config, "/one.out", self.root / "one.out")
            self.config["remote"]["host"] = "alternate-fake-ip"
            second = c.download_file(self.config, "/two.out", self.root / "two.out")
        self.assertNotEqual(first.returncode, 0)
        self.assertNotEqual(second.returncode, 0)
        self.assertIn("暂停", second.stderr)
        factory.assert_called_once()
        client.close.assert_called_once()
        self.assertTrue(c._cooldown_file.is_file())

    def test_shared_pause_file_blocks_a_new_process_state(self):
        c._pause_connections("SSH 握手失败")
        with patch.object(c, "_cooldown_until", 0.0), patch.object(c.paramiko, "SSHClient") as factory:
            with self.assertRaises(c.ConnectionPausedError):
                c._connect_paramiko(self.config)
        factory.assert_not_called()

    def test_failed_transfer_preserves_existing_file_and_does_not_reconnect(self):
        client = self.fake_client()
        destination = self.root / "s0.out"
        destination.write_text("previous successful download")
        def fail(remote, local):
            Path(local).write_text("incomplete")
            raise EOFError("connection lost")
        client.open_sftp.return_value.get.side_effect = fail
        with patch.object(c.paramiko, "SSHClient", return_value=client) as factory:
            result = c.download_file(self.config, "/s0.out", destination)
        self.assertNotEqual(result.returncode, 0)
        self.assertEqual(destination.read_text(), "previous successful download")
        self.assertFalse(list(self.root.glob(".download_*")))
        factory.assert_called_once()
        self.assertTrue(c._cooldown_file.is_file())

    def test_failed_scoped_transfer_never_reuses_broken_channel(self):
        client = self.fake_client()
        client.open_sftp.return_value.get.side_effect = EOFError("connection lost")
        with patch.object(c.paramiko, "SSHClient", return_value=client):
            with c.connection_scope(self.config):
                first = c.download_file(self.config, "/first.out", self.root / "first.out")
                second = c.download_file(self.config, "/second.out", self.root / "second.out")
        self.assertEqual(first.returncode, c.CONNECTION_PAUSED_EXIT)
        self.assertEqual(second.returncode, c.CONNECTION_PAUSED_EXIT)
        client.connect.assert_called_once()
        client.open_sftp.return_value.get.assert_called_once()

    def test_key_login_respects_shared_pause_without_launching_openssh(self):
        c._pause_connections("simulated handshake failure")
        config = {"remote": {"host": "fake-key-host", "auth_method": "ssh_key"}}
        with patch.object(c.subprocess, "run") as run:
            result = c.run_remote(config, "true")
        self.assertEqual(result.returncode, c.CONNECTION_PAUSED_EXIT)
        run.assert_not_called()

    def test_openssh_failure_stops_alternate_host_attempt(self):
        config = {"remote": {"host": "fake-key-host", "auth_method": "ssh_key"}}
        failure = c.subprocess.CompletedProcess(["ssh"], 255, "", "connection reset")
        with patch.object(c.subprocess, "run", return_value=failure) as run:
            first = c.run_remote(config, "true")
            config["remote"]["host"] = "alternate-fake-host"
            second = c.run_remote(config, "true")
        self.assertEqual(first.returncode, c.CONNECTION_PAUSED_EXIT)
        self.assertEqual(second.returncode, c.CONNECTION_PAUSED_EXIT)
        run.assert_called_once()

    def make_gui(self):
        from tkinter import Tk
        root = Tk()
        root.withdraw()
        gui = dft_gui.DFTGui(root)
        gui.work_root_var.set(str(self.root))
        self.addCleanup(root.destroy)
        output = self.root / "batches" / "screen" / "M" / "s0.out"
        output.parent.mkdir(parents=True)
        output.write_text(" SCF Done: E(RB3LYP) = -100.000000 A.U.\n Normal termination of Gaussian\n")
        entry = {"remote": True, "relative": "batches/screen/M/s0.out", "remote_path": "/remote/s0.out"}
        def task(label, worker, on_done=None):
            code, text = worker()
            self.assertEqual(code, 0)
            if on_done:
                on_done(code, text)
        return gui, output, entry, task

    def test_offline_summary_never_requests_authentication_or_network(self):
        gui, output, entry, task = self.make_gui()
        gui.summary_offline_var.set(True)
        with patch.object(gui, "_selected_result_entries", return_value=[entry]), patch.object(gui, "_config_for_action") as auth, patch.object(gui, "_start_task", side_effect=task), patch.object(c, "_connect_paramiko") as connect, patch.object(c, "download_file") as download:
            gui._summarize_selected_outputs()
        auth.assert_not_called()
        connect.assert_not_called()
        download.assert_not_called()
        self.assertEqual(len(list(output.parents[1].glob("results_summary*.csv"))), 2)

    def test_optional_lsf_download_failure_still_writes_full_and_terse_summary(self):
        gui, output, entry, task = self.make_gui()
        lsf = {"remote": True, "relative": "batches/screen/M/123.out", "remote_path": "/remote/123.out", "category": "LSF Job stdout", "size": "1 KB", "modified": ""}
        state = output.parents[1] / ".pipeline_state.json"
        state.write_text(json.dumps({"jobs": {"M": {"s0": {"job_id": "123"}}}}))
        gui.remote_result_entries = {"lsf": lsf}
        def download(config, remote, local):
            return c.CommandResult(1 if remote.endswith("123.out") else 0, "", "simulated connection lost", [])
        with patch.object(gui, "_selected_result_entries", return_value=[entry]), patch.object(gui, "_config_for_action", return_value=self.config), patch.object(gui, "_start_task", side_effect=task), patch.object(c, "download_file", side_effect=download):
            gui._summarize_selected_outputs()
        files = list(output.parents[1].glob("results_summary*.csv"))
        self.assertEqual(len(files), 2)
        with files[0].open(encoding="utf-8-sig") as handle:
            row = next(csv.DictReader(handle))
        self.assertEqual(row["lsf_run_to_done_duration"], "")

    def test_batch_status_failure_stops_without_waiting_or_retrying(self):
        gui, _, _, _ = self.make_gui()
        config = {"work_root": str(self.root), "remote": {}}
        commands = []
        result = []
        def run(config, command, *args):
            commands.append(command)
            return (2, "ConnectionPausedError: simulated banner failure") if command == "status" else (0, "ok")
        def task(label, worker, on_done=None):
            # Run as a worker would, with no real network or Tk calls in it.
            thread = threading.Thread(target=lambda: result.append(worker()))
            thread.start()
            thread.join(5)
            self.assertFalse(thread.is_alive(), "Failed status must not enter a timed retry loop")
        with patch.object(gui, "_run_pipeline", side_effect=run), patch.object(gui, "_start_task", side_effect=task):
            gui._launch_batch_monitor(config, "failure", self.root / "molecules.csv", [], 0, 1, submit_first=True)
        self.assertEqual(commands, ["prepare", "submit", "status"])
        self.assertEqual(result[0][0], 2)
        self.assertIn("不自动重连", result[0][1])


if __name__ == "__main__":
    unittest.main()
