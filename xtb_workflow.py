"""Local xTB preparation and batch-scoped Gaussian submissions (no reconnects)."""
from __future__ import annotations

import argparse
import hashlib
import json
import math
import os
from pathlib import Path
import re
import shlex
import shutil
import subprocess
import tarfile
import threading
import time
import uuid

import cluster_access
import pipeline as p


DEFAULT_EXECUTABLE = p.SCRIPT_DIR.parent / "xtb-6.8.0-windows-x86_64-openblas/stage/bin/xtb.exe"
REDOX_STAGES = ("ox_opt", "red_opt", "ox_sp", "red_sp")


def _check_cancel(cancel):
    if cancel.is_set():
        raise p.PipelineError("操作已停止；已提交到集群的任务不会自动取消。")


def _write_json(path, data):
    temporary = path.with_suffix(path.suffix + ".tmp")
    temporary.write_text(json.dumps(data, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    temporary.replace(path)


def read_xyz(path):
    from rdkit import Chem
    lines = path.read_text(encoding="utf-8").splitlines()
    try:
        n = int(lines[0])
        atoms = []
        for line in lines[2:]:
            if not line.strip():
                continue
            symbol, *xyz = line.split()
            values = tuple(float(v) for v in xyz)
            if len(values) != 3 or not all(math.isfinite(v) for v in values):
                raise ValueError("invalid coordinate")
            atoms.append((Chem.GetPeriodicTable().GetAtomicNumber(symbol), *values))
        if len(atoms) != n or n < 1:
            raise ValueError("atom count mismatch")
        return atoms
    except (ValueError, IndexError, RuntimeError) as exc:
        raise p.PipelineError(f"无效的 xTB XYZ 文件：{path}: {exc}") from exc


def validate_geometry(path, sdf, molecule_id):
    """Keep original graph/order; reject obvious bond rupture or new contacts."""
    from rdkit import Chem
    atoms = read_xyz(path)
    xyz, updated_sdf = p.replace_sdf_geometry(sdf, atoms, molecule_id)
    mol = Chem.MolFromMolBlock(sdf.split("$$$$")[0], removeHs=False)
    bonds = {tuple(sorted((b.GetBeginAtomIdx(), b.GetEndAtomIdx()))) for b in mol.GetBonds()}
    table = Chem.GetPeriodicTable()
    for i, left in enumerate(atoms):
        for j in range(i + 1, len(atoms)):
            right = atoms[j]
            distance = math.dist(left[1:], right[1:])
            radii = table.GetRcovalent(left[0]) + table.GetRcovalent(right[0])
            if (i, j) in bonds and distance > 1.6 * radii:
                raise p.PipelineError(f"{molecule_id}: xTB 后疑似断键 {i+1}–{j+1}；请检查 {path}")
            if (i, j) not in bonds and distance < 1.05 * radii:
                raise p.PipelineError(f"{molecule_id}: xTB 后疑似新成键/碰撞 {i+1}–{j+1}；请检查 {path}")
    return xyz, updated_sdf


def optimize(input_xyz, sdf, folder, charge, multiplicity, executable, threads, solvent,
             emit, cancel, timeout=1800):
    """Run in a private directory, stream relevant log lines, validate convergence."""
    if threads < 1 or threads > (os.cpu_count() or 1):
        raise p.PipelineError("xTB 线程数必须在 1 到本机逻辑处理器数之间。")
    if not executable.is_file():
        raise p.PipelineError(f"找不到 xTB 程序：{executable}")
    atoms = read_xyz(input_xyz)
    if multiplicity < 1 or (sum(a[0] for a in atoms) - charge - (multiplicity - 1)) % 2:
        raise p.PipelineError("xTB 电荷与自旋多重度不匹配。")
    signature = hashlib.sha256(json.dumps({
        "input": input_xyz.read_text(encoding="utf-8"), "sdf": sdf, "charge": charge,
        "multiplicity": multiplicity, "method": "gfn2", "level": "tight", "solvent": solvent,
        "executable": str(executable.resolve()), "exe_size": executable.stat().st_size,
        "exe_mtime": executable.stat().st_mtime_ns,
    }, sort_keys=True).encode()).hexdigest()
    folder.mkdir(parents=True, exist_ok=True)
    result_path = folder / "result.json"
    try:
        saved = json.loads(result_path.read_text(encoding="utf-8"))
    except (OSError, ValueError):
        saved = {}
    if saved.get("signature") == signature and saved.get("status") == "complete":
        result = folder / "xtbopt.xyz"
        if result.is_file() and saved.get("output_sha256") == hashlib.sha256(result.read_bytes()).hexdigest():
            xyz, updated_sdf = validate_geometry(result, sdf, folder.parent.name)
            emit(f"缓存命中：{folder}")
            return xyz, updated_sdf
    _check_cancel(cancel)
    # Distinct runs keep all prior diagnostics, including failed attempts.
    if any(folder.iterdir()):
        archive = folder / ("previous_" + uuid.uuid4().hex[:10])
        archive.mkdir()
        for item in list(folder.iterdir()):
            if item != archive and item.is_file():
                item.replace(archive / item.name)
    local_input = folder / "input.xyz"
    local_input.write_bytes(input_xyz.read_bytes())
    command = [str(executable.resolve()), "input.xyz", "--gfn", "2", "--opt", "tight",
               "--chrg", str(charge), "--uhf", str(multiplicity - 1), "--alpb", solvent, "--norestart"]
    env = os.environ.copy()
    env.pop("DFT_CLUSTER_PASSWORD", None)
    env.update(OMP_NUM_THREADS=str(threads), OPENBLAS_NUM_THREADS=str(threads),
               OMP_MAX_ACTIVE_LEVELS="1", OMP_STACKSIZE="256M")
    env.pop("XTBPATH", None)  # Use the packaged defaults, as in the verified local trial.
    record = {"signature": signature, "command": command, "threads": threads,
              "started_at": p.utc_now(), "status": "running"}
    _write_json(result_path, record)
    started = time.monotonic()
    output = folder / "xtb.stdout.log"
    error = folder / "xtb.stderr.log"
    process = None
    try:
        with output.open("wb") as stdout, error.open("wb") as stderr:
            process = subprocess.Popen(command, cwd=folder, env=env, stdout=stdout, stderr=stderr,
                                       creationflags=subprocess.CREATE_NO_WINDOW if os.name == "nt" else 0)
            offset = 0
            last_heartbeat = 0.0
            with output.open("r", encoding="utf-8", errors="replace") as reader:
                while True:
                    _check_cancel(cancel)
                    if time.monotonic() - started > timeout:
                        raise p.PipelineError(f"xTB 超时（{timeout} 秒）：{folder}")
                    reader.seek(offset)
                    for line in reader:
                        if re.search(r"CYCLE\s+\d+|CONVERGED|FAILED|gradient norm|TOTAL ENERGY", line):
                            emit(line.strip())
                    offset = reader.tell()
                    if process.poll() is not None:
                        break
                    if time.monotonic() - last_heartbeat >= 2:
                        emit(f"xTB 运行中：{time.monotonic()-started:.1f} 秒 · {folder.parent.name}/{folder.name}")
                        last_heartbeat = time.monotonic()
                    time.sleep(0.2)
        text = output.read_text(encoding="utf-8", errors="replace")
        record["returncode"] = process.returncode
        if process.returncode or "GEOMETRY OPTIMIZATION CONVERGED" not in text or (folder / "NOT_CONVERGED").exists():
            details = error.read_text(encoding="utf-8", errors="replace")[-5000:]
            raise p.PipelineError(f"xTB 未成功收敛：{folder}\n{details}\n{text[-2500:]}")
        xyz, updated_sdf = validate_geometry(folder / "xtbopt.xyz", sdf, folder.parent.name)
        record.update(status="complete", output_sha256=hashlib.sha256((folder / "xtbopt.xyz").read_bytes()).hexdigest())
        return xyz, updated_sdf
    except Exception as exc:
        record.update(status="failed", error=str(exc))
        raise
    finally:
        if process is not None and process.poll() is None:
            process.kill()
            process.wait()
        record.update(wall_seconds=round(time.monotonic()-started, 3), finished_at=p.utc_now())
        _write_json(result_path, record)
        emit(f"xTB {record['status']} · {record['wall_seconds']} 秒 · {folder}")


def check_active(config, state, ids, stages):
    """One scheduler query before replacing any live files; failures stop the action."""
    result = p.run_remote(config, "bjobs -a -noheader -o 'jobid stat job_name'", timeout=60)
    text = result.stdout + "\n" + result.stderr
    empty = bool(re.fullmatch(r"\s*No (?:(?:matching|unfinished) )?jobs? found\.?\s*", text, re.I))
    if result.returncode and not empty:
        raise p.PipelineError("无法确认活动任务，已停止更新：" + text)
    job_ids, names = set(), set()
    for molecule in ids:
        jobs = state.get("jobs", {}).get(molecule, {})
        controller = jobs.get("workflow", {})
        if controller.get("job_id"):
            job_ids.add(str(controller["job_id"]))
        for stage in stages:
            job = jobs.get(stage, {})
            if job.get("job_id"):
                job_ids.add(str(job["job_id"]))
            # Names without a batch discriminator also belong to unrelated
            # batches; only saved IDs and controller-qualified names are safe.
            task = job.get("task_id") or job.get("parent_job_id") or controller.get("job_id")
            if task:
                names.add(f"wf{task}_{molecule}_{stage}")
    for line in result.stdout.splitlines():
        fields = line.split()
        if len(fields) >= 3 and fields[1] not in p.TERMINAL_STATUSES:
            if fields[0] in job_ids or fields[2] in names:
                raise p.PipelineError(f"仍有活动任务，未替换文件：{line.strip()}")


def _stage_input(folder, stage, xyz, manifest, config, *, use_parent_checkpoint=True):
    # Preserve the successful preoptimized starting geometry for subsequent manual retries.
    (folder / f"{stage}_start.xyz").write_text(xyz, encoding="utf-8")
    if stage in p.FREE_ENERGY_STAGES:
        gjf = p.render_free_energy_stage_gjf(
            stage, manifest, xyz, config, manifest.get("gaussian_connectivity", ""),
            use_parent_checkpoint=use_parent_checkpoint,
        )
    else:
        gjf = p.render_stage_gjf(stage, manifest, xyz, config, manifest.get("gaussian_connectivity", ""))
    (folder / f"{stage}.gjf").write_text(gjf, encoding="utf-8", newline="\n")
    (folder / f"{stage}.lsf").write_text(p.render_lsf(stage, manifest["id"], config), encoding="utf-8", newline="\n")


def submit_redox(config, batch_id, state, ids, emit, cancel):
    """Replace just four stages, submit each once, and persist every acknowledgement."""
    root = p.batch_directory(config, batch_id)
    remote_root = state.get("remote_root") or p.selected_remote_root(argparse.Namespace(batch_id=batch_id), config)
    token = "xtb_" + time.strftime("%Y%m%d_%H%M%S") + "_" + uuid.uuid4().hex[:8]
    bundle = root / ("." + token + ".tar.gz")
    try:
        with tarfile.open(bundle, "w:gz") as archive:
            for molecule in ids:
                for stage in REDOX_STAGES:
                    for ext in ("gjf", "lsf"):
                        archive.add(root / molecule / f"{stage}.{ext}", arcname=f"{molecule}/{stage}.{ext}")
        home = p.remote_home(config)
        remote_bundle = f"{home}/.{token}.tar.gz"
        _check_cancel(cancel)
        emit("上传氧化/还原态 DFT 输入包…")
        uploaded = cluster_access.upload_file(config, bundle, remote_bundle)
        if uploaded.returncode:
            raise p.PipelineError("上传失败，未重试：" + uploaded.stderr)
        # Recheck after local optimization, in case the old workflow started while we worked.
        check_active(config, state, ids, REDOX_STAGES)
        commands = ["set -eu", f"mkdir -p -- {shlex.quote(remote_root)}",
                    f"cd -- {shlex.quote(remote_root)}"]
        for molecule in ids:
            names = []
            for stage in REDOX_STAGES:
                names += [f"{stage}.{ext}" for ext in ("gjf", "lsf", "out", "err", "chk", "fchk")]
                names += [f".dft_pipeline_{stage}_submission.{ext}" for ext in ("receipt", "cksum")]
                old_id = str(state.get("jobs", {}).get(molecule, {}).get(stage, {}).get("job_id") or "")
                if old_id.isdigit():
                    names += [old_id + ".out", old_id + ".err"]
            destination = f"legacy/{token}/{molecule}"
            commands += [f"mkdir -p -- {shlex.quote(destination)}"]
            for name in names:
                source = f"{molecule}/{name}"
                commands += [f"if [ -f {shlex.quote(source)} ]; then mv -- {shlex.quote(source)} {shlex.quote(destination + '/' + name)}; fi"]
        commands += [f"tar -xzf {shlex.quote(remote_bundle)} -C {shlex.quote(remote_root)}",
                     f"rm -f -- {shlex.quote(remote_bundle)}"]
        result = p.run_remote(config, "\n".join(commands), timeout=180)
        if result.returncode:
            raise p.PipelineError("远端归档/更新失败，已停止：" + result.stderr)
        for stage in REDOX_STAGES:
            for molecule in ids:
                _check_cancel(cancel)
                dependency = None
                if stage.endswith("_sp"):
                    dependency = state["jobs"][molecule][stage.replace("_sp", "_opt")]["job_id"]
                remote_dir = f"{remote_root}/{molecule}"
                emit(f"提交 {molecule}/{stage}" + (f"，依赖 done({dependency})" if dependency else ""))
                script = ["set -u", "had_error=0"]
                # Keep the site's Gaussian execution script unchanged; dependency is a bsub option.
                block = p.submission_block(remote_dir, molecule, stage)
                if dependency:
                    block = [line.replace(f"bsub < {stage}.lsf", f'bsub -w "done({dependency})" < {stage}.lsf') for line in block]
                result = p.run_remote(config, "\n".join([*script, *block, 'exit "$had_error"']), timeout=120)
                match = p.JOB_ID_RE.search(result.stdout)
                if result.returncode or not match:
                    raise p.PipelineError("提交失败，停止后续提交且不重试：" + result.stdout + result.stderr)
                job = {"job_id": match.group("id"), "submitted_at": p.utc_now(), "last_status": "PEND",
                       "remote_dir": remote_dir, "submission_source": "xtb_redox",
                       "remote_legacy_archive": f"legacy/{token}/{molecule}",
                       "calculation_settings": dict(config["quantum_chemistry"])}
                if dependency:
                    job["dependency_job_id"] = dependency
                state.setdefault("jobs", {}).setdefault(molecule, {})[stage] = job
                p.write_state(root / ".pipeline_state.json", state)
                emit(f"已记录 {molecule}/{stage}：LSF {job['job_id']}")
    finally:
        bundle.unlink(missing_ok=True)


def run_batch(config, batch_id, ids, mode, emit, cancel=None, executable=DEFAULT_EXECUTABLE,
              threads=4, solvent="acetonitrile"):
    """Entry point shared by GUI and offline tests. Only this scope owns SSH."""
    cancel = cancel or threading.Event()
    config = dict(config)
    config["_work_root"] = Path(config.get("_work_root") or config["work_root"])
    root = p.batch_directory(config, batch_id)
    state_path = root / ".pipeline_state.json"
    if mode not in ("neutral", "redox") or not state_path.is_file():
        raise p.PipelineError("请先生成并选择一个批次，再使用 xTB 操作。")
    state = p.read_state(state_path)
    ids = list(dict.fromkeys(ids or sorted(state.get("molecules", {}))))
    if not ids or any(m not in state.get("molecules", {}) or p.safe_id(m) != m for m in ids):
        raise p.PipelineError("批次分子 ID 为空或不匹配。")
    if not solvent.strip() or not executable.is_file():
        raise p.PipelineError("请设置有效的 xTB 程序及 ALPB 溶剂。")
    source_root, source_state = root, state
    # One authenticated client/SFTP channel for all downloads, local work, uploads and submissions.
    with cluster_access.connection_scope(config):
        source_remote = state.get("remote_root") or p.selected_remote_root(argparse.Namespace(batch_id=batch_id), config)
        # Always isolate xTB, even for a fresh batch, so normal result browsing
        # can never pick up an xTB-prepared workflow in the ordinary directory.
        name = "xtb_" + ("s0" if mode == "neutral" else "redox") + "_" + time.strftime("%Y%m%d_%H%M%S") + "_" + uuid.uuid4().hex[:6]
        root = source_root / name
        root.mkdir()
        for molecule in ids:
            (root / molecule).mkdir()
            for item in (source_root / molecule).iterdir():
                if item.is_file() and item.suffix.lower() in {".gjf", ".lsf", ".sdf", ".xyz", ".json"}:
                    shutil.copy2(item, root / molecule / item.name)
        state = {"molecules": {m: dict(source_state["molecules"][m], directory=str(root/m)) for m in ids},
                 "jobs": {}, "remote_root": source_remote + "/" + name,
                 "source_batch": str(source_root), "xtb_mode": mode}
        p.write_state(root / ".pipeline_state.json", state)
        source_state.setdefault("xtb_runs", []).append({
            "folder": name, "mode": mode, "created_at": p.utc_now(), "molecules": ids,
            "remote_root": state["remote_root"],
        })
        p.write_state(state_path, source_state)
        config["_work_root"] = root
        batch_id = None
        emit(f"保留原批次结果；本次 xTB 分支目录：{root}")
        if mode == "redox":
            # Only source S0 must be inactive; the old redox workflow lives in
            # another folder and may continue independently.
            check_active(config, source_state, ids, ("s0_opt",))
        for index, molecule in enumerate(ids, 1):
            _check_cancel(cancel)
            emit(f"[{index}/{len(ids)}] {molecule} · " + ("S0 本地预优化" if mode == "neutral" else "查找已完成的 S0 几何（优先本地）"))
            folder = root / molecule
            manifest = json.loads((folder / "manifest.json").read_text(encoding="utf-8"))
            sdf = (folder / "initial.sdf").read_text(encoding="utf-8")
            if mode == "neutral":
                source = folder / "initial.xyz"
                xyz, updated_sdf = optimize(source, sdf, folder / "xtb_preopt/s0", int(manifest["charge"]),
                                            int(manifest["multiplicity"]), executable, threads, solvent, emit, cancel)
                _stage_input(folder, "s0_opt", xyz, manifest, config)
                (folder / "xtb_preopt/s0/xtbopt.sdf").write_text(updated_sdf, encoding="utf-8")
            else:
                remote_path = f"{source_remote}/{molecule}/s0_opt.out"
                destination = folder / "s0_opt.out"
                last = [0.0]
                def progress(sent, total):
                    _check_cancel(cancel)
                    if time.monotonic() - last[0] > .4 or sent == total:
                        emit(f"下载 {molecule}/s0_opt.out：{sent/1048576:.2f}/{total/1048576:.2f} MB")
                        last[0] = time.monotonic()
                atoms = None
                for candidate in (source_root/molecule/"s0_opt.out", source_root/"collected"/molecule/"s0_opt.out"):
                    if not candidate.is_file():
                        continue
                    try:
                        atoms = completed_s0(candidate)
                        if candidate.resolve() != destination.resolve():
                            shutil.copy2(candidate, destination)
                        emit(f"复用本地已完成 S0 几何：{candidate}")
                        break
                    except p.PipelineError:
                        atoms = None
                if atoms is None:
                    emit(f"本地无有效完整 S0，下载：{remote_path}")
                    result = cluster_access.download_file(config, remote_path, destination, progress)
                    if result.returncode:
                        raise p.PipelineError("下载失败，未重试：" + result.stderr)
                    atoms = completed_s0(destination)
                xyz, s0_sdf = p.replace_sdf_geometry(sdf, atoms, molecule)
                source = folder / "xtb_preopt" / "s0_dft.xyz"
                source.parent.mkdir(parents=True, exist_ok=True)
                source.write_text(xyz, encoding="utf-8")
                for stage, delta in (("ox_opt", 1), ("red_opt", -1)):
                    _check_cancel(cancel)
                    emit(f"[{index}/{len(ids)}] {molecule}/{stage} · xTB 预优化")
                    result_xyz, result_sdf = optimize(source, s0_sdf, folder / "xtb_preopt" / stage,
                        int(manifest["charge"])+delta, 2, executable, threads, solvent, emit, cancel)
                    p.archive_local_stage_files(root, molecule, stage, str(state.get("jobs", {}).get(molecule, {}).get(stage, {}).get("job_id") or ""))
                    _stage_input(folder, stage, result_xyz, manifest, config, use_parent_checkpoint=False)
                    (folder / "xtb_preopt" / stage / "xtbopt.sdf").write_text(result_sdf, encoding="utf-8")
                for stage in ("ox_sp", "red_sp"):
                    p.archive_local_stage_files(root, molecule, stage, str(state.get("jobs", {}).get(molecule, {}).get(stage, {}).get("job_id") or ""))
                    _stage_input(folder, stage, xyz, manifest, config)
        _check_cancel(cancel)
        if mode == "neutral":
            emit("xTB 完成；上传并提交原有七阶段条件工作流…")
            p.submit_free_energy_workflow(argparse.Namespace(
                batch_id=batch_id, ids=ids, force=False, remote_root=state["remote_root"]), config)
        else:
            submit_redox(config, batch_id, state, ids, emit, cancel)
    emit(f"完成：{len(ids)} 个分子，" + ("原有七阶段条件工作流已提交。" if mode == "neutral" else "氧化/还原态优化与依赖单点已提交。"))
    return 0, f"xTB 批次操作完成（{len(ids)} 个分子）\n本地目录：{root}\n远端目录：{state['remote_root']}"


def completed_s0(path):
    atoms = p.parse_gaussian_optimized_geometry(path)
    text = path.read_text(encoding="utf-8", errors="replace")
    if not re.search(r"Normal termination of Gaussian[^\n]*\s*$", text) or p.parse_gaussian_output(path).get("thermal_gibbs_correction_hartree") is None:
        raise p.PipelineError(f"S0 优化+频率尚未完整结束：{path}")
    return atoms
