"""Isolated, explicitly edited Gaussian repairs. All remote operations share a scope."""
from __future__ import annotations

import argparse
import copy
import hashlib
import json
from pathlib import Path
import re
import shlex
import tarfile
import uuid
from datetime import datetime

import cluster_access as c
import pipeline as p

PARENTS = {"s0_opt": None, "ox_opt": "s0_opt", "red_opt": "s0_opt",
           "s0_sp": "s0_opt", "ox_sp": "ox_opt", "red_sp": "red_opt", "td": "s0_opt"}
ORDER = ("s0_opt", "ox_opt", "red_opt", "s0_sp", "ox_sp", "red_sp", "td")


def run_folders(root):
    return sorted((f.parent for f in (root / "fallback").glob("run_*/.pipeline_state.json")), reverse=True)


def read_run(root, run_id):
    if not re.fullmatch(r"run_[A-Za-z0-9_]+", run_id):
        raise p.PipelineError("无效的 fallback 重算编号。")
    folder = root / "fallback" / run_id
    state = p.read_state(folder / ".pipeline_state.json")
    if not state.get("fallback_version"):
        raise p.PipelineError("找不到重算记录，请先生成输入。")
    return folder, state


def selected_stages(stages, descendants=False):
    chosen = set(stages)
    if not chosen or chosen - set(ORDER):
        raise p.PipelineError("请至少选择一个有效阶段。")
    if descendants:
        for stage in ORDER:
            if PARENTS[stage] in chosen:
                chosen.add(stage)
    return [s for s in ORDER if s in chosen]


def valid_output(path, stage):
    """A repair must contain the missing result, not just an SCF before a crash."""
    if not path.is_file():
        return False
    text = path.read_text(encoding="utf-8", errors="replace")
    if not re.search(r"Normal termination of Gaussian[^\n]*\s*$", text):
        return False
    data = p.parse_gaussian_output(path)
    if data.get("has_error_termination"):
        return False
    if stage.endswith("_opt"):
        return "Optimization completed." in text and data.get("thermal_gibbs_correction_hartree") is not None
    if stage == "td":
        return bool(data.get("singlet_roots") or data.get("triplet_roots"))
    return bool(data.get("scf_energies"))


def _signature(path):
    stat = path.stat()
    return {"size": stat.st_size, "mtime_ns": stat.st_mtime_ns}


def collected_output(folder, state, molecule, stage):
    path = folder / molecule / f"{stage}.out"
    job = state.get("jobs", {}).get(molecule, {}).get(stage, {})
    if (path.is_file() and job.get("job_id")
            and job.get("collected_job_id") == job.get("job_id")
            and job.get("collected_remote_signature") == _signature(path)):
        return path, job
    return None


def choose_outputs(root, molecule, outputs, jobs, attempts=None):
    """Prefer valid main outputs with matching parents; resolve repair lineage in DAG order."""
    chosen = dict(outputs)
    chosen_jobs = dict(jobs)
    provenance = {}
    changed_parents = set()
    if attempts is None:
        attempts = [(folder, p.read_state(folder / ".pipeline_state.json")) for folder in run_folders(root)]
    for stage in ORDER:
        parent = PARENTS[stage]
        parent_changed = parent in changed_parents
        if valid_output(chosen[stage], stage) and not parent_changed:
            continue
        if parent_changed:
            # Even a normally terminated old child belongs to another geometry.
            # Keep its file untouched, but don't combine it with a repaired opt.
            chosen[stage] = root / molecule / f".missing_repaired_parent_{stage}.out"
            chosen_jobs[stage] = {}
            changed_parents.add(stage)
        for folder, state in attempts:
            candidate = collected_output(folder, state, molecule, stage)
            if not candidate or not valid_output(candidate[0], stage):
                continue
            dependency = state.get("dependencies", {}).get(molecule, {}).get(stage)
            if parent and dependency:
                expected = root / dependency["relative_dir"] / f"{parent}.out"
                actual = chosen[parent]
                # Main outputs may use the old collected storage convention.
                expected_main = dependency.get("source") == "main"
                actual_main = parent not in provenance
                if not (expected_main and actual_main) and actual.resolve() != expected.resolve():
                    continue
                if not valid_output(actual, parent):
                    continue
                if dependency.get("parent_output_sha256") and hashlib.sha256(actual.read_bytes()).hexdigest() != dependency["parent_output_sha256"]:
                    continue
                expected_id = dependency.get("parent_job_id")
                actual_id = chosen_jobs.get(parent, {}).get("job_id")
                if expected_id and actual_id and str(expected_id) != str(actual_id):
                    continue
            chosen[stage], chosen_jobs[stage] = candidate
            provenance[stage] = str(candidate[0].relative_to(root)).replace("\\", "/")
            changed_parents.add(stage)
            break
    return chosen, chosen_jobs, provenance


def _external_parent(root, main_state, molecule, stage):
    # Prefer a successful main result; remote-only main output is validated at
    # submit time. Locally completed repairs are usable when main is invalid.
    for folder in (root / molecule, root / "collected" / molecule):
        if valid_output(folder / f"{stage}.out", stage):
            return {"source": "main", "relative_dir": molecule,
                    "parent_output_sha256": hashlib.sha256((folder / f"{stage}.out").read_bytes()).hexdigest(),
                    "parent_job_id": main_state.get("jobs", {}).get(molecule, {}).get(stage, {}).get("job_id")}
    for folder in run_folders(root):
        state = p.read_state(folder / ".pipeline_state.json")
        candidate = collected_output(folder, state, molecule, stage)
        if candidate and valid_output(candidate[0], stage):
            return {"source": "fallback", "relative_dir": (folder / molecule).relative_to(root).as_posix(),
                    "parent_output_sha256": hashlib.sha256(candidate[0].read_bytes()).hexdigest(),
                    "parent_job_id": candidate[1]["job_id"]}
    return {"source": "main", "relative_dir": molecule,
            "parent_job_id": main_state.get("jobs", {}).get(molecule, {}).get(stage, {}).get("job_id")}


def _parent_geometry_input(stage, manifest, xyz, config):
    text = p.render_stage_gjf(stage, manifest, xyz, config, manifest.get("gaussian_connectivity", ""))
    if stage in {"ox_opt", "red_opt"}:
        # Geom=Check reads coordinates but keeps explicit charge/multiplicity.
        # No Guess=Read: the neutral wavefunction need not be reused.
        lines = [line for line in text.splitlines() if not re.match(r"(?i)^\s*%oldchk\s*=", line)]
        route_end = next(i for i, line in enumerate(lines) if i > 2 and not line.strip())
        route = " ".join(lines[3:route_end]).replace("Geom=Connectivity", "Geom=Check")
        if "Geom=Check" not in route:
            route += " Geom=Check"
        charge = int(manifest["charge"]) + (1 if stage == "ox_opt" else -1)
        text = "\n".join([*lines[:2], "%oldchk=s0_opt.chk", lines[2], route, "",
                          f"{manifest['id']} {stage} from optimized S0", "", f"{charge} 2", "", ""])
    return text


def render_lsf(stage, molecule, config):
    """Keep the site's execution body, applying only explicit setup/resources."""
    text = p.render_lsf(stage, molecule, config)
    resources = config.get("resources", {})
    cluster = config.get("cluster", {})
    values = {"n": str(int(resources.get("cores", 40))), "q": str(cluster.get("queue") or "short")}
    if int(values["n"]) < 1:
        raise p.PipelineError("核心数必须为正整数。")
    if resources.get("span"):
        values["R"] = '"' + str(resources["span"]).replace('"', '') + '"'
    if resources.get("walltime"):
        values["W"] = str(resources["walltime"])
    for flag, value in values.items():
        if "\n" in value or "\r" in value:
            raise p.PipelineError("LSF 资源字段不能包含换行。")
        pattern = rf"(?m)^#BSUB\s+-{flag}\s+[^\r\n]*"
        if re.search(pattern, text):
            text = re.sub(pattern, lambda m: f"#BSUB -{flag} {value}", text, count=1)
        else:
            text = text.replace("\n", f"\n#BSUB -{flag} {value}\n", 1)
    for directive in resources.get("lsf_directives", []):
        directive = str(directive).strip()
        if not directive:
            continue
        if not directive.startswith("#BSUB ") or "\n" in directive or "\r" in directive:
            raise p.PipelineError("额外 LSF 指令须为单行 #BSUB 指令。")
        if re.match(r"#BSUB\s+-(?:J|w|o|e)\b", directive):
            raise p.PipelineError("额外指令不能覆盖受管的作业名、依赖及输出路径。")
        text = text.replace("\n", "\n" + directive + "\n", 1)
    environment = {"GAUSS_EXEDIR": cluster.get("gaussian_exedir"),
                   "g16root": cluster.get("gaussian_root"), "GAUSS_SCRDIR": cluster.get("scratch_root")}
    for key, value in environment.items():
        if value:
            text = re.sub(rf"(?m)^export {key}=[^\r\n]*", lambda m: f"export {key}={shlex.quote(str(value))}", text)
    if cluster.get("modules"):
        modules = " ".join(shlex.quote(str(value)) for value in cluster["modules"])
        text = re.sub(r"(?m)^module load [^\r\n]*", lambda m: "module load " + modules, text)
    if cluster.get("gaussian_profile"):
        text = re.sub(r"(?m)^source [^\r\n]*", lambda m: "source " + shlex.quote(cluster["gaussian_profile"]), text)
    # Preserve exactly the same stdin/stdout invocation layout as the template.
    command = str(cluster.get("gaussian_command") or "g16")
    text = re.sub(r"(?m)^g16(?= < \$INPUTFILE)", lambda m: " ".join(shlex.quote(v) for v in shlex.split(command)), text)
    guard = "\n".join(_parent_guard(stage))
    if guard:
        text = re.sub(r"(?m)^INPUTFILE=[^\r\n]*", lambda m: m.group(0) + "\n" + guard, text, count=1)
    return text


def prepare(config, batch_id, ids, stages, descendants=True):
    if not batch_id or "/" in batch_id or "\\" in batch_id:
        raise p.PipelineError("任务重算仅接受常规批次。")
    root = p.batch_directory(config, batch_id)
    main_state = p.read_state(root / ".pipeline_state.json")
    ids = list(dict.fromkeys(ids))
    if not ids or any(m not in main_state.get("molecules", {}) or p.safe_id(m) != m for m in ids):
        raise p.PipelineError("请选择批次中的一个或多个分子。")
    stages = selected_stages(stages, descendants)
    token = "run_" + datetime.now().strftime("%Y%m%d_%H%M%S_%f") + "_" + uuid.uuid4().hex[:6]
    folder = root / "fallback" / token
    remote_root = main_state.get("remote_root") or p.selected_remote_root(argparse.Namespace(batch_id=batch_id), config)
    state = {"fallback_version": 1, "batch_id": batch_id, "run_id": token, "created_at": p.utc_now(),
             "remote_root": remote_root.rstrip("/") + "/fallback/" + token, "main_remote_root": remote_root,
             "molecules": {}, "stages": stages, "dependencies": {}, "jobs": {},
             "settings": {k: copy.deepcopy(config.get(k, {})) for k in ("quantum_chemistry", "resources", "cluster")}}
    # Validate and render everything before writing the new run.
    files = {}
    for molecule in ids:
        original = root / molecule
        manifest = json.loads((original / "manifest.json").read_text(encoding="utf-8"))
        xyz = (original / "initial.xyz").read_text(encoding="utf-8")
        state["molecules"][molecule] = {"directory": str(folder / molecule)}
        state["dependencies"][molecule] = {}
        for stage in stages:
            parent = PARENTS[stage]
            if parent:
                dependency = ({"source": "selected", "relative_dir": f"fallback/{token}/{molecule}"}
                              if parent in stages else _external_parent(root, main_state, molecule, parent))
                state["dependencies"][molecule][stage] = dependency
            files[(molecule, stage, "gjf")] = _parent_geometry_input(stage, manifest, xyz, config)
            files[(molecule, stage, "lsf")] = render_lsf(stage, molecule, config)
    folder.mkdir(parents=True)
    for (molecule, stage, ext), text in files.items():
        (folder / molecule).mkdir(exist_ok=True)
        (folder / molecule / f"{stage}.{ext}").write_text(text, encoding="utf-8", newline="\n")
    p.write_state(folder / ".pipeline_state.json", state)
    return folder


def validate_input(text, stage):
    """Keep managed checkpoint filenames/dependency layout while permitting route edits."""
    if not text.strip() or not re.search(r"(?m)^\s*#", text):
        raise p.PipelineError("GJF 缺少 Gaussian route 行。")
    if "--link1--" in text.lower():
        raise p.PipelineError("重算按单阶段管理，请勿在编辑器加入 Link1；可添加相应阶段。")
    checkpoints = re.findall(r"(?im)^\s*%chk\s*=\s*(\S+)\s*$", text)
    old = re.findall(r"(?im)^\s*%oldchk\s*=\s*(\S+)\s*$", text)
    if checkpoints != [f"{stage}.chk"] or old != ([f"{PARENTS[stage]}.chk"] if PARENTS[stage] else []):
        raise p.PipelineError(f"{stage}: 请保留受管的 %chk/%oldchk 文件名；依赖阶段通过页面选择。")
    if stage in {"ox_opt", "red_opt"} and not re.search(r"(?i)\bgeom\s*=\s*check\b", text):
        raise p.PipelineError("氧还态优化须保留 Geom=Check，以读取父 S0 几何并使用明确的电荷/多重度。")


def _hash_inputs(folder, state):
    values = {}
    for molecule in state["molecules"]:
        for stage in state["stages"]:
            path = folder / molecule / f"{stage}.gjf"
            validate_input(path.read_text(encoding="utf-8"), stage)
            values[f"{molecule}/{stage}.gjf"] = hashlib.sha256(path.read_bytes()).hexdigest()
            script = folder / molecule / f"{stage}.lsf"
            proc = re.search(r"(?im)^%nprocshared\s*=\s*(\d+)", path.read_text(encoding="utf-8"))
            slots = re.search(r"(?m)^#BSUB\s+-n\s+(\d+)", script.read_text(encoding="utf-8"))
            if proc and slots and int(proc.group(1)) > int(slots.group(1)):
                raise p.PipelineError(f"{molecule}/{stage}: GJF 核心数超过 LSF 请求核心数，请用资源设置重新生成输入。")
            values[f"{molecule}/{stage}.lsf"] = hashlib.sha256(script.read_bytes()).hexdigest()
    return values


def _parent_guard(stage):
    parent = PARENTS[stage]
    if not parent:
        return []
    # This runs in LSF before the established Gaussian execution body.
    return [f'if [ ! -s "{parent}.chk" ]; then echo "ERROR: missing parent {parent}.chk" >&2; exit 86; fi',
            f"if ! awk 'NF {{last=$0}} END {{exit !(last ~ /Normal termination of Gaussian/)}}' {parent}.out; then echo 'ERROR: parent {parent} incomplete' >&2; exit 86; fi",
            f"if ! grep -q 'Optimization completed.' {parent}.out; then echo 'ERROR: parent {parent} not optimized' >&2; exit 86; fi",
            f"if ! grep -q 'Thermal correction to Gibbs Free Energy' {parent}.out; then echo 'ERROR: parent {parent} frequency incomplete' >&2; exit 86; fi"]


def submit(config, batch_id, run_id, emit=lambda line: None):
    root = p.batch_directory(config, batch_id)
    folder, state = read_run(root, run_id)
    signatures = _hash_inputs(folder, state)
    if state.get("input_signatures") and state["input_signatures"] != signatures:
        raise p.PipelineError("该重算已开始提交，GJF 已改变。请新建重算，避免覆盖正在运行的输入。")
    remote = state["remote_root"]
    token = uuid.uuid4().hex[:12]
    bundle = folder / f".fallback_{token}.tar.gz"
    with c.connection_scope(config):
        if not state.get("uploaded"):
            external_ids = {
                str(dep["parent_job_id"]) for tasks in state["dependencies"].values() for dep in tasks.values()
                if dep["source"] != "selected" and str(dep.get("parent_job_id") or "").isdigit()
            }
            if external_ids:
                status = p.run_remote(config, "bjobs -a -noheader -o 'jobid stat' " + " ".join(sorted(external_ids)), timeout=60)
                if status.returncode and not re.search(r"(?:not found|No .*jobs? found)", status.stdout+status.stderr, re.I):
                    raise p.PipelineError("无法确认父作业状态，未提交：" + status.stderr)
                for line in status.stdout.splitlines():
                    fields = line.split()
                    if len(fields) >= 2 and fields[0] in external_ids and fields[1] not in p.TERMINAL_STATUSES:
                        raise p.PipelineError("未选中的父任务仍在运行或排队；请选择父阶段一同重算，或等待完成：" + line)
            # Guard all external parents before accepting even the first task.
            preflight = ["set -eu"]
            for molecule in state["molecules"]:
                for stage, dep in state["dependencies"][molecule].items():
                    if dep["source"] == "selected":
                        continue
                    parent = PARENTS[stage]
                    source = state["main_remote_root"].rstrip("/") + "/" + dep["relative_dir"]
                    preflight += [f"test -s {shlex.quote(source+'/'+parent+'.chk')} || {{ echo '父检查点缺失：{molecule}/{parent}' >&2; exit 86; }}",
                                  f"awk 'NF {{last=$0}} END {{exit !(last ~ /Normal termination of Gaussian/)}}' {shlex.quote(source+'/'+parent+'.out')}",
                                  f"grep -q 'Optimization completed.' {shlex.quote(source+'/'+parent+'.out')}",
                                  f"grep -q 'Thermal correction to Gibbs Free Energy' {shlex.quote(source+'/'+parent+'.out')}"]
                    if dep.get("parent_output_sha256"):
                        preflight += [f"test \"$(sha256sum -- {shlex.quote(source+'/'+parent+'.out')} | cut -d ' ' -f 1)\" = {shlex.quote(dep['parent_output_sha256'])} || {{ echo '父输出已改变，请重新生成重算输入' >&2; exit 86; }}"]
            result = p.run_remote(config, "\n".join(preflight), timeout=120)
            if result.returncode:
                raise p.PipelineError("父任务尚未成功完成或文件缺失，未提交：" + result.stdout + result.stderr)
            state["input_signatures"] = signatures
            p.write_state(folder / ".pipeline_state.json", state)
            try:
                with tarfile.open(bundle, "w:gz") as archive:
                    for molecule in state["molecules"]:
                        for stage in state["stages"]:
                            for ext in ("gjf", "lsf"):
                                path = folder / molecule / f"{stage}.{ext}"
                                archive.add(path, arcname=f"{molecule}/{path.name}")
                home = p.remote_home(config)
                remote_bundle = f"{home}/.fallback_{token}.tar.gz"
                emit("上传 fallback 输入包…")
                result = c.upload_file(config, bundle, remote_bundle)
                if result.returncode:
                    raise p.PipelineError("上传失败，未重试：" + result.stderr)
                commands = ["set -eu", f"mkdir -p -- {shlex.quote(remote)}",
                            f"tar -xzf {shlex.quote(remote_bundle)} -C {shlex.quote(remote)}",
                            f"rm -f -- {shlex.quote(remote_bundle)}"]
                for molecule in state["molecules"]:
                    for stage, dep in state["dependencies"][molecule].items():
                        if dep["source"] != "selected":
                            parent = PARENTS[stage]
                            source = state["main_remote_root"].rstrip("/") + "/" + dep["relative_dir"]
                            for ext in ("chk", "out"):
                                commands += [f"cp -p -- {shlex.quote(source+'/'+parent+'.'+ext)} {shlex.quote(remote+'/'+molecule+'/'+parent+'.'+ext)}"]
                result = p.run_remote(config, "\n".join(commands), timeout=300)
                if result.returncode:
                    raise p.PipelineError("远端准备失败，未提交：" + result.stderr)
                state["uploaded"] = True
                p.write_state(folder / ".pipeline_state.json", state)
            finally:
                bundle.unlink(missing_ok=True)
        for stage in state["stages"]:
            for molecule in state["molecules"]:
                if state.get("jobs", {}).get(molecule, {}).get(stage, {}).get("job_id"):
                    continue
                dependency = None
                parent = PARENTS[stage]
                dep = state["dependencies"][molecule].get(stage)
                if dep and dep["source"] == "selected":
                    dependency = state["jobs"][molecule][parent]["job_id"]
                remote_dir = remote + "/" + molecule
                # The site's Gaussian execution body is unchanged. bsub owns
                # the dependency and unique job name; a prefix only checks chk.
                block = p.submission_block(remote_dir, molecule, stage)
                options = f"-J {shlex.quote(run_id+'_'+molecule+'_'+stage)}"
                if dependency:
                    options += f' -w "done({dependency})"'
                block = [line.replace(f"bsub < {stage}.lsf", f"bsub {options} < {stage}.lsf") for line in block]
                result = p.run_remote(config, "\n".join(["set -u", "had_error=0", *block, 'exit "$had_error"']), timeout=120)
                match = p.JOB_ID_RE.search(result.stdout)
                if result.returncode or not match:
                    raise p.PipelineError("提交失败；停止后续任务且不重试。已接受的任务记录已保留：" + result.stdout + result.stderr)
                job = {"job_id": match.group("id"), "submitted_at": p.utc_now(), "last_status": "PEND",
                       "remote_dir": remote_dir, "calculation_settings": state["settings"]["quantum_chemistry"]}
                if dependency:
                    job["dependency_job_id"] = dependency
                    state["dependencies"][molecule][stage]["parent_job_id"] = dependency
                state.setdefault("jobs", {}).setdefault(molecule, {})[stage] = job
                p.write_state(folder / ".pipeline_state.json", state)
                emit(f"{molecule}/{stage} → LSF {job['job_id']}" + (f"，依赖 done({dependency})" if dependency else ""))
    return folder


def collect_runs(config, batch_id, run_ids=None, checkpoints=False, emit=lambda line: None):
    """One text archive/transfer for all chosen attempts, optionally chk/fchk."""
    root = p.batch_directory(config, batch_id)
    folders = [read_run(root, rid)[0] for rid in run_ids] if run_ids is not None else run_folders(root)
    if not folders:
        return 0
    states = [(folder, p.read_state(folder / ".pipeline_state.json")) for folder in folders]
    by_remote = {state["main_remote_root"] for _, state in states}
    if len(by_remote) != 1:
        raise p.PipelineError("重算记录的远端批次不一致，请分别回收。")
    remote = next(iter(by_remote))
    names = []
    for folder, state in states:
        for molecule, jobs in state.get("jobs", {}).items():
            for stage, job in jobs.items():
                prefix = f"fallback/{folder.name}/{molecule}/"
                names += [prefix + f"{stage}.out", prefix + job["job_id"] + ".out", prefix + job["job_id"] + ".err"]
                if checkpoints:
                    names += [prefix + stage + ext for ext in (".chk", ".fchk")]
    if not names:
        return 0
    token = uuid.uuid4().hex[:12]
    archive_name = f".fallback_collect_{token}.tar.gz"
    local = root / archive_name
    with c.connection_scope(config):
        commands = ["set -eu", f"cd -- {shlex.quote(remote)}", 'list_file=$(mktemp)',
                    "for item in " + " ".join(shlex.quote(n) for n in sorted(set(names))) + "; do",
                    '  if [ -f "$item" ]; then printf "%s\\n" "$item" >> "$list_file"; fi', "done",
                    f'if [ -s "$list_file" ]; then tar -czf "$HOME/{archive_name}" -T "$list_file"; else echo NO_RESULT_FILES; fi',
                    'rm -f -- "$list_file"']
        result = p.run_remote(config, "\n".join(commands), timeout=300)
        if result.returncode:
            raise p.PipelineError("无法打包 fallback 结果：" + result.stderr)
        if "NO_RESULT_FILES" in result.stdout:
            emit("fallback 暂无结果文件。")
            return 0
        try:
            home = p.remote_home(config)
            def progress(sent, total):
                emit(f"回收 fallback：{sent/1048576:.1f}/{total/1048576:.1f} MB")
            result = c.download_file(config, home + "/" + archive_name, local, progress_callback=progress)
            if result.returncode:
                raise p.PipelineError("回收失败，未重试：" + result.stderr)
            with tarfile.open(local, "r:gz") as archive:
                allowed = set(names)
                actual = set(archive.getnames())
                if actual - allowed:
                    raise p.PipelineError("结果包含未请求的文件，未解包。")
                p.safe_extract(archive, root)
            for folder, state in states:
                for molecule, jobs in state.get("jobs", {}).items():
                    for stage, job in jobs.items():
                        path = folder / molecule / f"{stage}.out"
                        relative = path.relative_to(root).as_posix()
                        if relative in actual:
                            job.update(collected_job_id=job["job_id"], collected_at=p.utc_now(),
                                       collected_remote_signature=_signature(path))
                p.write_state(folder / ".pipeline_state.json", state)
            # No cleanup reconnect on failed transfer: this command is reached
            # only after successful download/extraction on the same session.
            p.run_remote(config, f"rm -f -- {shlex.quote(home+'/'+archive_name)}", timeout=30)
            return len(actual)
        finally:
            local.unlink(missing_ok=True)


def refresh(config, batch_id, run_id):
    folder, _ = read_run(p.batch_directory(config, batch_id), run_id)
    with c.connection_scope(config):
        return p.query_job_statuses(config, folder / ".pipeline_state.json")
