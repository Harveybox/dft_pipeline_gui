"""Isolated redox experiments with calculated or explicitly imported orbitals."""

from __future__ import annotations

import argparse
import copy
import csv
import hashlib
import json
import re
import shlex
from datetime import datetime
from pathlib import Path

import cluster_access
import pipeline as p


ROUTES = {
    "orbital": "HOMO/LUMO（S₀ 优化＋单点，无带电态计算）",
    "vertical": "固定几何 ΔSCF（两次单点）",
    "relaxed": "带电态优化＋单点（无频率）",
    "free_energy": "带电态优化＋频率＋单点",
}
SOURCES = {"new": "从 SMILES 优化 S₀", "local": "复用本地优化输出", "remote": "复用集群优化输出"}
TERMINAL = {"DONE", "EXIT", "ZOMBI", "BLOCKED_DEPENDENCY", "CANCELLED"}


def _orbital_values(path: Path, record: dict) -> dict | None:
    """Only accept completed parent-state outputs, never scheduler text."""
    if not path.is_file():
        return None
    parsed = p.parse_gaussian_output(path)
    if not parsed["termination_count"] or parsed.get("has_error_termination"):
        return None
    if parsed.get("homo_hartree") is None or parsed.get("lumo_hartree") is None:
        return None
    text = path.read_text(encoding="utf-8", errors="replace")
    charges = re.findall(r"Charge\s*=\s*(-?\d+)\s+Multiplicity\s*=\s*(\d+)", text)
    if charges and any((int(q), int(m)) != (record["charge"], record["multiplicity"]) for q, m in charges):
        return None
    summary = p.parse_gaussian_summary(path)
    homo = parsed["homo_hartree"] * p.HARTREE_TO_EV
    lumo = parsed["lumo_hartree"] * p.HARTREE_TO_EV
    return {"HOMO_eV": homo, "LUMO_eV": lumo, "HOMO_LUMO_gap_eV": lumo - homo,
            "orbital_methods": summary.get("calculation_methods", "")}


def _orbital_overrides(args, records: list[dict]) -> dict[str, str]:
    overrides = {}
    selected = {record["id"] for record in records}
    for item in getattr(args, "orbital_output", None) or []:
        molecule_id, separator, path = item.partition("=")
        molecule_id, path = molecule_id.strip(), path.strip()
        if not separator or not path or molecule_id not in selected or molecule_id in overrides:
            raise p.PipelineError("指定轨道输出须为不重复的已选分子ID=文件路径：" + item)
        if getattr(args, "orbital_output_remote", False) and not path.startswith("/"):
            raise p.PipelineError("集群轨道输出请使用绝对路径：" + path)
        overrides[molecule_id] = path
    if overrides and "orbital" not in args.routes:
        raise p.PipelineError("指定轨道输出时须勾选 HOMO/LUMO 路线。")
    return overrides


def _reuse_orbitals(path: str, remote: bool, config: dict, record: dict, destination: Path) -> dict:
    """Snapshot only the exact file explicitly selected by the user."""
    if remote:
        provenance = path
        transfer = cluster_access.download_file(config, path, destination)
        if transfer.returncode:
            destination.unlink(missing_ok=True)
            raise p.PipelineError(transfer.stderr or "下载轨道输出失败；已停止连接操作。")
    else:
        candidate = Path(path).expanduser()
        if not candidate.is_file():
            raise p.PipelineError(f"指定轨道输出不存在：{candidate}")
        provenance = str(candidate.resolve())
        destination.write_bytes(candidate.read_bytes())
    values = _orbital_values(destination, record)
    if values is None:
        destination.unlink(missing_ok=True)
        raise p.PipelineError(f"{record['id']}: 指定输出缺少有效母体 HOMO/LUMO，请检查正常结束标记、电荷及多重度。不会自动换用其他文件或补算。")
    return {**values, "orbital_source": provenance, "orbital_snapshot": str(destination.name)}


def batch_root(config: dict, batch_id: str) -> Path:
    if not re.fullmatch(r"[A-Za-z0-9](?:[A-Za-z0-9_.-]{0,98}[A-Za-z0-9])?", batch_id):
        raise p.PipelineError("实验批次 ID 只能包含字母、数字、点、下划线和连字符，且首尾为字母或数字。")
    return Path(config["_work_root"]) / "redox_experiments" / batch_id


def _read(path: Path) -> dict:
    try:
        return json.loads(path.read_text(encoding="utf-8"))
    except (OSError, ValueError) as exc:
        raise p.PipelineError(f"无法读取实验文件 {path}: {exc}") from exc


def _saved_config(current: dict, manifest: dict) -> dict:
    """Use frozen calculation settings, with the current transport credentials."""
    result = copy.deepcopy(manifest["config"])
    result["remote"] = copy.deepcopy(current.get("remote", {}))
    result["_work_root"] = current["_work_root"]
    return result


def solvent_settings(config: dict) -> dict:
    """Describe the composite protocol without requiring equal solvent settings."""
    qc = config["quantum_chemistry"]
    opt = p.stage_quantum_chemistry(qc, "opt", qc["optimization_method"])
    sp = p.stage_quantum_chemistry(qc, "sp", qc["single_point_method"])
    optimization = p.scrf_token(opt) or "gas_phase"
    single_point = p.scrf_token(sp) or "gas_phase"
    same = optimization.lower() == single_point.lower()
    return {"optimization_scrf": optimization, "single_point_scrf": single_point,
            "optimization_single_point_solvent_same": same,
            "solvent_protocol_note": "优化与单点溶剂设置一致。" if same else
                "采用复合设置：结构／频率使用优化阶段溶剂设置，最终电子能使用单点阶段设置；未包含改变溶剂设置后的几何弛豫。自由能为相应复合近似。"}


def _unrestricted(method: str) -> str:
    """Prefix U for open-shell Gaussian methods without mangling r2SCAN/revPBE/rCAM-B3LYP."""
    cleaned = method.strip()
    if not cleaned or cleaned[:1].upper() == "U":
        return cleaned
    lowered = cleaned.lower()
    # Only strip a leading restricted-wavefunction prefix like RB3LYP/RM062X/RHF/ROHF,
    # never functional names that intrinsically start with 'r' (revPBE, r2SCAN, rCAM-B3LYP, etc.).
    if lowered.startswith("ro") and len(cleaned) > 2:
        return "U" + cleaned[2:]
    if cleaned.startswith("R") and not lowered.startswith(("rev", "r2", "rcam", "rsh", "rpbe", "rtpss")):
        return "U" + cleaned[1:]
    return "U" + cleaned


def render_input(record: dict, xyz: str, config: dict, route: str, state: str, stem: str,
                 reference_stem: str, source: str = "new") -> tuple[str, int]:
    """All charge jobs read the SAME reference checkpoint, with new charge/spin."""
    qc = config["quantum_chemistry"]
    resources = config["resources"]
    opt_method, sp_method = qc["optimization_method"], qc["single_point_method"]
    opt_qc = p.stage_quantum_chemistry(qc, "opt", opt_method)
    sp_qc = p.stage_quantum_chemistry(qc, "sp", sp_method)
    reference = state == "reference"
    frequency_reference = state == "reference_frequency"
    charge = record["charge"] + {"reference": 0, "reference_frequency": 0, "oxidized": 1, "reduced": -1}[state]
    multiplicity = record["multiplicity"] if reference or frequency_reference else 2
    if not reference and not frequency_reference:
        opt_method, sp_method = _unrestricted(opt_method), _unrestricted(sp_method)
    header = p.gjf_header(record["id"], stem + ".chk", int(resources["cores"]), str(resources["memory"]))
    if not reference:
        prefix = "../reference/" if frequency_reference else "../../reference/"
        header.insert(2, f"%oldchk={prefix}{reference_stem}.chk")
    opt_tokens = p.route_tokens(opt_qc, opt_method, qc["optimization_basis"])
    sp_tokens = p.route_tokens(sp_qc, sp_method, qc["single_point_basis"])
    if frequency_reference:
        first_tokens = opt_tokens + ["Freq", "Geom=Check"]
    elif reference:
        first_tokens = opt_tokens + [p.optimization_option(config)] if source == "new" else sp_tokens + ["SP"]
    elif route == "vertical":
        first_tokens = sp_tokens + ["SP", "Geom=Check"]
    else:
        first_tokens = opt_tokens + [p.optimization_option(config), "Geom=Check"]
        if route == "free_energy":
            first_tokens.append("Freq")
    lines = header + p.route_lines(first_tokens) + ["", f"{record['id']} {route} {state}", "", f"{charge} {multiplicity}"]
    if reference:
        lines += xyz.splitlines()[2:]
    lines += [""]
    # Reference and relaxed geometries receive a high-level energy refinement.
    if (reference and source == "new") or (not reference and not frequency_reference and route != "vertical"):
        lines += ["--Link1--", *p.gjf_header(record["id"], stem + ".chk", int(resources["cores"]), str(resources["memory"])),
                  *p.route_lines(sp_tokens + ["SP", "Geom=AllCheck"]), ""]
    # Gaussian terminates Opt and Freq links separately, even in one route section.
    expected = (2 if source == "new" else 1) if reference else (1 if frequency_reference else {"vertical": 1, "relaxed": 2, "free_energy": 3}[route])
    return "\n".join(lines) + "\n", expected


def prepare(args: argparse.Namespace, config: dict) -> None:
    root = batch_root(config, args.batch_id)
    if root.exists():
        raise p.PipelineError(f"实验批次已存在，输入不会覆盖。请新建批次或提交已有批次：{root}")
    records = p.read_molecules(args.csv)
    selected = set(args.ids or [])
    unknown = selected - {row["id"] for row in records}
    if unknown:
        raise p.PipelineError("CSV 中没有这些分子：" + ", ".join(sorted(unknown)))
    records = [row for row in records if not selected or row["id"] in selected]
    routes = list(dict.fromkeys(args.routes))
    if not records or not routes:
        raise p.PipelineError("请选择至少一个分子和一条路线。")
    calculation_routes = [route for route in routes if route != "orbital"]
    overrides = _orbital_overrides(args, records)
    needs_calculation = bool(calculation_routes) or any(record["id"] not in overrides for record in records)
    qc = config["quantum_chemistry"]
    opt = p.stage_quantum_chemistry(qc, "opt", qc["optimization_method"])
    sp = p.stage_quantum_chemistry(qc, "sp", qc["single_point_method"])
    # Validate routes/dispersion before creating an incomplete batch.
    if needs_calculation:
        p.optimization_option(config)
        p.route_tokens(opt, qc["optimization_method"], qc["optimization_basis"])
        p.route_tokens(sp, qc["single_point_method"], qc["single_point_basis"])
    root.mkdir(parents=True)
    snapshot = copy.deepcopy(config)
    snapshot.pop("_work_root", None)
    snapshot.pop("_config_path", None)
    for key in ("password", "_password"):
        snapshot.get("remote", {}).pop(key, None)
    manifest = {"schema": 1, "batch_id": args.batch_id, "created_at": p.utc_now(),
                "source": args.source, "source_batch": args.source_batch or "", "routes": routes,
                "config": snapshot, "molecules": records, "tasks": [], "orbital_sources": {}, "preparation_complete": False,
                "orbital_output_overrides": overrides, "orbital_output_remote": bool(getattr(args, "orbital_output_remote", False)),
                **solvent_settings(config),
                "timing_note": "Shared reference counted once per hypothetical route; task times summed, excluding queue wait. No TDDFT. Reused S0 optimization time is excluded."}
    p.write_json_atomic(root / "experiment.json", manifest)
    # Snapshot CSV prevents later edits to the main library changing a prepared batch.
    with (root / "molecules.csv").open("w", encoding="utf-8-sig", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=["id", "smiles", "charge", "multiplicity"])
        writer.writeheader()
        writer.writerows({key: row[key] for key in writer.fieldnames} for row in records)
    for record in records:
        molecule_dir = root / record["id"]
        molecule_dir.mkdir()
        if record["id"] in overrides:
            manifest["orbital_sources"][record["id"]] = _reuse_orbitals(
                overrides[record["id"]], manifest["orbital_output_remote"], config, record, molecule_dir / "source_orbitals.out")
        if not calculation_routes and record["id"] in overrides:
            p.write_json_atomic(root / "experiment.json", manifest)
            print(f"REUSED {record['id']}: HOMO/LUMO, 0 Gaussian jobs", flush=True)
            continue
        xyz, sdf, _, metadata = p._build_3d_artifacts(record, config.get("structure", {}))
        if args.source != "new":
            output = molecule_dir / "source_optimized.out"
            if args.source == "local":
                if not args.source_dir:
                    raise p.PipelineError("复用本地结构时，请选择含分子目录的来源目录。")
                candidates = [Path(args.source_dir) / record["id"] / name for name in ("s0_opt.out", "opt.out", "s0.out")]
                if len(records) == 1:
                    candidates += [Path(args.source_dir) / name for name in ("s0_opt.out", "opt.out", "s0.out")]
                errors = []
                for candidate in candidates:
                    try:
                        coordinates = p.parse_gaussian_optimized_geometry(candidate)
                        output.write_bytes(candidate.read_bytes())
                        break
                    except p.PipelineError as exc:
                        errors.append(str(exc))
                else:
                    raise p.PipelineError("没有找到可复用的优化输出：" + "\n".join(errors))
                provenance = str(candidate.resolve())
            else:
                source_args = argparse.Namespace(batch_id=args.source_batch or None)
                provenance, _ = p.download_remote_optimized_output(source_args, config, record["id"], output)
                coordinates = p.parse_gaussian_optimized_geometry(output)
            xyz, sdf = p.replace_sdf_geometry(sdf, coordinates, record["id"])
            metadata["geometry_source"] = provenance
        (molecule_dir / "reference.xyz").write_text(xyz, encoding="utf-8", newline="\n")
        (molecule_dir / "reference.sdf").write_text(sdf, encoding="utf-8", newline="\n")
        p.write_json_atomic(molecule_dir / "structure.json", metadata)
        reference_stem = record["id"] + "_reference"
        states = [("reference", "reference")]
        if "free_energy" in routes:
            states += [("reference_frequency", "reference_frequency")]
        states += [(route, state) for route in calculation_routes for state in ("oxidized", "reduced")]
        for route, state in states:
            relative = f"{record['id']}/{state}" if state in {"reference", "reference_frequency"} else f"{record['id']}/{route}/{state}"
            directory = root / relative
            directory.mkdir(parents=True)
            stem = reference_stem if state == "reference" else (record["id"] + "_reference_frequency" if state == "reference_frequency" else f"{record['id']}_{route}_{state}")
            text, expected = render_input(record, xyz, config, route, state, stem, reference_stem, args.source)
            (directory / f"{stem}.gjf").write_text(text, encoding="utf-8", newline="\n")
            script = p.render_lsf("custom", stem, config, input_stem=stem).replace("\r\n", "\n")
            (directory / f"{stem}.lsf").write_text(script, encoding="utf-8", newline="\n")
            signature = hashlib.sha256((text + script).encode("utf-8")).hexdigest()
            manifest["tasks"].append({"key": relative, "molecule_id": record["id"], "route": route, "state": state,
                                      "directory": relative, "stem": stem, "expected_terminations": expected,
                                      "input_signature": signature,
                                      "charge": record["charge"] + {"reference": 0, "reference_frequency": 0, "oxidized": 1, "reduced": -1}[state],
                                      "multiplicity": record["multiplicity"] if state in {"reference", "reference_frequency"} else 2})
        p.write_json_atomic(root / "experiment.json", manifest)
        print(f"PREPARED {record['id']}: shared reference + {2 * len(calculation_routes)} charge jobs", flush=True)
    manifest["preparation_complete"] = True
    p.write_json_atomic(root / "experiment.json", manifest)
    p.write_json_atomic(root / "state.json", {"jobs": {}})
    _write_csv(root / "input_plan.csv", manifest["tasks"])
    summarize(config, args.batch_id)
    print(f"实验输入：{root}", flush=True)


def _load(config: dict, batch_id: str) -> tuple[Path, dict, dict]:
    root = batch_root(config, batch_id)
    manifest = _read(root / "experiment.json")
    if not manifest.get("preparation_complete"):
        raise p.PipelineError("该批次输入生成未完成，请查看错误并新建批次。")
    state = _read(root / "state.json")
    return root, manifest, state


def _write_csv(path: Path, rows: list[dict]) -> None:
    if not rows:
        return
    fields = list(dict.fromkeys(key for row in rows for key in row))
    with path.open("w", encoding="utf-8-sig", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)


def submit(args: argparse.Namespace, config: dict) -> None:
    root, manifest, state = _load(config, args.batch_id)
    if not manifest["tasks"]:
        summarize(config, args.batch_id)
        print("本批次仅复用 HOMO/LUMO，无 Gaussian 作业需要提交。", flush=True)
        return
    p.require_transport(config)
    remote_root = p.resolved_remote_root(config) + "/redox_experiments/" + args.batch_id
    # Frozen destination prevents resuming jobs on another cluster/directory by accident.
    target = {key: config.get("remote", {}).get(key, "") for key in ("host", "user", "port")}
    if state.get("remote_root") and (state["remote_root"] != remote_root or state.get("target") != target):
        raise p.PipelineError("实验已绑定另一集群或工作目录。请恢复原连接设置，或新建实验批次。")
    state.update(remote_root=remote_root, target=target)
    p.write_json_atomic(root / "state.json", state)
    for task in manifest["tasks"]:
        if state["jobs"].get(task["key"], {}).get("job_id"):
            continue
        local_dir = root / task["directory"]
        stem = task["stem"]
        text = (local_dir / f"{stem}.gjf").read_text(encoding="utf-8")
        script = (local_dir / f"{stem}.lsf").read_text(encoding="utf-8")
        if hashlib.sha256((text + script).encode("utf-8")).hexdigest() != task["input_signature"]:
            raise p.PipelineError(f"实验输入已被修改：{task['key']}。请新建批次以保持比较设置一致。")
        reference_key = f"{task['molecule_id']}/reference"
        parent = state["jobs"].get(reference_key, {}) if task["state"] != "reference" else {}
        if task["state"] != "reference" and not parent.get("job_id"):
            raise p.PipelineError(f"缺少参考作业：{reference_key}")
        if parent.get("status") in {"EXIT", "ZOMBI", "CANCELLED"}:
            raise p.PipelineError(f"参考作业失败，请检查输出并新建批次：{reference_key}")
        remote_dir = remote_root + "/" + task["directory"]
        result = p.run_remote(config, "mkdir -p -- " + shlex.quote(remote_dir))
        if result.returncode:
            raise p.PipelineError(result.stderr or "创建远程实验目录失败。")
        for suffix in ("gjf", "lsf"):
            upload = cluster_access.upload_file(config, local_dir / f"{stem}.{suffix}", remote_dir + f"/{stem}.{suffix}")
            if upload.returncode:
                raise p.PipelineError(upload.stderr or "上传实验输入失败。")
        block = "\n".join(p.submission_block(remote_dir, task["key"], stem))
        if parent:
            job_id = str(parent["job_id"])
            if not job_id.isdigit():
                raise p.PipelineError("参考作业 ID 无效。")
            block = block.replace("bsub <", f"bsub -w {shlex.quote('done(' + job_id + ')')} <")
        receipt = p.run_remote(config, "set -u\nhad_error=0\n" + block + '\nexit "$had_error"', timeout=90)
        match = p.JOB_ID_RE.search(receipt.stdout)
        if match:
            state["jobs"][task["key"]] = {"job_id": match.group("id"), "status": "SUBMITTED", "remote_dir": remote_dir,
                                         "submitted_at": p.utc_now(), "dependency_job_id": parent.get("job_id", "")}
            p.write_json_atomic(root / "state.json", state)
        if receipt.returncode or not match:
            raise p.PipelineError(f"提交失败 {task['key']}: {receipt.stdout}\n{receipt.stderr}")
        print(f"SUBMITTED {task['key']} Job <{match.group('id')}>", flush=True)
    summarize(config, args.batch_id)
    print("全部实验作业已提交；带电态作业由 LSF 等待其共享参考作业成功完成。", flush=True)


def _wall_seconds(path: Path) -> int | None:
    if not path.is_file():
        return None
    text = path.read_text(encoding="utf-8", errors="replace")
    values = []
    for label in ("Started at", "Terminated at"):
        match = re.search(rf"(?im)^\s*{label}\s+(.+?)\.?\s*$", text)
        if not match:
            return None
        for fmt in ("%a %b %d %H:%M:%S %Y", "%a %b %d %H:%M %Y"):
            try:
                values.append(datetime.strptime(match.group(1), fmt))
                break
            except ValueError:
                pass
        else:
            return None
    seconds = int((values[1] - values[0]).total_seconds())
    return seconds if seconds >= 0 else None


def parse_task(path: Path, task: dict) -> dict:
    parsed = p.parse_gaussian_output(path)
    text = path.read_text(encoding="utf-8", errors="replace") if path.is_file() else ""
    normal = parsed["termination_count"] >= task["expected_terminations"] and not parsed.get("has_error_termination")
    needs_opt = task["route"] in ("relaxed", "free_energy") or (task["state"] == "reference" and task.get("source", "new") == "new")
    optimized = "Optimization completed." in text
    if needs_opt:
        normal = normal and optimized
    energy = parsed["scf_energies"][-1]["energy_hartree"] if normal and parsed["scf_energies"] else None
    correction_matches = re.findall(r"Thermal correction to Gibbs Free Energy\s*=\s*([+-]?[\d.]+(?:[DE][+-]?\d+)?)", text)
    correction = float(correction_matches[-1].replace("D", "E")) if correction_matches and normal else None
    summary = p.parse_gaussian_summary(path) if path.is_file() else {}
    spin = re.findall(r"S\*\*2 after annihilation\s+([\d.]+)", text)
    if not spin:
        spin = re.findall(r"S\*\*2 before annihilation\s+[\d.]+,\s*after\s+([\d.]+)", text)
    return {"gaussian_complete": normal, "optimization_converged": optimized if needs_opt else "not_requested",
            "energy_hartree": energy, "gibbs_correction_hartree": correction,
            "composite_gibbs_hartree": energy + correction if energy is not None and correction is not None else None,
            "imaginary_frequency_count": len(parsed["imaginary_frequencies"]),
            "s2_after_annihilation": float(spin[-1]) if spin else None,
            "HOMO_eV": summary.get("HOMO_eV", ""), "LUMO_eV": summary.get("LUMO_eV", ""),
            "gaussian_elapsed_seconds": summary.get("total_elapsed_seconds")}


def summarize(config: dict, batch_id: str) -> dict:
    root, manifest, state = _load(config, batch_id)
    task_rows, by_key = [], {}
    for task in manifest["tasks"]:
        job = state["jobs"].get(task["key"], {})
        directory = root / task["directory"]
        parsed = parse_task(directory / (task["stem"] + ".out"), {**task, "source": manifest["source"]})
        seconds = _wall_seconds(directory / (str(job.get("job_id", "")) + ".out"))
        row = {**task, "job_id": job.get("job_id", ""), "status": job.get("status", "NOT_SUBMITTED"),
               **parsed, "lsf_run_seconds": seconds,
               "lsf_run_time": _duration(seconds),
               **{key: manifest["config"]["quantum_chemistry"].get(key, "") for key in (
                   "optimization_method", "optimization_basis", "single_point_method", "single_point_basis",
                   "optimization_solvent_model", "optimization_solvent", "optimization_dispersion",
                   "single_point_solvent_model", "single_point_solvent", "single_point_dispersion",
                   "optimization_force_constants", "optimization_cartesian", "optimization_recalc")},
               "cores": manifest["config"]["resources"].get("cores", ""),
               "memory": manifest["config"]["resources"].get("memory", "")}
        task_rows.append(row)
        by_key[task["key"]] = row
    comparison = []
    for record in manifest["molecules"]:
        reference = by_key.get(record["id"] + "/reference")
        for route in manifest["routes"]:
            if route == "orbital":
                saved = manifest.get("orbital_sources", {}).get(record["id"])
                values = _orbital_values(root / record["id"] / saved["orbital_snapshot"], record) if saved else None
                if not saved and reference and reference["gaussian_complete"]:
                    values = _orbital_values(root / reference["directory"] / (reference["stem"] + ".out"), record)
                complete = values is not None
                seconds = 0 if saved else reference["lsf_run_seconds"] if reference else None
                comparison.append({"batch_id": batch_id, "molecule_id": record["id"], "charge": record["charge"],
                    "route": route, "source": manifest["source"], "complete": complete,
                    "HOMO_eV": values["HOMO_eV"] if complete else None,
                    "LUMO_eV": values["LUMO_eV"] if complete else None,
                    "HOMO_LUMO_gap_eV": values["HOMO_LUMO_gap_eV"] if complete else None,
                    "minus_HOMO_eV": -values["HOMO_eV"] if complete else None,
                    "minus_LUMO_eV": -values["LUMO_eV"] if complete else None,
                    "orbital_source": saved["orbital_source"] if saved else (reference["directory"] + "/" + reference["stem"] + ".out" if reference else ""),
                    "orbital_methods": values.get("orbital_methods", "") if complete else "",
                    "IP_electronic_eV": None, "EA_electronic_eV": None,
                    "oxidation_delta_G_eV": None, "electron_attachment_minus_delta_G_eV": None,
                    "reference_lsf_seconds": seconds, "incremental_lsf_seconds": 0, "total_lsf_seconds": seconds,
                    "incremental_run_time": _duration(0), "total_run_time": _duration(seconds),
                    "reference_optimization_reused": bool(saved) or manifest["source"] != "new",
                    "orbital_output_reused": bool(saved),
                    "note": "轨道能描述符，未换算参比电位。" + ("读取用户指定输出，无计算。" if saved else "使用本批次共享 S₀ 优化／单点结果，无带电态作业。")})
                continue
            ox, red = [by_key[f"{record['id']}/{route}/{state_name}"] for state_name in ("oxidized", "reduced")]
            members = [reference, ox, red]
            frequency = by_key.get(record["id"] + "/reference_frequency") if route == "free_energy" else None
            if frequency:
                members.append(frequency)
            complete = all(row["gaussian_complete"] for row in members)
            result = {"batch_id": batch_id, "molecule_id": record["id"], "charge": record["charge"], "route": route,
                      "source": manifest["source"], "complete": complete,
                      "HOMO_eV": reference["HOMO_eV"], "LUMO_eV": reference["LUMO_eV"],
                      "IP_electronic_eV": None, "EA_electronic_eV": None,
                      "oxidation_delta_G_eV": None, "electron_attachment_minus_delta_G_eV": None,
                      "reference_lsf_seconds": reference["lsf_run_seconds"],
                      "incremental_lsf_seconds": _sum_known([ox["lsf_run_seconds"], red["lsf_run_seconds"]]),
                      "total_lsf_seconds": _sum_known([row["lsf_run_seconds"] for row in members]),
                      "imaginary_frequency_count": sum(row["imaginary_frequency_count"] for row in members),
                      "reference_optimization_reused": manifest["source"] != "new"}
            if complete and all(row["energy_hartree"] is not None for row in members):
                result["IP_electronic_eV"] = (ox["energy_hartree"] - reference["energy_hartree"]) * p.HARTREE_TO_EV
                result["EA_electronic_eV"] = (reference["energy_hartree"] - red["energy_hartree"]) * p.HARTREE_TO_EV
            if complete and route == "free_energy" and not result["imaginary_frequency_count"] and frequency and frequency["gibbs_correction_hartree"] is not None and all(row["composite_gibbs_hartree"] is not None for row in (ox, red)):
                reference_g = reference["energy_hartree"] + frequency["gibbs_correction_hartree"]
                result["oxidation_delta_G_eV"] = (ox["composite_gibbs_hartree"] - reference_g) * p.HARTREE_TO_EV
                result["electron_attachment_minus_delta_G_eV"] = (reference_g - red["composite_gibbs_hartree"]) * p.HARTREE_TO_EV
            result["incremental_run_time"] = _duration(result["incremental_lsf_seconds"])
            result["total_run_time"] = _duration(result["total_lsf_seconds"])
            comparison.append(result)
    for row in comparison:
        row.update(solvent_settings(manifest["config"]))
        if row["route"] == "orbital" and row.get("orbital_output_reused"):
            row.update(optimization_scrf="", single_point_scrf="", optimization_single_point_solvent_same=None,
                       solvent_protocol_note="读取用户指定轨道输出；实际方法／溶剂以该输出为准。")
        baseline = next((other for other in comparison if other["molecule_id"] == row["molecule_id"] and other["route"] == "vertical"), None)
        row["cost_ratio_to_vertical"] = row["total_lsf_seconds"] / baseline["total_lsf_seconds"] if baseline and baseline["total_lsf_seconds"] and row["total_lsf_seconds"] is not None else None
        row["cost_ratio_to_reference"] = row["total_lsf_seconds"] / row["reference_lsf_seconds"] if row["reference_lsf_seconds"] and row["total_lsf_seconds"] is not None else None
        for field in ("IP_electronic_eV", "EA_electronic_eV"):
            row[field.replace("_electronic_eV", "_shift_from_vertical_eV")] = row[field] - baseline[field] if baseline and row[field] is not None and baseline[field] is not None else None
    _write_csv(root / "task_results.csv", task_rows)
    _write_csv(root / "route_comparison.csv", comparison)
    result = {"batch_id": batch_id, "tasks": task_rows, "comparison": comparison,
              "directory": str(root), "note": manifest["timing_note"]}
    p.write_json_atomic(root / "results.json", result)
    return result


def _duration(seconds) -> str:
    if seconds is None:
        return ""
    value = int(seconds)
    return f"{value // 3600}h {value % 3600 // 60}m {value % 60}s"


def build_brief_report(data: dict, manifest: dict, molecule_ids: list[str]) -> str:
    """Format selected redox results with blank cells for unavailable values."""
    comparison = {
        (str(row.get("molecule_id")), str(row.get("route"))): row
        for row in (data.get("comparison") or []) if isinstance(row, dict)
    }
    task_times = {
        (str(row.get("molecule_id")), str(row.get("route")), str(row.get("state"))): str(row.get("lsf_run_time") or "")
        for row in (data.get("tasks") or []) if isinstance(row, dict)
    }
    routes = list(manifest.get("routes") or [])
    route_labels = {
        "orbital": "HOMO/LUMO 趋势代理",
        "vertical": "垂直路线",
        "relaxed": "带电态弛豫路线",
        "free_energy": "自由能路线",
    }

    def cell(value):
        if value is None or value == "":
            return ""
        try:
            return f"{float(value):.4f}"
        except (TypeError, ValueError):
            return str(value)

    lines = [f"批次：{data.get('batch_id') or manifest.get('batch_id') or ''}"]
    for molecule_id in molecule_ids:
        lines.extend(["", f"分子 ID：{molecule_id}", "路线\t氧化侧结果 (eV)\t还原侧结果 (eV)\t总用时"])
        for route in routes:
            row = comparison.get((molecule_id, route), {})
            if route == "orbital":
                oxidation, reduction = row.get("minus_HOMO_eV"), row.get("minus_LUMO_eV")
            elif route == "free_energy":
                oxidation, reduction = row.get("oxidation_delta_G_eV"), row.get("electron_attachment_minus_delta_G_eV")
            else:
                oxidation, reduction = row.get("IP_electronic_eV"), row.get("EA_electronic_eV")
            label = route_labels.get(route, route)
            lines.append("\t".join((label, cell(oxidation), cell(reduction), str(row.get("total_run_time") or ""))))
        lines.extend(["", "各策略步骤用时（LSF 实际运行时间，不含排队）"])
        reference_time = task_times.get((molecule_id, "reference", "reference"), "")
        lines.append(f"共享中性参考态优化+单点：{reference_time}")
        if "free_energy" in routes:
            frequency_time = task_times.get((molecule_id, "reference_frequency", "reference_frequency"), "")
            lines.append(f"共享中性参考态频率：{frequency_time}")
        for route in routes:
            if route == "orbital":
                row = comparison.get((molecule_id, route), {})
                if row.get("orbital_output_reused"):
                    lines.append(f"HOMO/LUMO 已有输出复用：{row.get('total_run_time') or ''}")
                continue
            step = {
                "vertical": "单点",
                "relaxed": "优化+单点",
                "free_energy": "优化+频率+单点",
            }.get(route, "计算")
            for state, label in (("oxidized", "氧化态"), ("reduced", "还原态")):
                elapsed = task_times.get((molecule_id, route, state), "")
                lines.append(f"{route_labels.get(route, route)} {label}{step}：{elapsed}")

    config = manifest.get("config") or {}
    qc = config.get("quantum_chemistry") or {}
    resources = config.get("resources") or {}
    lines.extend(["", "计时口径：按 LSF 的 RUN 到 DONE 墙钟时间，不含排队；串联在同一作业中的步骤显示该作业总用时，不拆分估算。", "", "计算方法"])
    method_fields = (
        ("几何优化与频率", "optimization_method", "optimization_basis"),
        ("高精度单点", "single_point_method", "single_point_basis"),
    )
    for label, method_key, basis_key in method_fields:
        method, basis = qc.get(method_key), qc.get(basis_key)
        lines.append(f"{label}：{'/'.join(str(value) for value in (method, basis) if value not in (None, ''))}")
    for label, key in (
        ("优化溶剂模型", "optimization_solvent_model"), ("优化溶剂", "optimization_solvent"),
        ("单点溶剂模型", "single_point_solvent_model"), ("单点溶剂", "single_point_solvent"),
        ("优化色散修正", "optimization_dispersion"), ("单点色散修正", "single_point_dispersion"),
        ("优化力常数", "optimization_force_constants"), ("Recalc", "optimization_recalc"),
    ):
        value = qc.get(key)
        lines.append(f"{label}：{'' if value is None else value}")
    lines.append(f"资源：{resources.get('cores') or ''} cores；{resources.get('memory') or ''}")
    lines.append("注：轨道路线为 −HOMO/−LUMO 趋势代理；其余路线为对应能量差，未做参比电极换算。")
    return "\n".join(lines) + "\n"


def _sum_known(values):
    return sum(values) if all(value is not None for value in values) else None


def refresh(args: argparse.Namespace, config: dict) -> None:
    root, manifest, state = _load(config, args.batch_id)
    jobs = state["jobs"]
    if jobs:
        # Check the destination even when only monitoring an existing batch.
        expected = p.resolved_remote_root(config) + "/redox_experiments/" + args.batch_id
        target = {key: config.get("remote", {}).get(key, "") for key in ("host", "user", "port")}
        if state.get("remote_root") != expected or state.get("target") != target:
            raise p.PipelineError("请恢复该实验原来的集群连接和工作目录后再监测。")
        ids = [str(job["job_id"]) for job in jobs.values()]
        statuses = {}
        for group in p.batches(ids, 100):
            response = p.run_remote(config, "bjobs -a -noheader -o 'jobid stat' " + " ".join(shlex.quote(value) for value in group))
            for line in response.stdout.splitlines():
                fields = line.split()
                if len(fields) >= 2 and fields[0].isdigit():
                    statuses[fields[0]] = fields[1]
            if response.returncode and not any(value in statuses for value in group) and not re.search(r"not found|No (?:unfinished )?jobs? found", response.stdout + response.stderr, re.I):
                raise p.PipelineError(response.stderr or "查询 LSF 状态失败。")
        for task in manifest["tasks"]:
            job = jobs.get(task["key"])
            if not job:
                continue
            old = job.get("status", "SUBMITTED")
            status = statuses.get(str(job["job_id"]))
            if status is None and old in TERMINAL:
                status = old
            if status is None:
                output = shlex.quote(job["remote_dir"] + "/" + task["stem"] + ".out")
                fchk = shlex.quote(job["remote_dir"] + "/" + task["stem"] + ".fchk")
                probe = p.run_remote(config, f"if grep -q 'Error termination' {output} 2>/dev/null; then echo EXIT; elif [ -s {fchk} ] && [ \"$(grep -c 'Normal termination of Gaussian' {output} 2>/dev/null)\" -ge {task['expected_terminations']} ]; then echo DONE; else echo STATUS_UNKNOWN; fi")
                if probe.returncode:
                    raise p.PipelineError(probe.stderr or "无法确认远程输出状态。")
                status = probe.stdout.strip()
                if status not in {"DONE", "EXIT", "STATUS_UNKNOWN"}:
                    status = "STATUS_UNKNOWN"
            parent = jobs.get(task["molecule_id"] + "/reference", {})
            if task["state"] != "reference" and parent.get("status") in {"EXIT", "ZOMBI", "CANCELLED"} and status in {"PEND", "SUBMITTED", "STATUS_UNKNOWN"}:
                status = "BLOCKED_DEPENDENCY"
            job.update(status=status, checked_at=p.utc_now())
            # Small text files are refreshed for progress and final diagnostics.
            suffixes = [f"{task['stem']}.out", f"{job['job_id']}.out", f"{job['job_id']}.err"]
            if getattr(args, "checkpoints", False) and status == "DONE":
                suffixes += [f"{task['stem']}.chk", f"{task['stem']}.fchk"]
            failed_downloads = []
            for filename in suffixes:
                destination = root / task["directory"] / filename
                if status in TERMINAL and job.get("collected") and destination.is_file():
                    continue
                temporary = destination.with_suffix(destination.suffix + ".download")
                transfer = cluster_access.download_file(config, job["remote_dir"] + "/" + filename, temporary)
                if transfer.returncode:
                    temporary.unlink(missing_ok=True)
                    failed_downloads.append(filename)
                    if transfer.returncode == cluster_access.CONNECTION_PAUSED_EXIT:
                        job["collection_missing"] = failed_downloads
                        job["collected"] = False
                        p.write_json_atomic(root / "state.json", state)
                        raise p.PipelineError(transfer.stderr or "SSH 会话中断，停止回收与自动监测。")
                else:
                    temporary.replace(destination)
            job["collection_missing"] = failed_downloads
            job["collected"] = status in TERMINAL and not failed_downloads
            p.write_json_atomic(root / "state.json", state)
    result = summarize(config, args.batch_id)
    print(json.dumps(result, ensure_ascii=False), flush=True)


def cancel(args: argparse.Namespace, config: dict) -> None:
    root, _, state = _load(config, args.batch_id)
    expected = p.resolved_remote_root(config) + "/redox_experiments/" + args.batch_id
    target = {key: config.get("remote", {}).get(key, "") for key in ("host", "user", "port")}
    if state.get("remote_root") != expected or state.get("target") != target:
        raise p.PipelineError("请恢复该实验原来的集群设置后再取消。")
    active_jobs = [
        job for job in state["jobs"].values()
        if job.get("status") not in {"DONE", "EXIT", "ZOMBI", "CANCELLED"} and job.get("job_id")
    ]
    job_ids = list(dict.fromkeys(str(job["job_id"]) for job in active_jobs))
    invalid = [jid for jid in job_ids if not re.fullmatch(r"[1-9]\d*", jid)]
    if invalid:
        raise p.PipelineError("拒绝取消非法 LSF 作业编号：" + ", ".join(invalid))
    if job_ids:
        result = p.run_remote(config, "bkill " + " ".join(shlex.quote(jid) for jid in job_ids))
        if result.returncode:
            raise p.PipelineError(result.stderr or result.stdout or "取消作业失败。")
        for job in active_jobs:
            job["status"] = "CANCELLED"
        p.write_json_atomic(root / "state.json", state)
    summarize(config, args.batch_id)
    print("已取消该实验批次尚未完成的作业。")


def register_commands(subparsers) -> None:
    parser = subparsers.add_parser("redox-prepare", help="Prepare redox routes; calculate S0 orbitals unless explicit output files are supplied")
    parser.add_argument("--batch-id", required=True)
    parser.add_argument("--csv", type=Path, required=True)
    parser.add_argument("--ids", nargs="+")
    parser.add_argument("--routes", choices=list(ROUTES), nargs="+", default=list(ROUTES))
    parser.add_argument("--source", choices=list(SOURCES), default="new")
    parser.add_argument("--source-dir", type=Path)
    parser.add_argument("--source-batch")
    parser.add_argument("--orbital-output", action="append", metavar="ID=PATH", help="Explicitly reuse this molecule's Gaussian orbital output; repeat for multiple molecules")
    parser.add_argument("--orbital-output-remote", action="store_true", help="Explicit orbital output paths are absolute paths on the cluster")
    parser.set_defaults(_handler=prepare)
    for name, handler in (("redox-submit", submit), ("redox-refresh", refresh), ("redox-cancel", cancel)):
        parser = subparsers.add_parser(name, help=name.replace("-", " "))
        parser.add_argument("--batch-id", required=True)
        if handler is refresh:
            parser.add_argument("--checkpoints", action="store_true", help="Also collect chk/fchk from completed tasks")
        parser.set_defaults(_handler=handler)
    parser = subparsers.add_parser("redox-summarize", help="Rebuild experiment comparisons from local outputs")
    parser.add_argument("--batch-id", required=True)
    parser.set_defaults(_handler=lambda args, config: print(json.dumps(summarize(config, args.batch_id), ensure_ascii=False)))
