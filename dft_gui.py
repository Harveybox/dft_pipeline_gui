#!/usr/bin/env python3
"""Tabbed desktop front end for the Gaussian/LSF DFT pipeline."""

from __future__ import annotations

import copy
import csv
import json
import math
import os
import queue
import re
import signal
import shlex
import shutil
import subprocess
import sys
import tempfile
import threading
import time
import uuid
from datetime import datetime
from pathlib import Path, PurePosixPath
from tkinter import BooleanVar, Canvas, END, Listbox, StringVar, TclError, Text, Tk, Toplevel, filedialog, messagebox, ttk

import cluster_access
import pipeline as dft_pipeline


APP_DIR = Path(__file__).resolve().parent
PROJECT_DIR = APP_DIR.parent
DEFAULT_CONFIG = APP_DIR / "config.json"
EXAMPLE_CONFIG = APP_DIR / "config.example.json"
PIPELINE = APP_DIR / "pipeline.py"
DEFAULT_CSV = APP_DIR / "molecules.csv"


def deep_merge(base: dict, updates: dict) -> dict:
    merged = copy.deepcopy(base)
    for key, value in updates.items():
        if isinstance(value, dict) and isinstance(merged.get(key), dict):
            merged[key] = deep_merge(merged[key], value)
        else:
            merged[key] = value
    return merged


def load_json(path: Path) -> dict:
    return json.loads(path.read_text(encoding="utf-8"))


def write_json(path: Path, data: dict) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_suffix(path.suffix + ".tmp")
    temporary.write_text(json.dumps(data, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    temporary.replace(path)


def parse_jobs(output: str) -> list[dict[str, str]]:
    rows = []
    for line in output.splitlines():
        if not line.strip() or line.lstrip().upper().startswith("JOBID "):
            continue
        parts = line.split()
        if len(parts) < 7 or not re.fullmatch(r"\d+(?:\[[^\]]+\])?", parts[0]):
            continue
        rows.append({
            "jobid": parts[0],
            "user": parts[1],
            "status": parts[2],
            "queue": parts[3],
            "from_host": parts[4],
            "exec_host": parts[5],
            "name": parts[6],
            "submitted": " ".join(parts[7:]),
            "raw": line,
        })
    return rows


RESULT_EXTENSIONS = {".out", ".err", ".chk", ".fchk"}
RESULT_FILTER_ALL = "全部类型"
RESULT_FILTERS = {
    RESULT_FILTER_ALL: None,
    "Gaussian / 作业输出 (.out)": ".out",
    "LSF 错误日志 (.err)": ".err",
    "检查点文件 (.chk)": ".chk",
    "格式化检查点 (.fchk)": ".fchk",
}
OUTPUT_SUMMARY_FIELDS = [
    "molecule_name", "source_files", "calculation_methods",
    "optimization_method", "optimization_basis", "optimization_converged",
    "optimization_energy_hartree", "frequency_count", "imaginary_frequencies_cm-1",
    "frequency_method", "frequency_basis",
    "single_point_method", "single_point_basis", "single_point_energy_hartree",
    "HOMO_eV", "LUMO_eV", "HOMO_LUMO_gap_eV", "multiwfn_grid_quality", "multiwfn_status",
    "delta_r_angstrom", "hole_electron_overlap", "multiwfn_wall_seconds",
    "multiwfn_wavefunction_loads", *dft_pipeline.MULTIWFN_RESULT_FIELDS,
    "optimization_elapsed_seconds", "frequency_elapsed_seconds",
    "single_point_elapsed_seconds", "td_elapsed_seconds", "total_elapsed_seconds",
    "lsf_run_to_done_duration", "lsf_job_count",
    "td_method", "td_basis",
    "singlet_1_eV", "singlet_2_eV", "singlet_3_eV", "singlet_4_eV", "singlet_5_eV", "singlet_6_eV",
    "triplet_1_eV", "triplet_2_eV", "triplet_3_eV",
    "triplet_4_eV", "triplet_5_eV", "triplet_6_eV", "solvent", "dispersion",
    "optimization_solvent_model", "optimization_solvent", "optimization_dispersion",
    "single_point_solvent_model", "single_point_solvent", "single_point_dispersion",
    "td_solvent_model", "td_solvent", "td_dispersion",
    "normal_termination_count", "error_termination",
    *(f"{stage}_{suffix}" for stage in dft_pipeline.FREE_ENERGY_STAGES
      for suffix in ("elapsed_seconds", "optimization_converged", "electronic_energy_hartree", "gibbs_correction_hartree", "job_id", "lsf_status")),
    "S0_electronic_energy_hartree", "S0_gibbs_correction_hartree", "S0_composite_G_hartree",
    "oxidized_electronic_energy_hartree", "oxidized_gibbs_correction_hartree", "oxidized_composite_G_hartree",
    "reduced_electronic_energy_hartree", "reduced_gibbs_correction_hartree", "reduced_composite_G_hartree",
    "oxidation_delta_g_eV", "reduction_delta_g_eV", "Eox_eV", "Ered_eV",
]


def result_scan_command(remote_root: str, batch_ids: list[str], extensions: list[str]) -> str:
    """Build one bounded remote find command for explicitly selected batches/types."""
    valid_extensions = {".out", ".err", ".chk", ".fchk"}
    if not batch_ids:
        raise ValueError("请选择一个或多个批次。")
    if not extensions or any(extension not in valid_extensions for extension in extensions):
        raise ValueError("请至少选择一种支持的结果文件类型。")
    root = remote_root.rstrip("/")
    folders = [f"{root}/batches/{batch_id}" for batch_id in batch_ids]
    expression = " -o ".join(f"-iname {shlex.quote('*' + extension)}" for extension in extensions)
    return (
        "find " + " ".join(shlex.quote(folder) for folder in folders)
        + f" -type f \\( {expression} \\) -printf '%p\\t%s\\t%T@\\n' 2>/dev/null"
    )

TERSE_SUMMARY_FIELDS = [
    "molecule_name", "optimization_converged", "optimization_energy_hartree",
    "single_point_energy_hartree", "HOMO_eV", "LUMO_eV", "HOMO_LUMO_gap_eV",
    "frequency_count", "imaginary_frequencies_cm-1",
    "singlet_1_eV", "singlet_2_eV", "singlet_3_eV", "singlet_4_eV", "singlet_5_eV", "singlet_6_eV",
    "triplet_1_eV", "triplet_2_eV", "triplet_3_eV", "triplet_4_eV", "triplet_5_eV", "triplet_6_eV",
    "lsf_run_to_done_duration",
    "Eox_eV", "Ered_eV",
]
for _fields in (OUTPUT_SUMMARY_FIELDS, TERSE_SUMMARY_FIELDS):
    _fields.extend(field for field in dft_pipeline.MULTIWFN_RESULT_FIELDS if field not in _fields)

MULTIWFN_TABLE_METRICS = list(dft_pipeline.MULTIWFN_SPIN_FIELDS)


def multiwfn_table_values(result: dict) -> tuple:
    return tuple(result.get(field, "") for field in MULTIWFN_TABLE_METRICS)


def multiwfn_metric_label(field: str) -> str:
    prefix = ""
    for spin, label in (("singlet_", "S1 "), ("triplet_", "T1 ")):
        if field.startswith(spin):
            prefix, field = label, field[len(spin):]
            break
    labels = {
        "analysis_state": "激发态编号", "excitation_energy_eV": "激发能 (eV)",
        "hole_integral": "空穴积分", "electron_integral": "电子积分",
        "Sr": "Sr", "D_angstrom": "D (Å)", "H_angstrom": "H (Å)",
        "t_angstrom": "t (Å)", "delta_sigma_angstrom": "Δσ (Å)",
        "ghost_hunter_eV": "Ghost-hunter 指数 (eV)", "delta_r_angstrom": "Δr (Å)",
        "lambda_index": "λ 指数",
    }
    return prefix + labels.get(field, field)


def parse_lsf_run_to_done_seconds(path: Path) -> int | None:
    """Read the actual LSF RUN-to-DONE wall time from an LSF job report/log."""
    try:
        text = Path(path).read_text(encoding="utf-8", errors="replace")
    except OSError:
        return None
    started = re.search(r"(?im)^\s*Started at\s+(.+?)\.?\s*$", text)
    terminated = re.search(r"(?im)^\s*Terminated at\s+(.+?)\.?\s*$", text)
    if started and terminated:
        parsed_times = []
        for value in (started.group(1).strip(), terminated.group(1).strip()):
            result = None
            for format_string in ("%a %b %d %H:%M:%S %Y", "%a %b %d %H:%M %Y"):
                try:
                    result = datetime.strptime(value, format_string)
                    break
                except ValueError:
                    continue
            parsed_times.append(result)
        if all(parsed_times):
            elapsed = (parsed_times[1] - parsed_times[0]).total_seconds()
            if elapsed >= 0:
                return int(round(elapsed))

    runtime = re.search(r"(?im)^\s*Run time\s*:\s*(.*?)\s*$", text)
    if runtime:
        value = runtime.group(1).strip().rstrip(".")
        seconds = re.fullmatch(r"([0-9.]+)\s*(sec(?:ond)?s?)", value, re.IGNORECASE)
        if seconds:
            return int(round(float(seconds.group(1))))
        clock_value = re.fullmatch(r"(?:(\d+)-)?(\d+):(\d{2}):(\d{2})", value)
        if clock_value:
            days, hours, minutes, secs = clock_value.groups()
            return int(days or 0) * 86400 + int(hours) * 3600 + int(minutes) * 60 + int(secs)
    return None


def format_wall_duration(seconds: int | float | None) -> str:
    if seconds is None:
        return ""
    whole = max(0, int(round(seconds)))
    days, remainder = divmod(whole, 86400)
    hours, remainder = divmod(remainder, 3600)
    minutes, secs = divmod(remainder, 60)
    return f"{days}d {hours:02}:{minutes:02}:{secs:02}" if days else f"{hours:02}:{minutes:02}:{secs:02}"


def associated_remote_lsf_entries(
    gaussian_entries: list[dict[str, object]],
    remote_entries: list[dict[str, object]],
    work_root: Path,
) -> list[dict[str, object]]:
    """Find numeric LSF stdout for selected Gaussian outputs.

    A user selects only ``s0.out``, ``sp.out`` or ``td.out`` in the result
    browser.  The matching ``<job-id>.out`` is resolved from the saved batch
    state and looked up in the already scanned remote listing.
    """
    lookup = {}
    for entry in remote_entries:
        relative = str(entry.get("relative", "")).replace("\\", "/").lstrip("/")
        relative_path = PurePosixPath(relative)
        if relative and not relative_path.is_absolute() and ".." not in relative_path.parts:
            lookup[str(relative_path)] = entry
    result: dict[str, dict[str, object]] = {}
    root = Path(work_root)
    for entry in gaussian_entries:
        if not entry.get("remote"):
            continue
        relative_text = str(entry.get("relative") or "").replace("\\", "/").lstrip("/")
        relative = PurePosixPath(relative_text)
        stage = relative.stem.lower()
        if relative.suffix.lower() != ".out" or relative.stem.isdigit() or stage not in dft_pipeline.CALCULATION_STAGES:
            continue
        parts = relative.parts
        if len(parts) >= 4 and parts[0] == "batches":
            batch_id = parts[1]
            if parts[2] == "collected":
                molecule_id = parts[3]
                # Gaussian artifacts are recovered under /collected, while
                # LSF job-ID logs stay beside the submitted inputs.
                remote_folder = PurePosixPath("batches", batch_id, molecule_id)
            else:
                molecule_id = parts[2]
                remote_folder = PurePosixPath(*parts[:3])
            state_path = root / "batches" / batch_id / ".pipeline_state.json"
        elif len(parts) >= 2:
            molecule_id = parts[0]
            remote_folder = PurePosixPath(parts[0])
            state_path = root / ".pipeline_state.json"
        else:
            continue
        try:
            state = json.loads(state_path.read_text(encoding="utf-8"))
            job = state.get("jobs", {}).get(molecule_id, {}).get(stage, {})
            job_id = str(job.get("job_id") or "") if isinstance(job, dict) else ""
        except (OSError, json.JSONDecodeError):
            continue
        if not job_id.isdigit():
            continue
        candidate = str(remote_folder / f"{job_id}.out")
        matched = lookup.get(candidate)
        if matched is None:
            # A remote listing may include an additional prefix.  Require the
            # exact numeric job ID and the expected molecule folder suffix.
            expected_parent = "/".join(remote_folder.parts)
            for listed, listed_entry in lookup.items():
                listed_path = PurePosixPath(listed)
                if (
                    listed_path.suffix.lower() == ".out"
                    and listed_path.stem == job_id
                    and "/".join(listed_path.parent.parts).endswith(expected_parent)
                ):
                    matched = listed_entry
                    candidate = listed
                    break
        if matched:
            result[candidate] = matched
    return list(result.values())


def associated_local_lsf_paths(gaussian_paths: list[Path], work_root: Path) -> list[Path]:
    """Find already downloaded LSF job reports using each Gaussian stage's saved job ID."""
    root = Path(work_root).resolve()
    result: dict[Path, None] = {}
    for gaussian_path in gaussian_paths:
        path = Path(gaussian_path).resolve()
        stage = path.stem.lower()
        if path.suffix.lower() != ".out" or path.stem.isdigit() or stage not in dft_pipeline.CALCULATION_STAGES:
            continue
        try:
            relative = path.relative_to(root)
        except ValueError:
            continue
        parts = relative.parts
        if len(parts) >= 4 and parts[0] == "batches":
            batch_id = parts[1]
            molecule_id = parts[3] if parts[2] == "collected" else parts[2]
            state_path = root / "batches" / batch_id / ".pipeline_state.json"
        elif len(parts) >= 2:
            molecule_id = parts[0]
            state_path = root / ".pipeline_state.json"
        else:
            continue
        try:
            state = json.loads(state_path.read_text(encoding="utf-8"))
            job = state.get("jobs", {}).get(molecule_id, {}).get(stage, {})
            job_id = str(job.get("job_id") or "") if isinstance(job, dict) else ""
        except (OSError, json.JSONDecodeError):
            job_id = ""
        if job_id.isdigit():
            # A collected Gaussian output and its LSF stdout normally share a
            # folder.  Also check the submitted batch molecule folder when a
            # user selected an artifact from a separate collected directory.
            folders = [path.parent]
            if len(parts) >= 4 and parts[0] == "batches":
                folders.append(root / "batches" / parts[1] / molecule_id)
            for folder in folders:
                candidate = folder / f"{job_id}.out"
                if candidate.is_file():
                    result[candidate.resolve()] = None
                    break
            continue

        # Legacy standalone folders may have no pipeline state.  Accept one
        # unambiguous numeric LSF stdout only when it contains both scheduler
        # timestamps; this avoids treating another Gaussian output as a job log.
        candidates = []
        for candidate in path.parent.glob("*.out"):
            if not candidate.stem.isdigit() or candidate.resolve() == path:
                continue
            if parse_lsf_run_to_done_seconds(candidate) is not None:
                candidates.append(candidate.resolve())
        if len(candidates) == 1:
            result[candidates[0]] = None
    return list(result)


def result_file_category(path: Path) -> str:
    suffix = path.suffix.lower()
    if suffix == ".out":
        return "LSF Job stdout" if path.stem.isdigit() else 'Gaussian 输出文件'
    if suffix == ".err":
        return "LSF Job stderr"
    if suffix == ".chk":
        return "Checkpoint"
    if suffix == ".fchk":
        return '格式化检查点'
    return "Other"


def molecule_folder_for_result(path: Path, work_root: Path) -> Path:
    """Choose the local molecule/job folder corresponding to a collected result."""
    path = Path(path).resolve()
    work_root = Path(work_root).resolve()
    try:
        relative = path.relative_to(work_root)
    except ValueError:
        return path.parent
    parts = relative.parts
    if "collected" in parts:
        index = parts.index("collected")
        if index + 1 < len(parts):
            return work_root.joinpath(*parts[:index], parts[index + 1])
    if len(parts) >= 3 and parts[0] == "batches":
        return work_root / "batches" / parts[1] / parts[2]
    if len(parts) >= 3 and parts[0] == "benchmarks":
        return path.parent
    if len(parts) >= 2 and parts[0] == "custom_jobs":
        return work_root / "custom_jobs" / parts[1]
    return path.parent


def molecule_folder_for_remote_result(relative_path: str, work_root: Path) -> Path:
    """Map a cluster-relative Gaussian artifact to its local molecule/job folder."""
    parts = PurePosixPath(relative_path).parts
    root = Path(work_root)
    if not parts:
        return root
    if "collected" in parts:
        index = parts.index("collected")
        if index + 1 < len(parts):
            return root.joinpath(*parts[:index], parts[index + 1])
    if parts[0] == "batches" and len(parts) >= 3:
        if parts[2] == "collected" and len(parts) >= 4:
            return root / "batches" / parts[1] / parts[3]
        return root / "batches" / parts[1] / parts[2]
    if parts[0] in {"custom_jobs", "benchmarks", "redox_experiments"} and len(parts) >= 2:
        return root.joinpath(*parts[:-1])
    return root / parts[0] if len(parts) >= 2 else root


def gaussian_summary_rows(paths: list[Path], work_root: Path | None = None) -> list[dict[str, object]]:
    """Merge selected stage outputs from the same local molecule folder into rows."""
    grouped: dict[str, dict[str, object]] = {}
    seen_paths: set[Path] = set()
    for path in paths:
        path = Path(path)
        if path.suffix.lower() not in {".out", ".err"}:
            continue
        if path.resolve() in seen_paths:
            continue
        seen_paths.add(path.resolve())
        molecule_folder = molecule_folder_for_result(path, work_root) if work_root else path.parent
        key = str(molecule_folder.resolve())
        row = grouped.setdefault(key, {
            field: "" for field in OUTPUT_SUMMARY_FIELDS
        })
        if path.stem.isdigit():
            elapsed = parse_lsf_run_to_done_seconds(path)
            if elapsed is None:
                continue
            if not row["molecule_name"]:
                row["molecule_name"] = molecule_folder.name
            lsf_jobs = dict(row.get("_lsf_jobs", {}))
            lsf_jobs[path.stem] = elapsed
            row["_lsf_jobs"] = lsf_jobs
            continue

        if path.suffix.lower() != ".out":
            continue

        info = dft_pipeline.parse_gaussian_summary(path)
        if not row["molecule_name"]:
            row["molecule_name"] = info["molecule_name"] or molecule_folder.name
        source_files = list(row.get("_source_files", []))
        source_files.append(str(path))
        row["_source_files"] = source_files
        orbital_rank = {
            "opt": 1, "s0_opt": 1, "s0": 2, "td": 3, "s0_sp": 4, "sp": 4,
        }.get(path.stem.lower(), 0)
        if info.get("HOMO_eV") != "" and orbital_rank >= row.get("_orbital_source_rank", -1):
            row["HOMO_eV"] = info["HOMO_eV"]
            row["LUMO_eV"] = info["LUMO_eV"]
            row["HOMO_LUMO_gap_eV"] = info["HOMO_LUMO_gap_eV"]
            row["_orbital_source_rank"] = orbital_rank
        fchk_path = path.with_suffix(".fchk")
        if path.stem.lower() in {"td", "s0"}:
            try:
                analysis = json.loads((path.parent / "multiwfn_analysis.json").read_text(encoding="utf-8"))
            except (OSError, json.JSONDecodeError):
                analysis = {}
            recorded_output = analysis.get("td_output_signature", {}).get("path")
            is_recorded_source = (
                Path(recorded_output).resolve() == path.resolve()
                if recorded_output else analysis.get("analysis_source_stage", path.stem.lower()) == path.stem.lower()
            )
            if is_recorded_source and fchk_path.is_file():
                record = dft_pipeline._current_multiwfn_record(path.parent, path, fchk_path, None)
                if record:
                    row["delta_r_angstrom"] = record["delta_r_angstrom"]
                    row["hole_electron_overlap"] = record["hole_electron_overlap"]
                    row.update({field: record.get(field, "") for field in dft_pipeline.MULTIWFN_RESULT_FIELDS})
                    row["multiwfn_grid_quality"] = record.get("grid_quality", "")
                    row["multiwfn_wall_seconds"] = record.get("multiwfn_wall_seconds", "")
                    row["multiwfn_wavefunction_loads"] = record.get("multiwfn_wavefunction_loads", "")
                    row["multiwfn_status"] = "complete"
                elif analysis.get("status") == "complete":
                    row["multiwfn_status"] = "stale: input files changed"
                elif analysis.get("status") in {"failed", "awaiting"}:
                    row["multiwfn_status"] = analysis.get("message", "Multiwfn analysis failed")
                else:
                    row["multiwfn_status"] = "pending"
        for field in (
            "calculation_methods", "optimization_method", "optimization_basis",
            "optimization_converged", "optimization_energy_hartree", "frequency_count",
            "imaginary_frequencies_cm-1", "frequency_method", "frequency_basis",
            "single_point_method", "single_point_basis",
            "single_point_energy_hartree", "td_method", "td_basis", "solvent", "dispersion",
            "optimization_solvent_model", "optimization_solvent", "optimization_dispersion",
            "single_point_solvent_model", "single_point_solvent", "single_point_dispersion",
            "td_solvent_model", "td_solvent", "td_dispersion",
        ):
            value = info.get(field)
            if value not in (None, ""):
                if field == "calculation_methods" and row[field]:
                    descriptions = [item.strip() for item in str(row[field]).split("; ")]
                    descriptions.extend(item.strip() for item in str(value).split("; "))
                    row[field] = "; ".join(dict.fromkeys(item for item in descriptions if item))
                else:
                    row[field] = value
        for field in OUTPUT_SUMMARY_FIELDS:
            if field.endswith(("_elapsed_seconds", "_cpu_seconds", "_cpu_time_seconds")):
                value = info.get(field)
                if value is not None:
                    row[field] = round(float(row.get(field) or 0) + float(value), 6)
        stage_name = path.stem.lower()
        if stage_name in dft_pipeline.FREE_ENERGY_STAGES:
            stage_data = dft_pipeline.parse_gaussian_output(path)
            row[f"{stage_name}_elapsed_seconds"] = info.get("total_elapsed_seconds", "")
            if stage_name.endswith("_opt"):
                converged = "Yes" if info.get("optimization_converged") == "Yes" else info.get("optimization_converged", "")
                row[f"{stage_name}_optimization_converged"] = converged
                row[f"{stage_name}_gibbs_correction_hartree"] = stage_data.get("thermal_gibbs_correction_hartree") or ""
            if stage_name.endswith("_sp"):
                energies = stage_data.get("scf_energies") or []
                row[f"{stage_name}_electronic_energy_hartree"] = energies[-1]["energy_hartree"] if energies else ""
            if stage_name == "s0_sp":
                row["HOMO_eV"] = info.get("HOMO_eV", row.get("HOMO_eV", ""))
                row["LUMO_eV"] = info.get("LUMO_eV", row.get("LUMO_eV", ""))
                row["HOMO_LUMO_gap_eV"] = info.get("HOMO_LUMO_gap_eV", row.get("HOMO_LUMO_gap_eV", ""))
            if stage_name == "td":
                roots_value = info.get("triplet_energies_ev", [])
                for index, value in enumerate(roots_value[:6], start=1):
                    row[f"triplet_{index}_eV"] = value
        roots = info.get("triplet_energies_ev", [])
        if roots:
            for index, value in enumerate(roots[:6], start=1):
                row[f"triplet_{index}_eV"] = value
        roots = info.get("singlet_energies_ev", [])
        if roots:
            for index, value in enumerate(roots[:6], start=1):
                row[f"singlet_{index}_eV"] = value
        row["normal_termination_count"] = int(row.get("normal_termination_count") or 0) + int(
            info.get("normal_termination_count") or 0
        )
        row["error_termination"] = bool(row.get("error_termination")) or bool(info.get("error_termination"))
    results = []
    for row in grouped.values():
        energy_map = {
            "S0": ("s0_sp_electronic_energy_hartree", "s0_opt_gibbs_correction_hartree"),
            "oxidized": ("ox_sp_electronic_energy_hartree", "ox_opt_gibbs_correction_hartree"),
            "reduced": ("red_sp_electronic_energy_hartree", "red_opt_gibbs_correction_hartree"),
        }
        for state, (energy_key, correction_key) in energy_map.items():
            energy, correction = row.get(energy_key), row.get(correction_key)
            prefix = state
            if energy not in (None, "") and correction not in (None, ""):
                row[f"{prefix}_composite_G_hartree"] = float(energy) + float(correction)
        if all(row.get(f"{key}_composite_G_hartree") not in (None, "") for key in ("S0", "oxidized")):
            row["oxidation_delta_g_eV"] = (float(row["oxidized_composite_G_hartree"]) - float(row["S0_composite_G_hartree"])) * dft_pipeline.HARTREE_TO_EV
        if all(row.get(f"{key}_composite_G_hartree") not in (None, "") for key in ("S0", "reduced")):
            row["reduction_delta_g_eV"] = (float(row["S0_composite_G_hartree"]) - float(row["reduced_composite_G_hartree"])) * dft_pipeline.HARTREE_TO_EV
        homo, lumo = row.get("HOMO_eV"), row.get("LUMO_eV")
        eox: dict[str, float] = {}
        ered: dict[str, float] = {}
        if homo not in (None, ""):
            eox["S0"] = -float(homo)
        if lumo not in (None, ""):
            ered["S0"] = -float(lumo)
        for spin, prefix in (("S1", "singlet"), ("T1", "triplet")):
            excitations = [
                float(row[f"{prefix}_{index}_eV"])
                for index in range(1, 7)
                if row.get(f"{prefix}_{index}_eV") not in (None, "")
            ]
            excitation = min(excitations) if excitations else None
            if excitation is None:
                continue
            if "S0" in eox:
                eox[spin] = eox["S0"] - excitation
            if "S0" in ered:
                ered[spin] = ered["S0"] + excitation
        row["Eox_eV"] = "; ".join(f"{state}: {value:.4f}" for state, value in eox.items())
        row["Ered_eV"] = "; ".join(f"{state}: {value:.4f}" for state, value in ered.items())
        row["source_files"] = " | ".join(row.pop("_source_files", []))
        lsf_jobs = row.pop("_lsf_jobs", {})
        wall_seconds = sum(lsf_jobs.values()) if lsf_jobs else None
        row["lsf_job_count"] = len(lsf_jobs)
        row["lsf_run_to_done_duration"] = format_wall_duration(wall_seconds)
        results.append({field: row.get(field, "") for field in OUTPUT_SUMMARY_FIELDS})
    return sorted(results, key=lambda row: str(row["molecule_name"]).casefold())


class ScrollableTab(ttk.Frame):
    """Notebook page that keeps long forms reachable in compact windows."""

    def __init__(self, master, *, background: str):
        super().__init__(master)
        self.grid_rowconfigure(0, weight=1)
        self.grid_columnconfigure(0, weight=1)
        self.canvas = Canvas(self, background=background, borderwidth=0, highlightthickness=0)
        self.scrollbar = ttk.Scrollbar(self, orient="vertical", command=self.canvas.yview)
        self.canvas.configure(yscrollcommand=self.scrollbar.set)
        self.canvas.grid(row=0, column=0, sticky="nsew")
        self.content = ttk.Frame(self.canvas, padding=12)
        self.window_id = self.canvas.create_window((0, 0), window=self.content, anchor="nw")
        self.content.bind("<Configure>", self._schedule_sync, add="+")
        self.canvas.bind("<Configure>", self._schedule_sync, add="+")
        self._sync_id = None
        self._wraplengths: dict[ttk.Widget, int] = {}

    def capture_wraplengths(self) -> None:
        def visit(parent) -> None:
            for child in parent.winfo_children():
                try:
                    wraplength = int(child.cget("wraplength"))
                except (TypeError, ValueError, TclError):
                    wraplength = 0
                if wraplength > 0:
                    self._wraplengths[child] = wraplength
                visit(child)

        visit(self.content)

    def _schedule_sync(self, _event=None) -> None:
        if self._sync_id is None:
            self._sync_id = self.after_idle(self._sync)

    def _sync(self) -> None:
        self._sync_id = None
        if not self.winfo_exists():
            return
        width = max(1, self.canvas.winfo_width())
        height = max(1, self.canvas.winfo_height())
        available_wrap = max(320, width - 32)
        for widget, original in tuple(self._wraplengths.items()):
            try:
                widget.configure(wraplength=min(original, available_wrap))
            except TclError:
                self._wraplengths.pop(widget, None)

        self.content.update_idletasks()
        requested_height = self.content.winfo_reqheight()
        content_height = max(height, requested_height)
        self.canvas.itemconfigure(self.window_id, width=width, height=content_height)
        self.canvas.configure(scrollregion=(0, 0, width, content_height))
        if requested_height > height + 1:
            self.scrollbar.grid(row=0, column=1, sticky="ns")
        else:
            self.scrollbar.grid_remove()

    def _on_mousewheel(self, event):
        """Scroll the active tab when the pointer is over one of its widgets."""
        try:
            if not self.winfo_exists() or not self.winfo_ismapped():
                return
            if isinstance(self.master, ttk.Notebook) and self.master.select() != str(self):
                return
        except TclError:
            return

        if isinstance(event.widget, (ttk.Treeview, ttk.Scrollbar)):
            return
        widget = event.widget
        while widget is not None and widget is not self:
            widget = getattr(widget, "master", None)
        if widget is None or self.canvas.yview() == (0.0, 1.0):
            return

        if getattr(event, "num", None) == 4:
            direction = -1
            steps = 1
        elif getattr(event, "num", None) == 5:
            direction = 1
            steps = 1
        else:
            delta = getattr(event, "delta", 0)
            if not delta:
                return
            direction = -1 if delta > 0 else 1
            steps = max(1, abs(delta) // 120)
        self.canvas.yview_scroll(direction * steps, "units")
        return "break"


class DFTGui:
    COLORS = {
        "page": "#fff8fc",
        "surface": "#ffffff",
        "surface_alt": "#f8eaf2",
        "accent": "#b42372",
        "accent_hover": "#951b5d",
        "accent_pressed": "#761447",
        "accent_soft": "#f1cfe1",
        "text": "#382631",
        "muted": "#705c68",
        "border": "#e5c9d8",
        "selection": "#b42372",
        "disabled": "#c9b9c2",
    }

    def __init__(self, root: Tk):
        self.root = root
        self.root.title("Gaussian DFT / LSF 光敏剂计算工作流")
        screen_width = root.winfo_screenwidth()
        screen_height = root.winfo_screenheight()
        width = max(640, min(1240, screen_width - 40))
        height = max(500, min(850, screen_height - 80))
        left = max(0, (screen_width - width) // 2)
        top = max(0, (screen_height - height) // 2)
        self.root.geometry(f"{width}x{height}+{left}+{top}")
        self.root.minsize(min(920, width), min(620, height))
        self._apply_theme()
        self.config_path = DEFAULT_CONFIG
        self.defaults = load_json(EXAMPLE_CONFIG)
        self.config = self._load_config(DEFAULT_CONFIG)
        self.busy = False
        self.batch_stop_event = threading.Event()
        self.batch_monitoring = False
        self.messages: queue.Queue = queue.Queue()
        self.job_cache: dict[str, dict[str, str]] = {}
        self._make_vars()
        self._build_ui()
        self._load_vars()
        self._refresh_results()
        self._refresh_batch_ids()
        self.root.bind_all("<MouseWheel>", self._route_mousewheel, add="+")
        self.root.bind_all("<Button-4>", self._route_mousewheel, add="+")
        self.root.bind_all("<Button-5>", self._route_mousewheel, add="+")
        self._after_id = self.root.after(100, self._drain_messages)
        self.root.bind("<Destroy>", self._handle_root_destroy, add="+")
        self.root.protocol("WM_DELETE_WINDOW", self._close)

    def _apply_theme(self) -> None:
        """Give this workflow a distinct magenta palette on Windows and Linux."""
        colors = self.COLORS
        self.root.configure(background=colors["page"])

        style = ttk.Style(self.root)
        # The clam theme honors ttk color settings consistently across platforms.
        if "clam" in style.theme_names():
            style.theme_use("clam")

        style.configure(".", background=colors["page"], foreground=colors["text"], font=("Segoe UI", 9))
        style.configure("TFrame", background=colors["page"])
        style.configure("TLabel", background=colors["page"], foreground=colors["text"])
        style.configure(
            "TLabelframe",
            background=colors["surface"],
            bordercolor=colors["border"],
            relief="solid",
        )
        style.configure(
            "TLabelframe.Label",
            background=colors["surface"],
            foreground=colors["accent"],
            font=("Segoe UI", 9, "bold"),
        )
        style.configure(
            "TButton",
            background=colors["accent"],
            foreground="#ffffff",
            bordercolor=colors["accent"],
            focusthickness=2,
            focuscolor=colors["accent_soft"],
            padding=(10, 6),
            font=("Segoe UI", 9, "bold"),
        )
        style.map(
            "TButton",
            background=[
                ("disabled", colors["disabled"]),
                ("pressed", colors["accent_pressed"]),
                ("active", colors["accent_hover"]),
            ],
            foreground=[("disabled", "#f7edf2"), ("!disabled", "#ffffff")],
            bordercolor=[("active", colors["accent_hover"]), ("!disabled", colors["accent"])],
        )
        style.configure(
            "Integrated.TButton",
            background="#32766D",
            foreground="#ffffff",
            bordercolor="#32766D",
            focusthickness=2,
            focuscolor="#CFE9E3",
            padding=(10, 6),
            font=("Segoe UI", 9, "bold"),
        )
        style.map(
            "Integrated.TButton",
            background=[("disabled", colors["disabled"]), ("pressed", "#20574F"), ("active", "#28645C")],
            foreground=[("disabled", "#f7edf2"), ("!disabled", "#ffffff")],
            bordercolor=[("active", "#28645C"), ("!disabled", "#32766D")],
        )
        style.configure(
            "TEntry",
            fieldbackground=colors["surface"],
            foreground=colors["text"],
            insertcolor=colors["accent"],
            bordercolor=colors["border"],
            lightcolor=colors["accent_soft"],
            darkcolor=colors["border"],
            padding=5,
        )
        style.map(
            "TEntry",
            bordercolor=[("focus", colors["accent"])],
            lightcolor=[("focus", colors["accent_soft"])],
        )
        style.configure(
            "TCombobox",
            fieldbackground=colors["surface"],
            background=colors["surface_alt"],
            foreground=colors["text"],
            arrowcolor=colors["accent"],
            bordercolor=colors["border"],
            padding=5,
        )
        style.map(
            "TCombobox",
            fieldbackground=[("readonly", colors["surface"])],
            selectbackground=[("readonly", colors["accent_soft"])],
            selectforeground=[("readonly", colors["text"])],
            bordercolor=[("focus", colors["accent"])],
        )
        style.configure(
            "TNotebook",
            background=colors["page"],
            bordercolor=colors["border"],
            tabmargins=(2, 4, 2, 0),
        )
        style.configure(
            "TNotebook.Tab",
            background=colors["surface_alt"],
            foreground=colors["muted"],
            padding=(14, 8),
            font=("Segoe UI", 9, "bold"),
        )
        style.map(
            "TNotebook.Tab",
            background=[("selected", colors["accent"]), ("active", colors["accent_soft"])],
            foreground=[("selected", "#ffffff"), ("active", colors["accent"])],
        )
        style.configure(
            "Treeview",
            background=colors["surface"],
            fieldbackground=colors["surface"],
            foreground=colors["text"],
            bordercolor=colors["border"],
            rowheight=25,
        )
        style.map(
            "Treeview",
            background=[("selected", colors["selection"])],
            foreground=[("selected", "#ffffff")],
        )
        style.configure(
            "Treeview.Heading",
            background=colors["surface_alt"],
            foreground=colors["accent"],
            bordercolor=colors["border"],
            padding=(7, 6),
            font=("Segoe UI", 9, "bold"),
        )
        style.map("Treeview.Heading", background=[("active", colors["accent_soft"])])
        style.configure(
            "Vertical.TScrollbar",
            background=colors["accent_soft"],
            troughcolor=colors["page"],
            arrowcolor=colors["accent"],
            bordercolor=colors["page"],
        )

    @staticmethod
    def _compact_path(path: Path, limit: int = 58) -> str:
        """Keep the configuration location useful without pushing controls off-screen."""
        value = str(path)
        if len(value) <= limit:
            return value
        parts = path.parts
        if len(parts) >= 3:
            tail = "\\".join(parts[-2:])
            compact = f"{parts[0]}...\\{tail}"
            if len(compact) <= limit:
                return compact
        return "..." + value[-(limit - 3):]

    def _load_config(self, path: Path) -> dict:
        if path.exists():
            try:
                config = deep_merge(self.defaults if hasattr(self, "defaults") else load_json(EXAMPLE_CONFIG), load_json(path))
                remote = config.setdefault("remote", {})
                protected = str(remote.get("password") or "")
                if protected.startswith("dpapi:"):
                    try:
                        remote["_password"] = cluster_access.unprotect_password(protected)
                    except (RuntimeError, ValueError) as exc:
                        messagebox.showwarning(
                            "Saved password",
                            f"The saved cluster password could not be restored on this Windows account:\n{exc}",
                        )
                        remote["_password"] = ""
                elif protected:
                    # Legacy configs may contain plaintext. Keep it usable in
                    # memory, but never write it back unchanged.
                    remote["_password"] = protected
                return config
            except (OSError, json.JSONDecodeError) as exc:
                messagebox.showerror("配置文件", f"无法读取 {path}：\n{exc}")
        return copy.deepcopy(self.defaults if hasattr(self, "defaults") else load_json(EXAMPLE_CONFIG))

    def _make_vars(self) -> None:
        self.csv_var = StringVar()
        self.work_root_var = StringVar()
        self.custom_gjf_var = StringVar()
        self.custom_lsf_var = StringVar()
        self.custom_support_var = StringVar(value="No additional files selected")
        self.custom_support_paths: list[str] = []
        self.host_var = StringVar()
        self.user_var = StringVar()
        self.port_var = StringVar()
        self.auth_var = StringVar()
        self.ssh_key_var = StringVar()
        self.ssh_extra_var = StringVar()
        self.remote_root_var = StringVar()
        self.bjobs_user_var = StringVar()
        self.password_var = StringVar()
        self.save_password_var = BooleanVar(value=False)
        self.queue_var = StringVar()
        self.cores_var = StringVar()
        self.memory_var = StringVar()
        self.span_var = StringVar()
        self.walltime_var = StringVar()
        self.directives_var = StringVar()
        self.modules_var = StringVar()
        self.g16_var = StringVar()
        self.formchk_var = StringVar()
        self.multiwfn_executable_var = StringVar()
        self.multiwfn_grid_quality_var = StringVar(value="2 - 中")
        self.multiwfn_workers_var = StringVar(value="4")
        self.multiwfn_load_order_var = StringVar(value="先 .fchk，再 .out（推荐）")
        self.multiwfn_output_dir_var = StringVar()
        self.multiwfn_last_output_dir: Path | None = None
        self.multiwfn_import_dir_var = StringVar()
        self.multiwfn_status_var = StringVar(value="尚未导入 Multiwfn 文件。")
        self.multiwfn_progress_var = StringVar(value="分析尚未开始。")
        self.multiwfn_force_var = BooleanVar(value=False)
        self.multiwfn_imported_out: list[Path] = []
        self.multiwfn_imported_fchk: list[Path] = []
        self.multiwfn_pairs: list[dict[str, object]] = []
        self.multiwfn_results: list[dict[str, object]] = []
        self.multiwfn_process: subprocess.Popen | None = None
        self.multiwfn_job: dict[str, object] | None = None
        self.multiwfn_log_handle = None
        self.multiwfn_progress_mtime_ns: int | None = None
        self.multiwfn_poll_after: str | None = None
        self.multiwfn_progress_window: Toplevel | None = None
        self.multiwfn_window_progress_var = StringVar(value="空闲")
        self.multiwfn_window_status_var = StringVar(value="当前没有分析任务。")
        self.multiwfn_window_active_tree = None
        self.structure_preview_window: Toplevel | None = None
        self.structure_preview_items: list[dict[str, object]] = []
        self.structure_preview_index = 0
        self.structure_preview_canvas: Canvas | None = None
        self.structure_preview_rotation = [0.0, 0.0]
        self.structure_preview_drag = None
        self.structure_preview_process: subprocess.Popen | None = None
        self.structure_preview_html_path: Path | None = None
        self.gaussian_root_var = StringVar()
        self.gaussian_exedir_var = StringVar()
        self.gaussian_profile_var = StringVar()
        self.scratch_var = StringVar()
        self.gaussview_var = StringVar()
        self.opt_method_var = StringVar()
        self.opt_basis_var = StringVar()
        self.opt_force_constants_var = StringVar()
        self.redox_no_calcfc_var = BooleanVar(value=False)
        self.opt_cartesian_var = BooleanVar(value=True)
        self.opt_recalc_var = StringVar()
        self.sp_method_var = StringVar()
        self.sp_basis_var = StringVar()
        self.td_method_var = StringVar()
        self.td_basis_var = StringVar()
        # Solvent model, solvent name, and dispersion are intentionally kept
        # independent for each Gaussian stage. The legacy shared variables
        # below remain for loading older configuration files.
        self.opt_solvent_model_var = StringVar()
        self.opt_solvent_var = StringVar()
        self.opt_dispersion_var = StringVar()
        self.sp_solvent_model_var = StringVar()
        self.sp_solvent_var = StringVar()
        self.sp_dispersion_var = StringVar()
        self.td_solvent_model_var = StringVar()
        self.td_solvent_var = StringVar()
        self.td_dispersion_var = StringVar()
        # Descriptive aliases make the stage mapping obvious to integrations.
        self.optimization_solvent_model_var = self.opt_solvent_model_var
        self.optimization_solvent_var = self.opt_solvent_var
        self.optimization_dispersion_var = self.opt_dispersion_var
        self.single_point_solvent_model_var = self.sp_solvent_model_var
        self.single_point_solvent_var = self.sp_solvent_var
        self.single_point_dispersion_var = self.sp_dispersion_var
        self.solvent_model_var = StringVar()
        self.solvent_var = StringVar()
        self.dispersion_var = StringVar()
        self.grid_var = StringVar()
        self.cphf_grid_var = StringVar()
        self.td_tda_var = BooleanVar(value=False)
        self.nstates_var = StringVar(value="6")
        self.td_spin_mode_var = StringVar(value="triplet")
        self.td_iop_9_40_var = StringVar(value="4")
        self.ids_var = StringVar()
        self.result_type_var = StringVar(value=RESULT_FILTER_ALL)
        self.result_scan_type_vars = {extension: BooleanVar(value=extension == ".out") for extension in RESULT_EXTENSIONS}
        self.summary_offline_var = BooleanVar(value=False)
        self.batch_id_var = StringVar()
        self.batch_poll_var = StringVar(value="60")
        self.batch_timeout_var = StringVar(value="72")
        self.batch_status_var = StringVar(value="就绪")
        self.status_var = StringVar(value="就绪")
        self.prepare_output_var = StringVar(value="尚未生成输入文件。已提交作业的输入会被保护；如需新设置，请使用新批次 ID。")

    def _build_ui(self) -> None:
        self.root.grid_columnconfigure(0, weight=1)
        self.root.grid_rowconfigure(1, weight=1)
        top = ttk.Frame(self.root, padding=(12, 8, 12, 4))
        top.grid(row=0, column=0, sticky="ew")
        ttk.Label(top, text="配置文件").pack(side="left")
        self.config_path_label = ttk.Label(top, text=self._compact_path(self.config_path), width=34, anchor="w")
        self.config_path_label.pack(side="left", padx=(8, 12))
        ttk.Button(top, text="打开…", command=self.open_config).pack(side="left", padx=3)
        ttk.Button(top, text="保存", command=self.save_config).pack(side="left", padx=3)
        ttk.Button(top, text="另存为…", command=self.save_config_as).pack(side="left", padx=3)

        self.notebook = ttk.Notebook(self.root)
        self.notebook.grid(row=1, column=0, sticky="nsew", padx=10, pady=8)
        self.prepare_tab = ScrollableTab(self.notebook, background=self.COLORS["page"])
        self.method_tab = ScrollableTab(self.notebook, background=self.COLORS["page"])
        self.cluster_tab = ScrollableTab(self.notebook, background=self.COLORS["page"])
        self.jobs_tab = ttk.Frame(self.notebook, padding=12)
        self.results_tab = ttk.Frame(self.notebook, padding=12)
        self.multiwfn_tab = ttk.Frame(self.notebook, padding=12)
        self.notebook.add(self.prepare_tab, text="分子与计算")
        self.notebook.add(self.method_tab, text="计算与资源设置")
        self.notebook.add(self.cluster_tab, text="集群连接")
        self.notebook.add(self.jobs_tab, text="作业管理")
        self.notebook.add(self.results_tab, text="结果浏览")
        self.notebook.add(self.multiwfn_tab, text="Multiwfn 分析")
        self._build_prepare_tab()
        self._build_method_tab()
        self._build_cluster_tab()
        self._build_jobs_tab()
        self._build_results_tab()
        self._build_multiwfn_tab()
        for tab in (self.prepare_tab, self.method_tab, self.cluster_tab):
            tab.capture_wraplengths()

        bottom = ttk.Frame(self.root, padding=(10, 2, 10, 8))
        bottom.grid(row=2, column=0, sticky="ew")
        ttk.Label(bottom, textvariable=self.status_var).pack(side="left", fill="x", expand=True)
        ttk.Button(bottom, text="查看操作日志", command=lambda: self.notebook.select(self.results_tab)).pack(side="right")

    def _route_mousewheel(self, event):
        """Forward wheel events to the active form tab, if it can scroll."""
        try:
            selected = self.notebook.nametowidget(self.notebook.select())
        except TclError:
            return None
        if isinstance(selected, ScrollableTab):
            return selected._on_mousewheel(event)
        return None

    def _build_prepare_tab(self) -> None:
        frame = self.prepare_tab.content
        frame.columnconfigure(1, weight=1)
        ttk.Label(frame, text="分子 CSV（至少包含 id,smiles）").grid(row=0, column=0, sticky="w", pady=6)
        ttk.Entry(frame, textvariable=self.csv_var).grid(row=0, column=1, sticky="ew", padx=8, pady=6)
        ttk.Button(frame, text="选择…", command=self._choose_csv).grid(row=0, column=2, pady=6)
        ttk.Label(frame, text="本地作业目录").grid(row=1, column=0, sticky="w", pady=6)
        ttk.Entry(frame, textvariable=self.work_root_var).grid(row=1, column=1, sticky="ew", padx=8, pady=6)
        ttk.Button(frame, text="打开目录", command=self._open_work_root).grid(row=1, column=2, pady=6)
        ttk.Label(frame, text="分子 ID（可选；留空表示全部已准备分子）").grid(row=2, column=0, sticky="w", pady=6)
        ttk.Entry(frame, textvariable=self.ids_var).grid(row=2, column=1, columnspan=2, sticky="ew", padx=8, pady=6)
        ttk.Label(frame, text="输入批次 ID（可选；新 ID 会写入独立目录）").grid(
            row=3, column=0, sticky="w", pady=6
        )
        ttk.Entry(frame, textvariable=self.batch_id_var).grid(
            row=3, column=1, columnspan=2, sticky="ew", padx=8, pady=6
        )

        steps = ttk.LabelFrame(frame, text="当前流程", padding=12)
        steps.grid(row=4, column=0, columnspan=3, sticky="ew", pady=(18, 12))
        ttk.Label(
            steps,
            text=(
                "1. RDKit 生成初始 3D 构象\n"
                "2. Gaussian 分别对 S0、氧化态和还原态进行优化与频率计算\n"
                "3. 三态分别计算单点能；使用 S0 单点检查点计算 TD-DFT\n"
                "4. 回收 .out/.fchk，提取三态能量、热修正与垂直激发能，进行 Multiwfn 分析"
            ),
            justify="left",
        ).pack(anchor="w")

        actions = ttk.Frame(frame)
        actions.grid(row=5, column=0, columnspan=3, sticky="w", pady=8)
        self.prepare_button = ttk.Button(actions, text="生成输入文件", command=self.prepare_inputs)
        self.prepare_button.pack(side="left", padx=(0, 8))
        self.prepare_preview_button = ttk.Button(
            actions, text="生成输入文件并预览结构", command=lambda: self.prepare_inputs(preview=True)
        )
        self.prepare_preview_button.pack(side="left", padx=8)
        self.submit_button = ttk.Button(actions, text="提交条件工作流", command=self.start_batch_workflow)
        self.submit_button.pack(side="left", padx=8)
        self.integrated_submit_button = ttk.Button(
            actions, text="提交一体化单任务", command=self.submit_integrated_workflow,
            style="Integrated.TButton",
        )
        self.integrated_submit_button.pack(side="left", padx=8)
        self.collect_button = ttk.Button(
            actions, text="回收一体化流程结果", command=self.collect_results,
            style="Integrated.TButton",
        )
        self.collect_button.pack(side="left", padx=8)
        self.test_button = ttk.Button(actions, text="测试集群连接", command=self.test_connection)
        self.test_button.pack(side="left", padx=8)
        ttk.Label(
            frame, textvariable=self.prepare_output_var, wraplength=980, justify="left"
        ).grid(row=6, column=0, columnspan=3, sticky="w", pady=(0, 4))
        step_frame = ttk.LabelFrame(frame, text="自由能路线分步计算", padding=10)
        step_frame.grid(row=7, column=0, columnspan=3, sticky="ew", pady=(10, 4))
        for column, (stage, title) in enumerate((
            ("s0_opt", "S0 优化+频率"), ("s0_sp", "S0 单点"),
            ("ox_opt", "氧化态优化+频率"), ("ox_sp", "氧化态单点"),
            ("red_opt", "还原态优化+频率"), ("red_sp", "还原态单点"),
            ("td", "S0 TD-DFT"),
        )):
            group = ttk.LabelFrame(step_frame, text=title, padding=8)
            group.grid(row=column // 4, column=column % 4, sticky="ew", padx=5, pady=4)
            submit_button = ttk.Button(group, text="提交此阶段", command=lambda selected=stage: self.submit_stage(selected))
            submit_button.pack(side="left")
            setattr(self, f"submit_{stage}_button", submit_button)
            step_frame.columnconfigure(column % 4, weight=1)
        ttk.Label(
            frame,
            text="条件工作流一次提交全部阶段，后续阶段由 LSF 的 done(作业号) 依赖启动，不在此窗口等待。TD-DFT 依赖 S0 优化并与三态单点并行。也可单独提交各阶段；另一按钮会提交一个顺序执行全部 Link1 阶段的 Gaussian 作业。",
            wraplength=900,
        ).grid(row=8, column=0, columnspan=3, sticky="w", pady=(8, 0))

        custom = ttk.LabelFrame(frame, text="\u81ea\u5b9a\u4e49 Gaussian \u8f93\u5165", padding=10)
        custom.grid(row=9, column=0, columnspan=3, sticky="ew", pady=(18, 4))
        custom.columnconfigure(1, weight=1)
        ttk.Label(custom, text="Gaussian .gjf \u6587\u4ef6").grid(row=0, column=0, sticky="w", padx=5, pady=5)
        ttk.Entry(custom, textvariable=self.custom_gjf_var).grid(row=0, column=1, sticky="ew", padx=8, pady=5)
        ttk.Button(custom, text="\u6d4f\u89c8...", command=self._choose_custom_gjf).grid(row=0, column=2, padx=5, pady=5)
        ttk.Label(custom, text="\u914d\u5957 LSF\uff08\u53ef\u9009\uff09").grid(row=1, column=0, sticky="w", padx=5, pady=5)
        ttk.Entry(custom, textvariable=self.custom_lsf_var).grid(row=1, column=1, sticky="ew", padx=8, pady=5)
        ttk.Button(custom, text="\u6d4f\u89c8...", command=self._choose_custom_lsf).grid(row=1, column=2, padx=5, pady=5)
        ttk.Label(custom, text="\u8f85\u52a9\u6587\u4ef6\uff08\u53ef\u9009\uff09").grid(row=2, column=0, sticky="w", padx=5, pady=5)
        ttk.Label(custom, textvariable=self.custom_support_var, wraplength=560).grid(row=2, column=1, sticky="w", padx=8, pady=5)
        ttk.Button(custom, text="\u9009\u62e9\u591a\u4e2a...", command=self._choose_custom_support_files).grid(row=2, column=2, padx=5, pady=5)
        custom_actions = ttk.Frame(custom)
        custom_actions.grid(row=3, column=0, columnspan=3, sticky="ew", padx=5, pady=(7, 2))
        self.custom_submit_button = ttk.Button(
            custom_actions, text="\u4e0a\u4f20\u5e76\u63d0\u4ea4\u81ea\u5b9a\u4e49 GJF", command=self.submit_custom_gjf
        )
        self.custom_submit_button.pack(side="left", padx=(0, 10))
        ttk.Label(
            custom_actions,
            text="\u4f18\u5148\u4f7f\u7528\u6240\u9009 LSF\uff1b\u5426\u5219\u81ea\u52a8\u67e5\u627e\u540c\u540d .lsf\uff0c\u5747\u672a\u63d0\u4f9b\u65f6\u4f7f\u7528\u96c6\u7fa4 LSF \u6a21\u677f\uff0c\u53ea\u66ff\u6362\u4f5c\u4e1a\u540d\u4e0e\u8f93\u5165\u6587\u4ef6\u540d\u3002GJF \u548c\u6240\u9009\u8f85\u52a9\u6587\u4ef6\u539f\u6837\u4e0a\u4f20\u3002",
            wraplength=720,
        ).pack(side="left", fill="x", expand=True)

    def _build_method_tab(self) -> None:
        frame = self.method_tab.content
        for column in range(4):
            frame.columnconfigure(column, weight=1)

        opt = ttk.LabelFrame(frame, text="三态几何优化与频率", padding=10)
        opt.grid(row=0, column=0, columnspan=2, sticky="nsew", padx=(0, 5), pady=(0, 8))
        ttk.Label(opt, text="泛函").grid(row=0, column=0, sticky="w", padx=5, pady=5)
        self.opt_method_entry = ttk.Entry(opt, textvariable=self.opt_method_var)
        self.opt_method_entry.grid(row=0, column=1, sticky="ew", padx=5, pady=5)
        ttk.Label(opt, text="基组").grid(row=1, column=0, sticky="w", padx=5, pady=5)
        self.opt_basis_entry = ttk.Entry(opt, textvariable=self.opt_basis_var)
        self.opt_basis_entry.grid(row=1, column=1, sticky="ew", padx=5, pady=5)
        ttk.Label(opt, text="初始力常数").grid(row=2, column=0, sticky="w", padx=5, pady=5)
        self.opt_force_constants_combo = ttk.Combobox(
            opt, textvariable=self.opt_force_constants_var, values=("CalcFC", "CalcAll"),
            state="readonly", width=18,
        )
        self.opt_force_constants_combo.grid(row=2, column=1, sticky="ew", padx=5, pady=5)
        self.redox_no_calcfc_check = ttk.Checkbutton(
            opt, text="氧化/还原态不使用 CalcFC（使用估计初始力常数）",
            variable=self.redox_no_calcfc_var,
        )
        self.redox_no_calcfc_check.grid(row=3, column=0, columnspan=2, sticky="w", padx=5, pady=5)
        self.opt_cartesian_check = ttk.Checkbutton(
            opt, text="使用笛卡尔坐标优化", variable=self.opt_cartesian_var,
        )
        self.opt_cartesian_check.grid(row=4, column=0, columnspan=2, sticky="w", padx=5, pady=5)
        ttk.Label(opt, text="Recalc（可空，每 n 步重算）").grid(row=5, column=0, sticky="w", padx=5, pady=5)
        self.opt_recalc_entry = ttk.Entry(opt, textvariable=self.opt_recalc_var, width=18)
        self.opt_recalc_entry.grid(row=5, column=1, sticky="ew", padx=5, pady=5)
        for row, label, variable in (
            (6, "溶剂模型", self.opt_solvent_model_var),
            (7, "溶剂", self.opt_solvent_var),
            (8, "色散修正", self.opt_dispersion_var),
        ):
            ttk.Label(opt, text=label).grid(row=row, column=0, sticky="w", padx=5, pady=5)
            ttk.Entry(opt, textvariable=variable).grid(row=row, column=1, sticky="ew", padx=5, pady=5)
        opt.columnconfigure(1, weight=1)

        sp = ttk.LabelFrame(frame, text="三态高精度单点", padding=10)
        sp.grid(row=0, column=2, columnspan=2, sticky="nsew", padx=(5, 0), pady=(0, 8))
        ttk.Label(sp, text="泛函").grid(row=0, column=0, sticky="w", padx=5, pady=5)
        self.sp_method_entry = ttk.Entry(sp, textvariable=self.sp_method_var)
        self.sp_method_entry.grid(row=0, column=1, sticky="ew", padx=5, pady=5)
        ttk.Label(sp, text="基组").grid(row=1, column=0, sticky="w", padx=5, pady=5)
        self.sp_basis_entry = ttk.Entry(sp, textvariable=self.sp_basis_var)
        self.sp_basis_entry.grid(row=1, column=1, sticky="ew", padx=5, pady=5)
        for row, label, variable in (
            (2, "溶剂模型", self.sp_solvent_model_var),
            (3, "溶剂", self.sp_solvent_var),
            (4, "色散修正", self.sp_dispersion_var),
        ):
            ttk.Label(sp, text=label).grid(row=row, column=0, sticky="w", padx=5, pady=5)
            ttk.Entry(sp, textvariable=variable).grid(row=row, column=1, sticky="ew", padx=5, pady=5)
        sp.columnconfigure(1, weight=1)

        td = ttk.LabelFrame(frame, text="S0 TD-DFT 激发态", padding=10)
        td.grid(row=1, column=0, columnspan=4, sticky="ew", pady=8)
        ttk.Label(td, text="泛函").grid(row=0, column=0, sticky="w", padx=5, pady=5)
        self.td_method_entry = ttk.Entry(td, textvariable=self.td_method_var)
        self.td_method_entry.grid(row=0, column=1, sticky="ew", padx=5, pady=5)
        ttk.Label(td, text="基组").grid(row=0, column=2, sticky="w", padx=5, pady=5)
        self.td_basis_entry = ttk.Entry(td, textvariable=self.td_basis_var)
        self.td_basis_entry.grid(row=0, column=3, sticky="ew", padx=5, pady=5)
        ttk.Label(td, text="态数 N").grid(row=1, column=0, sticky="w", padx=5, pady=5)
        self.td_nstates_entry = ttk.Entry(td, textvariable=self.nstates_var, width=10)
        self.td_nstates_entry.grid(row=1, column=1, sticky="w", padx=5, pady=5)
        ttk.Label(td, text="自旋模式").grid(row=1, column=2, sticky="w", padx=5, pady=5)
        self.td_spin_combo = ttk.Combobox(
            td, values=("单重态（singlet）", "三重态（triplet）", "单重态+三重态（50-50）"),
            state="readonly", width=22,
        )
        self.td_spin_combo.grid(row=1, column=3, sticky="ew", padx=5, pady=5)
        self.td_spin_combo.bind("<<ComboboxSelected>>", self._on_td_spin_mode_selected)
        self.td_tda_checkbox = ttk.Checkbutton(
            td, text="使用 TDA 近似", variable=self.td_tda_var,
        )
        self.td_tda_checkbox.grid(row=2, column=0, columnspan=2, sticky="w", padx=5, pady=5)
        ttk.Label(td, text="组态系数阈值指数 x").grid(
            row=2, column=2, sticky="w", padx=5, pady=5
        )
        self.td_iop_entry = ttk.Entry(td, textvariable=self.td_iop_9_40_var, width=8)
        self.td_iop_entry.grid(row=2, column=3, sticky="w", padx=5, pady=5)
        ttk.Label(td, text="溶剂模型").grid(row=3, column=0, sticky="w", padx=5, pady=5)
        ttk.Entry(td, textvariable=self.td_solvent_model_var).grid(row=3, column=1, sticky="ew", padx=5, pady=5)
        ttk.Label(td, text="溶剂").grid(row=3, column=2, sticky="w", padx=5, pady=5)
        ttk.Entry(td, textvariable=self.td_solvent_var).grid(row=3, column=3, sticky="ew", padx=5, pady=5)
        ttk.Label(td, text="色散修正").grid(row=4, column=0, sticky="w", padx=5, pady=5)
        ttk.Entry(td, textvariable=self.td_dispersion_var).grid(row=4, column=1, sticky="ew", padx=5, pady=5)
        ttk.Label(
            td,
            text="N 表示每种所选自旋通道的态数；50-50 模式分别计算 N 个单重态和 N 个三重态。IOp 输出绝对值大于 1E-x 的组态系数。",
            wraplength=980,
        ).grid(row=5, column=0, columnspan=4, sticky="w", padx=5, pady=(4, 2))
        for column in (1, 3):
            td.columnconfigure(column, weight=1)

        numerical = ttk.LabelFrame(frame, text="通用数值设置", padding=10)
        numerical.grid(row=2, column=0, columnspan=4, sticky="ew", pady=8)
        numerical.columnconfigure(1, weight=1)
        numerical.columnconfigure(3, weight=1)
        numerical_fields = [
            ("积分网格（可选）", self.grid_var),
            ("CPHF 网格（可选）", self.cphf_grid_var),
        ]
        for index, (label, variable) in enumerate(numerical_fields):
            row, col = divmod(index, 2)
            base_col = col * 2
            ttk.Label(numerical, text=label).grid(row=row, column=base_col, sticky="w", padx=5, pady=5)
            ttk.Entry(numerical, textvariable=variable).grid(row=row, column=base_col + 1, sticky="ew", padx=5, pady=5)

        resources = ttk.LabelFrame(frame, text="LSF 与 Gaussian 资源", padding=10)
        resources.grid(row=3, column=0, columnspan=4, sticky="ew", pady=(4, 0))
        resource_fields = [
            ("LSF 队列", self.queue_var), ("核心数", self.cores_var),
            ("内存", self.memory_var), ("span 资源", self.span_var),
            ("最长运行时间（可选）", self.walltime_var), ("额外 #BSUB 行（逗号分隔）", self.directives_var),
            ("Gaussian 命令", self.g16_var), ("远程 formchk 命令", self.formchk_var),
            ("Gaussian 安装目录", self.gaussian_root_var), ("GAUSS_EXEDIR", self.gaussian_exedir_var),
            ("Gaussian 环境配置脚本", self.gaussian_profile_var), ("GaussView 命令", self.gaussview_var),
            ("module load 列表（逗号分隔）", self.modules_var), ("Gaussian 临时目录根路径", self.scratch_var),
        ]
        for index, (label, variable) in enumerate(resource_fields):
            row, col = divmod(index, 2)
            base_col = col * 2
            ttk.Label(resources, text=label).grid(row=row, column=base_col, sticky="w", padx=5, pady=5)
            ttk.Entry(resources, textvariable=variable).grid(row=row, column=base_col + 1, sticky="ew", padx=5, pady=5)
        resources.columnconfigure(1, weight=1)
        resources.columnconfigure(3, weight=1)
        ttk.Label(
            resources,
            text="Gaussian 成功后，LSF 作业会在远程临时目录运行 formchk，再将 .fchk 复制回作业目录。回收阶段只下载文件。",
            wraplength=950,
        ).grid(row=7, column=0, columnspan=4, sticky="w", padx=5, pady=(8, 2))

        ttk.Label(
            frame,
            text="自由能路线分别优化并计算 S0、氧化态和还原态的频率，再分别计算单点能；TD-DFT 从 S0 优化检查点执行，并与三个单点并行。",
            wraplength=950,
        ).grid(row=4, column=0, columnspan=4, sticky="w", pady=(14, 0))

    def _build_cluster_tab(self) -> None:
        frame = self.cluster_tab.content
        frame.columnconfigure(1, weight=1)
        fields = [
            ("Host 或 SSH config 别名", self.host_var), ("用户名（SSH 别名可留空）", self.user_var),
            ("SSH 端口", self.port_var), ("认证方式", self.auth_var),
            ("SSH 私钥路径", self.ssh_key_var), ("SSH 附加参数", self.ssh_extra_var),
            ("远程作业根目录", self.remote_root_var), ("bjobs 用户筛选（可空）", self.bjobs_user_var),
        ]
        for row, (label, var) in enumerate(fields):
            ttk.Label(frame, text=label).grid(row=row, column=0, sticky="w", padx=5, pady=7)
            if var is self.auth_var:
                ttk.Combobox(frame, textvariable=var, values=("ssh_key", "password"), state="readonly", width=20).grid(
                    row=row, column=1, sticky="w", padx=8, pady=7
                )
            else:
                ttk.Entry(frame, textvariable=var).grid(row=row, column=1, sticky="ew", padx=8, pady=7)
                if var is self.ssh_key_var:
                    self.ssh_key_browse_button = ttk.Button(frame, text="选择…", command=self._choose_key)
                    self.ssh_key_browse_button.grid(row=row, column=2, sticky="w", padx=(0, 8), pady=7)
        ttk.Label(frame, text="集群密码").grid(row=8, column=0, sticky="w", padx=5, pady=7)
        self.password_entry = ttk.Entry(frame, textvariable=self.password_var, show="*")
        self.password_entry.grid(row=8, column=1, sticky="ew", padx=8, pady=7)
        ttk.Checkbutton(
            frame,
            text="使用当前 Windows 用户加密保存密码",
            variable=self.save_password_var,
        ).grid(row=9, column=1, sticky="w", padx=8, pady=(0, 7))
        controls = ttk.Frame(frame)
        controls.grid(row=10, column=0, columnspan=3, sticky="w", pady=16)
        ttk.Button(controls, text="打开作业目录", command=self.open_remote_root).pack(side="left", padx=8)
        ttk.Label(
            frame,
            text=(
                "SSH 密钥模式可使用 Windows OpenSSH 或 ~/.ssh/config 中的别名。"
                "密码模式需要本地安装 Paramiko。远程目录可以填写集群绝对路径或 $HOME/ 开头的路径。"
            ),
            wraplength=900,
            justify="left",
        ).grid(row=11, column=0, columnspan=3, sticky="w", padx=5, pady=12)

    def _build_jobs_tab(self) -> None:
        frame = self.jobs_tab
        workflow = ttk.LabelFrame(frame, text="批次工作流", padding=8)
        workflow.pack(fill="x", pady=(0, 8))
        ttk.Label(workflow, text="批次 ID").pack(side="left", padx=(0, 6))
        self.job_batch_combo = ttk.Combobox(
            workflow, textvariable=self.batch_id_var, postcommand=self._refresh_batch_ids, width=30
        )
        self.job_batch_combo.pack(side="left", padx=(0, 8))
        self.job_batch_combo.bind("<<ComboboxSelected>>", self._on_batch_selected)
        self.job_batch_combo.bind("<FocusOut>", self._on_batch_selected)
        self.batch_start_button = ttk.Button(
            workflow, text="提交条件工作流", command=self.start_batch_workflow
        )
        self.batch_start_button.pack(side="left", padx=4)
        self.batch_refresh_button = ttk.Button(
            workflow, text="刷新本地批次", command=self.refresh_job_batches
        )
        self.batch_refresh_button.pack(side="left", padx=4)
        self.batch_summary_button = ttk.Button(
            workflow, text="重建汇总表", command=self.summarize_batch_results
        )
        self.batch_summary_button.pack(side="left", padx=4)
        self.batch_delete_button = ttk.Button(
            workflow, text="删除本地批次", command=self.delete_local_batch
        )
        self.batch_delete_button.pack(side="left", padx=4)
        ttk.Label(workflow, textvariable=self.batch_status_var, wraplength=900, justify="left").pack(
            side="left", fill="x", expand=True, padx=(10, 0)
        )
        toolbar = ttk.Frame(frame)
        toolbar.pack(fill="x", pady=(0, 8))
        ttk.Label(frame, text="批次状态根据本地作业记录汇总；刷新所选批次时查询 LSF，并检查远程 Gaussian 输出以确认结束状态。", wraplength=1100).pack(anchor="w", pady=(0, 6))
        batch_frame = ttk.LabelFrame(frame, text="计算批次", padding=5)
        batch_frame.pack(fill="both", expand=True, pady=(0, 8))
        self.job_batches_tree = ttk.Treeview(
            batch_frame, columns=("batch", "task", "molecules", "jobs", "status", "updated"),
            show="headings", selectmode="browse", height=7,
        )
        for column, title, width in (
            ("batch", "批次 ID", 190), ("task", "任务 ID", 110), ("molecules", "分子数", 75),
            ("jobs", "阶段数", 75), ("status", "阶段状态", 360), ("updated", "最近刷新", 145),
        ):
            self.job_batches_tree.heading(column, text=title)
            self.job_batches_tree.column(column, width=width, anchor="w")
        self.job_batches_tree.pack(fill="both", expand=True)
        self.job_batches_tree.bind("<<TreeviewSelect>>", self._show_selected_job_batch)
        jobs_frame = ttk.LabelFrame(frame, text="所选批次的 Gaussian 分阶段作业", padding=5)
        jobs_frame.pack(fill="both", expand=True)
        self.job_batch_refresh_button = ttk.Button(toolbar, text="刷新所选批次状态", command=self.refresh_selected_job_batches)
        self.job_batch_refresh_button.pack(side="left", padx=(0, 6))
        ttk.Button(toolbar, text="刷新本地批次", command=self.refresh_job_batches).pack(side="left", padx=6)
        ttk.Button(toolbar, text="刷新 bjobs", command=self.refresh_jobs).pack(side="left", padx=(0, 6))
        ttk.Button(toolbar, text="查看 bjobs -l", command=self.job_details).pack(side="left", padx=6)
        ttk.Button(toolbar, text="取消所选作业", command=self.cancel_selected).pack(side="left", padx=6)
        columns = ("jobid", "user", "status", "queue", "name", "submitted")
        self.jobs_tree = ttk.Treeview(jobs_frame, columns=columns, show="headings", selectmode="extended", height=8)
        for column, label, width in [
            ("jobid", "作业 ID", 90), ("user", "用户", 120), ("status", "状态", 90),
            ("queue", "队列", 110), ("name", "作业名", 250), ("submitted", "提交时间", 200),
        ]:
            self.jobs_tree.heading(column, text=label)
            self.jobs_tree.column(column, width=width, anchor="w")
        yscroll = ttk.Scrollbar(frame, orient="vertical", command=self.jobs_tree.yview)
        xscroll = ttk.Scrollbar(frame, orient="horizontal", command=self.jobs_tree.xview)
        self.jobs_tree.configure(yscrollcommand=yscroll.set, xscrollcommand=xscroll.set)
        self.jobs_tree.pack(side="top", fill="both", expand=True)
        xscroll.pack(side="bottom", fill="x")
        yscroll.pack(side="right", fill="y")
        self.refresh_job_batches()

    def _build_results_tab(self) -> None:
        frame = self.results_tab
        toolbar = ttk.Frame(frame)
        toolbar.pack(fill="x", pady=(0, 8))
        scan_options = ttk.Frame(frame)
        scan_options.pack(fill="x", pady=(0, 7))
        ttk.Label(scan_options, text="批次（可多选）").grid(row=0, column=0, sticky="nw", padx=(0, 8))
        self.results_batch_listbox = Listbox(scan_options, selectmode="extended", height=4, exportselection=False)
        self.results_batch_listbox.grid(row=0, column=1, rowspan=2, sticky="ew", padx=(0, 12))
        ttk.Button(scan_options, text="刷新批次", command=self._refresh_result_batch_options).grid(row=0, column=2, sticky="nw")
        ttk.Label(scan_options, text="扫描文件类型").grid(row=0, column=3, sticky="nw", padx=(18, 6))
        for index, (extension, label) in enumerate(((".out", "Gaussian 输出 .out"), (".err", "LSF 错误 .err"), (".chk", "Gaussian 检查点 .chk"), (".fchk", "格式化检查点 .fchk"))):
            ttk.Checkbutton(scan_options, text=label, variable=self.result_scan_type_vars[extension]).grid(
                row=index // 2, column=4 + index % 2, sticky="w", padx=5,
            )
        scan_options.columnconfigure(1, weight=1)
        self.results_remote_scan_button = ttk.Button(toolbar, text="\u626b\u63cf\u96c6\u7fa4\u7ed3\u679c", command=self._scan_remote_results)
        self.results_remote_scan_button.pack(side="left", padx=(0, 8))
        self.results_brief_button = ttk.Button(scan_options, text="生成批次简表 CSV", command=self.generate_batch_brief)
        self.results_brief_button.grid(row=1, column=2, sticky="nw", pady=(5, 0))
        ttk.Label(toolbar, text="文件类型").pack(side="left", padx=(4, 5))
        self.results_type_combo = ttk.Combobox(
            toolbar,
            textvariable=self.result_type_var,
            values=tuple(RESULT_FILTERS),
            state="readonly",
            width=30,
        )
        self.results_type_combo.pack(side="left", padx=(0, 8))
        self.results_type_combo.bind("<<ComboboxSelected>>", self._on_result_type_selected)
        self.results_download_button = ttk.Button(toolbar, text="\u4e0b\u8f7d\u6240\u9009\u6587\u4ef6", command=self._download_selected_results)
        self.results_download_button.pack(side="left", padx=6)
        self.results_open_button = ttk.Button(toolbar, text="\u6253\u5f00\u6240\u9009\u6587\u4ef6", command=self._open_selected_result)
        self.results_open_button.pack(side="left", padx=6)
        self.results_gaussview_button = ttk.Button(toolbar, text="\u7528 GaussView \u6253\u5f00", command=self._open_selected_with_gaussview)
        self.results_gaussview_button.pack(side="left", padx=6)
        self.results_summary_button = ttk.Button(toolbar, text="生成所选输出摘要", command=self._summarize_selected_outputs)
        self.results_summary_button.pack(side="left", padx=6)
        self.results_folder_button = ttk.Button(toolbar, text="\u6253\u5f00\u7ed3\u679c\u76ee\u5f55", command=self._open_collected)
        self.results_folder_button.pack(side="left", padx=6)
        summary_options = ttk.Frame(frame)
        summary_options.pack(fill="x", pady=(0, 6))
        ttk.Checkbutton(
            summary_options, text="仅使用已下载文件（不连接集群）", variable=self.summary_offline_var,
        ).pack(side="left")
        download_progress = ttk.Frame(frame)
        download_progress.pack(fill="x", pady=(0, 6))
        self.results_download_progress_var = StringVar(value="当前没有下载任务。")
        self.results_download_progressbar = ttk.Progressbar(download_progress, mode="determinate", maximum=100, value=0)
        self.results_download_progressbar.pack(side="left", fill="x", expand=True, padx=(0, 8))
        ttk.Label(download_progress, textvariable=self.results_download_progress_var, width=55, anchor="w").pack(side="left")
        self.results_fchk_note = ttk.Label(
            frame,
            text="LSF 作业会在远程计算结束后生成 .fchk；回收时下载该文件。",
            wraplength=1100,
            justify="left",
        )
        self.results_fchk_note.pack(fill="x", pady=(0, 6))
        body = ttk.Panedwindow(frame, orient="vertical")
        body.pack(fill="both", expand=True)
        file_frame = ttk.Frame(body)
        log_frame = ttk.LabelFrame(body, text="\u64cd\u4f5c\u65e5\u5fd7", padding=4)
        body.add(file_frame, weight=3)
        body.add(log_frame, weight=1)
        file_frame.rowconfigure(0, weight=1)
        file_frame.columnconfigure(0, weight=1)
        columns = ("molecule", "stage", "name", "kind", "size", "modified", "path")
        self.results_tree = ttk.Treeview(file_frame, columns=columns, show="headings", selectmode="extended")
        for column, label, width in [
            ("molecule", "分子", 130), ("stage", "计算阶段", 125), ("name", "\u6587\u4ef6", 170),
            ("kind", "\u7c7b\u578b", 130), ("size", "\u5927\u5c0f", 85),
            ("modified", "\u4fee\u6539\u65f6\u95f4", 145), ("path", "\u96c6\u7fa4\u8def\u5f84", 470),
        ]:
            self.results_tree.heading(column, text=label)
            self.results_tree.column(column, width=width, anchor="w")
        yscroll = ttk.Scrollbar(file_frame, orient="vertical", command=self.results_tree.yview)
        xscroll = ttk.Scrollbar(file_frame, orient="horizontal", command=self.results_tree.xview)
        self.results_tree.configure(yscrollcommand=yscroll.set, xscrollcommand=xscroll.set)
        self.results_tree.grid(row=0, column=0, sticky="nsew")
        yscroll.grid(row=0, column=1, sticky="ns")
        xscroll.grid(row=1, column=0, sticky="ew")
        self.log_text = Text(
            log_frame,
            height=8,
            wrap="word",
            state="disabled",
            background=self.COLORS["surface"],
            foreground=self.COLORS["text"],
            insertbackground=self.COLORS["accent"],
            selectbackground=self.COLORS["selection"],
            selectforeground="#ffffff",
            relief="flat",
            highlightthickness=1,
            highlightbackground=self.COLORS["border"],
            highlightcolor=self.COLORS["accent"],
            padx=8,
            pady=6,
            font=("Cascadia Mono", 9),
        )
        log_scroll = ttk.Scrollbar(log_frame, orient="vertical", command=self.log_text.yview)
        self.log_text.configure(yscrollcommand=log_scroll.set)
        self.log_text.pack(side="left", fill="both", expand=True)
        log_scroll.pack(side="right", fill="y")
        self.remote_result_entries: dict[str, dict[str, object]] = {}
        self.result_entries: dict[str, dict[str, object]] = {}

    def _build_multiwfn_tab(self) -> None:
        """Build the standalone Multiwfn file import and analysis module."""
        frame = self.multiwfn_tab
        frame.columnconfigure(1, weight=1)
        frame.rowconfigure(5, weight=1)
        ttk.Label(frame, text="导入目录").grid(
            row=0, column=0, sticky="w", padx=5, pady=7
        )
        ttk.Entry(frame, textvariable=self.multiwfn_import_dir_var).grid(
            row=0, column=1, sticky="ew", padx=8, pady=7
        )
        ttk.Button(frame, text="浏览…", command=self._choose_multiwfn_import_dir).grid(
            row=0, column=2, padx=5, pady=7
        )
        ttk.Button(frame, text="扫描目录", command=self._scan_multiwfn_import_dir).grid(
            row=0, column=3, padx=5, pady=7
        )

        import_actions = ttk.Frame(frame)
        import_actions.grid(row=1, column=0, columnspan=4, sticky="ew", pady=(2, 7))
        self.multiwfn_add_out_button = ttk.Button(
            import_actions, text="添加 .out 文件", command=self._add_multiwfn_out_files
        )
        self.multiwfn_add_out_button.pack(side="left", padx=(0, 7))
        self.multiwfn_add_fchk_button = ttk.Button(
            import_actions, text="添加 .fchk 文件", command=self._add_multiwfn_fchk_files
        )
        self.multiwfn_add_fchk_button.pack(side="left", padx=7)
        self.multiwfn_clear_button = ttk.Button(
            import_actions, text="清空", command=self._clear_multiwfn_imports
        )
        self.multiwfn_clear_button.pack(side="left", padx=7)
        self.multiwfn_remove_button = ttk.Button(
            import_actions, text="移除所选", command=self._remove_multiwfn_selected
        )
        self.multiwfn_remove_button.pack(side="left", padx=7)
        self.multiwfn_analyze_selected_button = ttk.Button(
            import_actions, text="分析所选", command=lambda: self._analyze_multiwfn_imports(True)
        )
        self.multiwfn_analyze_selected_button.pack(side="left", padx=7)
        self.multiwfn_analyze_all_button = ttk.Button(
            import_actions, text="分析全部", command=lambda: self._analyze_multiwfn_imports(False)
        )
        self.multiwfn_analyze_all_button.pack(side="left", padx=7)
        self.multiwfn_show_progress_button = ttk.Button(
            import_actions, text="进度窗口", command=self._show_multiwfn_progress_window
        )
        self.multiwfn_show_progress_button.pack(side="left", padx=7)
        self.multiwfn_open_output_button = ttk.Button(
            import_actions, text="结果目录", command=self._open_multiwfn_output_dir
        )
        self.multiwfn_open_output_button.pack(side="left", padx=7)

        ttk.Label(frame, text="批次保存目录").grid(row=2, column=0, sticky="w", padx=5, pady=7)
        ttk.Entry(frame, textvariable=self.multiwfn_output_dir_var).grid(
            row=2, column=1, columnspan=2, sticky="ew", padx=8, pady=7
        )
        ttk.Button(frame, text="浏览…", command=self._choose_multiwfn_output_dir).grid(
            row=2, column=3, padx=5, pady=7
        )
        settings = ttk.Frame(frame)
        settings.grid(row=4, column=0, columnspan=4, sticky="w", padx=5, pady=7)
        ttk.Label(settings, text="网格精度").pack(side="left", padx=(0, 5))
        self.multiwfn_standalone_grid_combo = ttk.Combobox(
            settings,
            textvariable=self.multiwfn_grid_quality_var,
            values=("1 - 低", "2 - 中", "3 - 高"),
            state="readonly",
            width=14,
        )
        self.multiwfn_standalone_grid_combo.pack(side="left", padx=4)
        ttk.Label(settings, text="并行分子数").pack(side="left", padx=(12, 5))
        self.multiwfn_workers_combo = ttk.Combobox(
            settings,
            textvariable=self.multiwfn_workers_var,
            values=tuple(str(value) for value in range(1, 17)),
            state="readonly",
            width=4,
        )
        self.multiwfn_workers_combo.pack(side="left", padx=4)
        ttk.Label(settings, text="加载顺序").pack(side="left", padx=(12, 5))
        self.multiwfn_load_order_combo = ttk.Combobox(
            settings, textvariable=self.multiwfn_load_order_var,
            values=("先 .fchk，再 .out（推荐）", "先 .out，再 .fchk"),
            state="readonly", width=27,
        )
        self.multiwfn_load_order_combo.pack(side="left", padx=4)
        ttk.Checkbutton(settings, text="强制重新计算", variable=self.multiwfn_force_var).pack(
            side="left", padx=(10, 0)
        )

        ttk.Label(frame, text="Multiwfn 程序路径").grid(row=3, column=0, sticky="w", padx=5, pady=7)
        ttk.Entry(frame, textvariable=self.multiwfn_executable_var).grid(
            row=3, column=1, columnspan=2, sticky="ew", padx=8, pady=7
        )
        ttk.Button(frame, text="浏览…", command=self._choose_multiwfn).grid(
            row=3, column=3, padx=5, pady=7
        )

        table_frame = ttk.Frame(frame)
        table_frame.grid(row=5, column=0, columnspan=4, sticky="nsew")
        table_frame.rowconfigure(0, weight=1)
        table_frame.columnconfigure(0, weight=1)
        columns = ("name", "out", "fchk", "status", "message", "multiwfn_log_dir", *MULTIWFN_TABLE_METRICS)
        self.multiwfn_tree = ttk.Treeview(table_frame, columns=columns, show="headings", selectmode="extended")
        self.multiwfn_tree.configure(displaycolumns=(
            "name", "status", "message", *MULTIWFN_TABLE_METRICS, "multiwfn_log_dir", "out", "fchk",
        ))
        for column, title, width in (
            ("name", "分子", 110),
            ("out", ".out", 300),
            ("fchk", ".fchk", 300),
            ("status", "状态", 100),
            ("message", "失败原因", 360),
            ("multiwfn_log_dir", "Multiwfn 日志目录", 340),
            *((field, multiwfn_metric_label(field), 140)
              for field in MULTIWFN_TABLE_METRICS),
        ):
            self.multiwfn_tree.heading(column, text=title)
            self.multiwfn_tree.column(column, width=width, anchor="w")
        yscroll = ttk.Scrollbar(table_frame, orient="vertical", command=self.multiwfn_tree.yview)
        xscroll = ttk.Scrollbar(table_frame, orient="horizontal", command=self.multiwfn_tree.xview)
        self.multiwfn_tree.configure(yscrollcommand=yscroll.set, xscrollcommand=xscroll.set)
        self.multiwfn_tree.grid(row=0, column=0, sticky="nsew")
        yscroll.grid(row=0, column=1, sticky="ns")
        xscroll.grid(row=1, column=0, sticky="ew")
        progress_row = ttk.Frame(frame)
        progress_row.grid(row=6, column=0, columnspan=4, sticky="ew", padx=5, pady=(8, 2))
        progress_row.columnconfigure(0, weight=1)
        self.multiwfn_progressbar = ttk.Progressbar(progress_row, mode="determinate", maximum=1, value=0)
        self.multiwfn_progressbar.grid(row=0, column=0, sticky="ew", padx=(0, 8))
        ttk.Label(progress_row, textvariable=self.multiwfn_progress_var, width=76, anchor="w").grid(
            row=0, column=1, sticky="ew", padx=(0, 8)
        )
        self.multiwfn_cancel_button = ttk.Button(
            progress_row, text="停止分析", command=self._stop_multiwfn_analysis, state="disabled"
        )
        self.multiwfn_cancel_button.grid(row=0, column=2, sticky="e")
        ttk.Label(frame, textvariable=self.multiwfn_status_var, wraplength=1100, justify="left").grid(
            row=7, column=0, columnspan=4, sticky="w", padx=5, pady=(5, 2)
        )

    def _choose_multiwfn_import_dir(self) -> None:
        path = filedialog.askdirectory(title='选择包含 Gaussian .out/.fchk 文件的目录')
        if path:
            self.multiwfn_import_dir_var.set(path)

    def _show_multiwfn_progress_window(self) -> None:
        window = self.multiwfn_progress_window
        if window is not None:
            try:
                if window.winfo_exists():
                    window.deiconify()
                    window.lift()
                    return
            except TclError:
                pass
        window = Toplevel(self.root)
        window.title("Multiwfn batch analysis")
        window.geometry("540x315")
        window.minsize(460, 260)
        window.configure(background=self.COLORS["page"])
        window.protocol("WM_DELETE_WINDOW", window.withdraw)
        self.multiwfn_progress_window = window

        body = ttk.Frame(window, padding=14)
        body.pack(fill="both", expand=True)
        ttk.Label(body, text="Multiwfn 分析进度", font=("Segoe UI", 12, "bold")).pack(anchor="w")
        ttk.Label(body, textvariable=self.multiwfn_window_progress_var, wraplength=500).pack(
            anchor="w", fill="x", pady=(8, 4)
        )
        self.multiwfn_window_progressbar = ttk.Progressbar(body, mode="determinate", maximum=1, value=0)
        self.multiwfn_window_progressbar.pack(fill="x", pady=(0, 8))
        ttk.Label(body, textvariable=self.multiwfn_window_status_var, wraplength=500).pack(
            anchor="w", fill="x", pady=(0, 7)
        )
        active = ttk.Treeview(body, columns=("molecule", "state"), show="headings", height=5)
        active.heading("molecule", text="分子")
        active.heading("state", text="工作状态")
        active.column("molecule", width=280, anchor="w")
        active.column("state", width=170, anchor="w")
        active.pack(fill="both", expand=True)
        self.multiwfn_window_active_tree = active
        actions = ttk.Frame(body)
        actions.pack(fill="x", pady=(10, 0))
        self.multiwfn_window_cancel_button = ttk.Button(
            actions, text="停止分析", command=self._stop_multiwfn_analysis, state="disabled"
        )
        self.multiwfn_window_cancel_button.pack(side="left")
        ttk.Button(actions, text="隐藏", command=window.withdraw).pack(side="right")
        window.deiconify()
        window.lift()

    def _update_multiwfn_progress_window(
        self, progress: dict[str, object], *, status_text: str | None = None
    ) -> None:
        window = self.multiwfn_progress_window
        if window is None:
            return
        try:
            if not window.winfo_exists():
                return
        except TclError:
            return
        total = max(1, int(progress.get("total", 1)))
        processed = min(total, int(progress.get("processed", 0)))
        counts = progress.get("counts", {})
        if not isinstance(counts, dict):
            counts = {}
        elapsed = int(progress.get("elapsed_seconds", 0))
        eta = max(0, int(elapsed * (total - processed) / processed)) if processed else 0
        eta_text = f"{eta // 60}分 {eta % 60}秒" if processed < total and processed else "计算中"
        self.multiwfn_window_progress_var.set(
            f"{processed}/{total} 对 · 完成 {counts.get('complete', 0)} · "
            f"缓存 {counts.get('cached', 0)} · 失败 {counts.get('failed', 0)} · "
            f"已用时 {elapsed // 60}分 {elapsed % 60}秒 · 预计剩余 {eta_text}"
        )
        self.multiwfn_window_status_var.set(status_text or str(progress.get("current", "分析运行中")))
        self.multiwfn_window_progressbar.configure(maximum=total, value=processed)
        active = self.multiwfn_window_active_tree
        if active is not None:
            for item in active.get_children():
                active.delete(item)
            active_names = progress.get("active", [])
            if isinstance(active_names, list):
                for name in active_names:
                    active.insert("", "end", values=(name, "分析中"))

    def _choose_multiwfn_output_dir(self) -> None:
        path = filedialog.askdirectory(title="选择 Multiwfn 结果目录")
        if path:
            self.multiwfn_output_dir_var.set(path)

    def _scan_multiwfn_import_dir(self) -> None:
        raw = self.multiwfn_import_dir_var.get().strip()
        if not raw:
            self._choose_multiwfn_import_dir()
            raw = self.multiwfn_import_dir_var.get().strip()
        if not raw:
            return
        root = Path(raw).expanduser()
        if not root.is_dir():
            messagebox.showerror("Multiwfn 导入", f"目录不存在：\n{root}")
            return
        paths = [path for path in root.rglob("*") if path.is_file() and path.suffix.lower() in {".out", ".fchk"}]
        self._add_multiwfn_paths(paths)

    def _add_multiwfn_out_files(self) -> None:
        paths = filedialog.askopenfilenames(
            title="选择 Gaussian 输出文件",
            filetypes=(("Gaussian 输出", "*.out"), ("所有文件", "*.*")),
        )
        self._add_multiwfn_paths([Path(path) for path in paths])

    def _add_multiwfn_fchk_files(self) -> None:
        paths = filedialog.askopenfilenames(
            title="选择 Gaussian 格式化检查点",
            filetypes=(("格式化检查点", "*.fchk"), ("所有文件", "*.*")),
        )
        self._add_multiwfn_paths([Path(path) for path in paths])

    def _add_multiwfn_paths(self, paths: list[Path]) -> None:
        for path in paths:
            path = Path(path).expanduser().resolve()
            if not path.is_file():
                continue
            if (
                path.suffix.lower() == ".out"
                and not dft_pipeline.is_lsf_job_output(path)
                and path not in self.multiwfn_imported_out
            ):
                self.multiwfn_imported_out.append(path)
            elif path.suffix.lower() == ".fchk" and path not in self.multiwfn_imported_fchk:
                self.multiwfn_imported_fchk.append(path)
        self._refresh_multiwfn_pairs()

    def _clear_multiwfn_imports(self) -> None:
        self.multiwfn_imported_out.clear()
        self.multiwfn_imported_fchk.clear()
        self.multiwfn_pairs.clear()
        self.multiwfn_results.clear()
        for item in self.multiwfn_tree.get_children():
            self.multiwfn_tree.delete(item)
        self.multiwfn_status_var.set('尚未导入 Multiwfn 文件。')

    def _remove_multiwfn_selected(self) -> None:
        selected = self.multiwfn_tree.selection()
        if not selected:
            return
        remove_out: set[Path] = set()
        remove_fchk: set[Path] = set()
        for item in selected:
            if not item.isdigit() or int(item) >= len(self.multiwfn_pairs):
                continue
            pair = self.multiwfn_pairs[int(item)]
            if pair.get("out"):
                remove_out.add(Path(pair["out"]))
            if pair.get("fchk"):
                remove_fchk.add(Path(pair["fchk"]))
        self.multiwfn_imported_out[:] = [path for path in self.multiwfn_imported_out if path not in remove_out]
        self.multiwfn_imported_fchk[:] = [path for path in self.multiwfn_imported_fchk if path not in remove_fchk]
        self._refresh_multiwfn_pairs()

    def _refresh_multiwfn_pairs(self) -> None:
        pairs, unmatched_out, unmatched_fchk = dft_pipeline.pair_multiwfn_files(
            self.multiwfn_imported_out, self.multiwfn_imported_fchk
        )
        self.multiwfn_pairs = [
            {"out": output, "fchk": fchk, "key": f"{output}|{fchk}", "status": "ready"}
            for output, fchk in pairs
        ]
        self.multiwfn_pairs.extend(
            {"out": output, "fchk": None, "key": f"{output}|", "status": "missing .fchk"}
            for output in unmatched_out
        )
        self.multiwfn_pairs.extend(
            {"out": None, "fchk": fchk, "key": f"|{fchk}", "status": "missing .out"}
            for fchk in unmatched_fchk
        )
        previous = {str(row.get("out_file")): row for row in self.multiwfn_results}
        for item in self.multiwfn_tree.get_children():
            self.multiwfn_tree.delete(item)
        for index, pair in enumerate(self.multiwfn_pairs):
            output = Path(pair["out"]) if pair.get("out") else None
            fchk = Path(pair["fchk"]) if pair.get("fchk") else None
            display_path = output or fchk
            result = previous.get(str(output), {}) if output else {}
            self.multiwfn_tree.insert(
                "", "end", iid=str(index),
                values=(
                    f"{display_path.parent.name}/{display_path.stem}" if display_path else "",
                    str(output) if output else "",
                    str(fchk) if fchk else "",
                    result.get("status", pair["status"]),
                    result.get("message", ""), result.get("multiwfn_log_dir", ""),
                    *multiwfn_table_values(result),
                ),
            )
        self.multiwfn_status_var.set(
            f"Imported {len(self.multiwfn_imported_out)} .out and {len(self.multiwfn_imported_fchk)} .fchk; "
            f"matched {len(pairs)} pair(s); unmatched .out={len(unmatched_out)}, .fchk={len(unmatched_fchk)}."
        )

    def _multiwfn_selected_pairs(self, selected_only: bool) -> list[tuple[Path, Path]]:
        if not selected_only:
            return [
                (Path(pair["out"]), Path(pair["fchk"]))
                for pair in self.multiwfn_pairs
                if pair.get("out") and pair.get("fchk")
            ]
        selected = self.multiwfn_tree.selection()
        return [
            (Path(self.multiwfn_pairs[int(item)]["out"]), Path(self.multiwfn_pairs[int(item)]["fchk"]))
            for item in selected
            if item.isdigit() and int(item) < len(self.multiwfn_pairs)
            and self.multiwfn_pairs[int(item)].get("out") and self.multiwfn_pairs[int(item)].get("fchk")
        ]

    def _populate_multiwfn_results(self, rows: list[dict[str, object]]) -> None:
        merged = {str(row.get("out_file")): row for row in self.multiwfn_results if row.get("out_file")}
        merged.update({str(row.get("out_file")): row for row in rows if row.get("out_file")})
        self.multiwfn_results = list(merged.values())
        by_output = merged
        for item in self.multiwfn_tree.get_children():
            index = int(item)
            pair = self.multiwfn_pairs[index]
            if not pair.get("out") or not pair.get("fchk"):
                continue
            output = Path(pair["out"])
            fchk = Path(pair["fchk"])
            row = by_output.get(str(output), {})
            self.multiwfn_tree.item(
                item,
                values=(
                    f"{output.parent.name}/{output.stem}", str(output), str(fchk), row.get("status", "ready"),
                    row.get("message", ""), row.get("multiwfn_log_dir", ""),
                    *multiwfn_table_values(row),
                ),
            )

    def _analyze_multiwfn_imports(self, selected_only: bool = False) -> None:
        pairs = self._multiwfn_selected_pairs(selected_only)
        if not pairs:
            messagebox.showinfo("Multiwfn 分析", "请先导入配对的 .out/.fchk 文件，或选择要分析的行。")
            return
        if self.multiwfn_job is not None:
            messagebox.showinfo("Multiwfn 分析", "已有 Multiwfn 分析任务正在运行。")
            return
        config = self._config_for_action()
        if config is None:
            return
        try:
            grid_quality = int(self.multiwfn_grid_quality_var.get().split("-", 1)[0].strip())
        except ValueError:
            messagebox.showerror("Multiwfn 分析", "网格精度必须为 1、2 或 3。")
            return
        try:
            workers = int(self.multiwfn_workers_var.get().strip())
        except ValueError:
            messagebox.showerror("Multiwfn 分析", "并行分子数必须是 1 到 16 的整数。")
            return
        if not 1 <= workers <= 16:
            messagebox.showerror("Multiwfn 分析", "并行分子数必须在 1 到 16 之间。")
            return
        output_root = Path(
            self.multiwfn_output_dir_var.get().strip() or self._work_root() / "multiwfn_results"
        ).expanduser().resolve()
        self.multiwfn_output_dir_var.set(str(output_root))
        force = bool(self.multiwfn_force_var.get())
        invalid_pairs = [
            (out, fchk) for out, fchk in pairs
            if not out.is_file() or not fchk.is_file()
            or out.suffix.lower() != ".out" or fchk.suffix.lower() != ".fchk"
        ]
        if invalid_pairs:
            messagebox.showerror(
                "Multiwfn 分析",
                "部分导入文件已不存在或扩展名不受支持。请重新扫描或导入后再开始。",
            )
            self._refresh_multiwfn_pairs()
            return
        process = None
        try:
            output_dir = dft_pipeline.create_multiwfn_batch_directory(output_root)
            task_id = uuid.uuid4().hex[:12]
            task_dir = output_dir
            config_path = task_dir / "config.json"
            pairs_path = task_dir / "pairs.json"
            progress_path = task_dir / "progress.json"
            log_path = task_dir / "worker.log"

            child_config = copy.deepcopy(config)
            child_config.pop("_work_root", None)
            child_remote = child_config.setdefault("remote", {})
            child_remote.pop("_password", None)
            child_remote.pop("password", None)
            executable = dft_pipeline.resolve_multiwfn_executable(config)
            child_config.setdefault("multiwfn", {})["executable"] = str(executable)
            child_config["multiwfn"]["grid_quality"] = grid_quality
            child_config["multiwfn"]["workers"] = workers
            load_order = config["multiwfn"]["load_order"]
            child_config["multiwfn"]["load_order"] = load_order
            dft_pipeline.write_json_atomic(config_path, child_config)
            dft_pipeline.write_json_atomic(
                pairs_path,
                [{"out": str(out.resolve()), "fchk": str(fchk.resolve())} for out, fchk in pairs],
            )
            scratch_root = task_dir / "scratch"
            scratch_root.mkdir(parents=True, exist_ok=True)

            command = self._pipeline_command(
                config,
                "analyze-multiwfn-files",
                "--pairs-json", str(pairs_path),
                "--output-dir", str(output_dir.resolve()),
                "--cache-dir", str(output_root / ".cache"),
                "--grid-quality", str(grid_quality),
                "--workers", str(workers),
                "--load-order", load_order,
                "--timeout", str(int(config.get("multiwfn", {}).get("timeout_seconds", 300))),
                "--progress-file", str(progress_path),
                *( ["--force"] if force else [] ),
                config_path=config_path,
            )
            env = os.environ.copy()
            env["PYTHONIOENCODING"] = "utf-8"
            env.pop("DFT_CLUSTER_PASSWORD", None)
            env["TEMP"] = str(scratch_root)
            env["TMP"] = str(scratch_root)
            env["TMPDIR"] = str(scratch_root)
            process_options = {
                "cwd": str(PROJECT_DIR),
                "env": env,
                "stdout": None,
                "stderr": subprocess.STDOUT,
                "creationflags": (
                    getattr(subprocess, "CREATE_NO_WINDOW", 0)
                    | getattr(subprocess, "CREATE_NEW_PROCESS_GROUP", 0)
                ) if os.name == "nt" else 0,
                "start_new_session": os.name != "nt",
            }
            run_manifest = {
                "id": task_id,
                "status": "starting",
                "started_at": datetime.now().astimezone().isoformat(timespec="seconds"),
                "pair_count": len(pairs),
                "workers": workers,
                "load_order": load_order,
                "output_dir": str(output_dir),
                "pairs_file": str(pairs_path),
                "progress_file": str(progress_path),
                "worker_log": str(log_path),
            }
            run_path = task_dir / "run.json"
            dft_pipeline.write_json_atomic(run_path, run_manifest)
            with log_path.open("w", encoding="utf-8") as log_handle:
                process_options["stdout"] = log_handle
                process = subprocess.Popen(command, **process_options)
            run_manifest.update(status="running", pid=process.pid)
            dft_pipeline.write_json_atomic(run_path, run_manifest)
        except (OSError, ValueError, dft_pipeline.PipelineError) as exc:
            if process is not None and process.poll() is None:
                try:
                    if os.name == "nt":
                        subprocess.run(
                            ["taskkill", "/F", "/T", "/PID", str(process.pid)],
                            capture_output=True, timeout=10, check=False,
                            creationflags=getattr(subprocess, "CREATE_NO_WINDOW", 0),
                        )
                    else:
                        os.killpg(process.pid, signal.SIGTERM)
                except (OSError, subprocess.SubprocessError):
                    process.terminate()
            self.multiwfn_progress_var.set("无法启动分析。")
            self.multiwfn_status_var.set(f"Multiwfn did not start: {exc}")
            messagebox.showerror("Multiwfn 分析", str(exc))
            return

        self.multiwfn_process = process
        self.multiwfn_last_output_dir = output_dir.resolve()
        self.multiwfn_job = {
            "id": task_id,
            "process": process,
            "task_dir": task_dir,
            "progress_path": progress_path,
            "log_path": log_path,
            "output_dir": output_dir.resolve(),
            "scratch_root": scratch_root,
            "pair_count": len(pairs),
            "started_at": time.monotonic(),
            "cancel_requested": False,
        }
        self.multiwfn_progressbar.configure(maximum=max(1, len(pairs)), value=0)
        self.multiwfn_progress_var.set(f"已启动独立分析进程，共 {len(pairs)} 对文件。")
        self.multiwfn_status_var.set(
            f"Multiwfn 正在独立进程中运行；其他页面可继续使用。结果目录：{output_dir.resolve()}"
        )
        self.multiwfn_cancel_button.configure(state="normal")
        self.multiwfn_analyze_selected_button.configure(state="disabled")
        self.multiwfn_analyze_all_button.configure(state="disabled")
        self.multiwfn_window_progress_var.set(f"正在以 {workers} 个并行进程启动 {len(pairs)} 对文件…")
        self.multiwfn_window_status_var.set(f"任务 {task_id} · {output_dir}")
        self._show_multiwfn_progress_window()
        self.multiwfn_window_cancel_button.configure(state="normal")
        self.multiwfn_window_progressbar.configure(maximum=max(1, len(pairs)), value=0)
        self.multiwfn_poll_after = self.root.after(150, self._poll_multiwfn_analysis, task_id)

    def _poll_multiwfn_analysis(self, task_id: str) -> None:
        task = self.multiwfn_job
        if not task or task.get("id") != task_id:
            return
        progress_path = Path(task["progress_path"])
        try:
            mtime_ns = progress_path.stat().st_mtime_ns
            if mtime_ns != self.multiwfn_progress_mtime_ns:
                progress = json.loads(progress_path.read_text(encoding="utf-8"))
                self.multiwfn_progress_mtime_ns = mtime_ns
                total = max(1, int(progress.get("total", task["pair_count"])))
                processed = min(total, int(progress.get("processed", 0)))
                self.multiwfn_progressbar.configure(maximum=total, value=processed)
                counts = progress.get("counts", {})
                elapsed = int(progress.get("elapsed_seconds", time.monotonic() - task["started_at"]))
                eta = ""
                if processed > 0 and processed < total:
                    remaining = max(0, int(elapsed * (total - processed) / processed))
                    eta = f", ETA about {remaining // 60}m {remaining % 60}s"
                phase = progress.get("phase", "running")
                status = progress.get("current_status", "")
                current = progress.get("current", "")
                focus = f" — {current}: {status}" if current else ""
                self.multiwfn_progress_var.set(
                    f"{processed}/{total} pairs · complete {counts.get('complete', 0)} · "
                    f"cached {counts.get('cached', 0)} · failed {counts.get('failed', 0)} · "
                    f"elapsed {elapsed // 60}m {elapsed % 60}s{eta}{focus}"
                )
                self._update_multiwfn_progress_window(progress)
                latest_row = progress.get("latest_row")
                if (
                    isinstance(latest_row, dict)
                    and latest_row.get("out_file")
                    and latest_row.get("status") != "processing"
                ):
                    self._populate_multiwfn_results([latest_row])
                if phase == "complete":
                    self.multiwfn_progressbar.configure(value=total)
        except (OSError, ValueError, TypeError, json.JSONDecodeError):
            pass

        process = task["process"]
        code = process.poll()
        if code is None:
            self.multiwfn_poll_after = self.root.after(400, self._poll_multiwfn_analysis, task_id)
            return
        self.multiwfn_poll_after = None
        self._finish_multiwfn_analysis(task, int(code))

    def _finish_multiwfn_analysis(self, task: dict[str, object], return_code: int) -> None:
        output_dir = Path(task["output_dir"])
        result_path = output_dir / "multiwfn_results.json"
        try:
            rows = json.loads(result_path.read_text(encoding="utf-8")) if result_path.is_file() else []
            if isinstance(rows, list):
                self._populate_multiwfn_results(rows)
            else:
                rows = []
        except (OSError, ValueError, TypeError, json.JSONDecodeError):
            rows = []
        try:
            progress = json.loads(Path(task["progress_path"]).read_text(encoding="utf-8"))
        except (OSError, ValueError, TypeError, json.JSONDecodeError):
            progress = {}
        counts = progress.get("counts", {})
        try:
            run_path = Path(task["task_dir"]) / "run.json"
            run_state = json.loads(run_path.read_text(encoding="utf-8"))
            run_state.update(
                status="complete" if return_code == 0 else ("stopped" if task.get("cancel_requested") else "failed"),
                return_code=return_code,
                finished_at=datetime.now().astimezone().isoformat(timespec="seconds"),
            )
            dft_pipeline.write_json_atomic(run_path, run_state)
        except (OSError, TypeError, ValueError, json.JSONDecodeError):
            pass
        scratch_root = Path(task["scratch_root"])
        if scratch_root.is_dir() and scratch_root.parent == Path(task["task_dir"]).resolve():
            try:
                shutil.rmtree(scratch_root)
            except OSError:
                pass
        if return_code == 0:
            self.multiwfn_progressbar.configure(
                maximum=max(1, int(task["pair_count"])), value=max(1, int(task["pair_count"]))
            )
            result_text = (
                f"已分析 {len(rows)} 对：完成 {counts.get('complete', 0)}，"
                f"缓存 {counts.get('cached', 0)}，失败 {counts.get('failed', 0)}。"
                f"结果表：{output_dir / 'multiwfn_results.csv'}"
            )
            self.multiwfn_status_var.set(result_text)
            self.multiwfn_progress_var.set("分析完成。" + result_text)
            self.status_var.set("Multiwfn 分析已完成")
        else:
            try:
                log_text = Path(task["log_path"]).read_text(encoding="utf-8", errors="replace")[-2500:]
            except OSError:
                log_text = ""
            cancelled = bool(task.get("cancel_requested"))
            label = "已停止" if cancelled else f"失败（退出码 {return_code}）"
            partial = f" 已完成：{progress.get('processed', 0)}/{progress.get('total', task['pair_count'])} 对。"
            resume_note = " 已完成结果已缓存，下次运行时会复用。"
            self.multiwfn_status_var.set(f"Multiwfn {label}。{partial}{resume_note} 日志：{task['log_path']}")
            self.multiwfn_progress_var.set(f"分析{label}。{partial}{resume_note}")
            self.status_var.set(f"Multiwfn 分析：{label}")
            if not cancelled and log_text:
                self._append_log(f"\n=== Multiwfn worker error ===\n{log_text}\n")
        self.multiwfn_job = None
        self.multiwfn_process = None
        self.multiwfn_progress_mtime_ns = None
        analyzer_state = "disabled" if self.busy else "normal"
        self.multiwfn_analyze_selected_button.configure(state=analyzer_state)
        self.multiwfn_analyze_all_button.configure(state=analyzer_state)
        self.multiwfn_cancel_button.configure(state="disabled")
        if getattr(self, "multiwfn_window_cancel_button", None):
            self.multiwfn_window_cancel_button.configure(state="disabled")
        self.multiwfn_window_status_var.set(self.multiwfn_status_var.get())

    def _stop_multiwfn_analysis(self) -> None:
        task = self.multiwfn_job
        process = self.multiwfn_process
        if task is None or process is None or process.poll() is not None:
            return
        task["cancel_requested"] = True
        self.multiwfn_progress_var.set("Stopping the Multiwfn worker and its active calculation…")
        self.multiwfn_window_status_var.set("Stopping the Multiwfn worker and its active calculation…")
        try:
            if os.name == "nt":
                stopped = subprocess.run(
                    ["taskkill", "/F", "/T", "/PID", str(process.pid)],
                    capture_output=True, text=True, timeout=10, check=False,
                    creationflags=getattr(subprocess, "CREATE_NO_WINDOW", 0),
                )
                if stopped.returncode != 0 and process.poll() is None:
                    process.terminate()
            else:
                os.killpg(process.pid, signal.SIGTERM)
        except (OSError, subprocess.SubprocessError):
            try:
                process.terminate()
            except OSError:
                pass

    def _open_multiwfn_output_dir(self) -> None:
        path = self.multiwfn_last_output_dir or Path(
            self.multiwfn_output_dir_var.get().strip() or self._work_root() / "multiwfn_results"
        ).expanduser()
        path.mkdir(parents=True, exist_ok=True)
        os.startfile(path)
    def _load_vars(self) -> None:
        self.csv_var.set(str(DEFAULT_CSV))
        structure = self.config.get("structure", {})
        qc = self.config.get("quantum_chemistry", {})
        resources = self.config.get("resources", {})
        cluster = self.config.get("cluster", {})
        remote = self.config.get("remote", {})
        work_root = Path(self.config.get("work_root", "runs"))
        if not work_root.is_absolute():
            work_root = (self.config_path.parent / work_root).resolve()
        self.work_root_var.set(str(work_root))
        self.host_var.set(str(remote.get("host") or ""))
        self.user_var.set(str(remote.get("user") or ""))
        self.port_var.set(str(remote.get("port") or ""))
        self.auth_var.set(str(remote.get("auth_method") or "ssh_key"))
        self.ssh_key_var.set(str(remote.get("ssh_key") or ""))
        self.ssh_extra_var.set(" ".join(remote.get("ssh_extra_args", [])) if isinstance(remote.get("ssh_extra_args", []), list) else str(remote.get("ssh_extra_args", "")))
        self.remote_root_var.set(str(remote.get("root") or ""))
        self.bjobs_user_var.set(str(remote.get("bjobs_user") or ""))
        self.password_var.set(str(remote.get("_password") or ""))
        self.save_password_var.set(bool(remote.get("password")))
        self.queue_var.set(str(cluster.get("queue") or ""))
        self.cores_var.set(str(resources.get("cores") or ""))
        self.memory_var.set(str(resources.get("memory") or ""))
        self.span_var.set(str(resources.get("span") or ""))
        self.walltime_var.set(str(resources.get("walltime") or ""))
        self.directives_var.set(", ".join(resources.get("lsf_directives", [])))
        self.modules_var.set(", ".join(cluster.get("modules", [])))
        self.g16_var.set(str(cluster.get("gaussian_command") or "g16"))
        self.formchk_var.set(str(cluster.get("formchk_command") or "formchk"))
        multiwfn = self.config.get("multiwfn", {})
        grid_quality = int(multiwfn.get("grid_quality") or 2)
        self.multiwfn_executable_var.set(str(multiwfn.get("executable") or ""))
        self.multiwfn_workers_var.set(str(multiwfn.get("workers", 4)))
        self.multiwfn_load_order_var.set(
            "先 .out，再 .fchk" if multiwfn.get("load_order") == "out_first"
            else "先 .fchk，再 .out（推荐）"
        )
        self.multiwfn_output_dir_var.set(str(work_root / "multiwfn_results"))
        self.multiwfn_grid_quality_var.set(f"{grid_quality} - " + {1: "低", 2: "中", 3: "高"}.get(grid_quality, "中"))
        self.gaussian_root_var.set(str(cluster.get("gaussian_root") or "/share/apps/Gaussian"))
        self.gaussian_exedir_var.set(str(cluster.get("gaussian_exedir") or "/share/apps/Gaussian/g16"))
        self.gaussian_profile_var.set(str(cluster.get("gaussian_profile") or "/share/apps/Gaussian/g16/bsd/g16.profile"))
        self.scratch_var.set(str(cluster.get("scratch_root") or "/tmp"))
        self.gaussview_var.set(str(cluster.get("gaussview_command") or ""))
        self.opt_method_var.set(str(qc.get("optimization_method") or ""))
        self.opt_basis_var.set(str(qc.get("optimization_basis") or ""))
        self.opt_force_constants_var.set(str(qc.get("optimization_force_constants") or "CalcFC"))
        self.redox_no_calcfc_var.set(bool(qc.get("redox_optimization_no_calcfc", False)))
        self.opt_cartesian_var.set(bool(qc.get("optimization_cartesian", True)))
        self.opt_recalc_var.set("" if qc.get("optimization_recalc") is None else str(qc["optimization_recalc"]))
        self.sp_method_var.set(str(qc.get("single_point_method") or ""))
        self.sp_basis_var.set(str(qc.get("single_point_basis") or ""))
        self.td_method_var.set(str(qc.get("td_method") or qc.get("single_point_method") or ""))
        self.td_basis_var.set(str(qc.get("td_basis") or qc.get("single_point_basis") or ""))
        def stage_setting(stage: str, field: str) -> str:
            key = f"{stage}_{field}"
            if key in qc:
                value = qc.get(key)
            elif stage == "optimization" and field == "dispersion" and str(
                qc.get("optimization_method") or ""
            ).strip().lower() == "b3lyp":
                value = dft_pipeline.OPTIMIZATION_DISPERSION
            else:
                value = qc.get(field)
            return str(value or "")

        self.opt_solvent_model_var.set(stage_setting("optimization", "solvent_model"))
        self.opt_solvent_var.set(stage_setting("optimization", "solvent"))
        self.opt_dispersion_var.set(stage_setting("optimization", "dispersion"))
        self.sp_solvent_model_var.set(stage_setting("single_point", "solvent_model"))
        self.sp_solvent_var.set(stage_setting("single_point", "solvent"))
        self.sp_dispersion_var.set(stage_setting("single_point", "dispersion"))
        self.td_solvent_model_var.set(stage_setting("td", "solvent_model"))
        self.td_solvent_var.set(stage_setting("td", "solvent"))
        self.td_dispersion_var.set(stage_setting("td", "dispersion"))
        # Keep legacy variables populated for callers/configurations that
        # still inspect the old shared controls programmatically.
        self.solvent_model_var.set(str(qc.get("solvent_model") or ""))
        self.solvent_var.set(str(qc.get("solvent") or ""))
        self.dispersion_var.set(str(qc.get("dispersion") or ""))
        self.grid_var.set(str(qc.get("integration_grid") or ""))
        self.cphf_grid_var.set(str(qc.get("cphf_grid") or ""))
        self.td_tda_var.set(str(qc.get("td_approximation") or "").strip().upper() == "TDA")
        self.nstates_var.set(str(qc.get("td_nstates") or 6))
        spin_mode = str(qc.get("td_spin_mode") or "triplet").strip().lower()
        self.td_spin_mode_var.set(spin_mode)
        self.td_spin_combo.set({
            "singlet": "单重态（singlet）", "triplet": "三重态（triplet）", "50-50": "单重态+三重态（50-50）",
        }.get(spin_mode, "三重态（triplet）"))
        self.td_iop_9_40_var.set(str(qc.get("td_iop_9_40", 4)))
        self.config_path_label.configure(text=self._compact_path(self.config_path))
        self.prepare_output_var.set(
            f"当前输入目标目录：{self._work_root()}；批次 ID 可在此页或‘批次工作流’页设置。"
        )

    def _on_td_spin_mode_selected(self, _event=None) -> None:
        selected = self.td_spin_combo.get()
        self.td_spin_mode_var.set({
            "单重态（singlet）": "singlet",
            "三重态（triplet）": "triplet",
            "单重态+三重态（50-50）": "50-50",
        }.get(selected, "triplet"))

    def _collect_config(self) -> dict:
        config = copy.deepcopy(self.config)
        work_root = Path(self.work_root_var.get().strip() or "runs").expanduser()
        if not work_root.is_absolute():
            work_root = self.config_path.parent / work_root
        config["work_root"] = str(work_root.resolve())
        qc = config.setdefault("quantum_chemistry", {})
        for obsolete_key in ("t1_root",):
            qc.pop(obsolete_key, None)
        for key, variable in [
            ("optimization_method", self.opt_method_var), ("optimization_basis", self.opt_basis_var),
            ("single_point_method", self.sp_method_var), ("single_point_basis", self.sp_basis_var),
            ("td_method", self.td_method_var), ("td_basis", self.td_basis_var),
            ("optimization_solvent_model", self.opt_solvent_model_var),
            ("optimization_solvent", self.opt_solvent_var),
            ("optimization_dispersion", self.opt_dispersion_var),
            ("single_point_solvent_model", self.sp_solvent_model_var),
            ("single_point_solvent", self.sp_solvent_var),
            ("single_point_dispersion", self.sp_dispersion_var),
            ("td_solvent_model", self.td_solvent_model_var),
            ("td_solvent", self.td_solvent_var),
            ("td_dispersion", self.td_dispersion_var),
            ("integration_grid", self.grid_var),
            ("cphf_grid", self.cphf_grid_var),
        ]:
            value = variable.get().strip()
            qc[key] = value or None
        # Retain the old shared keys in saved files. They are the fallback for
        # older CLI callers and remain useful as a compact summary setting.
        qc["solvent_model"] = qc.get("single_point_solvent_model") or None
        qc["solvent"] = qc.get("single_point_solvent") or None
        qc["dispersion"] = qc.get("single_point_dispersion") or None
        qc["td_approximation"] = "TDA" if self.td_tda_var.get() else None
        spin_mode = self.td_spin_mode_var.get().strip().lower()
        if spin_mode not in ("singlet", "triplet", "50-50"):
            raise ValueError("TD spin mode must be singlet, triplet, or 50-50.")
        qc["td_spin_mode"] = spin_mode
        try:
            td_iop_exponent = int(self.td_iop_9_40_var.get().strip())
        except ValueError as exc:
            raise ValueError("TD coefficient threshold exponent must be an integer from 1 to 99.") from exc
        if not 1 <= td_iop_exponent <= 99:
            raise ValueError("TD coefficient threshold exponent must be an integer from 1 to 99.")
        qc["td_iop_9_40"] = td_iop_exponent
        force_constants = self.opt_force_constants_var.get().strip().lower()
        if force_constants not in ("calcfc", "calcall"):
            raise ValueError("S0 optimization force constants must be CalcFC or CalcAll.")
        qc["optimization_force_constants"] = "CalcFC" if force_constants == "calcfc" else "CalcAll"
        qc["redox_optimization_no_calcfc"] = bool(self.redox_no_calcfc_var.get())
        qc["optimization_cartesian"] = bool(self.opt_cartesian_var.get())
        qc["optimization_recalc"] = self.opt_recalc_var.get().strip() or None
        try:
            qc["optimization_recalc"] = dft_pipeline.optimization_recalc_steps(config)
        except dft_pipeline.PipelineError as exc:
            raise ValueError(str(exc)) from exc
        try:
            qc["td_nstates"] = int(self.nstates_var.get().strip())
            if qc["td_nstates"] < 1:
                raise ValueError("TD state count must be a positive integer.")
            resources = config.setdefault("resources", {})
            resources["cores"] = int(self.cores_var.get().strip())
        except ValueError as exc:
            raise ValueError("TD state count and core count must be integers.") from exc
        resources = config.setdefault("resources", {})
        resources["memory"] = self.memory_var.get().strip()
        resources["span"] = self.span_var.get().strip()
        resources["walltime"] = self.walltime_var.get().strip()
        resources["lsf_directives"] = [item.strip() for item in self.directives_var.get().split(",") if item.strip()]
        cluster = config.setdefault("cluster", {})
        cluster["queue"] = self.queue_var.get().strip()
        cluster["modules"] = [item.strip() for item in self.modules_var.get().split(",") if item.strip()]
        cluster["gaussian_command"] = self.g16_var.get().strip() or "g16"
        cluster["formchk_command"] = self.formchk_var.get().strip() or "formchk"
        cluster["gaussian_root"] = self.gaussian_root_var.get().strip()
        cluster["gaussian_exedir"] = self.gaussian_exedir_var.get().strip()
        cluster["gaussian_profile"] = self.gaussian_profile_var.get().strip()
        cluster["scratch_root"] = self.scratch_var.get().strip() or "/tmp"
        cluster["gaussview_command"] = self.gaussview_var.get().strip()
        multiwfn = config.setdefault("multiwfn", {})
        multiwfn["run_on_cluster"] = False
        multiwfn.pop("remote_install_dir", None)
        configured_multiwfn = self.multiwfn_executable_var.get().strip()
        if configured_multiwfn:
            multiwfn_path = Path(configured_multiwfn).expanduser()
            if not multiwfn_path.is_absolute():
                multiwfn_path = self.config_path.parent / multiwfn_path
            multiwfn["executable"] = str(multiwfn_path.resolve())
        else:
            multiwfn["executable"] = ""
        try:
            multiwfn["grid_quality"] = int(self.multiwfn_grid_quality_var.get().split("-", 1)[0].strip())
        except ValueError as exc:
            raise ValueError("Multiwfn grid quality must be 1, 2, or 3.") from exc
        if multiwfn["grid_quality"] not in (1, 2, 3):
            raise ValueError("Multiwfn grid quality must be 1, 2, or 3.")
        try:
            multiwfn["workers"] = int(self.multiwfn_workers_var.get().strip())
        except ValueError as exc:
            raise ValueError("Multiwfn parallel workers must be an integer from 1 to 16.") from exc
        if not 1 <= multiwfn["workers"] <= 16:
            raise ValueError("Multiwfn parallel workers must be from 1 to 16.")
        multiwfn["load_order"] = {
            "先 .fchk，再 .out（推荐）": "fchk_first",
            "先 .out，再 .fchk": "out_first",
        }[self.multiwfn_load_order_var.get()]
        multiwfn.setdefault("timeout_seconds", 300)
        remote = config.setdefault("remote", {})
        remote["host"] = self.host_var.get().strip()
        remote["user"] = self.user_var.get().strip()
        try:
            port = self.port_var.get().strip()
            remote["port"] = int(port) if port else None
        except ValueError as exc:
            raise ValueError("SSH port must be an integer.") from exc
        remote["auth_method"] = self.auth_var.get().strip() or "ssh_key"
        remote["ssh_key"] = self.ssh_key_var.get().strip()
        remote["ssh_extra_args"] = self.ssh_extra_var.get().strip()
        remote["root"] = self.remote_root_var.get().strip()
        remote["bjobs_user"] = self.bjobs_user_var.get().strip()
        remote["_password"] = self.password_var.get()
        if self.save_password_var.get() and self.password_var.get():
            try:
                remote["password"] = cluster_access.protect_password(self.password_var.get())
            except (RuntimeError, ValueError) as exc:
                raise ValueError(f"无法加密保存的密码：{exc}") from exc
        else:
            remote.pop("password", None)
        return config

    def _save_config_path(self, path: Path) -> bool:
        try:
            config = self._collect_config()
            disk_config = copy.deepcopy(config)
            disk_config.get("remote", {}).pop("_password", None)
            write_json(path, disk_config)
            self.config_path = path.resolve()
            self.config = config
            self.config_path_label.configure(text=self._compact_path(self.config_path))
            self.status_var.set(f"Saved configuration: {self.config_path}")
            return True
        except (OSError, ValueError) as exc:
            messagebox.showerror('保存配置', str(exc))
            return False

    def save_config(self) -> None:
        self._save_config_path(self.config_path)

    def save_config_as(self) -> None:
        path = filedialog.asksaveasfilename(
            title='保存 DFT 配置',
            initialdir=str(APP_DIR),
            initialfile="config.json",
            defaultextension=".json",
            filetypes=(("JSON files", "*.json"), ('所有文件', "*.*")),
        )
        if path:
            self._save_config_path(Path(path))

    def open_config(self) -> None:
        path = filedialog.askopenfilename(
            title='打开 DFT 配置',
            initialdir=str(APP_DIR),
            filetypes=(("JSON files", "*.json"), ('所有文件', "*.*")),
        )
        if not path:
            return
        self.config_path = Path(path).resolve()
        self.config = self._load_config(self.config_path)
        self._load_vars()
        self.status_var.set('已载入配置：')

    def _effective_config(self, require_auth: bool = False) -> dict:
        config = self._collect_config()
        remote = config.get("remote", {})
        if require_auth and remote.get("auth_method") == "password" and not remote.get("_password"):
            raise ValueError('请输入集群密码，或切换为 SSH 密钥认证。')
        return config

    def _config_for_action(self, require_auth: bool = False) -> dict | None:
        try:
            return self._effective_config(require_auth=require_auth)
        except ValueError as exc:
            messagebox.showerror("配置文件", str(exc))
            return None

    def _choose_csv(self) -> None:
        path = filedialog.askopenfilename(title="选择分子 CSV", initialdir=str(APP_DIR), filetypes=(("CSV 文件", "*.csv"), ("所有文件", "*.*")))
        if path:
            self.csv_var.set(path)

    def _choose_custom_gjf(self) -> None:
        path = filedialog.askopenfilename(
            title="选择自定义 Gaussian 输入文件",
            filetypes=(("Gaussian 输入文件", "*.gjf"), ("所有文件", "*.*")),
        )
        if path:
            self.custom_gjf_var.set(path)
            sidecar = Path(path).with_suffix(".lsf")
            self.custom_lsf_var.set(str(sidecar) if sidecar.is_file() else "")

    def _choose_custom_lsf(self) -> None:
        path = filedialog.askopenfilename(
            title="选择配套 LSF 脚本",
            filetypes=(("LSF 脚本", "*.lsf"), ("所有文件", "*.*")),
        )
        if path:
            self.custom_lsf_var.set(path)

    def _choose_custom_support_files(self) -> None:
        paths = filedialog.askopenfilenames(
            title="选择自定义 Gaussian 作业所需文件",
            filetypes=(("所有文件", "*.*"),),
        )
        if paths:
            self.custom_support_paths = list(paths)
            names = ", ".join(Path(path).name for path in paths)
            self.custom_support_var.set(f"{len(paths)} file(s): {names}")

    def _choose_key(self) -> None:
        path = filedialog.askopenfilename(title="选择 SSH 私钥", filetypes=(("所有文件", "*.*"),))
        if path:
            self.ssh_key_var.set(path)

    def _choose_multiwfn(self) -> None:
        path = filedialog.askopenfilename(
            title="选择本地 Multiwfn 程序",
            filetypes=(("Multiwfn 程序", "Multiwfn.exe"), ("所有文件", "*.*")),
        )
        if path:
            self.multiwfn_executable_var.set(path)

    def _pipeline_command(self, config: dict, command: str, *args: str, config_path: Path | None = None) -> list[str]:
        python = PROJECT_DIR / ".venv" / "Scripts" / "python.exe"
        if not python.exists():
            python = Path(sys.executable)
        return [str(python), str(PIPELINE), "--config", str(config_path or self.config_path), command, *args]

    def _run_pipeline(self, config: dict, command: str, *args: str) -> tuple[int, str]:
        disk_config = copy.deepcopy(config)
        disk_config.get("remote", {}).pop("_password", None)
        disk_config.get("remote", {}).pop("password", None)
        disk_config.pop("_work_root", None)
        env = os.environ.copy()
        env["PYTHONIOENCODING"] = "utf-8"
        password = str(config.get("remote", {}).get("_password") or "")
        if password:
            env["DFT_CLUSTER_PASSWORD"] = password
        else:
            env.pop("DFT_CLUSTER_PASSWORD", None)
        with tempfile.TemporaryDirectory(prefix="dft_config_") as directory:
            runtime_config = Path(directory) / "config.json"
            write_json(runtime_config, disk_config)
            completed = subprocess.run(
                self._pipeline_command(config, command, *args, config_path=runtime_config),
                cwd=str(PROJECT_DIR), env=env, encoding="utf-8", errors="replace",
                capture_output=True, check=False,
                creationflags=subprocess.CREATE_NO_WINDOW if os.name == "nt" else 0,
            )
        return completed.returncode, completed.stdout + ("\n" + completed.stderr if completed.stderr else "")

    def _start_task(self, label: str, worker, on_done=None) -> None:
        if self.busy:
            messagebox.showinfo("任务运行中", "请等待当前操作完成。")
            return
        self.busy = True
        self._set_buttons_state("disabled")
        self.status_var.set(label + "…")
        self._append_log(f"\n=== {label} ===\n")

        def run():
            try:
                result = worker()
                self.messages.put(("done", label, result, None, on_done))
            except Exception as exc:
                self.messages.put(("done", label, None, exc, on_done))

        threading.Thread(target=run, daemon=True).start()

    def _drain_messages(self) -> None:
        try:
            while True:
                message = self.messages.get_nowait()
                if message[0] == "results_download_progress":
                    self._update_results_download_progress(*message[1:])
                    continue
                if message[0] == "batch_progress":
                    _, batch_id, rows, status_text, log_line = message
                    self.batch_status_var.set(status_text)
                    self._populate_batch_jobs(rows)
                    if log_line:
                        self._append_log(log_line + "\n")
                    continue
                kind, label, result, error, callback = message
                was_batch_monitoring = self.batch_monitoring
                self.busy = False
                self.batch_monitoring = False
                if label == '下载所选文件到分子目录':
                    self._finish_results_download(error is None and result is not None and result[0] == 0)
                self._set_buttons_state("normal")
                if error:
                    if label == "Generate Gaussian inputs":
                        self._preview_after_prepare = None
                    self.status_var.set(f"{label} failed")
                    if was_batch_monitoring:
                        self.batch_status_var.set(f"批次任务失败：{error}")
                    self._append_log(f"ERROR: {error}\n")
                    messagebox.showerror(label, str(error))
                else:
                    code, output = result
                    self._append_log(output or "(no output)\n")
                    self.status_var.set(f"{label} completed" if code == 0 else f"{label} failed (exit {code})")
                    if callback:
                        callback(code, output)
                    preview_request = getattr(self, "_preview_after_prepare", None)
                    if label == "Generate Gaussian inputs" and code == 0 and preview_request:
                        self._preview_after_prepare = None
                        self._open_structure_preview(*preview_request)
                    elif label == "Generate Gaussian inputs" and code != 0:
                        self._preview_after_prepare = None
                    if code != 0 and code != 130:
                        messagebox.showerror(label, output.strip() or f"Command exited with code {code}")
        except queue.Empty:
            pass
        self._after_id = self.root.after(100, self._drain_messages)

    def _update_results_download_progress(
        self, transferred: int, total_bytes: int, filename: str, file_index: int, file_count: int,
    ) -> None:
        if total_bytes > 0:
            bar = self.results_download_progressbar
            if str(bar.cget("mode")) != "determinate":
                bar.stop()
                bar.configure(mode="determinate")
            percent = min(100.0, max(0.0, transferred * 100.0 / total_bytes))
            bar.configure(maximum=100, value=percent)
            self.results_download_progress_var.set(
                f"Downloading {filename} ({file_index}/{file_count}): "
                f"{transferred / 1048576:.1f}/{total_bytes / 1048576:.1f} MB ({percent:.0f}%)"
            )
        else:
            bar = self.results_download_progressbar
            if str(bar.cget("mode")) != "indeterminate":
                bar.configure(mode="indeterminate", value=0)
                bar.start(12)
            self.results_download_progress_var.set(f"Downloading {filename} ({file_index}/{file_count})...")

    def _finish_results_download(self, succeeded: bool) -> None:
        bar = getattr(self, "results_download_progressbar", None)
        if bar is None:
            return
        bar.stop()
        bar.configure(mode="determinate", maximum=100, value=100 if succeeded else 0)
        self.results_download_progress_var.set('下载完成。' if succeeded else '下载已停止或失败。')

    def _handle_root_destroy(self, event) -> None:
        if event.widget is not self.root:
            return
        after_id = getattr(self, "_after_id", None)
        if after_id is not None:
            try:
                self.root.after_cancel(after_id)
            except Exception:
                pass
            self._after_id = None

    def _set_buttons_state(self, state: str) -> None:
        buttons = (
            "prepare_button", "prepare_preview_button", "submit_button", "integrated_submit_button", "collect_button", "test_button",
            "custom_submit_button", "batch_start_button", "batch_refresh_button", "batch_summary_button", "batch_delete_button",
            "job_batch_refresh_button",
            "results_remote_scan_button", "results_download_button", "results_open_button",
            "results_gaussview_button", "results_summary_button", "results_folder_button",
            "results_brief_button",
            "multiwfn_add_out_button", "multiwfn_add_fchk_button", "multiwfn_clear_button",
            "multiwfn_remove_button",
            "multiwfn_analyze_selected_button", "multiwfn_analyze_all_button", "multiwfn_open_output_button",
            "multiwfn_show_progress_button",
        )
        buttons = (*buttons, "integrated_submit_button", *(f"submit_{stage}_button" for stage in dft_pipeline.FREE_ENERGY_STAGES))
        for name in buttons:
            button = getattr(self, name, None)
            if button is not None:
                button.configure(state=state)
        stop_button = getattr(self, "batch_stop_button", None)
        if stop_button is not None:
            stop_button.configure(state="normal" if self.batch_monitoring else "disabled")
        multiwfn_running = getattr(self, "multiwfn_job", None) is not None
        for name in ("multiwfn_analyze_selected_button", "multiwfn_analyze_all_button"):
            button = getattr(self, name, None)
            if button is not None:
                button.configure(state="disabled" if multiwfn_running or state == "disabled" else "normal")
        cancel_multiwfn = getattr(self, "multiwfn_cancel_button", None)
        if cancel_multiwfn is not None:
            cancel_multiwfn.configure(state="normal" if multiwfn_running else "disabled")
        window_cancel = getattr(self, "multiwfn_window_cancel_button", None)
        if window_cancel is not None:
            window_cancel.configure(state="normal" if multiwfn_running else "disabled")

    def _batch_cli_args(self, batch_id: str) -> list[str]:
        return ["--batch-id", batch_id]

    def _batch_id(self, *, create: bool, force_new: bool = False) -> str | None:
        value = self.batch_id_var.get().strip()
        if create and (force_new or not value):
            while True:
                value = "batch_" + datetime.now().strftime("%Y%m%d_%H%M%S") + "_" + uuid.uuid4().hex[:6]
                if not (self._work_root() / "batches" / value).exists():
                    break
            self.batch_id_var.set(value)
        if not value:
            messagebox.showerror('批次工作流', '请输入要继续的批次 ID。')
            return None
        if not re.fullmatch(r"[A-Za-z0-9](?:[A-Za-z0-9_.-]{0,98}[A-Za-z0-9])?", value):
            messagebox.showerror(
                '批次工作流', '批次 ID 只能包含字母、数字、点、下划线和连字符。'
            )
            return None
        return value

    def start_batch_workflow(self) -> None:
        config = self._config_for_action(require_auth=True)
        if config is None:
            return
        remote = config.get("remote", {})
        if not remote.get("host") or not remote.get("root"):
            messagebox.showerror('批次工作流', '请先设置集群主机和远程工作目录。')
            self.notebook.select(self.cluster_tab)
            return
        batch_id = self._batch_id(create=True)
        if batch_id is None:
            return
        batch_root = self._work_root() / "batches" / batch_id
        prepared_state = batch_root / ".pipeline_state.json"
        submit_first = not prepared_state.is_file()
        csv_path = Path(self.csv_var.get()).expanduser()
        if submit_first and not csv_path.is_file():
            messagebox.showerror("批次工作流", f"当前批次尚未生成输入，且找不到分子 CSV 文件：\n{csv_path}")
            return
        ids = self.ids_var.get().replace(",", " ").split()
        self._launch_free_energy_monitor(
            config, batch_id, csv_path if submit_first else None, ids, 0, 0, submit_first=submit_first
        )

    def submit_integrated_workflow(self) -> None:
        config = self._config_for_action(require_auth=True)
        if config is None:
            return
        batch_id = self.batch_id_var.get().strip()
        if not batch_id or not (self._work_root() / "batches" / batch_id / ".pipeline_state.json").is_file():
            messagebox.showerror("一体化计算", "请先生成并选择已准备好的计算批次。")
            return
        ids = self.ids_var.get().replace(",", " ").split()
        if not messagebox.askyesno(
            "提交一体化计算", "每个所选分子将作为一个 LSF 作业，在单个 Gaussian 输入中顺序执行全部阶段。继续吗？"
        ):
            return
        args = ["--batch-id", batch_id]
        if ids:
            args.extend(["--ids", *ids])
        self._start_task(
            "提交一体化 Gaussian 作业",
            lambda: self._run_pipeline(config, "submit-integrated", *args),
            lambda code, output: (self._append_log(output + "\n"), self.refresh_jobs()) if code == 0 else None,
        )

    def resume_batch_workflow(self) -> None:
        config = self._config_for_action()
        if config is None:
            return
        batch_id = self._batch_id(create=False)
        if batch_id is None:
            return
        batch_root = self._work_root() / "batches" / batch_id
        if not (batch_root / ".pipeline_state.json").is_file():
            messagebox.showerror('批次工作流', '找不到批次的本地状态：')
            return
        snapshot = batch_root / "batch_config.json"
        saved_selection: list[str] = []
        if snapshot.is_file():
            try:
                saved = load_json(snapshot)
            except (OSError, json.JSONDecodeError) as exc:
                messagebox.showerror('批次工作流', f"无法读取已保存的批次设置：\n{exc}")
                return
            saved.setdefault("remote", {})["_password"] = config.get("remote", {}).get("_password", "")
            saved_selection = [str(value) for value in saved.get("batch_selected_ids", [])]
            config = saved
        remote = config.get("remote", {})
        if not remote.get("host") or not remote.get("root"):
            messagebox.showerror('批次工作流', '请先设置集群主机和远程工作目录。')
            return
        if remote.get("auth_method") == "password" and not remote.get("_password"):
            messagebox.showerror('批次工作流', '请输入集群密码以继续此批次。')
            return
        selected_now = self.ids_var.get().replace(",", " ").split()
        ids = selected_now or saved_selection
        self._launch_free_energy_monitor(config, batch_id, None, ids, 0, 0, submit_first=False)

    def _launch_free_energy_monitor(
        self, config: dict, batch_id: str, csv_path: Path | None, ids: list[str],
        poll_seconds: int, timeout_hours: float, *, submit_first: bool,
    ) -> None:
        """Prepare and submit the LSF dependency graph; never poll from this action."""
        if self.busy:
            messagebox.showinfo("任务运行中", "请等待当前操作完成。")
            return
        batch_root = Path(config["work_root"]) / "batches" / batch_id
        self.batch_status_var.set(f"批次 {batch_id} 正在准备 LSF 条件作业。")

        def submit_worker():
            batch_root.mkdir(parents=True, exist_ok=True)
            if submit_first:
                if csv_path is None:
                    return 2, "未指定分子 CSV。\n"
                snapshot = copy.deepcopy(config)
                snapshot.get("remote", {}).pop("_password", None)
                snapshot.get("remote", {}).pop("password", None)
                snapshot.pop("_work_root", None)
                snapshot["batch_input_csv"] = str(csv_path.resolve())
                snapshot["batch_selected_ids"] = ids
                write_json(batch_root / "batch_config.json", snapshot)
                prepare_args = ["--csv", str(csv_path), "--batch-id", batch_id]
                if ids:
                    prepare_args.extend(["--ids", *ids])
                code, output = self._run_pipeline(config, "prepare", *prepare_args)
                if code:
                    return code, output
            workflow_args = ["--batch-id", batch_id]
            if ids:
                workflow_args.extend(["--ids", *ids])
            return self._run_pipeline(config, "submit-workflow", *workflow_args)

        def submitted(code: int, output: str) -> None:
            self.batch_monitoring = False
            self.batch_status_var.set(
                f"批次 {batch_id} 的 LSF 作业已提交；后续阶段由 LSF 条件依赖启动。"
                if code == 0 else f"批次 {batch_id} 提交失败（退出码 {code}）。"
            )
            self._append_log(output + "\n")
            self._refresh_batch_summary(batch_id)
            self._refresh_results()
            self._refresh_batch_ids()

        self._start_task("准备并提交三态自由能 LSF 工作流", submit_worker, submitted)
        return

        """Legacy monitor implementation retained for old batch recovery."""
        self.batch_stop_event.clear()
        self.batch_monitoring = True
        batch_root = Path(config["work_root"]) / "batches" / batch_id
        self.batch_status_var.set(f"批次 {batch_id} 正在启动自由能路线。")

        def worker():
            transcript: list[str] = []
            batch_root.mkdir(parents=True, exist_ok=True)
            if submit_first:
                snapshot = copy.deepcopy(config)
                snapshot.get("remote", {}).pop("_password", None)
                snapshot.get("remote", {}).pop("password", None)
                snapshot.pop("_work_root", None)
                snapshot["batch_input_csv"] = str(csv_path.resolve()) if csv_path else ""
                snapshot["batch_selected_ids"] = ids
                write_json(batch_root / "batch_config.json", snapshot)

            def record(output: str) -> None:
                transcript.append(output)
                if len(transcript) > 60:
                    del transcript[:-60]
                with (batch_root / "workflow.log").open("a", encoding="utf-8") as handle:
                    handle.write(f"\n[{datetime.now().isoformat(timespec='seconds')}] {output}\n")

            def run_step(command: str, *args: str) -> tuple[int, str]:
                code, output = self._run_pipeline(config, command, *args)
                if command != "status" or code:
                    record(f"\n$ {command} {' '.join(args)}\n{output}")
                return code, output

            batch_args = ["--batch-id", batch_id]
            if submit_first:
                if csv_path is None:
                    return 2, "未指定分子 CSV。\n"
                self.messages.put(("batch_progress", batch_id, [], "正在生成 3D 结构和自由能路线输入。", "准备输入"))
                prepare_args = ["--csv", str(csv_path), *batch_args]
                if ids:
                    prepare_args.extend(["--ids", *ids])
                code, output = run_step("prepare", *prepare_args)
                if code:
                    return code, "".join(transcript)
                try:
                    prepared_state = load_json(batch_root / ".pipeline_state.json")
                except (OSError, json.JSONDecodeError):
                    prepared_state = {}
                selected_ids = ids or sorted(prepared_state.get("molecules", {}))
            else:
                try:
                    saved = load_json(batch_root / ".pipeline_state.json")
                except (OSError, json.JSONDecodeError):
                    saved = {}
                selected_ids = ids or sorted(saved.get("molecules", {}))
                csv_value = str(config.get("batch_input_csv") or "").strip()
                saved_csv = Path(csv_value) if csv_value else None
                if saved_csv and saved_csv.is_file():
                    prepare_args = ["--csv", str(saved_csv), *batch_args]
                    if ids:
                        prepare_args.extend(["--ids", *ids])
                    code, output = run_step("prepare", *prepare_args)
                    if code:
                        return code, "".join(transcript)
                missing = [molecule for molecule in selected_ids if any(
                    not (batch_root / molecule / f"{stage}.gjf").is_file()
                    or not (batch_root / molecule / f"{stage}.lsf").is_file()
                    for stage in dft_pipeline.FREE_ENERGY_STAGES
                )]
                if missing:
                    return 2, "缺少自由能路线输入文件：" + ", ".join(missing)
            if not selected_ids:
                return 2, "批次中没有已准备的分子。\n"

            def submit_missing(stage: str, molecules: list[str]) -> tuple[int, str]:
                if not molecules:
                    return 0, ""
                args = ["--stage", stage, *batch_args, "--ids", *molecules]
                return run_step("submit", *args)

            for stage in ("s0_opt", "ox_opt", "red_opt"):
                try:
                    saved = load_json(batch_root / ".pipeline_state.json")
                except (OSError, json.JSONDecodeError):
                    saved = {}
                missing_jobs = [molecule for molecule in selected_ids
                                if not saved.get("jobs", {}).get(molecule, {}).get(stage, {}).get("job_id")]
                code, output = submit_missing(stage, missing_jobs)
                if code:
                    return code, "".join(transcript) + output

            dependencies = {"s0_sp": "s0_opt", "ox_sp": "ox_opt", "red_sp": "red_opt", "td": "s0_sp"}
            terminal = {"DONE", "EXIT", "ZOMBI", "STATUS_UNKNOWN"}
            previous: dict[tuple[str, str], str] = {}
            started = time.monotonic()
            timeout_seconds = timeout_hours * 3600 if timeout_hours else 0
            expected = {(molecule, stage) for molecule in selected_ids for stage in dft_pipeline.FREE_ENERGY_STAGES}
            while True:
                if self.batch_stop_event.is_set():
                    return 130, "本地监测已停止，集群作业仍继续运行。\n"
                if timeout_seconds and time.monotonic() - started >= timeout_seconds:
                    return 124, "批次监测超时，可稍后继续。\n"
                code, output = run_step("status", *batch_args, "--stage", "all", "--json")
                if code:
                    return code, "".join(transcript) + "状态查询失败，已停止监测；不会自动重连。\n"
                status_line = next((line.strip() for line in output.splitlines() if line.lstrip().startswith("[")), output.strip())
                try:
                    rows = json.loads(status_line)
                except json.JSONDecodeError as exc:
                    return 2, "无法解析批次状态：" + str(exc)
                statuses = {(row["molecule_id"], row["stage"]): row["status"] for row in rows}
                changed = [f"{molecule}/{stage}: {previous.get((molecule, stage), '新建')} → {value}"
                           for (molecule, stage), value in statuses.items()
                           if previous.get((molecule, stage)) != value]
                previous = statuses
                elapsed = int(time.monotonic() - started)
                status_text = "；".join(
                    f"{label} {sum(value == label for value in statuses.values())}"
                    for label in sorted(set(statuses.values()))
                ) + f"；监测 {elapsed // 60} 分钟"
                self.messages.put(("batch_progress", batch_id, rows, status_text, "；".join(changed)))
                if changed:
                    record("; ".join(changed))

                code, output = run_step("collect", "--stage", "all", *batch_args, "--finished-only", "--only-new")
                if code:
                    return code, "".join(transcript) + output
                try:
                    saved = load_json(batch_root / ".pipeline_state.json")
                except (OSError, json.JSONDecodeError):
                    saved = {}
                for stage, parent_stage in dependencies.items():
                    ready = [molecule for molecule in selected_ids
                             if statuses.get((molecule, parent_stage)) == "DONE"
                             and not saved.get("jobs", {}).get(molecule, {}).get(stage, {}).get("job_id")]
                    code, output = submit_missing(stage, ready)
                    if code:
                        return code, "".join(transcript) + output
                    if ready:
                        try:
                            saved = load_json(batch_root / ".pipeline_state.json")
                        except (OSError, json.JSONDecodeError):
                            saved = {}

                code, output = run_step("summarize", *batch_args)
                if code:
                    return code, "".join(transcript) + output
                submitted = {(molecule, stage) for molecule in selected_ids
                             for stage, info in saved.get("jobs", {}).get(molecule, {}).items() if info.get("job_id")}
                all_terminal = expected.issubset(submitted) and all(statuses.get(key) in terminal for key in expected)
                failed = {"EXIT", "ZOMBI", "STATUS_UNKNOWN"}
                def blocked_by_failed_ancestor(molecule: str, stage: str) -> bool:
                    while stage in dependencies:
                        stage = dependencies[stage]
                        if statuses.get((molecule, stage)) in failed:
                            return True
                    return False

                resolved_despite_failures = all(
                    (key in statuses and statuses[key] in terminal)
                    or (key not in statuses and blocked_by_failed_ancestor(*key))
                    for key in expected
                ) and all(value in terminal for value in statuses.values())
                if all_terminal or resolved_despite_failures:
                    failures = sum(statuses.get(key) != "DONE" for key in expected if key in statuses)
                    record(f"自由能路线监测结束；失败或状态未知作业 {failures} 个。")
                    return 0, "".join(transcript) + f"\n自由能路线已到达可判定状态；失败或状态未知作业 {failures} 个。\n"
                for _ in range(poll_seconds):
                    if self.batch_stop_event.wait(1):
                        return 130, "本地监测已停止，集群作业仍继续运行。\n"

        def finished(code: int, output: str):
            if code == 0:
                self.batch_status_var.set(f"批次 {batch_id} 的自由能路线已完成或停止在失败阶段；请检查汇总状态。")
            elif code == 130:
                self.batch_status_var.set(f"批次 {batch_id} 已停止本地监测，集群作业仍在运行。")
            elif code == 124:
                self.batch_status_var.set(f"批次 {batch_id} 监测超时，可继续批次。")
            else:
                self.batch_status_var.set(f"批次 {batch_id} 监测失败（退出码 {code}），可检查日志后继续。")
            self._refresh_batch_summary(batch_id)
            self._refresh_results()
            self._refresh_batch_ids()
            self.refresh_jobs()

        label = "启动并监测三态自由能路线" if submit_first else "继续自由能路线监测与提交"
        self._start_task(label, worker, finished)

    def _launch_batch_monitor(
        self, config: dict, batch_id: str, csv_path: Path | None, ids: list[str],
        poll_seconds: int, timeout_hours: float, *, submit_first: bool,
    ) -> None:
        if self.busy:
            messagebox.showinfo('任务运行中', '请等待当前操作完成。')
            return
        self.batch_stop_event.clear()
        self.batch_monitoring = True
        self.batch_status_var.set(f"批次 {batch_id} 正在启动。")
        batch_root = Path(config["work_root"]) / "batches" / batch_id

        def worker():
            transcript: list[str] = []
            batch_root.mkdir(parents=True, exist_ok=True)
            if submit_first:
                snapshot = copy.deepcopy(config)
                snapshot.get("remote", {}).pop("_password", None)
                snapshot.get("remote", {}).pop("password", None)
                snapshot.pop("_work_root", None)
                snapshot["batch_input_csv"] = str(csv_path.resolve()) if csv_path else ""
                snapshot["batch_selected_ids"] = ids
                write_json(batch_root / "batch_config.json", snapshot)

            def record(output: str) -> None:
                # Keep polling JSON out of the log: only state changes need recording.
                transcript.append(output)
                if len(transcript) > 40:
                    del transcript[:-40]
                with (batch_root / "workflow.log").open("a", encoding="utf-8") as handle:
                    handle.write(f"\n[{datetime.now().isoformat(timespec='seconds')}] {output}\n")

            def run_step(command: str, *args: str) -> tuple[int, str]:
                code, output = self._run_pipeline(config, command, *args)
                if command != "status" or code:
                    record(f"\n$ {command} {' '.join(args)}\n{output}")
                return code, output

            batch_args = self._batch_cli_args(batch_id)
            if submit_first:
                assert csv_path is not None
                self.messages.put(("batch_progress", batch_id, [], f"批次 {batch_id}：正在生成 3D 结构与 Gaussian 输入。", "Preparing Gaussian inputs"))
                prepare_args = ["--csv", str(csv_path), *batch_args]
                if ids:
                    prepare_args.extend(["--ids", *ids])
                code, output = run_step("prepare", *prepare_args)
                if code != 0:
                    return code, "".join(transcript)
                if self.batch_stop_event.is_set():
                    return 130, "".join(transcript) + "\nStopped after preparing inputs.\n"
                submit_args = ["--stage", "s0", *batch_args]
                if ids:
                    submit_args.extend(["--ids", *ids])
                self.messages.put(("batch_progress", batch_id, [], f"批次 {batch_id}：输入已生成，正在上传并提交 LSF 作业。", "Submitting LSF jobs"))
                code, output = run_step("submit", *submit_args)
                if code != 0:
                    return code, "".join(transcript)
            else:
                csv_value = str(config.get("batch_input_csv") or "").strip()
                csv_path_saved = Path(csv_value) if csv_value else None
                if csv_path_saved and csv_path_saved.is_file():
                    prepare_args = ["--csv", str(csv_path_saved), *batch_args]
                    if ids:
                        prepare_args.extend(["--ids", *ids])
                    code, output = run_step("prepare", *prepare_args)
                    if code != 0:
                        return code, "".join(transcript)
                else:
                    state = load_json(batch_root / ".pipeline_state.json")
                    selected_ids = ids or sorted(state.get("molecules", {}))
                    missing = [
                        molecule for molecule in selected_ids
                        if molecule not in state.get("molecules", {})
                        or not (batch_root / molecule / "s0.gjf").is_file()
                        or not (batch_root / molecule / "s0.lsf").is_file()
                    ]
                    if missing:
                        return 2, "The original molecule CSV is unavailable and inputs are missing for: " + ", ".join(missing)
                submit_args = ["--stage", "s0", *batch_args]
                if ids:
                    submit_args.extend(["--ids", *ids])
                code, output = run_step("submit", *submit_args)
                if code != 0:
                    return code, "".join(transcript)

            timeout_seconds = timeout_hours * 3600 if timeout_hours else 0
            started_at = time.monotonic()
            previous_statuses: dict[str, str] = {}
            collected_statuses: dict[str, str] = {}
            try:
                saved_state = load_json(batch_root / ".pipeline_state.json")
                for molecule_id, stages in saved_state.get("jobs", {}).items():
                    job = stages.get("s0", {})
                    if job.get("collected_at") and job.get("collected_job_id") == job.get("job_id"):
                        collected_statuses[molecule_id] = job.get("last_status", "")
            except (OSError, json.JSONDecodeError):
                pass
            while True:
                if self.batch_stop_event.is_set():
                    return 130, "".join(transcript) + "\nMonitoring stopped by user; submitted cluster jobs were left running.\n"
                if timeout_seconds and time.monotonic() - started_at >= timeout_seconds:
                    return 124, "".join(transcript) + "\nMonitoring timed out; resume this batch later to continue.\n"
                code, output = run_step("status", *batch_args, "--stage", "s0", "--json")
                if code != 0:
                    return code, "".join(transcript) + "\n状态查询失败，已停止监测，不自动重连；检查连接后手动恢复。集群作业继续运行。\n"
                status_line = next(
                    (line.strip() for line in output.splitlines() if line.lstrip().startswith("[")),
                    output.strip(),
                )
                try:
                    rows = json.loads(status_line)
                except json.JSONDecodeError as exc:
                    return 2, "".join(transcript) + f"\n无法解析作业状态响应：{exc}\n"
                if not rows:
                    return 2, "".join(transcript) + "\n该批次没有已提交的作业。\n"
                statuses = {row["molecule_id"]: row["status"] for row in rows}
                changed = [f"{molecule}: {previous_statuses.get(molecule, 'new')} → {status}"
                           for molecule, status in statuses.items()
                           if previous_statuses.get(molecule) != status]
                elapsed = int(time.monotonic() - started_at)
                status_text = f"批次 {batch_id}：" + "，".join(
                    f"{label} {sum(value == label for value in statuses.values())}"
                    for label in sorted(set(statuses.values()))
                ) + f"；已监测 {elapsed // 60} 分钟。"
                self.messages.put(("batch_progress", batch_id, rows, status_text, "；".join(changed)))
                if changed:
                    record("; ".join(changed))
                previous_statuses = statuses
                terminal = {"DONE", "EXIT", "ZOMBI"}
                all_terminal = all(status in terminal for status in statuses.values())
                newly_terminal = any(
                    status in terminal and collected_statuses.get(molecule) != status
                    for molecule, status in statuses.items()
                )
                if newly_terminal or all_terminal:
                    collect_code, _ = run_step(
                        "collect", "--stage", "s0", *batch_args, "--finished-only", "--only-new"
                    )
                    summary_code, _ = run_step("summarize", *batch_args)
                    if collect_code or summary_code:
                        return collect_code or summary_code, "".join(transcript)
                    collected_statuses.update({
                        molecule: status for molecule, status in statuses.items() if status in terminal
                    })
                    if all_terminal:
                        failures = sum(value != "DONE" for value in statuses.values())
                        return 0, "".join(transcript) + f"\n批次结果已回收；有 {failures} 个集群作业失败，请检查 CSV 中的计算状态。\n"
                for _ in range(poll_seconds):
                    if self.batch_stop_event.wait(1):
                        return 130, "".join(transcript) + "\nMonitoring stopped by user; submitted cluster jobs were left running.\n"

        label = "Run and monitor Gaussian batch" if submit_first else "Resume batch monitoring and collection"

        def finished(code: int, output: str):
            if code == 0:
                status_text = f"批次 {batch_id} 已完成结果回收和汇总。"
                try:
                    with (batch_root / "results_merged.csv").open(encoding="utf-8-sig", newline="") as handle:
                        results = list(csv.DictReader(handle))
                    complete = sum(row.get("calculation_status", "").startswith("complete") for row in results)
                    failed = sum(row.get("calculation_status") == "failed" for row in results)
                    status_text += f" 计算完成 {complete}，失败 {failed}，未完成 {len(results) - complete - failed}。"
                except OSError:
                    pass
            elif code == 130:
                status_text = f"批次 {batch_id} 已停止本地监测；集群任务仍在运行，可继续恢复。"
            elif code == 124:
                status_text = f"批次 {batch_id} 监测超时；可继续恢复。"
            else:
                status_text = f"批次 {batch_id} 监测失败（退出码 {code}）；可检查日志后继续恢复。"
            self.batch_status_var.set(status_text)
            self._refresh_batch_summary(batch_id)
            self._refresh_results()
            self._refresh_batch_ids()

        self._start_task(label, worker, finished)

    def _refresh_batch_ids(self) -> None:
        root = self._work_root() / "batches"
        values = sorted((path.parent.name for path in root.glob("*/.pipeline_state.json")), reverse=True)
        combo = getattr(self, "job_batch_combo", None)
        if combo is not None:
            combo.configure(values=values)
        self._refresh_result_batch_options()

    def _refresh_result_batch_options(self) -> None:
        listing = getattr(self, "results_batch_listbox", None)
        if listing is None:
            return
        selected = {listing.get(index) for index in listing.curselection()}
        root = self._work_root() / "batches"
        values = sorted((path.parent.name for path in root.glob("*/.pipeline_state.json")), reverse=True)
        listing.delete(0, END)
        for index, batch_id in enumerate(values):
            listing.insert(END, batch_id)
            if batch_id in selected:
                listing.selection_set(index)

    def refresh_job_batches(self) -> None:
        """Render persisted batch/job states without contacting the cluster."""
        tree = getattr(self, "job_batches_tree", None)
        if tree is None:
            return
        selected = set(tree.selection())
        for item in tree.get_children():
            tree.delete(item)
        batch_root = self._work_root() / "batches"
        for state_path in sorted(batch_root.glob("*/.pipeline_state.json"), reverse=True):
            batch_id = state_path.parent.name
            try:
                state = load_json(state_path)
            except (OSError, json.JSONDecodeError):
                continue
            jobs = [
                (stage, job)
                for stages in state.get("jobs", {}).values()
                for stage, job in stages.items()
                if stage != "workflow" and (
                    job.get("job_id") or (stage in dft_pipeline.FREE_ENERGY_STAGES and job.get("parent_job_id"))
                )
            ]
            counts: dict[str, int] = {}
            for _, job in jobs:
                status = str(job.get("last_status") or "UNKNOWN")
                counts[status] = counts.get(status, 0) + 1
            status_summary = ", ".join(f"{name} {count}" for name, count in sorted(counts.items())) or "无已提交作业"
            updated_values = [str(job.get("last_status_at") or "") for _, job in jobs]
            updated = max(updated_values, default="")
            task_ids = sorted({
                str(job.get("task_id") or job.get("job_id"))
                for stages in state.get("jobs", {}).values()
                if (job := stages.get("workflow", {})).get("job_id")
            })
            tree.insert(
                "", "end", iid=batch_id,
                values=(batch_id, ", ".join(task_ids), len(state.get("molecules", {})), len(jobs), status_summary, updated),
            )
        for item in selected:
            if tree.exists(item):
                tree.selection_add(item)
        self._show_selected_job_batch()

    def _show_selected_job_batch(self, _event=None) -> None:
        tree = getattr(self, "jobs_tree", None)
        batch_tree = getattr(self, "job_batches_tree", None)
        if tree is None or batch_tree is None:
            return
        for item in tree.get_children():
            tree.delete(item)
        batch_ids = set(batch_tree.selection())
        if len(batch_ids) == 1:
            selected_batch = next(iter(batch_ids))
            self.batch_id_var.set(selected_batch)
        elif not batch_ids and self.batch_id_var.get().strip():
            batch_ids = {self.batch_id_var.get().strip()}
        for batch_id in sorted(batch_ids):
            state_path = self._work_root() / "batches" / batch_id / ".pipeline_state.json"
            try:
                state = load_json(state_path)
            except (OSError, json.JSONDecodeError):
                continue
            rows = []
            for molecule_id, stages in sorted(state.get("jobs", {}).items()):
                for stage, job in sorted(stages.items()):
                    if stage == "workflow":
                        continue
                    job_id = str(job.get("job_id") or "")
                    if not job_id and not (
                        stage in dft_pipeline.FREE_ENERGY_STAGES and job.get("parent_job_id")
                    ):
                        continue
                    rows.append({
                        "molecule_id": molecule_id, "stage": stage, "job_id": job_id,
                        "status": job.get("last_status", "UNKNOWN"),
                        "last_status_at": job.get("last_status_at", ""),
                    })
            self._populate_batch_jobs(rows, batch_id=batch_id)
            self.batch_status_var.set(self._batch_status_text(batch_id, state))

    def refresh_selected_job_batches(self) -> None:
        batch_tree = getattr(self, "job_batches_tree", None)
        batch_ids = list(batch_tree.selection()) if batch_tree is not None else []
        if not batch_ids:
            messagebox.showinfo("批次状态", "请先选择一个或多个批次。")
            return
        config = self._config_for_action(require_auth=True)
        if config is None:
            return
        work_root = self._work_root()

        def worker():
            reports = []
            with cluster_access.connection_scope(config):
                for batch_id in batch_ids:
                    state_path = work_root / "batches" / batch_id / ".pipeline_state.json"
                    rows = dft_pipeline.query_job_statuses(config, state_path)
                    counts: dict[str, int] = {}
                    for row in rows:
                        status = str(row.get("status") or "UNKNOWN")
                        counts[status] = counts.get(status, 0) + 1
                    status_text = "、".join(f"{name} {count}" for name, count in sorted(counts.items())) or "没有作业记录"
                    reports.append(f"{batch_id}：{status_text}")
            output = "\n".join(reports)
            if any("SUBMISSION_STATUS_UNKNOWN" in report or "REMOTE_RECORD_MISSING" in report for report in reports):
                output += "\n远端阶段记录缺失时，本地任务 ID 无法证明阶段是否已提交；请检查该批次远端目录中的 workflow_jobs_<任务ID>.tsv。旧批次没有该文件时，需依据远端 LSF 作业名确认任务，不能把控制作业 DONE 当作计算完成。"
            return 0, output

        def completed(code: int, output: str) -> None:
            self.refresh_job_batches()
            self.batch_status_var.set(
                output if code == 0 else "远端状态刷新失败；界面保留上次缓存状态。\n" + output.strip()
            )

        self._start_task(
            '刷新所选批次状态',
            worker,
            completed,
        )

    def _on_batch_selected(self, _event=None) -> None:
        self.refresh_batch_state()

    def refresh_batch_state(self) -> None:
        """Select and summarize one locally recorded batch without cluster access."""
        batch_id = self.batch_id_var.get().strip()
        if not batch_id:
            self.batch_status_var.set("选择或输入批次 ID 后，可查看已记录的本地作业状态。")
            self._show_selected_job_batch()
            return
        if not re.fullmatch(r"[A-Za-z0-9](?:[A-Za-z0-9_.-]{0,98}[A-Za-z0-9])?", batch_id):
            self.batch_status_var.set("批次 ID 只能包含字母、数字、点、下划线和连字符。")
            self._show_selected_job_batch()
            return
        state_path = self._work_root() / "batches" / batch_id / ".pipeline_state.json"
        try:
            state = load_json(state_path)
        except (OSError, json.JSONDecodeError):
            self.batch_status_var.set(f"批次 {batch_id}：没有本地作业状态；可运行新批次或检查目录。")
            self._show_selected_job_batch()
            return
        tree = getattr(self, "job_batches_tree", None)
        if tree is not None and tree.exists(batch_id):
            tree.selection_set(batch_id)
            tree.focus(batch_id)
        self.batch_status_var.set(self._batch_status_text(batch_id, state))
        self._show_selected_job_batch()

    def _batch_status_text(self, batch_id: str, state: dict) -> str:
        jobs = [
            job for stages in state.get("jobs", {}).values()
            for stage, job in stages.items()
            if stage != "workflow" and (
                job.get("job_id") or (stage in dft_pipeline.FREE_ENERGY_STAGES and job.get("parent_job_id"))
            )
        ]
        counts: dict[str, int] = {}
        for job in jobs:
            status = str(job.get("last_status") or "UNKNOWN")
            counts[status] = counts.get(status, 0) + 1
        summary = ", ".join(f"{name} {count}" for name, count in sorted(counts.items())) or "尚未提交作业"
        results_path = self._work_root() / "batches" / batch_id / "results_merged.csv"
        result_note = "；汇总表已生成" if results_path.is_file() else "；汇总表尚未生成"
        return f"批次 {batch_id}：{len(state.get('molecules', {}))} 个分子，{len(jobs)} 个作业（{summary}）{result_note}。"

    def summarize_batch_results(self) -> None:
        config = self._config_for_action()
        if config is None:
            return
        try:
            scope = self._workflow_scope_args()
        except ValueError as exc:
            messagebox.showerror("重建结果总表", str(exc))
            return
        self._start_task(
            '重建结果汇总表',
            lambda: self._run_pipeline(config, "summarize", *scope),
            lambda *_: (self._refresh_results(), self._refresh_selected_batch_state()),
        )

    def stop_batch_workflow(self) -> None:
        if not self.batch_monitoring:
            return
        self.batch_stop_event.set()
        self.batch_status_var.set("正在停止监测；当前集群作业会继续运行。")

    def _populate_batch_jobs(self, rows: list[dict], *, batch_id: str = "") -> None:
        tree = getattr(self, "jobs_tree", None)
        if tree is None:
            return
        for item in tree.get_children():
            tree.delete(item)
        for row in rows:
            molecule_id = row.get("molecule_id", "")
            stage = str(row.get("stage", "s0"))
            job_id = str(row.get("job_id", ""))
            row_id = f"{batch_id}|{molecule_id}|{stage}"
            tree.insert(
                "", "end", iid=row_id,
                values=(job_id, "", row.get("status", "UNKNOWN"), "", f"{batch_id}/{molecule_id}_{stage}",
                        row.get("last_status_at", "")),
            )

    def _refresh_batch_summary(self, batch_id: str) -> None:
        state_path = self._work_root() / "batches" / batch_id / ".pipeline_state.json"
        try:
            state = load_json(state_path)
        except (OSError, json.JSONDecodeError):
            return
        rows = []
        for molecule_id, stages in sorted(state.get("jobs", {}).items()):
            for stage, job in sorted(stages.items()):
                if job.get("job_id"):
                    rows.append({
                        "molecule_id": molecule_id, "stage": stage,
                        "job_id": job.get("job_id"),
                        "status": job.get("last_status", "UNKNOWN"),
                        "missing_checks": job.get("missing_status_checks", 0),
                    })
        self._populate_batch_jobs(rows, batch_id=batch_id)
        self.batch_status_var.set(self._batch_status_text(batch_id, state))

    def delete_local_batch(self) -> None:
        if self.busy:
            messagebox.showinfo("批次工作流", "请等待当前操作完成后再删除本地批次。")
            return
        tree = getattr(self, "job_batches_tree", None)
        selected = list(tree.selection()) if tree is not None else []
        batch_ids = selected or ([self.batch_id_var.get().strip()] if self.batch_id_var.get().strip() else [])
        batch_ids = list(dict.fromkeys(batch_ids))
        if not batch_ids:
            messagebox.showinfo("删除本地批次", "请先选择或输入要删除的批次 ID。")
            return
        if any(not re.fullmatch(r"[A-Za-z0-9](?:[A-Za-z0-9_.-]{0,98}[A-Za-z0-9])?", value) for value in batch_ids):
            messagebox.showerror("删除本地批次", "批次 ID 格式无效。")
            return
        batch_root = (self._work_root() / "batches").resolve()
        targets = [batch_root / batch_id for batch_id in batch_ids]
        if any(target.is_symlink() or target.resolve().parent != batch_root for target in targets):
            messagebox.showerror("删除本地批次", "批次目录路径无效，已取消删除。")
            return
        existing = [target for target in targets if target.is_dir()]
        if not existing:
            messagebox.showinfo("删除本地批次", "所选本地批次目录不存在。")
            return
        names = ", ".join(target.name for target in existing)
        if not messagebox.askyesno(
            "删除本地批次",
            f"将永久删除本机批次目录及其中的输入、输出和汇总文件：\n{names}\n\n"
            "此操作不会取消或删除集群作业和远程文件。继续吗？",
        ):
            return
        try:
            for target in existing:
                shutil.rmtree(target)
        except OSError as exc:
            messagebox.showerror("删除本地批次", f"删除失败：{exc}")
            self._refresh_batch_ids()
            self.refresh_job_batches()
            return
        if self.batch_id_var.get().strip() in {target.name for target in existing}:
            self.batch_id_var.set("")
        self.batch_status_var.set(f"已删除本地批次：{names}")
        self._refresh_batch_ids()
        self.refresh_job_batches()
        self._refresh_results()

    def _append_log(self, text: str) -> None:
        self.log_text.configure(state="normal")
        self.log_text.insert(END, text)
        self.log_text.see(END)
        self.log_text.configure(state="disabled")

    def _submitted_inputs_need_new_batch(self, config: dict, csv_path: Path) -> bool:
        """Keep generated inputs for recorded jobs intact when settings change.

        In that case input generation is redirected to a fresh isolated batch,
        so the button still produces the requested files without mixing new
        methods or geometries with results from an earlier run.
        """
        batch_id = self.batch_id_var.get().strip() or None
        target = dft_pipeline.batch_directory({"_work_root": self._work_root()}, batch_id)
        state_path = target / ".pipeline_state.json"
        if not state_path.is_file():
            return False
        try:
            state = load_json(state_path)
            records = {item["id"]: item for item in dft_pipeline.read_molecules(csv_path)}
        except (OSError, json.JSONDecodeError, dft_pipeline.PipelineError):
            return False
        requested = {
            dft_pipeline.safe_id(value)
            for value in self.ids_var.get().replace(",", " ").split()
        }
        if not requested:
            requested = set(records)
        qc = config.get("quantum_chemistry", {})
        structure = config.get("structure", {})
        for molecule_id in sorted(requested):
            if not any(
                isinstance(job, dict) and job.get("job_id")
                for job in state.get("jobs", {}).get(molecule_id, {}).values()
            ):
                continue
            molecule_dir = target / molecule_id
            try:
                manifest = load_json(molecule_dir / "manifest.json")
                record = records[molecule_id]
                xyz_path = molecule_dir / "initial.xyz"
                xyz = xyz_path.read_text(encoding="utf-8")
                connectivity = str(manifest.get("gaussian_connectivity") or "")
            except (KeyError, OSError, json.JSONDecodeError):
                return True
            if (
                manifest.get("calculation_settings") != qc
                or manifest.get("structure_settings") != structure
                or not connectivity
            ):
                return True
            for stage in dft_pipeline.FREE_ENERGY_STAGES:
                input_path = molecule_dir / f"{stage}.gjf"
                script_path = molecule_dir / f"{stage}.lsf"
                try:
                    if input_path.read_text(encoding="utf-8") != dft_pipeline.render_stage_gjf(
                        stage, record, xyz, config, connectivity
                    ):
                        return True
                    if script_path.read_text(encoding="utf-8").rstrip("\n") != dft_pipeline.render_lsf(
                        stage, molecule_id, config
                    ):
                        return True
                except (OSError, dft_pipeline.PipelineError):
                    return True
        return False

    def prepare_inputs(self, *, preview: bool = False) -> None:
        if self.busy:
            messagebox.showinfo('任务运行中', '请等待当前操作完成。')
            return
        csv_path = Path(self.csv_var.get()).expanduser()
        if not csv_path.is_file():
            messagebox.showerror("生成输入", f"找不到 CSV 文件：\n{csv_path}")
            return
        config = self._config_for_action()
        if config is None:
            return
        if self._submitted_inputs_need_new_batch(config, csv_path):
            batch_id = self._batch_id(create=True, force_new=True)
            if batch_id is None:
                return
            new_target = dft_pipeline.batch_directory({"_work_root": self._work_root()}, batch_id)
            self.prepare_output_var.set(
                f"检测到所选分子的计算设置已改变且已有提交记录；新输入将写入独立批次 {new_target}。"
            )
        try:
            scope = self._workflow_scope_args(allow_new_batch=True)
        except ValueError as exc:
            messagebox.showerror("生成输入", str(exc))
            return
        args = ["--csv", str(csv_path), *scope, *self._ids_args()]

        batch_id = self.batch_id_var.get().strip() or None
        output_root = dft_pipeline.batch_directory({"_work_root": self._work_root()}, batch_id)
        self._preview_after_prepare = (csv_path, output_root) if preview else None
        self.prepare_output_var.set(f"正在生成输入文件；目标目录：{output_root}")

        def finished(code: int, output: str) -> None:
            self._refresh_results()
            self._refresh_batch_ids()
            self._refresh_selected_batch_state()
            if code != 0:
                return
            prepared_match = re.search(r"Prepared (\d+) molecule\(s\)", output)
            skipped_match = re.search(r"skipped (\d+) molecule\(s\) with submitted jobs", output)
            prepared_count = int(prepared_match.group(1)) if prepared_match else 0
            skipped_count = int(skipped_match.group(1)) if skipped_match else 0
            self.prepare_output_var.set(
                f"输入文件已生成：{output_root}；新生成/更新 {prepared_count} 个分子，"
                f"因已有已提交作业而保留 {skipped_count} 个分子。"
            )
            if skipped_count and not prepared_count:
                messagebox.showinfo(
                    "Gaussian inputs unchanged",
                    f"所选分子均已有提交记录，系统为保护已提交计算而保留了原输入文件。\n\n"
                    f"当前输出目录：\n{output_root}\n\n"
                    "要使用当前方法与溶剂设置生成一套新输入，请到“批次工作流”页输入新的批次 ID，再点击“生成输入文件”。",
                )

        self._start_task(
            "Generate Gaussian inputs",
            lambda: self._run_pipeline(config, "prepare", *args),
            finished,
        )

    def _open_structure_preview_canvas_legacy(self, csv_path: Path, output_root: Path) -> None:
        """Open the generated 3D structures in a rotatable, pageable viewer."""
        try:
            records = dft_pipeline.read_molecules(csv_path)
            from rdkit import Chem
        except (dft_pipeline.PipelineError, ImportError) as exc:
            messagebox.showerror("结构预览", str(exc))
            return
        requested = {dft_pipeline.safe_id(value) for value in self.ids_var.get().replace(",", " ").split()}
        records = [record for record in records if not requested or record["id"] in requested]
        items = []
        failures = []
        for record in records:
            path = output_root / record["id"] / "initial.sdf"
            supplier = Chem.SDMolSupplier(str(path), removeHs=False, sanitize=False)
            molecule = supplier[0] if len(supplier) else None
            if molecule is None or molecule.GetNumConformers() == 0:
                failures.append(record["id"])
                continue
            conformer = molecule.GetConformer()
            atoms = []
            for atom in molecule.GetAtoms():
                point = conformer.GetAtomPosition(atom.GetIdx())
                atoms.append((atom.GetSymbol(), (point.x, point.y, point.z)))
            bonds = [
                (bond.GetBeginAtomIdx(), bond.GetEndAtomIdx(), int(round(bond.GetBondTypeAsDouble())))
                for bond in molecule.GetBonds()
            ]
            items.append({"id": record["id"], "smiles": record["smiles"], "path": path,
                          "atoms": atoms, "bonds": bonds})
        if not items:
            messagebox.showerror('结构预览', '无法载入以下分子结构：' + ", ".join(failures))
            return
        if failures:
            self._append_log("Structure preview could not load: " + ", ".join(failures) + "\n")

        previous = self.structure_preview_window
        if previous is not None and previous.winfo_exists():
            previous.destroy()
        window = Toplevel(self.root)
        self.structure_preview_window = window
        window.title("3D structure review")
        window.geometry("900x720")
        window.minsize(640, 520)
        window.transient(self.root)
        window.columnconfigure(0, weight=1)
        window.rowconfigure(1, weight=1)
        self.structure_preview_items = items
        self.structure_preview_index = 0
        self.structure_preview_rotation = [0.0, 0.0]

        header = ttk.Frame(window, padding=(14, 10, 14, 4))
        header.grid(row=0, column=0, sticky="ew")
        header.columnconfigure(0, weight=1)
        self.structure_preview_title = StringVar()
        self.structure_preview_detail = StringVar()
        ttk.Label(header, textvariable=self.structure_preview_title,
                  font=("Segoe UI", 12, "bold")).grid(row=0, column=0, sticky="w")
        ttk.Label(header, textvariable=self.structure_preview_detail, wraplength=840).grid(
            row=1, column=0, sticky="ew", pady=(4, 0))
        canvas = Canvas(window, background="#fffafd", highlightthickness=1,
                        highlightbackground=self.COLORS["border"])
        canvas.grid(row=1, column=0, sticky="nsew", padx=14, pady=8)
        self.structure_preview_canvas = canvas
        canvas.bind("<Configure>", lambda _event: self._draw_structure_preview())
        canvas.bind("<ButtonPress-1>", self._structure_preview_drag_start)
        canvas.bind("<B1-Motion>", self._structure_preview_drag_motion)
        window.bind("<Left>", lambda _event: self._step_structure_preview(-1))
        window.bind("<Right>", lambda _event: self._step_structure_preview(1))
        controls = ttk.Frame(window, padding=(14, 4, 14, 12))
        controls.grid(row=2, column=0, sticky="ew")
        controls.columnconfigure(1, weight=1)
        self.structure_preview_counter = StringVar()
        ttk.Button(controls, text="← 上一个", command=lambda: self._step_structure_preview(-1)).grid(row=0, column=0)
        ttk.Label(controls, textvariable=self.structure_preview_counter, anchor="center").grid(
            row=0, column=1, sticky="ew", padx=10)
        ttk.Button(controls, text="下一个 →", command=lambda: self._step_structure_preview(1)).grid(row=0, column=2)
        ttk.Button(controls, text="打开结构目录", command=self._open_current_structure_folder).grid(
            row=0, column=3, padx=(12, 0))
        self._update_structure_preview()

    def _step_structure_preview(self, delta: int) -> None:
        if not self.structure_preview_items:
            return
        self.structure_preview_index = (self.structure_preview_index + delta) % len(self.structure_preview_items)
        self.structure_preview_rotation = [0.0, 0.0]
        self._update_structure_preview()

    def _update_structure_preview(self) -> None:
        item = self.structure_preview_items[self.structure_preview_index]
        self.structure_preview_title.set(str(item["id"]))
        self.structure_preview_detail.set(f"SMILES: {item['smiles']}\nSDF: {item['path']}")
        self.structure_preview_counter.set(f"{self.structure_preview_index + 1} / {len(self.structure_preview_items)}")
        self._draw_structure_preview()

    def _draw_structure_preview(self) -> None:
        canvas = self.structure_preview_canvas
        if canvas is None or not canvas.winfo_exists() or not self.structure_preview_items:
            return
        canvas.delete("all")
        item = self.structure_preview_items[self.structure_preview_index]
        atoms = item["atoms"]
        width, height = max(100, canvas.winfo_width()), max(100, canvas.winfo_height())
        rx, ry = self.structure_preview_rotation
        cx, sx, cy, sy = math.cos(rx), math.sin(rx), math.cos(ry), math.sin(ry)
        rotated = []
        for _, (x, y, z) in atoms:
            x, z = x * cy + z * sy, -x * sy + z * cy
            y, z = y * cx - z * sx, y * sx + z * cx
            rotated.append((x, y, z))
        xs, ys = [point[0] for point in rotated], [point[1] for point in rotated]
        span = max(max(xs) - min(xs), max(ys) - min(ys), 1.0)
        scale = min((width - 90) / span, (height - 90) / span)
        mid_x, mid_y = (min(xs) + max(xs)) / 2, (min(ys) + max(ys)) / 2
        projected = [(width / 2 + (x - mid_x) * scale, height / 2 - (y - mid_y) * scale, z)
                     for x, y, z in rotated]
        for begin, end, order in item["bonds"]:
            x1, y1, _ = projected[begin]
            x2, y2, _ = projected[end]
            dx, dy = x2 - x1, y2 - y1
            length = max(math.hypot(dx, dy), 1.0)
            ox, oy = -dy / length * 2.2, dx / length * 2.2
            offsets = (0.0,) if order < 2 else (-1.0, 1.0) if order == 2 else (0.0, -1.7, 1.7)
            for multiplier in offsets:
                canvas.create_line(x1 + ox * multiplier, y1 + oy * multiplier,
                                   x2 + ox * multiplier, y2 + oy * multiplier,
                                   fill="#65525e", width=2, capstyle="round")
        colors = {"C": "#34313a", "N": "#315fb8", "O": "#d74645", "S": "#c28a12",
                  "P": "#d36a26", "F": "#36966d", "Cl": "#348c57", "Br": "#8751a1", "I": "#7b5a45"}
        for index in sorted(range(len(atoms)), key=lambda i: projected[i][2]):
            element = atoms[index][0]
            x, y, _ = projected[index]
            radius, color = (8 if element == "H" else 12), colors.get(element, "#737373")
            canvas.create_oval(x-radius, y-radius, x+radius, y+radius,
                               fill="#ffffff", outline=color, width=2)
            canvas.create_text(x, y, text=element, fill=color, font=("Segoe UI", 9, "bold"))
        canvas.create_text(12, height - 14, anchor="w", text="拖动鼠标旋转；← / → 翻页",
                           fill="#705c68", font=("Segoe UI", 8))

    def _structure_preview_drag_start(self, event) -> None:
        self.structure_preview_drag = (event.x, event.y)

    def _structure_preview_drag_motion(self, event) -> None:
        if self.structure_preview_drag is None:
            return
        last_x, last_y = self.structure_preview_drag
        self.structure_preview_rotation[0] += (event.y - last_y) * 0.012
        self.structure_preview_rotation[1] += (event.x - last_x) * 0.012
        self.structure_preview_drag = (event.x, event.y)
        self._draw_structure_preview()

    def _open_current_structure_folder(self) -> None:
        if not self.structure_preview_items:
            return
        path = Path(self.structure_preview_items[self.structure_preview_index]["path"])
        if path.is_file():
            os.startfile(path.parent)

    def _open_structure_preview(self, csv_path: Path, output_root: Path) -> None:
        """Open generated structures in a local 3Dmol.js molecular viewer."""
        try:
            records = dft_pipeline.read_molecules(csv_path)
            viewer_script = (APP_DIR / "vendor" / "3Dmol-min.js").read_text(encoding="utf-8")
        except (dft_pipeline.PipelineError, OSError) as exc:
            messagebox.showerror('结构预览', str(exc))
            return
        requested = {dft_pipeline.safe_id(value) for value in self.ids_var.get().replace(",", " ").split()}
        records = [record for record in records if not requested or record["id"] in requested]
        structures = []
        failures = []
        for record in records:
            path = output_root / record["id"] / "initial.sdf"
            try:
                sdf = path.read_text(encoding="utf-8")
            except OSError:
                failures.append(record["id"])
                continue
            structures.append({"id": record["id"], "smiles": record["smiles"], "path": str(path), "sdf": sdf})
        if not structures:
            messagebox.showerror('结构预览', '无法载入以下分子结构：' + ", ".join(failures))
            return
        if failures:
            self._append_log("Structure preview could not load: " + ", ".join(failures) + "\n")

        payload = json.dumps(structures, ensure_ascii=False).replace("</", "<\\/")
        html = """<!doctype html>
<html><head><meta charset="utf-8"><title>DFT structure review</title>
<style>
html,body{height:100%;margin:0;background:#fffafd;color:#302731;font:14px 'Segoe UI',sans-serif;overflow:hidden}
body{display:flex;flex-direction:column}.top{padding:12px 18px 8px;border-bottom:1px solid #e5c9d8;background:#fff}
#title{font-size:18px;font-weight:700;color:#b42372}.meta{color:#705c68;margin-top:4px;white-space:nowrap;overflow:hidden;text-overflow:ellipsis}
#viewer{flex:1;min-height:300px;background:#fffafd}.bar{display:flex;gap:8px;align-items:center;padding:10px 18px;background:#fff;border-top:1px solid #e5c9d8}
button{border:0;border-radius:4px;background:#b42372;color:#fff;padding:8px 13px;font-weight:600;cursor:pointer}button:hover{background:#d0448e}
button.secondary{background:#f5dce9;color:#8c1b59}.counter{flex:1;text-align:center;color:#705c68;font-weight:600}
</style></head><body><div class="top"><div id="title"></div><div id="meta" class="meta"></div></div>
<div id="viewer"></div><div class="bar"><button id="prev">&#8592; 上一个</button><button id="next">下一个 &#8594;</button>
<span id="counter" class="counter"></span><button id="ball" class="secondary">球棍</button><button id="stick" class="secondary">棍棒</button>
<button id="space" class="secondary">空间填充</button><button id="reset" class="secondary">重置视角</button></div>
<script>""" + viewer_script + """</script><script>
const structures=""" + payload + """;let index=0,style='ball';
const viewer=$3Dmol.createViewer('viewer',{backgroundColor:'#fffafd'});
function render(){const s=structures[index];viewer.clear();viewer.addModel(s.sdf,'sdf');
let atomStyle=style==='space'?{sphere:{scale:0.55}}:style==='stick'?{stick:{radius:0.16}}:{stick:{radius:0.18},sphere:{scale:0.28}};
viewer.setStyle({},atomStyle);viewer.setStyle({elem:'H'},style==='space'?{sphere:{scale:0.35}}:{stick:{radius:0.10},sphere:{scale:0.20}});
viewer.zoomTo();viewer.render();document.getElementById('title').textContent=s.id;
document.getElementById('meta').textContent='SMILES: '+s.smiles+'  |  SDF: '+s.path;
document.getElementById('counter').textContent=(index+1)+' / '+structures.length;}
function step(n){index=(index+n+structures.length)%structures.length;render()}
document.getElementById('prev').onclick=()=>step(-1);document.getElementById('next').onclick=()=>step(1);
document.getElementById('ball').onclick=()=>{style='ball';render()};document.getElementById('stick').onclick=()=>{style='stick';render()};
document.getElementById('space').onclick=()=>{style='space';render()};document.getElementById('reset').onclick=()=>{viewer.zoomTo();viewer.render()};
document.addEventListener('keydown',e=>{if(e.key==='ArrowLeft')step(-1);if(e.key==='ArrowRight')step(1)});render();
</script></body></html>"""
        preview_dir = Path(tempfile.mkdtemp(prefix="dft_structure_preview_"))
        index_path = preview_dir / "index.html"
        index_path.write_text(html, encoding="utf-8")
        self.structure_preview_html_path = index_path
        try:
            opened = webbrowser.open_new(index_path.as_uri())
            if not opened:
                messagebox.showinfo('结构预览', f"无法启动独立查看窗口：\n{index_path}")
        except Exception as exc:
            messagebox.showerror('结构预览', f"无法打开本地分子查看器：\n{exc}\n\n{index_path}")

    def _open_structure_preview(self, csv_path: Path, output_root: Path) -> None:
        """Launch a native pywebview window containing the local 3Dmol viewer."""
        try:
            records = dft_pipeline.read_molecules(csv_path)
            viewer_script = (APP_DIR / "vendor" / "3Dmol-min.js").read_text(encoding="utf-8")
        except (dft_pipeline.PipelineError, OSError) as exc:
            messagebox.showerror('结构预览', str(exc))
            return
        requested = {dft_pipeline.safe_id(value) for value in self.ids_var.get().replace(",", " ").split()}
        structures: list[dict[str, str]] = []
        failures: list[str] = []
        for record in records:
            if requested and record["id"] not in requested:
                continue
            path = output_root / record["id"] / "initial.sdf"
            try:
                sdf = path.read_text(encoding="utf-8")
            except OSError:
                failures.append(record["id"])
                continue
            structures.append({"id": record["id"], "smiles": record["smiles"], "path": str(path), "sdf": sdf})
        if not structures:
            messagebox.showerror('结构预览', '无法载入以下分子结构：' + ", ".join(failures))
            return
        if failures:
            self._append_log("Structure preview could not load: " + ", ".join(failures) + "\n")

        payload = json.dumps(structures, ensure_ascii=False).replace("</", "<\\/")
        html = """<!doctype html>
<html><head><meta charset="utf-8"><title>DFT structure review</title>
<style>
html,body{height:100%;margin:0;background:#fffafd;color:#302731;font:14px 'Segoe UI',sans-serif;overflow:hidden}
body{display:flex;flex-direction:column}.header{padding:12px 18px 10px;border-bottom:1px solid #e5c9d8;background:#fff}
#title{font-size:19px;font-weight:700;color:#b42372}.meta{margin-top:4px;color:#705c68;white-space:nowrap;overflow:hidden;text-overflow:ellipsis}
.viewer-wrap{position:relative;flex:1;min-height:320px;background:#fffafd}#viewer{position:absolute;inset:0}
#legend{position:absolute;z-index:5;right:18px;top:16px;width:150px;padding:10px 12px;background:rgba(255,255,255,.93);border:1px solid #e5c9d8;border-radius:6px;box-shadow:0 2px 10px #7b4a6425}
.legend-title{font-weight:700;color:#8c1b59;margin-bottom:7px}.legend-row{display:flex;gap:7px;align-items:center;line-height:20px;color:#4f414b}.swatch{width:16px;height:16px;border-radius:50%;display:inline-flex;align-items:center;justify-content:center;font-size:10px;font-weight:700;border:1px solid #777}
.bar{display:flex;gap:8px;align-items:center;padding:10px 18px;background:#fff;border-top:1px solid #e5c9d8}button{border:0;border-radius:4px;background:#b42372;color:#fff;padding:8px 13px;font-weight:600;cursor:pointer}
button:hover{background:#d0448e}button.secondary{background:#f5dce9;color:#8c1b59}.counter{flex:1;text-align:center;color:#705c68;font-weight:600}
</style></head><body><div class="header"><div id="title"></div><div id="smiles" class="meta"></div><div id="path" class="meta"></div></div>
<div class="viewer-wrap"><div id="viewer"></div><div id="legend"><div class="legend-title">Atom colors</div>
<div class="legend-row"><span class="swatch" style="background:#909090;color:#fff">C</span>Carbon</div>
<div class="legend-row"><span class="swatch" style="background:#fff">H</span>Hydrogen</div><div class="legend-row"><span class="swatch" style="background:#3050f8;color:#fff">N</span>Nitrogen</div>
<div class="legend-row"><span class="swatch" style="background:#ff0d0d;color:#fff">O</span>Oxygen</div><div class="legend-row"><span class="swatch" style="background:#ffff30">S</span>Sulfur</div>
<div class="legend-row"><span class="swatch" style="background:#ff8000">P</span>Phosphorus</div><div class="legend-row"><span class="swatch" style="background:#1ff01f">F</span>Halogen</div></div></div>
<div class="bar"><button id="prev">Previous</button><button id="next">Next</button><span id="counter" class="counter"></span>
<button id="ball" class="secondary">Ball and stick</button><button id="stick" class="secondary">Stick</button><button id="space" class="secondary">Space fill</button><button id="reset" class="secondary">Reset view</button></div>
<script>""" + viewer_script + """</script><script>
const structures=""" + payload + """;let index=0,style='ball';
const viewer=$3Dmol.createViewer('viewer',{backgroundColor:'#fffafd'});
function render(){const s=structures[index];viewer.clear();viewer.addModel(s.sdf,'sdf');
const atomStyle=style==='space'?{sphere:{scale:0.55}}:style==='stick'?{stick:{radius:0.16}}:{stick:{radius:0.18},sphere:{scale:0.28}};
viewer.setStyle({},atomStyle);viewer.setStyle({elem:'H'},style==='space'?{sphere:{scale:0.35}}:{stick:{radius:0.10},sphere:{scale:0.20}});viewer.zoomTo();viewer.render();
document.getElementById('title').textContent=s.id;document.getElementById('smiles').textContent='SMILES: '+s.smiles;document.getElementById('path').textContent='SDF: '+s.path;document.getElementById('counter').textContent=(index+1)+' / '+structures.length;}
function step(n){index=(index+n+structures.length)%structures.length;render()};document.getElementById('prev').onclick=()=>step(-1);document.getElementById('next').onclick=()=>step(1);
document.getElementById('ball').onclick=()=>{style='ball';render()};document.getElementById('stick').onclick=()=>{style='stick';render()};document.getElementById('space').onclick=()=>{style='space';render()};document.getElementById('reset').onclick=()=>{viewer.zoomTo();viewer.render()};document.addEventListener('keydown',e=>{if(e.key==='ArrowLeft')step(-1);if(e.key==='ArrowRight')step(1)});render();
</script></body></html>"""
        preview_dir = Path(tempfile.mkdtemp(prefix="dft_structure_preview_"))
        index_path = preview_dir / "index.html"
        index_path.write_text(html, encoding="utf-8")
        self.structure_preview_html_path = index_path
        if self.structure_preview_process is not None and self.structure_preview_process.poll() is None:
            self.structure_preview_process.terminate()
        python = PROJECT_DIR / ".venv" / "Scripts" / "python.exe"
        if not python.is_file():
            python = Path(sys.executable)
        creationflags = subprocess.CREATE_NO_WINDOW if os.name == "nt" else 0
        try:
            self.structure_preview_process = subprocess.Popen(
                [str(python), str(APP_DIR / "structure_preview_host.py"), str(index_path)],
                cwd=str(PROJECT_DIR), creationflags=creationflags,
            )
        except OSError as exc:
            messagebox.showerror('结构预览', f"无法打开独立结构查看器：\n{exc}")

    def submit_s0(self) -> None:
        self.submit_stage("s0")

    def submit_custom_gjf(self) -> None:
        gjf_path = Path(self.custom_gjf_var.get().strip()).expanduser()
        if not gjf_path.is_file() or gjf_path.suffix.lower() != ".gjf":
            messagebox.showerror("提交自定义 Gaussian 输入", "请先选择已有的 .gjf 文件。")
            return
        lsf_value = self.custom_lsf_var.get().strip()
        lsf_path = Path(lsf_value).expanduser() if lsf_value else None
        if lsf_path is not None and (not lsf_path.is_file() or lsf_path.suffix.lower() != ".lsf"):
            messagebox.showerror("提交自定义 Gaussian 输入", "配套脚本必须是已有的 .lsf 文件。")
            return
        config = self._config_for_action(require_auth=True)
        if config is None:
            return
        if not config.get("remote", {}).get("host") or not config.get("remote", {}).get("root"):
            messagebox.showerror("提交自定义 Gaussian 输入", "请先设置集群主机和远程工作目录。")
            self.notebook.select(self.cluster_tab)
            return
        args = ["--gjf", str(gjf_path.resolve())]
        if lsf_path is not None:
            args.extend(["--lsf", str(lsf_path.resolve())])
        support_paths = [Path(path).expanduser() for path in self.custom_support_paths]
        missing_support = [path for path in support_paths if not path.is_file()]
        if missing_support:
            messagebox.showerror(
                "提交自定义 Gaussian 输入",
                "以下辅助文件已不存在：\n" + "\n".join(str(path) for path in missing_support),
            )
            return
        if support_paths:
            args.extend(["--support-files", *(str(path.resolve()) for path in support_paths)])
        if not messagebox.askyesno(
            "提交自定义 Gaussian 输入",
            "将所选输入文件上传到当前配置的 LSF 集群并提交吗？\n\n"
            ".gjf 文件及所选 LSF/辅助文件将上传到独立的自定义作业目录。",
        ):
            return
        self._start_task(
            "上传并提交自定义 GJF",
            lambda: self._run_pipeline(config, "submit-custom", *args),
            self._after_custom_submission,
        )

    def _after_custom_submission(self, code: int, _output: str) -> None:
        if code == 0:
            self._refresh_results()
            self.refresh_jobs()

    def submit_stage(self, stage: str) -> None:
        titles = {
            "s0": "S0",
            "opt": "S0 优化与频率",
            "sp": "高精度单点",
            "td": "三重态 TD-DFT",
            "s0_opt": "S0 优化与频率",
            "s0_sp": "S0 高精度单点",
            "ox_opt": "氧化态优化与频率",
            "ox_sp": "氧化态单点",
            "red_opt": "还原态优化与频率",
            "red_sp": "还原态单点",
        }
        if stage not in dft_pipeline.CALCULATION_STAGES:
            messagebox.showerror("提交作业", f"不支持的计算阶段：{stage}")
            return
        config = self._config_for_action(require_auth=True)
        if config is None:
            return
        if not config.get("remote", {}).get("host") or not config.get("remote", {}).get("root"):
            messagebox.showerror(f"提交 {titles[stage]}", "请先设置集群主机和远程工作目录。")
            self.notebook.select(self.cluster_tab)
            return
        try:
            scope = self._workflow_scope_args()
        except ValueError as exc:
            messagebox.showerror(f"提交 {titles[stage]}", str(exc))
            return
        prompt = f"将 {titles[stage]} 输入文件上传到当前配置的 LSF 集群并提交吗？"
        selected_ids = [value for value in self.ids_var.get().replace(",", " ").split()]
        dependency = {
            "sp": "opt", "s0_sp": "s0_opt", "ox_sp": "ox_opt",
            "red_sp": "red_opt", "td": "s0_opt",
        }.get(stage)
        if dependency:
            changed_ids = self._dependency_config_changed(config, dependency, selected_ids)
            prompt += (
                f"\n\n此阶段依赖已完成的 {dependency} 父任务检查点。"
                "提交后会复用远端已有的父检查点；如果检查点不存在，LSF 子任务会自行停止，不会运行 Gaussian。"
            )
            if changed_ids:
                prompt += (
                    "\n\n检测到以下分子的当前计算设置与父任务记录不一致："
                    + ", ".join(changed_ids)
                    + "。如果要让父任务使用新设置，必须先重新提交父任务；当前提交不会自动重算父任务。"
                )
        previous_jobs = self._recorded_stage_jobs(stage, selected_ids)
        force = bool(previous_jobs)
        if force:
            previous_text = "\n".join(
                f"  {molecule_id}：作业 {job.get('job_id')}"
                + (f"（{job['last_status']}）" if job.get("last_status") else "")
                for molecule_id, job in previous_jobs.items()
            )
            prompt += (
                "\n\n所选分子已有作业记录：\n"
                f"{previous_text}\n\n"
                "程序会先查询是否存在相同分子和阶段的活动作业。确认没有活动作业后，才会重新上传并提交。"
            )
        if not messagebox.askyesno("提交 Gaussian 作业", prompt):
            return
        ids = self._ids_args()
        if force:
            ids.append("--force")
        self._start_task(
            '上传并提交 ',
            lambda: self._submit_stage_worker(config, stage, scope, ids, previous_jobs),
            self._after_stage_submission,
        )

    def collect_results(self) -> None:
        self.collect_stage("all")

    def collect_stage(self, stage: str) -> None:
        if stage not in {*dft_pipeline.CALCULATION_STAGES, "all"}:
            messagebox.showerror("回收结果", f"不支持的计算阶段：{stage}")
            return
        config = self._config_for_action(require_auth=True)
        if config is None:
            return
        ids = self._ids_args()
        try:
            scope = self._workflow_scope_args()
        except ValueError as exc:
            messagebox.showerror("回收结果", str(exc))
            return

        def query_and_collect() -> tuple[int, str]:
            status_code, status_output = self._run_pipeline(
                config, "status", "--stage", stage, *scope, *ids, "--json"
            )
            if status_code != 0:
                return status_code, "状态查询失败：\n" + status_output
            collect_code, collect_output = self._run_pipeline(
                config,
                "collect",
                "--stage",
                stage,
                *scope,
                *ids,
                "--finished-only",
                "--only-new",
            )
            transcript = "Status:\n" + status_output + "\nCollection:\n" + collect_output
            if collect_code != 0:
                return collect_code, transcript
            summary_code, summary_output = self._run_pipeline(config, "summarize", *scope)
            transcript += "\n汇总：\n" + summary_output
            if summary_code != 0:
                return summary_code, transcript
            return 0, transcript

        self._start_task(
            ' Gaussian 结果',
            query_and_collect,
            lambda *_: (self._refresh_results(), self._refresh_selected_batch_state()),
        )

    def _after_stage_submission(self, code: int, output: str) -> None:
        if code != 0:
            return
        self._refresh_selected_batch_state()
        self.refresh_jobs()
        if '没有需要提交的新作业。' in output or re.search(r"(?m)^skip\s+\S+:", output):
            messagebox.showinfo(
                "Gaussian 作业提交",
                "未提交新作业，因为所选阶段已有作业记录。如需重试，请再次提交并确认强制重新提交提示。",
            )

    def _recorded_stage_jobs(self, stage: str, selected_ids: list[str]) -> dict[str, dict]:
        """Read saved job IDs so retries are explicit instead of silently skipped."""
        batch_id = self.batch_id_var.get().strip()
        state_path = self._work_root() / "batches" / batch_id / ".pipeline_state.json" if batch_id else self._work_root() / ".pipeline_state.json"
        try:
            state = load_json(state_path)
        except (OSError, json.JSONDecodeError):
            return {}
        jobs = state.get("jobs", {})
        requested = set(selected_ids) if selected_ids else set(jobs)
        return {
            molecule_id: stages[stage]
            for molecule_id, stages in jobs.items()
            if molecule_id in requested
            and isinstance(stages, dict)
            and isinstance(stages.get(stage), dict)
            and stages[stage].get("job_id")
        }

    def _dependency_config_changed(
        self, config: dict, parent_stage: str, selected_ids: list[str],
    ) -> list[str]:
        """Find parent records whose manifest settings differ from current settings."""
        batch_id = self.batch_id_var.get().strip()
        root = dft_pipeline.batch_directory({"_work_root": self._work_root()}, batch_id)
        state_path = root / ".pipeline_state.json"
        try:
            state = load_json(state_path)
        except (OSError, json.JSONDecodeError):
            return []
        requested = set(selected_ids) if selected_ids else set(state.get("molecules", {}))
        current_qc = config.get("quantum_chemistry", {})
        changed = []
        for molecule_id in sorted(requested):
            parent_job = state.get("jobs", {}).get(molecule_id, {}).get(parent_stage, {})
            if not parent_job.get("job_id"):
                continue
            try:
                manifest = load_json(root / molecule_id / "manifest.json")
            except (OSError, json.JSONDecodeError):
                changed.append(molecule_id)
                continue
            if parent_job.get("calculation_settings", manifest.get("calculation_settings")) != current_qc:
                changed.append(molecule_id)
        return changed

    def _submit_stage_worker(
        self, config: dict, stage: str, scope: list[str], ids: list[str], previous_jobs: dict[str, dict]
    ) -> tuple[int, str]:
        """Guard forced retries against duplicate active LSF jobs."""
        submit_ids = list(ids)
        if previous_jobs:
            remote = config.get("remote", {})
            command = "bjobs -a -w"
            user = str(remote.get("bjobs_user") or "").strip()
            if user == "$USER":
                command += ' -u "$USER"'
            elif user:
                command += " -u " + shlex.quote(user)
            status = self._cluster_command(config, command, timeout=45)
            status_output = status.stdout + ("\n" + status.stderr if status.stderr else "")
            no_matching_jobs = bool(re.search(
                r"No (?:matching|unfinished) jobs? found|No jobs? found|Job\s*<\d+>\s+is not found",
                status_output, re.IGNORECASE,
            ))
            if status.returncode != 0 and not no_matching_jobs:
                return status.returncode, "无法核实已有 LSF 作业状态，已停止重新提交。\n" + status_output
            expected_names = set()
            for molecule_id, job in previous_jobs.items():
                safe_molecule = dft_pipeline.safe_id(molecule_id)
                expected_names.add(f"{safe_molecule}_{stage}")
                task_id = str(job.get("task_id") or job.get("parent_job_id") or "")
                if task_id.isdigit():
                    expected_names.add(f"wf{task_id}_{safe_molecule}_{stage}")
            active = [
                row for row in parse_jobs(status.stdout)
                if row["name"] in expected_names and row["status"].upper() not in {"DONE", "EXIT", "ZOMBI"}
            ]
            if active:
                details = "\n".join(f"{row['name']}: job {row['jobid']} is {row['status']}" for row in active)
                return 3, "Resubmission stopped because matching LSF jobs are still active:\n" + details
            submit_ids.append("--force")
        return self._run_pipeline(config, "submit", "--stage", stage, *scope, *submit_ids)

    def _refresh_selected_batch_state(self) -> None:
        if self.batch_id_var.get().strip():
            self.refresh_batch_state()

    def _workflow_scope_args(self, *, allow_new_batch: bool = False) -> list[str]:
        """Use the selected batch state when the batch selector is populated."""
        batch_id = self.batch_id_var.get().strip()
        if not batch_id:
            return []
        if not re.fullmatch(r"[A-Za-z0-9](?:[A-Za-z0-9_.-]{0,98}[A-Za-z0-9])?", batch_id):
            raise ValueError('批次 ID 只能包含字母、数字、点、下划线和连字符。')
        batch_root = self._work_root() / "batches" / batch_id
        if not allow_new_batch and not (batch_root / ".pipeline_state.json").is_file():
            raise ValueError(
                f"Batch {batch_id!r} has no saved state. Clear the batch ID to use the main work directory, "
                "or prepare/resume that batch first."
            )
        return ["--batch-id", batch_id]

    def _ids_args(self) -> list[str]:
        values = self.ids_var.get().replace(",", " ").split()
        return ["--ids", *values] if values else []

    def test_connection(self) -> None:
        config = self._config_for_action(require_auth=True)
        if config is None:
            return
        self._start_task("测试集群连接", lambda: self._run_pipeline(config, "test-connection"))

    def _cluster_command(self, config: dict, command: str, timeout: int = 60) -> cluster_access.CommandResult:
        return cluster_access.run_remote(config, command, timeout=timeout)

    def refresh_jobs(self) -> None:
        config = self._config_for_action(require_auth=True)
        if config is None:
            return
        command = "bjobs -a -w"
        user = str(config.get("remote", {}).get("bjobs_user") or "").strip()
        if user == "$USER":
            command += ' -u "$USER"'
        elif user:
            command += " -u " + shlex.quote(user)

        def worker():
            result = self._cluster_command(config, command, timeout=45)
            return result.returncode, result.stdout + ("\n" + result.stderr if result.stderr else "")

        def on_done(code: int, output: str):
            for item in self.jobs_tree.get_children():
                self.jobs_tree.delete(item)
            rows = parse_jobs(output)
            self.job_cache = {row["jobid"]: row for row in rows}
            for row in rows:
                self.jobs_tree.insert("", "end", iid=row["jobid"], values=(row["jobid"], row["user"], row["status"], row["queue"], row["name"], row["submitted"]))
            if not rows and code == 0:
                self._append_log("没有找到该用户的 LSF 作业。\n")

        self._start_task("刷新 LSF 作业", worker, on_done)

    def _selected_job_ids(self) -> list[str]:
        job_ids = []
        for item in self.jobs_tree.selection():
            values = self.jobs_tree.item(item, "values")
            job_id = str(values[0]).strip() if values else ""
            if job_id and job_id not in job_ids:
                job_ids.append(job_id)
        return job_ids

    def job_details(self) -> None:
        ids = self._selected_job_ids()
        if not ids:
            messagebox.showinfo("作业详情", "请先选择一个或多个作业。")
            return
        config = self._config_for_action(require_auth=True)
        if config is None:
            return
        quoted = " ".join(shlex.quote(item) for item in ids)
        self._start_task("查询作业详细信息", lambda: self._remote_tuple(config, f"bjobs -l {quoted}", 60))

    def _remote_tuple(self, config: dict, command: str, timeout: int) -> tuple[int, str]:
        result = self._cluster_command(config, command, timeout=timeout)
        return result.returncode, result.stdout + ("\n" + result.stderr if result.stderr else "")

    def cancel_selected(self) -> None:
        ids = self._selected_job_ids()
        if not ids:
            messagebox.showinfo("取消作业", "请先选择一个或多个作业。")
            return
        if not messagebox.askyesno("确认取消", "确定取消所选 LSF 作业吗？\n\n" + ", ".join(ids)):
            return
        config = self._config_for_action(require_auth=True)
        if config is None:
            return
        quoted = " ".join(shlex.quote(item) for item in ids)
        self._start_task("取消所选作业", lambda: self._remote_tuple(config, f"bkill {quoted}", 45), lambda code, _: self.refresh_jobs() if code == 0 else None)

    def _work_root(self) -> Path:
        path = Path(self.work_root_var.get()).expanduser()
        return path if path.is_absolute() else (self.config_path.parent / path).resolve()

    def _collected_root(self) -> Path:
        return self._work_root() / "collected"

    def _result_location(self, relative: str) -> tuple[str, str]:
        parts = PurePosixPath(relative.replace("\\", "/")).parts
        if parts and parts[0] == "batches" and len(parts) >= 4:
            molecule_parts = list(parts[2:])
            if molecule_parts and molecule_parts[0] == "collected":
                molecule_parts.pop(0)
            molecule_id = molecule_parts[0] if len(molecule_parts) >= 2 else ""
            filename = PurePosixPath(molecule_parts[-1]).stem if molecule_parts else ""
        elif len(parts) >= 2:
            molecule_id = parts[0]
            filename = PurePosixPath(parts[-1]).stem
        else:
            return "", ""
        if filename in {*dft_pipeline.FREE_ENERGY_STAGES, "s0", "opt", "sp", "td", dft_pipeline.FREE_ENERGY_INTEGRATED_STAGE}:
            return molecule_id, filename
        if filename.isdigit() and len(parts) >= 4 and parts[0] == "batches":
            batch_id = parts[1]
            try:
                state = load_json(self._work_root() / "batches" / batch_id / ".pipeline_state.json")
                stages = state.get("jobs", {}).get(molecule_id, {})
                stage = next((name for name, job in stages.items() if str(job.get("job_id")) == filename), "LSF")
            except (OSError, json.JSONDecodeError):
                stage = "LSF"
            return molecule_id, stage
        return molecule_id, ""

    def _refresh_results(self) -> None:
        if not hasattr(self, "results_tree"):
            return
        selection = self.results_tree.selection()
        for item in self.results_tree.get_children():
            self.results_tree.delete(item)
        self.result_entries: dict[str, dict[str, object]] = {}
        selected_extension = RESULT_FILTERS.get(self.result_type_var.get())
        for iid, entry in getattr(self, "remote_result_entries", {}).items():
            relative = str(entry["relative"])
            if selected_extension and PurePosixPath(relative).suffix.lower() != selected_extension:
                continue
            molecule_id, stage = self._result_location(relative)
            self.result_entries[iid] = entry
            self.results_tree.insert(
                "", "end", iid=iid,
                values=(molecule_id, stage, Path(relative).name, entry["category"], entry["size"], entry["modified"],
                        str(entry["remote_path"])),
            )
        self.results_tree.selection_set([item for item in selection if self.results_tree.exists(item)])

    def generate_batch_brief(self) -> None:
        listing = getattr(self, "results_batch_listbox", None)
        batch_ids = [listing.get(index) for index in listing.curselection()] if listing is not None else []
        if len(batch_ids) != 1:
            messagebox.showinfo("生成批次简表", "请选择一个批次。")
            return
        config = self._config_for_action(require_auth=True)
        if config is None:
            return
        batch_id = batch_ids[0]

        def completed(code: int, output: str) -> None:
            if code != 0:
                messagebox.showerror("生成批次简表", output.strip() or f"任务退出，代码 {code}")
                return
            match = re.search(r"Brief batch summary:\s*(.+)", output)
            report = Path(match.group(1).strip()) if match else self._work_root() / "batches" / batch_id / "results_brief.csv"
            self._append_log(f"Batch brief CSV: {report}\n")
            messagebox.showinfo("批次简表已生成", f"CSV 已生成：\n{report}")

        self._start_task(
            "回收已完成阶段并生成批次简表",
            lambda: self._run_pipeline(config, "summarize-brief", "--batch-id", batch_id, "--collect"),
            completed,
        )

    def _on_result_type_selected(self, _event=None) -> None:
        self._refresh_results()

    def _selected_result_entries(self) -> list[dict[str, object]]:
        return [
            self.result_entries[item] for item in self.results_tree.selection()
            if item in getattr(self, "result_entries", {})
        ]

    def _scan_remote_results(self) -> None:
        config = self._config_for_action(require_auth=True)
        if config is None:
            return
        listing = getattr(self, "results_batch_listbox", None)
        batch_ids = [listing.get(index) for index in listing.curselection()] if listing is not None else []
        if not batch_ids:
            messagebox.showinfo("扫描集群结果", "请选择一个或多个批次。")
            return
        extensions = [
            extension for extension, variable in self.result_scan_type_vars.items() if variable.get()
        ]
        if not extensions:
            messagebox.showinfo("扫描集群结果", "请至少选择一种文件类型。")
            return

        def worker():
            with cluster_access.connection_scope(config):
                remote_root = dft_pipeline.resolved_remote_root(config).rstrip("/")
                command = result_scan_command(remote_root, batch_ids, extensions)
                result = dft_pipeline.run_remote(config, command, timeout=180)
            if result.returncode != 0:
                return result.returncode, result.stdout + "\n" + result.stderr
            entries = []
            for line in result.stdout.splitlines():
                fields = line.split("\t", 2)
                if len(fields) != 3:
                    continue
                absolute, size_text, timestamp = fields
                if not absolute.startswith(remote_root + "/"):
                    continue
                relative = absolute[len(remote_root) + 1:]
                relative_path = PurePosixPath(relative)
                if not relative or relative_path.is_absolute() or ".." in relative_path.parts:
                    continue
                path = Path(relative_path)
                if path.suffix.lower() not in extensions:
                    continue
                try:
                    size = int(size_text)
                    modified = datetime.fromtimestamp(float(timestamp)).strftime("%Y-%m-%d %H:%M")
                except (ValueError, OSError, OverflowError):
                    size, modified = 0, ""
                remote_path = remote_root.rstrip("/") + "/" + relative
                entries.append({
                    "relative": relative, "remote_path": remote_path, "size": f"{size / 1024:.1f} KB",
                    "size_bytes": size, "modified": modified, "category": result_file_category(path), "remote": True,
                })
            payload = {"root": remote_root, "entries": entries}
            return 0, json.dumps(payload, ensure_ascii=False)

        def on_done(code: int, output: str) -> None:
            if code != 0:
                messagebox.showerror("扫描集群结果", output.strip() or f"远程文件扫描退出，代码 {code}")
                return
            try:
                payload = json.loads(output)
            except json.JSONDecodeError as exc:
                messagebox.showerror("扫描集群结果", f"无法解析远程文件列表：{exc}")
                return
            self.remote_result_root = str(payload["root"])
            self.remote_result_entries = {
                "remote::" + entry["relative"]: entry for entry in payload.get("entries", [])
            }
            self._refresh_results()
            self._append_log(f"Cluster scan found {len(self.remote_result_entries)} result file(s).\n")

        self._start_task("扫描集群结果文件", worker, on_done)

    def _download_entries(self, entries: list[dict[str, object]], config: dict | None = None, progress_callback=None) -> list[Path]:
        with cluster_access.connection_scope(config or {}):
            return self._download_entries_scoped(entries, config, progress_callback)

    def _download_entries_scoped(self, entries: list[dict[str, object]], config: dict | None = None, progress_callback=None) -> list[Path]:
        work_root = self._work_root().resolve()
        downloaded: list[Path] = []
        entry_sizes = []
        for entry in entries:
            if entry.get("remote"):
                try:
                    size = int(entry.get("size_bytes") or 0)
                except (TypeError, ValueError):
                    size = 0
            else:
                try:
                    size = Path(str(entry["path"])).stat().st_size
                except (OSError, KeyError):
                    size = 0
            entry_sizes.append(max(0, size))
        total_bytes = sum(entry_sizes)
        completed_bytes = 0
        for index, entry in enumerate(entries):
            filename = Path(str(entry.get("relative") or entry.get("path") or "result file")).name

            def report(transferred: int, transfer_total: int, *, _index=index, _name=filename):
                if progress_callback is None:
                    return
                if transfer_total <= 0:
                    progress_callback(0, 0, _name, _index + 1, len(entries))
                    return
                expected = entry_sizes[_index]
                sent_for_file = min(transferred, expected) if expected else transferred
                overall_total = total_bytes or (completed_bytes + transfer_total)
                progress_callback(completed_bytes + sent_for_file, overall_total, _name, _index + 1, len(entries))

            report(0, total_bytes)
            if entry.get("remote"):
                if config is None:
                    raise ValueError("Cluster authentication is required to download selected remote files.")
                relative = str(entry["relative"])
                folder = molecule_folder_for_remote_result(relative, work_root)
                folder.mkdir(parents=True, exist_ok=True)
                destination = (folder / PurePosixPath(relative).name).resolve()
                if not destination.is_relative_to(work_root):
                    raise ValueError(f"Remote result path maps outside the configured work directory: {relative}")
                if progress_callback is None:
                    result = cluster_access.download_file(config, str(entry["remote_path"]), destination)
                else:
                    result = cluster_access.download_file(
                        config, str(entry["remote_path"]), destination, progress_callback=report,
                    )
                if result.returncode != 0:
                    raise RuntimeError(f"无法下载 {entry['remote_path']}：{result.stderr.strip()}")
                downloaded.append(destination)
            else:
                source = Path(entry["path"]).resolve()
                destination_folder = molecule_folder_for_result(source, work_root)
                destination_folder.mkdir(parents=True, exist_ok=True)
                destination = destination_folder / source.name
                if source != destination.resolve():
                    shutil.copy2(source, destination)
                downloaded.append(destination.resolve())
            try:
                actual_size = destination.stat().st_size
            except OSError:
                actual_size = entry_sizes[index]
            completed_bytes += entry_sizes[index] or actual_size
            if progress_callback is not None:
                overall_total = total_bytes or completed_bytes
                progress_callback(completed_bytes, overall_total, filename, index + 1, len(entries))
        return downloaded

    def _download_selected_results(self) -> None:
        entries = self._selected_result_entries()
        if not entries:
            messagebox.showinfo("下载结果", "请先选择一个或多个结果文件。")
            return
        needs_remote = any(entry.get("remote") for entry in entries)
        config = self._config_for_action(require_auth=True) if needs_remote else None
        if needs_remote and config is None:
            return

        def worker():
            def report(transferred, total_bytes, filename, file_index, file_count):
                self.messages.put(("results_download_progress", transferred, total_bytes, filename, file_index, file_count))

            paths = self._download_entries(entries, config, report)
            return 0, "Downloaded/copied " + str(len(paths)) + " file(s):\n" + "\n".join(map(str, paths))

        self._start_task('下载所选文件到分子目录', worker,
                         lambda code, output: (self._append_log(output + "\n"), self._refresh_results()) if code == 0 else None)

    def _gaussview_executable(self) -> Path | None:
        configured = self.gaussview_var.get().strip().strip('"')
        if configured:
            candidate = Path(configured).expanduser()
            if candidate.is_file():
                return candidate.resolve()
            located = shutil.which(configured)
            if located:
                return Path(located).resolve()
            messagebox.showerror("GaussView", f"找不到 GaussView 程序：\n{configured}")
            return None
        for command in ("gview", "gview.exe", "gaussview", "gaussview.exe"):
            located = shutil.which(command)
            if located:
                self.gaussview_var.set(located)
                return Path(located).resolve()
        selected = filedialog.askopenfilename(
            title='选择 GaussView 程序',
            filetypes=(("GaussView executable", "*.exe"), ('所有文件', "*.*")),
        )
        if not selected:
            return None
        self.gaussview_var.set(selected)
        return Path(selected).resolve()

    def _open_selected_with_gaussview(self) -> None:
        entries = self._selected_result_entries()
        gaussian_entries = [
            entry for entry in entries
            if Path(str(entry.get("relative") or entry.get("path"))).suffix.lower() in {".out", ".chk", ".fchk"}
        ]
        if not gaussian_entries:
            messagebox.showinfo("GaussView", "请先选择 Gaussian .out、.chk 或 .fchk 文件。")
            return
        executable = self._gaussview_executable()
        if executable is None:
            return
        needs_remote = any(entry.get("remote") for entry in gaussian_entries)
        config = self._config_for_action(require_auth=True) if needs_remote else None
        if needs_remote and config is None:
            return

        def worker():
            paths = self._download_entries(gaussian_entries, config) if needs_remote else [Path(entry["path"]) for entry in gaussian_entries]
            for path in paths:
                subprocess.Popen([str(executable), str(path)], cwd=str(path.parent), close_fds=True)
            return 0, "已用 GaussView 打开：\n" + "\n".join(map(str, paths))

        self._start_task('用 GaussView 打开所选 Gaussian 文件', worker,
                         lambda code, output: (self._append_log(output + "\n"), self._refresh_results()) if code == 0 else None)

    def _summarize_selected_outputs(self) -> None:
        entries = [
            entry for entry in self._selected_result_entries()
            if Path(str(entry.get("relative") or entry.get("path"))).suffix.lower() == ".out"
            and not Path(str(entry.get("relative") or entry.get("path"))).stem.isdigit()
        ]
        if not entries:
            messagebox.showinfo("Gaussian 输出摘要", "请先选择一个或多个 Gaussian 阶段 .out 文件。")
            return
        offline = self.summary_offline_var.get()
        if offline:
            resolved = []
            work_root = self._work_root().resolve()
            for entry in entries:
                if entry.get("remote"):
                    relative = str(entry["relative"])
                    path = (molecule_folder_for_remote_result(relative, work_root) / PurePosixPath(relative).name).resolve()
                    if not path.is_relative_to(work_root):
                        messagebox.showerror('离线摘要', "文件路径超出工作目录。")
                        return
                else:
                    path = Path(entry["path"])
                if not path.is_file():
                    messagebox.showerror('离线摘要', f"本地未下载此文件，未尝试连接集群：\n{path}")
                    return
                resolved.append({"path": str(path), "remote": False})
            entries = resolved
        needs_remote = any(entry.get("remote") for entry in entries)
        config = self._config_for_action(require_auth=True) if needs_remote else None
        if needs_remote and config is None:
            return

        def worker():
            warnings = []
            with cluster_access.connection_scope(config or {}):
                gaussian_paths = self._download_entries(entries, config) if needs_remote else [Path(entry["path"]) for entry in entries]
                lsf_paths = associated_local_lsf_paths(gaussian_paths, self._work_root())
                if needs_remote:
                    lsf_entries = associated_remote_lsf_entries(
                        entries, list(self.remote_result_entries.values()), self._work_root()
                    )
                    try:
                        lsf_paths += self._download_entries(lsf_entries, config) if lsf_entries else []
                    except Exception as exc:
                        warnings.append(f"LSF 日志回收失败；保留 Gaussian summary，缺失用时留空：{exc}")
                        lsf_paths += associated_local_lsf_paths(gaussian_paths, self._work_root())
            paths = list(dict.fromkeys([*gaussian_paths, *lsf_paths]))
            rows = gaussian_summary_rows(paths, self._work_root())
            if not rows:
                raise RuntimeError("所选文件中没有可解析的 Gaussian 输出数据。")
            work_root = self._work_root().resolve()
            batch_ids = set()
            for path in paths:
                try:
                    relative = path.resolve().relative_to(work_root)
                except ValueError:
                    continue
                if len(relative.parts) >= 2 and relative.parts[0] == "batches":
                    batch_ids.add(relative.parts[1])
                else:
                    batch_ids.add("")
            output_folder = work_root / "batches" / next(iter(batch_ids)) if len(batch_ids) == 1 and "" not in batch_ids else work_root
            output_folder.mkdir(parents=True, exist_ok=True)
            timestamp = datetime.now().strftime("%Y%m%d_%H%M%S_%f")
            output_path = output_folder / ("results_summary_" + timestamp + ".csv")
            terse_path = output_folder / ("results_summary_terse_" + timestamp + ".csv")
            with output_path.open("w", encoding="utf-8-sig", newline="") as handle:
                writer = csv.DictWriter(handle, fieldnames=OUTPUT_SUMMARY_FIELDS, extrasaction="ignore")
                writer.writeheader()
                writer.writerows(rows)
            with terse_path.open("w", encoding="utf-8-sig", newline="") as handle:
                writer = csv.DictWriter(handle, fieldnames=TERSE_SUMMARY_FIELDS, extrasaction="ignore")
                writer.writeheader()
                writer.writerows(rows)
            matched_jobs = sum(int(row.get("lsf_job_count") or 0) for row in rows)
            missing_walltime = sum(not row.get("lsf_run_to_done_duration") for row in rows)
            return 0, (
                f"已为 {len(rows)} 个分子目录生成详细摘要和精简摘要：\n"
                f"{output_path}\n{terse_path}\n"
                f"已为所选 Gaussian 输出匹配 {matched_jobs} 份 LSF 作业日志。"
                + (f"\nLSF wall time is unavailable for {missing_walltime} molecule(s); matching job stdout was not found."
                   if missing_walltime else "")
                + ("\n离线生成：使用本地已有文件，未访问集群。" if offline else "")
                + ("\n" + "\n".join(warnings) if warnings else "")
            )

        self._start_task('汇总所选 Gaussian 输出', worker,
                         lambda code, output: (self._append_log(output + "\n"), self._refresh_results()) if code == 0 else None)

    def _open_selected_result(self) -> None:
        entries = self._selected_result_entries()
        if not entries:
            return
        entry = entries[0]
        if entry.get("remote"):
            config = self._config_for_action(require_auth=True)
            if config is None:
                return

            def worker():
                path = self._download_entries([entry], config)[0]
                os.startfile(path)
                return 0, f"Opened {path}"

            self._start_task('下载并打开所选结果', worker,
                             lambda code, output: (self._append_log(output + "\n"), self._refresh_results()) if code == 0 else None)
        else:
            path = Path(entry["path"])
            if path.is_file():
                os.startfile(path)

    def _open_work_root(self) -> None:
        path = self._work_root()
        path.mkdir(parents=True, exist_ok=True)
        os.startfile(path)

    def _open_collected(self) -> None:
        batch_id = self.batch_id_var.get().strip()
        path = self._work_root() / "batches" / batch_id / "collected" if batch_id else self._collected_root()
        if not path.is_dir():
            path = self._work_root()
        path.mkdir(parents=True, exist_ok=True)
        os.startfile(path)

    def open_remote_root(self) -> None:
        config = self._config_for_action(require_auth=True)
        if config is None:
            return
        root = str(config.get("remote", {}).get("root") or "").strip()
        if not root:
            messagebox.showinfo("远程路径", "请先设置远程工作目录。")
            return
        if root == "$HOME":
            remote_expr = '"$HOME"'
        elif root.startswith("$HOME/"):
            remote_expr = '"$HOME"/' + shlex.quote(root[len("$HOME/"):])
        else:
            remote_expr = shlex.quote(root)
        self._start_task('查看远程工作目录', lambda: self._remote_tuple(config, f"ls -la -- {remote_expr}", 30))

    def _close(self) -> None:
        self.batch_stop_event.set()
        if self.multiwfn_job is not None:
            # The detached worker intentionally outlives this window. Its
            # progress file, aggregate results, and log remain in task_dir.
            try:
                task = self.multiwfn_job
                run_path = Path(task["task_dir"]) / "run.json"
                run_state = json.loads(run_path.read_text(encoding="utf-8"))
                run_state["gui_closed_at"] = datetime.now().astimezone().isoformat(timespec="seconds")
                dft_pipeline.write_json_atomic(run_path, run_state)
            except (OSError, TypeError, ValueError, json.JSONDecodeError):
                pass
        self.password_var.set("")
        self.root.destroy()


def main() -> int:
    root = Tk()
    try:
        DFTGui(root)
    except Exception as exc:
        messagebox.showerror("DFT 计算流程", str(exc))
        root.destroy()
        return 1
    root.mainloop()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
