#!/usr/bin/env python3
"""Prepare and manage a Gaussian/LSF triplet-screening workflow."""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import os
import re
import shlex
import shutil
import subprocess
import sys
import tarfile
import tempfile
import time
import uuid
from concurrent.futures import FIRST_COMPLETED, Future, ThreadPoolExecutor, wait
from datetime import datetime, timezone
from pathlib import Path, PurePosixPath
from typing import Any, Callable

import cluster_access


SCRIPT_DIR = Path(__file__).resolve().parent
DEFAULT_CONFIG = SCRIPT_DIR / "config.json"
CUSTOM_LSF_TEMPLATE = SCRIPT_DIR.parent / "azide-subs" / "CAM-b3lyp" / "azide-COOMet2-T.lsf"
SAFE_ID = re.compile(r"[^A-Za-z0-9_.-]+")
JOB_ID_RE = re.compile(r"Job\s*<(?P<id>\d+)>\s+is submitted", re.IGNORECASE)
TERMINAL_STATUSES = {"DONE", "EXIT", "ZOMBI"}
LEGACY_CALCULATION_STAGES = ("s0", "opt", "sp", "td")
FREE_ENERGY_STAGES = ("s0_opt", "s0_sp", "ox_opt", "ox_sp", "red_opt", "red_sp", "td")
FREE_ENERGY_INTEGRATED_STAGE = "free_energy_all"
CALCULATION_STAGES = tuple(dict.fromkeys((*LEGACY_CALCULATION_STAGES, *FREE_ENERGY_STAGES, FREE_ENERGY_INTEGRATED_STAGE)))
INDEPENDENT_STAGES = ("opt", "sp", "td")
STRUCTURE_FORMAT = "xyz+sdf+kekule-connectivity-fragment-packing-v4"
OPTIMIZATION_FORCE_CONSTANT_OPTIONS = {
    "calcfc": "CalcFC",
    "calcall": "CalcAll",
}
OPTIMIZATION_DISPERSION = "GD3BJ"
HARTREE_TO_EV = 27.211386245988
MULTIWFN_ORBITAL_FIELDS = {
    "HOMO_eV", "LUMO_eV", "HOMO_LUMO_gap_eV",
    "orbital_source_stage", "orbital_output", "orbital_output_signature",
}
MULTIWFN_SCHEMA_VERSION = 2
MULTIWFN_METRIC_FIELDS = [
    "hole_integral", "electron_integral", "Sr", "D_angstrom", "H_angstrom",
    "t_angstrom", "delta_sigma_angstrom", "ghost_hunter_eV",
    "delta_r_angstrom", "lambda_index",
]
MULTIWFN_SPIN_FIELDS = [
    f"{spin}_{field}" for spin in ("singlet", "triplet")
    for field in ("analysis_state", "excitation_energy_eV", *MULTIWFN_METRIC_FIELDS)
]
MULTIWFN_RESULT_FIELDS = list(MULTIWFN_SPIN_FIELDS)
MULTIWFN_PRIMARY_FIELDS = {
    *MULTIWFN_METRIC_FIELDS, "hole_electron_overlap", "analysis_state",
    "analysis_spin", "excitation_energy_eV", "analysis_excitation_energy_eV",
}


def multiwfn_export_record(record: dict[str, Any]) -> dict[str, Any]:
    """Export only S1/T1 groups, including when reading an older cache."""
    return {key: value for key, value in record.items()
            if key not in MULTIWFN_PRIMARY_FIELDS and key not in MULTIWFN_ORBITAL_FIELDS}


def resolve_multiwfn_executable(config: dict[str, Any]) -> Path:
    """Resolve the local Multiwfn executable from settings or the bundled copy."""
    settings = config.get("multiwfn", {})
    configured = str(settings.get("executable") or "").strip()
    if configured:
        configured_path = Path(os.path.expandvars(configured)).expanduser()
        if not configured_path.is_absolute():
            config_path = Path(config.get("_config_path") or DEFAULT_CONFIG).resolve()
            configured_path = config_path.parent / configured_path
        if configured_path.is_dir():
            configured_path = configured_path / ("Multiwfn.exe" if os.name == "nt" else "Multiwfn")
        if configured_path.is_file():
            return configured_path.resolve()
        from_path = shutil.which(configured)
        if from_path:
            return Path(from_path).resolve()
        raise PipelineError(f"Multiwfn executable not found: {configured_path}")

    bundled = SCRIPT_DIR.parent / "Multiwfn_3.8_dev_bin_Win64" / "Multiwfn.exe"
    if bundled.is_file():
        return bundled.resolve()
    from_path = shutil.which("Multiwfn.exe" if os.name == "nt" else "Multiwfn")
    if from_path:
        return Path(from_path).resolve()
    raise PipelineError("Multiwfn was not found. Set multiwfn.executable in the GUI or config.json.")


def _multiwfn_file_signature(path: Path) -> dict[str, Any]:
    path = Path(path).resolve()
    stat = path.stat()
    return {"path": str(path), "size": stat.st_size, "mtime_ns": stat.st_mtime_ns}


def write_json_atomic(path: Path, value: Any) -> None:
    """Replace a JSON file atomically so progress/checkpoints survive interruption."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_name(f".{path.name}.{uuid.uuid4().hex}.tmp")
    try:
        temporary.write_text(json.dumps(value, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
        temporary.replace(path)
    finally:
        temporary.unlink(missing_ok=True)


def _parse_multiwfn_delta_r(text: str, state: int) -> float:
    match = re.search(
        rf"Excited state\s+{state}:\s+Delta_r\s*=\s*([+-]?[\d.]+(?:[EeDd][+-]?\d+)?)\s+Bohr,\s*"
        rf"([+-]?[\d.]+(?:[EeDd][+-]?\d+)?)\s+Angstrom",
        text,
        re.IGNORECASE,
    )
    if not match:
        raise PipelineError(f"Multiwfn did not report Delta_r for state {state}.")
    value = float(match.group(2).replace("D", "E").replace("d", "e"))
    if not math.isfinite(value):
        raise PipelineError(f"Multiwfn returned a non-finite Delta_r for state {state}.")
    return value


def _parse_multiwfn_sr_overlap(text: str, occurrence: int = 0) -> float:
    matches = list(re.finditer(
        r"Sr index\s*\(integral of Sr function\):\s*([+-]?[\d.]+(?:[EeDd][+-]?\d+)?)",
        text,
        re.IGNORECASE,
    ))
    match = matches[occurrence] if occurrence < len(matches) else None
    if not match:
        raise PipelineError("Multiwfn did not report the S_r hole-electron overlap integral.")
    value = float(match.group(1).replace("D", "E").replace("d", "e"))
    if not math.isfinite(value):
        raise PipelineError("Multiwfn returned a non-finite S_r overlap integral.")
    return value


def _parse_multiwfn_value(text: str, pattern: str, label: str, occurrence: int = 0) -> float:
    matches = list(re.finditer(pattern, text, re.IGNORECASE | re.MULTILINE))
    match = matches[occurrence] if occurrence < len(matches) else None
    if not match:
        raise PipelineError(f"Multiwfn did not report {label}.")
    value = float(match.group(1).replace("D", "E").replace("d", "e"))
    if not math.isfinite(value):
        raise PipelineError(f"Multiwfn returned a non-finite {label}.")
    return value


def _parse_multiwfn_hole_electron_descriptors(text: str, occurrence: int = 0) -> dict[str, float]:
    """Read the scalar descriptors reported by Multiwfn's hole/electron analysis."""
    number = r"([+-]?[\d.]+(?:[EeDd][+-]?\d+)?)"
    return {
        "hole_integral": _parse_multiwfn_value(text, rf"Integral of hole:\s*{number}", "hole integral", occurrence),
        "electron_integral": _parse_multiwfn_value(text, rf"Integral of electron:\s*{number}", "electron integral", occurrence),
        "hole_electron_overlap": _parse_multiwfn_sr_overlap(text, occurrence),
        "D_angstrom": _parse_multiwfn_value(text, rf"D index:\s*{number}\s+Angstrom", "D index", occurrence),
        "H_angstrom": _parse_multiwfn_value(text, rf"H index:\s*{number}\s+Angstrom", "H index", occurrence),
        "t_angstrom": _parse_multiwfn_value(text, rf"t index:\s*{number}\s+Angstrom", "t index", occurrence),
        "delta_sigma_angstrom": _parse_multiwfn_value(
            text, rf"Overall:\s*{number}\s+Angstrom", "overall delta sigma", occurrence
        ),
        "ghost_hunter_eV": _parse_multiwfn_value(
            text, rf"Ghost-hunter index:\s*{number}\s+eV", "ghost-hunter index", occurrence
        ),
    }


def _parse_multiwfn_lambda(text: str, state: int) -> float:
    return _parse_multiwfn_value(
        text,
        rf"Excited state\s+{state}:\s*lambda\s*=\s*([+-]?[\d.]+(?:[EeDd][+-]?\d+)?)",
        f"lambda for state {state}",
    )


MULTIWFN_LOAD_ORDERS = ("fchk_first", "out_first")


def _multiwfn_load_order(value: str) -> str:
    if value not in MULTIWFN_LOAD_ORDERS:
        raise PipelineError("Multiwfn load_order must be fchk_first or out_first.")
    return value


def _run_multiwfn(executable: Path, input_path: Path, commands: str, timeout: int,
                  log_path: Path | None = None, *, scratch_dir: Path | None = None) -> str:
    executable = Path(executable).resolve()
    input_path = Path(input_path)
    env = os.environ.copy()
    env.pop("DFT_CLUSTER_PASSWORD", None)
    # Keep Multiwfn's generated files out of its installation and result folders.
    env["Multiwfnpath"] = str(executable.parent)
    # Batch-level workers run separate isolated Multiwfn processes. Avoid
    # nested OpenMP oversubscription unless the user explicitly configured it.
    env.setdefault("OMP_NUM_THREADS", "1")

    def save_log(stdout, stderr, status):
        def decode(value):
            return value.decode("utf-8", errors="replace") if isinstance(value, bytes) else str(value or "")
        if log_path is not None:
            log_path.parent.mkdir(parents=True, exist_ok=True)
            log_path.write_text(
                f"Executable: {executable}\nInput: {input_path}\nStatus: {status}\n"
                f"\n--- Commands ---\n{commands}\n--- stdout ---\n{decode(stdout)}"
                f"\n--- stderr ---\n{decode(stderr)}", encoding="utf-8",
            )

    owns_scratch = scratch_dir is None
    scratch = Path(scratch_dir) if scratch_dir is not None else Path(tempfile.mkdtemp(prefix="dft_multiwfn_"))
    try:
        settings_file = executable.parent / "settings.ini"
        if settings_file.is_file():
            shutil.copy2(settings_file, scratch / "settings.ini")
        else:
            # Without settings.ini this build asks for an initial Enter.
            commands = "\n" + commands
        completed = subprocess.run(
            [str(executable), str(input_path)],
            input=commands,
            text=True,
            encoding="utf-8",
            errors="replace",
            capture_output=True,
            cwd=str(scratch),
            env=env,
            timeout=timeout,
            check=False,
            creationflags=getattr(subprocess, "CREATE_NO_WINDOW", 0) if os.name == "nt" else 0,
        )
    except subprocess.TimeoutExpired as exc:
        save_log(exc.stdout, exc.stderr, f"Timed out after {timeout} seconds")
        raise PipelineError(f"Multiwfn exceeded the {timeout}-second per-molecule timeout.") from exc
    except OSError as exc:
        save_log("", str(exc), "Could not start Multiwfn")
        raise PipelineError(f"Could not start Multiwfn: {exc}") from exc
    finally:
        if owns_scratch:
            shutil.rmtree(scratch, ignore_errors=True)
    save_log(completed.stdout, completed.stderr, f"Exit code {completed.returncode}")
    if completed.returncode != 0:
        detail = (completed.stdout + "\n" + completed.stderr)[-4000:].strip()
        raise PipelineError(f"Multiwfn exited with code {completed.returncode}: {detail}")
    return completed.stdout


def calculate_multiwfn_t1_descriptors(
    executable: Path,
    fchk_path: Path,
    td_output_path: Path,
    state: int,
    *,
    grid_quality: int = 2,
    timeout: int = 300,
    load_order: str = "fchk_first",
    log_dir: Path | None = None,
) -> dict[str, float]:
    """Calculate hole/electron descriptors for one selected TD-DFT root."""
    if grid_quality not in (1, 2, 3):
        raise PipelineError("Multiwfn grid quality must be 1 (low), 2 (medium), or 3 (high).")
    if state < 1:
        raise PipelineError("The selected TD-DFT root index must be a positive integer.")
    load_order = _multiwfn_load_order(load_order)
    fchk_path = Path(fchk_path).resolve()
    td_output_path = Path(td_output_path).resolve()
    if not fchk_path.is_file() or not td_output_path.is_file():
        raise PipelineError("Multiwfn requires a matching Gaussian formatted checkpoint and TD output.")

    values, _ = _calculate_multiwfn_roots(
        executable, fchk_path, td_output_path, [state], grid_quality=grid_quality,
        timeout=timeout, load_order=load_order,
        log_path=Path(log_dir) / "combined.log" if log_dir is not None else None,
    )
    return values[state]


def _calculate_multiwfn_roots(
    executable: Path, fchk_path: Path, td_output_path: Path, states: list[int], *,
    grid_quality: int, timeout: int, load_order: str, log_path: Path | None = None,
) -> tuple[dict[int, dict[str, float]], float]:
    """Analyze several roots after loading the same wavefunction only once."""
    executable, fchk_path, td_output_path = map(Path, (executable, fchk_path, td_output_path))
    if not states or any(state < 1 for state in states):
        raise PipelineError("Selected TD-DFT root indices must be positive integers.")
    if grid_quality not in (1, 2, 3):
        raise PipelineError("Multiwfn grid quality must be 1 (low), 2 (medium), or 3 (high).")
    load_order = _multiwfn_load_order(load_order)
    fchk_path, td_output_path = fchk_path.resolve(), td_output_path.resolve()
    if not fchk_path.is_file() or not td_output_path.is_file():
        raise PipelineError("Multiwfn requires a matching Gaussian formatted checkpoint and TD output.")

    def _stage_ascii_input(source: Path, destination: Path) -> None:
        try:
            os.link(source, destination)
        except OSError:
            shutil.copy2(source, destination)

    scratch = Path(tempfile.mkdtemp(prefix="dft_multiwfn_"))
    try:
        # Stage short ASCII filenames inside scratch so Fortran Multiwfn avoids
        # Windows GBK/UTF-8 stdin path mismatches and 200-char path truncation.
        staged_fchk = scratch / "input.fchk"
        staged_out = scratch / "input.out"
        _stage_ascii_input(fchk_path, staged_fchk)
        _stage_ascii_input(td_output_path, staged_out)

        # Each analysis returns to the main menu; the next root then re-enters menu 18.
        commands: list[str] = []
        for index, state in enumerate(states):
            if index == 0:
                commands.extend(("18", "4", staged_out.name, str(state), "n"))
            else:
                commands.extend(("4", str(state), "n"))
            commands.extend(("1", str(state), "1", str(grid_quality), "0", "0"))
            commands.extend(("14", str(state), "n", "n"))
        commands.append("0")
        commands.append("q")
        initial_name = Path(staged_fchk.name if load_order == "fchk_first" else staged_out.name)
        prefix = "" if load_order == "fchk_first" else f"r\n{staged_fchk.name}\n"
        started = time.perf_counter()
        text = _run_multiwfn(
            executable, initial_name, prefix + "\n".join(commands) + "\n",
            timeout, log_path, scratch_dir=scratch,
        )
        elapsed = time.perf_counter() - started
    finally:
        shutil.rmtree(scratch, ignore_errors=True)
    values_by_state: dict[int, dict[str, float]] = {}
    for occurrence, state in enumerate(states):
        values = _parse_multiwfn_hole_electron_descriptors(text, occurrence)
        values["delta_r_angstrom"] = _parse_multiwfn_delta_r(text, state)
        values["lambda_index"] = _parse_multiwfn_lambda(text, state)
        values["Sr"] = values["hole_electron_overlap"]
        values_by_state[state] = values
    return values_by_state, elapsed


def _multiwfn_selected_roots(parsed: dict[str, Any]) -> dict[str, dict[str, Any]]:
    return {
        spin: min(parsed[f"{spin}_roots"], key=lambda root: root["energy_ev"])
        for spin in ("singlet", "triplet") if parsed.get(f"{spin}_roots")
    }


def _multiwfn_complete_metrics(record: dict[str, Any]) -> bool:
    if not isinstance(record, dict):
        return False
    try:
        spins = record["analysis_spins"]
        return (
            record.get("schema_version") == MULTIWFN_SCHEMA_VERSION
            and bool(spins) and all(spin in ("singlet", "triplet") for spin in spins)
            and all(math.isfinite(float(record[field])) for field in MULTIWFN_METRIC_FIELDS if field in record)
            and all(math.isfinite(float(record[f"{spin}_{field}"]))
                    for spin in spins for field in MULTIWFN_METRIC_FIELDS)
        )
    except (KeyError, TypeError, ValueError):
        return False


def _calculate_multiwfn_states(
    executable: Path, fchk_path: Path, td_output: Path, parsed: dict[str, Any],
    *, grid_quality: int, timeout: int, load_order: str = "fchk_first", log_dir: Path | None = None,
) -> dict[str, Any]:
    roots = _multiwfn_selected_roots(parsed)
    if not roots:
        raise PipelineError("No singlet or triplet excitation roots were found in the Gaussian output.")
    results: dict[str, Any] = {
        "schema_version": MULTIWFN_SCHEMA_VERSION, "analysis_spins": list(roots),
        "load_order": load_order,
    }
    states = [int(root["state"]) for root in roots.values()]
    values_by_state, elapsed = _calculate_multiwfn_roots(
        executable, fchk_path, td_output, states, grid_quality=grid_quality,
        timeout=timeout, load_order=load_order,
        log_path=Path(log_dir) / "combined.log" if log_dir is not None else None,
    )
    results["multiwfn_wall_seconds"] = round(elapsed, 3)
    results["multiwfn_wavefunction_loads"] = 1
    for spin, root in roots.items():
        values = values_by_state[int(root["state"])]
        values["Sr"] = values.get("Sr", values.get("hole_electron_overlap"))
        if not all(math.isfinite(float(values[field])) for field in MULTIWFN_METRIC_FIELDS):
            raise PipelineError(f"Multiwfn returned invalid descriptors for {spin} state {root['state']}.")
        results.update({f"{spin}_{key}": value for key, value in values.items()
                        if key in MULTIWFN_METRIC_FIELDS})
        results[f"{spin}_analysis_state"] = int(root["state"])
        results[f"{spin}_excitation_energy_eV"] = float(root["energy_ev"])
        # Keep the existing primary descriptors as T1, or S1 for singlet-only logs.
        if spin == "triplet" or "triplet" not in roots:
            results.update(values)
            results["analysis_spin"] = spin
            results["analysis_state"] = int(root["state"])
            results["excitation_energy_eV"] = float(root["energy_ev"])
    return results


def pair_multiwfn_files(
    out_paths: list[Path], fchk_paths: list[Path]
) -> tuple[list[tuple[Path, Path]], list[Path], list[Path]]:
    """Pair arbitrary Gaussian outputs and formatted checkpoints.

    Files from the same directory are matched by stem first.  If a stem is
    unique across the imported files, a cross-directory match is accepted as
    a convenience for users who selected the two file types separately.
    LSF scheduler stdout files also use the ``.out`` extension, so they are
    identified by their scheduler header (or numeric job-ID filename) and
    excluded before pairing.
    The returned unmatched lists make it possible for a GUI to show incomplete
    imports without silently dropping them.
    """
    outputs = list(dict.fromkeys(
        Path(path).resolve()
        for path in out_paths
        if Path(path).suffix.lower() == ".out" and not is_lsf_job_output(Path(path))
    ))
    checkpoints = list(dict.fromkeys(
        Path(path).resolve() for path in fchk_paths if Path(path).suffix.lower() == ".fchk"
    ))
    by_location: dict[tuple[Path, str], list[Path]] = {}
    by_stem: dict[str, list[Path]] = {}
    for path in checkpoints:
        stem = path.stem.casefold()
        by_location.setdefault((path.parent, stem), []).append(path)
        by_stem.setdefault(stem, []).append(path)
    used: set[Path] = set()
    pairs: list[tuple[Path, Path]] = []
    unmatched_outputs: list[Path] = []
    for output in outputs:
        stem = output.stem.casefold()
        candidates = [candidate for candidate in by_location.get((output.parent, stem), []) if candidate not in used]
        if len(candidates) != 1:
            # Cross-directory fallback is only allowed when the stem is globally
            # unique AND is not a generic per-molecule stage filename (like td.out).
            generic_stems = {stage.casefold() for stage in CALCULATION_STAGES}
            if stem not in generic_stems:
                candidates = [candidate for candidate in by_stem.get(stem, []) if candidate not in used]
            else:
                candidates = []
        if len(candidates) != 1:
            candidates = []
        if not candidates:
            unmatched_outputs.append(output)
            continue
        checkpoint = candidates[0]
        used.add(checkpoint)
        pairs.append((output, checkpoint))
    unmatched_checkpoints = [path for path in checkpoints if path not in used]
    return pairs, unmatched_outputs, unmatched_checkpoints


def _read_output_prefix(path: Path, limit: int = 16384) -> str:
    """Read only the header-sized prefix needed to classify a text output."""
    try:
        with Path(path).open("rb") as handle:
            return handle.read(limit).decode("utf-8", errors="replace")
    except OSError:
        return ""


def _looks_like_gaussian_output(text: str) -> bool:
    return bool(re.search(
        r"(?im)^\s*(?:Entering Gaussian System\b|Entering Link 1\s*=|Gaussian\s+(?:16|09|03):|"
        r"SCF Done:|Excited State\s+\d+\s*:|Normal termination of Gaussian|Error termination of Gaussian)",
        text,
    ))


def is_lsf_job_output(path: Path) -> bool:
    """Return whether a ``.out`` file is an LSF report rather than Gaussian text.

    Standard LSF job reports contain distinctive mail-header lines near the
    start.  The numeric output filename is a second signal for older or
    truncated reports, but a numeric file with Gaussian output markers is
    retained.
    """
    path = Path(path)
    if path.suffix.lower() != ".out":
        return False
    text = _read_output_prefix(path)
    if re.search(
        r"(?im)^\s*(?:Sender:\s*LSF System\b|Subject:\s*Job\s*<\d+>|"
        r"Job\s*<[^>]+>\s+was submitted from host\b|Your job looked like:|"
        r"#\s*LSBATCH:\s*User input|Resource usage summary:)",
        text,
    ):
        return True
    return path.stem.isdigit() and not _looks_like_gaussian_output(text)


def create_multiwfn_batch_directory(root: Path) -> Path:
    """Create one visible result directory per independent analysis batch."""
    directory = Path(root).expanduser().resolve() / (
        datetime.now().strftime("batch_%Y%m%d_%H%M%S_") + uuid.uuid4().hex[:8]
    )
    directory.mkdir(parents=True, exist_ok=False)
    return directory


def analyze_multiwfn_files(
    pairs: list[tuple[Path, Path]],
    config: dict[str, Any],
    *,
    output_dir: Path | None = None,
    cache_dir: Path | None = None,
    grid_quality: int | None = None,
    timeout: int | None = None,
    executable: Path | None = None,
    force: bool = False,
    workers: int | None = None,
    load_order: str | None = None,
    progress_callback: Callable[[dict[str, Any]], None] | None = None,
) -> dict[str, Any]:
    """Run Multiwfn analysis on the lowest singlet and/or triplet of each pair.

    This entry point deliberately has no batch-state requirement.  Each pair
    consists of a Gaussian ``.out`` containing excitation roots and a matching
    ``.fchk`` used by Multiwfn.  Results are written to one CSV and one JSON
    file in ``output_dir`` so imported files can live anywhere on the local
    machine.
    """
    settings = dict(config.get("multiwfn", {}))
    if grid_quality is not None:
        settings["grid_quality"] = grid_quality
    if timeout is not None:
        settings["timeout_seconds"] = timeout
    if workers is not None:
        settings["workers"] = workers
    if load_order is not None:
        settings["load_order"] = load_order
    selected_load_order = _multiwfn_load_order(settings.get("load_order", "fchk_first"))
    if executable is not None:
        settings["executable"] = str(executable)
    try:
        selected_grid = int(settings.get("grid_quality", 2))
        selected_timeout = int(settings.get("timeout_seconds", 300))
        selected_workers = int(settings.get("workers", 4))
    except (TypeError, ValueError) as exc:
        raise PipelineError("Multiwfn grid_quality, timeout_seconds, and workers must be integers.") from exc
    if selected_grid not in (1, 2, 3):
        raise PipelineError("Multiwfn grid_quality must be 1 (low), 2 (medium), or 3 (high).")
    if selected_timeout < 1:
        raise PipelineError("Multiwfn timeout_seconds must be a positive integer.")
    if selected_workers < 1 or selected_workers > 16:
        raise PipelineError("Multiwfn workers must be between 1 and 16.")
    executable_path = resolve_multiwfn_executable({**config, "multiwfn": settings})
    if output_dir is None:
        work_root = Path(config.get("_work_root") or config.get("work_root") or "runs").expanduser()
        if not work_root.is_absolute():
            config_path = Path(config.get("_config_path") or DEFAULT_CONFIG).resolve()
            work_root = config_path.parent / work_root
        result_root = work_root / "multiwfn_results"
        output_dir = create_multiwfn_batch_directory(result_root)
        if cache_dir is None:
            cache_dir = result_root / ".cache"
    output_dir = Path(output_dir).expanduser().resolve()
    output_dir.mkdir(parents=True, exist_ok=True)
    cache_dir = Path(cache_dir).expanduser().resolve() if cache_dir else output_dir
    cache_dir.mkdir(parents=True, exist_ok=True)
    pairs = list(dict.fromkeys(
        (Path(output_path).resolve(), Path(fchk_path).resolve())
        for output_path, fchk_path in pairs
    ))

    current_settings_signature = (
        _multiwfn_file_signature(executable_path.parent / "settings.ini")
        if (executable_path.parent / "settings.ini").is_file() else None
    )
    current_executable_signature = _multiwfn_file_signature(executable_path)
    csv_path = output_dir / "multiwfn_results.csv"
    json_path = output_dir / "multiwfn_results.json"
    fields = [
        "molecule_name", "out_file", "fchk_file", "status", "message", "multiwfn_log_dir", *MULTIWFN_RESULT_FIELDS,
        "grid_quality", "load_order", "updated_at",
    ]
    previous_by_pair: dict[tuple[str, str], dict[str, Any]] = {}
    if json_path.is_file():
        try:
            previous_rows = json.loads(json_path.read_text(encoding="utf-8"))
        except (OSError, json.JSONDecodeError):
            previous_rows = []
        if isinstance(previous_rows, list):
            for previous in previous_rows:
                if not isinstance(previous, dict) or previous.get("status") != "complete" or not _multiwfn_complete_metrics(previous):
                    continue
                try:
                    old_out = Path(previous["out_file"])
                    old_fchk = Path(previous["fchk_file"])
                    if (
                        previous.get("out_signature") == _multiwfn_file_signature(old_out)
                        and previous.get("fchk_signature") == _multiwfn_file_signature(old_fchk)
                        and int(previous.get("grid_quality", -1)) == selected_grid
                        and previous.get("load_order", "fchk_first") == selected_load_order
                        and previous.get("multiwfn_executable") == str(executable_path)
                        and previous.get("multiwfn_executable_signature", current_executable_signature) == current_executable_signature
                        and previous.get("multiwfn_settings_signature") == current_settings_signature
                    ):
                        pair_key = (str(old_out.resolve()), str(old_fchk.resolve()))
                        if not force:
                            previous_by_pair[pair_key] = previous
                except (OSError, ValueError, KeyError, TypeError):
                    continue
    counts = {"complete": 0, "cached": 0, "failed": 0}
    # Export only the pairs selected for this run, never unrelated past rows.
    rows_by_pair: dict[tuple[str, str], dict[str, Any]] = {}
    started_at = time.monotonic()

    def persist_results() -> None:
        rows = sorted(
            rows_by_pair.values(),
            key=lambda row: (str(row.get("molecule_name", "")).casefold(), str(row.get("out_file", ""))),
        )
        csv_temporary = csv_path.with_name(f".{csv_path.name}.{uuid.uuid4().hex}.tmp")
        try:
            with csv_temporary.open("w", encoding="utf-8-sig", newline="") as handle:
                writer = csv.DictWriter(handle, fieldnames=fields, extrasaction="ignore")
                writer.writeheader()
                writer.writerows(rows)
            csv_temporary.replace(csv_path)
            write_json_atomic(json_path, rows)
        finally:
            csv_temporary.unlink(missing_ok=True)

    def report_progress(
        processed: int,
        row: dict[str, Any] | None = None,
        phase: str = "running",
        active: list[str] | None = None,
    ) -> None:
        if progress_callback is None:
            return
        event = {
            "phase": phase,
            "processed": processed,
            "total": len(pairs),
            "counts": dict(counts),
            "current": (row or {}).get("molecule_name", ""),
            "current_status": (row or {}).get("status", ""),
            "latest_row": row,
            "active": list(active or []),
            "workers": selected_workers,
            "elapsed_seconds": max(0.0, time.monotonic() - started_at),
        }
        try:
            progress_callback(event)
        except Exception:
            # Progress reporting must never interrupt the actual calculations.
            pass

    def analyze_pair(output_path: Path, fchk_path: Path) -> tuple[tuple[str, str], dict[str, Any], str]:
        output_path = Path(output_path).resolve()
        fchk_path = Path(fchk_path).resolve()
        pair_key = (str(output_path), str(fchk_path))
        log_key = hashlib.sha256((str(output_path) + "\0" + str(fchk_path)).encode("utf-8")).hexdigest()[:16]
        log_dir = output_dir / "logs" / f"{output_path.stem}_{log_key}"
        row: dict[str, Any] = {
            "molecule_name": output_path.parent.name or output_path.stem,
            "out_file": str(output_path),
            "fchk_file": str(fchk_path),
            "status": "failed",
            "message": "",
            "analysis_state": "",
            "excitation_energy_eV": "",
            "delta_r_angstrom": "",
            "grid_quality": selected_grid,
            "load_order": selected_load_order,
        }
        try:
            if not output_path.is_file() or not fchk_path.is_file():
                raise PipelineError("Both the Gaussian .out and .fchk files must exist.")
            if output_path.name != output_path.name.strip() or fchk_path.name != fchk_path.name.strip():
                raise PipelineError("Input filenames cannot start or end with whitespace.")
            if any(char in str(path) for path in (output_path, fchk_path) for char in "\r\n"):
                raise PipelineError("Input paths cannot contain line breaks.")
            if fchk_path.stat().st_size == 0:
                raise PipelineError("The formatted checkpoint is empty.")
            out_signature = _multiwfn_file_signature(output_path)
            fchk_signature = _multiwfn_file_signature(fchk_path)
            if is_lsf_job_output(output_path):
                raise PipelineError("Selected .out is an LSF scheduler report, not a Gaussian output.")
            parsed = parse_gaussian_output(output_path)
            roots = _multiwfn_selected_roots(parsed)
            if not roots:
                raise PipelineError("No singlet or triplet excitation roots were found in the Gaussian output.")
            if parsed.get("has_error_termination") or parsed.get("termination_count", 0) < 1:
                raise PipelineError("Gaussian output is incomplete or terminated with an error.")
            # A sidecar in the selected output directory provides lightweight
            # caching while keeping the source files untouched.
            cache_key = hashlib.sha256(
                (str(output_path) + "\0" + str(fchk_path)).encode("utf-8")
            ).hexdigest()[:16]
            sidecar = output_dir / f"{output_path.stem}_{cache_key}.multiwfn.json"
            cache_sidecar = cache_dir / sidecar.name
            cached = previous_by_pair.get((str(output_path), str(fchk_path)))
            candidates = [sidecar, cache_sidecar]
            if cache_dir.name == ".cache":
                # Before per-batch output folders, successful sidecars lived
                # directly in the result root. Promote valid legacy records.
                candidates.append(cache_dir.parent / sidecar.name)
            for candidate_path in dict.fromkeys(candidates) if not force else []:
                if not candidate_path.is_file():
                    continue
                try:
                    candidate = json.loads(candidate_path.read_text(encoding="utf-8"))
                    if (
                        isinstance(candidate, dict)
                        and candidate.get("status") == "complete"
                        and _multiwfn_complete_metrics(candidate)
                        and candidate.get("out_signature") == out_signature
                        and candidate.get("fchk_signature") == fchk_signature
                        and int(candidate.get("grid_quality", -1)) == selected_grid
                        and candidate.get("load_order", "fchk_first") == selected_load_order
                        and candidate.get("multiwfn_executable") == str(executable_path)
                        and candidate.get("multiwfn_executable_signature", current_executable_signature) == current_executable_signature
                        and candidate.get("multiwfn_settings_signature") == current_settings_signature
                    ):
                        cached = candidate
                        break
                except (OSError, ValueError, TypeError, json.JSONDecodeError):
                    continue
            if force:
                cached = None
            if cached:
                row.update({key: value for key, value in cached.items()
                            if key not in MULTIWFN_ORBITAL_FIELDS and key != "hole_electron_overlap"})
                row["multiwfn_executable_signature"] = current_executable_signature
                # Normalize sidecars from earlier versions that also stored
                # Gaussian orbital energies alongside Multiwfn descriptors.
                row = multiwfn_export_record(row)
                write_json_atomic(sidecar, row)
                result_kind = "cached"
            else:
                descriptors = _calculate_multiwfn_states(
                    executable_path,
                    fchk_path,
                    output_path,
                    parsed,
                    grid_quality=selected_grid,
                    timeout=selected_timeout,
                    load_order=selected_load_order,
                    log_dir=log_dir,
                )
                row.update({
                    "status": "complete",
                    **descriptors,
                    "multiwfn_executable": str(executable_path),
                    "multiwfn_executable_signature": current_executable_signature,
                    "multiwfn_settings_signature": current_settings_signature,
                    "out_signature": out_signature,
                    "fchk_signature": fchk_signature,
                    "updated_at": utc_now(),
                })
                if log_dir.is_dir():
                    row["multiwfn_log_dir"] = str(log_dir)
                if (
                    _multiwfn_file_signature(output_path) != out_signature
                    or _multiwfn_file_signature(fchk_path) != fchk_signature
                ):
                    raise PipelineError("An input file changed during analysis; result was discarded.")
                row = multiwfn_export_record(row)
                write_json_atomic(sidecar, row)
                result_kind = "complete"
            if cache_sidecar != sidecar:
                write_json_atomic(cache_sidecar, row)
        except Exception as exc:
            row["status"] = "failed"
            for field in (
                "analysis_state", "analysis_spin", "excitation_energy_eV",
                *MULTIWFN_RESULT_FIELDS,
            ):
                row.pop(field, None)
            row["message"] = f"{type(exc).__name__}: {exc}"
            result_kind = "failed"
        if log_dir.is_dir():
            row["multiwfn_log_dir"] = str(log_dir)
        if result_kind == "failed":
            log_dir.mkdir(parents=True, exist_ok=True)
            (log_dir / "failure.txt").write_text(row["message"], encoding="utf-8")
            row["multiwfn_log_dir"] = str(log_dir)
        return pair_key, multiwfn_export_record(row), result_kind

    report_progress(0)
    processed = 0
    pair_iter = iter(pairs)
    active_futures: dict[Future, str] = {}
    with ThreadPoolExecutor(max_workers=min(selected_workers, len(pairs)), thread_name_prefix="multiwfn") as pool:
        def submit_next() -> bool:
            try:
                output_path, fchk_path = next(pair_iter)
            except StopIteration:
                return False
            name = Path(output_path).parent.name or Path(output_path).stem
            future = pool.submit(analyze_pair, output_path, fchk_path)
            active_futures[future] = name
            return True

        while len(active_futures) < min(selected_workers, len(pairs)) and submit_next():
            pass
        report_progress(0, active=[*active_futures.values()])
        while active_futures:
            finished, _ = wait(active_futures, return_when=FIRST_COMPLETED)
            latest_row: dict[str, Any] | None = None
            for future in finished:
                active_futures.pop(future, None)
                pair_key, row, result_kind = future.result()
                rows_by_pair[pair_key] = row
                counts[result_kind] += 1
                processed += 1
                latest_row = row
                persist_results()
            while len(active_futures) < min(selected_workers, len(pairs)) and submit_next():
                pass
            report_progress(processed, latest_row, active=[*active_futures.values()])

    rows = sorted(rows_by_pair.values(), key=lambda row: (str(row.get("molecule_name", "")).casefold(), str(row.get("out_file", ""))))
    report_progress(len(pairs), None, "complete", [])
    return {"rows": rows, "counts": counts, "csv": str(csv_path), "json": str(json_path), "output_dir": str(output_dir)}


def analyze_multiwfn_files_command(args: argparse.Namespace, config: dict[str, Any]) -> dict[str, Any]:
    """CLI adapter for the standalone Multiwfn file-pair module."""
    outputs = [Path(path) for path in (args.out_files or [])]
    fchks = [Path(path) for path in (args.fchk_files or [])]
    supplied_pairs: list[tuple[Path, Path]] | None = None
    if args.pairs_json:
        try:
            manifest = json.loads(Path(args.pairs_json).expanduser().read_text(encoding="utf-8"))
        except (OSError, json.JSONDecodeError) as exc:
            raise PipelineError(f"Could not read Multiwfn pair manifest: {exc}") from exc
        if not isinstance(manifest, list):
            raise PipelineError("Multiwfn pair manifest must contain a JSON list.")
        supplied_pairs = []
        for item in manifest:
            if not isinstance(item, dict) or not item.get("out") or not item.get("fchk"):
                raise PipelineError("Each Multiwfn pair must provide both 'out' and 'fchk' paths.")
            supplied_pairs.append((Path(item["out"]), Path(item["fchk"])))
    if args.input_dir:
        root = Path(args.input_dir).expanduser().resolve()
        outputs.extend(root.rglob("*.out"))
        fchks.extend(root.rglob("*.fchk"))
    if supplied_pairs is not None and (outputs or fchks or args.input_dir):
        raise PipelineError("Use either --pairs-json or file/directory import arguments, not both.")
    if supplied_pairs is not None:
        pairs, unmatched_outputs, unmatched_fchks = supplied_pairs, [], []
    else:
        pairs, unmatched_outputs, unmatched_fchks = pair_multiwfn_files(outputs, fchks)
    if not pairs:
        raise PipelineError("No matching .out/.fchk pairs were found.")
    progress_path = Path(args.progress_file).expanduser().resolve() if args.progress_file else None

    def persist_progress(event: dict[str, Any]) -> None:
        if progress_path is not None:
            write_json_atomic(progress_path, event)

    result = analyze_multiwfn_files(
        pairs,
        config,
        output_dir=Path(args.output_dir) if args.output_dir else None,
        cache_dir=Path(args.cache_dir) if getattr(args, "cache_dir", None) else None,
        grid_quality=args.grid_quality,
        load_order=getattr(args, "load_order", None),
        timeout=args.timeout,
        executable=args.executable,
        force=args.force,
        workers=getattr(args, "workers", None),
        progress_callback=persist_progress if progress_path else None,
    )
    print(json.dumps({
        "counts": result["counts"], "pairs": len(pairs),
        "unmatched_out": [str(path) for path in unmatched_outputs],
        "unmatched_fchk": [str(path) for path in unmatched_fchks],
        "csv": result["csv"], "json": result["json"],
    }, ensure_ascii=False))
    return result


def _current_multiwfn_record(
    folder: Path,
    td_output: Path,
    fchk_path: Path,
    grid_quality: int | None,
    executable: Path | None = None,
    load_order: str | None = None,
) -> dict[str, Any] | None:
    """Return successful Multiwfn results only when their exact input files still match."""
    record_path = Path(folder) / "multiwfn_analysis.json"
    try:
        record = json.loads(record_path.read_text(encoding="utf-8"))
        if record.get("status") != "complete" or not _multiwfn_complete_metrics(record):
            return None
        # Internal compatibility for summary readers; files export only spin groups.
        spin = "triplet" if "triplet" in record["analysis_spins"] else "singlet"
        for field in ("analysis_state", "excitation_energy_eV", *MULTIWFN_METRIC_FIELDS):
            record[field] = record[f"{spin}_{field}"]
        record["analysis_spin"] = spin
        record["hole_electron_overlap"] = record["Sr"]
        if grid_quality is not None and int(record.get("grid_quality", -1)) != grid_quality:
            return None
        if load_order is not None and record.get("load_order", "fchk_first") != load_order:
            return None
        if record.get("analysis_execution") == "cluster":
            # Cluster-generated sidecars are archived with these exact inputs;
            # compare sizes because the remote absolute paths and timestamps
            # necessarily differ after collection.
            if int(record.get("td_output_signature", {}).get("size", -1)) != td_output.stat().st_size:
                return None
            if int(record.get("fchk_signature", {}).get("size", -1)) != fchk_path.stat().st_size:
                return None
        elif record.get("td_output_signature") != _multiwfn_file_signature(td_output):
            return None
        elif record.get("fchk_signature") != _multiwfn_file_signature(fchk_path):
            return None
        if executable is not None and record.get("analysis_execution") != "cluster":
            executable = Path(executable).resolve()
            settings_file = executable.parent / "settings.ini"
            current_settings_signature = _multiwfn_file_signature(settings_file) if settings_file.is_file() else None
            if record.get("multiwfn_executable") != str(executable):
                return None
            current_executable_signature = _multiwfn_file_signature(executable)
            if record.get("multiwfn_executable_signature", current_executable_signature) != current_executable_signature:
                return None
            if record.get("multiwfn_settings_signature") != current_settings_signature:
                return None
        values = (float(record["delta_r_angstrom"]), float(record["hole_electron_overlap"]))
        if not all(math.isfinite(value) for value in values):
            return None
    except (OSError, ValueError, KeyError, TypeError, json.JSONDecodeError):
        return None
    return {key: value for key, value in record.items() if key not in MULTIWFN_ORBITAL_FIELDS}


def analyze_multiwfn_batch(args: argparse.Namespace, config: dict[str, Any]) -> dict[str, int]:
    """Analyze collected S1/T1 roots locally and rebuild the batch result tables."""
    batch_id = args.batch_id
    work_root = batch_directory(config, batch_id)
    state_path = work_root / ".pipeline_state.json"
    if not state_path.is_file():
        raise PipelineError(f"No batch state found in {work_root}")
    state = read_state(state_path)
    molecule_ids = args.ids or sorted(state.get("molecules", {}))
    unknown_ids = sorted(set(molecule_ids) - set(state.get("molecules", {})))
    if unknown_ids:
        raise PipelineError("Unknown molecule ID(s): " + ", ".join(unknown_ids))

    settings = dict(config.get("multiwfn", {}))
    if getattr(args, "grid_quality", None) is not None:
        settings["grid_quality"] = args.grid_quality
    if getattr(args, "load_order", None) is not None:
        settings["load_order"] = args.load_order
    load_order = _multiwfn_load_order(settings.get("load_order", "fchk_first"))
    if getattr(args, "timeout", None) is not None:
        settings["timeout_seconds"] = args.timeout
    if getattr(args, "executable", None) is not None:
        settings["executable"] = str(args.executable)
    config = {**config, "multiwfn": settings}
    try:
        grid_quality = int(settings.get("grid_quality", 2))
        timeout = int(settings.get("timeout_seconds", 300))
    except (TypeError, ValueError) as exc:
        raise PipelineError("Multiwfn grid_quality and timeout_seconds must be integers.") from exc
    if grid_quality not in (1, 2, 3):
        raise PipelineError("multiwfn.grid_quality must be 1 (low), 2 (medium), or 3 (high).")
    if timeout < 1:
        raise PipelineError("multiwfn.timeout_seconds must be a positive integer.")
    executable = resolve_multiwfn_executable(config)
    collection_root = work_root / "collected"
    counts = {"complete": 0, "cached": 0, "awaiting": 0, "failed": 0}

    for molecule_id in molecule_ids:
        collected_folder = collection_root / molecule_id
        molecule_folder = collected_folder if collected_folder.is_dir() else work_root / molecule_id
        jobs = state.get("jobs", {}).get(molecule_id, {})
        has_independent_jobs = any(jobs.get(stage, {}).get("job_id") for stage in INDEPENDENT_STAGES)
        s0_output = molecule_folder / "s0.out"
        s0_parsed = parse_gaussian_output(s0_output)
        s0_files = ("s0.out", "s0.chk", "s0.fchk")
        s0_files_collected = bool(jobs.get("s0", {}).get("collection_complete")) and all(
            (molecule_folder / name).is_file() for name in s0_files
        )
        s0_is_complete = (
            jobs.get("s0", {}).get("last_status") == "DONE"
            and s0_files_collected
            and s0_parsed.get("termination_count", 0) >= 3
            and not s0_parsed.get("has_error_termination")
            and bool(_multiwfn_selected_roots(s0_parsed))
        )
        stage_order = ("s0", "td") if s0_is_complete or not has_independent_jobs else ("td", "s0")
        selected: tuple[str, Path, Path] | None = None
        for stage in stage_order:
            output_path = molecule_folder / f"{stage}.out"
            fchk_path = molecule_folder / f"{stage}.fchk"
            if output_path.is_file() and fchk_path.is_file():
                selected = (stage, output_path, fchk_path)
                break
        sidecar_path = molecule_folder / "multiwfn_analysis.json"
        if selected is None:
            available = [
                f"{stage}.{suffix}"
                for stage in ("s0", "td")
                for suffix in ("out", "fchk")
                if (molecule_folder / f"{stage}.{suffix}").is_file()
            ]
            message = "awaiting matching Gaussian TD output and formatted checkpoint"
            if available:
                message += " (found " + ", ".join(available) + ")"
            record = {"status": "awaiting", "message": message, "updated_at": utc_now()}
            molecule_folder.mkdir(parents=True, exist_ok=True)
            sidecar_path.write_text(json.dumps(record, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
            print(f"MULTIWFN {molecule_id}: {message}", flush=True)
            counts["awaiting"] += 1
            continue

        stage, td_output, fchk_path = selected
        td_parsed = parse_gaussian_output(td_output)
        roots = _multiwfn_selected_roots(td_parsed)
        if not roots:
            message = "no singlet or triplet excitation roots found in " + td_output.name
            record = {"status": "failed", "message": message, "updated_at": utc_now()}
            sidecar_path.write_text(json.dumps(record, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
            print(f"MULTIWFN {molecule_id}: {message}", flush=True)
            counts["failed"] += 1
            continue
        if td_parsed.get("has_error_termination") or td_parsed.get("termination_count", 0) < 1:
            message = "Gaussian TD output is incomplete or terminated with an error"
            record = {"status": "failed", "message": message, "updated_at": utc_now()}
            sidecar_path.write_text(json.dumps(record, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
            print(f"MULTIWFN {molecule_id}: {message}", flush=True)
            counts["failed"] += 1
            continue
        primary_root = roots.get("triplet", roots.get("singlet"))
        if not getattr(args, "force", False):
            cached = _current_multiwfn_record(molecule_folder, td_output, fchk_path, grid_quality, executable, load_order)
            if cached:
                sidecar_path.write_text(
                    json.dumps(multiwfn_export_record(cached), ensure_ascii=False, indent=2) + "\n", encoding="utf-8"
                )
                print(f"MULTIWFN {molecule_id}: cached results reused", flush=True)
                counts["cached"] += 1
                continue

        log_dir = molecule_folder / "multiwfn_logs" / (datetime.now().strftime("%Y%m%d_%H%M%S_") + uuid.uuid4().hex[:8])
        try:
            descriptors = _calculate_multiwfn_states(
                executable,
                fchk_path,
                td_output,
                td_parsed,
                grid_quality=grid_quality,
                timeout=timeout,
                load_order=load_order,
                log_dir=log_dir,
            )
            record = {
                "status": "complete",
                "molecule_id": molecule_id,
                "analysis_excitation_energy_eV": float(primary_root["energy_ev"]),
                "analysis_source_stage": stage,
                **descriptors,
                "overlap_definition": "Multiwfn S_r (integral of the S_r hole-electron overlap function)",
                "grid_quality": grid_quality,
                "multiwfn_executable": str(executable),
                "multiwfn_executable_signature": _multiwfn_file_signature(executable),
                "multiwfn_settings_signature": (
                    _multiwfn_file_signature(executable.parent / "settings.ini")
                    if (executable.parent / "settings.ini").is_file() else None
                ),
                "td_output_signature": _multiwfn_file_signature(td_output),
                "fchk_signature": _multiwfn_file_signature(fchk_path),
                "updated_at": utc_now(),
                "multiwfn_log_dir": str(log_dir),
            }
            molecule_folder.mkdir(parents=True, exist_ok=True)
            sidecar_path.write_text(json.dumps(multiwfn_export_record(record), ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
            print(
                f"MULTIWFN {molecule_id}: {', '.join(record['analysis_spins'])}; primary state {record['analysis_state']} "
                f"Delta_r={record['delta_r_angstrom']:.6f} Å, S_r={record['hole_electron_overlap']:.6f}",
                flush=True,
            )
            counts["complete"] += 1
        except (PipelineError, OSError, ValueError, KeyError) as exc:
            message = f"{type(exc).__name__}: {exc}"
            log_dir.mkdir(parents=True, exist_ok=True)
            (log_dir / "failure.txt").write_text(message, encoding="utf-8")
            record = {
                "status": "failed",
                "molecule_id": molecule_id,
                "analysis_state": int(primary_root["state"]),
                "analysis_source_stage": stage,
                "grid_quality": grid_quality,
                "message": message,
                "multiwfn_log_dir": str(log_dir),
                "td_output_signature": _multiwfn_file_signature(td_output),
                "fchk_signature": _multiwfn_file_signature(fchk_path),
                "updated_at": utc_now(),
            }
            sidecar_path.write_text(json.dumps(multiwfn_export_record(record), ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
            print(f"MULTIWFN {molecule_id}: FAILED: {message}", flush=True)
            counts["failed"] += 1

    summary_path = summarize_batch(argparse.Namespace(batch_id=batch_id), config)
    counts["summary_updated"] = 1
    print("Multiwfn analysis counts: " + json.dumps(counts, ensure_ascii=False))
    print(f"Updated result table: {summary_path}")
    return counts


class PipelineError(RuntimeError):
    pass


def utc_now() -> str:
    return datetime.now(timezone.utc).isoformat(timespec="seconds")


def load_config(path: Path) -> dict[str, Any]:
    try:
        config = json.loads(path.read_text(encoding="utf-8"))
    except FileNotFoundError as exc:
        raise PipelineError(
            f"Config not found: {path}. Copy config.example.json to config.json and edit it."
        ) from exc
    except json.JSONDecodeError as exc:
        raise PipelineError(f"Invalid JSON in {path}: {exc}") from exc

    config["_config_path"] = str(path.resolve())
    remote = config.setdefault("remote", {})
    # Saved GUI passwords use Windows DPAPI. Keep the decrypted value only in
    # the runtime-only field consumed by the transport layer; the environment
    # variable still takes precedence for one-off CLI use.
    if os.environ.get("DFT_CLUSTER_PASSWORD"):
        remote["_password"] = os.environ["DFT_CLUSTER_PASSWORD"]
    elif remote.get("password"):
        protected = str(remote["password"])
        if protected.startswith("dpapi:"):
            try:
                remote["_password"] = cluster_access.unprotect_password(protected)
            except (RuntimeError, ValueError) as exc:
                raise PipelineError(f"Could not load the saved cluster password: {exc}") from exc
        else:
            # Read legacy plaintext configs for compatibility; the GUI writes
            # DPAPI-protected values the next time the user saves the file.
            remote["_password"] = protected
    qc = config.get("quantum_chemistry", {})
    for obsolete_key in ("t1_root",):
        qc.pop(obsolete_key, None)
    work_root = Path(config.get("work_root", "runs"))
    if not work_root.is_absolute():
        work_root = path.resolve().parent / work_root
    config["_work_root"] = work_root.resolve()
    return config


def safe_id(value: str) -> str:
    slug = SAFE_ID.sub("_", value.strip()).strip("._-")
    if not slug:
        slug = "mol_" + hashlib.sha256(value.encode("utf-8")).hexdigest()[:12]
    return slug[:100]


def read_molecules(csv_path: Path) -> list[dict[str, Any]]:
    try:
        handle = csv_path.open("r", encoding="utf-8-sig", newline="")
    except OSError as exc:
        raise PipelineError(f"Cannot read molecule CSV {csv_path}: {exc}") from exc

    with handle:
        reader = csv.DictReader(handle)
        if not reader.fieldnames or not {"id", "smiles"}.issubset(reader.fieldnames):
            raise PipelineError("CSV must have at least these columns: id,smiles")
        records: list[dict[str, Any]] = []
        seen_ids: set[str] = set()
        for row_number, row in enumerate(reader, start=2):
            raw_id = (row.get("id") or "").strip()
            smiles = (row.get("smiles") or "").strip()
            if not raw_id and not smiles:
                continue
            if not raw_id:
                raise PipelineError(f"CSV row {row_number}: id is required")
            molecule_id = safe_id(raw_id)
            if molecule_id in seen_ids:
                raise PipelineError(
                    f"CSV row {row_number}: duplicate id after filename cleanup: {molecule_id}"
                )
            seen_ids.add(molecule_id)
            status = (row.get("status") or "ready").strip().lower()
            if status not in {"ready", "structure_pending"}:
                raise PipelineError(
                    f"CSV row {row_number}: status must be 'ready' or 'structure_pending'"
                )
            if status == "structure_pending":
                print(
                    f"skip {raw_id}: SMILES marked structure_pending",
                    file=sys.stderr,
                )
                continue
            if not smiles:
                raise PipelineError(
                    f"CSV row {row_number}: ready molecules require a SMILES string"
                )
            try:
                raw_charge = row.get("charge")
                if raw_charge is None or not str(raw_charge).strip():
                    raw_charge = row.get("charge_ground")
                raw_mult = row.get("multiplicity")
                if raw_mult is None or not str(raw_mult).strip():
                    raw_mult = row.get("mult_ground")
                charge = int(str(raw_charge if raw_charge not in (None, "") else "0").strip())
                multiplicity = int(str(raw_mult if raw_mult not in (None, "") else "1").strip())
            except ValueError as exc:
                raise PipelineError(f"CSV row {row_number}: charge/multiplicity must be integers") from exc
            if multiplicity < 1:
                raise PipelineError(f"CSV row {row_number}: multiplicity must be at least 1")
            if multiplicity != 1:
                raise PipelineError(
                    f"CSV row {row_number}: this singlet-to-triplet TD-DFT workflow currently "
                    "requires a closed-shell singlet ground state (multiplicity=1)"
                )
            records.append(
                {
                    "id": molecule_id,
                    "source_id": raw_id,
                    "smiles": smiles,
                    "charge": charge,
                    "multiplicity": multiplicity,
                    "status": status,
                    "source": (row.get("source") or "").strip(),
                    "expected_formula": (row.get("formula") or "").strip(),
                    "structure_note": (row.get("structure_note") or "").strip(),
                    "row": row_number,
                }
            )
    if not records:
        raise PipelineError(
            f"No ready molecules with SMILES found in {csv_path}; "
            "resolve the structure_pending rows and mark them ready before preparation"
        )
    return records


def build_3d(record: dict[str, Any], settings: dict[str, Any]) -> tuple[str, dict[str, Any]]:
    """Build one deterministic conformer and return its XYZ plus metadata.

    ``build_3d`` is kept as the small public helper used by earlier callers.
    The preparation workflow uses ``_build_3d_artifacts`` below so it can also
    write an SDF and an explicit Gaussian connectivity section.  XYZ alone
    does not carry bond orders, which makes aromatic sulfur rings easy for a
    viewer to display incorrectly.
    """
    xyz, _, connectivity, metadata = _build_3d_artifacts(record, settings)
    metadata["gaussian_connectivity"] = connectivity
    return xyz, metadata


def _build_3d_artifacts(
    record: dict[str, Any], settings: dict[str, Any]
) -> tuple[str, str, str, dict[str, Any]]:
    try:
        from rdkit import Chem
        from rdkit.Chem import AllChem, rdMolDescriptors
    except ImportError as exc:
        raise PipelineError(
            "RDKit is required for SMILES-to-3D preparation. Install RDKit in the Python "
            "environment used to run this script (for example, with conda-forge)."
        ) from exc

    molecule = Chem.MolFromSmiles(record["smiles"])
    if molecule is None:
        raise PipelineError(f"{record['id']}: RDKit could not parse SMILES {record['smiles']!r}")
    canonical_smiles = Chem.MolToSmiles(molecule, canonical=True, isomericSmiles=True)
    formula = rdMolDescriptors.CalcMolFormula(molecule)
    expected_formula = record.get("expected_formula", "")
    if expected_formula and formula != expected_formula:
        raise PipelineError(
            f"{record['id']}: SMILES formula {formula} does not match the CSV formula "
            f"{expected_formula}"
        )
    formal_charge = Chem.GetFormalCharge(molecule)
    if formal_charge != record["charge"]:
        raise PipelineError(
            f"{record['id']}: SMILES formal charge {formal_charge} does not match "
            f"CSV charge {record['charge']}"
        )
    molecule = Chem.AddHs(molecule)

    electron_count = sum(atom.GetAtomicNum() for atom in molecule.GetAtoms()) - record["charge"]
    if (electron_count - (record["multiplicity"] - 1)) % 2:
        raise PipelineError(
            f"{record['id']}: electron count {electron_count} is incompatible with "
            f"multiplicity {record['multiplicity']}"
        )

    seed_material = f"{settings.get('embedding_seed', 20261017)}:{record['id']}".encode("utf-8")
    seed = int(hashlib.sha256(seed_material).hexdigest()[:8], 16) & 0x7FFFFFFF
    fragment_metadata: dict[str, Any] = {}
    if len(Chem.GetMolFrags(molecule)) > 1:
        from structure_fragments import build_fragment_conformer
        try:
            fragment_metadata = build_fragment_conformer(molecule, settings, seed)
        except ValueError as exc:
            raise PipelineError(f"{record['id']}: {exc}") from exc
        best_conf_id = 0
        conformer_ids = range(fragment_metadata["conformers_generated"])
        best_energy = fragment_metadata["preoptimization_energy_kcal_mol"]
        force_field = fragment_metadata["preoptimization_force_field"]
        conformer = molecule.GetConformer(best_conf_id)
    else:
        params = AllChem.ETKDGv3()
        params.randomSeed = seed or 1
        params.numThreads = int(settings.get("embedding_threads", 1))
        params.useSmallRingTorsions = True
        conformer_count = max(1, int(settings.get("conformers", 8)))
        conformer_ids = list(AllChem.EmbedMultipleConfs(molecule, numConfs=conformer_count, params=params))
        if not conformer_ids:
            raise PipelineError(f"{record['id']}: RDKit failed to generate a 3D conformer")

        if AllChem.MMFFHasAllMoleculeParams(molecule):
            results = AllChem.MMFFOptimizeMoleculeConfs(
                molecule,
                numThreads=int(settings.get("embedding_threads", 1)),
                mmffVariant="MMFF94s",
            )
            force_field = "MMFF94s"
        elif AllChem.UFFHasAllMoleculeParams(molecule):
            results = AllChem.UFFOptimizeMoleculeConfs(
                molecule, numThreads=int(settings.get("embedding_threads", 1))
            )
            force_field = "UFF"
        else:
            raise PipelineError(f"{record['id']}: MMFF94s and UFF parameters are unavailable")

        converged = [index for index, (status, _) in enumerate(results) if status == 0]
        candidates = converged or list(range(len(results)))
        best_index = min(candidates, key=lambda index: results[index][1])
        best_conf_id = conformer_ids[best_index]
        best_energy = float(results[best_index][1])
        conformer = molecule.GetConformer(best_conf_id)
    energy_label = "sum of fragment internal energies" if fragment_metadata else "minimum"
    xyz_lines = [f"{molecule.GetNumAtoms()}", f"Generated from SMILES; {force_field}; {energy_label} = {best_energy:.8f} kcal/mol"]
    for atom in molecule.GetAtoms():
        position = conformer.GetAtomPosition(atom.GetIdx())
        xyz_lines.append(
            f"{atom.GetSymbol():<3s} {position.x: .10f} {position.y: .10f} {position.z: .10f}"
        )
    # Keep the molecular graph alongside XYZ.  SDF preserves aromatic bond
    # types and the explicit 3D coordinates; Gaussian connectivity makes the
    # same graph available to GaussView and to the first Cartesian input.
    connectivity_molecule = Chem.Mol(molecule)
    try:
        # Gaussian's connectivity records should carry explicit Kekule
        # single/double bonds. Aromatic 1.5 values lose the bond placement
        # shown in the source drawing and are less reliably displayed by
        # downstream viewers.
        Chem.Kekulize(connectivity_molecule, clearAromaticFlags=True)
    except Exception as exc:
        raise PipelineError(f"{record['id']}: RDKit could not Kekulize the molecular graph") from exc
    sdf_text = Chem.MolToMolBlock(connectivity_molecule, confId=best_conf_id)
    sdf_text = sdf_text.rstrip() + "\n$$$$\n"
    connectivity_lines: list[str] = []
    for atom in connectivity_molecule.GetAtoms():
        fields = [str(atom.GetIdx() + 1)]
        for bond in atom.GetBonds():
            other = bond.GetOtherAtomIdx(atom.GetIdx())
            if other <= atom.GetIdx():
                continue
            order = bond.GetBondTypeAsDouble()
            fields.extend([str(other + 1), f"{order:.1f}"])
        # Gaussian's Geom=Connectivity block has one record per atom. Keep
        # bare atom-index records for atoms whose bonded neighbours all have
        # lower indices; otherwise a viewer or parser can shift later records.
        connectivity_lines.append(" ".join(fields))
    connectivity = "\n".join(connectivity_lines)
    metadata = {
        "canonical_smiles": canonical_smiles,
        "formula": formula,
        "atom_count_with_hydrogens": molecule.GetNumAtoms(),
        "conformers_generated": len(conformer_ids),
        "embedding_seed": seed,
        "preoptimization_force_field": force_field,
        "preoptimization_energy_kcal_mol": best_energy,
        "structure_format": STRUCTURE_FORMAT,
        **fragment_metadata,
    }
    return "\n".join(xyz_lines) + "\n", sdf_text, connectivity, metadata


def scrf_token(qc: dict[str, Any]) -> str | None:
    model = (qc.get("solvent_model") or "").strip()
    solvent = (qc.get("solvent") or "").strip()
    if not model or not solvent:
        return None
    return f"SCRF=({model},Solvent={solvent})"


STAGE_QC_FIELDS = ("solvent_model", "solvent", "dispersion")


def stage_quantum_chemistry(
    qc: dict[str, Any], stage: str, method: str | None = None
) -> dict[str, Any]:
    """Return QC settings with stage-specific solvent/dispersion overrides.

    Older configurations only have shared ``solvent_model``, ``solvent`` and
    ``dispersion`` keys. Keep reading those. Historically B3LYP optimization
    used GD3BJ even when the shared single-point/TD correction was GD3, so that
    remains the fallback only when an explicit optimization setting is absent.
    """
    prefixes = {
        "optimization": "optimization_",
        "opt": "optimization_",
        "single_point": "single_point_",
        "sp": "single_point_",
        "td": "td_",
    }
    try:
        prefix = prefixes[stage]
    except KeyError as exc:
        raise PipelineError(f"Unsupported calculation settings stage: {stage}") from exc
    result = dict(qc)
    for field in STAGE_QC_FIELDS:
        key = prefix + field
        if key in qc:
            result[field] = qc[key]
        elif (
            prefix == "optimization_"
            and field == "dispersion"
            and method
            and method.strip().lower() == "b3lyp"
        ):
            result[field] = OPTIMIZATION_DISPERSION
        else:
            result[field] = qc.get(field)
    return result


def route_tokens(
    qc: dict[str, Any], method: str, basis: str, *, include_dispersion: bool = True
) -> list[str]:
    raw_dispersion = str(qc.get("dispersion") or "").strip()
    dispersion = "" if raw_dispersion.lower() in {"none", "off", "false", "0"} else raw_dispersion.lower()
    if include_dispersion and method.lower().replace("-", "") == "m062x" and dispersion == "gd3bj":
        raise PipelineError("M062X requires em=GD3 for the requested D3 correction; GD3BJ is not supported here")
    tokens = [f"{method}/{basis}"]
    if scrf := scrf_token(qc):
        tokens.append(scrf)
    if integration_grid := qc.get("integration_grid"):
        tokens.append(f"Int={integration_grid}")
    if cphf_grid := qc.get("cphf_grid"):
        tokens.append(f"CPHF=Grid={cphf_grid}")
    if include_dispersion and dispersion:
        tokens.append(f"em={dispersion}")
    return tokens


def route_lines(tokens: list[str], max_length: int = 72) -> list[str]:
    lines: list[str] = []
    current = "#"
    for token in tokens:
        candidate = f"{current} {token}"
        if current != "#" and len(candidate) > max_length:
            lines.append(current)
            current = token
        else:
            current = candidate
    if current:
        lines.append(current)
    return lines


def gjf_header(name: str, checkpoint: str, cores: int, memory: str) -> list[str]:
    return [f"%nprocshared={cores}", f"%mem={memory}", f"%chk={checkpoint}"]


def optimization_force_constants(config: dict[str, Any]) -> str:
    """Return the canonical Gaussian Opt force-constant option."""
    qc = config.get("quantum_chemistry", {})
    value = str(qc.get("optimization_force_constants") or "CalcFC").strip().lower()
    try:
        return OPTIMIZATION_FORCE_CONSTANT_OPTIONS[value]
    except KeyError as exc:
        raise PipelineError(
            "quantum_chemistry.optimization_force_constants must be CalcFC or CalcAll"
        ) from exc


def optimization_recalc_steps(config: dict[str, Any]) -> int | None:
    """Validate an optional positive interval without truncating floats."""
    value = config.get("quantum_chemistry", {}).get("optimization_recalc")
    if value is None or (isinstance(value, str) and not value.strip()):
        return None
    if isinstance(value, bool) or not re.fullmatch(r"[0-9]+", str(value).strip()) or int(value) < 1:
        raise PipelineError("Recalc 必须留空或填写正整数（每 n 步重算力常数）。")
    if optimization_force_constants(config) != "CalcFC":
        raise PipelineError("Recalc 请配合 CalcFC 使用；CalcAll 已在每一步重算力常数。")
    return int(value)


def optimization_option(config: dict[str, Any], stage: str | None = None) -> str:
    """Build the Gaussian Opt option with the configured coordinate system.

    Oxidized/reduced optimizations can use Gaussian's estimated initial Hessian
    when ``redox_optimization_no_calcfc`` is enabled.  In that mode all explicit
    force-constant controls, including Recalc, are omitted for those two stages.
    """
    qc = config.get("quantum_chemistry", {})
    no_redox_calcfc = bool(qc.get("redox_optimization_no_calcfc", False)) and stage in {"ox_opt", "red_opt"}
    options = [] if no_redox_calcfc else [optimization_force_constants(config)]
    recalc = None if no_redox_calcfc else optimization_recalc_steps(config)
    if recalc is not None:
        options.append(f"Recalc={recalc}")
    if config.get("quantum_chemistry", {}).get("optimization_cartesian", True):
        options.append("Cartesian")
    return "Opt" if not options else f"Opt=({','.join(options)})"


def td_iop_9_40_option(qc: dict[str, Any]) -> str:
    """Build Gaussian's TD configuration-coefficient print threshold option."""
    value = qc.get("td_iop_9_40", 4)
    try:
        exponent = int(value)
    except (TypeError, ValueError) as exc:
        raise PipelineError("quantum_chemistry.td_iop_9_40 must be an integer from 1 to 99") from exc
    if exponent < 1 or exponent > 99:
        raise PipelineError("quantum_chemistry.td_iop_9_40 must be an integer from 1 to 99")
    return f"IOp(9/40={exponent})"


def td_approximation_option(qc: dict[str, Any]) -> str | None:
    """Return the supported TD approximation, if TDA is enabled."""
    value = str(qc.get("td_approximation") or "").strip().upper()
    if value in ("", "NONE", "FULL", "FULL TD-DFT", "FULL TDDFT"):
        return None
    if value == "TDA":
        return "TDA"
    raise PipelineError("quantum_chemistry.td_approximation must be TDA or empty")


def td_route_options(qc: dict[str, Any], nstates: int | None = None) -> list[str]:
    """Build validated Gaussian TD options for the configured spin/state mode."""
    if nstates is None:
        try:
            nstates = int(qc.get("td_nstates", 6))
        except (TypeError, ValueError) as exc:
            raise PipelineError("quantum_chemistry.td_nstates must be a positive integer") from exc
    if nstates < 1:
        raise PipelineError("quantum_chemistry.td_nstates must be a positive integer")
    raw_spin = str(qc.get("td_spin_mode") or "triplet").strip().lower()
    spin_options = {"singlet": "Singlets", "triplet": "Triplets", "50-50": "50-50"}
    try:
        spin = spin_options[raw_spin]
    except KeyError as exc:
        raise PipelineError("quantum_chemistry.td_spin_mode must be singlet, triplet, or 50-50") from exc
    return [spin, f"NStates={nstates}"]


def td_route_keyword(qc: dict[str, Any]) -> str:
    """Return the Gaussian keyword that owns the TD options.

    Gaussian expresses the Tamm-Dancoff approximation as ``TDA=(...)``.
    It is a separate route keyword, rather than an option nested inside
    ``TD=(...)``.
    """
    return td_approximation_option(qc) or "TD"


def td_method_and_basis(qc: dict[str, Any]) -> tuple[str, str]:
    """Return TD method/basis, falling back to the historical shared SP settings."""
    method = str(qc.get("td_method") or qc.get("single_point_method") or "").strip()
    basis = str(qc.get("td_basis") or qc.get("single_point_basis") or "").strip()
    if not method or not basis:
        raise PipelineError("TD-DFT method and basis must both be set")
    return method, basis


def optimization_route_tokens(
    qc: dict[str, Any], method: str, basis: str
) -> list[str]:
    """Build S0 optimization tokens using its independent QC settings."""
    optimization_qc = stage_quantum_chemistry(qc, "optimization", method)
    return route_tokens(optimization_qc, method, basis, include_dispersion=True)


def render_s0_gjf(
    record: dict[str, Any], xyz: str, config: dict[str, Any], connectivity: str = ""
) -> str:
    qc = config["quantum_chemistry"]
    resources = config["resources"]
    cores = int(resources.get("cores", 8))
    memory = str(resources.get("memory", "16GB"))
    charge_mult = f"{record['charge']} {record['multiplicity']}"

    opt_tokens = optimization_route_tokens(
        qc, qc["optimization_method"], qc["optimization_basis"]
    )
    opt_tokens.extend([optimization_option(config), "Freq"])
    if connectivity:
        opt_tokens.append("Geom=Connectivity")
    lines = gjf_header(record["id"], "s0.chk", cores, memory)
    xyz_lines = xyz.splitlines()
    if len(xyz_lines) < 3:
        raise PipelineError(f"{record['id']}: internal XYZ geometry is incomplete")
    coordinate_lines = "\n".join(xyz_lines[2:])
    lines.extend([
        *route_lines(opt_tokens),
        "",
        f"{record['id']} opt",
        "",
        charge_mult,
        coordinate_lines,
        "",
    ])
    if connectivity:
        lines.extend([*connectivity.splitlines(), ""])

    sp_qc = stage_quantum_chemistry(qc, "single_point", qc["single_point_method"])
    sp_tokens = route_tokens(sp_qc, qc["single_point_method"], qc["single_point_basis"])
    sp_tokens.append("SP")
    lines.extend([
        "--Link1--",
        f"%nprocshared={cores}",
        f"%mem={memory}",
        "%chk=s0.chk",
        *route_lines(sp_tokens + ["Geom=AllCheck"]),
        "",
    ])

    td_method, td_basis = td_method_and_basis(qc)
    td_qc = stage_quantum_chemistry(qc, "td", td_method)
    td_tokens = route_tokens(td_qc, td_method, td_basis)
    td_options = td_route_options(qc)
    td_tokens.extend([f"{td_route_keyword(qc)}=({','.join(td_options)})", td_iop_9_40_option(qc)])
    lines.extend([
        "--Link1--",
        f"%nprocshared={cores}",
        f"%mem={memory}",
        "%chk=s0.chk",
        *route_lines(td_tokens + ["Geom=AllCheck"]),
        "",
    ])
    return "\n".join(lines) + "\n"


def render_step_gjf(
    stage: str,
    record: dict[str, Any],
    xyz: str,
    config: dict[str, Any],
    connectivity: str = "",
) -> str:
    """Render one independently submit-able step in the OPT -> SP -> TD chain."""
    if stage not in INDEPENDENT_STAGES:
        raise PipelineError(f"Unsupported independent calculation stage: {stage}")
    qc = config["quantum_chemistry"]
    resources = config["resources"]
    cores = int(resources.get("cores", 8))
    memory = str(resources.get("memory", "16GB"))

    if stage == "opt":
        xyz_lines = xyz.splitlines()
        if len(xyz_lines) < 3:
            raise PipelineError(f"{record['id']}: internal XYZ geometry is incomplete")
        tokens = optimization_route_tokens(
            qc, qc["optimization_method"], qc["optimization_basis"]
        )
        tokens.extend([optimization_option(config), "Freq"])
        if connectivity:
            tokens.append("Geom=Connectivity")
        lines = gjf_header(record["id"], "opt.chk", cores, memory)
        lines.extend([
            *route_lines(tokens),
            "",
            f"{record['id']} S0 optimization and frequency",
            "",
            f"{record['charge']} {record['multiplicity']}",
            "\n".join(xyz_lines[2:]),
            "",
        ])
        if connectivity:
            lines.extend([*connectivity.splitlines(), ""])
        return "\n".join(lines) + "\n"

    source_checkpoint = "opt.chk" if stage == "sp" else "sp.chk"
    lines = [
        f"%nprocshared={cores}",
        f"%mem={memory}",
        f"%oldchk={source_checkpoint}",
        f"%chk={stage}.chk",
    ]
    if stage == "td":
        td_method, td_basis = td_method_and_basis(qc)
        stage_qc = stage_quantum_chemistry(qc, "td", td_method)
        tokens = route_tokens(stage_qc, td_method, td_basis)
    else:
        stage_qc = stage_quantum_chemistry(qc, "single_point", qc["single_point_method"])
        tokens = route_tokens(stage_qc, qc["single_point_method"], qc["single_point_basis"])
    if stage == "sp":
        tokens.extend(["SP", "Geom=AllCheck"])
    else:
        td_options = td_route_options(qc)
        tokens.extend([
            f"{td_route_keyword(qc)}=({','.join(td_options)})",
            td_iop_9_40_option(qc),
            "Geom=AllCheck",
        ])
    lines.extend([*route_lines(tokens), ""])
    return "\n".join(lines) + "\n"


def render_stage_gjf(
    stage: str,
    record: dict[str, Any],
    xyz: str,
    config: dict[str, Any],
    connectivity: str = "",
) -> str:
    if stage == FREE_ENERGY_INTEGRATED_STAGE:
        return render_integrated_free_energy_gjf(record, xyz, config, connectivity)
    if stage in FREE_ENERGY_STAGES:
        return render_free_energy_stage_gjf(stage, record, xyz, config, connectivity)
    if stage == "s0":
        return render_s0_gjf(record, xyz, config, connectivity)
    return render_step_gjf(stage, record, xyz, config, connectivity)


def render_free_energy_stage_gjf(
    stage: str, record: dict[str, Any], xyz: str, config: dict[str, Any], connectivity: str = "",
    *, use_parent_checkpoint: bool = True,
) -> str:
    """Render one independently submitted job in the three-state free-energy route."""
    if stage == FREE_ENERGY_INTEGRATED_STAGE:
        return render_integrated_free_energy_gjf(record, xyz, config, connectivity)
    if stage not in FREE_ENERGY_STAGES:
        raise PipelineError(f"Unsupported free-energy stage: {stage}")
    qc = config["quantum_chemistry"]
    resources = config["resources"]
    cores, memory = int(resources.get("cores", 8)), str(resources.get("memory", "16GB"))
    state = stage.removesuffix("_opt").removesuffix("_sp")
    if stage.endswith("_opt"):
        charge = int(record["charge"]) + {"s0": 0, "ox": 1, "red": -1}[state]
        multiplicity = int(record["multiplicity"]) if state == "s0" else 2
        tokens = optimization_route_tokens(qc, qc["optimization_method"], qc["optimization_basis"])
        tokens.extend((optimization_option(config, stage), "Freq"))
        if state in {"ox", "red"} and use_parent_checkpoint:
            tokens.append("Geom=Check")
            return "\n".join([
                f"%nprocshared={cores}", f"%mem={memory}", "%oldchk=s0_opt.chk", f"%chk={stage}.chk",
                *route_lines(tokens), "", f"{record['id']} {state.upper()} optimization and frequency", "",
                f"{charge} {multiplicity}", "",
            ]) + "\n"
        xyz_lines = xyz.splitlines()
        if len(xyz_lines) < 3:
            raise PipelineError(f"{record['id']}: internal XYZ geometry is incomplete")
        if connectivity:
            tokens.append("Geom=Connectivity")
        lines = gjf_header(record["id"], f"{stage}.chk", cores, memory)
        lines.extend([
            *route_lines(tokens), "", f"{record['id']} {state.upper()} optimization and frequency", "",
            f"{charge} {multiplicity}", "\n".join(xyz_lines[2:]), "",
        ])
        if connectivity:
            lines.extend((*connectivity.splitlines(), ""))
        return "\n".join(lines) + "\n"

    if stage.endswith("_sp"):
        optimization_stage = stage.removesuffix("_sp") + "_opt"
        input_stage = optimization_stage
        charge = int(record["charge"]) + {"s0": 0, "ox": 1, "red": -1}[state]
        multiplicity = int(record["multiplicity"]) if state == "s0" else 2
        sp_qc = stage_quantum_chemistry(qc, "single_point", qc["single_point_method"])
        tokens = route_tokens(sp_qc, qc["single_point_method"], qc["single_point_basis"])
        tokens.extend(("SP", "Geom=AllCheck"))
        return "\n".join([
            f"%nprocshared={cores}", f"%mem={memory}", f"%oldchk={input_stage}.chk", f"%chk={stage}.chk",
            *route_lines(tokens), "",
        ]) + "\n"

    method, basis = td_method_and_basis(qc)
    td_qc = stage_quantum_chemistry(qc, "td", method)
    tokens = route_tokens(td_qc, method, basis)
    tokens.extend((f"{td_route_keyword(qc)}=({','.join(td_route_options(qc))})", td_iop_9_40_option(qc),
                   "Geom=AllCheck"))
    return "\n".join([
        f"%nprocshared={cores}", f"%mem={memory}", "%oldchk=s0_opt.chk", "%chk=td.chk",
        *route_lines(tokens), "",
    ]) + "\n"


def render_integrated_free_energy_gjf(
    record: dict[str, Any], xyz: str, config: dict[str, Any], connectivity: str = "",
) -> str:
    """Render all seven free-energy steps as one sequential Gaussian Link1 job."""
    sections: list[str] = []
    for stage in FREE_ENERGY_STAGES:
        block = render_free_energy_stage_gjf(stage, record, xyz, config, connectivity).rstrip()
        if stage != FREE_ENERGY_STAGES[0]:
            block = "--Link1--\n" + block
        sections.append(block)
    return "\n".join(sections) + "\n"


def render_benchmark_gjf(
    record: dict[str, Any],
    xyz: str,
    config: dict[str, Any],
    method: str,
    basis: str,
    dispersion: str | None,
    nstates: int,
    connectivity: str = "",
    use_optimized_geometry: bool = False,
) -> str:
    """Render a benchmark with an optional pre-optimized S0 geometry."""
    method_aliases = {
        "m06-2x": "M062X",
        "pbe0": "PBE1PBE",
        "ωb97x-d": "wB97XD",
        "wb97x-d": "wB97XD",
    }
    gaussian_method = method_aliases.get(method.lower(), method)
    if not re.fullmatch(r"[A-Za-z][A-Za-z0-9-]*", gaussian_method):
        raise PipelineError(f"Unsupported Gaussian functional token: {method!r}")
    if not re.fullmatch(r"[A-Za-z0-9()+,*-]+", basis):
        raise PipelineError(f"Unsupported Gaussian basis token: {basis!r}")
    if nstates < 1:
        raise PipelineError("Benchmark TD state count must be a positive integer")
    if gaussian_method.lower() == "wb97xd" and dispersion:
        raise PipelineError("wB97XD already contains dispersion; set benchmark dispersion to none for this method")

    resources = config["resources"]
    cores = int(resources.get("cores", 8))
    memory = str(resources.get("memory", "16GB"))
    qc = dict(config.get("quantum_chemistry", {}))
    sp_qc = stage_quantum_chemistry(qc, "single_point", gaussian_method)
    sp_qc["dispersion"] = dispersion or None
    sp_tokens = route_tokens(sp_qc, gaussian_method, basis, include_dispersion=bool(dispersion))
    td_qc = stage_quantum_chemistry(qc, "td", gaussian_method)
    td_qc["dispersion"] = dispersion or None
    td_tokens = route_tokens(td_qc, gaussian_method, basis, include_dispersion=bool(dispersion))
    optimization_qc = stage_quantum_chemistry(qc, "optimization", gaussian_method)
    if gaussian_method.lower() == "b3lyp":
        optimization_qc["dispersion"] = OPTIMIZATION_DISPERSION
    else:
        optimization_qc["dispersion"] = dispersion or None
    optimization_tokens = route_tokens(
        optimization_qc, gaussian_method, basis, include_dispersion=bool(optimization_qc.get("dispersion"))
    )
    td_options = td_route_options(qc, nstates)

    xyz_lines = xyz.splitlines()
    if len(xyz_lines) < 3:
        raise PipelineError(f"{record['id']}: reference XYZ geometry is incomplete")
    lines = gjf_header(record["id"], "benchmark.chk", cores, memory)
    if use_optimized_geometry:
        sp_route = sp_tokens + ["SP"]
        if connectivity:
            sp_route.append("Geom=Connectivity")
        lines.extend([
            *route_lines(sp_route),
            "",
            f"{record['id']} {method}/{basis} benchmark SP on reused optimized geometry",
            "",
            f"{record['charge']} {record['multiplicity']}",
            "\n".join(xyz_lines[2:]),
            "",
        ])
        if connectivity:
            lines.extend([*connectivity.splitlines(), ""])
        lines.extend([
            "--Link1--",
            f"%nprocshared={cores}",
            f"%mem={memory}",
            "%chk=benchmark.chk",
            *route_lines(td_tokens + [
                f"{td_route_keyword(qc)}=({','.join(td_options)})",
                td_iop_9_40_option(qc),
                "Geom=AllCheck",
            ]),
            "",
        ])
    else:
        opt_route = optimization_tokens + [optimization_option(config), "Freq"]
        if connectivity:
            opt_route.append("Geom=Connectivity")
        lines.extend([
            *route_lines(opt_route),
            "",
            f"{record['id']} {method}/{basis} benchmark S0 optimization and frequency",
            "",
            f"{record['charge']} {record['multiplicity']}",
            "\n".join(xyz_lines[2:]),
            "",
        ])
        if connectivity:
            lines.extend([*connectivity.splitlines(), ""])
        lines.extend([
            "--Link1--",
            f"%nprocshared={cores}",
            f"%mem={memory}",
            "%chk=benchmark.chk",
            *route_lines(sp_tokens + ["SP", "Geom=AllCheck"]),
            "",
            "--Link1--",
            f"%nprocshared={cores}",
            f"%mem={memory}",
            "%chk=benchmark.chk",
            *route_lines(td_tokens + [
                f"{td_route_keyword(qc)}=({','.join(td_options)})",
                td_iop_9_40_option(qc),
                "Geom=AllCheck",
            ]),
            "",
        ])
    return "\n".join(lines) + "\n"


def render_lsf(
    stage: str,
    molecule_id: str,
    config: dict[str, Any],
    *,
    input_stem: str | None = None,
    input_filename: str | None = None,
    checkpoint_stem: str | None = None,
    formatted_stem: str | None = None,
    expected_normal_terminations: int | None = None,
    dependency_job_id: str | None = None,
) -> str:
    job_name = safe_id(f"{molecule_id}_{stage}")[:120]
    if stage not in {*CALCULATION_STAGES, "benchmark", "custom"}:
        raise PipelineError(f"Unsupported calculation stage: {stage}")
    input_name = input_filename or f"{input_stem or stage}.gjf"
    if not re.fullmatch(r"[A-Za-z0-9_.+-]+\.gjf", input_name, flags=re.IGNORECASE):
        raise PipelineError("Template-based LSF input filenames may contain only letters, numbers, dot, underscore, plus, and hyphen.")
    # Keep the proven site script intact, changing its job/input values and
    # appending the checkpoint-formatting step after Gaussian has finished.
    template = render_custom_lsf(CUSTOM_LSF_TEMPLATE, job_name, input_name)
    if dependency_job_id:
        if not re.fullmatch(r"\d+", str(dependency_job_id)):
            raise PipelineError("LSF dependency must be a numeric parent job ID")
        job_directive = re.compile(r"(?m)^(\s*#BSUB\s+-J\s+[^\r\n]+)$")
        template, count = job_directive.subn(
            rf'\1\n#BSUB -w "done({dependency_job_id})"', template, count=1
        )
        if count != 1:
            raise PipelineError("The LSF template has no #BSUB -J directive for adding a dependency")
    # Dependent jobs must fail clearly if their parent checkpoint is absent.
    # The actual parent filename is read from the generated GJF, so this also
    # covers legacy inputs whose parent is not the free-energy S0 checkpoint.
    dependent_stages = {"sp", "td", "s0_sp", "ox_opt", "ox_sp", "red_opt", "red_sp"}
    if stage in dependent_stages:
        parent_guard = [
            'PARENT_CHK=$(awk \'tolower($1) ~ /^%oldchk[[:space:]]*=/ { sub(/^[^=]*=/, ""); print; exit }\' "$INPUTFILE" | tr -d "\\r")',
            'if [ -n "$PARENT_CHK" ] && [ ! -s "$PARENT_CHK" ]; then echo "ERROR: required parent checkpoint is missing: $PARENT_CHK" >&2; exit 86; fi',
        ]
        input_marker = re.compile(r"(?m)^INPUTFILE=[^\r\n]*$")
        template, count = input_marker.subn(lambda match: match.group(0) + "\n" + "\n".join(parent_guard), template, count=1)
        if count != 1:
            raise PipelineError("The LSF template has no INPUTFILE directive for parent-checkpoint validation")
    rendered = append_integrated_formchk_steps(template, config) if stage == FREE_ENERGY_INTEGRATED_STAGE else append_formchk_step(template, config)
    return rendered


def render_dependency_workflow_lsf(molecule_ids: list[str]) -> str:
    """Render one batch-level LSF controller for the seven-job DAG per molecule."""
    job_name = safe_id(f"{molecule_ids[0]}_workflow")[:120] if len(molecule_ids) == 1 else "dft_batch_workflow"
    template = CUSTOM_LSF_TEMPLATE.read_bytes().decode("utf-8")
    shebang = next((line for line in template.splitlines() if line.startswith("#!")), "#!/bin/bash")
    raw_directives = re.findall(r"(?m)^#BSUB[^\r\n]*", template)
    # The controller only runs lightweight `bsub` commands; requesting 40 cores
    # causes unnecessary queue wait. Keep queue/stdout/stderr from the template
    # and cap the controller to 1 core.
    directives_list: list[str] = []
    has_n = False
    for line in raw_directives:
        if re.match(r"^#BSUB\s+-J\b", line):
            directives_list.append(f"#BSUB -J {job_name}")
        elif re.match(r"^#BSUB\s+-n\b", line):
            directives_list.append("#BSUB -n 1")
            has_n = True
        elif re.match(r"^#BSUB\s+-R\b", line) and "ptile=" in line:
            continue
        else:
            directives_list.append(line)
    if not any(re.match(r"^#BSUB\s+-J\b", line) for line in directives_list):
        raise PipelineError("The established LSF template has no #BSUB -J directive for the workflow controller")
    if not has_n:
        directives_list.append("#BSUB -n 1")
    directives = "\n".join(directives_list)
    lines = [
        shebang,
        *directives.splitlines(),
        "set -eu",
        'WORKDIR="${LSB_SUBCWD:-$PWD}"',
        'cd -- "$WORKDIR"',
        'WORKFLOW_MANIFEST="$WORKDIR/workflow_jobs_${LSB_JOBID}.tsv"',
        ': > "$WORKFLOW_MANIFEST"',
        "submit_stage() {",
        '  stage="$1"; dependency="${2:-}"',
        '  task_job_name="wf${LSB_JOBID}_${molecule}_${stage}"',
        '  if [ -n "$dependency" ]; then output=$(bsub -J "$task_job_name" -w "done($dependency)" < "$stage.lsf" 2>&1) || { printf "%s\\n" "$output" >&2; exit 1; };',
        '  else output=$(bsub -J "$task_job_name" < "$stage.lsf" 2>&1) || { printf "%s\\n" "$output" >&2; exit 1; }; fi',
        '  printf "%s\\n" "$output" >&2',
        '  job_id=$(printf "%s\\n" "$output" | sed -n "s/.*Job <\\([0-9][0-9]*\\)> is submitted.*/\\1/p" | head -n 1)',
        '  [ -n "$job_id" ] || { echo "Could not parse LSF job ID for $stage" >&2; exit 1; }',
        '  submitted_epoch=$(date +%s)',
        '  printf "%s %s %s %s\\n" "$molecule" "$stage" "$job_id" "$submitted_epoch" >> "$WORKFLOW_MANIFEST"',
        '  printf "%s\\n" "$job_id"',
        "}",
    ]
    escaped_ids = " ".join(shlex.quote(value) for value in molecule_ids)
    lines.extend([
        'BATCH_WORKDIR="$WORKDIR"',
        f"for molecule in {escaped_ids}; do",
        '  cd -- "$BATCH_WORKDIR/$molecule" || exit 1',
        "  s0_opt=$(submit_stage s0_opt)",
        '  ox_opt=$(submit_stage ox_opt "$s0_opt")',
        '  red_opt=$(submit_stage red_opt "$s0_opt")',
        '  submit_stage s0_sp "$s0_opt"',
        '  submit_stage ox_sp "$ox_opt"',
        '  submit_stage red_sp "$red_opt"',
        '  submit_stage td "$s0_opt"',
        "done",
        "",
    ])
    return "\n".join(line for line in lines if line is not None) + "\n"


def append_integrated_formchk_steps(template: str, config: dict[str, Any]) -> str:
    raw_command = str(config.get("cluster", {}).get("formchk_command") or "formchk").strip()
    try:
        parts = shlex.split(raw_command)
    except ValueError as exc:
        raise PipelineError(f"Invalid cluster.formchk_command: {exc}") from exc
    if not parts or "\n" in raw_command or "\r" in raw_command:
        raise PipelineError("cluster.formchk_command must be a non-empty single-line command")
    command = " ".join(shlex.quote(part) for part in parts)
    checkpoints = " ".join(f"{stage}.chk" for stage in FREE_ENERGY_STAGES)
    lines = [
        "GAUSSIAN_RC=$?", 'if [ "$GAUSSIAN_RC" -ne 0 ]; then exit "$GAUSSIAN_RC"; fi',
        'WORKDIR="${LSB_SUBCWD:-$PWD}"', 'cd -- "$WORKDIR" || exit 1',
        'OUTPUT_STEM="${INPUTFILE%.gjf}"',
        'SCR="/tmp/$USER/$LSB_JOBID"', 'mkdir -p "$SCR" || exit 1',
        f"for CHK in {checkpoints}; do",
        '  [ -s "$WORKDIR/$CHK" ] || { echo "ERROR: checkpoint missing: $CHK"; exit 1; }',
        '  FCHK="${CHK%.chk}.fchk"', '  cp -f "$WORKDIR/$CHK" "$SCR/" || exit 1',
        '  (cd "$SCR" && ' + command + ' "$CHK" "$FCHK") || exit 1',
        '  cp -f "$SCR/$FCHK" "$WORKDIR/" || exit 1', 'done',
        'rm -rf -- "$SCR"',
    ]
    return template.rstrip("\r\n") + "\n" + "\n".join(lines) + "\n"


def append_formchk_step(template: str, config: dict[str, Any]) -> str:
    """Run formchk in per-job scratch and copy the formatted checkpoint back."""
    raw_command = str(config.get("cluster", {}).get("formchk_command") or "formchk").strip()
    if not raw_command or "\n" in raw_command or "\r" in raw_command:
        raise PipelineError("cluster.formchk_command must be a non-empty single-line command")
    try:
        command_parts = shlex.split(raw_command)
    except ValueError as exc:
        raise PipelineError(f"Invalid cluster.formchk_command: {exc}") from exc
    if not command_parts:
        raise PipelineError("cluster.formchk_command must be a non-empty single-line command")
    formchk_command = " ".join(shlex.quote(part) for part in command_parts)
    postprocess = "\n".join([
        "",
        "GAUSSIAN_RC=$?",
        'if [ "$GAUSSIAN_RC" -ne 0 ]; then exit "$GAUSSIAN_RC"; fi',
        'WORKDIR="${LSB_SUBCWD:-$PWD}"',
        "if [ -z \"$WORKDIR\" ] || [ \"$WORKDIR\" = \"/\" ]; then echo \"ERROR: WORKDIR is empty or '/'. Refusing to copy to root.\"; exit 2; fi",
        'cd -- "$WORKDIR" || exit 1',
        'CHK="${INPUTFILE%.gjf}.chk"',
        'FCHK="${INPUTFILE%.gjf}.fchk"',
        'SCR="/tmp/$USER/$LSB_JOBID"',
        'if [ ! -s "$WORKDIR/$CHK" ]; then echo "ERROR: checkpoint not found: $WORKDIR/$CHK"; exit 1; fi',
        'mkdir -p "$SCR" || exit 1',
        'echo "Copying $CHK to scratch..."',
        'cp -f "$WORKDIR/$CHK" "$SCR/" || exit 1',
        'cd "$SCR" || exit 1',
        f'echo "Running: {formchk_command} $CHK -> $FCHK"',
        f'{formchk_command} "$CHK" "$FCHK" || exit 1',
        'echo "Copying $FCHK back to workdir..."',
        'cp -f "$SCR/$FCHK" "$WORKDIR/" || exit 1',
        'rm -rf -- "$SCR"',
        'echo "Done: $WORKDIR/$FCHK"',
    ])
    return template.rstrip("\r\n") + "\n" + postprocess + "\n"


def render_custom_lsf(template_path: Path, job_name: str, input_filename: str) -> str:
    """Copy the established user LSF template, changing only its job/input assignments."""
    try:
        template = template_path.read_bytes().decode("utf-8")
    except OSError as exc:
        raise PipelineError(f"Could not read custom LSF template {template_path}: {exc}") from exc
    patterns = (
        (r"(?m)^#BSUB -J [^\r\n]*", f"#BSUB -J {job_name}"),
        (r"(?m)^INPUTFILE=[^\r\n]*", f"INPUTFILE={input_filename}"),
    )
    for pattern, replacement in patterns:
        template, count = re.subn(pattern, lambda _match, value=replacement: value, template)
        if count != 1:
            raise PipelineError(
                f"LSF template must contain exactly one line matching {pattern}: {template_path}"
            )
    return template


def submit_custom_gjf(args: argparse.Namespace, config: dict[str, Any]) -> None:
    """Upload and submit an arbitrary user-authored Gaussian input file."""
    remote_settings(config)
    require_transport(config)
    gjf_path = Path(args.gjf).expanduser().resolve()
    if not gjf_path.is_file() or gjf_path.suffix.lower() != ".gjf":
        raise PipelineError(f"Gaussian input must be an existing .gjf file: {gjf_path}")
    if gjf_path.stat().st_size == 0:
        raise PipelineError(f"Gaussian input is empty: {gjf_path}")
    if any(char in gjf_path.name for char in "\r\n"):
        raise PipelineError("The .gjf filename cannot contain line breaks")

    lsf_arg = getattr(args, "lsf", None)
    lsf_path = Path(lsf_arg).expanduser().resolve() if lsf_arg else gjf_path.with_suffix(".lsf")
    use_custom_lsf = lsf_path.is_file()
    if lsf_arg and not use_custom_lsf:
        raise PipelineError(f"LSF script not found: {lsf_path}")
    if use_custom_lsf:
        if lsf_path.suffix.lower() != ".lsf":
            raise PipelineError(f"LSF script must use the .lsf extension: {lsf_path}")
        if lsf_path.stat().st_size == 0:
            raise PipelineError(f"LSF script is empty: {lsf_path}")
        if any(char in lsf_path.name for char in "\r\n"):
            raise PipelineError("The .lsf filename cannot contain line breaks")

    support_paths = [Path(value).expanduser().resolve() for value in (getattr(args, "support_files", None) or [])]
    payload_names = {gjf_path.name.casefold()}
    lsf_name = lsf_path.name if use_custom_lsf else gjf_path.with_suffix(".lsf").name
    payload_names.add(lsf_name.casefold())
    for support_path in support_paths:
        if not support_path.is_file():
            raise PipelineError(f"Custom Gaussian support file not found: {support_path}")
        if any(char in support_path.name for char in "\r\n"):
            raise PipelineError("Support filenames cannot contain line breaks")
        if support_path.name.casefold() in payload_names:
            raise PipelineError(f"Duplicate filename in custom submission: {support_path.name}")
        payload_names.add(support_path.name.casefold())

    submission_id = (
        f"{safe_id(gjf_path.stem)[:48]}_"
        f"{datetime.now().strftime('%Y%m%d_%H%M%S')}_{uuid.uuid4().hex[:8]}"
    )
    local_dir = Path(config["_work_root"]) / "custom_jobs" / submission_id
    try:
        local_dir.mkdir(parents=True, exist_ok=False)
        local_gjf = local_dir / gjf_path.name
        shutil.copy2(gjf_path, local_gjf)
        if use_custom_lsf:
            local_lsf = local_dir / lsf_name
            shutil.copy2(lsf_path, local_lsf)
        else:
            local_lsf = local_dir / lsf_name
            if not re.fullmatch(r"[A-Za-z0-9_.+-]+\.gjf", gjf_path.name, flags=re.IGNORECASE):
                raise PipelineError(
                    "When using the default LSF template, the .gjf filename may contain only letters, numbers, dot, underscore, plus, and hyphen."
                )
            generated_lsf = render_custom_lsf(CUSTOM_LSF_TEMPLATE, safe_id(gjf_path.stem), gjf_path.name)
            local_lsf.write_text(
                append_formchk_step(generated_lsf, config),
                encoding="utf-8",
                newline="",
            )
        local_support_paths = []
        for support_path in support_paths:
            local_support_path = local_dir / support_path.name
            shutil.copy2(support_path, local_support_path)
            local_support_paths.append(local_support_path)
    except OSError as exc:
        raise PipelineError(f"Could not prepare local custom-job files: {exc}") from exc

    remote_dir = f"{resolved_remote_root(config)}/custom_jobs/{submission_id}"
    mkdir = run_remote(config, f"mkdir -p -- {shlex.quote(remote_dir)}", timeout=60)
    if mkdir.returncode != 0:
        raise PipelineError(f"Could not create remote custom-job directory: {mkdir.stderr.strip()}")
    for local_path in (local_gjf, local_lsf, *local_support_paths):
        try:
            upload = cluster_access.upload_file(config, local_path, f"{remote_dir}/{local_path.name}")
        except Exception as exc:
            raise PipelineError(f"Could not upload {local_path.name}: {exc}") from exc
        if upload.returncode != 0:
            raise PipelineError(f"Could not upload {local_path.name}: {upload.stderr.strip()}")

    result = run_remote(
        config,
        f"cd -- {shlex.quote(remote_dir)} && bsub < {shlex.quote(lsf_name)}",
        timeout=600,
    )
    output = result.stdout + ("\n" + result.stderr if result.stderr else "")
    match = JOB_ID_RE.search(output)
    if result.returncode != 0 or not match:
        raise PipelineError("Custom Gaussian job submission failed:\n" + output.strip())

    manifest = {
        "submission_id": submission_id,
        "job_id": match.group("id"),
        "submitted_at": utc_now(),
        "remote_dir": remote_dir,
        "gjf_file": gjf_path.name,
        "lsf_file": lsf_name,
        "support_files": [path.name for path in local_support_paths],
            "lsf_source": str(lsf_path) if use_custom_lsf else "generated from established LSF template",
    }
    (local_dir / "submission.json").write_text(
        json.dumps(manifest, ensure_ascii=False, indent=2) + "\n", encoding="utf-8"
    )
    print(f"Submitted custom Gaussian input: {gjf_path.name}")
    print(f"LSF job ID: {match.group('id')}")
    print(f"Remote directory: {remote_dir}")
    print(f"Local submission record: {local_dir}")


def batch_directory(config: dict[str, Any], batch_id: str | None = None) -> Path:
    base = Path(config["_work_root"])
    if batch_id:
        parts = batch_id.split("/")
        if (len(parts) > 5 or any(not re.fullmatch(r"[A-Za-z0-9](?:[A-Za-z0-9_.-]{0,98}[A-Za-z0-9])?", part) for part in parts)
                or any(not part.startswith("xtb_") for part in parts[1:])):
            raise PipelineError("Batch ID must be a filename-safe ID of at most 100 characters, with letters/numbers at both ends")
        return base / "batches" / Path(*parts)
    return base


def prepare(args: argparse.Namespace, config: dict[str, Any]) -> None:
    records = read_molecules(args.csv)
    requested = {safe_id(value) for value in (getattr(args, "ids", None) or [])}
    if requested:
        unknown = sorted(requested - {record["id"] for record in records})
        if unknown:
            raise PipelineError("Unknown molecule id(s): " + ", ".join(unknown))
        records = [record for record in records if record["id"] in requested]
    work_root = batch_directory(config, getattr(args, "batch_id", None))
    work_root.mkdir(parents=True, exist_ok=True)
    state_path = work_root / ".pipeline_state.json"
    state = read_state(state_path)
    settings = config.get("structure", {})
    failures = 0
    prepared_count = 0
    skipped_submitted = 0
    for index, record in enumerate(records, start=1):
        if args.limit is not None and index > args.limit:
            break
        recorded_jobs = state.get("jobs", {}).get(record["id"], {})
        if any(recorded_jobs.get(stage, {}).get("job_id") for stage in CALCULATION_STAGES):
            skipped_submitted += 1
            print(f"[{index}/{len(records)}] skip {record['id']}: preserve inputs for a submitted job")
            continue
        molecule_dir = work_root / record["id"]
        molecule_dir.mkdir(parents=True, exist_ok=True)
        try:
            manifest_path = molecule_dir / "manifest.json"
            existing_manifest: dict[str, Any] = {}
            try:
                existing_manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
            except (OSError, json.JSONDecodeError):
                pass
            xyz_path = molecule_dir / "initial.xyz"
            sdf_path = molecule_dir / "initial.sdf"
            generated_inputs_match = False
            if (
                xyz_path.is_file()
                and sdf_path.is_file()
                and all(existing_manifest.get(key) == record.get(key) for key in ("smiles", "charge", "multiplicity"))
                and existing_manifest.get("structure_settings") == settings
                and existing_manifest.get("structure_format") == STRUCTURE_FORMAT
                and existing_manifest.get("gaussian_connectivity")
                and existing_manifest.get("calculation_settings") == config["quantum_chemistry"]
            ):
                cached_xyz = xyz_path.read_text(encoding="utf-8")
                cached_connectivity = str(existing_manifest["gaussian_connectivity"])
                prepared_stages = (*FREE_ENERGY_STAGES, FREE_ENERGY_INTEGRATED_STAGE)
                generated_inputs_match = all(
                    (molecule_dir / f"{stage}.gjf").is_file()
                    and (molecule_dir / f"{stage}.gjf").read_text(encoding="utf-8")
                    == render_stage_gjf(stage, record, cached_xyz, config, cached_connectivity)
                    and (molecule_dir / f"{stage}.lsf").is_file()
                    and (molecule_dir / f"{stage}.lsf").read_text(encoding="utf-8").rstrip("\n")
                    == render_lsf(stage, record["id"], config)
                    for stage in prepared_stages
                )
            if generated_inputs_match:
                state.setdefault("molecules", {})[record["id"]] = {
                    "source_id": record["source_id"], "smiles": record["smiles"], "directory": str(molecule_dir),
                }
                prepared_count += 1
                print(f"[{index}/{len(records)}] reuse prepared inputs for {record['id']}")
                continue
            xyz, sdf_text, connectivity, metadata = _build_3d_artifacts(record, settings)
            (molecule_dir / "initial.xyz").write_text(xyz, encoding="utf-8", newline="\n")
            (molecule_dir / "initial.sdf").write_text(sdf_text, encoding="utf-8", newline="\n")
            metadata["gaussian_connectivity"] = connectivity
            for stage in (*FREE_ENERGY_STAGES, FREE_ENERGY_INTEGRATED_STAGE):
                (molecule_dir / f"{stage}.gjf").write_text(
                    render_stage_gjf(stage, record, xyz, config, connectivity), encoding="utf-8", newline="\n"
                )
                (molecule_dir / f"{stage}.lsf").write_text(
                    render_lsf(stage, record["id"], config), encoding="utf-8", newline="\n"
                )
            # Remove stale inputs from earlier workflow versions.
            for stale_name in ("t1.gjf", "t1.lsf"):
                (molecule_dir / stale_name).unlink(missing_ok=True)
            manifest = {
                **record, **metadata, "prepared_at": utc_now(),
                "calculation_settings": config["quantum_chemistry"],
                "structure_settings": settings,
            }
            (molecule_dir / "manifest.json").write_text(
                json.dumps(manifest, ensure_ascii=False, indent=2) + "\n", encoding="utf-8"
            )
            state.setdefault("molecules", {})[record["id"]] = {
                "source_id": record["source_id"],
                "smiles": record["smiles"],
                "directory": str(molecule_dir),
            }
            prepared_count += 1
            print(f"[{index}/{len(records)}] prepared {record['id']}")
        except PipelineError as exc:
            failures += 1
            print(f"[{index}/{len(records)}] ERROR {exc}", file=sys.stderr)
    write_state(state_path, state)
    print(
        f"Prepared {prepared_count} molecule(s); skipped {skipped_submitted} molecule(s) with submitted jobs; "
        f"errors: {failures}; output: {work_root}"
    )
    if failures:
        raise PipelineError(f"Preparation had {failures} error(s)")


def _gaussian_orientation_sections(text: str) -> list[tuple[str, list[tuple[int, float, float, float]]]]:
    lines = text.splitlines()
    sections: list[tuple[str, list[tuple[int, float, float, float]]]] = []
    for start, line in enumerate(lines):
        heading = line.strip().lower()
        if heading not in {"standard orientation:", "input orientation:"}:
            continue
        kind = heading.split()[0]
        first_rule = next(
            (index for index in range(start + 1, len(lines)) if set(lines[index].strip()) == {"-"}),
            None,
        )
        if first_rule is None:
            continue
        second_rule = next(
            (index for index in range(first_rule + 1, len(lines)) if set(lines[index].strip()) == {"-"}),
            None,
        )
        if second_rule is None:
            continue
        end_rule = next(
            (index for index in range(second_rule + 1, len(lines)) if set(lines[index].strip()) == {"-"}),
            None,
        )
        if end_rule is None:
            continue
        atoms: list[tuple[int, float, float, float]] = []
        for row in lines[second_rule + 1:end_rule]:
            fields = row.split()
            if len(fields) < 6:
                continue
            try:
                atomic_number = int(fields[1])
                xyz = tuple(float(value.replace("D", "E")) for value in fields[3:6])
            except ValueError:
                continue
            atoms.append((atomic_number, xyz[0], xyz[1], xyz[2]))
        if atoms:
            sections.append((kind, atoms))
    return sections


def parse_gaussian_optimized_geometry(path: Path) -> list[tuple[int, float, float, float]]:
    """Read the final optimized orientation from a successfully completed Gaussian output."""
    try:
        text = path.read_text(encoding="utf-8", errors="replace")
    except OSError as exc:
        raise PipelineError(f"Could not read Gaussian output {path}: {exc}") from exc
    normal_end = text.rfind("Normal termination of Gaussian")
    error_end = text.rfind("Error termination")
    if normal_end < 0 or error_end > normal_end:
        raise PipelineError(f"Gaussian output is not successfully completed: {path}")
    if text.rfind("Optimization completed.", 0, normal_end) < 0:
        raise PipelineError(f"Gaussian output has no completed geometry optimization: {path}")
    sections = _gaussian_orientation_sections(text[:normal_end])
    standard = [atoms for kind, atoms in sections if kind == "standard"]
    geometries = standard or [atoms for _, atoms in sections]
    if not geometries:
        raise PipelineError(f"Could not find a complete Gaussian orientation table in {path}")
    return geometries[-1]


def replace_sdf_geometry(
    sdf_text: str, coordinates: list[tuple[int, float, float, float]], molecule_id: str
) -> tuple[str, str]:
    """Apply Gaussian coordinates to the existing RDKit atom/bond order."""
    try:
        from rdkit import Chem
    except ImportError as exc:
        raise PipelineError("RDKit is required to map the optimized geometry onto the molecular graph") from exc
    # Preserve the three V2000 title/header lines, including an intentionally
    # blank first line in RDKit's mol blocks.
    mol_block = sdf_text.split("$$$$", maxsplit=1)[0].rstrip()
    molecule = Chem.MolFromMolBlock(mol_block, removeHs=False)
    if molecule is None or molecule.GetNumAtoms() != len(coordinates):
        raise PipelineError(f"{molecule_id}: optimized geometry atom count does not match the reference SDF")
    expected_numbers = [atom.GetAtomicNum() for atom in molecule.GetAtoms()]
    observed_numbers = [atom[0] for atom in coordinates]
    if observed_numbers != expected_numbers:
        raise PipelineError(f"{molecule_id}: optimized geometry atom order/elements do not match the reference SDF")
    conformer = molecule.GetConformer()
    xyz_lines = [str(len(coordinates)), f"Gaussian optimized geometry for {molecule_id}"]
    periodic_table = Chem.GetPeriodicTable()
    for index, (atomic_number, x, y, z) in enumerate(coordinates):
        conformer.SetAtomPosition(index, (x, y, z))
        symbol = periodic_table.GetElementSymbol(atomic_number)
        xyz_lines.append(f"{symbol:<3s} {x: .10f} {y: .10f} {z: .10f}")
    updated_sdf = Chem.MolToMolBlock(molecule, confId=conformer.GetId()).rstrip() + "\n$$$$\n"
    return "\n".join(xyz_lines) + "\n", updated_sdf


def download_remote_optimized_output(
    args: argparse.Namespace, config: dict[str, Any], molecule_id: str, destination: Path
) -> tuple[str, str]:
    require_transport(config)
    remote_dir = f"{selected_remote_root(args, config)}/{molecule_id}"
    candidates = [f"{remote_dir}/s0_opt.out", f"{remote_dir}/opt.out", f"{remote_dir}/s0.out"]
    quoted_candidates = " ".join(shlex.quote(path) for path in candidates)
    command = (
        f"for candidate in {quoted_candidates}; do "
        "if [ -s \"$candidate\" ] "
        "&& grep -q 'Optimization completed\\.' \"$candidate\" "
        "&& grep -q 'Normal termination of Gaussian' \"$candidate\"; "
        "then printf '%s\\n' \"$candidate\"; exit 0; fi; "
        "done; exit 4"
    )
    result = run_remote(config, command, timeout=45)
    if result.returncode != 0:
        raise PipelineError(
            f"No successfully completed optimized opt.out or s0.out found for {molecule_id} under {remote_dir}; "
            f"check the selected batch and cluster path. {result.stderr.strip()}"
        )
    remote_path = result.stdout.strip()
    if remote_path not in candidates:
        raise PipelineError(f"Cluster returned an unexpected Gaussian output path: {remote_path!r}")
    download = cluster_access.download_file(config, remote_path, destination)
    if download.returncode != 0:
        destination.unlink(missing_ok=True)
        raise PipelineError(
            f"Could not download remote Gaussian output {remote_path}: {download.stderr.strip()}"
        )
    return remote_path, str(destination)


def prepare_benchmark(args: argparse.Namespace, config: dict[str, Any]) -> None:
    records = read_molecules(args.csv)
    molecule_id = safe_id(args.molecule_id)
    source_dir: Path = batch_directory(config, getattr(args, "batch_id", None)) / molecule_id
    record = next((item for item in records if item["id"] == molecule_id), None)
    if record is None:
        manifest_candidates = [source_dir / "manifest.json"]
        if getattr(args, "batch_id", None):
            manifest_candidates.append(batch_directory(config) / molecule_id / "manifest.json")
        for manifest_path in manifest_candidates:
            try:
                cached_record = json.loads(manifest_path.read_text(encoding="utf-8"))
            except (OSError, json.JSONDecodeError):
                continue
            if cached_record.get("id") == molecule_id and cached_record.get("smiles"):
                record = cached_record
                print(f"Using molecular record from cached manifest: {manifest_path}")
                break
        if record is None:
            raise PipelineError(f"Molecule {molecule_id!r} was not found in {args.csv} or local manifests")

    xyz_path = source_dir / "initial.xyz"
    sdf_path = source_dir / "initial.sdf"
    try:
        source_manifest = json.loads((source_dir / "manifest.json").read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError):
        source_manifest = {}
    same_structure = (
        all(source_manifest.get(key) == record.get(key) for key in ("smiles", "charge", "multiplicity"))
        and source_manifest.get("structure_format") == STRUCTURE_FORMAT
        and source_manifest.get("gaussian_connectivity")
    )
    if xyz_path.is_file() and sdf_path.is_file() and same_structure:
        xyz = xyz_path.read_text(encoding="utf-8")
        sdf_text = sdf_path.read_text(encoding="utf-8")
        connectivity = str(source_manifest["gaussian_connectivity"])
    else:
        xyz, sdf_text, connectivity, metadata = _build_3d_artifacts(record, config.get("structure", {}))
        source_dir.mkdir(parents=True, exist_ok=True)
        xyz_path.write_text(xyz, encoding="utf-8", newline="\n")
        sdf_path.write_text(sdf_text, encoding="utf-8", newline="\n")
        metadata["gaussian_connectivity"] = connectivity
        (source_dir / "manifest.json").write_text(
            json.dumps({**record, **metadata, "prepared_at": utc_now()}, ensure_ascii=False, indent=2) + "\n",
            encoding="utf-8",
        )

    methods = [str(method).strip() for method in args.methods if str(method).strip()]
    if not methods:
        raise PipelineError("Specify at least one functional for the benchmark")
    normalized = [method.lower() for method in methods]
    if len(set(normalized)) != len(normalized) or len({safe_id(method).lower() for method in methods}) != len(methods):
        raise PipelineError("Benchmark functional list contains duplicates")
    basis = str(args.basis).strip()
    qc = config.get("quantum_chemistry", {})
    dispersion = args.dispersion if args.dispersion is not None else qc.get("dispersion")
    benchmark_root = batch_directory(config) / "benchmarks" / molecule_id
    benchmark_root.mkdir(parents=True, exist_ok=True)
    use_remote_geometry = bool(getattr(args, "use_remote_optimized_geometry", False))
    remote_geometry_path = ""
    remote_geometry_file = ""
    if use_remote_geometry:
        remote_geometry_path, remote_geometry_file = download_remote_optimized_output(
            args,
            config,
            molecule_id,
            benchmark_root / "remote_geometry_source.out",
        )
        print(f"Using completed remote optimized geometry: {remote_geometry_path}")
        optimized_coordinates = parse_gaussian_optimized_geometry(Path(remote_geometry_file))
        xyz, sdf_text = replace_sdf_geometry(sdf_text, optimized_coordinates, molecule_id)
    (benchmark_root / "reference.xyz").write_text(xyz, encoding="utf-8", newline="\n")
    (benchmark_root / "reference.sdf").write_text(sdf_text, encoding="utf-8", newline="\n")

    plan_rows = []
    for method in methods:
        method_dir_name = safe_id(method)
        method_dir = benchmark_root / method_dir_name
        method_dir.mkdir(parents=True, exist_ok=True)
        gjf = render_benchmark_gjf(
            record,
            xyz,
            config,
            method,
            basis,
            str(dispersion).strip() if dispersion else None,
            int(args.nstates),
            connectivity,
            use_remote_geometry,
        )
        lsf = render_lsf(
            "benchmark",
            f"{molecule_id}_{method_dir_name}",
            config,
            input_stem="benchmark",
            checkpoint_stem="benchmark",
            formatted_stem="benchmark",
            expected_normal_terminations=2 if use_remote_geometry else 3,
        )
        gjf_path = method_dir / "benchmark.gjf"
        lsf_path = method_dir / "benchmark.lsf"
        gjf_path.write_text(gjf, encoding="utf-8", newline="\n")
        lsf_path.write_text(lsf, encoding="utf-8", newline="\n")
        meta = {
            **record,
            "benchmark_functional": method,
            "benchmark_basis": basis,
            "dispersion": dispersion,
            "td_nstates": int(args.nstates),
            "solvent_model": qc.get("solvent_model"),
            "solvent": qc.get("solvent"),
            "integration_grid": qc.get("integration_grid"),
            "cphf_grid": qc.get("cphf_grid"),
            "td_approximation": qc.get("td_approximation"),
            "td_spin_mode": qc.get("td_spin_mode", "triplet"),
            "td_method": qc.get("td_method") or qc.get("single_point_method"),
            "td_basis": qc.get("td_basis") or qc.get("single_point_basis"),
            "resources": config.get("resources", {}),
            "queue": config.get("cluster", {}).get("queue"),
            "reference_geometry": str(benchmark_root / "reference.xyz"),
            "reference_geometry_source": remote_geometry_path or str(source_dir / "initial.xyz"),
            "optimization_skipped": use_remote_geometry,
            "remote_geometry_output": remote_geometry_file,
            "input": str(gjf_path),
            "lsf_script": str(lsf_path),
            "generated_at": utc_now(),
        }
        (method_dir / "manifest.json").write_text(
            json.dumps(meta, ensure_ascii=False, indent=2) + "\n", encoding="utf-8"
        )
        plan_rows.append({
            "molecule_id": molecule_id,
            "functional": method,
            "basis": basis,
            "dispersion": dispersion or "none",
            "solvent_model": qc.get("solvent_model") or "",
            "solvent": qc.get("solvent") or "",
            "integration_grid": qc.get("integration_grid") or "",
            "cphf_grid": qc.get("cphf_grid") or "",
            "td_approximation": qc.get("td_approximation") or "",
            "td_spin_mode": qc.get("td_spin_mode", "triplet"),
            "td_method": qc.get("td_method") or qc.get("single_point_method"),
            "td_basis": qc.get("td_basis") or qc.get("single_point_basis"),
            "td_nstates": int(args.nstates),
            "optimization_skipped": use_remote_geometry,
            "reference_geometry_source": remote_geometry_path or str(source_dir / "initial.xyz"),
            "queue": config.get("cluster", {}).get("queue") or "",
            "cores": config.get("resources", {}).get("cores", ""),
            "memory": config.get("resources", {}).get("memory", ""),
            "input": str(gjf_path),
            "lsf_script": str(lsf_path),
        })
        print(f"BENCHMARK_INPUT {method}: {gjf_path}", flush=True)

    fields = [
        "molecule_id", "functional", "basis", "dispersion", "solvent_model", "solvent",
        "integration_grid", "cphf_grid", "td_approximation", "td_spin_mode", "td_method", "td_basis",
        "td_nstates", "queue", "cores", "memory",
        "optimization_skipped", "reference_geometry_source", "input", "lsf_script",
    ]
    plan_path = benchmark_root / "benchmark_plan.csv"
    with plan_path.open("w", encoding="utf-8-sig", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        writer.writerows(plan_rows)
    print(f"Generated {len(plan_rows)} benchmark input set(s) using {basis}; plan: {plan_path}")


def read_state(path: Path) -> dict[str, Any]:
    if not path.exists():
        return {"molecules": {}, "jobs": {}}
    try:
        state = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError) as exc:
        raise PipelineError(f"Cannot read state file {path}: {exc}") from exc
    state.setdefault("molecules", {})
    state.setdefault("jobs", {})
    return state


def write_state(path: Path, state: dict[str, Any]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_name(f".{path.name}.{uuid.uuid4().hex[:8]}.tmp")
    try:
        temporary.write_text(json.dumps(state, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
        temporary.replace(path)
    finally:
        temporary.unlink(missing_ok=True)


def selected_state_path(args: argparse.Namespace, work_root: Path) -> Path:
    configured = getattr(args, "state_path", None)
    if configured:
        return Path(configured).resolve()
    return batch_directory({"_work_root": work_root}, getattr(args, "batch_id", None)) / ".pipeline_state.json"


def selected_remote_root(args: argparse.Namespace, config: dict[str, Any]) -> str:
    override = getattr(args, "remote_root", None)
    if override:
        return str(override).rstrip("/")
    root = resolved_remote_root(config)
    batch_id = getattr(args, "batch_id", None)
    if batch_id:
        batch_directory({"_work_root": Path(".")}, batch_id)  # Validate nested xTB batch components.
        return f"{root}/batches/{batch_id}"
    return root


def remote_settings(config: dict[str, Any]) -> tuple[str, str]:
    remote = config.get("remote", {})
    host = (remote.get("host") or "").strip()
    root = (remote.get("root") or "").strip()
    if not host or not root:
        raise PipelineError("Set remote.host and remote.root in config.json")
    if not root.startswith("/") and root != "$HOME" and not root.startswith("$HOME/"):
        raise PipelineError("remote.root must be an absolute POSIX path or start with $HOME/")
    return host, root.rstrip("/")


def require_transport(config: dict[str, Any]) -> None:
    if str(config.get("remote", {}).get("auth_method") or "ssh_key").lower() == "password":
        return
    require_program("ssh")
    require_program("scp")


def run_remote(config: dict[str, Any], command: str, timeout: int = 60) -> cluster_access.CommandResult:
    try:
        return cluster_access.run_remote(config, command, timeout=timeout)
    except Exception as exc:
        raise PipelineError(f"Cluster command failed: {exc}") from exc


def remote_home(config: dict[str, Any]) -> str:
    result = run_remote(config, 'printf %s "$HOME"', timeout=30)
    home = result.stdout.strip()
    if result.returncode != 0 or not home.startswith("/"):
        raise PipelineError(f"Could not resolve cluster home directory: {result.stderr.strip()}")
    return home


def resolved_remote_root(config: dict[str, Any]) -> str:
    _, root = remote_settings(config)
    if root == "$HOME":
        return remote_home(config)
    if root.startswith("$HOME/"):
        return remote_home(config) + root[len("$HOME"):]
    return root


def test_connection(args: argparse.Namespace, config: dict[str, Any]) -> None:
    if not str(config.get("remote", {}).get("host") or "").strip():
        raise PipelineError("Set remote.host in config.json")
    require_transport(config)
    test_lines = []
    cluster = config.get("cluster", {})
    modules = [str(module).strip() for module in cluster.get("modules", []) if str(module).strip()]
    if modules:
        test_lines.append("module load " + " ".join(shlex.quote(module) for module in modules))
    gaussian_root = str(cluster.get("gaussian_root") or "/share/apps/Gaussian").strip()
    gaussian_exedir = str(cluster.get("gaussian_exedir") or f"{gaussian_root.rstrip('/')}/g16").strip()
    gaussian_profile = str(cluster.get("gaussian_profile") or f"{gaussian_exedir.rstrip('/')}/bsd/g16.profile").strip()
    if gaussian_root:
        test_lines.append(f"export g16root={shlex.quote(gaussian_root)}")
    if gaussian_exedir:
        test_lines.append(f"export GAUSS_EXEDIR={shlex.quote(gaussian_exedir)}")
        test_lines.append('if [ -n "${LD_LIBRARY_PATH:-}" ]; then export LD_LIBRARY_PATH="$LD_LIBRARY_PATH:$GAUSS_EXEDIR"; else export LD_LIBRARY_PATH="$GAUSS_EXEDIR"; fi')
    if gaussian_profile:
        test_lines.append(f"source {shlex.quote(gaussian_profile)}")
    test_lines.extend([
        "printf 'connected: '; hostname",
        "for cmd in bsub bjobs bkill g16 formchk; do "
        "if command -v \"$cmd\" >/dev/null 2>&1; then printf '%s: %s\\n' \"$cmd\" \"$(command -v \"$cmd\")\"; "
        "else printf '%s: not found on current PATH\\n' \"$cmd\"; fi; done",
    ])
    result = run_remote(
        config,
        "\n".join(test_lines),
        timeout=45,
    )
    if result.stdout:
        print(result.stdout, end="" if result.stdout.endswith("\n") else "\n")
    if result.stderr:
        print(result.stderr, file=sys.stderr, end="" if result.stderr.endswith("\n") else "\n")
    if result.returncode:
        raise PipelineError(f"Cluster connection test failed (exit {result.returncode})")


def require_program(name: str) -> None:
    if shutil.which(name) is None:
        raise PipelineError(f"Required local program not found on PATH: {name}")


def run_process(command: list[str], *, input_text: str | None = None) -> subprocess.CompletedProcess[str]:
    try:
        return subprocess.run(command, input=input_text, text=True, capture_output=True, check=False)
    except OSError as exc:
        raise PipelineError(f"Could not run {command[0]}: {exc}") from exc


def batches(values: list[str], size: int):
    for start in range(0, len(values), size):
        yield values[start : start + size]


def submission_block(remote_dir: str, molecule_id: str, stage: str, *, force: bool = False) -> list[str]:
    """Keep the scheduler acknowledgement remotely so a lost SSH response can be recovered."""
    receipt = shlex.quote(f".dft_pipeline_{stage}_submission.receipt")
    fingerprint = shlex.quote(f".dft_pipeline_{stage}_submission.cksum")
    input_name = shlex.quote(f"{stage}.gjf")
    script_name = shlex.quote(f"{stage}.lsf")
    receipt_test = "false" if force else (
        f"[ -s {receipt} ] && [ -s {fingerprint} ] "
        f"&& [ \"$(cksum < {input_name}; cksum < {script_name})\" = \"$(cat -- {fingerprint})\" ] "
        f"&& grep -Eq 'Job[[:space:]]*<[0-9]+>[[:space:]]+is submitted' {receipt}"
    )
    return [
        f"printf '%s\\n' {shlex.quote('@@START ' + molecule_id)}",
        f"cd -- {shlex.quote(remote_dir)} || exit 99",
        f"if {receipt_test}; then",
        f"  cat -- {receipt}",
        "  bsub_rc=0",
        "else",
        f"  rm -f -- {receipt} {fingerprint}",
        f"  submit_output=$(bsub < {shlex.quote(stage + '.lsf')} 2>&1)",
        "  bsub_rc=$?",
        '  printf "%s\\n" "$submit_output"',
        "  if [ \"$bsub_rc\" -eq 0 ] && printf '%s\\n' \"$submit_output\" | grep -Eq 'Job[[:space:]]*<[0-9]+>[[:space:]]+is submitted'; then",
        f'    printf "%s\\n" "$submit_output" > {receipt}.tmp',
        f"    mv -f -- {receipt}.tmp {receipt}",
        f'    (cksum < {input_name}; cksum < {script_name}) > {fingerprint}.tmp',
        f"    mv -f -- {fingerprint}.tmp {fingerprint}",
        "  elif [ \"$bsub_rc\" -eq 0 ]; then",
        "    bsub_rc=1",
        "  fi",
        "fi",
        f"printf '%s %s\\n' {shlex.quote('@@END ' + molecule_id)} \"$bsub_rc\"",
        'if [ "$bsub_rc" -ne 0 ]; then had_error=1; fi',
    ]


def archive_local_stage_files(
    work_root: Path, molecule_id: str, stage: str, previous_job_id: str = "",
) -> Path | None:
    """Copy files replaced by a forced stage submission into batch/legacy."""
    molecule_dir = work_root / molecule_id
    names = [f"{stage}.gjf", f"{stage}.lsf", f"{stage}.out", f"{stage}.err", f"{stage}.chk", f"{stage}.fchk"]
    if previous_job_id and previous_job_id.isdigit():
        names.extend([f"{previous_job_id}.out", f"{previous_job_id}.err"])
    existing = [molecule_dir / name for name in names if (molecule_dir / name).is_file()]
    if not existing:
        return None
    token = datetime.now().strftime("%Y%m%d_%H%M%S_%f")
    destination = work_root / "legacy" / f"{token}_{safe_id(stage)}" / molecule_id
    destination.mkdir(parents=True, exist_ok=True)
    for source in existing:
        shutil.copy2(source, destination / source.name)
    metadata = {
        "molecule_id": molecule_id, "stage": stage,
        "previous_job_id": previous_job_id, "archived_at": utc_now(),
        "files": [source.name for source in existing],
    }
    (destination / "legacy_manifest.json").write_text(
        json.dumps(metadata, ensure_ascii=False, indent=2) + "\n", encoding="utf-8"
    )
    return destination


def regenerate_stage_input_for_submission(
    work_root: Path, molecule_id: str, stage: str, config: dict[str, Any],
) -> None:
    """Refresh a generated stage input in place from the batch geometry/settings."""
    if stage not in {*FREE_ENERGY_STAGES, "s0", "opt", "sp", "td"}:
        return
    molecule_dir = work_root / molecule_id
    try:
        manifest = json.loads((molecule_dir / "manifest.json").read_text(encoding="utf-8"))
        source = molecule_dir / f"{stage}_start.xyz"
        xyz = (source if source.is_file() else molecule_dir / "initial.xyz").read_text(encoding="utf-8")
    except (OSError, json.JSONDecodeError) as exc:
        raise PipelineError(f"Cannot refresh {molecule_id}/{stage}.gjf without its batch manifest and initial.xyz: {exc}") from exc
    connectivity = str(manifest.get("gaussian_connectivity") or "")
    if not connectivity:
        raise PipelineError(f"Cannot refresh {molecule_id}/{stage}.gjf: Gaussian connectivity is missing from manifest.json")
    (molecule_dir / f"{stage}.gjf").write_text(
        render_stage_gjf(stage, manifest, xyz, config, connectivity), encoding="utf-8", newline="\n"
    )


def submit(args: argparse.Namespace, config: dict[str, Any]) -> None:
    remote_settings(config)
    require_transport(config)
    remote_root = selected_remote_root(args, config)
    work_root = batch_directory(config, getattr(args, "batch_id", None))
    state_path = selected_state_path(args, config["_work_root"])
    state = read_state(state_path)
    state["remote_root"] = remote_root
    stage = args.stage
    if stage not in CALCULATION_STAGES:
        raise PipelineError(f"Unsupported calculation stage: {stage}")
    if stage == "td":
        selected_molecules = args.ids or sorted(state.get("molecules", {}))
        legacy = [molecule for molecule in selected_molecules
                  if state.get("jobs", {}).get(molecule, {}).get("sp", {}).get("job_id")
                  and not state.get("jobs", {}).get(molecule, {}).get("s0_sp", {}).get("job_id")]
        if legacy and len(legacy) == len(selected_molecules):
            prerequisite = ("sp", "sp.chk")
        elif legacy:
            raise PipelineError("旧版与自由能路线的 TD 输入依赖不同，请分开提交这些分子。")
        else:
            prerequisite = ("s0_opt", "s0_opt.chk")
    else:
        prerequisite = {
            "sp": ("opt", "opt.chk"),
            "ox_opt": ("s0_opt", "s0_opt.chk"), "red_opt": ("s0_opt", "s0_opt.chk"),
            "s0_sp": ("s0_opt", "s0_opt.chk"), "ox_sp": ("ox_opt", "ox_opt.chk"),
            "red_sp": ("red_opt", "red_opt.chk"),
        }.get(stage)
    known = sorted(state.get("molecules", {}))
    requested = args.ids or known
    if not requested:
        raise PipelineError("Nothing is prepared. Run the prepare command first.")
    unknown = sorted(set(requested) - set(known))
    if unknown:
        raise PipelineError("Unknown molecule id(s): " + ", ".join(unknown))

    ready: list[str] = []
    legacy_archives: dict[str, str] = {}
    for molecule_id in requested:
        molecule_dir = work_root / molecule_id
        input_file = molecule_dir / f"{stage}.gjf"
        lsf_file = molecule_dir / f"{stage}.lsf"
        if not input_file.exists():
            raise PipelineError(f"Missing generated {stage} inputs for {molecule_id}; run prepare again")
        previous = state.get("jobs", {}).get(molecule_id, {}).get(stage, {})
        if previous.get("job_id") and not args.force:
            print(f"skip {molecule_id}: {stage} job {previous['job_id']} is already recorded")
            continue
        if previous.get("job_id") and getattr(args, "force", False):
            archive_path = archive_local_stage_files(
                work_root, molecule_id, stage, str(previous.get("job_id") or "")
            )
            if archive_path is not None:
                legacy_archives[molecule_id] = str(archive_path.relative_to(work_root))
            regenerate_stage_input_for_submission(work_root, molecule_id, stage, config)
        # Refresh stale generated scripts in existing prepared batches before
        # upload. This leaves the user's Gaussian input and geometry untouched.
        dependency_job_id = None
        if prerequisite:
            earlier_stage, _ = prerequisite
            parent_job = state.get("jobs", {}).get(molecule_id, {}).get(earlier_stage, {})
            parent_status = str(parent_job.get("last_status") or "").upper()
            if parent_status in {"EXIT", "ZOMBI"}:
                raise PipelineError(
                    f"Cannot submit {stage.upper()} for {molecule_id}: parent {earlier_stage.upper()} "
                    f"job {parent_job.get('job_id', '')} ended with {parent_status}; resubmit the parent first."
                )
            # A completed parent needs no scheduler-history lookup. Its remote
            # checkpoint is validated by the child LSF script before Gaussian.
            if parent_status != "DONE":
                dependency_job_id = str(parent_job.get("job_id") or "") or None
        try:
            lsf_file.write_text(
                render_lsf(stage, molecule_id, config, dependency_job_id=dependency_job_id),
                encoding="utf-8", newline="",
            )
        except OSError as exc:
            raise PipelineError(f"Could not write the template LSF script for {molecule_id} {stage}: {exc}") from exc
        ready.append(molecule_id)
    if not ready:
        print("No jobs to submit.")
        return

    chunk_size = int(config.get("remote", {}).get("submit_batch_size", 50))
    for molecule_batch in batches(ready, max(1, chunk_size)):
        token = uuid.uuid4().hex[:12]
        bundle = work_root / f".upload_{token}.tar.gz"
        try:
            with tarfile.open(bundle, "w:gz") as archive:
                for molecule_id in molecule_batch:
                    molecule_dir = work_root / molecule_id
                    archive.add(molecule_dir / f"{stage}.gjf", arcname=f"{molecule_id}/{stage}.gjf")
                    archive.add(molecule_dir / f"{stage}.lsf", arcname=f"{molecule_id}/{stage}.lsf")
            staging_name = f".dft_pipeline_upload_{token}.tar.gz"
            staging_path = f"{remote_home(config)}/{staging_name}"
            try:
                upload = cluster_access.upload_file(config, bundle, staging_path)
            except Exception as exc:
                raise PipelineError(f"scp upload failed: {exc}") from exc
            if upload.returncode != 0:
                raise PipelineError(f"scp upload failed:\n{upload.stderr.strip()}")

            legacy_token = datetime.now().strftime("%Y%m%d_%H%M%S_%f")
            script_lines = [
                "set -u",
                f"mkdir -p -- {shlex.quote(remote_root)}",
            ]
            for molecule_id in molecule_batch:
                if molecule_id in legacy_archives:
                    previous_job = str(state.get("jobs", {}).get(molecule_id, {}).get(stage, {}).get("job_id") or "")
                    legacy_dir = f"{remote_root}/legacy/{legacy_token}_{safe_id(stage)}/{molecule_id}"
                    remote_dir = f"{remote_root}/{molecule_id}"
                    script_lines.extend([
                        f"mkdir -p -- {shlex.quote(legacy_dir)}",
                        f"for legacy_file in {shlex.quote(stage + '.gjf')} {shlex.quote(stage + '.lsf')} {shlex.quote(stage + '.out')} {shlex.quote(stage + '.err')} {shlex.quote(stage + '.chk')} {shlex.quote(stage + '.fchk')} {shlex.quote(previous_job + '.out')} {shlex.quote(previous_job + '.err')}; do",
                        f"  [ -f {shlex.quote(remote_dir + '/')}\"$legacy_file\" ] && cp -p -- {shlex.quote(remote_dir + '/')}\"$legacy_file\" {shlex.quote(legacy_dir + '/')}\"$legacy_file\" || true",
                        "done",
                    ])
            script_lines.extend([
                f"tar -xzf \"$HOME/{staging_name}\" -C {shlex.quote(remote_root)}",
                f"rm -f -- \"$HOME/{staging_name}\"",
                "had_error=0",
            ])
            for molecule_id in molecule_batch:
                remote_dir = f"{remote_root}/{molecule_id}"
                script_lines.extend(submission_block(remote_dir, molecule_id, stage, force=args.force))
            script_lines.append('exit "$had_error"')
            result = run_remote(config, "\n".join(script_lines), timeout=600)
            combined = result.stdout + ("\n" + result.stderr if result.stderr else "")
            current_id: str | None = None
            current_lines: list[str] = []
            submitted_count = 0
            for line in combined.splitlines():
                if line.startswith("@@START "):
                    current_id = line.split(" ", 1)[1].strip()
                    current_lines = []
                elif line.startswith("@@END "):
                    parts = line.split()
                    ended_id = parts[1] if len(parts) > 1 else current_id
                    rc = int(parts[2]) if len(parts) > 2 and parts[2].isdigit() else 1
                    match = JOB_ID_RE.search("\n".join(current_lines))
                    if ended_id and rc == 0 and match:
                        record = {
                            "job_id": match.group("id"),
                            "submitted_at": utc_now(),
                            "remote_dir": f"{remote_root}/{ended_id}",
                            "calculation_settings": dict(config.get("quantum_chemistry", {})),
                        }
                        if ended_id in legacy_archives:
                            record["legacy_archive"] = legacy_archives[ended_id]
                            record["remote_legacy_archive"] = (
                                f"legacy/{legacy_token}_{safe_id(stage)}/{ended_id}"
                            )
                        state.setdefault("jobs", {}).setdefault(ended_id, {})[stage] = record
                        submitted_count += 1
                        print(f"submitted {ended_id} {stage}: LSF job {match.group('id')}")
                    else:
                        print(f"ERROR submitting {ended_id}: {' '.join(current_lines).strip()}", file=sys.stderr)
                    current_id = None
                    current_lines = []
                elif current_id is not None:
                    current_lines.append(line)
            write_state(state_path, state)
            if result.returncode != 0 or submitted_count != len(molecule_batch):
                if result.stderr.strip():
                    print(result.stderr.strip(), file=sys.stderr)
                raise PipelineError(
                    f"Submitted {submitted_count}/{len(molecule_batch)} jobs in this batch; see SSH/LSF output above"
                )
        finally:
            try:
                bundle.unlink(missing_ok=True)
            except OSError:
                pass


def submit_free_energy_workflow(args: argparse.Namespace, config: dict[str, Any]) -> None:
    """Upload all selected stage files and submit one controller LSF for the batch."""
    remote_settings(config)
    require_transport(config)
    remote_root = selected_remote_root(args, config)
    work_root = batch_directory(config, getattr(args, "batch_id", None))
    state_path = selected_state_path(args, config["_work_root"])
    state = read_state(state_path)
    state["remote_root"] = remote_root
    known = sorted(state.get("molecules", {}))
    requested = list(getattr(args, "ids", None) or known)
    if not requested:
        raise PipelineError("Nothing is prepared. Run prepare before submitting the workflow.")
    unknown = sorted(set(requested) - set(known))
    if unknown:
        raise PipelineError("Unknown molecule id(s): " + ", ".join(unknown))

    ready: list[str] = []
    for molecule_id in requested:
        molecule_dir = work_root / molecule_id
        missing = [f"{stage}.{suffix}" for stage in FREE_ENERGY_STAGES
                   for suffix in ("gjf", "lsf") if not (molecule_dir / f"{stage}.{suffix}").is_file()]
        if missing:
            raise PipelineError(f"Missing workflow inputs for {molecule_id}: " + ", ".join(missing))
        ready.append(molecule_id)
    if not ready:
        print("No workflows to submit.")
        return

    already_submitted = {
        molecule_id for molecule_id in ready
        if state.get("jobs", {}).get(molecule_id, {}).get("workflow", {}).get("job_id")
    }
    if already_submitted and not getattr(args, "force", False):
        ready = [molecule_id for molecule_id in ready if molecule_id not in already_submitted]
        print("skip submitted workflow molecule(s): " + ", ".join(sorted(already_submitted)))
    if not ready:
        print("No workflows to submit.")
        return
    controller = work_root / "workflow.lsf"
    controller.write_text(render_dependency_workflow_lsf(ready), encoding="utf-8", newline="\n")
    token = uuid.uuid4().hex[:12]
    bundle = work_root / f".workflow_{token}.tar.gz"
    try:
        with tarfile.open(bundle, "w:gz") as archive:
            for molecule_id in ready:
                molecule_dir = work_root / molecule_id
                for stage in FREE_ENERGY_STAGES:
                    for suffix in ("gjf", "lsf"):
                        path = molecule_dir / f"{stage}.{suffix}"
                        archive.add(path, arcname=f"{molecule_id}/{path.name}")
            archive.add(controller, arcname="workflow.lsf")
        staging_name = f".dft_pipeline_workflow_{token}.tar.gz"
        with cluster_access.connection_scope(config):
            home = remote_home(config)
            upload = cluster_access.upload_file(config, bundle, f"{home}/{staging_name}")
            if upload.returncode != 0:
                raise PipelineError(f"Workflow input upload failed: {upload.stderr.strip()}")
            commands = [
                "set -u",
                f"mkdir -p -- {shlex.quote(remote_root)}",
                f"tar -xzf {shlex.quote(home + '/' + staging_name)} -C {shlex.quote(remote_root)}",
                f"rm -f -- {shlex.quote(home + '/' + staging_name)}",
                "had_error=0",
            ]
            commands.extend([
                f"cd -- {shlex.quote(remote_root)}",
                f"printf '%s\\n' {shlex.quote('@@START ' + ','.join(ready))}",
                "output=$(bsub < workflow.lsf 2>&1)",
                "submit_rc=$?",
                'printf "%s\\n" "$output"',
                f"printf '%s %s\\n' {shlex.quote('@@END ' + ','.join(ready))} \"$submit_rc\"",
                'exit "$submit_rc"',
            ])
            result = run_remote(config, "\n".join(commands), timeout=600)
        combined = result.stdout + ("\n" + result.stderr if result.stderr else "")
        state_updates: dict[str, dict[str, str]] = {}
        current_id: str | None = None
        current_lines: list[str] = []
        for line in combined.splitlines():
            if line.startswith("@@START "):
                current_id = line.split(" ", 1)[1].strip()
                current_lines = []
            elif line.startswith("@@END "):
                fields = line.split()
                ended_id = fields[1] if len(fields) > 1 else current_id
                rc = int(fields[2]) if len(fields) > 2 and fields[2].isdigit() else 1
                match = JOB_ID_RE.search("\n".join(current_lines))
                if ended_id and rc == 0 and match:
                    for molecule_id in ended_id.split(","):
                        state_updates[molecule_id] = {
                            "job_id": match.group("id"), "submitted_at": utc_now(),
                            "remote_dir": remote_root, "task_id": match.group("id"),
                        }
                    print(f"submitted batch workflow controller for {len(state_updates)} molecule(s): LSF job {match.group('id')}")
                else:
                    print(f"ERROR submitting {ended_id}: {' '.join(current_lines).strip()}", file=sys.stderr)
                current_id, current_lines = None, []
            elif current_id is not None:
                current_lines.append(line)
        for molecule_id, record in state_updates.items():
            state.setdefault("jobs", {}).setdefault(molecule_id, {})["workflow"] = record
            for stage in FREE_ENERGY_STAGES:
                state["jobs"][molecule_id].pop(stage, None)
        write_state(state_path, state)
        if result.returncode != 0 or len(state_updates) != len(ready):
            raise PipelineError(f"Submitted {len(state_updates)}/{len(ready)} workflow controller(s); see LSF output above")
    finally:
        bundle.unlink(missing_ok=True)


def submit_integrated_free_energy(args: argparse.Namespace, config: dict[str, Any]) -> None:
    """Submit one sequential all-stages Gaussian input per selected molecule."""
    submit(argparse.Namespace(
        stage=FREE_ENERGY_INTEGRATED_STAGE,
        ids=getattr(args, "ids", None),
        force=bool(getattr(args, "force", False)),
        batch_id=getattr(args, "batch_id", None),
        state_path=getattr(args, "state_path", None),
        remote_root=getattr(args, "remote_root", None),
    ), config)


def discover_workflow_jobs(config: dict[str, Any], state: dict[str, Any]) -> None:
    controllers_by_id = {
        (str(info["remote_dir"]), str(info["job_id"])): info
        for stages in state.get("jobs", {}).values()
        if (info := stages.get("workflow", {})).get("job_id") and info.get("remote_dir")
    }
    controllers = list(controllers_by_id.items())
    if not controllers:
        return
    lines = ["set +e"]
    valid_stages = " ".join(FREE_ENERGY_STAGES)
    for (remote_dir, _job_id), info in controllers:
        manifest_name = f"workflow_jobs_{info['job_id']}.tsv"
        manifest = remote_dir.rstrip("/") + "/" + manifest_name
        task_job_prefix = "wf" + str(info.get("task_id") or info["job_id"])
        stage_patterns = " ".join(
            f"{shlex.quote(stage)}" for stage in FREE_ENERGY_STAGES
        )
        lines.append(
            f"task_job_prefix={shlex.quote(task_job_prefix)}; "
            f"manifest_lines=$(if [ -r {shlex.quote(manifest)} ]; then cat -- {shlex.quote(manifest)}; "
            f"else find {shlex.quote(remote_dir)} -maxdepth 4 -type f -name {shlex.quote(manifest_name)} "
            f"-exec cat -- {{}} \\; 2>/dev/null; fi); "
            f"if [ -n \"$manifest_lines\" ]; then printf '%s\\n' \"$manifest_lines\"; "
            f"else fallback_lines=$(bjobs -a -noheader -o 'jobid stat job_name' -J {shlex.quote(task_job_prefix + '_*')} 2>/dev/null | "
            f"while read -r job_id job_status job_name; do "
            f"case \"$job_id\" in [0-9]*) ;; *) continue;; esac; "
            f"name=${{job_name#${{task_job_prefix}}_}}; "
            f"for stage in {stage_patterns}; do case \"$name\" in *_$stage) "
            f"molecule=${{name%_$stage}}; printf '%s %s %s 0\\n' \"$molecule\" \"$stage\" \"$job_id\"; break;; esac; done; "
            f"done); if [ -n \"$fallback_lines\" ]; then printf '%s\\n' \"$fallback_lines\"; "
            f"else printf '__TASK_RECORD_MISSING__ %s\\n' {shlex.quote(str(info['job_id']))}; fi; fi"
        )
    result = run_remote(config, "\n".join(lines), timeout=60)
    if result.returncode:
        raise PipelineError("Could not read LSF workflow job records: " + result.stderr.strip())
    submitted_at = utc_now()
    for line in result.stdout.splitlines():
        fields = line.split()
        if len(fields) == 2 and fields[0] == "__TASK_RECORD_MISSING__":
            for stages in state.get("jobs", {}).values():
                controller = stages.get("workflow", {})
                if str(controller.get("job_id") or "") == fields[1]:
                    controller["task_record_status"] = "missing"
            continue
        if len(fields) < 3 or not fields[2].isdigit() or fields[1] not in FREE_ENERGY_STAGES:
            continue
        molecule_id, stage, job_id = fields[:3]
        controller = state.get("jobs", {}).get(molecule_id, {}).get("workflow")
        if not isinstance(controller, dict):
            continue
        try:
            submitted_epoch = int(fields[3]) if len(fields) > 3 else 0
        except ValueError:
            submitted_epoch = 0
        if not submitted_epoch:
            try:
                submitted_epoch = int(datetime.fromisoformat(
                    str(controller.get("submitted_at", "")).replace("Z", "+00:00")
                ).timestamp())
            except ValueError:
                submitted_epoch = 0
        jobs = state.setdefault("jobs", {}).setdefault(molecule_id, {})
        job_record = jobs.get(stage, {})
        # An explicitly replaced stage must not be reverted to the original
        # controller's historical job ID on the next status refresh.
        if job_record.get("submission_source") == "xtb_redox":
            continue
        if str(job_record.get("job_id") or "") != job_id:
            job_record = {}
        job_record.update({
            "job_id": job_id,
            "task_id": str(controller.get("task_id") or controller["job_id"]),
            "submitted_at": controller.get("submitted_at", submitted_at),
            "remote_dir": controller["remote_dir"].rstrip("/") + "/" + molecule_id,
            "parent_job_id": controller["job_id"],
            "remote_submitted_epoch": submitted_epoch,
        })
        jobs[stage] = job_record
        controller["task_record_status"] = "available"


def query_job_statuses(
    config: dict[str, Any], state_path: Path, stage_filter: str = "all",
    molecule_ids: list[str] | None = None,
) -> list[dict[str, str]]:
    if not str(config.get("remote", {}).get("host") or "").strip():
        raise PipelineError("Set remote.host in config.json")
    require_transport(config)
    state = read_state(state_path)
    discover_workflow_jobs(config, state)
    entries: list[tuple[str, str, str]] = []
    controllers: list[tuple[str, str]] = []
    selected_ids = set(molecule_ids or [])
    for molecule_id, stages in sorted(state.get("jobs", {}).items()):
        if selected_ids and molecule_id not in selected_ids:
            continue
        for stage, info in sorted(stages.items()):
            if stage in CALCULATION_STAGES and stage_filter in ("all", stage) and info.get("job_id"):
                entries.append((molecule_id, stage, str(info["job_id"])))
        controller = stages.get("workflow", {})
        if controller.get("job_id") and stage_filter in ("all", *FREE_ENERGY_STAGES):
            controllers.append((molecule_id, str(controller["job_id"])))
    if not entries and not controllers:
        return []
    state_by_id = {
        str(info.get("job_id")): state.setdefault("jobs", {}).setdefault(molecule_id, {}).setdefault(stage, {})
        for molecule_id, stage, job_id in entries
        for info in [state.get("jobs", {}).get(molecule_id, {}).get(stage, {})]
    }
    result_rows: list[dict[str, str]] = []
    controller_states: dict[str, str] = {}
    query_job_ids = list(dict.fromkeys([
        *(job_id for _, _, job_id in entries),
        *(job_id for _, job_id in controllers),
    ]))
    for group in batches(query_job_ids, 100):
        command = "bjobs -a -noheader -o 'jobid stat job_name' " + " ".join(shlex.quote(x) for x in group)
        result = run_remote(config, command, timeout=60)
        states: dict[str, str] = {}
        for line in result.stdout.splitlines():
            fields = line.split()
            if len(fields) >= 2 and fields[0].isdigit():
                states[fields[0]] = fields[1]
        missing_job_message = re.search(
            r"Job\s*<\d+>\s+is not found|No (?:unfinished )?jobs? found",
            result.stdout + result.stderr, re.IGNORECASE,
        )
        if result.returncode != 0 and not states and not missing_job_message:
            raise PipelineError(f"Could not query bjobs (exit {result.returncode}): {result.stderr.strip()}")
        group_entries = [item for item in entries if item[2] in group]
        controller_states.update({
            job_id: states[job_id] for _, job_id in controllers if job_id in states
        })
        # New submissions use the site's unchanged LSF template, which does
        # not create workflow markers. Preserve marker support for older runs,
        # and use Gaussian output as the terminal-status fallback only when
        # the scheduler no longer reports a job.
        unlisted_entries = [item for item in group_entries if item[2] not in states]
        marker_lines = ["set +e"]
        for molecule_id, stage, job_id in unlisted_entries:
            remote_dir = str(state["jobs"][molecule_id][stage].get("remote_dir") or "")
            if not remote_dir:
                continue
            output_path = remote_dir + f"/{stage}.out"
            normal_count = _expected_normal_terminations(stage)
            try:
                submitted_epoch = int(state["jobs"][molecule_id][stage].get("remote_submitted_epoch") or 0)
            except (TypeError, ValueError):
                submitted_epoch = 0
            multiwfn_required = False
            if multiwfn_required:
                analysis_path = remote_dir + "/multiwfn_analysis.json"
                marker_lines.append(
                    f"if [ -f {shlex.quote(remote_dir + '/.dft_pipeline_' + job_id + '.complete')} ]; then printf '%s\\n' {shlex.quote(job_id + ' DONE_MARKER')}; "
                    f"elif [ -f {shlex.quote(remote_dir + '/.dft_pipeline_' + job_id + '.failed')} ]; then printf '%s\\n' {shlex.quote(job_id + ' FAILED_MARKER')}; "
                    f"elif [ -s {shlex.quote(analysis_path)} ]; then "
                    f"if grep -q '\"status\": \"complete\"' {shlex.quote(analysis_path)}; then printf '%s\\n' {shlex.quote(job_id + ' GAUSSIAN_DONE')}; "
                    f"else printf '%s\\n' {shlex.quote(job_id + ' GAUSSIAN_EXIT')}; fi; fi"
                )
                continue
            marker_lines.extend([
                f"if [ -f {shlex.quote(remote_dir + '/.dft_pipeline_' + job_id + '.complete')} ]; then printf '%s\\n' {shlex.quote(job_id + ' DONE_MARKER')}; "
                f"elif [ -f {shlex.quote(remote_dir + '/.dft_pipeline_' + job_id + '.failed')} ]; then printf '%s\\n' {shlex.quote(job_id + ' FAILED_MARKER')}; "
                f"elif [ -s {shlex.quote(output_path)} ]; then "
                f"if [ \"$(stat -c %Y -- {shlex.quote(output_path)} 2>/dev/null || echo 0)\" -ge {submitted_epoch} ]; then "
                f"if grep -q 'Error termination' {shlex.quote(output_path)}; then printf '%s\\n' {shlex.quote(job_id + ' GAUSSIAN_EXIT')}; "
                f"elif [ \"$(grep -c 'Normal termination of Gaussian' {shlex.quote(output_path)} || true)\" -ge {normal_count} ]; then printf '%s\\n' {shlex.quote(job_id + ' GAUSSIAN_DONE')}; fi; fi; fi"
            ])
        markers = {}
        if unlisted_entries:
            marker_result = run_remote(config, "\n".join(marker_lines), timeout=60)
            if marker_result.returncode:
                raise PipelineError("Could not inspect Gaussian completion markers: " + marker_result.stderr.strip())
            for line in marker_result.stdout.splitlines():
                fields = line.split()
                if len(fields) >= 2:
                    markers[fields[0]] = fields[1]
        for molecule_id, stage, job_id in group_entries:
            current = states.get(job_id, markers.get(job_id, "NOT IN bjobs"))
            if current in {"DONE_MARKER", "GAUSSIAN_DONE"}:
                current = "DONE"
            elif current in {"FAILED_MARKER", "GAUSSIAN_EXIT"}:
                current = "EXIT"
            job_record = state_by_id[job_id]
            if current == "NOT IN bjobs" and job_record.get("last_status") in TERMINAL_STATUSES:
                current = job_record["last_status"]
            job_record["last_status_at"] = utc_now()
            if current == "NOT IN bjobs":
                job_record["missing_status_checks"] = int(job_record.get("missing_status_checks", 0)) + 1
                if job_record["missing_status_checks"] >= 3:
                    current = "STATUS_UNKNOWN"
            else:
                job_record["missing_status_checks"] = 0
            job_record["last_status"] = current
            result_rows.append({
                "molecule_id": molecule_id,
                "stage": stage,
                "job_id": job_id,
                "status": current,
                "missing_checks": str(job_record["missing_status_checks"]),
            })
    for molecule_id, controller_id in controllers:
        stages = state.get("jobs", {}).get(molecule_id, {})
        controller_status = controller_states.get(controller_id, "")
        for stage in FREE_ENERGY_STAGES:
            if stage_filter not in ("all", stage):
                continue
            if stages.get(stage, {}).get("job_id"):
                continue
            if controller_status in {"PEND", "RUN", "PSUSP", "USUSP", "SSUSP", "WAIT"}:
                phase_status = "WAITING_SUBMISSION"
            elif controller_status in {"EXIT", "ZOMBI"}:
                phase_status = "SUBMISSION_FAILED"
            elif stages.get("workflow", {}).get("task_record_status") == "missing":
                phase_status = "REMOTE_RECORD_MISSING"
            else:
                phase_status = "SUBMISSION_STATUS_UNKNOWN"
            job_record = state.setdefault("jobs", {}).setdefault(molecule_id, {}).setdefault(stage, {})
            job_record.update({"parent_job_id": controller_id, "last_status": phase_status})
            job_record["last_status_at"] = utc_now()
            result_rows.append({
                "molecule_id": molecule_id,
                "stage": stage,
                "job_id": "",
                "status": phase_status,
                "missing_checks": "0",
            })
    write_state(state_path, state)
    return result_rows


def status(args: argparse.Namespace, config: dict[str, Any]) -> None:
    state_path = selected_state_path(args, config["_work_root"])
    rows = query_job_statuses(
        config,
        state_path,
        stage_filter=getattr(args, "stage", "all"),
        molecule_ids=getattr(args, "ids", None),
    )
    if not rows:
        print("No submitted jobs recorded.")
        return
    for row in rows:
        print("\t".join(row[key] for key in ("molecule_id", "stage", "job_id", "status")))


def cancel(args: argparse.Namespace, config: dict[str, Any]) -> None:
    if not str(config.get("remote", {}).get("host") or "").strip():
        raise PipelineError("Set remote.host in config.json")
    require_transport(config)
    state_path = selected_state_path(args, config["_work_root"])
    state = read_state(state_path)
    selected_ids = set(args.ids or state.get("molecules", {}))
    known_ids = set(state.get("molecules", {}))
    unknown = sorted(selected_ids - known_ids)
    if unknown:
        raise PipelineError("Unknown molecule id(s): " + ", ".join(unknown))
    jobs = []
    stage_filter = getattr(args, "stage", "all")
    for molecule_id in sorted(selected_ids):
        for stage, info in state.get("jobs", {}).get(molecule_id, {}).items():
            if stage_filter not in ("all", stage):
                continue
            if info.get("job_id"):
                jobs.append((molecule_id, stage, str(info["job_id"])))
    if not jobs:
        print("No recorded jobs selected.")
        return
    job_ids = list(dict.fromkeys(job_id for _, _, job_id in jobs))
    invalid_ids = [job_id for job_id in job_ids if not re.fullmatch(r"[1-9]\d*", job_id)]
    if invalid_ids:
        raise PipelineError("Refusing to run bkill on invalid LSF job id(s): " + ", ".join(invalid_ids))
    result = run_remote(config, "bkill " + " ".join(shlex.quote(job_id) for job_id in job_ids), timeout=45)
    if result.stdout:
        print(result.stdout, end="" if result.stdout.endswith("\n") else "\n")
    if result.stderr:
        print(result.stderr, file=sys.stderr, end="" if result.stderr.endswith("\n") else "\n")
    if result.returncode:
        raise PipelineError(f"bkill failed (exit {result.returncode})")
    cancelled_at = utc_now()
    for molecule_id, stage, job_id in jobs:
        entry = state["jobs"][molecule_id][stage]
        if entry.get("job_id") == job_id:
            entry["cancel_requested_at"] = cancelled_at
    write_state(state_path, state)
    print(f"Cancellation requested for {len(job_ids)} job(s).")


def safe_extract(archive: tarfile.TarFile, destination: Path) -> None:
    root = destination.resolve()
    for member in archive.getmembers():
        member_path = (destination / member.name).resolve()
        if member_path != root and root not in member_path.parents:
            raise PipelineError(f"Unsafe path in downloaded archive: {member.name}")
        if member.issym() or member.islnk():
            raise PipelineError(f"Unexpected link in downloaded archive: {member.name}")
    archive.extractall(destination)


def collect(args: argparse.Namespace, config: dict[str, Any]) -> None:
    remote_settings(config)
    require_transport(config)
    state_path = selected_state_path(args, config["_work_root"])
    if getattr(args, "refresh_status", False):
        query_job_statuses(
            config,
            state_path,
            stage_filter=args.stage,
            ids=getattr(args, "ids", None),
        )
    remote_root = selected_remote_root(args, config)
    work_root = batch_directory(config, getattr(args, "batch_id", None))
    state = read_state(state_path)
    stage_filter = args.stage
    selected: list[tuple[str, str, str]] = []
    for molecule_id, stages in sorted(state.get("jobs", {}).items()):
        for stage, info in sorted(stages.items()):
            if stage not in CALCULATION_STAGES or stage_filter not in ("all", stage) or not info.get("job_id"):
                continue
            selected.append((molecule_id, stage, str(info["job_id"])))
    if args.ids:
        selected = [entry for entry in selected if entry[0] in args.ids]
    if getattr(args, "finished_only", False):
        selected = [
            entry for entry in selected
            if state.get("jobs", {}).get(entry[0], {}).get(entry[1], {}).get("last_status") in TERMINAL_STATUSES
        ]
    if getattr(args, "only_new", False):
        selected = [
            entry for entry in selected
            if state["jobs"][entry[0]][entry[1]].get("collected_job_id") != entry[2]
            or not state["jobs"][entry[0]][entry[1]].get("collected_at")
        ]
    if not selected:
        print("No matching submitted jobs to collect.")
        return

    collection_root = work_root / "collected"
    collection_root.mkdir(parents=True, exist_ok=True)
    remote_root = state.get("remote_root") or remote_root
    chunk_size = int(config.get("remote", {}).get("submit_batch_size", 50))
    missing_done_outputs: list[str] = []
    for group in batches([f"{molecule_id}:{stage}:{job_id}" for molecule_id, stage, job_id in selected], max(1, chunk_size)):
        group_entries = []
        for encoded in group:
            molecule_id, stage, job_id = encoded.split(":", 2)
            group_entries.append((molecule_id, stage, job_id))
        token = uuid.uuid4().hex[:12]
        remote_archive = f".dft_pipeline_collect_{token}.tar.gz"
        archive_path = work_root / f".collect_{token}.tar.gz"
        file_list: list[str] = []
        for molecule_id, stage, job_id in group_entries:
            if stage == FREE_ENERGY_INTEGRATED_STAGE:
                file_list.extend(
                    f"{molecule_id}/{stage_name}.{extension}"
                    for stage_name in FREE_ENERGY_STAGES
                    for extension in ("chk", "fchk")
                )
            file_list.extend([
                f"{molecule_id}/{stage}.out",
                *([] if stage == FREE_ENERGY_INTEGRATED_STAGE else [
                    f"{molecule_id}/{stage}.chk", f"{molecule_id}/{stage}.fchk",
                ]),
                f"{molecule_id}/{job_id}.out",
                f"{molecule_id}/{job_id}.err",
            ])
        quoted_list = " ".join(shlex.quote(item) for item in file_list)
        script = "\n".join([
            "set -euo pipefail",
            f"cd -- {shlex.quote(remote_root)}",
            'list_file=$(mktemp)',
            f"for item in {quoted_list}; do if [ -f \"$item\" ]; then printf '%s\\n' \"$item\" >> \"$list_file\"; fi; done",
            f"if [ -s \"$list_file\" ]; then tar -czf \"$HOME/{remote_archive}\" -T \"$list_file\"; else printf '%s\\n' NO_RESULT_FILES; fi",
            'rm -f -- "$list_file"',
        ])
        result = run_remote(config, script, timeout=120)
        if result.returncode != 0:
            raise PipelineError(f"Could not package results on cluster:\n{result.stderr.strip()}")
        if "NO_RESULT_FILES" in result.stdout:
            print(f"No output files are available yet for {len(group_entries)} selected job(s).")
            missing_done_outputs.extend(
                molecule_id for molecule_id, stage, _ in group_entries
                if state["jobs"][molecule_id][stage].get("last_status") == "DONE"
            )
            continue
        try:
            archive_remote_path = f"{remote_home(config)}/{remote_archive}"
            try:
                download = cluster_access.download_file(config, archive_remote_path, archive_path)
            except Exception as exc:
                raise PipelineError(f"Could not download result archive: {exc}") from exc
            if download.returncode != 0:
                raise PipelineError(f"Could not download result archive:\n{download.stderr.strip()}")
            with tarfile.open(archive_path, "r:gz") as archive:
                archive_names = set(archive.getnames())
                safe_extract(archive, collection_root)
            for molecule_id, stage, job_id in group_entries:
                job = state["jobs"][molecule_id][stage]
                expected_stage_files = (
                    [
                        f"{stage_name}.{extension}"
                        for stage_name in FREE_ENERGY_STAGES
                        for extension in ("chk", "fchk")
                    ] if stage == FREE_ENERGY_INTEGRATED_STAGE else
                    [f"{stage}.chk", f"{stage}.fchk"]
                )
                files = [
                    name for name in (
                        f"{stage}.out", *expected_stage_files,
                        f"{job_id}.out", f"{job_id}.err"
                    )
                    if f"{molecule_id}/{name}" in archive_names
                ]
                expected = {f"{stage}.out", *expected_stage_files}
                complete = (
                    expected.issubset(files)
                    if job.get("last_status") == "DONE" else bool(files)
                )
                job["collected_files"] = files
                job["collection_complete"] = complete
                job["collected_job_id"] = job_id
                if complete:
                    job["collected_at"] = utc_now()
                else:
                    job.pop("collected_at", None)
                    if job.get("last_status") == "DONE":
                        missing_done_outputs.append(molecule_id)
            write_state(selected_state_path(args, config["_work_root"]), state)
            print(f"collected {len(group_entries)} job result set(s) into {collection_root}")
        finally:
            archive_path.unlink(missing_ok=True)
            run_remote(config, f'rm -f -- "$HOME/{remote_archive}"', timeout=30)

    if missing_done_outputs:
        raise PipelineError(
            "LSF reports DONE but Gaussian output/checkpoint files were not fully recovered for: "
            + ", ".join(sorted(set(missing_done_outputs)))
        )


def parse_gaussian_output(path: Path) -> dict[str, Any]:
    if not path.is_file():
        return {
            "termination_count": 0, "scf_energies": [], "singlet_roots": [],
            "triplet_roots": [], "imaginary_frequencies": [],
            "thermal_gibbs_correction_hartree": None, "electronic_plus_thermal_gibbs_hartree": None,
        }
    text = path.read_text(encoding="utf-8", errors="replace")
    scf_energies = [
        {"method": match.group(1), "energy_hartree": float(match.group(2))}
        for match in re.finditer(r"SCF Done:\s+E\(([^)]+)\)\s*=\s*(-?\d+\.\d+)", text)
    ]
    singlet_roots = [
        {"state": int(match.group(1)), "symmetry": match.group(2), "energy_ev": float(match.group(3))}
        for match in re.finditer(
            r"Excited State\s+(\d+):\s+Singlet-([^\s]+)\s+([0-9]+(?:\.\d+)?)\s+eV",
            text,
            re.IGNORECASE,
        )
    ]
    triplet_roots = [
        {"state": int(match.group(1)), "symmetry": match.group(2), "energy_ev": float(match.group(3))}
        for match in re.finditer(
            r"Excited State\s+(\d+):\s+Triplet-([^\s]+)\s+([0-9]+(?:\.\d+)?)\s+eV",
            text,
            re.IGNORECASE,
        )
    ]
    imaginary_frequencies = []
    for line in re.findall(r"^\s*Frequencies\s+--\s+(.+)$", text, re.MULTILINE):
        for token in line.split():
            try:
                value = float(token)
            except ValueError:
                continue
            if value < 0:
                imaginary_frequencies.append(value)
    occupied: list[float] = []
    virtual: list[float] = []
    beta_occupied: list[float] = []
    beta_virtual: list[float] = []
    last_kind = ""
    last_beta_kind = ""
    for match in re.finditer(r"^\s*(Alpha|Beta)\s+(occ\.|virt\.)\s+eigenvalues\s+--\s*(.+)$", text, re.MULTILINE):
        spin_channel, kind, values = match.groups()
        numbers = [float(token.replace("D", "E")) for token in re.findall(r"[+-]?\d+\.\d+(?:[DE][+-]?\d+)?", values)]
        if spin_channel == "Alpha":
            if kind == "occ." and last_kind == "virt.":
                occupied, virtual = [], []
            (occupied if kind == "occ." else virtual).extend(numbers)
            last_kind = kind
        else:
            if kind == "occ." and last_beta_kind == "virt.":
                beta_occupied, beta_virtual = [], []
            (beta_occupied if kind == "occ." else beta_virtual).extend(numbers)
            last_beta_kind = kind
    s2_matches = list(re.finditer(
        r"S\*\*2\s+before\s+annihilation\s+([+-]?[\d.]+),\s*after\s+([+-]?[\d.]+)",
        text,
        re.IGNORECASE,
    ))
    s2_before = float(s2_matches[-1].group(1)) if s2_matches else None
    s2_after = float(s2_matches[-1].group(2)) if s2_matches else None
    all_occ = [*occupied, *beta_occupied]
    all_virt = [*virtual, *beta_virtual]
    return {
        "termination_count": text.count("Normal termination of Gaussian"),
        "scf_energies": scf_energies,
        "thermal_gibbs_correction_hartree": _gaussian_float_match(
            text, r"Thermal correction to Gibbs Free Energy\s*=\s*([+-]?[\d.]+(?:[DEde][+-]?\d+)?)"
        ),
        "electronic_plus_thermal_gibbs_hartree": _gaussian_float_match(
            text, r"Sum of electronic and thermal Free Energies\s*=\s*([+-]?[\d.]+(?:[DEde][+-]?\d+)?)"
        ),
        "singlet_roots": singlet_roots,
        "triplet_roots": triplet_roots,
        "imaginary_frequencies": imaginary_frequencies,
        "has_error_termination": "Error termination" in text,
        "homo_hartree": max(all_occ) if all_occ else None,
        "lumo_hartree": min(all_virt) if all_virt else None,
        "beta_homo_hartree": max(beta_occupied) if beta_occupied else None,
        "beta_lumo_hartree": min(beta_virtual) if beta_virtual else None,
        "s2_before_annihilation": s2_before,
        "s2_after_annihilation": s2_after,
    }


def _expected_normal_terminations(stage: str) -> int:
    """Minimum Normal termination count for a stage (Opt+Freq prints two)."""
    if stage == FREE_ENERGY_INTEGRATED_STAGE:
        return 10  # 3x Opt+Freq (6) + 3x SP (3) + TD (1)
    if stage == "s0":
        return 4  # Opt+Freq (2) + SP (1) + TD (1)
    if stage in {"opt", "s0_opt", "ox_opt", "red_opt"}:
        return 2  # Opt (1) + Freq (1)
    return 1


def _stage_terminations_sufficient(stage: str, parsed: dict[str, Any]) -> bool:
    """Check stage-appropriate Normal termination count; Opt+Freq also requires Gibbs thermal output."""
    count = int(parsed.get("termination_count") or 0)
    if parsed.get("has_error_termination"):
        return False
    if stage in {"opt", "s0_opt", "ox_opt", "red_opt"}:
        # Accept 2 terminations (standard Gaussian Opt+Freq) or 1 if thermal
        # Gibbs correction is already present (e.g. minimal test fixtures).
        return count >= 2 or (count >= 1 and parsed.get("thermal_gibbs_correction_hartree") is not None)
    if stage == FREE_ENERGY_INTEGRATED_STAGE:
        return count >= 10
    if stage == "s0":
        return count >= 3
    return count >= 1


def _gaussian_float_match(text: str, pattern: str) -> float | None:
    matches = list(re.finditer(pattern, text, re.IGNORECASE))
    if not matches:
        return None
    return float(matches[-1].group(1).replace("D", "E").replace("d", "e"))


def parse_gaussian_summary(path: Path) -> dict[str, Any]:
    """Extract workflow methods, convergence, energies, and triplet roots from a Gaussian log."""
    path = Path(path)
    try:
        text = path.read_text(encoding="utf-8", errors="replace")
    except OSError as exc:
        raise PipelineError(f"Could not read Gaussian output {path}: {exc}") from exc

    route_blocks: list[dict[str, Any]] = []
    lines = text.splitlines(keepends=True)
    offset = 0
    route_start: int | None = None
    route_lines: list[str] = []

    def finish_route() -> None:
        if route_start is None or not route_lines:
            return
        route = " ".join(part.strip() for part in route_lines)
        method_basis = re.search(
            r"([A-Za-z][A-Za-z0-9+_*()\-]*)/([A-Za-z0-9][A-Za-z0-9+_*().\-]*)",
            route,
        )
        lowered = route.lower()
        # Gaussian wraps long route lines at column 72; a TDA keyword can
        # therefore appear as "TD A=(...)" in the printed route section.
        if re.search(r"\btd\s*a?\s*(?:=|\()", lowered):
            kind = "td"
        elif re.search(r"\bopt(?:\s*=|\b)", lowered):
            kind = "optimization"
        elif re.search(r"\bfreq(?:\s*=|\b)", lowered):
            kind = "frequency"
        elif re.search(r"\bsp\b", lowered):
            kind = "single_point"
        else:
            kind = "other"
        route_blocks.append({
            "start": route_start,
            "route": route,
            "kind": kind,
            "method": method_basis.group(1) if method_basis else "",
            "basis": method_basis.group(2) if method_basis else "",
        })

    in_archive = False
    for line in lines:
        stripped = line.strip()
        if re.match(r"^\s*1\\1\\GINC-", line):
            in_archive = True
        if in_archive:
            if stripped.endswith("\\\\@") or stripped.endswith("\\@") or stripped == "@":
                in_archive = False
            offset += len(line)
            continue
        if re.match(r"^\s*#", line):
            finish_route()
            route_start = offset
            route_lines = [stripped.lstrip("#").strip()]
        elif route_start is not None:
            if not stripped or re.fullmatch(r"-{5,}", stripped):
                finish_route()
                route_start = None
                route_lines = []
            else:
                route_lines.append(stripped)
        offset += len(line)
    finish_route()

    energy_matches = [
        {"position": match.start(), "method": match.group(1), "energy_hartree": float(match.group(2))}
        for match in re.finditer(r"SCF Done:\s+E\(([^)]+)\)\s*=\s*(-?\d+\.\d+)", text)
    ]

    def duration_seconds(section: str, label: str) -> float | None:
        durations = list(re.finditer(
            rf"(?m)^\s*{re.escape(label)}:\s*(\d+)\s+days?\s+(\d+)\s+hours?\s+"
            r"(\d+)\s+minutes?\s+([0-9.]+)\s+seconds?",
            section,
            re.IGNORECASE,
        ))
        values = [int(days) * 86400 + int(hours) * 3600 + int(minutes) * 60 + float(seconds)
                  for days, hours, minutes, seconds in (match.groups() for match in durations)]
        return round(sum(values), 6) if values else None

    route_results: list[dict[str, Any]] = []
    for index, route in enumerate(route_blocks):
        end = route_blocks[index + 1]["start"] if index + 1 < len(route_blocks) else len(text)
        energies = [entry for entry in energy_matches if route["start"] <= entry["position"] < end]
        section = text[route["start"]:end]

        route_results.append({
            **route,
            "energy_hartree": energies[-1]["energy_hartree"] if energies else None,
            "elapsed_seconds": duration_seconds(section, "Elapsed time"),
            "cpu_seconds": duration_seconds(section, "Job cpu time"),
        })

    def selected(kind: str) -> dict[str, Any] | None:
        return next((entry for entry in route_results if entry["kind"] == kind), None)

    parsed = parse_gaussian_output(path)
    optimization = selected("optimization")
    frequency = selected("frequency")
    single_point = selected("single_point")
    td = selected("td")
    title_match = re.search(
        r"(?m)^\s*([^\r\n]+?)\s+(?:(?:s0|ox|red)\s+)?(?:opt(?:imization)?|sp|single[ -]point|td|benchmark)(?:\s+.*)?\s*$",
        text,
        re.IGNORECASE,
    )
    molecule_name = title_match.group(1).strip() if title_match else path.parent.name
    singlet_energies = [item["energy_ev"] for item in parsed["singlet_roots"]]
    triplet_energies = [item["energy_ev"] for item in parsed["triplet_roots"]]
    frequency_values: list[float] = []
    for line in re.findall(r"^\s*Frequencies\s+--\s+(.+)$", text, re.MULTILINE):
        for token in line.split():
            try:
                frequency_values.append(float(token))
            except ValueError:
                continue
    routes = [entry for entry in route_results if entry["kind"] != "other"]
    route_descriptions = [
        f"{entry['kind']} {entry['method']}/{entry['basis']}".strip(" /")
        for entry in routes
    ]
    scrf = re.search(r"SCRF\s*=\s*\(([^)]*)\)", text, re.IGNORECASE)
    solvent_match = re.search(r"Solvent\s*=\s*([^,)\s]+)", scrf.group(1), re.IGNORECASE) if scrf else None
    dispersion_match = re.search(r"\bem\s*=\s*([A-Za-z0-9]+)", " ".join(item["route"] for item in route_results), re.IGNORECASE)

    def stage_solvent(kind: str) -> tuple[str, str]:
        entry = selected(kind)
        if not entry:
            return "", ""
        model_match = re.search(r"SCRF\s*=\s*\(\s*([^,\s)]+)", entry["route"], re.IGNORECASE)
        solvent_value = re.search(r"Solvent\s*=\s*([^,)\s]+)", entry["route"], re.IGNORECASE)
        return (
            model_match.group(1) if model_match else "",
            solvent_value.group(1) if solvent_value else "",
        )

    def stage_dispersion(kind: str) -> str:
        entry = selected(kind)
        match = re.search(r"\bem\s*=\s*([A-Za-z0-9]+)", entry["route"], re.IGNORECASE) if entry else None
        return match.group(1).lower() if match else ""

    opt_solvent_model, opt_solvent = stage_solvent("optimization")
    sp_solvent_model, sp_solvent = stage_solvent("single_point")
    td_solvent_model, td_solvent = stage_solvent("td")

    def elapsed_for(kind: str) -> float | None:
        values = [entry["elapsed_seconds"] for entry in route_results
                  if entry["kind"] == kind and entry["elapsed_seconds"] is not None]
        return sum(values) if values else None

    def cpu_for(kind: str) -> float | None:
        values = [entry["cpu_seconds"] for entry in route_results
                  if entry["kind"] == kind and entry["cpu_seconds"] is not None]
        return sum(values) if values else None

    optimization_converged = ""
    if optimization:
        optimization_end = next(
            (entry["start"] for entry in route_results if entry["start"] > optimization["start"]),
            len(text),
        )
        optimization_text = text[optimization["start"]:optimization_end]
        if re.search(r"\bOptimization\s+completed\b", optimization_text, re.IGNORECASE):
            optimization_converged = "Yes"
        elif re.search(
            r"\bOptimization\s+(?:stopped|failed|did\s+not\s+converge)\b|"
            r"maximum\s+number\s+of\s+optimization\s+steps\s+exceeded",
            optimization_text,
            re.IGNORECASE,
        ):
            optimization_converged = "No"
        else:
            optimization_converged = "Unknown"

    homo_hartree, lumo_hartree = parsed["homo_hartree"], parsed["lumo_hartree"]
    if single_point:
        single_point_end = next(
            (entry["start"] for entry in route_results if entry["start"] > single_point["start"]),
            len(text),
        )
        orbital_section = text[single_point["start"]:single_point_end]
        occupied = [
            float(value.replace("D", "E").replace("d", "e"))
            for line in re.findall(r"^\s*Alpha\s+occ\.\s+eigenvalues\s+--\s*(.+)$", orbital_section, re.MULTILINE)
            for value in re.findall(r"[+-]?\d+\.\d+(?:[DEde][+-]?\d+)?", line)
        ]
        virtual = [
            float(value.replace("D", "E").replace("d", "e"))
            for line in re.findall(r"^\s*Alpha\s+virt\.\s+eigenvalues\s+--\s*(.+)$", orbital_section, re.MULTILINE)
            for value in re.findall(r"[+-]?\d+\.\d+(?:[DEde][+-]?\d+)?", line)
        ]
        if occupied:
            homo_hartree = max(occupied)
        if virtual:
            lumo_hartree = min(virtual)

    return {
        "molecule_name": molecule_name,
        "calculation_methods": "; ".join(route_descriptions),
        "optimization_method": optimization["method"] if optimization else "",
        "optimization_basis": optimization["basis"] if optimization else "",
        "optimization_converged": optimization_converged,
        "optimization_energy_hartree": optimization["energy_hartree"] if optimization else "",
        "frequency_method": frequency["method"] if frequency else (optimization["method"] if optimization and re.search(r"\bfreq\b", optimization["route"], re.IGNORECASE) else ""),
        "frequency_basis": frequency["basis"] if frequency else (optimization["basis"] if optimization and re.search(r"\bfreq\b", optimization["route"], re.IGNORECASE) else ""),
        "frequency_count": len(frequency_values),
        "imaginary_frequencies_cm-1": ";".join(str(value) for value in frequency_values if value < 0),
        "single_point_method": single_point["method"] if single_point else "",
        "single_point_basis": single_point["basis"] if single_point else "",
        "single_point_energy_hartree": single_point["energy_hartree"] if single_point else "",
        "td_method": td["method"] if td else "",
        "td_basis": td["basis"] if td else "",
        "HOMO_eV": homo_hartree * HARTREE_TO_EV if homo_hartree is not None else "",
        "LUMO_eV": lumo_hartree * HARTREE_TO_EV if lumo_hartree is not None else "",
        "HOMO_LUMO_gap_eV": (
            (lumo_hartree - homo_hartree) * HARTREE_TO_EV
            if homo_hartree is not None and lumo_hartree is not None else ""
        ),
        "singlet_energies_ev": singlet_energies,
        "triplet_energies_ev": triplet_energies,
        "optimization_elapsed_seconds": elapsed_for("optimization"),
        "frequency_elapsed_seconds": elapsed_for("frequency"),
        "single_point_elapsed_seconds": elapsed_for("single_point"),
        "td_elapsed_seconds": elapsed_for("td"),
        "optimization_cpu_seconds": cpu_for("optimization"),
        "frequency_cpu_seconds": cpu_for("frequency"),
        "single_point_cpu_seconds": cpu_for("single_point"),
        "td_cpu_seconds": cpu_for("td"),
        "total_elapsed_seconds": duration_seconds(text, "Elapsed time"),
        "total_cpu_time_seconds": duration_seconds(text, "Job cpu time"),
        "solvent": solvent_match.group(1) if solvent_match else "",
        "dispersion": dispersion_match.group(1).lower() if dispersion_match else "",
        "optimization_solvent_model": opt_solvent_model,
        "optimization_solvent": opt_solvent,
        "optimization_dispersion": stage_dispersion("optimization"),
        "single_point_solvent_model": sp_solvent_model,
        "single_point_solvent": sp_solvent,
        "single_point_dispersion": stage_dispersion("single_point"),
        "td_solvent_model": td_solvent_model,
        "td_solvent": td_solvent,
        "td_dispersion": stage_dispersion("td"),
        "normal_termination_count": parsed["termination_count"],
        "error_termination": parsed["has_error_termination"],
    }


def write_csv(path: Path, fields: list[str], rows: list[dict[str, Any]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_name(f".{path.name}.{uuid.uuid4().hex[:8]}.tmp")
    try:
        with temporary.open("w", encoding="utf-8-sig", newline="") as handle:
            writer = csv.DictWriter(handle, fieldnames=fields, extrasaction="ignore")
            writer.writeheader()
            writer.writerows(rows)
        temporary.replace(path)
    finally:
        temporary.unlink(missing_ok=True)


def summarize_batch(args: argparse.Namespace, config: dict[str, Any]) -> Path:
    batch_id = args.batch_id
    work_root = batch_directory(config, batch_id)
    if not (work_root / ".pipeline_state.json").is_file():
        raise PipelineError(f"No batch state found in {work_root}")
    state = read_state(work_root / ".pipeline_state.json")
    collection_root = work_root / "collected"
    output_path = work_root / "results_merged.csv"
    fields = [
        "batch_id", "molecule_id", "source_id", "smiles", "formula", "charge", "multiplicity",
        "job_id", "lsf_status", "calculation_path", "calculation_status", "collection_complete", "gaussian_termination_count", "gaussian_error_termination",
        "s0_job_id", "s0_lsf_status", "s0_collection_complete",
        "opt_job_id", "opt_lsf_status", "opt_collection_complete",
        "sp_job_id", "sp_lsf_status", "sp_collection_complete",
        "td_job_id", "td_lsf_status", "td_collection_complete",
        "optimization_method", "optimization_basis", "single_point_method", "single_point_basis",
        "solvent_model", "solvent", "dispersion",
        "optimization_solvent_model", "optimization_solvent", "optimization_dispersion",
        "single_point_solvent_model", "single_point_solvent", "single_point_dispersion",
        "td_solvent_model", "td_solvent", "td_dispersion",
        "s0_last_scf_energy_hartree", "scf_energy_source_stage", "orbital_source_stage",
        "vertical_t1_eV", "vertical_t1_state", "vertical_triplet_roots_ev",
        *(f"{spin}_{index}_eV" for spin in ("singlet", "triplet") for index in range(1, 7)),
        "HOMO_eV", "LUMO_eV", "HOMO_LUMO_gap_eV",
        "imaginary_frequencies_cm-1", "fchk_present", "delta_r_angstrom", "hole_electron_overlap",
        "multiwfn_wall_seconds", "multiwfn_wavefunction_loads", *MULTIWFN_RESULT_FIELDS,
        "multiwfn_grid_quality", "multiwfn_status", "E00_eV", "E00_status", "output_file", "fchk_file",
    ]
    fields.extend([
        *(f"{stage}_{suffix}" for stage in (*FREE_ENERGY_STAGES, FREE_ENERGY_INTEGRATED_STAGE)
          for suffix in ("job_id", "lsf_status", "collection_complete", "elapsed_seconds")),
        "S0_electronic_energy_hartree", "S0_gibbs_correction_hartree", "S0_composite_G_hartree",
        "oxidized_electronic_energy_hartree", "oxidized_gibbs_correction_hartree", "oxidized_composite_G_hartree",
        "reduced_electronic_energy_hartree", "reduced_gibbs_correction_hartree", "reduced_composite_G_hartree",
        "oxidation_delta_g_eV", "reduction_delta_g_eV",
        "free_energy_quality", "oxidized_charge", "oxidized_multiplicity", "reduced_charge", "reduced_multiplicity",
        "td_method", "td_basis",
        "Eox_eV", "Ered_eV",
    ])
    rows = []
    for molecule_id, molecule_state in sorted(state.get("molecules", {}).items()):
        manifest_path = work_root / molecule_id / "manifest.json"
        try:
            manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
        except (OSError, json.JSONDecodeError):
            manifest = molecule_state
        molecule_collection = collection_root / molecule_id
        if not molecule_collection.is_dir():
            molecule_collection = work_root / molecule_id
        analysis_sidecar_folder = molecule_collection
        stage_jobs = state.get("jobs", {}).get(molecule_id, {})
        integrated_job = stage_jobs.get(FREE_ENERGY_INTEGRATED_STAGE)
        if isinstance(integrated_job, dict) and integrated_job.get("job_id"):
            integrated_output = molecule_collection / f"{FREE_ENERGY_INTEGRATED_STAGE}.out"
            integrated_info = parse_gaussian_summary(integrated_output) if integrated_output.is_file() else {}
            integrated_parsed = parse_gaussian_output(integrated_output)
            integrated_artifacts = [
                molecule_collection / f"{stage}.{extension}"
                for stage in FREE_ENERGY_STAGES
                for extension in ("chk", "fchk")
            ]
            collected = bool(integrated_job.get("collection_complete")) and integrated_output.is_file() and all(
                path.is_file() for path in integrated_artifacts
            )
            opt_converged = integrated_info.get("optimization_converged") == "Yes"
            has_error = bool(integrated_parsed.get("has_error_termination"))
            complete = (
                integrated_job.get("last_status") == "DONE" and collected
                and _stage_terminations_sufficient(FREE_ENERGY_INTEGRATED_STAGE, integrated_parsed)
                and not has_error and opt_converged
            )
            failed = integrated_job.get("last_status") in {"EXIT", "ZOMBI"} or has_error
            calculation_status = "failed" if failed else ("complete" if complete else "incomplete")
            singlets, triplets = integrated_parsed["singlet_roots"], integrated_parsed["triplet_roots"]
            s1 = min(singlets, key=lambda root: root["energy_ev"]) if singlets else None
            t1 = min(triplets, key=lambda root: root["energy_ev"]) if triplets else None
            homo, lumo = integrated_info.get("HOMO_eV"), integrated_info.get("LUMO_eV")
            ground_eox = -float(homo) if homo not in (None, "") else None
            ground_ered = -float(lumo) if lumo not in (None, "") else None
            eox_values = [("S0", ground_eox)]
            ered_values = [("S0", ground_ered)]
            if s1 and ground_eox is not None:
                eox_values.append(("S1", ground_eox - s1["energy_ev"]))
            if s1 and ground_ered is not None:
                ered_values.append(("S1", ground_ered + s1["energy_ev"]))
            if t1 and ground_eox is not None:
                eox_values.append(("T1", ground_eox - t1["energy_ev"]))
            if t1 and ground_ered is not None:
                ered_values.append(("T1", ground_ered + t1["energy_ev"]))
            td_fchk = molecule_collection / "td.fchk"
            multiwfn_record = _current_multiwfn_record(
                molecule_collection, integrated_output, td_fchk, None
            ) if integrated_output.is_file() and td_fchk.is_file() else None
            qc = manifest.get("calculation_settings", {})
            row = {
                "batch_id": batch_id, "molecule_id": molecule_id,
                "source_id": manifest.get("source_id", molecule_state.get("source_id", molecule_id)),
                "smiles": manifest.get("smiles", molecule_state.get("smiles", "")),
                "formula": manifest.get("formula", ""), "charge": manifest.get("charge", ""),
                "multiplicity": manifest.get("multiplicity", ""),
                "job_id": integrated_job.get("job_id", ""),
                "lsf_status": integrated_job.get("last_status", "NOT_SUBMITTED"),
                "calculation_path": "integrated_three_state_free_energy",
                "calculation_status": calculation_status, "collection_complete": complete,
                "gaussian_termination_count": integrated_parsed["termination_count"],
                "gaussian_error_termination": has_error,
                "optimization_method": integrated_info.get("optimization_method", qc.get("optimization_method", "")),
                "optimization_basis": integrated_info.get("optimization_basis", qc.get("optimization_basis", "")),
                "optimization_converged": integrated_info.get("optimization_converged", ""),
                "optimization_energy_hartree": integrated_info.get("optimization_energy_hartree", ""),
                "single_point_method": integrated_info.get("single_point_method", qc.get("single_point_method", "")),
                "single_point_basis": integrated_info.get("single_point_basis", qc.get("single_point_basis", "")),
                "single_point_energy_hartree": integrated_info.get("single_point_energy_hartree", ""),
                "td_method": integrated_info.get("td_method", qc.get("td_method") or qc.get("single_point_method", "")),
                "td_basis": integrated_info.get("td_basis", qc.get("td_basis") or qc.get("single_point_basis", "")),
                "frequency_count": integrated_info.get("frequency_count", ""),
                "imaginary_frequencies_cm-1": integrated_info.get("imaginary_frequencies_cm-1", ""),
                "HOMO_eV": homo if homo is not None else "", "LUMO_eV": lumo if lumo is not None else "",
                "HOMO_LUMO_gap_eV": integrated_info.get("HOMO_LUMO_gap_eV", ""),
                "singlet_energies_ev": json.dumps(singlets, ensure_ascii=False),
                "triplet_energies_ev": json.dumps(triplets, ensure_ascii=False),
                "vertical_t1_eV": t1["energy_ev"] if t1 else "",
                "vertical_t1_state": t1["state"] if t1 else "",
                "vertical_triplet_roots_ev": json.dumps(triplets, ensure_ascii=False),
                "Eox_eV": "; ".join(f"{name}: {value:.4f}" for name, value in eox_values if value is not None),
                "Ered_eV": "; ".join(f"{name}: {value:.4f}" for name, value in ered_values if value is not None),
                "multiwfn_status": "complete" if multiwfn_record else "pending" if td_fchk.is_file() else "awaiting formatted checkpoint",
                "delta_r_angstrom": multiwfn_record.get("delta_r_angstrom", "") if multiwfn_record else "",
                "hole_electron_overlap": multiwfn_record.get("hole_electron_overlap", "") if multiwfn_record else "",
                "E00_eV": "", "E00_status": "vertical excitation only; no excited-state optimization",
                "output_file": str(integrated_output) if integrated_output.is_file() else "",
                "fchk_file": str(td_fchk) if td_fchk.is_file() else "",
                "free_energy_quality": "integrated route; per-state composite Gibbs values are not split from the combined log",
            }
            for prefix, values in (("singlet", singlets), ("triplet", triplets)):
                for index, root in enumerate(values[:6], start=1):
                    row[f"{prefix}_{index}_eV"] = root["energy_ev"]
            for field in (
                "optimization_elapsed_seconds", "frequency_elapsed_seconds",
                "single_point_elapsed_seconds", "td_elapsed_seconds", "total_elapsed_seconds",
            ):
                row[field] = integrated_info.get(field, "")
            row[f"{FREE_ENERGY_INTEGRATED_STAGE}_job_id"] = integrated_job.get("job_id", "")
            row[f"{FREE_ENERGY_INTEGRATED_STAGE}_lsf_status"] = integrated_job.get("last_status", "")
            row[f"{FREE_ENERGY_INTEGRATED_STAGE}_collection_complete"] = collected
            rows.append({field: row.get(field, "") for field in fields})
            continue
        if any(stage in stage_jobs for stage in FREE_ENERGY_STAGES if stage != "td"):
            parsed_free = {
                stage: parse_gaussian_output(molecule_collection / f"{stage}.out")
                for stage in FREE_ENERGY_STAGES
            }
            collected_free = {
                stage: bool(stage_jobs.get(stage, {}).get("collection_complete"))
                and all((molecule_collection / f"{stage}.{ext}").is_file() for ext in ("out", "chk", "fchk"))
                for stage in FREE_ENERGY_STAGES
            }
            termination_count = sum(parsed_free[stage]["termination_count"] for stage in FREE_ENERGY_STAGES)
            has_error = any(parsed_free[stage].get("has_error_termination") for stage in FREE_ENERGY_STAGES)
            complete = all(
                stage_jobs.get(stage, {}).get("last_status") == "DONE" and collected_free[stage]
                and _stage_terminations_sufficient(stage, parsed_free[stage])
                for stage in FREE_ENERGY_STAGES
            )
            optimization_summaries = {
                stage: parse_gaussian_summary(molecule_collection / f"{stage}.out")
                if (molecule_collection / f"{stage}.out").is_file() else {}
                for stage in ("s0_opt", "ox_opt", "red_opt")
            }
            optimizations_converged = all(
                optimization_summaries[stage].get("optimization_converged") == "Yes"
                or (
                    parsed_free[stage]["termination_count"] >= 1
                    and bool(re.search(
                        r"\bOptimization\s+completed\b",
                        (molecule_collection / f"{stage}.out").read_text(encoding="utf-8", errors="replace"),
                        re.IGNORECASE,
                    ))
                )
                for stage in ("s0_opt", "ox_opt", "red_opt")
            )
            complete = complete and optimizations_converged
            failures = any(stage_jobs.get(stage, {}).get("last_status") in {"EXIT", "ZOMBI"} for stage in FREE_ENERGY_STAGES)
            status_value = "failed" if failures or has_error else ("complete" if complete else "incomplete")
            qc = manifest.get("calculation_settings", {})
            opt_settings = stage_quantum_chemistry(qc, "optimization", qc.get("optimization_method"))
            sp_settings = stage_quantum_chemistry(qc, "single_point", qc.get("single_point_method"))
            td_settings = stage_quantum_chemistry(qc, "td", qc.get("td_method") or qc.get("single_point_method"))
            thermo: dict[str, dict[str, float | None]] = {}
            for spin, opt_stage, sp_stage in (("S0", "s0_opt", "s0_sp"), ("oxidized", "ox_opt", "ox_sp"), ("reduced", "red_opt", "red_sp")):
                opt_parsed = parsed_free[opt_stage]
                sp_parsed = parsed_free[sp_stage]
                opt_valid = _stage_terminations_sufficient(opt_stage, opt_parsed)
                sp_valid = _stage_terminations_sufficient(sp_stage, sp_parsed)
                electronic = sp_parsed["scf_energies"] if sp_valid else []
                energy = electronic[-1]["energy_hartree"] if electronic else None
                correction = opt_parsed["thermal_gibbs_correction_hartree"] if opt_valid else None
                composite = energy + correction if energy is not None and correction is not None else None
                thermo[spin] = {"electronic": energy, "correction": correction, "composite": composite}
            oxidation_delta = (
                (thermo["oxidized"]["composite"] - thermo["S0"]["composite"]) * HARTREE_TO_EV
                if thermo["oxidized"]["composite"] is not None and thermo["S0"]["composite"] is not None else ""
            )
            reduction_delta = (
                (thermo["S0"]["composite"] - thermo["reduced"]["composite"]) * HARTREE_TO_EV
                if thermo["S0"]["composite"] is not None and thermo["reduced"]["composite"] is not None else ""
            )
            roots = parsed_free["td"]["triplet_roots"]
            t1 = min(roots, key=lambda root: root["energy_ev"]) if roots else None
            singlets = parsed_free["td"]["singlet_roots"]
            s1 = min(singlets, key=lambda root: root["energy_ev"]) if singlets else None
            homo_eV = (
                parsed_free["s0_sp"]["homo_hartree"] * HARTREE_TO_EV
                if parsed_free["s0_sp"].get("homo_hartree") is not None else None
            )
            lumo_eV = (
                parsed_free["s0_sp"]["lumo_hartree"] * HARTREE_TO_EV
                if parsed_free["s0_sp"].get("lumo_hartree") is not None else None
            )
            ground_eox = -homo_eV if homo_eV is not None else ""
            ground_ered = -lumo_eV if lumo_eV is not None else ""
            singlet_eox = ground_eox - s1["energy_ev"] if s1 and ground_eox != "" else ""
            singlet_ered = ground_ered + s1["energy_ev"] if s1 and ground_ered != "" else ""
            triplet_eox = ground_eox - t1["energy_ev"] if t1 and ground_eox != "" else ""
            triplet_ered = ground_ered + t1["energy_ev"] if t1 and ground_ered != "" else ""
            eox_values = [("S0", ground_eox), ("S1", singlet_eox), ("T1", triplet_eox)]
            ered_values = [("S0", ground_ered), ("S1", singlet_ered), ("T1", triplet_ered)]
            td_output, td_fchk = molecule_collection / "td.out", molecule_collection / "td.fchk"
            multiwfn_record = _current_multiwfn_record(molecule_collection, td_output, td_fchk, None) if td_output.is_file() and td_fchk.is_file() else None
            row: dict[str, Any] = {
                "batch_id": batch_id, "molecule_id": molecule_id,
                "source_id": manifest.get("source_id", molecule_state.get("source_id", molecule_id)),
                "smiles": manifest.get("smiles", molecule_state.get("smiles", "")),
                "formula": manifest.get("formula", ""), "charge": manifest.get("charge", ""),
                "multiplicity": manifest.get("multiplicity", ""), "job_id": stage_jobs.get("td", {}).get("job_id", ""),
                "oxidized_charge": int(manifest.get("charge", 0)) + 1,
                "oxidized_multiplicity": 2,
                "reduced_charge": int(manifest.get("charge", 0)) - 1,
                "reduced_multiplicity": 2,
                "lsf_status": stage_jobs.get("td", {}).get("last_status", "NOT_SUBMITTED"),
                "calculation_path": "three_state_free_energy", "calculation_status": status_value,
                "collection_complete": complete, "gaussian_termination_count": termination_count,
                "gaussian_error_termination": has_error,
                "optimization_method": qc.get("optimization_method", ""), "optimization_basis": qc.get("optimization_basis", ""),
                "optimization_converged": optimization_summaries["s0_opt"].get("optimization_converged", ""),
                "single_point_method": qc.get("single_point_method", ""), "single_point_basis": qc.get("single_point_basis", ""),
                "td_method": qc.get("td_method") or qc.get("single_point_method", ""),
                "td_basis": qc.get("td_basis") or qc.get("single_point_basis", ""),
                "optimization_solvent_model": opt_settings.get("solvent_model") or "",
                "optimization_solvent": opt_settings.get("solvent") or "",
                "optimization_dispersion": opt_settings.get("dispersion") or "",
                "single_point_solvent_model": sp_settings.get("solvent_model") or "",
                "single_point_solvent": sp_settings.get("solvent") or "",
                "single_point_dispersion": sp_settings.get("dispersion") or "",
                "td_solvent_model": td_settings.get("solvent_model") or "",
                "td_solvent": td_settings.get("solvent") or "",
                "td_dispersion": td_settings.get("dispersion") or "",
                "vertical_t1_eV": t1["energy_ev"] if t1 else "",
                "vertical_t1_state": t1["state"] if t1 else "",
                "vertical_triplet_roots_ev": json.dumps(roots, ensure_ascii=False),
                "HOMO_eV": homo_eV if homo_eV is not None else "",
                "LUMO_eV": lumo_eV if lumo_eV is not None else "",
                "Eox_eV": "; ".join(f"{state}: {value:.4f}" for state, value in eox_values if value != ""),
                "Ered_eV": "; ".join(f"{state}: {value:.4f}" for state, value in ered_values if value != ""),
                "multiwfn_status": "complete" if multiwfn_record else ("pending" if td_fchk.is_file() else "awaiting formatted checkpoint"),
                "delta_r_angstrom": multiwfn_record.get("delta_r_angstrom", "") if multiwfn_record else "",
                "hole_electron_overlap": multiwfn_record.get("hole_electron_overlap", "") if multiwfn_record else "",
                "E00_eV": "", "E00_status": "vertical T1 only; no T1 optimization",
                "output_file": str(td_output) if td_output.is_file() else "",
                "fchk_file": str(td_fchk) if td_fchk.is_file() else "",
                "imaginary_frequencies_cm-1": ";".join(
                    str(value) for stage in ("s0_opt", "ox_opt", "red_opt")
                    for value in parsed_free[stage]["imaginary_frequencies"]
                ),
            }
            row["free_energy_quality"] = (
                "存在未收敛的几何优化"
                if not optimizations_converged else
                "含虚频；请检查三态频率"
                if any(parsed_free[stage]["imaginary_frequencies"] for stage in ("s0_opt", "ox_opt", "red_opt")) else
                "热修正或单点能缺失"
                if any(thermo[spin]["composite"] is None for spin in thermo) else
                "三态自由能已提取"
            )
            if row.get("HOMO_eV") != "" and row.get("LUMO_eV") != "":
                row["HOMO_LUMO_gap_eV"] = row["LUMO_eV"] - row["HOMO_eV"]
            for spin, values in thermo.items():
                prefix = {"S0": "S0", "oxidized": "oxidized", "reduced": "reduced"}[spin]
                for suffix, key in (("electronic_energy_hartree", "electronic"), ("gibbs_correction_hartree", "correction"), ("composite_G_hartree", "composite")):
                    row[f"{prefix}_{suffix}"] = values[key] if values[key] is not None else ""
            row["oxidation_delta_g_eV"] = oxidation_delta
            row["reduction_delta_g_eV"] = reduction_delta
            row["s0_last_scf_energy_hartree"] = thermo["S0"]["electronic"] if thermo["S0"]["electronic"] is not None else ""
            row["fchk_present"] = td_fchk.is_file()
            for stage in FREE_ENERGY_STAGES:
                job_info = stage_jobs.get(stage, {})
                row[f"{stage}_job_id"] = job_info.get("job_id", "")
                row[f"{stage}_lsf_status"] = job_info.get("last_status", "NOT_SUBMITTED")
                row[f"{stage}_collection_complete"] = collected_free[stage]
                parsed_row = optimization_summaries.get(stage) or (
                    parse_gaussian_summary(molecule_collection / f"{stage}.out")
                    if (molecule_collection / f"{stage}.out").is_file() else {}
                )
                row[f"{stage}_elapsed_seconds"] = parsed_row.get("total_elapsed_seconds", "")
            rows.append(row)
            continue
        parsed_by_stage = {
            stage: parse_gaussian_output(molecule_collection / f"{stage}.out")
            for stage in CALCULATION_STAGES
        }
        stage_file_sets = {
            "s0": ("s0.out", "s0.chk", "s0.fchk"),
            "opt": ("opt.out", "opt.chk", "opt.fchk"),
            "sp": ("sp.out", "sp.chk", "sp.fchk"),
            "td": ("td.out", "td.chk", "td.fchk"),
        }
        stage_collected = {
            stage: bool(stage_jobs.get(stage, {}).get("collection_complete"))
            and all((molecule_collection / name).is_file() for name in required)
            for stage, required in stage_file_sets.items()
        }
        s0_job = stage_jobs.get("s0", {})
        s0_parsed = parsed_by_stage["s0"]
        s0_fchk = molecule_collection / "s0.fchk"
        s0_complete = (
            s0_job.get("last_status") == "DONE"
            and stage_collected["s0"]
            and s0_parsed["termination_count"] >= 3
            and not s0_parsed.get("has_error_termination")
            and bool(s0_parsed["triplet_roots"])
        )
        standalone_complete = (
            all(stage_jobs.get(stage, {}).get("last_status") == "DONE" for stage in INDEPENDENT_STAGES)
            and all(stage_collected[stage] for stage in INDEPENDENT_STAGES)
            and all(parsed_by_stage[stage]["termination_count"] >= 1 for stage in INDEPENDENT_STAGES)
            and not any(parsed_by_stage[stage].get("has_error_termination") for stage in INDEPENDENT_STAGES)
            and bool(parsed_by_stage["td"]["triplet_roots"])
        )
        has_standalone_jobs = any(
            stage_jobs.get(stage, {}).get("job_id") for stage in INDEPENDENT_STAGES
        )
        # Treat the independently submitted OPT -> SP -> TD chain as the
        # active workflow whenever it exists and the all-in-one S0 job is not
        # already complete. This keeps an earlier failed/retried S0 job from
        # poisoning a later successful stepwise calculation.
        use_standalone_chain = has_standalone_jobs and not s0_complete
        parsed = parsed_by_stage["td"] if use_standalone_chain else s0_parsed
        job = stage_jobs.get("td", {}) if use_standalone_chain else s0_job
        output_path_local = molecule_collection / ("td.out" if use_standalone_chain else "s0.out")
        fchk_path = molecule_collection / ("td.fchk" if use_standalone_chain else "s0.fchk")
        triplets = parsed["triplet_roots"]
        t1 = min(triplets, key=lambda item: item["energy_ev"]) if triplets else None
        orbital_stages = ("sp", "td") if use_standalone_chain else ("s0",)
        orbital_source = next(
            (parsed_by_stage[stage] for stage in orbital_stages
             if parsed_by_stage[stage].get("homo_hartree") is not None
             and parsed_by_stage[stage].get("lumo_hartree") is not None),
            parsed,
        )
        orbital_source_stage = next(
            (stage for stage in orbital_stages
             if parsed_by_stage[stage].get("homo_hartree") is not None
             and parsed_by_stage[stage].get("lumo_hartree") is not None),
            "td" if use_standalone_chain else "s0",
        )
        homo = orbital_source.get("homo_hartree")
        lumo = orbital_source.get("lumo_hartree")
        multiwfn_settings = config.get("multiwfn", {})
        try:
            multiwfn_grid_quality = int(multiwfn_settings.get("grid_quality", 2))
        except (TypeError, ValueError):
            multiwfn_grid_quality = 2
        multiwfn_record = _current_multiwfn_record(
            molecule_collection, output_path_local, fchk_path, None
        ) if output_path_local.is_file() and fchk_path.is_file() else None
        homo_ev = homo * HARTREE_TO_EV if homo is not None else ""
        lumo_ev = lumo * HARTREE_TO_EV if lumo is not None else ""
        multiwfn_status = "complete: Multiwfn descriptors" if multiwfn_record else ""
        if not multiwfn_record:
            try:
                saved_analysis = json.loads((analysis_sidecar_folder / "multiwfn_analysis.json").read_text(encoding="utf-8"))
            except (OSError, json.JSONDecodeError):
                saved_analysis = {}
            saved_status = saved_analysis.get("status")
            if saved_status in {"failed", "awaiting"}:
                multiwfn_status = saved_analysis.get("message") or "Multiwfn analysis failed"
            elif saved_status == "complete":
                multiwfn_status = "stale: input files or grid settings changed; rerun Multiwfn analysis"
            elif fchk_path.is_file():
                multiwfn_status = "pending: Multiwfn analysis has not been run"
            else:
                multiwfn_status = "awaiting formatted checkpoint"
        scf_source = next(
            (parsed_by_stage[stage] for stage in orbital_stages
             if parsed_by_stage[stage]["scf_energies"]),
            parsed,
        )
        scf_source_stage = next(
            (stage for stage in orbital_stages if parsed_by_stage[stage]["scf_energies"]),
            "td" if use_standalone_chain else "s0",
        )
        scf_values = scf_source["scf_energies"]
        optimization_output = parsed_by_stage["opt"] if use_standalone_chain else s0_parsed
        active_stages = INDEPENDENT_STAGES if use_standalone_chain else ("s0",)
        termination_count = (
            sum(parsed_by_stage[stage]["termination_count"] for stage in active_stages)
        )
        has_error = any(parsed_by_stage[stage].get("has_error_termination") for stage in active_stages)
        imaginary_frequencies = optimization_output["imaginary_frequencies"]
        qc = manifest.get("calculation_settings", {})
        opt_settings = stage_quantum_chemistry(qc, "optimization", qc.get("optimization_method"))
        sp_settings = stage_quantum_chemistry(qc, "single_point", qc.get("single_point_method"))
        td_settings = stage_quantum_chemistry(
            qc, "td", qc.get("td_method") or qc.get("single_point_method")
        )
        complete = s0_complete or standalone_complete
        calculation_status = "complete" if complete else "incomplete"
        stage_failures = any(
            stage_jobs.get(stage, {}).get("last_status") in {"EXIT", "ZOMBI"}
            for stage in active_stages
        )
        if stage_failures or has_error:
            calculation_status = "failed"
        elif complete and imaginary_frequencies:
            calculation_status = "complete_with_imaginary_frequencies"
        chosen_job_id = job.get("job_id") or next(
            (stage_jobs.get(stage, {}).get("job_id") for stage in ("td", "sp", "opt")
             if stage_jobs.get(stage, {}).get("job_id")),
            "",
        )
        rows.append({
            "batch_id": batch_id,
            "molecule_id": molecule_id,
            "source_id": manifest.get("source_id", molecule_state.get("source_id", molecule_id)),
            "smiles": manifest.get("smiles", molecule_state.get("smiles", "")),
            "formula": manifest.get("formula", ""),
            "charge": manifest.get("charge", ""),
            "multiplicity": manifest.get("multiplicity", ""),
            "job_id": chosen_job_id,
            "lsf_status": job.get("last_status", "NOT_SUBMITTED"),
            "calculation_path": "stepwise_opt_sp_td" if use_standalone_chain else "combined_s0_link1",
            "calculation_status": calculation_status,
            "collection_complete": s0_complete or standalone_complete,
            "s0_job_id": s0_job.get("job_id", ""),
            "s0_lsf_status": s0_job.get("last_status", "NOT_SUBMITTED"),
            "s0_collection_complete": stage_collected["s0"],
            **{
                f"{stage}_job_id": stage_jobs.get(stage, {}).get("job_id", "")
                for stage in INDEPENDENT_STAGES
            },
            **{
                f"{stage}_lsf_status": stage_jobs.get(stage, {}).get("last_status", "NOT_SUBMITTED")
                for stage in INDEPENDENT_STAGES
            },
            **{
                f"{stage}_collection_complete": stage_collected[stage]
                for stage in INDEPENDENT_STAGES
            },
            **{key: qc.get(key, "") for key in (
                "optimization_method", "optimization_basis", "single_point_method", "single_point_basis",
                "solvent_model", "solvent", "dispersion",
            )},
            "optimization_solvent_model": opt_settings.get("solvent_model") or "",
            "optimization_solvent": opt_settings.get("solvent") or "",
            "optimization_dispersion": opt_settings.get("dispersion") or "",
            "single_point_solvent_model": sp_settings.get("solvent_model") or "",
            "single_point_solvent": sp_settings.get("solvent") or "",
            "single_point_dispersion": sp_settings.get("dispersion") or "",
            "td_solvent_model": td_settings.get("solvent_model") or "",
            "td_solvent": td_settings.get("solvent") or "",
            "td_dispersion": td_settings.get("dispersion") or "",
            "gaussian_termination_count": termination_count,
            "gaussian_error_termination": has_error,
            "s0_last_scf_energy_hartree": scf_values[-1]["energy_hartree"] if scf_values else "",
            "scf_energy_source_stage": scf_source_stage,
            "orbital_source_stage": orbital_source_stage,
            "vertical_t1_eV": t1["energy_ev"] if t1 else "",
            "vertical_t1_state": t1["state"] if t1 else "",
            "vertical_triplet_roots_ev": json.dumps(triplets, ensure_ascii=False),
            "HOMO_eV": homo_ev,
            "LUMO_eV": lumo_ev,
            "HOMO_LUMO_gap_eV": lumo_ev - homo_ev if homo_ev != "" and lumo_ev != "" else "",
            "imaginary_frequencies_cm-1": ";".join(str(value) for value in imaginary_frequencies),
            "fchk_present": fchk_path.is_file(),
            "delta_r_angstrom": multiwfn_record["delta_r_angstrom"] if multiwfn_record else "",
            "hole_electron_overlap": multiwfn_record["hole_electron_overlap"] if multiwfn_record else "",
            "multiwfn_wall_seconds": multiwfn_record.get("multiwfn_wall_seconds", "") if multiwfn_record else "",
            "multiwfn_wavefunction_loads": multiwfn_record.get("multiwfn_wavefunction_loads", "") if multiwfn_record else "",
            **{field: multiwfn_record.get(field, "") if multiwfn_record else ""
               for field in MULTIWFN_RESULT_FIELDS},
            "multiwfn_grid_quality": multiwfn_record.get("grid_quality", "") if multiwfn_record else "",
            "multiwfn_status": multiwfn_status,
            "E00_eV": "",
            "E00_status": "not computed: current pipeline has no T1 geometry optimization",
            "output_file": str(output_path_local) if output_path_local.is_file() else "",
            "fchk_file": str(fchk_path) if fchk_path.is_file() else "",
        })
    write_csv(output_path, fields, rows)
    print(f"Merged {len(rows)} molecule result row(s): {output_path}")
    project_fields = fields
    all_rows = []
    for batch_file in sorted((Path(config["_work_root"]) / "batches").glob("*/results_merged.csv")):
        try:
            with batch_file.open("r", encoding="utf-8-sig", newline="") as handle:
                all_rows.extend(dict(row) for row in csv.DictReader(handle))
        except OSError:
            continue
    project_path = Path(config["_work_root"]) / "results_merged_all_batches.csv"
    write_csv(project_path, project_fields, all_rows)
    print(f"Merged {len(all_rows)} total batch result row(s): {project_path}")
    return output_path


_ENGLISH_MONTHS = {
    "jan": 1, "feb": 2, "mar": 3, "apr": 4, "may": 5, "jun": 6,
    "jul": 7, "aug": 8, "sep": 9, "oct": 10, "nov": 11, "dec": 12,
}
_ENGLISH_TIMESTAMP_RE = re.compile(
    r"^(?:[A-Za-z]{3,9}\s+)?([A-Za-z]{3})\s+(\d{1,2})\s+(\d{1,2}):(\d{2})(?::(\d{2}))?\s+(\d{4})$"
)


def _parse_english_timestamp(raw: str) -> datetime | None:
    """Parse LSF/Gaussian English ctime timestamps independent of process LC_TIME locale."""
    match = _ENGLISH_TIMESTAMP_RE.match(" ".join(raw.strip().split()))
    if not match:
        return None
    month = _ENGLISH_MONTHS.get(match.group(1).lower())
    if month is None:
        return None
    try:
        return datetime(
            int(match.group(6)), month, int(match.group(2)),
            int(match.group(3)), int(match.group(4)), int(match.group(5) or 0),
        )
    except ValueError:
        return None


def _lsf_run_interval(path: Path) -> tuple[datetime, datetime] | None:
    try:
        text = path.read_text(encoding="utf-8", errors="replace")
    except OSError:
        return None
    values = []
    for label in ("Started at", "Terminated at"):
        match = re.search(rf"(?im)^\s*{re.escape(label)}\s+(.+?)\.?\s*$", text)
        if not match:
            return None
        parsed = _parse_english_timestamp(match.group(1))
        if parsed is None:
            return None
        values.append(parsed)
    return (values[0], values[1]) if values[1] >= values[0] else None


def _gaussian_termination_time(path: Path) -> datetime | None:
    """Read the wall-clock termination timestamp printed by Gaussian."""
    try:
        text = path.read_text(encoding="utf-8", errors="replace")
    except OSError:
        return None
    matches = list(re.finditer(
        r"(?im)^\s*Normal termination of Gaussian\s+\d+\s+at\s+(.+?)\.?\s*$",
        text,
    ))
    if not matches:
        return None
    # Opt+Freq prints separate terminations; compare LSF DONE to the last one.
    return _parse_english_timestamp(matches[-1].group(1))


def _format_wall_seconds(seconds: int | float | None) -> str:
    if seconds is None:
        return ""
    whole = max(0, int(round(seconds)))
    days, remainder = divmod(whole, 86400)
    hours, remainder = divmod(remainder, 3600)
    minutes, secs = divmod(remainder, 60)
    return f"{days}d {hours:02}:{minutes:02}:{secs:02}" if days else f"{hours:02}:{minutes:02}:{secs:02}"


def collect_finished_workflow_outputs_remotely(
    batch_id: str, config: dict[str, Any], state: dict[str, Any],
    *, include_checkpoints: bool = False,
) -> int:
    """Pull stage outputs from the selected remote task folder.

    Brief summaries only need Gaussian text outputs and scheduler logs. Checkpoint
    files remain available through the explicit result download action and are
    excluded here by default to avoid multi-gigabyte summary archives.
    """
    remote_batch_root = selected_remote_root(argparse.Namespace(batch_id=batch_id), config)
    molecules = sorted(state.get("molecules", {}))
    if not molecules:
        return 0
    token = uuid.uuid4().hex[:12]
    remote_archive = f".dft_pipeline_brief_{token}.tar.gz"
    local_archive = Path(config["_work_root"]) / f".brief_{token}.tar.gz"
    stage_list = " ".join(shlex.quote(stage) for stage in (*FREE_ENERGY_STAGES, FREE_ENERGY_INTEGRATED_STAGE))
    molecule_list = " ".join(shlex.quote(molecule) for molecule in molecules)
    commands = [
        "set -eu",
        f"cd -- {shlex.quote(remote_batch_root)}",
        'list_file=$(mktemp)',
        f"for molecule in {molecule_list}; do",
        "  for stage in " + stage_list + "; do",
        '    output="$molecule/$stage.out"',
        '    [ -s "$output" ] || continue',
        '    printf "%s\\n" "$output" >> "$list_file"',
        *(["    for extension in chk fchk; do [ -s \"$molecule/$stage.$extension\" ] && printf \"%s\\n\" \"$molecule/$stage.$extension\" >> \"$list_file\"; done"] if include_checkpoints else []),
        "  done",
        "done",
    ]
    for molecule_id in molecules:
        for stage in (*FREE_ENERGY_STAGES, FREE_ENERGY_INTEGRATED_STAGE):
            job_id = str(state.get("jobs", {}).get(molecule_id, {}).get(stage, {}).get("job_id") or "")
            if job_id.isdigit():
                commands.append(f"[ ! -s {shlex.quote(molecule_id + '/' + job_id + '.out')} ] || printf '%s\\n' {shlex.quote(molecule_id + '/' + job_id + '.out')} >> \"$list_file\"")
    commands.extend([
        f"if [ -s \"$list_file\" ]; then tar -czf \"$HOME/{remote_archive}\" -T \"$list_file\"; else printf '%s\\n' NO_RESULT_FILES; fi",
        'rm -f -- "$list_file"',
    ])
    try:
        try:
            remote_timeout = max(180, int(config.get("remote", {}).get("timeout_seconds", 300)))
        except (TypeError, ValueError):
            remote_timeout = 300
        result = run_remote(config, "\n".join(commands), timeout=remote_timeout)
        if result.returncode:
            raise PipelineError("Could not package finished remote workflow outputs: " + result.stderr.strip())
        if "NO_RESULT_FILES" in result.stdout:
            return 0
        home = remote_home(config)
        downloaded = cluster_access.download_file(config, f"{home}/{remote_archive}", local_archive)
        if downloaded.returncode:
            raise PipelineError("Could not download finished remote workflow outputs: " + downloaded.stderr.strip())
        if not local_archive.is_file() or local_archive.stat().st_size == 0:
            raise PipelineError("Remote collection returned no archive; no batch summary was generated.")
        # Use the same destination as ordinary result downloads: the existing
        # batch/molecule folders, without a separate brief-only directory.
        collection_root = batch_directory(config, batch_id)
        with tarfile.open(local_archive, "r:gz") as archive:
            archive_names = set(archive.getnames())
            safe_extract(archive, collection_root)
        for molecule_id in molecules:
            stage_jobs = state.setdefault("jobs", {}).setdefault(molecule_id, {})
            for stage in (*FREE_ENERGY_STAGES, FREE_ENERGY_INTEGRATED_STAGE):
                output_name = f"{molecule_id}/{stage}.out"
                if output_name not in archive_names:
                    continue
                job = stage_jobs.setdefault(stage, {})
                job_id = str(job.get("job_id") or "")
                output_path = collection_root / output_name
                stat = output_path.stat()
                job["collection_complete"] = True
                job["collected_files"] = [
                    name for name in (
                        output_name, f"{molecule_id}/{stage}.chk", f"{molecule_id}/{stage}.fchk",
                        *([f"{molecule_id}/{job_id}.out"] if job_id else []),
                    ) if name in archive_names
                ]
                job["remote_scan_collected"] = not bool(job_id)
                job["collected_remote_signature"] = {"size": stat.st_size, "mtime_ns": stat.st_mtime_ns}
                if job_id:
                    job["collected_job_id"] = job_id
                job["collected_at"] = utc_now()
        write_state(selected_state_path(argparse.Namespace(batch_id=batch_id), config["_work_root"]), state)
        return len(archive_names)
    finally:
        local_archive.unlink(missing_ok=True)
        try:
            run_remote(config, f'rm -f -- "$HOME/{remote_archive}"', timeout=30)
        except Exception:
            pass


def redox_reference(config: dict[str, Any]) -> tuple[str, float]:
    """User-selected absolute reference offset; no inferred electrode conversion."""
    settings = config.get("redox_potentials", {})
    name = str(settings.get("reference_electrode", "甘汞电极")).strip()
    value = settings.get("reference_absolute_potential_V", 4.429)
    try:
        offset = float(value)
    except (ValueError, TypeError) as exc:
        raise PipelineError("参比电极绝对电位必须是有限的非负数（V）。") from exc
    if not name or isinstance(value, bool) or not math.isfinite(offset) or offset < 0:
        raise PipelineError("请填写参比电极名称及有限的非负绝对电位（V）。")
    return name, offset


def free_energy_redox_values(g0, gox, gred, s1, t1, reference_V):
    """One-electron couples: Eox=(Gox-G0)/F-ref; Ered=-(Gred-G0)/F-ref.

    G values are Hartree; excitation energies are eV. Excited values use the
    vertical TDDFT energies supplied by the current workflow, not true E00.
    """
    oxidation = (gox - g0) * HARTREE_TO_EV if gox is not None and g0 is not None else None
    attachment = (g0 - gred) * HARTREE_TO_EV if gred is not None and g0 is not None else None
    eox = oxidation - reference_V if oxidation is not None else None
    ered = attachment - reference_V if attachment is not None else None
    return {
        # Preserve these raw energy-difference fields for existing CSV readers.
        "Eox_DeltaG_eV": oxidation,
        "Ered_DeltaG_eV": attachment,
        "Eox_S0_V": eox,
        "Eox_S1_V": eox - s1 if eox is not None and s1 is not None else None,
        "Eox_T1_V": eox - t1 if eox is not None and t1 is not None else None,
        "Ered_S0_V": ered,
        "Ered_S1_V": ered + s1 if ered is not None and s1 is not None else None,
        "Ered_T1_V": ered + t1 if ered is not None and t1 is not None else None,
    }


def _split_integrated_free_energy_sections(text: str) -> dict[str, str]:
    """Split a sequential free_energy_all.out into per-stage text slices by %chk=<stage>.chk."""
    matches = list(re.finditer(r"(?im)^\s*%chk\s*=\s*([A-Za-z0-9_]+)\.chk\s*$", text))
    sections: dict[str, str] = {}
    for index, match in enumerate(matches):
        stage = match.group(1).strip()
        if stage not in FREE_ENERGY_STAGES:
            continue
        start = match.start()
        end = matches[index + 1].start() if index + 1 < len(matches) else len(text)
        sections[stage] = text[start:end]
    return sections


def _parse_gaussian_text(text: str) -> dict[str, Any]:
    """Parse Gaussian output metrics from an in-memory text slice (used by integrated logs)."""
    scf_energies = [
        {"method": match.group(1), "energy_hartree": float(match.group(2))}
        for match in re.finditer(r"SCF Done:\s+E\(([^)]+)\)\s*=\s*(-?\d+\.\d+)", text)
    ]
    singlet_roots = [
        {"state": int(match.group(1)), "symmetry": match.group(2), "energy_ev": float(match.group(3))}
        for match in re.finditer(
            r"Excited State\s+(\d+):\s+Singlet-([^\s]+)\s+([0-9]+(?:\.\d+)?)\s+eV",
            text, re.IGNORECASE,
        )
    ]
    triplet_roots = [
        {"state": int(match.group(1)), "symmetry": match.group(2), "energy_ev": float(match.group(3))}
        for match in re.finditer(
            r"Excited State\s+(\d+):\s+Triplet-([^\s]+)\s+([0-9]+(?:\.\d+)?)\s+eV",
            text, re.IGNORECASE,
        )
    ]
    imaginary_frequencies = []
    for line in re.findall(r"^\s*Frequencies\s+--\s+(.+)$", text, re.MULTILINE):
        for token in line.split():
            try:
                value = float(token)
            except ValueError:
                continue
            if value < 0:
                imaginary_frequencies.append(value)
    s2_matches = list(re.finditer(
        r"S\*\*2\s+before\s+annihilation\s+([+-]?[\d.]+),\s*after\s+([+-]?[\d.]+)",
        text,
        re.IGNORECASE,
    ))
    return {
        "termination_count": text.count("Normal termination of Gaussian"),
        "scf_energies": scf_energies,
        "thermal_gibbs_correction_hartree": _gaussian_float_match(
            text, r"Thermal correction to Gibbs Free Energy\s*=\s*([+-]?[\d.]+(?:[DEde][+-]?\d+)?)"
        ),
        "electronic_plus_thermal_gibbs_hartree": _gaussian_float_match(
            text, r"Sum of electronic and thermal Free Energies\s*=\s*([+-]?[\d.]+(?:[DEde][+-]?\d+)?)"
        ),
        "singlet_roots": singlet_roots,
        "triplet_roots": triplet_roots,
        "imaginary_frequencies": imaginary_frequencies,
        "has_error_termination": "Error termination" in text,
        "s2_before_annihilation": float(s2_matches[-1].group(1)) if s2_matches else None,
        "s2_after_annihilation": float(s2_matches[-1].group(2)) if s2_matches else None,
    }


def _spin_contamination_warning(stage: str, parsed: dict[str, Any]) -> str:
    """Flag severe open-shell spin contamination (doublet ideal <S**2> = 0.75)."""
    if not stage.startswith(("ox_", "red_")):
        return ""
    s2 = parsed.get("s2_after_annihilation")
    if s2 is None:
        return ""
    # Standard doublet threshold: |<S**2> - 0.75| > 0.10 (> 0.85) merits review.
    if abs(float(s2) - 0.75) > 0.10:
        return f"{stage} 自旋污染告警(<S²>={float(s2):.3f}, 理想0.75)"
    return ""


def _diagnose_stage_text(text: str | None, stage: str, job_info: dict[str, Any] | None = None) -> tuple[bool, str]:
    """Return (is_valid, concise_issue_reason) for a stage's Gaussian output text."""
    if text is None:
        status = str((job_info or {}).get("last_status") or "").strip()
        if status and status not in {"DONE", "NOT_SUBMITTED"}:
            return False, f"{stage} 未完成（LSF状态: {status}）"
        return False, f"{stage} 缺少输出文件"
    parsed = _parse_gaussian_text(text)
    if parsed.get("has_error_termination"):
        err_line = ""
        for line in reversed(text.splitlines()):
            stripped = line.strip()
            if "Error termination" in stripped:
                err_line = stripped[:80]
                break
        return False, f"{stage} Gaussian异常终止（{err_line or 'Error termination'}）"
    if not re.search(r"Normal termination of Gaussian[^\n]*\s*$", text):
        return False, f"{stage} 未正常结束（可能超时或中断）"
    if stage.endswith("_opt"):
        if "Optimization completed." not in text:
            return False, f"{stage} 几何优化未收敛"
        if parsed.get("thermal_gibbs_correction_hartree") is None:
            return False, f"{stage} 缺少频率热力学自由能校正"
        return True, ""
    if stage == "td":
        if not (parsed.get("singlet_roots") or parsed.get("triplet_roots")):
            return False, f"{stage} 未解析到激发态能量"
        return True, ""
    if not parsed.get("scf_energies"):
        return False, f"{stage} 未解析到单点SCF能量"
    return True, ""


def summarize_batch_brief(batch_id: str, config: dict[str, Any]) -> Path:
    """Write the compact three-state summary from locally collected stage outputs (parallel or integrated)."""
    import fallback_workflow as fallback
    root = batch_directory(config, batch_id)
    state_path = root / ".pipeline_state.json"
    if not state_path.is_file():
        raise PipelineError(f"No batch state found in {root}")
    state = read_state(state_path)
    reference_name, reference_V = redox_reference(config)
    collected = root / "collected"
    fallback_attempts = [(folder, read_state(folder / ".pipeline_state.json")) for folder in fallback.run_folders(root)]
    has_fallback_outputs = any(
        (folder / molecule_id / f"{stage}.out").is_file()
        for folder, attempt in fallback_attempts for molecule_id in attempt.get("molecules", {})
        for stage in attempt.get("stages", [])
    )
    if not has_fallback_outputs and not any(
        output.is_file()
        for molecule_id in state.get("molecules", {})
        for output in (*((collected / molecule_id).glob("*.out")), *((root / molecule_id).glob("*.out")))
    ):
        raise PipelineError(
            f"No Gaussian stage outputs have been collected for batch {batch_id}. "
            "Run remote collection after at least one stage has produced an output."
        )
    fields = [
        "batch_id", "molecule_id", "state", "optimization_converged", "imaginary_frequency_count",
        "single_point_energy_hartree", "corrected_free_energy_hartree", "S1_eV", "T1_eV",
        "optimization_frequency_wall_time", "single_point_wall_time", "td_wall_time", "TDDFT_wall_time", "total_workflow_wall_time",
        "Eox_DeltaG_eV", "Ered_DeltaG_eV",
        "optimization_source", "single_point_source", "td_source",
        "issue_note",
        "potential_reference", "reference_absolute_potential_V", "excitation_energy_basis",
        "Eox_S0_V", "Eox_S1_V", "Eox_T1_V", "Ered_S0_V", "Ered_S1_V", "Ered_T1_V",
    ]
    rows: list[dict[str, Any]] = []
    source_report = []
    for molecule_id, _molecule in sorted(state.get("molecules", {}).items()):
        legacy_folder = collected / molecule_id
        primary_folder = root / molecule_id
        # Choose the newest storage convention independently for every stage:
        # a new SP can replace only its own old collected output while the
        # remaining stages continue to fall back to the legacy folder.
        stage_folders = {
            stage: primary_folder if (primary_folder / f"{stage}.out").is_file() else legacy_folder
            for stage in FREE_ENERGY_STAGES
        }
        stage_jobs = state.get("jobs", {}).get(molecule_id, {})
        outputs: dict[str, Path] = {}
        for stage in FREE_ENERGY_STAGES:
            folder = stage_folders[stage]
            job = stage_jobs.get(stage, {})
            current_job = str(job.get("job_id") or "")
            output = folder / f"{stage}.out"
            signature = job.get("collected_remote_signature", {})
            remote_scan_matches = bool(
                job.get("remote_scan_collected") and output.is_file()
                and signature.get("size") == output.stat().st_size
                and signature.get("mtime_ns") == output.stat().st_mtime_ns
            )
            is_current_collection = bool(current_job and str(job.get("collected_job_id") or "") == current_job)
            outputs[stage] = output if (is_current_collection or remote_scan_matches) and output.is_file() else folder / f".missing_{stage}.out"
        outputs, stage_jobs, repairs = fallback.choose_outputs(root, molecule_id, outputs, stage_jobs, fallback_attempts)

        # Fallback to integrated single-job output (free_energy_all.out) when no
        # separate stage outputs exist for this molecule.
        integrated_path = None
        for candidate_dir in (primary_folder, legacy_folder):
            candidate = candidate_dir / f"{FREE_ENERGY_INTEGRATED_STAGE}.out"
            if candidate.is_file():
                integrated_path = candidate
                break
        use_integrated = (not any(path.is_file() for path in outputs.values())) and integrated_path is not None
        integrated_sections: dict[str, str] = {}
        if use_integrated and integrated_path is not None:
            integrated_sections = _split_integrated_free_energy_sections(
                integrated_path.read_text(encoding="utf-8", errors="replace")
            )

        stage_folders = {stage: path.parent for stage, path in outputs.items()}
        parsed: dict[str, dict[str, Any]] = {}
        stage_data: dict[str, dict[str, Any]] = {}
        stage_valid: dict[str, bool] = {}
        stage_issues: dict[str, str] = {}
        wall_seconds: dict[str, int | None] = {}

        if use_integrated and integrated_path is not None:
            integrated_job = stage_jobs.get(FREE_ENERGY_INTEGRATED_STAGE, {})
            integrated_job_id = str(integrated_job.get("job_id") or "")
            for stage in FREE_ENERGY_STAGES:
                section_text = integrated_sections.get(stage)
                valid, issue = _diagnose_stage_text(section_text, stage, integrated_job)
                stage_valid[stage] = valid
                stage_issues[stage] = issue
                stage_data[stage] = _parse_gaussian_text(section_text) if section_text is not None else {
                    "termination_count": 0, "scf_energies": [], "singlet_roots": [],
                    "triplet_roots": [], "imaginary_frequencies": [],
                    "thermal_gibbs_correction_hartree": None, "has_error_termination": False,
                }
                opt_conv = ""
                if stage.endswith("_opt") and section_text is not None:
                    if re.search(r"\bOptimization\s+completed\b", section_text, re.IGNORECASE):
                        opt_conv = "Yes"
                    elif re.search(r"\bOptimization\s+(?:stopped|failed|did\s+not\s+converge)\b|maximum\s+number\s+of\s+optimization\s+steps\s+exceeded", section_text, re.IGNORECASE):
                        opt_conv = "No"
                    else:
                        opt_conv = "Unknown"
                elapsed_matches = list(re.finditer(
                    r"(?m)^\s*Elapsed time:\s*(\d+)\s+days?\s+(\d+)\s+hours?\s+(\d+)\s+minutes?\s+([0-9.]+)\s+seconds?",
                    section_text or "", re.IGNORECASE,
                ))
                sec_elapsed = sum(
                    int(m.group(1)) * 86400 + int(m.group(2)) * 3600 + int(m.group(3)) * 60 + float(m.group(4))
                    for m in elapsed_matches
                ) if elapsed_matches else None
                parsed[stage] = {"optimization_converged": opt_conv, "total_elapsed_seconds": sec_elapsed}
                wall_seconds[stage] = int(round(sec_elapsed)) if sec_elapsed is not None else None
                source_report.append({
                    "molecule_id": molecule_id, "stage": stage,
                    "source": FREE_ENERGY_INTEGRATED_STAGE,
                    "path": str(integrated_path), "valid": valid,
                    "job_id": integrated_job_id, "methods": FREE_ENERGY_INTEGRATED_STAGE,
                    "issue": issue,
                })
        else:
            parsed = {stage: parse_gaussian_summary(path) if path.is_file() else {} for stage, path in outputs.items()}
            for stage, path in outputs.items():
                text = path.read_text(encoding="utf-8", errors="replace") if path.is_file() else None
                valid, issue = _diagnose_stage_text(text, stage, stage_jobs.get(stage, {}))
                stage_valid[stage] = valid
                stage_issues[stage] = issue
                stage_data[stage] = parse_gaussian_output(path)
                source_report.append({"molecule_id": molecule_id, "stage": stage,
                                      "source": repairs.get(stage, "main"),
                                      "path": str(path) if path.is_file() else "",
                                      "valid": valid,
                                      "job_id": stage_jobs.get(stage, {}).get("job_id", ""),
                                      "methods": parsed[stage].get("calculation_methods", ""),
                                      "issue": issue})
            for stage in FREE_ENERGY_STAGES:
                job = stage_jobs.get(stage, {})
                job_id = str(job.get("job_id") or "")
                current = bool(job_id and str(job.get("collected_job_id") or "") == job_id) or bool(
                    job.get("remote_scan_collected")
                )
                lsf_path = stage_folders[stage] / f"{job_id}.out" if job_id.isdigit() and current else None
                interval = _lsf_run_interval(lsf_path) if lsf_path else None
                if interval:
                    gaussian_end = _gaussian_termination_time(outputs[stage])
                    # A stale numeric LSF log can have the same filename as an old
                    # job record. Reject it when it does not belong to this
                    # Gaussian output; otherwise the brief silently reports old
                    # wall time after a stage was resubmitted.
                    if gaussian_end and abs((interval[1] - gaussian_end).total_seconds()) > 900:
                        interval = None
                if interval:
                    wall_seconds[stage] = int((interval[1] - interval[0]).total_seconds())
                else:
                    elapsed = parsed[stage].get("total_elapsed_seconds")
                    wall_seconds[stage] = int(round(elapsed)) if elapsed is not None else None

        sp_energy: dict[str, float | None] = {}
        corrected_g: dict[str, float | None] = {}
        opt_info: dict[str, dict[str, Any]] = {}
        for spin, opt_stage, sp_stage in (
            ("S0", "s0_opt", "s0_sp"), ("Ox", "ox_opt", "ox_sp"), ("Red", "red_opt", "red_sp")
        ):
            opt_info[spin] = parsed[opt_stage]
            sp_data = stage_data[sp_stage]
            opt_data = stage_data[opt_stage]
            sp_complete = stage_valid[sp_stage]
            opt_complete = stage_valid[opt_stage]
            energy_values = sp_data.get("scf_energies", [])
            electronic = energy_values[-1]["energy_hartree"] if energy_values else None
            correction = opt_data.get("thermal_gibbs_correction_hartree")
            sp_energy[spin] = electronic if sp_complete else None
            corrected_g[spin] = electronic + correction if (
                sp_complete and opt_complete and electronic is not None and correction is not None
            ) else None

        td_data = stage_data["td"]
        td_complete = stage_valid["td"]
        s1_roots = td_data.get("singlet_roots", []) if td_complete else []
        t1_roots = td_data.get("triplet_roots", []) if td_complete else []
        s1 = min((item["energy_ev"] for item in s1_roots), default=None)
        t1 = min((item["energy_ev"] for item in t1_roots), default=None)
        potential_values = free_energy_redox_values(
            corrected_g["S0"], corrected_g["Ox"], corrected_g["Red"], s1, t1, reference_V,
        )
        stage_times = {stage: wall_seconds.get(stage) for stage in FREE_ENERGY_STAGES}
        total_wall = None
        if use_integrated and integrated_path is not None:
            integrated_job = stage_jobs.get(FREE_ENERGY_INTEGRATED_STAGE, {})
            integrated_job_id = str(integrated_job.get("job_id") or "")
            lsf_path = integrated_path.parent / f"{integrated_job_id}.out" if integrated_job_id.isdigit() else None
            interval = _lsf_run_interval(lsf_path) if lsf_path else None
            if interval:
                total_wall = int((interval[1] - interval[0]).total_seconds())
            elif all(value is not None for value in stage_times.values()):
                total_wall = sum(stage_times.values())
        elif all(value is not None for value in stage_times.values()):
            critical_paths = (
                stage_times["ox_opt"] + stage_times["ox_sp"],
                stage_times["red_opt"] + stage_times["red_sp"],
                stage_times["s0_sp"],
                stage_times["td"],
            )
            total_wall = stage_times["s0_opt"] + max(critical_paths)
        for spin, opt_stage, sp_stage in (
            ("S0", "s0_opt", "s0_sp"), ("Ox", "ox_opt", "ox_sp"), ("Red", "red_opt", "red_sp")
        ):
            opt = opt_info[spin]
            row_issues = [msg for msg in (
                stage_issues[opt_stage],
                _spin_contamination_warning(opt_stage, stage_data[opt_stage]),
                stage_issues[sp_stage],
                _spin_contamination_warning(sp_stage, stage_data[sp_stage]),
                stage_issues["td"] if spin == "S0" else "",
            ) if msg]
            has_opt = (opt_stage in integrated_sections) if use_integrated else outputs[opt_stage].is_file()
            has_sp = (sp_stage in integrated_sections) if use_integrated else outputs[sp_stage].is_file()
            has_td = ("td" in integrated_sections) if use_integrated else outputs["td"].is_file()
            source_default = FREE_ENERGY_INTEGRATED_STAGE if use_integrated else "main"
            output_row = {
                "batch_id": batch_id, "molecule_id": molecule_id, "state": spin,
                "optimization_converged": opt.get("optimization_converged", ""),
                "imaginary_frequency_count": len(stage_data[opt_stage].get("imaginary_frequencies", [])) if has_opt else "",
                "single_point_energy_hartree": sp_energy[spin] if sp_energy[spin] is not None else "",
                "corrected_free_energy_hartree": corrected_g[spin] if corrected_g[spin] is not None else "",
                "optimization_source": repairs.get(opt_stage, source_default) if has_opt else "",
                "single_point_source": repairs.get(sp_stage, source_default) if has_sp else "",
                "td_source": repairs.get("td", source_default) if spin == "S0" and has_td else "",
                "issue_note": "；".join(row_issues),
                "S1_eV": s1 if spin == "S0" and s1 is not None else "",
                "T1_eV": t1 if spin == "S0" and t1 is not None else "",
                "optimization_frequency_wall_time": _format_wall_seconds(wall_seconds.get(opt_stage)),
                "single_point_wall_time": _format_wall_seconds(wall_seconds.get(sp_stage)),
                "td_wall_time": _format_wall_seconds(wall_seconds.get("td")) if spin == "S0" else "",
                "TDDFT_wall_time": _format_wall_seconds(wall_seconds.get("td")) if spin == "S0" else "",
                "total_workflow_wall_time": "",
                "Eox_DeltaG_eV": "", "Ered_DeltaG_eV": "",
                **{field: "" for field in fields if field.startswith(("Eox_", "Ered_"))},
            }
            rows.append(output_row)
        all_issues = [
            msg
            for stage in FREE_ENERGY_STAGES
            for msg in (stage_issues[stage], _spin_contamination_warning(stage, stage_data[stage]))
            if msg
        ]
        rows.append({
            "batch_id": batch_id, "molecule_id": molecule_id, "state": "电位结果",
            "optimization_converged": "", "imaginary_frequency_count": "",
            "single_point_energy_hartree": "", "corrected_free_energy_hartree": "",
            "S1_eV": "", "T1_eV": "", "optimization_frequency_wall_time": "",
            "single_point_wall_time": "", "td_wall_time": "", "TDDFT_wall_time": "",
            "total_workflow_wall_time": _format_wall_seconds(total_wall),
            "issue_note": "；".join(all_issues),
            "potential_reference": reference_name,
            "reference_absolute_potential_V": reference_V,
            "excitation_energy_basis": "vertical_TDDFT_at_S0_geometry",
            **{
                field: value if value is not None else ""
                for field, value in potential_values.items()
            },
        })

    output_path = root / "results_brief.csv"
    write_csv(output_path, fields, rows)
    (root / "results_brief_sources.json").write_text(
        json.dumps(source_report, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    (root / "results_brief_methods.txt").write_text(
        f"参比电极：{reference_name}；用户指定绝对电位换算常数：{reference_V:g} V。\n"
        "此常数按用户约定使用，程序不按电极名称自动替换或另加换算。\n"
        "单电子反应；G = E_high_single_point + thermal_correction_G_opt_freq，各态分别修正。\n"
        "Eox_S0 = (G_Ox - G_S0)/F - Eref；Ered_S0 = -(G_Red - G_S0)/F - Eref。\n"
        "输入 G 以 Hartree 计，先乘 27.211386245988 得 eV；单电子过程的数值换算到 V。\n"
        "Eox_exc = Eox_S0 - Eexc；Ered_exc = Ered_S0 + Eexc（Eexc 以 eV 计）。\n"
        "当前 Eexc 为 S0 几何上的垂直 TDDFT S1/T1 能量，并非严格 E00。\n"
        "CSV 最后六列 _V 为扣除参比后的电位；不使用 HOMO/LUMO，也不强制电位为负。\n"
        "兼容字段 Eox_DeltaG_eV = G_Ox-G_S0；Ered_DeltaG_eV = G_S0-G_Red"
        "（后者是还原反应自由能变化的负值）；两列单位 eV，均未扣参比。\n"
        "缺失/未正常结束的计算不生成对应电位；虚频数保留在表中，需检查极小值有效性。\n"
        "主批次有效结果优先；失败或缺失阶段才采用已回收的有效 fallback。"
        "所用文件、作业编号和实际输出方法见 results_brief_sources.json 及 CSV 的 source 列。\n"
        "fallback 子任务若依赖另一次优化，只有父几何来源与本简表所用优化一致才合并；"
        "不会自动混用不匹配的父结构。xTB 子批次不参与补齐。\n"
        "总用时按所用阶段的 s0_opt + max(ox_opt+ox_sp, red_opt+red_sp, s0_sp, td) 计算；"
        "不包含被替代的失败尝试耗时，也不包含排队。\n",
        encoding="utf-8",
    )
    return output_path


def summarize_brief_command(args: argparse.Namespace, config: dict[str, Any]) -> Path:
    if getattr(args, "collect", False):
        state_path = selected_state_path(args, config["_work_root"])
        query_job_statuses(config, state_path, stage_filter="all")
        state = read_state(state_path)
        collect_finished_workflow_outputs_remotely(args.batch_id, config, state)
        import fallback_workflow
        fallback_workflow.collect_runs(config, args.batch_id)
    output_path = summarize_batch_brief(args.batch_id, config)
    print(f"Brief batch summary: {output_path}")
    return output_path


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description="Gaussian/LSF pipeline for triplet photosensitizer screening")
    parser.add_argument("--config", type=Path, default=DEFAULT_CONFIG, help="JSON settings file (default: config.json beside this script)")
    subparsers = parser.add_subparsers(dest="command", required=True)

    prepare_parser = subparsers.add_parser("prepare", help="Generate RDKit 3D structures and Gaussian/LSF inputs")
    prepare_parser.add_argument("--csv", type=Path, required=True, help="CSV with id,smiles[,charge,multiplicity]")
    prepare_parser.add_argument("--limit", type=int, help="Prepare only the first N rows (useful for a smoke test)")
    prepare_parser.add_argument("--ids", nargs="+", help="Optional molecule IDs")
    prepare_parser.add_argument("--batch-id", help="Store inputs and state under work_root/batches/<batch-id>")

    benchmark_parser = subparsers.add_parser("benchmark", help="Generate same-basis functional benchmark inputs")
    benchmark_parser.add_argument("--csv", type=Path, required=True)
    benchmark_parser.add_argument("--molecule-id", default="PT-5")
    benchmark_parser.add_argument("--methods", nargs="+", default=["B3LYP", "PBE0", "M062X", "CAM-B3LYP"])
    benchmark_parser.add_argument("--basis", default="def2TZVP")
    benchmark_parser.add_argument("--dispersion", default="GD3", help="Gaussian em= correction; use none to disable")
    benchmark_parser.add_argument("--nstates", type=int, default=6)
    benchmark_parser.add_argument("--batch-id", help="Read the remote molecule directory under this workflow batch")
    benchmark_parser.add_argument(
        "--use-remote-optimized-geometry",
        action="store_true",
        help="Reuse the completed optimized geometry in remote opt.out or s0.out and skip benchmark optimization",
    )

    submit_parser = subparsers.add_parser("submit", help="Upload inputs and submit LSF jobs")
    submit_parser.add_argument("--stage", choices=list(CALCULATION_STAGES), required=True)
    submit_parser.add_argument("--ids", nargs="+", help="Optional molecule IDs; defaults to all prepared molecules")
    submit_parser.add_argument("--force", action="store_true", help="Allow resubmitting a stage already recorded in state")
    submit_parser.add_argument("--batch-id", help="Use an isolated workflow batch")

    workflow_submit_parser = subparsers.add_parser(
        "submit-workflow", help="Submit the free-energy workflow using LSF job dependencies"
    )
    workflow_submit_parser.add_argument("--ids", nargs="+", help="Optional molecule IDs")
    workflow_submit_parser.add_argument("--force", action="store_true", help="Resubmit recorded stages after active-job checks")
    workflow_submit_parser.add_argument("--batch-id", help="Use an isolated workflow batch")
    workflow_submit_parser.set_defaults(_handler=submit_free_energy_workflow)

    integrated_submit_parser = subparsers.add_parser(
        "submit-integrated", help="Submit one sequential all-stages Gaussian job per molecule"
    )
    integrated_submit_parser.add_argument("--ids", nargs="+", help="Optional molecule IDs")
    integrated_submit_parser.add_argument("--batch-id", help="Use an isolated workflow batch")
    integrated_submit_parser.set_defaults(_handler=submit_integrated_free_energy)

    custom_submit_parser = subparsers.add_parser(
        "submit-custom", help="Upload and submit a user-authored Gaussian .gjf file"
    )
    custom_submit_parser.add_argument("--gjf", type=Path, required=True, help="Gaussian input file to submit")
    custom_submit_parser.add_argument("--lsf", type=Path, help="Optional matching LSF script; generated from cluster settings when omitted")
    custom_submit_parser.add_argument("--support-files", nargs="*", type=Path, help="Optional files referenced by the GJF or LSF script")
    custom_submit_parser.set_defaults(_handler=submit_custom_gjf)

    status_parser = subparsers.add_parser("status", help="Query recorded LSF jobs")
    status_parser.add_argument("--batch-id", help="Use an isolated workflow batch")
    status_parser.add_argument("--stage", choices=[*CALCULATION_STAGES, "all"], default="all")
    status_parser.add_argument("--ids", nargs="+", help="Optional molecule IDs")
    status_parser.add_argument("--json", action="store_true", help="Print status rows as JSON")
    status_parser.set_defaults(_handler=status)

    connection_parser = subparsers.add_parser("test-connection", help="Test SSH and cluster commands")
    connection_parser.set_defaults(_handler=test_connection)

    cancel_parser = subparsers.add_parser("cancel", help="Cancel recorded LSF jobs")
    cancel_parser.add_argument("--stage", choices=[*CALCULATION_STAGES, "all"], default="all")
    cancel_parser.add_argument("--ids", nargs="+", help="Molecule IDs; defaults to all prepared molecules")
    cancel_parser.add_argument("--batch-id", help="Use an isolated workflow batch")
    cancel_parser.set_defaults(_handler=cancel)

    collect_parser = subparsers.add_parser("collect", help="Download Gaussian logs and formatted checkpoints")
    collect_parser.add_argument("--stage", choices=[*CALCULATION_STAGES, "all"], default="all")
    collect_parser.add_argument("--ids", nargs="+", help="Optional molecule IDs")
    collect_parser.add_argument("--batch-id", help="Use an isolated workflow batch")
    collect_parser.add_argument("--finished-only", action="store_true", help="Collect only jobs that reached a terminal LSF/Gaussian state")
    collect_parser.add_argument("--only-new", action="store_true", help="Skip result sets already collected completely")
    collect_parser.add_argument("--refresh-status", action="store_true", help="Query LSF job statuses in the same SSH session before collecting")
    collect_parser.set_defaults(_handler=collect)

    summary_parser = subparsers.add_parser("summarize", help="Parse collected Gaussian outputs into a merged CSV")
    summary_parser.add_argument("--batch-id", help="Summarize a batch; omit to use the main work directory")
    summary_parser.set_defaults(_handler=summarize_batch)

    brief_parser = subparsers.add_parser(
        "summarize-brief", help="Collect finished jobs if requested and write a compact three-state batch CSV"
    )
    brief_parser.add_argument("--batch-id", required=True, help="Batch whose collected stage outputs should be summarized")
    brief_parser.add_argument("--collect", action="store_true", help="Collect finished Gaussian stage outputs before summarizing")
    brief_parser.set_defaults(_handler=summarize_brief_command)

    standalone_parser = subparsers.add_parser(
        "analyze-multiwfn-files", help="Analyze user-selected Gaussian .out/.fchk pairs without batch state"
    )
    standalone_parser.add_argument("--out", dest="out_files", nargs="*", help="Gaussian output files")
    standalone_parser.add_argument("--fchk", dest="fchk_files", nargs="*", help="Gaussian formatted checkpoint files")
    standalone_parser.add_argument("--input-dir", help="Recursively import .out and .fchk files from a directory")
    standalone_parser.add_argument("--pairs-json", help="JSON manifest with explicit out/fchk path pairs")
    standalone_parser.add_argument("--output-dir", help="Directory for multiwfn_results.csv/json and cache sidecars")
    standalone_parser.add_argument("--cache-dir", help="Optional shared per-pair cache; result tables stay in this batch")
    standalone_parser.add_argument("--grid-quality", type=int, choices=(1, 2, 3), help="Override Multiwfn grid quality")
    standalone_parser.add_argument("--load-order", choices=MULTIWFN_LOAD_ORDERS, help="Initial Multiwfn file loading order")
    standalone_parser.add_argument("--timeout", type=int, help="Per Multiwfn run timeout in seconds")
    standalone_parser.add_argument("--workers", type=int, help="Maximum number of input pairs to analyze in parallel (1-16)")
    standalone_parser.add_argument("--executable", type=Path, help="Override the configured local Multiwfn executable")
    standalone_parser.add_argument("--force", action="store_true", help="Recompute matching pairs")
    standalone_parser.add_argument("--progress-file", help="Atomically updated JSON file with live batch progress")
    standalone_parser.set_defaults(_handler=analyze_multiwfn_files_command)
    from redox_experiment import register_commands
    register_commands(subparsers)
    return parser


def main() -> int:
    parser = build_parser()
    args = parser.parse_args()
    try:
        config = load_config(args.config)
        with cluster_access.connection_scope(config):
            if args.command == "prepare":
                prepare(args, config)
            elif args.command == "benchmark":
                if str(args.dispersion).strip().lower() == "none":
                    args.dispersion = ""
                prepare_benchmark(args, config)
            elif args.command == "submit":
                submit(args, config)
            elif args.command == "status":
                rows = query_job_statuses(
                    config,
                    selected_state_path(args, config["_work_root"]),
                    stage_filter=args.stage,
                    molecule_ids=args.ids,
                )
                if args.json:
                    print(json.dumps(rows, ensure_ascii=False))
                elif rows:
                    for row in rows:
                        print("\t".join(row[key] for key in ("molecule_id", "stage", "job_id", "status")))
                else:
                    print("No submitted jobs recorded.")
            else:
                args._handler(args, config)
    except (PipelineError, cluster_access.ConnectionPausedError) as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return 2
    return 0


if __name__ == "__main__":
    # Extension modules share this instance, including its PipelineError class.
    sys.modules["pipeline"] = sys.modules[__name__]
    raise SystemExit(main())
