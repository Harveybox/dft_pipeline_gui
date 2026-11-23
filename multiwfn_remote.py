#!/usr/bin/env python3
"""Run the workflow's non-GUI Multiwfn descriptors on a Linux compute node."""

from __future__ import annotations

import json
import math
import os
import re
import subprocess
import sys
import time
from pathlib import Path


NUMBER = r"([+-]?[\d.]+(?:[EeDd][+-]?\d+)?)"
METRICS = (
    "hole_integral", "electron_integral", "Sr", "D_angstrom", "H_angstrom",
    "t_angstrom", "delta_sigma_angstrom", "ghost_hunter_eV",
    "delta_r_angstrom", "lambda_index",
)


def parse_gaussian(path: Path) -> dict[str, list[dict[str, object]]]:
    text = path.read_text(encoding="utf-8", errors="replace")
    if "Error termination" in text or "Normal termination of Gaussian" not in text:
        raise RuntimeError("Gaussian TD output did not terminate normally")
    roots: dict[str, list[dict[str, object]]] = {"singlet": [], "triplet": []}
    for match in re.finditer(
        r"Excited State\s+(\d+):\s+(Singlet|Triplet)-\S+\s+([\d.]+)\s+eV", text, re.I
    ):
        spin = match.group(2).lower()
        roots[spin].append({"state": int(match.group(1)), "energy_ev": float(match.group(3))})
    return {spin: [min(items, key=lambda item: float(item["energy_ev"]))] for spin, items in roots.items() if items}


def extract(text: str, pattern: str, label: str, occurrence: int = 0) -> float:
    matches = list(re.finditer(pattern, text, re.I | re.M))
    match = matches[occurrence] if occurrence < len(matches) else None
    if not match:
        raise RuntimeError(f"Multiwfn output did not contain {label}")
    value = float(match.group(1).replace("D", "E").replace("d", "e"))
    if not math.isfinite(value):
        raise RuntimeError(f"Multiwfn returned a non-finite {label}")
    return value


def run(executable: Path, initial: Path, commands: str, cwd: Path, log: Path, timeout: int) -> tuple[str, float]:
    print(f"Multiwfn start: {log.parent.name}", flush=True)
    started = time.perf_counter()
    try:
        result = subprocess.run(
            [str(executable), str(initial)], input=commands, text=True,
            capture_output=True, cwd=cwd, timeout=timeout, check=False,
            env=os.environ.copy(),
        )
    except subprocess.TimeoutExpired as exc:
        def decode(value: object) -> str:
            if isinstance(value, bytes):
                return value.decode("utf-8", errors="replace")
            return str(value or "")
        log.write_text(
            f"COMMANDS\n{commands}\n\nTIMEOUT after {timeout}s\n"
            f"STDOUT\n{decode(exc.stdout)}\n\nSTDERR\n{decode(exc.stderr)}\n",
            encoding="utf-8", errors="replace",
        )
        raise RuntimeError(f"Multiwfn exceeded the {timeout}-second timeout; see {log.name}") from exc
    log.write_text(
        f"COMMANDS\n{commands}\n\nSTDOUT\n{result.stdout}\n\nSTDERR\n{result.stderr}\n",
        encoding="utf-8", errors="replace",
    )
    if result.returncode:
        raise RuntimeError(f"Multiwfn exited {result.returncode}; see {log.name}")
    elapsed = time.perf_counter() - started
    print(f"Multiwfn complete: {log.parent.name} wall_seconds={elapsed:.3f}", flush=True)
    return result.stdout, elapsed


def descriptors(
    executable: Path, out: Path, fchk: Path, states: list[int],
    grid: int, load_order: str, timeout: int, log_root: Path,
) -> tuple[dict[int, dict[str, float]], float]:
    initial = fchk if load_order == "fchk_first" else out
    prefix = "" if load_order == "fchk_first" else f"r\n{fchk}\n"
    cwd = log_root
    cwd.mkdir(parents=True, exist_ok=True)
    commands: list[str] = []
    for index, root_state in enumerate(states):
        if index == 0:
            commands.extend(("18", "4", str(out), str(root_state), "n"))
        else:
            commands.extend(("4", str(root_state), "n"))
        commands.extend(("1", str(root_state), "1", str(grid), "0", "0"))
        commands.extend(("14", str(root_state), "n", "n"))
    commands.append("0")
    commands.append("q")
    combined, elapsed = run(executable, initial, prefix + "\n".join(commands) + "\n", cwd,
                            cwd / "combined.log", timeout)
    values_by_state: dict[int, dict[str, float]] = {}
    for occurrence, root_state in enumerate(states):
        values = {
            "hole_integral": extract(combined, rf"Integral of hole:\s*{NUMBER}", "hole integral", occurrence),
            "electron_integral": extract(combined, rf"Integral of electron:\s*{NUMBER}", "electron integral", occurrence),
            "Sr": extract(combined, rf"Sr index\s*\(integral of Sr function\):\s*{NUMBER}", "Sr", occurrence),
            "D_angstrom": extract(combined, rf"D index:\s*{NUMBER}\s+Angstrom", "D index", occurrence),
            "H_angstrom": extract(combined, rf"H index:\s*{NUMBER}\s+Angstrom", "H index", occurrence),
            "t_angstrom": extract(combined, rf"t index:\s*{NUMBER}\s+Angstrom", "t index", occurrence),
            "delta_sigma_angstrom": extract(combined, rf"Overall:\s*{NUMBER}\s+Angstrom", "overall delta sigma", occurrence),
            "ghost_hunter_eV": extract(combined, rf"Ghost-hunter index:\s*{NUMBER}\s+eV", "ghost-hunter index", occurrence),
            "delta_r_angstrom": extract(combined,
                rf"Excited state\s+{root_state}:\s+Delta_r\s*=\s*[+-]?[\d.]+(?:[EeDd][+-]?\d+)?\s+Bohr,\s*{NUMBER}\s+Angstrom",
                "Delta_r"),
            "lambda_index": extract(combined, rf"Excited state\s+{root_state}:\s*lambda\s*=\s*{NUMBER}", "lambda index"),
        }
        values_by_state[root_state] = values
    return values_by_state, elapsed


def main(argv: list[str]) -> int:
    out, fchk, executable = map(Path, argv[1:4])
    grid, timeout = int(argv[4]), int(argv[5])
    load_order = argv[6]
    root = Path(argv[7])
    sidecar = Path(argv[8])
    sidecar.parent.mkdir(parents=True, exist_ok=True)
    record: dict[str, object] = {
        "status": "failed", "schema_version": 2,
        "td_output_signature": {"path": str(out), "size": out.stat().st_size},
        "fchk_signature": {"path": str(fchk), "size": fchk.stat().st_size},
        "load_order": load_order, "grid_quality": grid,
        "analysis_execution": "cluster", "multiwfn_log_dir": str(root),
    }
    try:
        roots = parse_gaussian(out)
        values_by_spin: dict[str, dict[str, object]] = {}
        if roots:
            selected = {spin: items[0] for spin, items in roots.items()}
            states = [int(item["state"]) for item in selected.values()]
            values_by_state, elapsed = descriptors(
                executable, out, fchk, states, grid, load_order, timeout, root
            )
            for spin, item in selected.items():
                state = int(item["state"])
                values_by_spin[spin] = {
                    **values_by_state[state], "analysis_state": state,
                    "excitation_energy_eV": item["energy_ev"],
                }
            record["multiwfn_wall_seconds"] = round(elapsed, 3)
            record["multiwfn_wavefunction_loads"] = 1
        if not values_by_spin:
            raise RuntimeError("No singlet or triplet roots found in Gaussian TD output")
        primary_spin = "triplet" if "triplet" in values_by_spin else "singlet"
        primary = values_by_spin[primary_spin]
        record.update({
            "status": "complete", "analysis_spins": list(values_by_spin),
            "analysis_spin": primary_spin, "analysis_state": primary["analysis_state"],
            "excitation_energy_eV": primary["excitation_energy_eV"],
            "analysis_excitation_energy_eV": primary["excitation_energy_eV"],
            "analysis_source_stage": "td", "overlap_definition": "Multiwfn S_r integral",
            **{key: primary[key] for key in METRICS},
        })
        for spin, values in values_by_spin.items():
            for key in ("analysis_state", "excitation_energy_eV", *METRICS):
                record[f"{spin}_{key}"] = values[key]
    except Exception as exc:
        record["message"] = f"{type(exc).__name__}: {exc}"
        record["analysis_spins"] = []
        (sidecar.parent / "multiwfn_remote.log").write_text(
            record["message"] + "\n", encoding="utf-8", errors="replace"
        )
        print(record["message"], file=sys.stderr)
    sidecar.write_text(json.dumps(record, indent=2) + "\n", encoding="utf-8")
    return 0 if record["status"] == "complete" else 1


if __name__ == "__main__":
    raise SystemExit(main(sys.argv))
