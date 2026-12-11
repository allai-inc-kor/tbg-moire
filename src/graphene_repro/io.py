"""Portable file formats and execution provenance."""

import csv
import hashlib
import json
import platform
import subprocess
import sys
from datetime import datetime, timezone
from importlib import metadata, resources
from pathlib import Path

import numpy as np

from . import __version__


def reference_rows(name):
    with resources.files("graphene_repro").joinpath("data", name).open(
        "r", encoding="utf-8-sig"
    ) as stream:
        return list(csv.DictReader(stream))


def write_json(path, value):
    Path(path).write_text(json.dumps(value, indent=2, allow_nan=False) + "\n", encoding="utf-8")


def write_csv(path, rows):
    if not rows:
        raise ValueError("Cannot write a CSV without rows")
    with Path(path).open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def new_output(path):
    """Avoid mixing old and new scientific results."""
    path = Path(path).resolve()
    if path.exists() and any(path.iterdir()):
        raise ValueError(f"Output directory is not empty: {path}. Choose a new --output directory.")
    path.mkdir(parents=True, exist_ok=True)
    return path


def stats(values):
    values = np.asarray(values, dtype=float)
    return {
        "samples": len(values),
        "median_ms": float(np.median(values)),
        "p10_ms": float(np.percentile(values, 10)),
        "p90_ms": float(np.percentile(values, 90)),
    }


def environment(command, parameters):
    cpu = platform.processor() or platform.machine()
    cpuinfo = Path("/proc/cpuinfo")
    if cpuinfo.exists():
        cpu = next((line.split(":", 1)[1].strip() for line in cpuinfo.read_text().splitlines()
                    if line.startswith("model name")), cpu)
    try:
        result = subprocess.run(
            ["nvidia-smi", "--query-gpu=name,driver_version", "--format=csv,noheader"],
            capture_output=True, text=True, timeout=10, check=False,
        )
        gpu = result.stdout.strip() if result.returncode == 0 else None
    except (OSError, subprocess.TimeoutExpired):
        gpu = None
    package = resources.files("graphene_repro")
    return {
        "schema_version": 1,
        "command": command,
        "parameters": parameters,
        "started_at_utc": datetime.now(timezone.utc).isoformat(),
        "package_version": __version__,
        "python": platform.python_version(),
        "platform": platform.platform(),
        "cpu": cpu,
        "nvidia_smi": gpu,
        "dependencies": {name: metadata.version(name) for name in ("warp-lang", "numpy", "matplotlib")},
        "source_sha256": {
            name: hashlib.sha256(package.joinpath(name).read_bytes()).hexdigest()
            for name in ("_backend.py", "simulation.py", "cli.py", "validation.py", "plots.py")
        },
        "reference_provenance": json.loads(package.joinpath("data", "provenance.json").read_text()),
    }


def save_manifest(output, report):
    report["artifacts_sha256"] = {
        p.name: hashlib.sha256(p.read_bytes()).hexdigest()
        for p in sorted(Path(output).iterdir()) if p.is_file() and p.name != "manifest.json"
    }
    write_json(Path(output) / "manifest.json", report)

