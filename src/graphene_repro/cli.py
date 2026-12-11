"""Command line entry points for a demo, validation, sweeps and benchmarks."""

import argparse
import gc
import json
from pathlib import Path
import sys
import time

import numpy as np

from .io import environment, new_output, reference_rows, save_manifest, stats, write_csv, write_json


PAPER_RADII = [24, 32, 64, 96, 120, 128, 160, 192, 224, 256, 288, 320, 384]


def length_row(summary):
    keys = ("device", "shell_radius", "theta_deg", "atoms_per_layer", "total_atoms", "valid_neighbors",
            "theory_A", "Lmin_A", "Lave_A", "error_min_pct", "error_ave_pct", "lattice_collisions", "lattice_out_of_bounds")
    return {key: summary[key] for key in keys}


def reference_lengths(rows, default_angle=None):
    result = []
    for row in rows:
        radius = int(row["shell_radius"])
        theory, minimum, average = (float(row[k]) for k in ("theory_l", "min_l", "avg_l"))
        result.append({
            "device": "recorded reference", "shell_radius": radius,
            "theta_deg": float(row.get("theta_deg", default_angle)),
            "atoms_per_layer": 6*(radius+1)**2, "total_atoms": 12*(radius+1)**2,
            "valid_neighbors": 6, "theory_A": theory, "Lmin_A": minimum, "Lave_A": average,
            "error_min_pct": 100*abs(minimum-theory)/theory,
            "error_ave_pct": 100*abs(average-theory)/theory,
        })
    return result


def run_demo(args, output, report):
    from .simulation import Simulation
    from .plots import demo_plot

    sim = Simulation(args.radius, args.device)
    sim.update(args.angle)
    summary, arrays = sim.summary(), sim.arrays()
    write_json(output / "demo.json", summary)
    np.savez_compressed(output / "atoms.npz", **arrays)
    demo_plot(arrays, summary, output / "demo.png")
    report["result"] = summary
    print(json.dumps(summary, indent=2))


def run_validate(args, output, report):
    from .validation import registry_check, smoke_check

    results = {"registry": registry_check(args.device, args.grid_size), "structure": smoke_check(args.device), "passed": True}
    write_json(output / "validation.json", results)
    report["passed"] = True
    print("Independent registry oracle, paper reference case, small-flake and zero-angle checks passed.")


def run_fig3(args, output, report):
    from .simulation import Simulation, resolve_device
    from .validation import LENGTH_ATOL_A, compare_lengths
    from .plots import figure3

    angle_reference = reference_rows("fig3_angle_reference.csv")
    size_reference = reference_rows("fig3_size_reference.csv")
    device = resolve_device(args.device)
    angle_rows, size_rows = [], []
    sim = Simulation(320, device)
    for source in angle_reference:
        sim.update(0)
        sim.update(float(source["theta_deg"]))
        result = sim.summary()
        compare_lengths(result, source)
        angle_rows.append(length_row(result))
        print(f"Fig. 3 angle: {result['theta_deg']:g}° passed", flush=True)
    del sim
    for source in size_reference:
        # s=320, theta=1.1 occurs in both tables; compute it only once.
        if int(source["shell_radius"]) == 320:
            size_rows.append(next(dict(r) for r in angle_rows if r["theta_deg"] == 1.1))
            continue
        sim = Simulation(int(source["shell_radius"]), device)
        sim.update(1.1)
        result = sim.summary()
        compare_lengths(result, source)
        size_rows.append(length_row(result))
        del sim
    write_csv(output / "angle_sweep.csv", angle_rows)
    write_csv(output / "size_sweep.csv", size_rows)
    figure3(angle_rows, size_rows, output / "fig3.png", f"recomputed on {device}")
    report["validation"] = {
        "passed": True, "conditions": len({(r["shell_radius"], r["theta_deg"]) for r in angle_rows+size_rows}), "device": device,
        "reference_absolute_tolerance_A": LENGTH_ATOL_A,
        "maximum_error_min_pct": max(r["error_min_pct"] for r in angle_rows),
        "maximum_error_ave_pct": max(r["error_ave_pct"] for r in angle_rows),
    }


def run_benchmark(args, output, report):
    import warp as wp
    from .simulation import Simulation, resolve_device
    from .plots import figure4

    wp.init()
    radii = args.radii if args.radii is not None else (PAPER_RADII if args.preset == "paper" else [24, 64, 128])
    requested = ["cpu", "cuda:0"] if args.devices == ["auto"] and wp.is_cuda_available() else args.devices
    if requested == ["auto"]:
        requested = ["cpu"]
    devices = list(dict.fromkeys(resolve_device(x) for x in requested))
    report["method"] = {
        "radii": radii, "devices": devices, "warmup": args.warmup, "repeats": args.repeats,
        "theta_from_deg": 0.0, "theta_to_deg": 1.0,
        "timer": "perf_counter_ns; device synchronized before and after each timed core.calculate(1.0)",
        "includes": ["Python/Warp dispatch", "rotation and bond transforms", "registry and AA domains",
                     "central AA atom count", "lattice indexing and six-neighbor lengths", "lattice edges", "uniform atom colors"],
        "excludes": ["allocation", "initialization", "JIT compilation", "reset to zero degrees", "warmup",
                     "instance binding", "result readback", "CSV/JSON/plot writing", "heatmap", "UI", "rendering"],
        "device_order": "alternates every block of 10 repetitions; one device runs at a time",
        "cpu_baseline": "Warp 1.13 CPU backend; serial generated kernel loop",
        "timing_note": "New measurements on this machine; paper timings are historical, not pass/fail thresholds.",
    }
    samples, rows, structures = [], [], []
    for radius in radii:
        contexts = {device: Simulation(radius, device) for device in devices}
        measured = {device: [] for device in devices}
        for device, sim in contexts.items():
            with sim._activate() as backend:
                for _ in range(args.warmup):
                    backend.calculate(0.0)
                    backend.calculate(1.0)
                wp.synchronize_device(device)
        for block, begin in enumerate(range(0, args.repeats, 10)):
            order = devices if block % 2 == 0 else devices[::-1]
            for device in order:
                with contexts[device]._activate() as backend:
                    for repetition in range(begin, min(begin+10, args.repeats)):
                        backend.calculate(0.0)
                        wp.synchronize_device(device)
                        started = time.perf_counter_ns()
                        backend.calculate(1.0)
                        wp.synchronize_device(device)
                        ms = (time.perf_counter_ns()-started)/1e6
                        measured[device].append(ms)
                        samples.append({"shell_radius": radius, "total_atoms": 12*(radius+1)**2,
                                        "device": device, "repeat": repetition+1, "ms": ms})
        for device in devices:
            summary = contexts[device].summary()
            structures.append(summary)
            rows.append({"shell_radius": radius, "total_atoms": summary["total_atoms"], "device": device,
                         "device_name": wp.get_device(device).name, **stats(measured[device])})
        # Save each completed size so an interrupted run still has measured evidence.
        write_csv(output / "samples.csv", samples)
        write_csv(output / "timing.csv", rows)
        write_json(output / "structures.json", structures)
        report["completed_radii"] = sorted({r["shell_radius"] for r in rows})
        save_manifest(output, report)
        contexts.clear()
        del sim
        gc.collect()
        print(f"Benchmark: s={radius}, {12*(radius+1)**2:,} total atoms completed", flush=True)
    speedups = []
    cpu = {r["shell_radius"]: r for r in rows if r["device"] == "cpu"}
    for row in rows:
        if row["device"] != "cpu" and row["shell_radius"] in cpu:
            speedups.append({"shell_radius": row["shell_radius"], "total_atoms": row["total_atoms"],
                             "gpu_device": row["device"], "speedup_cpu_over_gpu": cpu[row["shell_radius"]]["median_ms"]/row["median_ms"]})
    if speedups:
        write_csv(output / "speedup.csv", speedups)
    figure4(rows, output / "fig4.png", "new measurements")


def run_reference(args, output, report):
    from .plots import figure3, figure4

    angle = reference_lengths(reference_rows("fig3_angle_reference.csv"))
    size = reference_lengths(reference_rows("fig3_size_reference.csv"), 1.1)
    write_csv(output / "angle_sweep.csv", angle)
    write_csv(output / "size_sweep.csv", size)
    figure3(angle, size, output / "fig3.png", "recorded paper data")
    raw = reference_rows("fig4_samples.csv")
    timing = []
    for radius in PAPER_RADII:
        for device in ("cpu", "cuda:0"):
            values = [float(r["ms"]) for r in raw if int(r["radius"]) == radius and r["device"] == device]
            timing.append({"shell_radius": radius, "total_atoms": 12*(radius+1)**2, "device": device,
                           "device_name": "Warp CPU (one thread)" if device == "cpu" else "RTX 5090 (reference)", **stats(values)})
    write_csv(output / "timing.csv", timing)
    write_csv(output / "speedup.csv", reference_rows("fig4_reference.csv"))
    figure4(timing, output / "fig4.png", "recorded paper data")
    report["result_type"] = "Replot of bundled reference CSVs; no new simulation or performance measurements."


def parser():
    p = argparse.ArgumentParser(description="Rigid-TBG demo and paper reproducibility tools")
    sub = p.add_subparsers(dest="command", required=True)
    for name, help_text, function in [
        ("demo", "Run one structure and export JSON, NPZ and PNG", run_demo),
        ("validate", "Check independent registry distances and structural invariants", run_validate),
        ("fig3", "Recompute all 39 paper geometry conditions and check reference values", run_fig3),
        ("benchmark", "Measure completed core latency on this machine", run_benchmark),
        ("reference-plots", "Redraw figures from bundled historical data without simulation", run_reference),
    ]:
        command = sub.add_parser(name, help=help_text)
        command.set_defaults(run=function)
        command.add_argument("--output", type=Path, default=Path("results")/name, help="New or empty result directory")
        if name in ("demo", "validate", "fig3"):
            command.add_argument("--device", default="cpu", help="cpu (default), cuda:0, or auto")
        if name == "demo":
            command.add_argument("--radius", type=int, default=64)
            command.add_argument("--angle", type=float, default=1.1)
        if name == "validate":
            command.add_argument("--grid-size", type=int, default=300)
        if name == "benchmark":
            command.add_argument("--devices", nargs="+", default=["auto"], help="auto selects CPU plus CUDA if available; explicit CUDA never falls back")
            command.add_argument("--preset", choices=["quick", "paper"], default="quick")
            command.add_argument("--radii", type=int, nargs="+", help="Override preset sizes")
            command.add_argument("--warmup", type=int, default=10)
            command.add_argument("--repeats", type=int, default=50)
    return p


def main(argv=None):
    p = parser()
    args = p.parse_args(argv)
    if hasattr(args, "grid_size") and args.grid_size < 2:
        p.error("--grid-size must be at least 2")
    if args.command == "benchmark":
        if args.warmup < 1 or args.repeats < 2:
            p.error("Use at least one warm-up and two measured repetitions")
        if args.radii and (min(args.radii) < 0 or len(set(args.radii)) != len(args.radii)):
            p.error("--radii must contain distinct nonnegative integers")
        if "auto" in args.devices and args.devices != ["auto"]:
            p.error("Use --devices auto alone, or list explicit devices")
    output = None
    report = None
    try:
        output = new_output(args.output)
        parameters = {k: str(v) if isinstance(v, Path) else v for k, v in vars(args).items() if k != "run"}
        report = environment(args.command, parameters)
        report["status"] = "running"
        save_manifest(output, report)
        args.run(args, output, report)
        report["status"] = "completed"
        save_manifest(output, report)
        print(f"Results: {output}")
        return 0
    except (ValueError, RuntimeError, AssertionError, OSError) as exc:
        if output is not None and report is not None:
            report.update(status="failed", error=str(exc))
            save_manifest(output, report)
        print(f"Error: {exc}", file=sys.stderr)
        return 1

