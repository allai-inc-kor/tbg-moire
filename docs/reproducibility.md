# Reproduction protocol and data provenance

## Scientific core

`_backend.py` retains the corrected source's active functions and launch order.
The BA-distance fix searches four images for each registry:
AA `{0,1} × {0,1}`, AB `{0,1} × {-1,0}`, BA `{0,1} × {1,2}`.
The duplicate `@wp.func` from the supplied attachment was removed in the previously
validated runnable source. No timing kernel is substituted with a NumPy calculation.

Dead heatmap, spatial-grid search and sorting code and their unused allocations
have been removed. Bond-transform, atom-color, edge-generation and central AA
cluster-size operations remain because the corrected paper timings include them.
The allocation footprint and JIT module differ from the original application,
so exact historical latency is not guaranteed even on the same hardware.

`Simulation` binds a separate state/runtime to the backend for each instance,
using a process-wide lock. These are serialized instances, not a parallel batch API.
There are no imports from Isaac Sim, Kit, USD, Fabric or an Omniverse extension.

## Validation

`validate` compares a 300 × 300 fractional-cell grid and 21 boundary/translated
points against an independent float64 Cartesian enumeration over 121 images.
Input coordinates are rounded to float32 before the oracle evaluation to match
the kernel inputs. Each AA/AB/BA distance must agree within 2e-6 Å; discrete labels
are compared away from ties. The former BA counterexample must give approximately
0.84443 Å rather than 1.61508 Å.

The structural check confirms the s=64, theta=1.1° reference lengths, bond count,
repeatable rotation from immutable reference coordinates, unavailable lengths in
a small flake and a clean zero-angle reset. `fig3` checks all 39 conditions against
the historical Lmin/Lave values with an absolute tolerance of 0.002 Å. This is much
smaller than the paper's atom-discretization deviations (up to 5% of the period).
Float32 CPU/GPU label ties can differ; bitwise equality across devices is not a
scientific requirement.

The theoretical period helps assign triangular-lattice indices. Lmin and Lave
then use actual detected AA-center coordinates. The comparison is geometric
consistency within the rigid model and does not validate relaxed/defective systems.

## Fig. 3

The size axis in Fig. 3(b), including its error inset, uses the **total atom
count in both layers**, `12 * (shell_radius + 1)^2`, following the caption of
[arXiv:2611.36624v1](https://arxiv.org/html/2611.36624v1). The size sweep therefore
runs from 50,700 total atoms at s=64 to 1,236,492 at s=320. Both fresh computations
and reference-data replots use this convention. The initial repository candidate
used `6 * (shell_radius + 1)^2` on that axis; correcting the presentation does
not change any structures, length measurements or bundled CSV data.

| Reference CSV | Scope |
| --- | --- |
| `fig3_angle_reference.csv` | s=320, 31 sampled angles from 0.5° through 3.0° |
| `fig3_size_reference.csv` | theta=1.1°, 9 shell radii from 64 through 320 |

Both CSVs retain the original `theory_l`, `min_l`, `avg_l` columns in Å.
The s=320, theta=1.1° condition occurs in both tables, giving 39 distinct conditions.
New sweep CSVs explicitly include both atom-count definitions and unit-bearing
length column names. All conditions require six valid, unambiguous neighbors.
Collision counts outside the central six-neighbor stencil are recorded as
diagnostics: unused boundary domains can share lattice cells. The original kernel
rejects ambiguous cells within the measured central neighborhood itself.
The maximum theoretical-denominator errors are 5.003886% (Lmin) and 2.061177%
(Lave), both at 2.9°. Replotted error insets use the same formula as the manuscript.

## Fig. 4

The corrected reference samples were measured in November 2026 on a Ryzen 9
9950X3D and RTX 5090, with Warp 1.13.0, Python 3.10.12, Ubuntu 22.04 and NVIDIA
driver 580.178.04. `fig4_samples.csv` contains 1,300 corrected-core timings:
13 sizes × 2 devices × 50 repetitions. The old core's samples are omitted.
`fig4_reference.csv` contains the CPU/GPU medians and ratios from these samples.

Each timed update changes 0° to 1°. Initialization and 10 warm-up transitions
precede measurement. For each repetition, reset to 0° and synchronize outside
the timer, time `core.calculate(1.0)`, synchronize, and stop the timer. Result
readback, output writes and plots happen afterward. Instance binding is outside
timing. This includes dispatch overhead and completion, not only kernel event time.
The CPU baseline is Warp's serial CPU kernel loop, not an optimized multicore
implementation. P10–P90 is the central 80% of observed samples, not a confidence
interval. Percentiles use NumPy's default linear interpolation.

For the largest system, the corrected recorded medians are 52.717511 ms and
0.270643 ms; their ratio is 194.7861611. The new standalone runner alternates
device order in blocks of 10. The historical correction experiment alternated old
and corrected core versions per device. That old/new comparison is not repeated
in this public demo. New timings are explicitly identified as new measurements.

## Files and reproducibility records

All CSV references ship inside the wheel via package resources. Running from
another working directory does not depend on the source checkout. Every command
records parameters, runtime dependency versions, hardware information when
available, source hashes and output hashes in `manifest.json`. A failed run keeps
`status: failed`; an interrupted run retains `running` and completed size data.
No stored machine path, email message, manuscript PDF or vendor SDK is included.

`reference-plots` is a replot of supplied data. `fig3` is a fresh computation and
regression check. `benchmark` is a fresh measurement. Keep these outputs separate
when reporting results.

