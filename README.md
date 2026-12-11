# TBG-Moiré

**Private research preview; project licensing is pending.** This repository has
not been released publicly and does not yet grant a project license.

Scientific-core companion to **Seongin Kim, Yong-Gak Kim, Sungho Choi,
Jinyeong Wang and Sangyun Lee**, [*A GPU-Native Atom-Resolved Framework for
Moiré Analysis of Twisted Bilayer Graphene*](https://arxiv.org/abs/2611.36624v1),
**arXiv:2611.36624v1**, 26 November 2026.

The Python package and command are named `graphene-repro`.
This package generates a finite bilayer, classifies AA/AB/BA registry, finds
connected AA domains, extracts moiré lengths, and benchmarks NVIDIA Warp on CPU
and CUDA. It runs without Isaac Sim, Omniverse, a display server, or local SDK paths.
The paper's interactive Omniverse application is outside this package's scope;
the numerical calculations and standalone plots are available as described below.

**[한국어 실행 안내](README.ko.md)** · [Method and data](docs/reproducibility.md)
· [External dependencies](DEPENDENCIES.md) · [Citation](#citation)

## Install and run

Clone or download this repository, then run these commands from its root.
Python 3.10 or newer is required; Python 3.10 is the reference environment.

```bash
python -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements-reproduce.txt
python -m pip install --no-deps .

graphene-repro demo --device cpu
graphene-repro validate --device cpu
```

On Windows, activate with `.venv\Scripts\Activate.ps1` in PowerShell.
The CPU demo does not require an NVIDIA GPU. CUDA requires a compatible NVIDIA
GPU and driver; see the [Warp installation guide](https://nvidia.github.io/warp/installation.html).
Warp is installed as `warp-lang`, not the unrelated `warp` package.
The requirements command installs external packages into your environment;
`--no-deps` then installs only this project, retaining those installed versions.
The repository contains no dependency source trees, wheels, SDKs, or drivers.
Transitive packages and build tools are obtained separately by pip. The three
direct runtime versions are pinned; this is not a full transitive lock file.

The default demo uses `shell_radius=64`, `theta=1.1°` and 50,700 total atoms.
Expected lengths are approximately **Lmin = 127.09594 Å**, **Lave = 128.51979 Å**,
with six valid neighboring AA domains. The first calculation compiles kernels.
Results go to `results/demo/`:

| File | Contents |
| --- | --- |
| `demo.json` | Atom counts, AA domains, lengths, theoretical period and errors |
| `atoms.npz` | Both layers' coordinates, labels, registry distances and AA centers |
| `demo.png` | Registry classification and AA-distance map |
| `manifest.json` | Parameters, software/hardware details and source/output hashes |

Use a fresh `--output` directory for each run. Existing nonempty directories are
rejected to avoid mixing results. `python -m graphene_repro` is equivalent to
`graphene-repro`.

## Reproduce the paper

The mapping below refers to [arXiv v1](https://arxiv.org/html/2611.36624v1).
Commands in the table follow the `graphene-repro` prefix; use a fresh `--output`
directory for each run.

| Paper content | Command | Outputs and reproduction scope |
| --- | --- | --- |
| Fig. 1: structure and calculation workflow | `demo --device cpu` | `demo.json`, `atoms.npz`, `demo.png`: numerical state and static analysis plots. The schematic and Fig. 1(c) Omniverse interface are not reproduced. |
| Fig. 2: registry and AA-domain analysis | `demo --angle 5 --device cpu --output results/fig2-analysis` | Coordinates, labels, registry distances and AA centers are exported. The static plot uses reference-plane coordinates; it does not reproduce the paper's full panel layout, Gaussian-gridded heatmap or six-neighbor connection overlay. |
| Fig. 3: angle and size dependence | `fig3 --device cpu --output results/fig3-cpu` | `angle_sweep.csv`, `size_sweep.csv`, `fig3.png`: fresh calculations for all 39 distinct conditions, checked against reference lengths within 0.002 Å. |
| Fig. 4: CPU/GPU benchmark | `benchmark --preset paper --devices cpu cuda:0 --output results/benchmark-paper` | `samples.csv`, `timing.csv`, `speedup.csv`, `fig4.png`: new measurements using the paper's sizes and timing protocol; latency depends on the machine. |
| Fig. 3 and Fig. 4: historical reference data | `reference-plots --output results/reference` | CSV summaries and `fig3.png`/`fig4.png` redrawn from bundled data, without new simulation or timing. |

```bash
# Recompute all 39 Fig. 3 angle/size conditions and compare with bundled data.
graphene-repro fig3 --device cpu --output results/fig3-cpu

# Recompute the same scientific results on CUDA.
graphene-repro validate --device cuda:0 --output results/validate-cuda
graphene-repro fig3 --device cuda:0 --output results/fig3-cuda

# Short benchmark: 3 sizes, 10 warm-ups, 50 measurements per device and size.
# auto uses CPU plus CUDA when available; otherwise it reports CPU timing only.
graphene-repro benchmark --output results/benchmark-quick

# Full Fig. 4 benchmark: 13 sizes up to 1,778,700 total atoms.
graphene-repro benchmark --preset paper --devices cpu cuda:0 --output results/benchmark-paper

# Redraw Fig. 3 and Fig. 4 from the bundled historical data, without simulation.
graphene-repro reference-plots --output results/reference
```

The full benchmark uses significant host/device memory. CPU-only timing is also
available with `--devices cpu`; it does not manufacture a GPU speedup. Explicit
`--device cuda:0` or `--devices cpu cuda:0` fails if CUDA is unavailable.
Use `graphene-repro COMMAND --help` for custom radii, repetitions and outputs.

The historical result at 1,778,700 total atoms is approximately **52.718 ms on
the single-threaded NVIDIA Warp CPU backend / 0.2706 ms on an RTX 5090 GPU =
194.8×**. This measures the completed core calculation for a 0°→1° angle update,
including dispatch and device synchronization. Initialization, allocation, JIT
compilation, warm-up, heatmap generation, UI updates, rendering and output writing
are excluded. It is neither an end-to-end application speedup nor a comparison
against an independently optimized multicore CPU implementation.

Timing is machine-dependent. A successful run on a different computer is expected
to reproduce the geometry within tolerance, not these exact timings.
Each benchmark saves every repetition in `samples.csv`,
medians and P10–P90 in `timing.csv`, and CPU/GPU ratios in `speedup.csv` when both
devices are measured. `fig4.png` is generated from that run's measurements.

The size axes of **Fig. 3(b) and Fig. 4 both use the total atoms in both layers**,
`N = 12 * (shell_radius + 1)^2`, matching the paper's captions. For example,
`shell_radius=320` gives 618,246 atoms per layer and **1,236,492 total atoms**.
Fig. 3 uses `100 * abs(L - Ltheory) / Ltheory` for both error insets.
The first repository candidate plotted Fig. 3(b) using the per-layer count;
this presentation correction leaves shell radii, reference data and calculated
lengths unchanged. Both count definitions remain available in generated CSVs.
Historical Fig. 4 samples contain the corrected four-image registry algorithm.
The earlier 252.7× result from the old algorithm is not used as the reference.

## Python API

```python
from graphene_repro.simulation import Simulation

simulation = Simulation(shell_radius=64, device="cpu")
simulation.update(1.1)
print(simulation.summary())
arrays = simulation.arrays()
```

Distances and coordinates are in angstroms, angles in degrees, timing in
milliseconds. Labels `0/1/2` mean `AA/AB/BA`. Classification arrays contain one
entry per corresponding site pair, so their length is the number of atoms in
one layer. At zero angle, or when a flake lacks six valid neighboring domains,
`length_available` is false and lengths are `null` in JSON.

The finite lattice supports 0–30° inputs; the paper's quantitative comparison
covers 0.5–3.0°. Structures are rigid and defect-free. The theoretical moiré
period is used for lattice indexing, while lengths are measured between
detected atomic-site centers. This is a geometric consistency test, not an
independent prediction of the period or an electronic-structure calculation.

## Development

```bash
python -m pip install -e '.[test]'
python -m pytest -q
```

Tests include a Cartesian periodic-image oracle, the former BA counterexample,
zero-angle reset, small-flake handling, rotation repeatability, instance isolation
and reference sample consistency. The CPU CI workflow also runs the complete
Fig. 3 sweep. CUDA verification must run on a machine with an NVIDIA GPU.

If the default cache location is not writable, set `WARP_CACHE_PATH` and
`MPLCONFIGDIR` to writable directories. No package source edit is necessary.

## Citation

When using these methods or reference data in research, cite the associated
preprint. [CITATION.cff](CITATION.cff) records **ALL.AI Inc.** as the software
author and the five paper authors in the preferred article citation.

```bibtex
@misc{kim2026tbgmoire,
  title         = {A {GPU}-Native Atom-Resolved Framework for Moir\'e Analysis of Twisted Bilayer Graphene},
  author        = {Kim, Seongin and Kim, Yong-Gak and Choi, Sungho and Wang, Jinyeong and Lee, Sangyun},
  year          = {2026},
  eprint        = {2611.36624},
  archivePrefix = {arXiv},
  primaryClass  = {cond-mat.mes-hall},
  note          = {Version 1},
  url           = {https://arxiv.org/abs/2611.36624v1}
}
```

Also record the repository URL and the exact commit used for your calculations
(`git rev-parse HEAD`). Package version `0.1.0` identifies the current preview;
no public release tag or software archive DOI has been assigned. Citation
metadata does not grant a software license.

## Source and release status

The backend is extracted from the corrected November 2026 implementation.
All retained calculation functions have the same AST as the validated source;
unused functions and state buffers were removed. See
[`src/graphene_repro/data/provenance.json`](src/graphene_repro/data/provenance.json)
for hashes, retained functions and reference environment.

This is a private research preview. The maintainer must confirm the licensing
policy, distribution rights for code and reference data, and any relevant
dependency-combination permissions, then add the adopted `LICENSE.txt`, package
license metadata and public-release identifiers before public distribution.
The paper citation is provided above; project licensing remains unassigned.
NVIDIA Warp and other dependencies are installed separately under their own
terms; [DEPENDENCIES.md](DEPENDENCIES.md) identifies the direct dependencies.
Source separation alone is not a finding about license compatibility.

