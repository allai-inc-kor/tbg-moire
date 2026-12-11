# Graphene reproducibility demo

**Local publication candidate; not yet released.** Project licensing and final
citation metadata must be completed before publication. This preparation does
not select or grant a project license.

Reproduce the rigid twisted-bilayer graphene calculations in *A GPU-Native
Atom-Resolved Framework for Moiré Analysis of Twisted Bilayer Graphene*.
This package generates a finite bilayer, classifies AA/AB/BA registry, finds
connected AA domains, extracts moiré lengths, and benchmarks NVIDIA Warp on CPU
and CUDA. It runs without Isaac Sim, Omniverse, a display server, or local SDK paths.

**[한국어 실행 안내](README.ko.md)** · [Method and data](docs/reproducibility.md)
· [External dependencies](DEPENDENCIES.md)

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

Timing is machine-dependent. The historical RTX 5090 result is approximately
52.718 ms CPU / 0.2706 ms GPU = 194.8× at the largest size. A successful run on a
different computer is expected to reproduce the geometry within tolerance, not
these exact timings. Each benchmark saves every repetition in `samples.csv`,
medians and P10–P90 in `timing.csv`, and CPU/GPU ratios in `speedup.csv` when both
devices are measured. `fig4.png` is generated from that run's measurements.

The Fig. 3 plot uses **atoms per layer** for its size axis and
`100 * abs(L - Ltheory) / Ltheory` for both error insets.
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

## Source and release status

The backend is extracted from the corrected November 2026 implementation.
All retained calculation functions have the same AST as the validated source;
unused functions and state buffers were removed. See
[`src/graphene_repro/data/provenance.json`](src/graphene_repro/data/provenance.json)
for hashes, retained functions and reference environment.

This is a local release candidate. The maintainer must confirm the licensing
policy, distribution rights for code and reference data, and any relevant
dependency-combination permissions, then add the adopted `LICENSE.txt`, package
license metadata and final citation information before public distribution.
No project license or provisional `CITATION.cff` is assigned by this preparation.
NVIDIA Warp and other dependencies are installed separately under their own
terms; [DEPENDENCIES.md](DEPENDENCIES.md) identifies the direct dependencies.
Source separation alone is not a finding about license compatibility.

