# External dependencies

This repository contains project code, documentation, tests and reference data.
External libraries, SDKs, drivers, installers and their binary packages are not
bundled. Install them in your own Python environment using the commands in
[README.md](README.md) or the [Korean installation guide](docs/installation.ko.md).

| Direct runtime dependency | Tested version | Purpose | Upstream terms |
| --- | --- | --- | --- |
| `warp-lang` | 1.13.0 | CPU/CUDA kernels | Warp's own code is Apache-2.0; the prebuilt packages also include components under separate terms. See the [versioned README](https://github.com/NVIDIA/warp/blob/v1.13.0/README.md#license) and [license](https://github.com/NVIDIA/warp/blob/v1.13.0/LICENSE.md). |
| `numpy` | 2.2.6 | Arrays and reference data | NumPy's own code is [BSD-3-Clause](https://github.com/numpy/numpy/blob/v2.2.6/LICENSE.txt); binary packages can contain additional separately licensed components. |
| `matplotlib` | 3.10.7 | Generated plots | [Matplotlib license](https://matplotlib.org/3.10.7/project/license.html); bundled components retain their applicable terms. |

`requirements-reproduce.txt` pins these three runtime versions. `pyproject.toml`
declares supported dependency constraints. Pip resolves indirect dependencies
separately; no dependency artifacts are committed to this repository. Record
`python -m pip freeze` for the environment used in a new experiment.

Development tests additionally use `pytest>=8,<9`. Building uses
`setuptools>=69` and `wheel`, installed separately. The CI workflow obtains its
actions and packages from their upstream services. It does not vendor them.

## NVIDIA components

Warp 1.13.0's upstream README states that PyPI binaries statically include
`libmathdx` under a separate NVIDIA Software License Agreement. The complete
Warp binary distribution must therefore not be described as Apache-2.0 only.
Review the notices supplied with the package actually installed.

This scientific-core package does not import Isaac Sim, Omniverse Kit, USD,
Carbonite or Fabric and does not require their installation. CUDA operation
requires an appropriate NVIDIA GPU and driver installed through the normal
vendor procedure. See the [Warp installation guide](https://nvidia.github.io/warp/installation.html).

## Scope of this notice

The eventual project license will apply only to the material it expressly
covers and for which the licensor has the necessary rights. It will not replace
the terms of separately installed dependencies. This file identifies external
dependencies; it is not a substitute for their license texts when redistributing
them. Separate installation does not, by itself, settle compatibility or whether
components form a combined work. Project licensing is still pending.
