# Release-candidate verification

Verified on 2026-11-24 using Python 3.10.12, public PyPI `warp-lang==1.13.0`,
NumPy 2.2.6 and Matplotlib 3.10.7 on Ubuntu 22.04. CUDA verification used an
NVIDIA GeForce RTX 5090 with driver 580.196.07. No Isaac Sim installation was
imported by the package.

| Check | Observed result |
| --- | --- |
| Unit/integration tests | 10 passed |
| CPU registry oracle | 90,021 points passed; maximum distance error below 8.6e-7 Å |
| CUDA registry oracle | 90,021 points passed; maximum distance error below 8.6e-7 Å |
| Former BA counterexample | Approximately 0.844432 Å on both devices |
| CPU Fig. 3 | All 39 distinct conditions within 0.002 Å of reference lengths |
| CUDA Fig. 3 | All 39 distinct conditions within 0.002 Å of reference lengths |
| Full CPU/CUDA benchmark | 13 sizes × 2 devices × 50 samples = 1,300 recorded samples |
| Wheel installation | Installed as a normal wheel and run from outside the source checkout |
| Bundled data | Reference plots and validation work from the installed wheel |
| Explicit unavailable CUDA | Exits with an error instead of reporting CPU timing as GPU timing |
| Preserved backend functions | All 46 retained functions have identical ASTs to the validated runnable source |

Generated demo and reference figures were visually inspected. The package's
Fig. 3 uses the corrected atom-count labeling and theoretical-denominator errors.
The CI workflow is provided, but has not yet run on GitHub. Windows, macOS and
other GPUs were not exercised in this local verification.

These checks establish reproduction on the tested machine. Performance values
depend on hardware, driver version and concurrent load, and are not fixed
acceptance thresholds.
