# Release-candidate verification

## Historical calculation verification: 2026-11-24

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

Generated demo and reference figures were visually inspected. Fig. 3 error
insets use the theoretical period as the denominator. Its size-axis convention
was subsequently updated as described below. At the time of this historical
verification, the CI workflow had not run on GitHub. Windows, macOS and other
GPUs were not exercised in that local verification.

## Documentation and figure-axis verification: 2026-12-11

The English/Korean README, citation metadata and Fig. 3(b) presentation were
updated against arXiv:2611.36624v1. Both the main size axis and its error inset
now use total atoms in both layers, from 50,700 at s=64 to 1,236,492 at s=320.
The calculation modules and bundled reference data were unchanged.

The updated package was built and installed from a separate source copy using
Python 3.10.12 and the pinned runtime dependencies. The following local checks
passed:

| Check | Observed result |
| --- | --- |
| Unit/integration tests | 10 passed |
| CPU registry oracle | All 90,021 points passed |
| CPU Fig. 3 | All 39 conditions within 0.002 Å of the reference lengths |
| Figure-axis inspection | Main plot and inset use the same total-atom values; generated figure visually inspected |
| Unchanged numerical outputs | Fig. 3 and reference-plot CSVs byte-identical to the pre-update outputs |
| Fig. 2 analysis example | CPU demo at 5° generated JSON, arrays and static plots |
| Citation metadata | CFF 1.2.0 validation passed; software author is ALL.AI Inc. |
| Source distribution | Builds successfully and includes CITATION.cff |

Host ROS packages initially interfered with pytest plugin discovery; tests were
run with the inherited `PYTHONPATH` removed from the temporary environment.
CUDA and GitHub Actions results were not checked in this update. The earlier
CUDA measurements above remain historical verification evidence.

These checks establish reproduction on the tested machine. Performance values
depend on hardware, driver version and concurrent load, and are not fixed
acceptance thresholds.
