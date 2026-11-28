# Charged dust dynamics near geosynchronous orbit

A 72-hour numerical case study of a spherical silica grain with a radius of 1 µm. The grain starts on a circular geosynchronous orbit. The case tracks its trajectory, altitude and equilibrium electric potential as the modeled plasma and illumination conditions change.

![Geocentric trajectory, altitude and equilibrium electric potential during the first 72 hours](figures/trajectory.png)

The circle marks the initial position and the square marks the position at 72 hours. The potential is sampled every 15 minutes. Lines between samples guide the eye. They cannot resolve charging transients.

## Case and data

The calculation uses Earth gravity, lunisolar gravity, solar radiation pressure and the electromagnetic force on the grain. The potential is obtained from modeled current balance and can vary along the orbit. The calculation uses an instantaneous equilibrium approximation. It does not evolve the finite charging time. The initial state, units, constants used in post-processing, settings and file hashes are in [case.json](data/case.json). Positions and velocities are in the archived model's geocentric integration axes.

[data/archive.csv](data/archive.csv) is a direct export of the first 72 hours from the archived research calculation. A repeat with the archived integration settings reproduced the plotted positions to within 1.5 × 10⁻¹¹ m on the exported grid. The three other CSV files come from independent reruns of this same physical case for the tolerance comparison. Each table contains 289 samples at identical times. The export selects the original solver output at those times and performs no interpolation.

## Numerical convergence check

The convergence runs use [DOP853](https://docs.scipy.org/doc/scipy/reference/generated/scipy.integrate.DOP853.html) with the same physical inputs, initial position and velocity, and a common 7,200 s step cap. The archived tolerance rule also tightens the component-wise absolute tolerances for the two stricter runs. The reference is the run with relative tolerance `1e-12`. The metric is the Euclidean separation between two 3D positions at each common output time.

| Relative tolerance | RMS separation | Maximum at sampled times | Separation at 72 h |
| --- | ---: | ---: | ---: |
| 1e-6 | 21.45 m | 54.19 m | 54.19 m |
| 1e-9 | 0.401 m | 0.947 m | 0.426 m |

![Position separation from the tightest integration on a log scale](figures/convergence.png)

The sampled maximum drops by a factor of about 57. This measures agreement within one model and one 72-hour window. The reference itself has finite numerical error, and the comparison says nothing about agreement with an observed grain or the accuracy of the charging model. For wider research context, see [Kolesnikov and Chernov, Advances in Space Research (2022)](https://www.sciencedirect.com/science/article/abs/pii/S0273117721008541).

## Reproduce the figures and metrics

From a terminal with Python 3.12 installed:

```sh
git clone https://github.com/timofey-petrov-spb/charged-dust-orbit-case.git
cd charged-dust-orbit-case
python -m venv .venv
```

Activate the environment with `.\.venv\Scripts\Activate.ps1` in Windows PowerShell or `source .venv/bin/activate` on macOS or Linux. Then run:

```sh
python -m pip install -r requirements.txt
python reproduce.py
```

The script verifies the CSV checksums and sample grid, computes the separation metrics and writes `trajectory.png`, `convergence.png` and `convergence.csv` to `build/`. Use `--out PATH` to choose another folder. This repository contains the exports and Python analysis for this case. A fresh integration of the underlying particle model requires the original research solver.
