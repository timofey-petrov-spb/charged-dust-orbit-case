"""Rebuild the figures and compare the packaged orbital integrations."""

import argparse
import csv
import hashlib
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
from matplotlib.patches import Circle
import numpy as np


ROOT = Path(__file__).resolve().parent
COLUMNS = ("time_s", "x_m", "y_m", "z_m", "vx_m_s", "vy_m_s", "vz_m_s", "potential_v")
INK = "#163047"
MUTED = "#526779"
COLORS = ("#9b441c", "#107b91")


def load_runs():
    data_dir = ROOT / "data"
    case = json.loads((data_dir / "case.json").read_text(encoding="utf-8"))
    time = np.arange(0, case["duration_s"] + 1, case["sample_interval_s"])
    runs = {}
    for metadata in case["runs"]:
        path = data_dir / metadata["file"]
        if hashlib.sha256(path.read_bytes()).hexdigest() != metadata["csv_sha256"]:
            raise ValueError(f"{path.name} checksum mismatch")
        samples = np.genfromtxt(path, delimiter=",", names=True, dtype=np.float64)
        if samples.dtype.names != COLUMNS or not np.array_equal(samples["time_s"], time):
            raise ValueError(f"{path.name} has unexpected columns or sample times")
        states = np.column_stack([samples[column] for column in COLUMNS[1:]])
        if not np.isfinite(states).all():
            raise ValueError(f"{path.name} contains a missing or non-finite value")
        runs[metadata["id"]] = states
    initial = runs["archive"][0]
    if any(not np.array_equal(run[0, :6], initial[:6]) for run in runs.values()):
        raise ValueError("Initial positions or velocities differ across runs")
    return case, time, runs


def configure_style():
    plt.rcParams.update({
        "font.family": "DejaVu Sans", "font.size": 10,
        "text.color": INK, "axes.labelcolor": INK, "axes.edgecolor": "#a6b5bf",
        "axes.spines.top": False, "axes.spines.right": False,
        "xtick.color": MUTED, "ytick.color": MUTED,
        "grid.color": "#e3ebef", "grid.linewidth": 0.7,
        "legend.frameon": False, "figure.facecolor": "white",
    })


def trajectory_figure(time, archive, earth_radius_m, output):
    hours = time / 3600
    xyz_km = archive[:, :3] / 1000
    fig = plt.figure(figsize=(10.4, 5.1), layout="constrained")
    grid = fig.add_gridspec(2, 2, width_ratios=(1.08, 1))
    orbit = fig.add_subplot(grid[:, 0])
    height = fig.add_subplot(grid[0, 1])
    potential = fig.add_subplot(grid[1, 1], sharex=height)
    fig.suptitle("Charged silica grain near geosynchronous orbit", x=0.055, ha="left",
                 fontsize=17, fontweight="bold")
    xy = xyz_km[:, :2]
    segments = np.stack([xy[:-1], xy[1:]], axis=1)
    orbit_path = LineCollection(segments, cmap="viridis", linewidth=2.35, alpha=0.92)
    orbit_path.set_array((hours[1:] + hours[:-1]) / 2)
    orbit_path.set_clim(hours[0], hours[-1])
    orbit.add_collection(orbit_path)
    orbit.add_patch(Circle((0, 0), earth_radius_m / 1000, facecolor="#aecad9", edgecolor=INK))
    orbit.text(0, 0, "Earth", ha="center", va="center", fontsize=8)
    orbit.scatter(*xy[0], s=42, zorder=4, facecolor="white", edgecolor=INK)
    orbit.scatter(*xy[-1], s=35, zorder=4, marker="s", facecolor="#fde725", edgecolor=INK)
    orbit.set(xlim=(-49000, 49000), ylim=(-49000, 49000), aspect="equal",
              xlabel="Geocentric x (km)", ylabel="Geocentric y (km)")
    orbit.grid()
    fig.colorbar(orbit_path, ax=orbit, label="Elapsed time (h)", shrink=0.72, pad=0.02,
                 ticks=[0, 24, 48, 72])
    height.plot(hours, np.linalg.norm(xyz_km, axis=1) - earth_radius_m / 1000,
                color="#237781", linewidth=1.9)
    height.set(ylabel="Altitude (km)", xlim=(hours[0], hours[-1]))
    height.tick_params(labelbottom=False)
    potential.axhline(0, color="#9babba", linewidth=0.85, zorder=1)
    potential.plot(hours, archive[:, 6], color="#6b4a95", linewidth=1.6)
    potential.set(xlabel="Elapsed time (h)", ylabel="Equilibrium potential (V)")
    potential.set_xticks(np.arange(0, 73, 12))
    for ax in (height, potential):
        ax.grid()
    fig.savefig(output / "trajectory.png", dpi=180)
    plt.close(fig)


def convergence_figure(time, errors, output):
    hours = time / 3600
    fig, ax = plt.subplots(figsize=(9.3, 4.15), layout="constrained")
    ax.set_title("Position separation from the tightest run", loc="left",
                 fontsize=16, fontweight="bold", pad=15)
    for (rtol, separation), color in zip(errors, COLORS, strict=True):
        ax.plot(hours, np.where(separation > 0, separation, np.nan),
                label=f"rtol = {rtol:.0e}", color=color, linewidth=2)
    ax.set(xlabel="Elapsed time (h)", ylabel="3D position separation (m)",
           xlim=(hours[0], hours[-1]), yscale="log")
    ax.set_xticks(np.arange(0, 73, 12))
    ax.grid(axis="both", which="major")
    ax.legend()
    fig.savefig(output / "convergence.png", dpi=180)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=ROOT / "build")
    args = parser.parse_args()
    case, time, runs = load_runs()
    args.out.mkdir(parents=True, exist_ok=True)
    reference = runs[case["reference_run"]][:, :3]
    errors = []
    summary = []
    for metadata in case["runs"]:
        if metadata["id"] in ("archive", case["reference_run"]):
            continue
        separation = np.linalg.norm(runs[metadata["id"]][:, :3] - reference, axis=1)
        errors.append((metadata["rtol"], separation))
        summary.append({
            "rtol": metadata["rtol"],
            "rms_m": float(np.sqrt(np.mean(separation**2))),
            "max_m": float(np.max(separation)),
            "final_m": float(separation[-1]),
        })

    with (args.out / "convergence.csv").open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=("rtol", "rms_m", "max_m", "final_m"), lineterminator="\n")
        writer.writeheader()
        writer.writerows(summary)
    configure_style()
    trajectory_figure(time, runs["archive"], case["earth_radius_m"], args.out)
    convergence_figure(time, errors, args.out)
    for row in summary:
        print(f"rtol={row['rtol']:.0e}  RMS={row['rms_m']:.6g} m  "
              f"max={row['max_m']:.6g} m  final={row['final_m']:.6g} m")


if __name__ == "__main__":
    main()
