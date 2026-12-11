"""Plots from recorded arrays and CSV tables; no GPU runtime is needed."""

import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt


def demo_plot(arrays, summary, path):
    xy = arrays["bottom_positions_A"][:, :2]
    labels = arrays["stacking_labels"]
    fig, axes = plt.subplots(1, 2, figsize=(10, 4.5), constrained_layout=True)
    for label, color, name in [(0, "#d69d08", "AA"), (1, "#0891b2", "AB"), (2, "#b43ba5", "BA")]:
        selected = labels == label
        axes[0].scatter(*xy[selected].T, s=1, c=color, label=name, rasterized=True)
    axes[0].legend(markerscale=5)
    axes[0].set_title("Registry on reference coordinates")
    mappable = axes[1].scatter(*xy.T, c=arrays["registry_distances_A"][:, 0], s=1, cmap="viridis", vmin=0, vmax=1.42, rasterized=True)
    ids = arrays["aa_center_atom_indices"]
    good = arrays["aa_center_valid"] == 1
    axes[1].scatter(*xy[ids[good]].T, s=30, facecolors="none", edgecolors="red", label="Valid AA centers")
    axes[1].set_title("AA distance and domain centers")
    fig.colorbar(mappable, ax=axes[1], label=r"$d_{AA}$ (Å)")
    for ax in axes:
        ax.set_aspect("equal")
        ax.set_xlabel("x (Å)")
        ax.set_ylabel("y (Å)")
    fig.suptitle(f"Rigid TBG: {summary['theta_deg']:g}°, {summary['total_atoms']:,} atoms, {summary['device']}")
    fig.savefig(path, dpi=180)
    plt.close(fig)


def figure3(angle_rows, size_rows, path, label):
    fig, axes = plt.subplots(1, 2, figsize=(10, 4.5), constrained_layout=True)
    for ax, rows, key, xlabel in zip(axes, [angle_rows, size_rows], ["theta_deg", "total_atoms"], ["Twist angle (degrees)", "Total atoms in both layers (millions)"]):
        x = np.array([float(r[key]) for r in rows])
        if key == "total_atoms":
            x /= 1e6
        theory = np.array([float(r["theory_A"]) for r in rows])
        ax.plot(x, theory, "k--", label="Theory")
        inset = ax.inset_axes([.56, .48 if key == "theta_deg" else .12, .40, .42])
        for name, color, marker in [("Lmin_A", "#008b8b", "o"), ("Lave_A", "#45217b", "^")]:
            values = np.array([float(r[name]) for r in rows])
            ax.plot(x, values, marker + "-", color=color, markersize=3, label=name.split("_")[0])
            error = 100 * abs(values - theory) / theory
            inset.plot(x, error, marker + "-", color=color, markersize=2, linewidth=.7)
        inset.set_ylabel("Error (%)", fontsize=8)
        inset.tick_params(labelsize=7)
        inset.set_ylim(bottom=0)
        ax.set_xlabel(xlabel)
        ax.set_ylabel("Length (Å)")
    axes[0].legend(fontsize=8, loc="upper center", ncol=3)
    fig.suptitle(f"Fig. 3 — {label}")
    fig.savefig(path, dpi=200)
    plt.close(fig)


def figure4(rows, path, label):
    devices = list(dict.fromkeys(r["device"] for r in rows))
    fig, axes = plt.subplots(1, 2, figsize=(10, 4.3), constrained_layout=True)
    cpu = {int(r["total_atoms"]): r for r in rows if r["device"] == "cpu"}
    for device in devices:
        values = sorted([r for r in rows if r["device"] == device], key=lambda r: int(r["total_atoms"]))
        x = np.array([int(r["total_atoms"]) for r in values])
        median = np.array([float(r["median_ms"]) for r in values])
        axes[1].plot(x/1e6, median, "o-", label=values[0].get("device_name", device), markersize=4)
        axes[1].fill_between(x/1e6, [float(r["p10_ms"]) for r in values], [float(r["p90_ms"]) for r in values], alpha=.15)
        if device != "cpu" and all(int(n) in cpu for n in x):
            speedup = [float(cpu[int(n)]["median_ms"]) / t for n, t in zip(x, median)]
            axes[0].plot(x/1e6, speedup, "o-", label=device, markersize=4)
    if len(devices) < 2 or not cpu:
        axes[0].text(.5, .5, "Speedup requires CPU and CUDA measurements", ha="center", va="center", wrap=True, transform=axes[0].transAxes)
    axes[0].set_ylabel("CPU median / GPU median")
    axes[1].set_yscale("log")
    axes[1].set_ylabel("Completed calculation latency (ms)")
    axes[1].legend(fontsize=8)
    for ax in axes:
        ax.set_xlabel("Total atoms in both layers (millions)")
        ax.grid(alpha=.15)
    fig.suptitle(f"Fig. 4 — {label}")
    fig.savefig(path, dpi=200)
    plt.close(fig)
