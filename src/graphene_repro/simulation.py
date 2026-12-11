"""Instance adapter around the paper's unchanged Warp calculation pipeline."""

import math
import threading
from contextlib import contextmanager

import numpy as np
import warp as wp

from . import _backend as core

_lock = threading.RLock()


def resolve_device(device):
    wp.init()
    if device == "auto":
        return "cuda:0" if wp.is_cuda_available() else "cpu"
    try:
        selected = wp.get_device(device)
    except (RuntimeError, ValueError) as exc:
        raise ValueError(f"Device {device!r} is unavailable. Use --device cpu, or check the NVIDIA driver.") from exc
    if selected.is_cuda and not wp.is_cuda_available():
        raise ValueError("CUDA is unavailable. Use --device cpu, or check the NVIDIA driver.")
    return selected.alias


def validate_angle(theta):
    if not math.isfinite(theta) or not 0 <= theta <= 30:
        raise ValueError("Twist angle must be finite and between 0 and 30 degrees; paper validation covers 0.5 to 3.")


class Simulation:
    """One finite hexagonal bilayer. Calls on different instances are serialized.

    Coordinates and distances use angstroms. The backend's lattice-index table
    is sized for 0 <= theta <= 30 degrees. Only rigid, defect-free bilayers are
    supported. Six valid neighboring AA domains are required for a length.
    """

    def __init__(self, shell_radius=64, device="auto"):
        if isinstance(shell_radius, bool) or not isinstance(shell_radius, int) or shell_radius < 0:
            raise ValueError("shell_radius must be a nonnegative integer")
        self.device = resolve_device(device)
        self.runtime = core.RuntimeState()
        self.state = None
        with self._activate():
            core.create_graphene_state(shell_radius)
            self.state = core.STATE
            core.initialize_graphene()
            core.calculate(0.0)
            wp.synchronize_device(self.device)

    @contextmanager
    def _activate(self):
        # Binding happens outside benchmark timing, preserving core.calculate's scope.
        with _lock:
            previous = core.STATE, core.RUNTIME, core.DEVICE
            core.STATE, core.RUNTIME, core.DEVICE = self.state, self.runtime, self.device
            try:
                yield core
            finally:
                core.STATE, core.RUNTIME, core.DEVICE = previous

    def update(self, theta):
        theta = float(theta)
        validate_angle(theta)
        with self._activate():
            core.calculate(theta)

    def summary(self):
        with self._activate():
            s = self.state
            count = int(s.center_l_neighbor_count.numpy()[0])
            theory = self.runtime.moire_period
            minimum = float(s.min_l.numpy()[0]) if count == 6 else None
            average = float(s.avg_l.numpy()[0]) if count == 6 else None
            labels = s.stacking_types.numpy()
            return {
                "device": self.device,
                "shell_radius": s.shell_radius,
                "theta_deg": self.runtime.theta_deg,
                "atoms_per_layer": s.atom_count,
                "total_atoms": 2 * s.atom_count,
                "bonds_per_layer": int(s.bond_counter.numpy()[0]),
                "stacking_counts_per_layer": dict(zip(("AA", "AB", "BA"), map(int, np.bincount(labels, minlength=3)))),
                "aa_domains": int(s.aa_center_count.numpy()[0]),
                "central_aa_atoms": int(s.center_aa_cluster_size.numpy()[0]),
                "valid_neighbors": count,
                "length_available": count == 6,
                "theory_A": theory if math.isfinite(theory) else None,
                "Lmin_A": minimum,
                "Lave_A": average,
                "error_min_pct": 100 * abs(minimum - theory) / theory if minimum is not None else None,
                "error_ave_pct": 100 * abs(average - theory) / theory if average is not None else None,
                "lattice_collisions": int(s.aa_lattice_collision_count.numpy()[0]),
                "lattice_out_of_bounds": int(s.aa_lattice_oob_count.numpy()[0]),
            }

    def arrays(self):
        with self._activate():
            s = self.state
            count = int(s.aa_center_count.numpy()[0])
            return {
                "bottom_positions_A": s.bottom_positions.numpy().copy(),
                "top_positions_A": s.top_positions.numpy().copy(),
                "stacking_labels": s.stacking_types.numpy().copy(),
                "registry_distances_A": np.column_stack([s.d_aa.numpy(), s.d_ab.numpy(), s.d_ba.numpy()]),
                "aa_center_atom_indices": s.aa_center_indices.numpy()[:count].copy(),
                "aa_center_valid": s.aa_is_valid.numpy()[:count].copy(),
            }

