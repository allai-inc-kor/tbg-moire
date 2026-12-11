"""Independent geometric oracle and regression checks against paper data."""

import itertools

import numpy as np
import warp as wp

from .io import reference_rows
from .simulation import Simulation, core, resolve_device

LENGTH_ATOL_A = 0.002
REGISTRY_ATOL_A = 2e-6


def registry_check(device="cpu", grid_size=300):
    """Compare all three distances with a wider Cartesian image enumeration.

    Includes the former BA counterexample, cell corners, negative cells and
    translated cells. Labels are compared only away from mathematical ties.
    """
    device = resolve_device(device)
    c = (np.arange(grid_size) + 0.5) / grid_size
    fractional = np.column_stack([x.ravel() for x in np.meshgrid(c, c)])
    extras = np.array([[1/3, .99], [0, 0], [1, 0], [0, 1], [1, 1], [2/3, 2/3], [1/3, 1/3]])
    fractional = np.vstack([fractional, extras, extras + [2, -2], extras + [-2, 2]])
    d = 1.42
    basis = np.array([[3**.5 * d, 0], [3**.5 * d/2, 1.5*d]])
    xy = fractional @ basis
    # Reference uses the actual float32 inputs, computed entirely in float64.
    raw_xy = xy.astype(np.float32)
    reference = np.full((len(xy), 3), np.inf)
    for m, n in itertools.product(range(-5, 6), repeat=2):
        for j, offset in enumerate((0, d, -d)):
            target = np.array([m, n]) @ basis + [0, offset]
            reference[:, j] = np.minimum(reference[:, j], np.linalg.norm(raw_xy.astype(float) - target, axis=1))
    inp = wp.array(raw_xy, dtype=wp.vec2, device=device)
    reduced = wp.empty(len(xy), dtype=wp.vec2, device=device)
    wp.launch(core.calculate_local_registry, len(xy), [inp, reduced, d], device=device)
    out = [wp.empty(len(xy), dtype=t, device=device) for t in [wp.float32]*3 + [wp.int32]]
    wp.launch(core.calculate_stacking, len(xy), [reduced, *out, d], device=device)
    actual = np.column_stack([a.numpy() for a in out[:3]])
    error = np.abs(actual - reference)
    non_tie = np.diff(np.sort(reference, axis=1), axis=1)[:, 0] > 2 * REGISTRY_ATOL_A
    disagreements = int(np.count_nonzero((out[-1].numpy() != reference.argmin(axis=1)) & non_tie))
    np.testing.assert_allclose(actual, reference, atol=REGISTRY_ATOL_A, rtol=0)
    if disagreements:
        raise AssertionError(f"{disagreements} registry labels differ away from ties")
    return {
        "device": device, "grid_size": grid_size, "points": len(xy),
        "max_error_AA_AB_BA_A": error.max(axis=0).tolist(),
        "absolute_tolerance_A": REGISTRY_ATOL_A,
        "label_mismatches_away_from_ties": disagreements,
        "counterexample_BA_A": float(actual[grid_size**2, 2]),
        "passed": True,
    }


def compare_lengths(actual, reference):
    if not actual["length_available"]:
        raise AssertionError(f"Six valid AA neighbors missing at s={actual['shell_radius']}, theta={actual['theta_deg']}")
    # The paper kernel rejects ambiguity in the central six-neighbor stencil.
    # Other, unused boundary domains can share a cell; global collision counts
    # are diagnostics, not a reason to reject a valid central measurement.
    if actual["lattice_out_of_bounds"]:
        raise AssertionError("Out-of-range AA lattice indices")
    np.testing.assert_allclose(
        [actual["Lmin_A"], actual["Lave_A"]],
        [float(reference["min_l"]), float(reference["avg_l"])],
        atol=LENGTH_ATOL_A, rtol=0,
    )


def smoke_check(device="cpu"):
    small = Simulation(24, device)
    small.update(1.1)
    if small.summary()["length_available"]:
        raise AssertionError("Small flake should report unavailable L, not a fabricated zero")
    sim = Simulation(64, device)
    sim.update(1.1)
    first = sim.arrays()
    result = sim.summary()
    compare_lengths(result, reference_rows("fig3_size_reference.csv")[0])
    if result["bonds_per_layer"] != 3 * 65 * (3 * 65 - 1):
        raise AssertionError("Incorrect hexagonal bond topology")
    sim.update(2.0)
    sim.update(1.1)
    np.testing.assert_array_equal(first["top_positions_A"], sim.arrays()["top_positions_A"])
    sim.update(0)
    zero = sim.summary()
    if zero["length_available"] or zero["aa_domains"] or zero["stacking_counts_per_layer"]["AA"] != zero["atoms_per_layer"]:
        raise AssertionError("Zero-angle reset retained stale domains or lengths")
    return {"device": sim.device, "reference_case": result, "zero_angle_and_small_flake": "passed", "no_rotation_drift": True}

