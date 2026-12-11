import math

import numpy as np
import pytest

from graphene_repro.io import reference_rows, stats
from graphene_repro.simulation import Simulation
from graphene_repro.validation import registry_check, smoke_check


def test_periodic_registry_against_independent_cartesian_oracle():
    result = registry_check("cpu", grid_size=60)
    assert result["passed"]
    assert result["counterexample_BA_A"] == pytest.approx(0.8444325, abs=2e-6)


def test_reference_structure_reset_and_rotation_repeatability():
    smoke_check("cpu")


def test_instances_keep_their_own_state():
    large = Simulation(64, "cpu")
    large.update(1.1)
    expected = large.summary()
    small = Simulation(24, "cpu")
    small.update(2)
    assert large.summary() == expected
    large.update(1.1)
    assert large.summary() == expected
    assert small.summary()["shell_radius"] == 24


@pytest.mark.parametrize("angle", [-1, 30.1, math.nan, math.inf])
def test_unsupported_angles_are_rejected(angle):
    sim = Simulation(0, "cpu")
    with pytest.raises(ValueError):
        sim.update(angle)


def test_recorded_medians_and_ratios_match_raw_samples():
    raw = reference_rows("fig4_samples.csv")
    assert len(raw) == 1300
    for row in reference_rows("fig4_reference.csv"):
        radius = round(math.sqrt(int(row["total_atoms"])/12)-1)
        medians = []
        for device, key in [("cpu", "cpu_median_ms"), ("cuda:0", "gpu_median_ms")]:
            values = [float(r["ms"]) for r in raw if int(r["radius"]) == radius and r["device"] == device]
            assert len(values) == 50
            median = stats(values)["median_ms"]
            assert median == pytest.approx(float(row[key]), rel=1e-12)
            medians.append(median)
        assert medians[0]/medians[1] == pytest.approx(float(row["speedup_cpu_over_gpu"]), rel=1e-12)


def test_recorded_fig3_errors_use_theoretical_denominator():
    rows = reference_rows("fig3_angle_reference.csv")
    assert len(rows) == 31
    for key, expected in [("min_l", 5.00388639), ("avg_l", 2.06117653)]:
        errors = [100*abs(float(r[key])-float(r["theory_l"]))/float(r["theory_l"]) for r in rows]
        assert max(errors) == pytest.approx(expected, abs=1e-7)

