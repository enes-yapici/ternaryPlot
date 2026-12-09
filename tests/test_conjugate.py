"""Tests for tie-line interpolation, the plait-point estimate and the conjugate curve."""

import numpy as np
import pytest

from ternary_lle.analysis import fit_binodal, project_to_curve
from ternary_lle.conjugate import (
    conjugate_points,
    fit_tieline_model,
    interpolate_tielines,
    orient_tielines,
    split_branches,
)
from ternary_lle.io import load_compositions, load_tielines


@pytest.fixture(scope="module")
def system():
    binodal, _ = load_compositions("data/veriler.xlsx")
    curve = fit_binodal(binodal)
    tielines = orient_tielines(load_tielines("data/tielines_298K.csv"))
    return curve, tielines, fit_tieline_model(curve, tielines)


def _s(model, point):
    u, _, _ = project_to_curve(np.atleast_2d(point), model.curve)
    return u if model.left_is_u1 else 1.0 - u


def test_conjugate_point_keeps_solute_and_right_contents():
    a, b = np.array([20.0, 77.0, 3.0]), np.array([12.0, 8.0, 80.0])
    # Solute from the left-rich end, right component from the right-rich end;
    # the order of the pair should not matter.
    np.testing.assert_allclose(conjugate_points([(b, a)]), [[20.0, 0.0, 80.0]])


def test_plait_point_lies_between_the_shortest_tieline_ends(system):
    _, tielines, model = system
    s_left, s_right = model.s_left[0], model.s_right[0]  # shortest measured tie-line
    assert s_right < model.s_plait < s_left
    # Both ends coincide at the plait point.
    assert model.right_of(model.s_plait)[0] == pytest.approx(model.s_plait)


def test_conjugate_curve_meets_binodal_at_plait_and_passes_measured_points(system):
    curve, tielines, model = system
    pts, extrapolated = model.conjugate_curve()
    np.testing.assert_allclose(pts[0], model.plait_point, atol=1e-6)
    _, dist, _ = project_to_curve(pts[:1], curve)
    assert dist[0] < 1e-6
    assert extrapolated[0]  # between the plait point and the shortest tie-line
    gaps = [np.linalg.norm(pts - p, axis=1).min() for p in conjugate_points(tielines)]
    assert max(gaps) < 2.0  # wt%; measured ends are not exactly on the binodal


def test_mapping_passes_through_projected_measured_tielines(system):
    _, _, model = system
    np.testing.assert_allclose(model.right_of(model.s_left), model.s_right, atol=1e-9)
    assert not model.is_extrapolated(model.s_left).any()


def test_leave_one_out_interior_tielines(system):
    curve, tielines, _ = system
    errors = []
    for i in range(1, len(tielines) - 1):  # interior tie-lines only
        model = fit_tieline_model(curve, tielines[:i] + tielines[i + 1:])
        left, right = tielines[i]
        predicted = model.tieline(_s(model, left))[1][0]
        errors.append(np.linalg.norm(predicted - right))
    assert np.median(errors) < 2.0  # wt%
    assert max(errors) < 4.0


def test_interpolated_tielines_end_on_the_binodal(system):
    _, _, model = system
    table = interpolate_tielines(model)
    ok = table.valid
    assert ok.sum() > 0.8 * len(ok)
    np.testing.assert_allclose(table.right_end[ok].sum(axis=1), 100.0, atol=1e-6)
    assert np.all(table.right_end[ok, 1] < table.left_end[ok, 1])


def test_needs_two_tielines(system):
    curve, tielines, _ = system
    with pytest.raises(ValueError):
        fit_tieline_model(curve, tielines[:1])


def test_free_mode_branches_meet_at_the_apex(system):
    curve, _, _ = system
    branches = split_branches(curve)
    assert branches.left[:, 1].mean() > branches.right[:, 1].mean()
    np.testing.assert_allclose(branches.left[-1], branches.right[-1])
