"""Tests for conjugate-curve tie-line interpolation."""

import numpy as np
import pytest

from ternary_lle.analysis import fit_binodal
from ternary_lle.conjugate import (
    conjugate_points,
    fit_conjugate,
    interpolate_tielines,
    orient_tielines,
    split_branches,
)
from ternary_lle.io import load_compositions, load_tielines


@pytest.fixture(scope="module")
def system():
    binodal, _ = load_compositions("data/veriler.xlsx")
    curve = fit_binodal(binodal)
    return split_branches(curve), load_tielines("data/tielines_298K.csv")


def test_conjugate_point_keeps_solute_and_right_contents():
    a, b = np.array([20.0, 77.0, 3.0]), np.array([12.0, 8.0, 80.0])
    # Solute from the left-rich end, right component from the right-rich end;
    # the order of the pair should not matter.
    np.testing.assert_allclose(conjugate_points([(b, a)]), [[20.0, 0.0, 80.0]])


def test_branches_are_split_at_the_apex(system):
    branches, _ = system
    assert branches.left[:, 1].mean() > branches.right[:, 1].mean()
    np.testing.assert_allclose(branches.left[-1], branches.right[-1])


def test_mapping_passes_through_measured_tielines(system):
    _, tielines = system
    conj = fit_conjugate(tielines)
    for left, right in orient_tielines(tielines):
        assert conj(left[0])[0] == pytest.approx(right[2])
        assert not conj.is_extrapolated(left[0])[0]


def test_leave_one_out_interior_tielines(system):
    branches, tielines = system
    oriented = orient_tielines(tielines)
    errors = []
    for i in range(1, len(oriented) - 1):  # interior tie-lines only: no extrapolation
        rest = oriented[:i] + oriented[i + 1:]
        table = interpolate_tielines(branches, fit_conjugate(rest), n=2000)
        left, right = oriented[i]
        k = np.argmin(np.linalg.norm(table.left_end - left, axis=1))
        assert table.valid[k]
        errors.append(np.linalg.norm(table.right_end[k] - right))
    # wt%; the conjugate curve is steep near the plait point, so the last one is worst.
    assert np.median(errors) < 1.5
    assert max(errors) < 7.0


def test_interpolated_tielines_end_on_the_binodal(system):
    branches, tielines = system
    table = interpolate_tielines(branches, fit_conjugate(tielines))
    ok = table.valid
    assert ok.sum() > 0.8 * len(ok)
    np.testing.assert_allclose(table.right_end[ok].sum(axis=1), 100.0, atol=1e-6)
    assert np.all(table.right_end[ok, 1] < table.left_end[ok, 1])


def test_needs_two_tielines(system):
    _, tielines = system
    with pytest.raises(ValueError):
        fit_conjugate(tielines[:1])
