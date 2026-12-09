"""Tests for the binodal spline and deviation analysis."""

import numpy as np

from ternary_lle.analysis import deviation_to_curve, fit_binodal, rmsd
from ternary_lle.io import load_compositions


def _curve():
    binodal, _ = load_compositions("data/veriler.xlsx")
    return binodal, fit_binodal(binodal)


def test_spline_stays_on_simplex_and_interpolates_data():
    binodal, curve = _curve()
    np.testing.assert_allclose(curve.sample(300).sum(axis=1), 100.0)
    dist, _ = deviation_to_curve(binodal, curve)
    assert dist.max() < 1e-4  # wt%


def test_point_on_curve_has_zero_deviation():
    _, curve = _curve()
    on_curve = curve(np.array([0.123, 0.5, 0.87]))
    dist, nearest = deviation_to_curve(on_curve, curve)
    np.testing.assert_allclose(dist, 0.0, atol=1e-6)
    np.testing.assert_allclose(nearest, on_curve, atol=1e-5)


def test_offset_point_recovers_offset_distance():
    _, curve = _curve()
    # Shift a curve point along the in-plane normal by a known amount.
    u = 0.4
    p, q = curve(u - 1e-4)[0], curve(u + 1e-4)[0]
    tangent = (q - p) / np.linalg.norm(q - p)
    plane_normal = np.ones(3) / np.sqrt(3)
    normal = np.cross(plane_normal, tangent)
    shifted = curve(u)[0] + 2.0 * normal
    dist, _ = deviation_to_curve(shifted, curve)
    np.testing.assert_allclose(dist, 2.0, rtol=1e-3)


def test_rmsd():
    assert rmsd(np.array([3.0, 4.0])) == np.sqrt(12.5)
