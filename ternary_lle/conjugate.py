"""Tie-line interpolation, plait-point estimate and conjugate curve.

Measured tie-line ends are projected onto the binodal spline, so each
tie-line becomes a pair of curve parameters ``(s_left, s_right)``. Here ``s``
runs along the binodal from the right-corner end (``s = 0``) to the
left-corner end (``s = 1``); the left-rich phase has the larger ``s``.

* **Plait point.** As tie-lines shrink, their two ends meet at the plait
  point. The midpoint ``(s_left + s_right) / 2`` is fitted against the
  half-length ``(s_left - s_right) / 2`` (quadratic for four or more
  tie-lines, linear otherwise) and evaluated at zero length.
* **Interpolation.** ``s_right`` is a monotone PCHIP function of ``s_left``
  through the measured tie-lines and the plait point, where both ends
  coincide. Beyond the last measured tie-line towards the left corner it is
  extended linearly.
* **Conjugate curve** (the variant that lies inside the triangle): for a
  tie-line with ends L and R, a line through L parallel to the base (constant
  solute) meets a line through R parallel to the left edge (constant right
  component) at ``(L[0], 100 - L[0] - R[2], R[2])``. Evaluated along the
  interpolated tie-lines, this gives a curve through the measured conjugate
  points that meets the binodal at the plait point.

Composition columns are (top, left, right) = (solute, left solvent, right
solvent), in mass percent.
"""

from __future__ import annotations

import warnings
from collections.abc import Sequence
from dataclasses import dataclass

import numpy as np
from scipy.interpolate import PchipInterpolator

from ternary_lle.analysis import BinodalSpline, project_to_curve

TOP, LEFT, RIGHT = 0, 1, 2


def orient_tielines(
    tielines: Sequence[tuple[np.ndarray, np.ndarray]],
) -> list[tuple[np.ndarray, np.ndarray]]:
    """Return each tie-line as ``(left-rich end, right-rich end)``."""
    return [(a, b) if a[LEFT] - a[RIGHT] >= b[LEFT] - b[RIGHT] else (b, a) for a, b in tielines]


def conjugate_points(tielines: Sequence[tuple[np.ndarray, np.ndarray]]) -> np.ndarray:
    """Conjugate-curve points of measured tie-lines (inside construction)."""
    pts = [(l[TOP], 100.0 - l[TOP] - r[RIGHT], r[RIGHT]) for l, r in orient_tielines(tielines)]
    return np.array(pts, dtype=float).reshape(-1, 3)


@dataclass(frozen=True)
class Branches:
    """The binodal split at its apex (highest solute content) into two branches.

    Used by free mode only. ``left`` is rich in the left-corner component,
    ``right`` in the right-corner component; each runs from the edge of the
    triangle towards the apex.
    """

    left: np.ndarray
    right: np.ndarray


def split_branches(curve: BinodalSpline, n: int = 1500) -> Branches:
    """Sample the binodal and split it at the point of maximum solute content."""
    pts = curve.sample(n)
    apex = int(np.argmax(pts[:, TOP]))
    a, b = pts[: apex + 1], pts[apex:]
    if a[:, LEFT].mean() > b[:, LEFT].mean():
        return Branches(left=a, right=b[::-1])
    return Branches(left=b[::-1], right=a)


@dataclass(frozen=True)
class TielineModel:
    """Tie-lines interpolated along the binodal and anchored at the plait point."""

    curve: BinodalSpline
    left_is_u1: bool        # True if the left-corner end of the binodal is at u = 1
    s_left: np.ndarray      # measured tie-lines, sorted by s_left (ascending)
    s_right: np.ndarray
    s_plait: float

    def at(self, s: np.ndarray | float) -> np.ndarray:
        """Binodal compositions at parameter ``s`` (0 = right end, 1 = left end)."""
        s = np.clip(np.atleast_1d(np.asarray(s, dtype=float)), 0.0, 1.0)
        return self.curve(s if self.left_is_u1 else 1.0 - s)

    @property
    def plait_point(self) -> np.ndarray:
        """Estimated plait-point composition."""
        return self.at(self.s_plait)[0]

    def right_of(self, s_left: np.ndarray | float) -> np.ndarray:
        """Parameter of the conjugate right-rich end for left-rich ends at ``s_left``."""
        s = np.atleast_1d(np.asarray(s_left, dtype=float))
        x = np.r_[self.s_plait, self.s_left]
        y = np.r_[self.s_plait, self.s_right]
        inside = PchipInterpolator(x, y, extrapolate=False)(s) if len(x) > 2 else np.interp(s, x, y)
        slope = (y[-1] - y[-2]) / (x[-1] - x[-2])
        return np.where(s > x[-1], y[-1] + slope * (s - x[-1]), inside)

    def is_extrapolated(self, s_left: np.ndarray | float) -> np.ndarray:
        """True outside the measured tie-lines (towards the plait point or the left corner)."""
        s = np.atleast_1d(np.asarray(s_left, dtype=float))
        return (s < self.s_left[0]) | (s > self.s_left[-1])

    def tieline(self, s_left: np.ndarray | float) -> tuple[np.ndarray, np.ndarray]:
        """Left-rich and right-rich end compositions for left ends at ``s_left``."""
        return self.at(s_left), self.at(self.right_of(s_left))

    def conjugate_curve(self, n: int = 300) -> tuple[np.ndarray, np.ndarray]:
        """Conjugate-curve points from the plait point to the last valid tie-line.

        Returns ``(points, extrapolated)``; the first point is the plait point.
        """
        s = np.linspace(self.s_plait, 1.0, n)
        s = s[self.right_of(s) >= 0.0]
        left, right = self.tieline(s)
        pts = np.column_stack([left[:, TOP], 100.0 - left[:, TOP] - right[:, RIGHT], right[:, RIGHT]])
        return pts, self.is_extrapolated(s)


def estimate_plait(s_left: np.ndarray, s_right: np.ndarray) -> float:
    """Extrapolate tie-line midpoints to zero length (all in binodal parameter ``s``)."""
    mid, half = (s_left + s_right) / 2.0, (s_left - s_right) / 2.0
    deg = 2 if len(mid) >= 4 else 1
    s_p = float(np.polyval(np.polyfit(half, mid, deg), 0.0))
    lo, hi = float(np.max(s_right)), float(np.min(s_left))
    if not lo < s_p < hi:
        warnings.warn(
            "estimated plait point falls outside the shortest measured tie-line; using its midpoint",
            UserWarning,
            stacklevel=2,
        )
        s_p = (lo + hi) / 2.0
    return s_p


def fit_tieline_model(
    curve: BinodalSpline, tielines: Sequence[tuple[np.ndarray, np.ndarray]]
) -> TielineModel:
    """Project measured tie-lines onto the binodal and build the interpolation model."""
    oriented = orient_tielines(tielines)
    if len(oriented) < 2:
        raise ValueError("tie-line interpolation needs at least two measured tie-lines")
    left_is_u1 = curve(1.0)[0, LEFT] > curve(0.0)[0, LEFT]

    def s_of(points: np.ndarray) -> np.ndarray:
        u, _, _ = project_to_curve(points, curve)
        return u if left_is_u1 else 1.0 - u

    s_l = s_of(np.array([l for l, _ in oriented]))
    s_r = s_of(np.array([r for _, r in oriented]))
    if np.any(s_r >= s_l):
        raise ValueError("a tie-line's ends are on the wrong sides of the binodal")
    order = np.argsort(s_l)
    s_l, s_r = s_l[order], s_r[order]
    if np.any(np.diff(s_l) <= 0):
        raise ValueError("two tie-lines end at the same binodal point")
    return TielineModel(curve, bool(left_is_u1), s_l, s_r, estimate_plait(s_l, s_r))


@dataclass(frozen=True)
class TielineTable:
    """Interpolated tie-lines for a dense set of left-rich end points.

    ``valid`` is False where the right-rich end would fall beyond the binodal;
    ``extrapolated`` marks tie-lines outside the range of the measured ones.
    """

    left_end: np.ndarray
    right_end: np.ndarray
    valid: np.ndarray
    extrapolated: np.ndarray


def interpolate_tielines(model: TielineModel, n: int = 400) -> TielineTable:
    """Tie-lines from ``n`` left-rich end points between the plait point and the left end."""
    s = np.linspace(model.s_plait, 1.0, n + 1)[1:]
    valid = model.right_of(s) >= 0.0
    left, right = model.tieline(s)
    return TielineTable(left, right, valid, model.is_extrapolated(s))
