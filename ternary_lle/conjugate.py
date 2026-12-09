"""Conjugate-curve interpolation of tie-lines.

Graphical construction (e.g. Treybal, *Mass-Transfer Operations*), in the
variant whose conjugate curve lies inside the triangle: for each measured
tie-line, draw a line through the end point rich in the *left* component
parallel to the base of the triangle, and a line through the end point rich
in the *right* component parallel to the left edge. Their intersections form
the conjugate curve. Reversing the construction from any point on the left
branch of the binodal gives an interpolated tie-line.

A line parallel to the base keeps the top component (the solute) constant,
and a line parallel to the left edge keeps the right component constant. So
the conjugate point of a tie-line with ends L and R has the composition
``(L[0], 100 - L[0] - R[2], R[2])``. The conjugate curve is therefore the
mapping ``L[0] -> R[2]`` (solute in the left-rich phase -> right component in
the right-rich phase), interpolated here with a monotone PCHIP spline and
extended linearly beyond the measured tie-lines.

Composition columns are (top, left, right) = (solute, left solvent, right
solvent), in mass percent.
"""

from __future__ import annotations

from collections.abc import Sequence
from dataclasses import dataclass

import numpy as np
from scipy.interpolate import PchipInterpolator

from ternary_lle.analysis import BinodalSpline

TOP, LEFT, RIGHT = 0, 1, 2


@dataclass(frozen=True)
class Branches:
    """The binodal split at its apex (highest solute content) into two branches.

    ``left`` is rich in the left-corner component, ``right`` in the
    right-corner component. Each is an ``(n, 3)`` array ordered from the
    edge of the triangle towards the apex.
    """

    left: np.ndarray
    right: np.ndarray


def split_branches(curve: BinodalSpline, n: int = 1500) -> Branches:
    """Sample the binodal and split it at the point of maximum solute content."""
    pts = curve.sample(n)
    apex = int(np.argmax(pts[:, 0]))
    a, b = pts[: apex + 1], pts[apex:]
    if a[:, LEFT].mean() > b[:, LEFT].mean():
        left, right = a, b[::-1]
    else:
        left, right = b[::-1], a
    return Branches(left=left, right=right)


def orient_tielines(
    tielines: Sequence[tuple[np.ndarray, np.ndarray]],
) -> list[tuple[np.ndarray, np.ndarray]]:
    """Return each tie-line as ``(left-rich end, right-rich end)``."""
    return [(a, b) if a[LEFT] - a[RIGHT] >= b[LEFT] - b[RIGHT] else (b, a) for a, b in tielines]


def conjugate_points(tielines: Sequence[tuple[np.ndarray, np.ndarray]]) -> np.ndarray:
    """Conjugate-curve points of measured tie-lines."""
    pts = [(l[TOP], 100.0 - l[TOP] - r[RIGHT], r[RIGHT]) for l, r in orient_tielines(tielines)]
    return np.array(pts, dtype=float).reshape(-1, 3)


@dataclass(frozen=True)
class ConjugateCurve:
    """Maps the solute content of a left-branch point to the right-component
    content of its conjugate right-branch point."""

    x: np.ndarray  # solute contents of the left ends of measured tie-lines (sorted)
    y: np.ndarray  # matching right-end right-component contents

    def __call__(self, solute: np.ndarray | float) -> np.ndarray:
        """Evaluate the mapping: PCHIP inside the data, linear extension outside."""
        x = np.atleast_1d(np.asarray(solute, dtype=float))
        if len(self.x) == 1:
            return np.full_like(x, self.y[0])
        if len(self.x) == 2:
            inside = np.interp(x, self.x, self.y)
        else:
            inside = PchipInterpolator(self.x, self.y, extrapolate=False)(x)
        lo_slope = (self.y[1] - self.y[0]) / (self.x[1] - self.x[0])
        hi_slope = (self.y[-1] - self.y[-2]) / (self.x[-1] - self.x[-2])
        out = np.where(x < self.x[0], self.y[0] + lo_slope * (x - self.x[0]), inside)
        return np.where(x > self.x[-1], self.y[-1] + hi_slope * (x - self.x[-1]), out)

    def is_extrapolated(self, solute: np.ndarray | float) -> np.ndarray:
        """True where the mapping is outside the range of the measured tie-lines."""
        x = np.atleast_1d(np.asarray(solute, dtype=float))
        return (x < self.x[0]) | (x > self.x[-1])

    def points(self, solute: np.ndarray) -> np.ndarray:
        """Conjugate-curve compositions for the given left-end solute contents."""
        y = self(solute)
        return np.column_stack([solute, 100.0 - solute - y, y])


def fit_conjugate(tielines: Sequence[tuple[np.ndarray, np.ndarray]]) -> ConjugateCurve:
    """Build the conjugate curve from at least two measured tie-lines."""
    cp = conjugate_points(tielines)
    if len(cp) < 2:
        raise ValueError("the conjugate curve needs at least two measured tie-lines")
    order = np.argsort(cp[:, TOP])
    x, y = cp[order, TOP], cp[order, RIGHT]
    if np.any(np.diff(x) <= 0):
        raise ValueError("two tie-lines have the same solute content in the left-rich phase")
    return ConjugateCurve(x=x, y=y)


@dataclass(frozen=True)
class TielineTable:
    """Interpolated tie-lines for a dense set of left-branch points.

    ``valid`` is False where the conjugate right-branch point would fall
    outside the binodal; ``extrapolated`` marks tie-lines outside the range
    of the measured ones.
    """

    left_end: np.ndarray
    right_end: np.ndarray
    valid: np.ndarray
    extrapolated: np.ndarray


def interpolate_tielines(
    branches: Branches, conjugate: ConjugateCurve, n: int = 400
) -> TielineTable:
    """Construct tie-lines from ``n`` evenly spaced left-branch points."""
    idx = np.linspace(0, len(branches.left) - 1, n).round().astype(int)
    left_end = branches.left[idx]
    target = conjugate(left_end[:, TOP])

    right = branches.right
    order = np.argsort(right[:, RIGHT])
    r_sorted = right[order]
    lo, hi = r_sorted[0, RIGHT], r_sorted[-1, RIGHT]
    valid = (target >= lo) & (target <= hi)
    right_end = np.column_stack(
        [np.interp(target, r_sorted[:, RIGHT], r_sorted[:, k]) for k in range(3)]
    )
    # The two ends must not cross: the right end must be poorer in the left component.
    valid &= right_end[:, LEFT] < left_end[:, LEFT]
    return TielineTable(left_end, right_end, valid, conjugate.is_extrapolated(left_end[:, TOP]))
