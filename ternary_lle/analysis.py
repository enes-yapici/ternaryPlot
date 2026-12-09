"""Binodal spline fitting and deviation analysis in mass-percent space."""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from scipy.interpolate import splev, splprep
from scipy.optimize import minimize_scalar


@dataclass(frozen=True)
class BinodalSpline:
    """Parametric B-spline through binodal compositions, parameter ``u`` in [0, 1].

    The spline is fitted in two independent coordinates (components 1 and 2);
    the third is ``100 - c1 - c2``, so every evaluated point lies on the
    composition simplex.
    """

    tck: tuple

    def __call__(self, u: np.ndarray | float) -> np.ndarray:
        """Evaluate the curve; returns an ``(len(u), 3)`` array in mass percent."""
        u = np.atleast_1d(np.asarray(u, dtype=float))
        c1, c2 = splev(u, self.tck)
        c1, c2 = np.asarray(c1), np.asarray(c2)
        return np.column_stack([c1, c2, 100.0 - c1 - c2])

    def sample(self, n: int = 400) -> np.ndarray:
        """Return ``n`` evenly spaced (in ``u``) points along the curve."""
        return self(np.linspace(0.0, 1.0, n))


def fit_binodal(points: np.ndarray, smoothing: float = 0.0, degree: int = 3) -> BinodalSpline:
    """Fit a parametric spline through ordered binodal points (mass percent).

    ``smoothing`` is ``splprep``'s ``s``: 0 interpolates every point exactly,
    larger values trade fidelity for smoothness. Points must be ordered along
    the curve (e.g. from one phase-boundary end point to the other).
    """
    points = np.asarray(points, dtype=float)
    if len(points) <= degree:
        raise ValueError(f"need more than {degree} binodal points for a degree-{degree} spline")
    keep = np.r_[True, np.any(np.diff(points, axis=0) != 0, axis=1)]  # drop consecutive duplicates
    pts = points[keep]
    tck, _ = splprep([pts[:, 0], pts[:, 1]], s=smoothing, k=degree)
    return BinodalSpline(tck)


def project_to_curve(
    points: np.ndarray, curve: BinodalSpline, n_samples: int = 2000
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Closest point on the curve to each point, in mass-% space.

    A dense sample of the curve gives a starting parameter, which is then
    refined with a bounded 1-D minimisation. Returns ``(u, distances,
    nearest)``: the curve parameters, the Euclidean distances (wt%) and the
    ``(n, 3)`` closest curve compositions.
    """
    points = np.atleast_2d(np.asarray(points, dtype=float))
    u_grid = np.linspace(0.0, 1.0, n_samples)
    grid = curve(u_grid)
    step = u_grid[1] - u_grid[0]

    params = np.empty(len(points))
    for i, p in enumerate(points):
        j = int(np.argmin(np.linalg.norm(grid - p, axis=1)))
        lo, hi = max(0.0, u_grid[j] - step), min(1.0, u_grid[j] + step)
        res = minimize_scalar(
            lambda u: float(np.linalg.norm(curve(u)[0] - p)),
            bounds=(lo, hi),
            method="bounded",
            options={"xatol": 1e-10},
        )
        params[i] = res.x
    nearest = curve(params)
    return params, np.linalg.norm(nearest - points, axis=1), nearest


def deviation_to_curve(
    points: np.ndarray, curve: BinodalSpline, n_samples: int = 2000
) -> tuple[np.ndarray, np.ndarray]:
    """Shortest Euclidean distance (mass-% units) from each point to the curve.

    Returns ``(distances, nearest)`` where ``nearest`` is the ``(n, 3)``
    array of closest curve compositions.
    """
    _, distances, nearest = project_to_curve(points, curve, n_samples)
    return distances, nearest


def rmsd(distances: np.ndarray) -> float:
    """Root-mean-square of the point-to-curve distances."""
    distances = np.asarray(distances, dtype=float)
    return float(np.sqrt(np.mean(distances**2)))
