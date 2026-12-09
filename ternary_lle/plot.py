"""Ternary diagram drawing with mpltern."""

from __future__ import annotations

from collections.abc import Sequence

import matplotlib.pyplot as plt
import mpltern  # noqa: F401  (registers the "ternary" projection)
import numpy as np
from matplotlib.figure import Figure

from ternary_lle.analysis import BinodalSpline


def make_title(title: str | None, temperature: str | None) -> str | None:
    """Combine an optional system name and temperature into a figure title."""
    if title and temperature:
        return f"{title} at {temperature}"
    if temperature:
        return f"T = {temperature}"
    return title or None


def _region_label_positions(curve_pts: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Pick label positions inside (two-phase) and above (one-phase) the binodal.

    The binodal ends on the edge where component 1 (top corner) is zero, so the
    two-phase region lies between the curve and that edge. The inside label
    sits halfway between the curve's apex and the edge; the outside label sits
    halfway between the apex and the top corner.
    """
    apex = curve_pts[np.argmax(curve_pts[:, 0])]
    base = np.array([0.0, apex[1], apex[2]])
    base *= 100.0 / base.sum()
    inside = 0.55 * base + 0.45 * apex
    top = np.array([100.0, 0.0, 0.0])
    outside = 0.5 * apex + 0.5 * top
    return inside, outside


def plot_ternary(
    binodal: np.ndarray,
    axis_labels: Sequence[str],
    curve: BinodalSpline | None = None,
    lab: np.ndarray | None = None,
    tielines: Sequence[tuple[np.ndarray, np.ndarray]] | None = None,
    rmsd_value: float | None = None,
    title: str | None = None,
    binodal_label: str = "Binodal (literature)",
    lab_label: str = "Lab data",
) -> Figure:
    """Draw a ternary LLE diagram.

    All compositions are ``(n, 3)`` arrays in mass percent, ordered as
    (top, left, right) corner components to match ``axis_labels``. If
    ``curve`` is given, the smooth spline is drawn and the two-phase region
    is shaded; otherwise the binodal points are joined with straight lines.
    """
    fig = plt.figure(figsize=(7, 6.5))
    ax = fig.add_subplot(projection="ternary", ternary_sum=100.0)
    ax.grid(lw=0.3, color="0.75")
    ax.set_axisbelow(True)

    curve_pts = curve.sample(500) if curve is not None else binodal
    curve_pts = np.clip(curve_pts, 0.0, 100.0)

    if curve is not None:
        ax.fill(*curve_pts.T, color="tab:blue", alpha=0.12, lw=0, label="Two-phase region")
        inside, outside = _region_label_positions(curve_pts)
        ax.text(*inside, "two-phase", ha="center", va="center", fontsize=10,
                style="italic", color="tab:blue",
                bbox=dict(boxstyle="round,pad=0.2", fc="white", ec="none", alpha=0.7))
        ax.text(*outside, "one-phase", ha="center", va="center", fontsize=10,
                style="italic", color="0.35")

    ax.plot(*curve_pts.T, color="k", lw=1.2, label="Binodal curve (spline)" if curve else "Binodal curve")
    ax.scatter(*binodal.T, s=22, marker="o", facecolor="white", edgecolor="k", lw=1.0,
               label=binodal_label, zorder=3)

    if tielines:
        for k, (a, b) in enumerate(tielines):
            pair = np.vstack([a, b])
            ax.plot(*pair.T, color="tab:green", lw=1.0, ls="--",
                    label="Tie-lines" if k == 0 else None, zorder=2)
            ax.scatter(*pair.T, s=16, color="tab:green", zorder=3)

    if lab is not None:
        ax.scatter(*lab.T, s=34, marker="D", color="tab:red", alpha=0.85, label=lab_label, zorder=4)

    ax.set_tlabel(axis_labels[0])
    ax.set_llabel(axis_labels[1])
    ax.set_rlabel(axis_labels[2])
    ax.legend(loc="upper left", bbox_to_anchor=(-0.05, 1.08), fontsize=8, frameon=False)

    if rmsd_value is not None:
        ax.text(0.98, 1.0, f"Lab vs. binodal RMSD = {rmsd_value:.2f} wt%",
                transform=ax.transAxes, ha="right", va="top", fontsize=8,
                bbox=dict(boxstyle="round,pad=0.3", fc="white", ec="0.7"))

    if title:
        fig.suptitle(title, fontsize=12)
    return fig
