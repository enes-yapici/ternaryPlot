"""Ternary diagram drawing with mpltern."""

from __future__ import annotations

from collections.abc import Sequence

import matplotlib.pyplot as plt
import mpltern  # noqa: F401  (registers the "ternary" projection)
import numpy as np
from matplotlib.figure import Figure


def plot_ternary(
    binodal: np.ndarray,
    axis_labels: Sequence[str],
    lab: np.ndarray | None = None,
    binodal_label: str = "Binodal (literature)",
    lab_label: str = "Lab data",
) -> Figure:
    """Draw the binodal curve and optional lab points on a ternary diagram.

    Compositions are ``(n, 3)`` arrays in mass percent, ordered as
    (top, left, right) corner components, matching ``axis_labels``.
    """
    fig = plt.figure(figsize=(7, 6.5))
    ax = fig.add_subplot(projection="ternary", ternary_sum=100.0)
    ax.grid(lw=0.3, color="0.6")

    ax.plot(*binodal.T, color="k", lw=1.0, label=f"{binodal_label} curve")
    ax.scatter(*binodal.T, s=18, color="k", label=binodal_label, zorder=3)
    if lab is not None:
        ax.scatter(*lab.T, s=30, color="tab:red", alpha=0.8, label=lab_label, zorder=4)

    ax.set_tlabel(axis_labels[0])
    ax.set_llabel(axis_labels[1])
    ax.set_rlabel(axis_labels[2])
    ax.legend(loc="upper left", bbox_to_anchor=(0.0, 1.05), fontsize=8)
    return fig
