"""Ternary liquid-liquid equilibrium (LLE) plotting and analysis tools."""

from ternary_lle.analysis import BinodalSpline, deviation_to_curve, fit_binodal, rmsd
from ternary_lle.io import load_compositions, load_tielines, normalize_to_percent

__all__ = [
    "BinodalSpline",
    "deviation_to_curve",
    "fit_binodal",
    "load_compositions",
    "load_tielines",
    "normalize_to_percent",
    "rmsd",
]

__version__ = "0.1.0"
