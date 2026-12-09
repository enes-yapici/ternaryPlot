"""Reading composition tables from Excel/CSV and normalising them to mass percent."""

from __future__ import annotations

import re
import warnings
from pathlib import Path

import numpy as np
import pandas as pd

#: Relative deviation of a row sum from its expected total (100 % or 1) above
#: which a warning is emitted, e.g. 0.01 -> rows summing to < 99 or > 101 %.
SUM_TOLERANCE = 0.01

PAIR_COLUMN = "pair_id"


def clean_column_name(name: object) -> str:
    """Collapse line breaks and repeated whitespace in a column header."""
    return re.sub(r"\s+", " ", str(name)).strip()


def read_table(path: str | Path) -> pd.DataFrame:
    """Read the first sheet of an ``.xlsx``/``.xls`` file or a ``.csv`` file."""
    path = Path(path)
    suffix = path.suffix.lower()
    if suffix in {".xlsx", ".xlsm", ".xls"}:
        df = pd.read_excel(path)
    elif suffix == ".csv":
        df = pd.read_csv(path)
    else:
        raise ValueError(f"Unsupported file type '{suffix}' for {path} (use .xlsx or .csv)")
    df.columns = [clean_column_name(c) for c in df.columns]
    return df


def normalize_to_percent(
    values: np.ndarray, source: str = "data", tolerance: float = SUM_TOLERANCE
) -> np.ndarray:
    """Scale each row so that its components sum to 100.

    Inputs may be given either as fractions (rows sum to ~1) or as percentages
    (rows sum to ~100); the scale is inferred from the median row sum. Rows
    whose sum deviates from the expected total by more than ``tolerance``
    (relative) trigger a :class:`UserWarning` before being normalised.
    """
    values = np.asarray(values, dtype=float)
    if values.ndim != 2 or values.shape[1] != 3:
        raise ValueError(f"{source}: expected 3 composition columns, got shape {values.shape}")
    if np.isnan(values).any():
        raise ValueError(f"{source}: composition table contains empty or non-numeric cells")
    if (values < 0).any():
        raise ValueError(f"{source}: composition table contains negative values")

    sums = values.sum(axis=1)
    if (sums <= 0).any():
        raise ValueError(f"{source}: a row has a non-positive total")

    expected = 1.0 if np.median(sums) < 10 else 100.0
    unit = "fraction" if expected == 1.0 else "percent"
    for i in np.flatnonzero(np.abs(sums / expected - 1.0) > tolerance):
        warnings.warn(
            f"{source}: row {i} sums to {sums[i]:g} (expected ~{expected:g} for {unit} "
            "input); it will be renormalised to 100 %",
            UserWarning,
            stacklevel=2,
        )
    return values / sums[:, None] * 100.0


def _composition_frame(df: pd.DataFrame, source: str) -> pd.DataFrame:
    """Return the first three numeric columns (excluding ``pair_id``), blank rows dropped."""
    numeric = df.drop(columns=[PAIR_COLUMN], errors="ignore").select_dtypes("number")
    if numeric.shape[1] < 3:
        raise ValueError(f"{source}: need at least 3 numeric composition columns")
    return numeric.iloc[:, :3].dropna(how="all")


def load_compositions(path: str | Path) -> tuple[np.ndarray, list[str]]:
    """Load a 3-component composition table.

    Returns an ``(n, 3)`` array in mass percent (rows sum to 100) and the
    cleaned names of the three composition columns. The first three numeric
    columns (excluding ``pair_id``) are taken as the components.
    """
    comp = _composition_frame(read_table(path), str(path))
    if comp.empty:
        raise ValueError(f"{path}: no composition rows found")
    return normalize_to_percent(comp.to_numpy(), source=str(path)), list(comp.columns)


def load_tielines(path: str | Path) -> list[tuple[np.ndarray, np.ndarray]]:
    """Load conjugate phase compositions and return them as tie-line pairs.

    The file has one row per phase: three composition columns plus a
    ``pair_id`` column; rows sharing a ``pair_id`` are conjugate phases.
    Each returned tuple holds the two end-point compositions in mass percent.
    Rows with empty compositions are skipped (as in the blank template).
    """
    df = read_table(path)
    if PAIR_COLUMN not in df.columns:
        raise ValueError(f"{path}: tie-line file needs a '{PAIR_COLUMN}' column")
    comp = _composition_frame(df, str(path))
    if comp.empty:
        warnings.warn(f"{path}: no tie-line compositions filled in; skipping tie-lines",
                      UserWarning, stacklevel=2)
        return []
    values = normalize_to_percent(comp.to_numpy(), source=str(path))
    ids = df.loc[comp.index, PAIR_COLUMN].to_numpy()

    pairs: list[tuple[np.ndarray, np.ndarray]] = []
    for pid in pd.unique(ids):
        rows = values[ids == pid]
        if len(rows) != 2:
            raise ValueError(f"{path}: pair_id {pid!r} has {len(rows)} rows, expected 2")
        pairs.append((rows[0], rows[1]))
    return pairs
