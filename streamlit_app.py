"""Streamlit web app: interactive ternary LLE diagram with tie-line placement.

Run locally with ``streamlit run streamlit_app.py``.
"""

from __future__ import annotations

import io
import warnings
from pathlib import Path

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt  # noqa: E402
import pandas as pd  # noqa: E402
import streamlit as st  # noqa: E402
import streamlit.components.v1 as components  # noqa: E402

from ternary_lle.analysis import deviation_to_curve, fit_binodal, rmsd  # noqa: E402
from ternary_lle.interactive import build_interactive_html  # noqa: E402
from ternary_lle.io import load_compositions, load_tielines  # noqa: E402
from ternary_lle.plot import make_title, plot_ternary  # noqa: E402

DATA = Path(__file__).parent / "data"
EXAMPLE = "Example: acetic acid / water / butyl acetate"
PLOT_HEIGHT = 680

st.set_page_config(page_title="Ternary LLE diagram", layout="wide")
st.title("Ternary liquid–liquid equilibrium diagram")
st.caption(
    "Hover over the diagram to preview a tie-line, click to add it, and download the result as CSV."
)


def load(fn, src, label: str):
    """Call a loader, show its warnings in the app and stop on errors."""
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        try:
            result = fn(src)
        except ValueError as exc:
            st.error(f"{label}: {exc}")
            st.stop()
    for w in caught:
        st.warning(f"{label}: {w.message}")
    return result


with st.sidebar:
    st.header("Data")
    source = st.radio("Source", [EXAMPLE, "Upload your own files"], label_visibility="collapsed")
    if source == EXAMPLE:
        st.caption("İnce & Kırbaşlar (2002), 298.15 K, plus the author's lab measurements.")
        binodal_src = DATA / "veriler.xlsx"
        tieline_src = DATA / "tielines_298K.csv" if st.checkbox("Measured tie-lines", True) else None
        lab_src = DATA / "labveri.xlsx" if st.checkbox("Lab data", True) else None
        default_title, default_temp = "Acetic acid – Water – Butyl acetate", "298.15 K"
    else:
        st.caption(
            "Three composition columns (top, left, right corner), as mass % or fractions; "
            ".xlsx or .csv. Binodal points must be ordered along the curve."
        )
        binodal_src = st.file_uploader("Binodal curve (required)", type=["xlsx", "csv"])
        tieline_src = st.file_uploader("Measured tie-lines (optional, with pair_id)",
                                       type=["xlsx", "csv"])
        lab_src = st.file_uploader("Lab points (optional)", type=["xlsx", "csv"])
        default_title, default_temp = "", ""

    st.header("Options")
    title = st.text_input("Title", default_title)
    temperature = st.text_input("Temperature", default_temp)
    smoothing = st.slider("Spline smoothing", 0.0, 20.0, 0.0, 0.5,
                          help="0 passes the curve through every binodal point.")

if binodal_src is None:
    st.info("Upload a binodal file in the sidebar to start.")
    st.stop()

binodal, names = load(load_compositions, binodal_src, "Binodal")
try:
    curve = fit_binodal(binodal, smoothing=smoothing)
except (ValueError, TypeError) as exc:
    st.error(f"Could not fit a spline through the binodal points: {exc}")
    st.stop()
tielines = load(load_tielines, tieline_src, "Tie-lines") if tieline_src else []
lab = load(load_compositions, lab_src, "Lab data")[0] if lab_src else None
full_title = make_title(title or None, temperature or None)

if len(tielines) >= 2:
    st.success(
        f"Conjugate-curve mode: tie-lines are interpolated from {len(tielines)} measured ones."
    )
else:
    st.info(
        "Free mode: give at least two measured tie-lines to interpolate with the conjugate curve. "
        "Until then, place tie-lines by hand: click one branch of the binodal, then the other. "
        "These are your own estimate, not a calculation."
    )

html = build_interactive_html(binodal, curve, names, tielines=tielines, lab=lab,
                              title=full_title, height=PLOT_HEIGHT)
components.html(html, height=PLOT_HEIGHT + 20)

col1, col2 = st.columns(2)
with col1:
    if lab is not None:
        st.subheader("Lab points vs. binodal")
        dist, nearest = deviation_to_curve(lab, curve)
        short = [n.split("(")[0].strip() for n in names]
        table = pd.DataFrame(lab, columns=[f"{s} (lab)" for s in short])
        table["deviation (wt%)"] = dist
        st.dataframe(table.round(3), hide_index=True)
        st.metric("RMSD", f"{rmsd(dist):.3f} wt%")
with col2:
    st.subheader("Static figure")
    fig = plot_ternary(binodal, names, curve=curve, lab=lab, tielines=tielines or None,
                       rmsd_value=rmsd(deviation_to_curve(lab, curve)[0]) if lab is not None else None,
                       title=full_title)
    buf = io.BytesIO()
    fig.savefig(buf, format="png", dpi=200, bbox_inches="tight")
    plt.close(fig)
    st.image(buf.getvalue())
    st.download_button("Download PNG", buf.getvalue(), "ternary_lle.png", "image/png")

with st.expander("How the tie-lines are interpolated"):
    st.markdown(
        """
Measured tie-line ends are placed on the binodal. As tie-lines get shorter their ends approach
each other; extrapolating that trend to zero length gives an **estimated plait point**. The
tie-line through any binodal point is interpolated (monotone PCHIP) between the measured
tie-lines and the plait point.

The **conjugate curve** is drawn from these tie-lines: a line through the water-rich end parallel
to the base (constant solute) meets a line through the other end parallel to the left edge
(constant right component). It passes through the conjugate points of the measured tie-lines
and meets the binodal at the plait point. While you hover, the dotted lines show this
construction for the dashed tie-line.

Interpolation is only as good as the measured tie-lines it is based on. Between the shortest
measured tie-line and the plait point, and beyond the longest one, the curve is dotted and the
readout shows a warning. The plait point is an extrapolation, not a measurement.
"""
    )
