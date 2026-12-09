"""Tests for the interactive HTML page and the Streamlit app."""

import json
import re
from pathlib import Path

import numpy as np
import pytest

from ternary_lle.analysis import fit_binodal
from ternary_lle.cli import main
from ternary_lle.interactive import build_interactive_html, to_xy
from ternary_lle.io import load_compositions, load_tielines


def _payload(html: str) -> dict:
    return json.loads(re.search(r"const P = (\{.*?\});\n", html, re.S).group(1))


def test_to_xy_corners():
    np.testing.assert_allclose(
        to_xy(np.array([[100, 0, 0], [0, 100, 0], [0, 0, 100]])),
        [[50, 100 * np.sqrt(3) / 2], [0, 0], [100, 0]], atol=1e-9,
    )


@pytest.mark.parametrize("with_tielines, mode", [(True, "conjugate"), (False, "free")])
def test_html_modes(with_tielines, mode):
    binodal, names = load_compositions("data/veriler.xlsx")
    tl = load_tielines("data/tielines_298K.csv") if with_tielines else None
    html = build_interactive_html(binodal, fit_binodal(binodal), names, tielines=tl)
    data = _payload(html)["data"]
    assert data["mode"] == mode
    assert data["names"] == names


def test_cli_writes_html(tmp_path):
    out = tmp_path / "page.html"
    assert main(["--binodal", "data/veriler.xlsx", "--tielines", "data/tielines_298K.csv",
                 "--html", str(out)]) == 0
    assert "plotly" in out.read_text(encoding="utf-8")


def test_streamlit_app_runs_in_both_modes():
    testing = pytest.importorskip("streamlit.testing.v1")
    at = testing.AppTest.from_file(
        str(Path(__file__).parents[1] / "streamlit_app.py"), default_timeout=60
    ).run()
    assert not at.exception
    assert "Conjugate-curve mode" in at.success[0].value
    at.checkbox[0].uncheck().run()  # drop the measured tie-lines -> free mode
    assert not at.exception
    assert any("Free mode" in i.value for i in at.info)
