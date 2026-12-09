"""Tests for loading and normalising composition tables."""

import warnings

import numpy as np
import pandas as pd
import pytest

from ternary_lle.io import clean_column_name, load_compositions, load_tielines, normalize_to_percent

PERCENT = np.array([[30.52, 16.15, 53.33], [40.50, 42.18, 17.32], [0.00, 99.47, 0.53]])


def test_percent_and_fraction_inputs_agree():
    as_percent = normalize_to_percent(PERCENT)
    as_fraction = normalize_to_percent(PERCENT / 100.0)
    np.testing.assert_allclose(as_percent, as_fraction)
    np.testing.assert_allclose(as_percent.sum(axis=1), 100.0)


def test_rounding_noise_is_silent_but_large_offsets_warn():
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        normalize_to_percent(PERCENT + [[0.01, 0, 0], [0, 0, 0], [0, 0, 0]])
    with pytest.warns(UserWarning, match="row 1"):
        out = normalize_to_percent(np.array([[0.3, 0.2, 0.5], [0.3, 0.2, 0.4]]))
    np.testing.assert_allclose(out.sum(axis=1), 100.0)


def test_bad_shapes_and_values_raise():
    with pytest.raises(ValueError):
        normalize_to_percent(np.ones((3, 2)))
    with pytest.raises(ValueError):
        normalize_to_percent(np.array([[-1.0, 50.0, 51.0]]))


def test_clean_column_name():
    assert clean_column_name("Water \n(W/W,%)") == "Water (W/W,%)"


def test_csv_and_xlsx_load_identically(tmp_path):
    cols = ["Acetic acid (W/W,%)", "Water \n(W/W,%)", "Butyl acetate \n(W/W,%)"]
    df = pd.DataFrame(PERCENT / 100.0, columns=cols)
    df.to_csv(tmp_path / "a.csv", index=False)
    df.to_excel(tmp_path / "a.xlsx", index=False)
    a, names_a = load_compositions(tmp_path / "a.csv")
    b, names_b = load_compositions(tmp_path / "a.xlsx")
    np.testing.assert_allclose(a, b)
    np.testing.assert_allclose(a, PERCENT, atol=1e-9)
    assert names_a == names_b == ["Acetic acid (W/W,%)", "Water (W/W,%)", "Butyl acetate (W/W,%)"]


def test_tielines_pairs(tmp_path):
    df = pd.DataFrame(
        [[10, 5, 85, 1], [10, 85, 5, 1], [20, 10, 70, 2], [20, 70, 10, 2]],
        columns=["A", "B", "C", "pair_id"],
    )
    df.to_csv(tmp_path / "t.csv", index=False)
    pairs = load_tielines(tmp_path / "t.csv")
    assert len(pairs) == 2
    np.testing.assert_allclose(pairs[1][1], [20, 70, 10])


def test_blank_tieline_template_is_skipped():
    with pytest.warns(UserWarning, match="no tie-line"):
        assert load_tielines("examples/tielines_template.csv") == []


def test_template_headers_parse_as_three_components_plus_pair_id():
    from ternary_lle.io import read_table

    assert list(read_table("examples/tielines_template.csv").columns) == [
        "Acetic acid (W/W,%)", "Water (W/W,%)", "Butyl acetate (W/W,%)", "pair_id",
    ]


def test_bundled_literature_tielines():
    pairs = load_tielines("data/tielines_298K.csv")
    assert len(pairs) == 6
    np.testing.assert_allclose(pairs[0][0], [10.10, 88.00, 1.90])  # water-rich phase, tie-line 1
