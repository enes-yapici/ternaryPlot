"""End-to-end test of the command-line interface."""

from ternary_lle.cli import main


def test_cli_writes_png(tmp_path, capsys):
    out = tmp_path / "figs" / "lle.png"
    code = main([
        "--binodal", "data/veriler.xlsx",
        "--lab", "data/labveri.xlsx",
        "--out", str(out),
        "--title", "Test system",
        "--dpi", "80",
    ])
    assert code == 0
    assert out.read_bytes()[:8] == b"\x89PNG\r\n\x1a\n"
    assert "RMSD" in capsys.readouterr().out
