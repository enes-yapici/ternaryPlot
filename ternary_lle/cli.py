"""Command-line interface: ``python -m ternary_lle --binodal ... --out ...``."""

from __future__ import annotations

import argparse
from collections.abc import Sequence
from pathlib import Path

import numpy as np

from ternary_lle.analysis import deviation_to_curve, fit_binodal, rmsd
from ternary_lle.io import load_compositions, load_tielines


def build_parser() -> argparse.ArgumentParser:
    """Create the argument parser."""
    p = argparse.ArgumentParser(
        prog="python -m ternary_lle",
        description="Plot a ternary LLE binodal curve and compare lab measurements to it.",
    )
    p.add_argument("--binodal", required=True, type=Path,
                   help="Binodal (literature) compositions, ordered along the curve; .xlsx or .csv")
    p.add_argument("--lab", type=Path, help="Lab measurements, .xlsx or .csv")
    p.add_argument("--tielines", type=Path,
                   help="Conjugate phase compositions with a 'pair_id' column; .xlsx or .csv")
    p.add_argument("--out", type=Path, help="Output image (.png, .svg or .pdf)")
    p.add_argument("--dpi", type=int, default=200, help="Resolution for raster output (default 200)")
    p.add_argument("--show", action="store_true", help="Also open the figure in a window")
    p.add_argument("--title", help="System name for the figure title")
    p.add_argument("--temperature", help='Temperature shown in the title, e.g. "25 °C"')
    p.add_argument("--html", type=Path,
                   help="Also write an interactive HTML page for placing tie-lines")
    p.add_argument("--smoothing", type=float, default=0.0,
                   help="Spline smoothing factor (splprep 's'); 0 = pass through every point")
    return p


def format_deviation_table(
    lab: np.ndarray, nearest: np.ndarray, distances: np.ndarray, names: Sequence[str]
) -> str:
    """Render per-point deviations as a plain-text table."""
    short = [n.split("(")[0].strip() for n in names]
    head = ["#"] + [f"{s} lab" for s in short] + [f"{s} curve" for s in short] + ["dev"]
    rows = [
        [str(i + 1)] + [f"{v:.2f}" for v in lab[i]] + [f"{v:.2f}" for v in nearest[i]]
        + [f"{distances[i]:.3f}"]
        for i in range(len(lab))
    ]
    widths = [max(len(r[c]) for r in [head, *rows]) for c in range(len(head))]
    fmt = lambda r: "  ".join(cell.rjust(w) for cell, w in zip(r, widths))  # noqa: E731
    return "\n".join([fmt(head), fmt(["-" * w for w in widths]), *map(fmt, rows)])


def main(argv: Sequence[str] | None = None) -> int:
    """Run the CLI and return an exit code."""
    parser = build_parser()
    args = parser.parse_args(argv)
    if args.out is None and args.html is None and not args.show:
        parser.error("nothing to do: give --out, --html and/or --show")
    if args.out is not None and args.out.suffix.lower() not in {".png", ".svg", ".pdf"}:
        parser.error("--out must end in .png, .svg or .pdf")

    import matplotlib

    if not args.show:
        matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    from ternary_lle.plot import make_title, plot_ternary

    binodal, names = load_compositions(args.binodal)
    curve = fit_binodal(binodal, smoothing=args.smoothing)

    lab = None
    rmsd_value = None
    if args.lab:
        lab, _ = load_compositions(args.lab)
        distances, nearest = deviation_to_curve(lab, curve)
        rmsd_value = rmsd(distances)
        print("Deviation of lab points from the binodal spline (mass %):")
        print(format_deviation_table(lab, nearest, distances, names))
        print(f"RMSD = {rmsd_value:.3f} wt%  (n = {len(lab)})\n")

    tielines = load_tielines(args.tielines) if args.tielines else None
    title = make_title(args.title, args.temperature)

    if args.html:
        from ternary_lle.interactive import build_interactive_html

        args.html.parent.mkdir(parents=True, exist_ok=True)
        args.html.write_text(
            build_interactive_html(binodal, curve, names, tielines=tielines, lab=lab, title=title),
            encoding="utf-8",
        )
        print(f"Saved interactive page to {args.html}")
        if args.out is None and not args.show:
            return 0

    fig = plot_ternary(
        binodal, names, curve=curve, lab=lab, tielines=tielines,
        rmsd_value=rmsd_value, title=title,
    )
    if args.out:
        args.out.parent.mkdir(parents=True, exist_ok=True)
        fig.savefig(args.out, dpi=args.dpi, bbox_inches="tight")
        print(f"Saved figure to {args.out}")
    if args.show:
        plt.show()
    plt.close(fig)
    return 0
