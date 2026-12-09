"""Command-line interface: ``python -m ternary_lle --binodal ... --out ...``."""

from __future__ import annotations

import argparse
from collections.abc import Sequence
from pathlib import Path

from ternary_lle.io import load_compositions


def build_parser() -> argparse.ArgumentParser:
    """Create the argument parser."""
    p = argparse.ArgumentParser(
        prog="python -m ternary_lle",
        description="Plot a ternary LLE binodal curve and compare lab measurements to it.",
    )
    p.add_argument("--binodal", required=True, type=Path,
                   help="Binodal (literature) compositions, .xlsx or .csv")
    p.add_argument("--lab", type=Path, help="Lab measurements, .xlsx or .csv")
    p.add_argument("--out", type=Path, help="Output image (.png, .svg or .pdf)")
    p.add_argument("--dpi", type=int, default=200, help="Resolution for raster output (default 200)")
    p.add_argument("--show", action="store_true", help="Also open the figure in a window")
    return p


def main(argv: Sequence[str] | None = None) -> int:
    """Run the CLI and return an exit code."""
    args = build_parser().parse_args(argv)
    if args.out is None and not args.show:
        build_parser().error("nothing to do: give --out and/or --show")

    import matplotlib

    if not args.show:
        matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    from ternary_lle.plot import plot_ternary

    binodal, labels = load_compositions(args.binodal)
    lab = load_compositions(args.lab)[0] if args.lab else None

    fig = plot_ternary(binodal, labels, lab=lab)
    if args.out:
        args.out.parent.mkdir(parents=True, exist_ok=True)
        fig.savefig(args.out, dpi=args.dpi, bbox_inches="tight")
        print(f"Saved figure to {args.out}")
    if args.show:
        plt.show()
    plt.close(fig)
    return 0
