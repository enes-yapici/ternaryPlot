# ternary-lle

[![tests](https://github.com/enes-yapici/ternaryPlot/actions/workflows/tests.yml/badge.svg)](https://github.com/enes-yapici/ternaryPlot/actions/workflows/tests.yml)

A tool that draws the **liquid–liquid equilibrium (LLE)** phase diagram of a ternary system on a
triangular plot, and measures how far laboratory measurements fall from the literature binodal
curve. It produces two kinds of output:

- **Static figures** (PNG, SVG or PDF) from the command line, for reports.
- **An interactive diagram** for placing tie-lines with the mouse, in a web app or a
  standalone HTML page.

**Live demo: [ternaryplot-xvdxbd5kn479z5g9khbzpr.streamlit.app](https://ternaryplot-xvdxbd5kn479z5g9khbzpr.streamlit.app)**

The bundled data set is the **acetic acid / water / butyl acetate** system, a classic
solvent-extraction example: butyl acetate is used to extract acetic acid from aqueous solutions.

![Ternary LLE diagram of acetic acid, water and butyl acetate](figures/lle.png)

## Background

- **Liquid–liquid equilibrium:** water and butyl acetate are only partially miscible. When they are
  mixed, they split into two liquid phases: one rich in water, the other rich in ester. Acetic acid
  dissolves in both phases, and above a certain acid content the mixture becomes a single phase.
- **Binodal curve:** this curve separates the one-phase region from the two-phase region on the
  ternary diagram. Any overall composition under the curve separates into two phases, and the
  compositions of those two phases lie on the curve.
- **Tie-lines:** a tie-line connects the two phase compositions that are in equilibrium with each
  other. Its slope shows how the acid distributes between the water-rich and ester-rich phases.

## Installation

Requires Python 3.10 or newer.

```bash
git clone https://github.com/enes-yapici/ternaryPlot.git
cd ternaryPlot
python -m venv .venv
source .venv/bin/activate        # Windows: .venv\Scripts\activate
pip install -r requirements.txt  # add -r requirements-dev.txt to run the tests
```

## Usage

```bash
# Binodal curve + literature tie-lines + lab points (the figure above)
python -m ternary_lle --binodal data/veriler.xlsx --tielines data/tielines_298K.csv \
    --lab data/labveri.xlsx --title "Acetic acid – Water – Butyl acetate" \
    --temperature "298.15 K" --out figures/lle.png

# Binodal at another temperature, vector output, also open a window
python -m ternary_lle --binodal data/binodal_308K.csv --temperature "308.15 K" \
    --out figures/lle_308K.svg --show

# Lab points only, higher resolution
python -m ternary_lle --binodal data/veriler.xlsx --lab data/labveri.xlsx \
    --out figures/lle_lab.png --dpi 300
```

The literature data is described in [Data source](#data-source). The lab data has no recorded
temperature.

| Option | Description |
| --- | --- |
| `--binodal PATH` | Binodal compositions (required), `.xlsx` or `.csv` |
| `--lab PATH` | Lab measurements to compare against the binodal |
| `--tielines PATH` | Conjugate phase compositions (see below) |
| `--out PATH` | Output file; the format follows the extension: `.png`, `.svg` or `.pdf` |
| `--dpi N` | Resolution for raster output (default 200) |
| `--show` | Open the figure in a window (in addition to, or instead of, `--out`) |
| `--title TEXT` | System name used in the figure title |
| `--temperature TEXT` | Temperature appended to the title, e.g. `"25 °C"` |
| `--html PATH` | Write the interactive tie-line page (see below) as a standalone HTML file |
| `--smoothing S` | Spline smoothing factor (`splprep`'s `s`); `0` passes through every point |

When `--lab` is given, the deviation table is printed to the terminal:

```
Deviation of lab points from the binodal spline (mass %):
#  Acetic acid lab  Water lab  Butyl acetate lab  Acetic acid curve  Water curve  Butyl acetate curve    dev
-  ---------------  ---------  -----------------  -----------------  -----------  -------------------  -----
1            31.75      15.90              52.35              30.97        16.65                52.38  1.078
...
RMSD = 1.039 wt%  (n = 5)
```

## Input formats

All files are `.xlsx` (first sheet) or `.csv` files with **three composition columns**, in the
order *top corner, left corner, right corner* of the triangle. The axis titles are taken from the
column headers, and line breaks in the headers are removed.

Values may be given as **mass percent** (each row sums to 100) or **mass fractions** (each row
sums to 1). Each row is divided by its own sum and multiplied by 100, so both inputs end up on the
same scale. If a row's sum is more than 1 % away from the expected total, the tool prints a
warning before normalising it.

**Binodal file:** the points must be **ordered along the curve**, from one end to the other.
In the bundled file the curve runs from the ester-rich end to the water-rich end.

```
"Acetic acid (W/W,%)","Water (W/W,%)","Butyl acetate (W/W,%)"
0.00,1.36,98.64
10.40,4.97,84.64
...
```

**Lab file:** same three columns, in any order of rows.

**Tie-line file:** one row per phase, plus a `pair_id` column. The two rows that share a `pair_id`
are the conjugate phases, and the tool draws a line between them. A blank template is in
[`examples/tielines_template.csv`](examples/tielines_template.csv), and a filled example is
[`data/tielines_298K.csv`](data/tielines_298K.csv). Quote the headers, because they contain commas:

```
"Acetic acid (W/W,%)","Water (W/W,%)","Butyl acetate (W/W,%)",pair_id
<water-rich phase>,1
<ester-rich phase>,1
```

## Interactive tie-line explorer

![Interactive diagram with measured, interpolated and hovered tie-lines](figures/interactive.png)

The interactive diagram lets you place tie-lines with the mouse. Move the pointer over the diagram
to see a dashed "ghost" tie-line, then click to add it. The panel next to the diagram shows both
phase compositions, the distribution coefficient of the solute,
K = w(solute, right-rich phase) / w(solute, left-rich phase), and the selectivity. Placed tie-lines
can be downloaded as a CSV file that `--tielines` accepts.

```bash
streamlit run streamlit_app.py                    # web app: example data or your own uploads
python -m ternary_lle --binodal data/veriler.xlsx --tielines data/tielines_298K.csv \
    --html figures/interactive.html               # same diagram as a standalone page
```

The page has two modes:

- **Conjugate-curve mode** is used when at least two measured tie-lines are given.
  1. The ends of each measured tie-line are projected onto the binodal spline, giving two
     positions along the curve.
  2. **Plait point:** as tie-lines get shorter, their ends approach each other. The midpoint of
     each tie-line (measured along the binodal) is fitted against its half-length, quadratic for
     four or more tie-lines, and the fit is evaluated at zero length. The result is shown as an
     *estimated* plait point.
  3. **Interpolation:** the position of the solvent-rich end is a monotone PCHIP function of the
     position of the water-rich end. It runs through the measured tie-lines and the plait point,
     where both ends coincide.
  4. **Conjugate curve:** a line through the water-rich end parallel to the base (constant
     solute) meets a line through the solvent-rich end parallel to the left edge (constant right
     component). Their intersection is the conjugate point. Drawn along the interpolated
     tie-lines, this curve passes through the conjugate points of the measured tie-lines and
     meets the binodal at the plait point. While you hover, the dotted construction lines show
     how the dashed tie-line is obtained from the curve.

  Between the shortest measured tie-line and the plait point, and beyond the longest one, the
  curve is drawn dotted and the readout shows a warning. For acetic acid / water / butyl acetate
  the conjugate curve runs close to the right (water-free) edge and crosses it by up to about
  3 wt%. This is because acetic acid prefers the water-rich phase.
- **Free mode** is used without measured tie-lines. Click one branch of the binodal, then the
  other. Such tie-lines are the user's own estimate, not a calculation.

The method interpolates between measured tie-lines; it cannot replace them. As a check, each
interior tie-line of the bundled 298.15 K set was left out in turn and predicted from the others.
The predicted solvent-rich end landed 0.9, 1.3, 2.0 and 3.4 wt% from the measured one; the
largest error is for the tie-line closest to the plait point. Over these runs the estimated
plait point stayed between 37.5 and 38.9 wt% acetic acid. With all six tie-lines, the estimate
is 38.6 / 32.6 / 28.8 wt% (acetic acid / water / butyl acetate). This is an extrapolation from
the data, not a measured value.

The calculation runs in Python (`ternary_lle/conjugate.py`). The page only looks up the
precomputed tie-line nearest to the pointer. The page loads Plotly.js from its CDN, so it needs
an internet connection.

### Live app

The web app runs on Streamlit Community Cloud at **<https://ternaryplot-xvdxbd5kn479z5g9khbzpr.streamlit.app>**. It redeploys automatically after
every push to `main`. To host your own copy, fork the repository, create an app at
[share.streamlit.io](https://share.streamlit.io) and select `streamlit_app.py` as the main file.

## How the deviation is computed

1. The binodal points (mass %) are fitted with a parametric cubic B-spline
   (`scipy.interpolate.splprep`). The spline is fitted in two coordinates, and the third is set to
   `100 − c₁ − c₂`, so the curve stays on the composition triangle. With the default `s = 0`, the
   spline passes through every literature point.
2. For each lab point **p**, the curve is first sampled densely to find the nearest sample. The
   curve parameter is then refined with a bounded 1-D minimisation (`scipy.optimize.minimize_scalar`)
   to find the closest curve point **c**.
3. The deviation is the Euclidean distance d = ‖**p** − **c**‖ in mass-percent space, so its unit
   is wt%.
4. The overall agreement is summarised as RMSD = √(Σ dᵢ² / n), which is also written on the plot.

The distance is measured perpendicular to the curve. It does not depend on which component was
titrated.

## Project layout

```
ternary_lle/
  io.py        reading Excel/CSV files and normalising to mass percent
  analysis.py  binodal spline and point-to-curve deviation
  conjugate.py tie-line interpolation, plait point, conjugate curve
  interactive.py  interactive HTML diagram (Plotly.js)
  plot.py      ternary diagram (mpltern)
  cli.py       command-line interface
streamlit_app.py  web app
data/          literature binodals and tie-lines, plus lab data (labveri.xlsx)
examples/      tie-line template
figures/       generated figures
tests/         pytest suite
```

Run the tests with `pytest`.

## Data source

All literature data comes from:

> E. İnce and Ş. İsmail Kırbaşlar, "Liquid-liquid equilibria of the water-acetic acid-butyl acetate
> system", *Brazilian Journal of Chemical Engineering*, vol. 19, no. 2, pp. 243–254, 2002.
> doi:[10.1590/S0104-66322002000200004](https://doi.org/10.1590/S0104-66322002000200004)

| File | Content | From |
| --- | --- | --- |
| `data/veriler.xlsx` | Binodal (solubility) curve, 298.15 K | Table 3 |
| `data/binodal_303K.csv` | Binodal curve, 303.15 K | Table 3 |
| `data/binodal_308K.csv` | Binodal curve, 308.15 K | Table 3 |
| `data/tielines_298K.csv` | 6 tie-lines, 298.15 K | Table 4 |

The values are in mass percent and are unchanged from the paper. Two things differ from the
printed tables. First, the columns are reordered to acetic acid, water, butyl acetate (the paper
lists water first). Second, the binodal rows are sorted along the curve, from the ester-rich end to
the water-rich end. Only the 298.15 K tie-lines are included: in the paper, the third tie-line block
of Table 4 is also labelled 303.15 K, presumably meaning 308.15 K.

The 298.15 K tie-line end points lie within 1.4 wt% of the 298.15 K binodal spline (RMSD 0.70 wt%),
so the two tables are consistent with each other.

`data/labveri.xlsx` contains the author's own laboratory measurements.

## License

The code is released under the [MIT License](LICENSE). The literature data in `data/` (all files
except `labveri.xlsx`) comes from the publication cited above and remains subject to that source's
terms.
