"""Self-contained interactive HTML ternary diagram for placing tie-lines.

Python computes everything (binodal spline, conjugate curve, interpolated
tie-lines). The page only looks up the precomputed tie-line nearest to the
mouse, draws it as a dashed "ghost" and adds it on click. Plotly.js is
loaded from its CDN.

Two modes:

* ``conjugate``: needs at least two measured tie-lines. Hovering anywhere
  previews the tie-line interpolated through the nearest binodal point,
  with its construction via the conjugate curve, which ends at the
  estimated plait point.
* ``free``: no measured tie-lines. The first click fixes one end on the
  binodal, the second click (on the other branch) completes the tie-line.
  Free tie-lines are the user's own estimate, not a calculation.
"""

from __future__ import annotations

import json
from collections.abc import Sequence

import numpy as np

from ternary_lle.analysis import BinodalSpline
from ternary_lle.conjugate import (
    conjugate_points,
    fit_tieline_model,
    interpolate_tielines,
    orient_tielines,
    split_branches,
)

PLOTLY_CDN = "https://cdn.plot.ly/plotly-2.35.2.min.js"
SQRT3_2 = np.sqrt(3.0) / 2.0


def to_xy(comp: np.ndarray) -> np.ndarray:
    """Map (top, left, right) mass-% compositions to 2-D plot coordinates.

    The left corner is at (0, 0), the right corner at (100, 0) and the top
    corner at (50, 86.6). Points outside the triangle map outside it.
    """
    comp = np.atleast_2d(np.asarray(comp, dtype=float))
    return np.column_stack([comp[:, 2] + comp[:, 0] / 2.0, comp[:, 0] * SQRT3_2])


def _r(a: np.ndarray, nd: int = 3) -> list:
    return np.round(np.asarray(a, dtype=float), nd).tolist()


def _xy(comp: np.ndarray) -> dict[str, list]:
    xy = to_xy(comp)
    return {"x": _r(xy[:, 0]), "y": _r(xy[:, 1])}


def _segments(pairs: Sequence[tuple[np.ndarray, np.ndarray]]) -> dict[str, list]:
    """x/y arrays for many line segments separated by gaps (None)."""
    xs: list = []
    ys: list = []
    for a, b in pairs:
        xy = to_xy(np.vstack([a, b]))
        xs += [*_r(xy[:, 0]), None]
        ys += [*_r(xy[:, 1]), None]
    return {"x": xs, "y": ys}


def _grow(mask: np.ndarray) -> np.ndarray:
    """Widen a boolean run by one sample on each side, so adjacent runs share an end point."""
    out = mask.copy()
    out[:-1] |= mask[1:]
    out[1:] |= mask[:-1]
    return out


def _frame(names: Sequence[str]) -> tuple[list[dict], list[dict]]:
    """Triangle outline, 10 % grid lines, tick labels and corner labels."""
    def line(p, q, **style):
        (x0, y0), (x1, y1) = to_xy(np.array([p, q]))
        return {"type": "line", "x0": x0, "y0": y0, "x1": x1, "y1": y1, "layer": "below",
                "line": style}

    shapes = [
        line((0, 100, 0), (0, 0, 100), color="black", width=1.5),
        line((0, 100, 0), (100, 0, 0), color="black", width=1.5),
        line((0, 0, 100), (100, 0, 0), color="black", width=1.5),
    ]
    ann = []
    grid = {"color": "#d0d0d0", "width": 0.8}
    for k in range(10, 100, 10):
        shapes += [
            line((k, 100 - k, 0), (k, 0, 100 - k), **grid),
            line((100 - k, k, 0), (0, k, 100 - k), **grid),
            line((100 - k, 0, k), (0, 100 - k, k), **grid),
        ]
        for comp, dx, dy in [((k, 100 - k, 0), -14, 0), ((0, k, 100 - k), 0, -14),
                             ((100 - k, 0, k), 14, 4)]:
            (x, y), = to_xy(np.array([comp]))
            ann.append({"x": x, "y": y, "text": str(k), "showarrow": False, "xshift": dx,
                        "yshift": dy, "font": {"size": 10, "color": "#555"}})
    for comp, text, dx, dy in [((100, 0, 0), names[0], 0, 18), ((0, 100, 0), names[1], -10, -32),
                               ((0, 0, 100), names[2], 10, -32)]:
        (x, y), = to_xy(np.array([comp]))
        ann.append({"x": x, "y": y, "text": f"<b>{text}</b>", "showarrow": False,
                    "xshift": dx, "yshift": dy, "font": {"size": 13}})
    return shapes, ann


def build_interactive_html(
    binodal: np.ndarray,
    curve: BinodalSpline,
    names: Sequence[str],
    tielines: Sequence[tuple[np.ndarray, np.ndarray]] | None = None,
    lab: np.ndarray | None = None,
    title: str | None = None,
    height: int = 680,
) -> str:
    """Return a complete HTML page with the interactive diagram.

    With two or more ``tielines`` the page runs in conjugate-curve mode,
    otherwise in free mode.
    """
    names = list(names)
    short = [n.split("(")[0].strip() for n in names]
    branches = split_branches(curve)
    measured = orient_tielines(tielines or [])
    mode = "conjugate" if len(measured) >= 2 else "free"

    traces: list[dict] = []
    curve_pts = curve.sample(500)
    traces.append({"type": "scatter", "mode": "lines", **_xy(curve_pts), "name": "Binodal (spline)",
                   "line": {"color": "black", "width": 2}, "hoverinfo": "skip"})
    traces.append({"type": "scatter", "mode": "markers", **_xy(binodal), "name": "Binodal (literature)",
                   "marker": {"color": "white", "size": 7, "line": {"color": "black", "width": 1.3}},
                   "hoverinfo": "skip"})
    if measured:
        traces.append({"type": "scatter", "mode": "lines+markers", **_segments(measured),
                       "name": "Measured tie-lines", "hoverinfo": "skip",
                       "line": {"color": "#2ca02c", "width": 1.5},
                       "marker": {"color": "#2ca02c", "size": 6}})
    if lab is not None:
        traces.append({"type": "scatter", "mode": "markers", **_xy(lab), "name": "Lab data",
                       "hoverinfo": "skip",
                       "marker": {"color": "#d62728", "symbol": "diamond", "size": 9}})

    data: dict = {"mode": mode, "names": names, "short": short}
    ymin = -6.0
    if mode == "conjugate":
        model = fit_tieline_model(curve, measured)
        table = interpolate_tielines(model)
        ok = table.valid
        cp, cext = model.conjugate_curve()
        xy = to_xy(cp)
        for sel, name, dash in [(_grow(~cext), "Conjugate curve", "solid"),
                                (_grow(cext), "Conjugate curve (extrapolated)", "dot")]:
            # None breaks the line where the selection is not contiguous.
            xs = [float(v) if k else None for v, k in zip(np.round(xy[:, 0], 3), sel)]
            ys = [float(v) if k else None for v, k in zip(np.round(xy[:, 1], 3), sel)]
            traces.append({"type": "scatter", "mode": "lines", "x": xs, "y": ys, "name": name,
                           "hoverinfo": "skip", "connectgaps": False,
                           "line": {"color": "#e4572e", "width": 1.8, "dash": dash}})
        traces.append({"type": "scatter", "mode": "markers", **_xy(conjugate_points(measured)),
                       "name": "Conjugate points (measured)", "hoverinfo": "skip",
                       "marker": {"color": "white", "size": 7, "symbol": "square",
                                  "line": {"color": "#e4572e", "width": 1.5}}})
        plait = model.plait_point
        traces.append({"type": "scatter", "mode": "markers", **_xy(plait),
                       "name": "Plait point (estimated)", "hoverinfo": "skip",
                       "marker": {"color": "#e4572e", "size": 13, "symbol": "star",
                                  "line": {"color": "black", "width": 1}}})
        ymin = max(min(ymin, float(xy[:, 1].min()) - 4.0), -32.0)
        data.update(
            left=_r(table.left_end[ok], 2), right=_r(table.right_end[ok], 2),
            extrapolated=table.extrapolated[ok].tolist(), plait=_r(plait, 2),
        )
        hover = np.vstack([table.left_end[ok], table.right_end[ok]])
        idx = np.r_[np.arange(ok.sum()), np.arange(ok.sum())]
        custom = [[int(i)] for i in idx]
    else:
        pts = np.vstack([branches.left, branches.right])
        side = np.r_[np.zeros(len(branches.left)), np.ones(len(branches.right))]
        data.update(points=_r(pts, 2), side=side.astype(int).tolist())
        hover = pts
        custom = [[i] for i in range(len(pts))]

    traces.append({"type": "scatter", "mode": "markers", **_xy(hover), "customdata": custom,
                   "name": "hover", "showlegend": False, "hoverinfo": "none",
                   "marker": {"size": 10, "color": "rgba(0,0,0,0)"}})
    data["hoverTrace"] = len(traces) - 1
    traces.append({"type": "scatter", "mode": "lines+markers", "x": [], "y": [], "name": "Your tie-lines",
                   "hoverinfo": "skip", "line": {"color": "#1f77b4", "width": 2.2},
                   "marker": {"color": "#1f77b4", "size": 7}})
    data["placedTrace"] = len(traces) - 1
    traces.append({"type": "scatter", "mode": "lines+markers", "x": [], "y": [], "showlegend": False,
                   "hoverinfo": "skip", "line": {"color": "#1f77b4", "width": 2, "dash": "dash"},
                   "marker": {"color": "#1f77b4", "size": 7, "opacity": 0.6}, "opacity": 0.55})
    data["ghostTrace"] = len(traces) - 1
    traces.append({"type": "scatter", "mode": "lines", "x": [], "y": [], "showlegend": False,
                   "hoverinfo": "skip", "line": {"color": "#e4572e", "width": 1.2, "dash": "dot"}})
    data["constructionTrace"] = len(traces) - 1

    shapes, annotations = _frame(short)
    layout = {
        "height": height, "margin": {"l": 10, "r": 10, "t": 40 if title else 10, "b": 10},
        "title": {"text": title or "", "x": 0.01, "xanchor": "left", "font": {"size": 15}},
        "xaxis": {"visible": False, "range": [-12, 112]},
        "yaxis": {"visible": False, "range": [ymin, 96], "scaleanchor": "x", "scaleratio": 1},
        "shapes": shapes, "annotations": annotations, "hovermode": "closest", "hoverdistance": -1,
        "dragmode": "pan", "plot_bgcolor": "white", "paper_bgcolor": "white",
        "legend": {"x": 0.0, "y": 1.0, "bgcolor": "rgba(255,255,255,0.8)", "font": {"size": 11}},
    }
    payload = json.dumps({"traces": traces, "layout": layout, "data": data}, separators=(",", ":"))
    return _TEMPLATE.replace("__PLOTLY__", PLOTLY_CDN).replace("__PAYLOAD__", payload)


_TEMPLATE = r"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8">
<title>Interactive ternary LLE diagram</title>
<script src="__PLOTLY__"></script>
<style>
  body { font-family: system-ui, -apple-system, "Segoe UI", sans-serif; margin: 0; color: #222;
         background: #fff; }
  #wrap { display: flex; flex-wrap: wrap; gap: 12px; }
  #plot { flex: 1 1 560px; min-width: 360px; }
  #side { flex: 0 1 300px; font-size: 13px; padding: 6px 4px; }
  #hint { background: #f4f6f8; border-radius: 6px; padding: 8px 10px; margin-bottom: 10px; }
  #readout { min-height: 92px; margin-bottom: 10px; }
  #readout .warn { color: #b45309; }
  table { border-collapse: collapse; width: 100%; font-variant-numeric: tabular-nums; }
  td, th { padding: 2px 4px; text-align: right; border-bottom: 1px solid #eee; }
  th:first-child, td:first-child { text-align: left; }
  button { margin: 6px 4px 6px 0; padding: 4px 10px; font-size: 13px; cursor: pointer; }
  textarea { width: 100%; height: 90px; font-family: ui-monospace, monospace; font-size: 11px; }
</style>
</head>
<body>
<div id="wrap">
  <div id="plot"></div>
  <div id="side">
    <div id="hint"></div>
    <div id="readout"></div>
    <div><b>Your tie-lines</b> <span id="count">(0)</span></div>
    <table id="list"></table>
    <button id="undo">Undo</button><button id="clear">Clear</button><button id="dl">Download CSV</button>
    <textarea id="csv" readonly title="CSV, usable with --tielines"></textarea>
  </div>
</div>
<script>
const P = __PAYLOAD__;
const D = P.data, S = D.short;
const el = document.getElementById("plot");
const placed = [];          // [{a:[t,l,r], b:[t,l,r], extrapolated:bool, source:str}]
let first = null;           // free mode: index of first clicked point
let hoverIdx = null;

const xy = c => [c[2] + c[0] / 2, c[0] * Math.sqrt(3) / 2];
const fmt = c => c.map(v => v.toFixed(1)).join(" / ");

function pairOf(i) {
  if (D.mode === "conjugate") return {a: D.left[i], b: D.right[i], extrapolated: D.extrapolated[i]};
  return null;
}

function describe(a, b) {
  // a: left-rich end, b: right-rich end. Distribution coefficient of the top component and
  // selectivity with respect to the left component.
  const K = a[0] > 0 ? b[0] / a[0] : NaN;
  const sel = (a[0] > 0 && b[1] > 0) ? (b[0] / b[1]) / (a[0] / a[1]) : NaN;
  return `<table>
    <tr><th></th><th>${S[0]}</th><th>${S[1]}</th><th>${S[2]}</th></tr>
    <tr><td>${S[1]}-rich</td>${a.map(v => `<td>${v.toFixed(2)}</td>`).join("")}</tr>
    <tr><td>${S[2]}-rich</td>${b.map(v => `<td>${v.toFixed(2)}</td>`).join("")}</tr>
  </table>
  <div style="margin-top:4px">Distribution coefficient K = ${isFinite(K) ? K.toFixed(3) : "–"}
  &nbsp; Selectivity = ${isFinite(sel) ? sel.toFixed(2) : "–"}</div>`;
}

function setHint() {
  const h = document.getElementById("hint");
  if (D.mode === "conjugate") {
    h.innerHTML = "Move the mouse over the diagram: the dashed line is the tie-line through the "
      + "nearest binodal point, and the dotted lines show its construction via the conjugate "
      + "curve. Click to add it."
      + `<br>Estimated plait point: ${S.join(" / ")} = ${fmt(D.plait)}`
      + "<br><span style='color:#b45309'>Orange text = outside the measured tie-lines (extrapolated).</span>";
  } else if (first === null) {
    h.innerHTML = "<b>Free mode</b> (no measured tie-lines): click a point on one branch of the "
      + "binodal, then a point on the other branch. These tie-lines are your own estimate, not a "
      + "calculation. Esc cancels.";
  } else {
    h.innerHTML = "Now click a point on the <b>other</b> branch. Esc cancels.";
  }
}

function ghost(a, b) {
  const xs = [], ys = [], cx = [], cy = [];
  for (const c of [a, b]) if (c) { const p = xy(c); xs.push(p[0]); ys.push(p[1]); }
  if (D.mode === "conjugate" && a && b) {
    // Construction: a -> conjugate point (constant solute) -> b (constant right component).
    const P = [a[0], 100 - a[0] - b[2], b[2]];
    for (const c of [a, P, b]) { const p = xy(c); cx.push(p[0]); cy.push(p[1]); }
  }
  Plotly.restyle(el, {x: [xs, cx], y: [ys, cy]}, [D.ghostTrace, D.constructionTrace]);
}

function freeGhost(i) {
  const c = D.points[i];
  if (first === null) { ghost(c, null); return null; }
  if (D.side[i] === D.side[first]) { ghost(D.points[first], null); return null; }
  const [a, b] = D.side[first] === 0 ? [D.points[first], c] : [c, D.points[first]];
  ghost(a, b);
  return {a, b, extrapolated: false};
}

function pick(ev) {
  const pt = ev.points.find(p => p.curveNumber === D.hoverTrace);
  return pt ? pt.customdata[0] : null;
}

function onHover(ev) {
  const i = pick(ev);
  if (i === null) return;
  hoverIdx = i;
  const ro = document.getElementById("readout");
  if (D.mode === "conjugate") {
    const t = pairOf(hoverIdx);
    ghost(t.a, t.b);
    ro.innerHTML = (t.extrapolated ? "<div class='warn'>Extrapolated beyond the measured tie-lines</div>" : "")
      + describe(t.a, t.b);
  } else {
    const t = freeGhost(hoverIdx);
    ro.innerHTML = t ? describe(t.a, t.b)
      : `Binodal point: ${S.join(" / ")} = ${fmt(D.points[hoverIdx])}`;
  }
}

function nearestAt(clientX, clientY) {
  // Plotly reports clicks from its last (throttled) hover state, which can lag a fast click,
  // so find the nearest hover point from the click position itself.
  const L = el._fullLayout, box = el.querySelector(".nsewdrag").getBoundingClientRect();
  const x = L.xaxis.p2l(clientX - box.left), y = L.yaxis.p2l(clientY - box.top);
  const tr = el.data[D.hoverTrace];
  let best = 0, bd = Infinity;
  for (let k = 0; k < tr.x.length; k++) {
    const d = (tr.x[k] - x) ** 2 + (tr.y[k] - y) ** 2;
    if (d < bd) { bd = d; best = k; }
  }
  return tr.customdata[best][0];
}

function onClick(ev) {
  const i = nearestAt(ev.event.clientX, ev.event.clientY);
  onHover({points: [{curveNumber: D.hoverTrace, customdata: [i]}]});
  if (D.mode === "conjugate") {
    const t = pairOf(hoverIdx);
    placed.push({...t, source: "conjugate curve"});
  } else if (first === null) {
    first = hoverIdx; setHint(); return;
  } else {
    const t = freeGhost(hoverIdx);
    if (!t) return;
    placed.push({...t, source: "manual"});
    first = null; setHint();
  }
  redraw();
}

function redraw() {
  const xs = [], ys = [];
  for (const t of placed) {
    for (const c of [t.a, t.b]) { const p = xy(c); xs.push(p[0]); ys.push(p[1]); }
    xs.push(null); ys.push(null);
  }
  Plotly.restyle(el, {x: [xs], y: [ys]}, [D.placedTrace]);
  document.getElementById("count").textContent = `(${placed.length})`;
  document.getElementById("list").innerHTML = placed.map((t, i) =>
    `<tr><td>${i + 1}${t.extrapolated ? " *" : ""}</td><td>${fmt(t.a)}</td><td>${fmt(t.b)}</td></tr>`).join("");
  document.getElementById("csv").value = toCSV();
}

function toCSV() {
  const q = s => `"${s.replace(/"/g, '""')}"`;
  const rows = [[...D.names.map(q), "pair_id", "source"].join(",")];
  placed.forEach((t, i) => {
    for (const c of [t.a, t.b]) rows.push([...c.map(v => v.toFixed(2)), i + 1,
      t.extrapolated ? "conjugate curve (extrapolated)" : t.source].join(","));
  });
  return rows.join("\n") + "\n";
}

document.getElementById("undo").onclick = () => { placed.pop(); redraw(); };
document.getElementById("clear").onclick = () => { placed.length = 0; redraw(); };
document.getElementById("dl").onclick = () => {
  const blob = new Blob([toCSV()], {type: "text/csv"});
  const a = document.createElement("a");
  a.href = URL.createObjectURL(blob); a.download = "tielines.csv"; a.click();
};
document.addEventListener("keydown", e => {
  if (e.key === "Escape" && first !== null) { first = null; ghost(null, null); setHint(); }
});

Plotly.newPlot(el, P.traces, P.layout, {responsive: true, displaylogo: false, scrollZoom: true, doubleClick: false})
  .then(() => {
    el.on("plotly_hover", onHover);
    el.on("plotly_click", onClick);
    el.on("plotly_unhover", () => { if (D.mode === "conjugate") ghost(null, null); });
    setHint(); redraw();
  });
</script>
</body>
</html>
"""
