"""Build the design boards in docs/design/ from DESIGN.md's tokens and R's reference outputs.

The boards are static HTML mock-ups, one file per screen, each drawn in light and dark. Their
plots are drawn from TropFishR's own results in reference/output/ (synLFQ4 and alba), so the
shapes are real; the screens around them are illustrative. Standard library only:

    python3 docs/design/build_boards.py            # writes docs/design/*.html
    python3 docs/design/build_boards.py --tokens   # prints DESIGN.md's colour tables
    python3 docs/design/build_boards.py --frames DIR   # also each state alone, for screenshots

TOKENS below is the source of the colour values in DESIGN.md; change both together.
"""

from __future__ import annotations

import csv
import html
import math
import sys
from datetime import date
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent.parent
OUT = ROOT / "reference" / "output"

# --------------------------------------------------------------------------------------------
# Tokens (DESIGN.md, "Colour"). Keep in step with DESIGN.md.
# --------------------------------------------------------------------------------------------

TOKENS = {
    "light": {
        "--color-page": "#f4f6f7",
        "--color-surface": "#ffffff",
        "--color-surface-sunken": "#eaeef1",
        "--color-text": "#141a20",
        "--color-text-muted": "#4f5a65",
        "--color-border": "#d6dce1",
        "--color-border-strong": "#7a8591",
        "--color-accent": "#0a6670",
        "--color-accent-hover": "#084f57",
        "--color-on-accent": "#ffffff",
        "--color-accent-soft": "#e1f1f2",
        "--color-focus": "#1d5fd6",
        "--color-success": "#1c7a3e",
        "--color-success-soft": "#e6f4ea",
        "--color-warning": "#8a5300",
        "--color-warning-soft": "#fcf1d9",
        "--color-danger": "#b3261e",
        "--color-danger-soft": "#fbe9e7",
        "--plot-positive": "#161b21",
        "--plot-negative-edge": "#3b434c",
        "--plot-count": "#5a6673",
        "--plot-shade-positive": "#d3dcfb",
        "--plot-shade-negative": "#fbd5d2",
        "--plot-curve": "#c2410c",
        "--plot-best": "#2554a6",
        "--plot-mean": "#6d7884",
        "--plot-grid": "#e3e7eb",
        "--plot-div-n3": "#b2182b",
        "--plot-div-n2": "#d6604d",
        "--plot-div-n1": "#f4a582",
        "--plot-div-0": "#f4f6f7",
        "--plot-div-p1": "#92c5de",
        "--plot-div-p2": "#4393c3",
        "--plot-div-p3": "#2166ac",
    },
    "dark": {
        "--color-page": "#0d1115",
        "--color-surface": "#151a20",
        "--color-surface-sunken": "#0a0d10",
        "--color-text": "#e6eaee",
        "--color-text-muted": "#a2acb6",
        "--color-border": "#2a323b",
        "--color-border-strong": "#76818c",
        "--color-accent": "#5fc4c4",
        "--color-accent-hover": "#8fd8d6",
        "--color-on-accent": "#062224",
        "--color-accent-soft": "#11302f",
        "--color-focus": "#8ab4f8",
        "--color-success": "#62c987",
        "--color-success-soft": "#10291a",
        "--color-warning": "#e8b04c",
        "--color-warning-soft": "#2e2410",
        "--color-danger": "#ff8a80",
        "--color-danger-soft": "#361614",
        "--plot-positive": "#e6eaee",
        "--plot-negative-edge": "#b9c2cb",
        "--plot-count": "#99a5b1",
        "--plot-shade-positive": "#1f2a52",
        "--plot-shade-negative": "#45212a",
        "--plot-curve": "#d65f24",
        "--plot-best": "#8ab4f8",
        "--plot-mean": "#8d98a4",
        "--plot-grid": "#232a32",
        "--plot-div-n3": "#f4a582",
        "--plot-div-n2": "#b5524a",
        "--plot-div-n1": "#5a2a2e",
        "--plot-div-0": "#151a20",
        "--plot-div-p1": "#1f3a5c",
        "--plot-div-p2": "#3d72ad",
        "--plot-div-p3": "#92c5de",
    },
}

# The score surface's sequential scale (viridis, 9 steps), the same in both themes.
VIRIDIS = ["#440154", "#472d7b", "#3b528b", "#2c728e", "#21918c", "#28ae80", "#5ec962",
           "#addc30", "#fde725"]

# Pairs checked for contrast (WCAG 2.1: 4.5:1 for text, 3:1 for UI and graphics).
CONTRAST_PAIRS = [
    ("--color-text", "--color-page", 4.5, "Body text"),
    ("--color-text", "--color-surface-sunken", 4.5, "Text in table headers and wells"),
    ("--color-text-muted", "--color-page", 4.5, "Hints, captions, axis labels"),
    ("--color-text-muted", "--color-surface", 4.5, "Hints in panels"),
    ("--color-text-muted", "--color-surface-sunken", 4.5, "Muted text in table headers"),
    ("--color-accent", "--color-surface", 4.5, "Links, the selected segment's text"),
    ("--color-accent", "--color-accent-soft", 4.5, "Links on the selected tint"),
    ("--color-on-accent", "--color-accent", 4.5, "Primary button text"),
    ("--color-on-accent", "--color-accent-hover", 4.5, "Primary button text, hovered"),
    ("--color-border-strong", "--color-surface", 3.0, "Input and button edges"),
    ("--color-focus", "--color-page", 3.0, "Focus ring"),
    ("--color-focus", "--color-surface", 3.0, "Focus ring on panels"),
    ("--color-success", "--color-success-soft", 4.5, "Passed check"),
    ("--color-warning", "--color-warning-soft", 4.5, "Warning"),
    ("--color-danger", "--color-danger-soft", 4.5, "Error"),
    ("--color-danger", "--color-surface", 4.5, "Field error text"),
    ("--color-text", "--color-danger-soft", 4.5, "Text in an error box"),
    ("--color-text", "--color-warning-soft", 4.5, "Text in a warning box"),
    ("--color-text", "--color-accent-soft", 4.5, "Text in the running status"),
    ("--plot-positive", "--plot-shade-positive", 3.0, "Positive bar on its shading"),
    ("--plot-negative-edge", "--plot-shade-negative", 3.0, "Negative bar's edge on its shading"),
    ("--plot-negative-edge", "--color-surface", 3.0, "Negative bar's edge"),
    ("--plot-count", "--color-surface", 3.0, "Count bar"),
    ("--plot-curve", "--color-surface", 3.0, "Growth curve"),
    ("--plot-curve", "--plot-positive", 3.0, "Growth curve across a positive bar"),
    ("--plot-curve", "--plot-shade-positive", 3.0, "Growth curve on positive shading"),
    ("--plot-curve", "--plot-shade-negative", 3.0, "Growth curve on negative shading"),
    ("--plot-best", "--color-surface", 3.0, "Best fitness line"),
    ("--plot-mean", "--color-surface", 3.0, "Mean fitness line"),
]


def _lin(c: float) -> float:
    c /= 255
    return c / 12.92 if c <= 0.04045 else ((c + 0.055) / 1.055) ** 2.4


def luminance(hex_colour: str) -> float:
    h = hex_colour.lstrip("#")
    r, g, b = (int(h[i : i + 2], 16) for i in (0, 2, 4))
    return 0.2126 * _lin(r) + 0.7152 * _lin(g) + 0.0722 * _lin(b)


def contrast(a: str, b: str) -> float:
    la, lb = luminance(a), luminance(b)
    hi, lo = max(la, lb), min(la, lb)
    return (hi + 0.05) / (lo + 0.05)


def contrast_rows():
    rows = []
    for fg, bg, need, role in CONTRAST_PAIRS:
        lt = contrast(TOKENS["light"][fg], TOKENS["light"][bg])
        dk = contrast(TOKENS["dark"][fg], TOKENS["dark"][bg])
        rows.append((fg, bg, need, role, lt, dk))
    return rows


def tokens_markdown() -> str:
    lines = ["| Token | Light | Dark |", "| --- | --- | --- |"]
    for k in TOKENS["light"]:
        lines.append(f"| `{k}` | `{TOKENS['light'][k]}` | `{TOKENS['dark'][k]}` |")
    lines += ["", "| Foreground | Background | Needs | Light | Dark | Role |",
              "| --- | --- | --- | --- | --- | --- |"]
    for fg, bg, need, role, lt, dk in contrast_rows():
        lines.append(f"| `{fg}` | `{bg}` | {need:g}:1 | {lt:.2f} | {dk:.2f} | {role} |")
    return "\n".join(lines)


# --------------------------------------------------------------------------------------------
# Data from reference/output/
# --------------------------------------------------------------------------------------------


def read_rows(path: Path) -> list[list[str]]:
    with open(path, newline="") as f:
        return list(csv.reader(f))


def read_wide(path: Path):
    rows = read_rows(path)
    dates = [date.fromisoformat(d) for d in rows[0][1:]]
    mids = [float(r[0]) for r in rows[1:]]
    mat = [[float(x) if x not in ("", "NA") else math.nan for x in r[1:]] for r in rows[1:]]
    return mids, dates, mat


def read_named(path: Path) -> dict[str, float]:
    out = {}
    for r in read_rows(path)[1:]:
        try:
            out[r[0]] = float(r[1])
        except ValueError:
            out[r[0]] = r[1] == "TRUE"
    return out


def yeardec(d: date) -> float:
    # TropFishR's date2yeardec: the year plus the day of the year (from 0) over its length.
    start = date(d.year, 1, 1)
    days = (date(d.year + 1, 1, 1) - start).days
    return d.year + (d - start).days / days


def fmt(x: float, places: int, sign: bool = False) -> str:
    s = f"{x:.{places}f}"
    if s.startswith("-"):
        s = "−" + s[1:]
    elif sign and x > 0:
        s = "+" + s
    return s


def grouped(n: float) -> str:
    return f"{int(round(n)):,}"


SYN4 = OUT / "elefan_ga" / "elefan_ga_example"
SYN4_MIDS, SYN4_DATES, SYN4_COUNTS = read_wide(SYN4 / "input.csv")
_, _, SYN4_SCORES = read_wide(OUT / "restructure" / "synLFQ4_ma11" / "rcounts.csv")
SYN4_ASP = float(read_rows(OUT / "restructure" / "synLFQ4_ma11" / "summary.csv")[1][0])
GA_PAR = read_named(SYN4 / "par.csv")
GA_ARGS = read_named(SYN4 / "args.csv")
GA_RESULT = dict(zip(*read_rows(SYN4 / "result.csv")[:2]))
GA_SUMMARY = [(float(a), float(b)) for a, b in read_rows(SYN4 / "summary.csv")[1:]]
TRUE = OUT / "fitcurves" / "fitcurves_synLFQ4_true_flagged"
TRUE_PAR = dict(zip(read_rows(TRUE / "par.csv")[0], map(float, read_rows(TRUE / "par.csv")[1])))
TRUE_SCORE = dict(zip(read_rows(TRUE / "scores.csv")[0], read_rows(TRUE / "scores.csv")[1]))
TRUE_LT = [(float(t), float(lt), int(c)) for t, lt, c, _ in read_rows(TRUE / "Lt.csv")[1:]]

RSA = OUT / "elefan" / "elefan_vignette_cross"
_rsa = read_rows(RSA / "score_mat.csv")
RSA_LINF = [float(x) for x in _rsa[0][1:]]
RSA_K = [float(r[0]) for r in _rsa[1:]]
RSA_SCORE = [[float(x) for x in r[1:]] for r in _rsa[1:]]
RSA_RESULT = read_named(RSA / "result.csv")

ALBA_MIDS, ALBA_DATES, _ = read_wide(OUT / "restructure" / "alba_ma7" / "input.csv")
SYN7_MIDS, SYN7_DATES, _ = read_wide(OUT / "restructure" / "synLFQ7_ma11" / "input.csv")
COMMIT = (ROOT / "reference" / "TROPFISHR_COMMIT").read_text().strip()[:7]


def vbgf_curves(par: dict[str, float], t_from: float, t_to: float, l_max: float, step=0.01,
                agemax: int = 6):
    """Cohort curves of the seasonal VBGF, one per year, born at t_anchor (for drawing only)."""
    linf, k, ta = par["Linf"], par["K"], par["t_anchor"]
    c, ts = par.get("C", 0.0), par.get("ts", 0.0)

    def s(t):
        return c * k / (2 * math.pi) * math.sin(2 * math.pi * (t - ts))

    curves = []
    for year in range(int(math.floor(t_from)) - agemax, int(math.ceil(t_to)) + 1):
        tb = year + ta
        pts = []
        t = max(tb, t_from)
        while t <= t_to + 1e-9:
            lt = linf * (1 - math.exp(-k * (t - tb) - (s(t) - s(tb))))
            if lt <= l_max:
                pts.append((t, lt))
            t += step
        if len(pts) > 1:
            curves.append(pts)
    return curves


def lt_curves(lt_rows):
    by = {}
    for t, lt, c in lt_rows:
        by.setdefault(c, []).append((t, lt))
    return list(by.values())


# --------------------------------------------------------------------------------------------
# SVG plots. Colours come from classes styled with the tokens, so one SVG serves both themes.
# --------------------------------------------------------------------------------------------


def esc(s) -> str:
    return html.escape(str(s), quote=True)


HOVER_XY: list[float] = []  # where the last plot's hovered bar is, to place its tooltip
MONTHS = "Jan Feb Mar Apr May Jun Jul Aug Sep Oct Nov Dec".split()


def lfq_plot(mids, dates, mat, *, kind="scores", style="bars", shading=True, curves=None,
             curve_style="solid", w=760, h=500, hover=None, title="", hist_sc=0.5,
             legend=True, small=False):
    """plot.lfq: bars per sample (positive to the left of the date, negative to the right)."""
    ml, mr, mt, mb = (44, 10, 8, 40) if small else (52, 14, 10, 46)
    pw, ph = w - ml - mr, h - mt - mb
    xs = [yeardec(d) for d in dates]
    gaps = [b - a for a, b in zip(xs, xs[1:])] or [1 / 12]
    bw = [b - a for a, b in zip(mids, mids[1:])] or [1.0]
    lower = [m - bw[0] / 2 if i == 0 else m - bw[i - 1] / 2 for i, m in enumerate(mids)]
    upper = [m + (bw[i] if i < len(bw) else bw[-1]) / 2 for i, m in enumerate(mids)]
    x0, x1 = xs[0] - gaps[0] / 2, xs[-1] + gaps[-1] / 2
    y0, y1 = lower[0], upper[-1]

    def X(x):
        return ml + (x - x0) / (x1 - x0) * pw

    def Y(y):
        return mt + ph - (y - y0) / (y1 - y0) * ph

    vmax = max(abs(v) for row in mat for v in row if not math.isnan(v)) or 1
    heat = " plot-heatmap" if style == "heatmap" else ""
    out = [f'<svg class="plot{heat}" viewBox="0 0 {w} {h}" width="{w}" height="{h}" role="img" '
           f'aria-label="{esc(title)}">']
    out.append(f'<rect class="p-bg" x="{ml}" y="{mt}" width="{pw}" height="{ph}"/>')
    # Cells: shading behind the bars, or the heatmap itself.
    bounds = [x0] + [(a + b) / 2 for a, b in zip(xs, xs[1:])] + [x1]
    if style == "heatmap" or (shading and kind == "scores"):
        for i in range(len(xs)):
            for j in range(len(mids)):
                v = mat[j][i]
                if math.isnan(v) or v == 0:
                    continue
                xa, xb = X(bounds[i]), X(bounds[i + 1])
                ya, yb = Y(upper[j]), Y(lower[j])
                if style == "heatmap":
                    step = min(3, 1 + int(abs(v) / vmax * 3 - 1e-9))
                    cls = f'h-{"p" if v > 0 else "n"}{step}'
                    out.append(f'<rect class="{cls}" x="{xa:.1f}" y="{ya:.1f}" '
                               f'width="{xb - xa + 0.4:.1f}" height="{yb - ya + 0.4:.1f}"/>')
                else:
                    op = abs(v) / vmax
                    if op < 0.05:
                        continue  # too pale to see
                    cls = "s-pos" if v > 0 else "s-neg"
                    out.append(f'<rect class="{cls}" x="{xa:.1f}" y="{ya:.1f}" width="{xb - xa:.1f}" '
                               f'height="{yb - ya:.1f}" fill-opacity="{op:.2f}"/>')
    # Grid and axes.
    ystep = 10 if (y1 - y0) > 30 else (2 if (y1 - y0) > 8 else 1)
    yt = math.ceil(y0 / ystep) * ystep
    while yt <= y1:
        out.append(f'<line class="p-grid" x1="{ml}" x2="{ml + pw}" y1="{Y(yt):.1f}" y2="{Y(yt):.1f}"/>')
        out.append(f'<text class="p-tick" x="{ml - 6}" y="{Y(yt) + 4:.1f}" text-anchor="end">{yt:g}</text>')
        yt += ystep
    # Month ticks; labels every month when there is room, else every third; years under January.
    first = date(dates[0].year, dates[0].month, 1)
    m = first
    months_span = (dates[-1].year - first.year) * 12 + dates[-1].month - first.month + 2
    every = 1 if pw / months_span > 34 else 3
    years_done = set()
    while yeardec(m) <= x1:
        xm = yeardec(m)
        if xm >= x0:
            out.append(f'<line class="p-axis" x1="{X(xm):.1f}" x2="{X(xm):.1f}" y1="{mt + ph}" '
                       f'y2="{mt + ph + 4}"/>')
            if (m.month - 1) % every == 0:
                out.append(f'<text class="p-tick" x="{X(xm):.1f}" y="{mt + ph + 16}" '
                           f'text-anchor="middle">{MONTHS[m.month - 1]}</text>')
            if m.year not in years_done and (m.month == 1 or not years_done):
                years_done.add(m.year)
                out.append(f'<text class="p-tick p-year" x="{X(xm):.1f}" y="{mt + ph + 31}" '
                           f'text-anchor="start">{m.year}</text>')
        m = date(m.year + (m.month == 12), m.month % 12 + 1, 1)
    # Bars.
    if style == "bars":
        sc = min(gaps) * hist_sc / vmax
        for i, xd in enumerate(xs):
            for j in range(len(mids)):
                v = mat[j][i]
                if math.isnan(v) or v == 0:
                    continue
                xa, xb = sorted((X(xd), X(xd - v * sc)))
                ya, yb = Y(upper[j]), Y(lower[j])
                cls = "b-count" if kind == "counts" else ("b-pos" if v > 0 else "b-neg")
                out.append(f'<rect class="{cls}" x="{xa:.1f}" y="{ya:.1f}" width="{max(xb - xa, 0.6):.1f}" '
                           f'height="{yb - ya:.1f}"/>')
        for xd in xs:
            out.append(f'<line class="p-date" x1="{X(xd):.1f}" x2="{X(xd):.1f}" y1="{mt}" y2="{mt + ph}"/>')
    # Curves, each over a halo.
    if curves:
        for pts in curves:
            pts = [(t, lt) for t, lt in pts if x0 <= t <= x1 and lt >= y0]
            if len(pts) < 2:
                continue
            d = "M" + " L".join(f"{X(t):.1f},{Y(lt):.1f}" for t, lt in pts)
            out.append(f'<path class="c-halo" d="{d}"/>')
            out.append(f'<path class="c-line{" c-dash" if curve_style == "dash" else ""}" d="{d}"/>')
    out.append(f'<rect class="p-frame" x="{ml}" y="{mt}" width="{pw}" height="{ph}"/>')
    out.append(f'<text class="p-label" transform="translate({14 if small else 16},{mt + ph / 2:.0f}) '
               f'rotate(-90)" text-anchor="middle">Length (cm)</text>')
    if hover:
        i, j = hover
        xd, v = xs[i], mat[j][i]
        sc = min(gaps) * hist_sc / vmax
        xa, xb = sorted((X(xd), X(xd - v * sc)))
        ya, yb = Y(upper[j]), Y(lower[j])
        out.append(f'<rect class="p-hover" x="{xa - 1.5:.1f}" y="{ya - 1.5:.1f}" '
                   f'width="{xb - xa + 3:.1f}" height="{yb - ya + 3:.1f}"/>')
        HOVER_XY[:] = [xb, ya]
    out.append("</svg>")
    return "".join(out)


def tooltip_html(i, j, mids, dates, counts, scores, left, top):
    return (f'<div class="tooltip" style="left:{left}px;top:{top}px" role="tooltip">'
            f'<div class="mono">{dates[i].isoformat()}</div>'
            f'<dl><dt>Length</dt><dd>{mids[j]:g} cm</dd>'
            f'<dt>Count</dt><dd>{grouped(counts[j][i])}</dd>'
            f'<dt>Score</dt><dd>{fmt(scores[j][i], 3, True)}</dd></dl></div>')


def fitness_plot(summary, upto, maxiter, w=640, h=180):
    ml, mr, mt, mb = 44, 12, 10, 30
    pw, ph = w - ml - mr, h - mt - mb
    lo = 0.0
    hi = 0.5

    def X(g):
        return ml + (g - 1) / max(maxiter - 1, 1) * pw

    def Y(v):
        return mt + ph - (v - lo) / (hi - lo) * ph

    out = [f'<svg class="plot" viewBox="0 0 {w} {h}" width="{w}" height="{h}" role="img" '
           f'aria-label="Best and mean fitness by generation">']
    out.append(f'<rect class="p-bg" x="{ml}" y="{mt}" width="{pw}" height="{ph}"/>')
    for v in (0.1, 0.2, 0.3, 0.4, 0.5):
        out.append(f'<line class="p-grid" x1="{ml}" x2="{ml + pw}" y1="{Y(v):.1f}" y2="{Y(v):.1f}"/>')
        out.append(f'<text class="p-tick" x="{ml - 6}" y="{Y(v) + 4:.1f}" text-anchor="end">{v:.1f}</text>')
    for g in range(10, maxiter + 1, 10):
        out.append(f'<text class="p-tick" x="{X(g):.1f}" y="{mt + ph + 16}" text-anchor="middle">{g}</text>')
    out.append(f'<text class="p-tick" x="{X(1):.1f}" y="{mt + ph + 16}" text-anchor="middle">1</text>')
    pts = summary[:upto]
    best = "M" + " L".join(f"{X(g + 1):.1f},{Y(b):.1f}" for g, (b, _) in enumerate(pts))
    mean = "M" + " L".join(f"{X(g + 1):.1f},{Y(m):.1f}" for g, (_, m) in enumerate(pts))
    out.append(f'<path class="f-mean" d="{mean}"/>')
    out.append(f'<path class="f-best" d="{best}"/>')
    for g, (b, _) in enumerate(pts):
        out.append(f'<circle class="f-best-pt" cx="{X(g + 1):.1f}" cy="{Y(b):.1f}" r="2.2"/>')
    out.append(f'<rect class="p-frame" x="{ml}" y="{mt}" width="{pw}" height="{ph}"/>')
    out.append(f'<text class="p-label" x="{ml + pw / 2:.0f}" y="{h - 2}" text-anchor="middle">Generation</text>')
    out.append("</svg>")
    return "".join(out)


def surface_plot(linf, ks, score, best, w=720, h=520):
    ml, mr, mt, mb = 56, 90, 10, 46
    pw, ph = w - ml - mr, h - mt - mb
    lk = [math.log(k) for k in ks]
    dl = linf[1] - linf[0]

    def edges(v):
        mid = [(a + b) / 2 for a, b in zip(v, v[1:])]
        return [v[0] - (mid[0] - v[0])] + mid + [v[-1] + (v[-1] - mid[-1])]

    ke = edges(lk)
    x0, x1 = linf[0] - dl / 2, linf[-1] + dl / 2
    y0, y1 = ke[0], ke[-1]

    def X(x):
        return ml + (x - x0) / (x1 - x0) * pw

    def Y(y):
        return mt + ph - (y - y0) / (y1 - y0) * ph

    vmax = max(max(r) for r in score)
    out = [f'<svg class="plot" viewBox="0 0 {w} {h}" width="{w}" height="{h}" role="img" '
           f'aria-label="ELEFAN score surface over Linf and K">']
    for i, kk in enumerate(lk):
        for j, li in enumerate(linf):
            v = score[i][j]
            b = min(8, int(v / vmax * 9))
            out.append(f'<rect fill="{VIRIDIS[b]}" x="{X(li - dl / 2):.1f}" y="{Y(ke[i + 1]):.1f}" '
                       f'width="{X(li + dl / 2) - X(li - dl / 2) + 0.5:.1f}" '
                       f'height="{Y(ke[i]) - Y(ke[i + 1]) + 0.5:.1f}"/>')
    for v in range(8, 21, 2):
        out.append(f'<text class="p-tick" x="{X(v):.1f}" y="{mt + ph + 16}" text-anchor="middle">{v}</text>')
    for k in (0.1, 0.2, 0.5, 1, 2, 4):
        out.append(f'<text class="p-tick" x="{ml - 6}" y="{Y(math.log(k)) + 4:.1f}" text-anchor="end">{k:g}</text>')
        out.append(f'<line class="p-axis" x1="{ml - 4}" x2="{ml}" y1="{Y(math.log(k)):.1f}" y2="{Y(math.log(k)):.1f}"/>')
    bx, by = X(best[0]), Y(math.log(best[1]))
    HOVER_XY[:] = [bx, by]
    out.append(f'<circle class="sf-best-halo" cx="{bx:.1f}" cy="{by:.1f}" r="9"/>')
    out.append(f'<path class="sf-best" d="M{bx - 6:.1f},{by - 6:.1f} L{bx + 6:.1f},{by + 6:.1f} '
               f'M{bx - 6:.1f},{by + 6:.1f} L{bx + 6:.1f},{by - 6:.1f}"/>')
    out.append(f'<rect class="p-frame" x="{ml}" y="{mt}" width="{pw}" height="{ph}"/>')
    out.append(f'<text class="p-label" x="{ml + pw / 2:.0f}" y="{h - 4}" text-anchor="middle">Linf (cm)</text>')
    out.append(f'<text class="p-label" transform="translate(16,{mt + ph / 2:.0f}) rotate(-90)" '
               f'text-anchor="middle">K (per year, log scale)</text>')
    # Colour bar.
    cx = ml + pw + 24
    for b in range(9):
        out.append(f'<rect fill="{VIRIDIS[b]}" x="{cx}" y="{mt + ph - (b + 1) * ph / 9:.1f}" width="14" '
                   f'height="{ph / 9 + 0.5:.1f}"/>')
    out.append(f'<rect class="p-frame" x="{cx}" y="{mt}" width="14" height="{ph}"/>')
    for v in (0, 0.2, 0.4, 0.6):
        yy = mt + ph - v / vmax * ph
        if yy >= mt:
            out.append(f'<text class="p-tick" x="{cx + 20}" y="{yy + 4:.1f}">{v:.1f}</text>')
    out.append(f'<text class="p-label" x="{cx}" y="{mt + ph + 30}">Rn</text>')
    out.append("</svg>")
    return "".join(out)


# --------------------------------------------------------------------------------------------
# HTML
# --------------------------------------------------------------------------------------------

CSS = r"""
*,*::before,*::after{box-sizing:border-box}
html{-webkit-text-size-adjust:100%}
body{margin:0;background:#e9ecef;color:#141a20;
  font:14px/1.5 system-ui,-apple-system,"Segoe UI",Roboto,"Noto Sans",sans-serif}
.mono,code,kbd{font-family:ui-monospace,"SF Mono",Menlo,Consolas,"Liberation Mono",monospace}
.num{font-variant-numeric:tabular-nums}
/* The board's own chrome (not part of the design) */
.doc{max-width:1488px;margin:0 auto;padding:24px 24px 8px}
.doc h1{font-size:24px;line-height:1.25;margin:0 0 4px}
.doc p{max-width:60rem;margin:4px 0;color:#3d4650}
.doc .mock{display:inline-block;margin:8px 0;padding:4px 10px;border-radius:999px;background:#fff3c4;
  color:#5c4400;border:1px solid #d9b84a;font-size:12px;font-weight:600}
.doc nav{display:flex;flex-wrap:wrap;gap:6px;margin:12px 0 4px}
.doc nav a{font-size:13px;padding:3px 10px;border-radius:999px;border:1px solid #c4ccd3;background:#fff;
  color:#0a6670;text-decoration:none}
.doc nav a[aria-current]{background:#0a6670;color:#fff;border-color:#0a6670}
.notes{max-width:1488px;margin:0 auto;padding:0 24px}
.notes details{background:#fff;border:1px solid #d6dce1;border-radius:8px;padding:8px 14px;margin:8px 0 0}
.notes summary{cursor:pointer;font-weight:600}
.notes li{margin:2px 0}
.state{max-width:1488px;margin:0 auto;padding:20px 24px 8px}
.state>h2{font-size:15px;margin:0 0 8px;color:#2b333b;font-weight:600}
.state>h2 span{font-weight:400;color:#56616c}
.scroller{overflow-x:auto;padding-bottom:8px}

/* ------------------------------------------------------------------ the app */
.theme{background:var(--color-page);color:var(--color-text);border-radius:10px;
  border:1px solid #9aa4ae;overflow:hidden;width:1440px;position:relative}
.theme[data-theme=dark]{border-color:#000}
.theme a{color:var(--color-accent);text-underline-offset:2px}
.theme .muted{color:var(--color-text-muted)}
.theme .mono{font-size:.92em}
.appbar{display:flex;align-items:center;gap:16px;height:48px;padding:0 16px;
  background:var(--color-surface);border-bottom:1px solid var(--color-border)}
.logo{display:flex;align-items:center;gap:8px;font-weight:650;font-size:16px;letter-spacing:-.01em}
.logo svg{display:block}
.ctx{display:flex;align-items:baseline;gap:10px;min-width:0;padding-left:16px;
  border-left:1px solid var(--color-border);height:24px;line-height:24px}
.ctx .file{font-weight:600}
.ctx .meta{color:var(--color-text-muted);font-size:13px;white-space:nowrap}
.appbar .spacer{flex:1}
.local{display:inline-flex;align-items:center;gap:6px;font-size:13px;color:var(--color-text-muted)}
.local svg{color:var(--color-success)}
.iconbtn{display:inline-grid;place-items:center;width:32px;height:32px;border-radius:6px;
  border:1px solid transparent;color:var(--color-text-muted);background:none}
.quietlink{font-size:13px;color:var(--color-text-muted)!important;text-decoration:none}

.btn{display:inline-flex;align-items:center;justify-content:center;gap:6px;height:32px;padding:0 12px;
  border-radius:6px;border:1px solid var(--color-border-strong);background:var(--color-surface);
  color:var(--color-text);font:inherit;font-weight:500;font-size:14px;white-space:nowrap;text-decoration:none}
.btn-primary{background:var(--color-accent);border-color:var(--color-accent);color:var(--color-on-accent)}
.btn-lg{height:40px;padding:0 18px;font-size:15px}
.btn-sm{height:28px;padding:0 10px;font-size:13px}
.btn-ghost{border-color:transparent;background:none;color:var(--color-text-muted)}
.btn[disabled]{opacity:.45}
.btn-block{width:100%}
.focus-demo{outline:2px solid var(--color-focus);outline-offset:2px}

.badge{display:inline-flex;align-items:center;gap:4px;height:20px;padding:0 8px;border-radius:999px;
  font-size:12px;font-weight:600;white-space:nowrap}
.b-success{background:var(--color-success-soft);color:var(--color-success)}
.b-warning{background:var(--color-warning-soft);color:var(--color-warning)}
.b-danger{background:var(--color-danger-soft);color:var(--color-danger)}
.b-neutral{background:var(--color-surface-sunken);color:var(--color-text-muted)}
.b-accent{background:var(--color-accent-soft);color:var(--color-accent)}

.group-label{font-size:12px;font-weight:600;letter-spacing:.05em;text-transform:uppercase;
  color:var(--color-text-muted);margin:0 0 8px}
h1.page{font-size:24px;line-height:1.25;margin:0;font-weight:650;letter-spacing:-.01em}
h2.section{font-size:16px;line-height:1.3;margin:0;font-weight:650}
.lead{font-size:16px;color:var(--color-text-muted);margin:6px 0 0;max-width:44rem}
.panel{background:var(--color-surface);border:1px solid var(--color-border);border-radius:8px}

/* Workspace */
.ws{display:grid;grid-template-columns:304px minmax(0,1fr) 320px;min-height:860px}
.rail{background:var(--color-surface);border-right:1px solid var(--color-border);padding:4px 0 24px}
.rsec{border-bottom:1px solid var(--color-border);padding:12px 16px 14px}
.rsec>header{display:flex;flex-wrap:wrap;align-items:baseline;justify-content:space-between;gap:2px 8px;margin-bottom:10px}
.rsec>header h2{font-size:13px;font-weight:650;letter-spacing:.05em;text-transform:uppercase;margin:0;white-space:nowrap}
.rsec>header .sum{font-size:12px;color:var(--color-text-muted)}
.rsec.closed>header{margin:0}
.rsec .step{display:inline-grid;place-items:center;width:18px;height:18px;border-radius:50%;
  background:var(--color-surface-sunken);color:var(--color-text-muted);font-size:11px;font-weight:700;margin-right:6px;
  letter-spacing:0}
.rsec .step.done{background:var(--color-accent-soft);color:var(--color-accent)}
.field{display:grid;grid-template-columns:88px minmax(0,1fr);align-items:center;gap:4px 10px;margin:8px 0}
.field>label{font-size:13px;line-height:1.2}
.field>label .r{display:block;font-family:ui-monospace,"SF Mono",Menlo,Consolas,monospace;font-size:13px;
  color:var(--color-text);font-weight:600}
.field>label .p{display:block;font-size:12px;color:var(--color-text-muted);font-weight:400}
.field .hint{grid-column:2;font-size:12px;color:var(--color-text-muted)}
.field .err{grid-column:1/-1;font-size:12px;color:var(--color-danger);display:flex;gap:4px;align-items:flex-start}
.input{display:flex;align-items:center;height:30px;border:1px solid var(--color-border-strong);border-radius:6px;
  background:var(--color-surface);padding:0 8px;font-size:14px;font-variant-numeric:tabular-nums;min-width:0}
.input .u{margin-left:auto;padding-left:6px;color:var(--color-text-muted);font-size:12px}
.input.ph{color:var(--color-text-muted)}
.input.invalid{border-color:var(--color-danger);box-shadow:inset 0 0 0 1px var(--color-danger)}
.input[aria-disabled]{background:var(--color-surface-sunken);border-color:var(--color-border);color:var(--color-text-muted)}
.stepper{display:inline-flex;align-items:stretch;height:30px;border:1px solid var(--color-border-strong);border-radius:6px;overflow:hidden}
.stepper span{display:grid;place-items:center;min-width:30px;padding:0 6px;font-variant-numeric:tabular-nums}
.stepper span:first-child,.stepper span:last-child{color:var(--color-text-muted);background:var(--color-surface-sunken)}
.stepper span:nth-child(2){min-width:40px;font-weight:600;border-left:1px solid var(--color-border);border-right:1px solid var(--color-border)}
.check{display:flex;align-items:center;gap:8px;font-size:13px;margin:8px 0}
.box{display:inline-grid;place-items:center;width:16px;height:16px;border:1.5px solid var(--color-border-strong);border-radius:4px;flex:none}
.box.on{background:var(--color-accent);border-color:var(--color-accent);color:var(--color-on-accent)}
.seg{display:inline-flex;border:1px solid var(--color-border-strong);border-radius:6px;overflow:hidden;height:30px}
.seg span{display:grid;place-items:center;padding:0 10px;font-size:13px;color:var(--color-text-muted);white-space:nowrap}
.seg span+span{border-left:1px solid var(--color-border)}
.seg span[aria-pressed=true]{background:var(--color-accent-soft);color:var(--color-accent);font-weight:600}
.seg.full{display:flex}.seg.full span{flex:1}
.readout{display:flex;justify-content:space-between;align-items:baseline;font-size:13px;
  padding:6px 8px;background:var(--color-surface-sunken);border-radius:6px;margin-top:8px}
.readout b{font-variant-numeric:tabular-nums;font-weight:600}
.bounds{width:100%;border-collapse:collapse;font-size:13px;margin:6px 0 4px}
.bounds th{font-size:12px;font-weight:600;color:var(--color-text-muted);text-align:left;padding:2px 4px 4px}
.bounds td{padding:3px 4px}
.bounds td:first-child{font-family:ui-monospace,"SF Mono",Menlo,Consolas,monospace;font-weight:600;width:72px}
.bounds .input{height:28px}
.disclosure{display:flex;align-items:center;gap:6px;font-size:13px;font-weight:600;margin:12px 0 4px}
.grid2{display:grid;grid-template-columns:1fr 1fr;gap:4px 12px}
.grid2 .field{grid-template-columns:1fr;gap:2px;margin:4px 0}
.note{font-size:12px;color:var(--color-text-muted);margin:6px 0 0}

.main{padding:16px 20px 24px;min-width:0}
.toolbar{display:flex;align-items:center;gap:12px;flex-wrap:wrap;margin-bottom:10px}
.toolbar .spacer{flex:1}
.toolbar .lbl{font-size:12px;color:var(--color-text-muted);margin-right:-4px}
.plotwrap{position:relative;background:var(--color-surface);border:1px solid var(--color-border);border-radius:8px;padding:10px 8px 6px}
.legend{display:flex;flex-wrap:wrap;gap:6px 18px;align-items:center;font-size:12px;color:var(--color-text-muted);padding:6px 6px 2px}
.legend i{display:inline-block;vertical-align:-2px;margin-right:6px}
.lg-pos{width:14px;height:10px;background:var(--plot-positive)}
.lg-neg{width:14px;height:10px;background:var(--color-surface);border:1px solid var(--plot-negative-edge)}
.lg-count{width:14px;height:10px;background:var(--plot-count)}
.lg-curve{width:22px;height:0;border-top:2.5px solid var(--plot-curve)}
.lg-curve.dash{border-top-style:dashed}
.lg-best{width:22px;height:0;border-top:2px solid var(--plot-best)}
.lg-mean{width:22px;height:0;border-top:2px dashed var(--plot-mean)}
.lg-shade{width:22px;height:10px;background:linear-gradient(90deg,var(--plot-shade-negative),var(--color-surface),var(--plot-shade-positive))}
.caption{font-size:12px;color:var(--color-text-muted);margin:6px 6px 0}

.plot{display:block;max-width:100%;height:auto;font-family:system-ui,-apple-system,"Segoe UI",Roboto,sans-serif}
.plot .p-bg{fill:var(--color-surface)}
.plot .p-frame{fill:none;stroke:var(--color-border-strong);stroke-width:1}
.plot .p-grid{stroke:var(--plot-grid);stroke-width:1}
.plot .p-axis{stroke:var(--color-border-strong);stroke-width:1}
.plot .p-date{stroke:var(--color-border-strong);stroke-width:.6}
.plot .p-tick{fill:var(--color-text-muted);font-size:11px;font-variant-numeric:tabular-nums}
.plot .p-year{fill:var(--color-text);font-weight:600}
.plot .p-label{fill:var(--color-text-muted);font-size:12px}
.plot .s-pos{fill:var(--plot-shade-positive)}
.plot .s-neg{fill:var(--plot-shade-negative)}
.plot .b-pos{fill:var(--plot-positive);stroke:var(--plot-positive);stroke-width:.5}
.plot .b-neg{fill:var(--color-surface);stroke:var(--plot-negative-edge);stroke-width:.8}
.plot .b-count{fill:var(--plot-count)}
.plot .c-halo{fill:none;stroke:var(--color-surface);stroke-width:5;stroke-linejoin:round;stroke-linecap:round;opacity:.9}
.plot .c-line{fill:none;stroke:var(--plot-curve);stroke-width:2.2;stroke-linejoin:round;stroke-linecap:round}
.plot .c-dash{stroke-dasharray:6 4}
.plot-heatmap .c-line{stroke:var(--color-text)}
.plot .p-hover{fill:none;stroke:var(--color-focus);stroke-width:2}
.plot .h-n3{fill:var(--plot-div-n3)}.plot .h-n2{fill:var(--plot-div-n2)}.plot .h-n1{fill:var(--plot-div-n1)}
.plot .h-p1{fill:var(--plot-div-p1)}.plot .h-p2{fill:var(--plot-div-p2)}.plot .h-p3{fill:var(--plot-div-p3)}
.plot .f-best{fill:none;stroke:var(--plot-best);stroke-width:2}
.plot .f-best-pt{fill:var(--plot-best)}
.plot .f-mean{fill:none;stroke:var(--plot-mean);stroke-width:1.6;stroke-dasharray:5 3}
.plot .sf-best{stroke:#fff;stroke-width:2.5;fill:none}
.plot .sf-best-halo{fill:none;stroke:#000;stroke-width:1.5;opacity:.6}
.divscale{display:inline-flex;height:10px;width:120px;border:1px solid var(--color-border)}
.divscale i{flex:1;margin:0!important;height:100%}

.tooltip{position:absolute;z-index:2;background:var(--color-surface);border:1px solid var(--color-border-strong);
  border-radius:6px;padding:6px 10px;font-size:12px;box-shadow:0 4px 14px rgb(0 0 0 / .18);min-width:150px}
.tooltip .mono{font-weight:600;font-size:12px;margin-bottom:2px}
.tooltip dl{display:grid;grid-template-columns:auto auto;gap:0 12px;margin:0}
.tooltip dt{color:var(--color-text-muted)}
.tooltip dd{margin:0;text-align:right;font-variant-numeric:tabular-nums}

.side{background:var(--color-surface);border-left:1px solid var(--color-border);padding:16px 16px 24px}
.side h2{font-size:16px;margin:0 0 2px;font-weight:650}
.empty{color:var(--color-text-muted);font-size:13px;border:1px dashed var(--color-border-strong);border-radius:8px;padding:16px;margin-top:12px}
.est{width:100%;border-collapse:collapse;margin:10px 0 4px}
.est td{padding:7px 0;border-top:1px solid var(--color-border);vertical-align:baseline}
.est tr:first-child td{border-top:0}
.est td.k{width:84px}
.est td.k .r{font-family:ui-monospace,"SF Mono",Menlo,Consolas,monospace;font-weight:600;font-size:13px}
.est td.k .p{display:block;font-size:11px;color:var(--color-text-muted);line-height:1.2}
.est td.v{text-align:right;font-variant-numeric:tabular-nums;font-size:18px;font-weight:600;white-space:nowrap}
.est td.v .u{font-size:12px;font-weight:400;color:var(--color-text-muted);margin-left:3px}
.est td.v .sub{display:block;font-size:11px;font-weight:400;color:var(--color-text-muted)}
.est tr.lead td.v{font-size:22px}
.kv{display:grid;grid-template-columns:auto 1fr;gap:3px 12px;font-size:12px;margin:8px 0 0}
.kv dt{color:var(--color-text-muted)}
.kv dd{margin:0;font-family:ui-monospace,"SF Mono",Menlo,Consolas,monospace;font-variant-numeric:tabular-nums;text-align:right;font-size:12px}
.status{display:flex;gap:8px;align-items:flex-start;padding:8px 10px;border-radius:6px;font-size:13px;margin:10px 0}
.status.ok{background:var(--color-success-soft);color:var(--color-text)}
.status.ok svg{color:var(--color-success)}
.status.warn{background:var(--color-warning-soft)}
.status.warn svg{color:var(--color-warning)}
.status.run{background:var(--color-accent-soft)}
.status svg{flex:none;margin-top:2px}
.exports{display:grid;gap:6px;margin-top:8px}
.codeblock{font-family:ui-monospace,"SF Mono",Menlo,Consolas,monospace;font-size:11.5px;line-height:1.5;
  background:var(--color-surface-sunken);border:1px solid var(--color-border);border-radius:6px;padding:8px 10px;
  white-space:pre;overflow:hidden;color:var(--color-text)}
.hr{height:1px;background:var(--color-border);margin:16px 0}

.progress{margin-top:14px;background:var(--color-surface);border:1px solid var(--color-border);border-radius:8px;padding:12px 14px}
.progress header{display:flex;align-items:center;gap:12px}
.progress header h2{font-size:15px;margin:0;font-weight:650}
.bar{height:6px;border-radius:3px;background:var(--color-surface-sunken);overflow:hidden;margin:10px 0 8px}
.bar>i{display:block;height:100%;background:var(--color-accent)}
.stats{display:flex;gap:28px;font-size:13px;flex-wrap:wrap}
.stats div{display:flex;flex-direction:column}
.stats dt{font-size:12px;color:var(--color-text-muted)}
.stats dd{margin:0;font-variant-numeric:tabular-nums;font-weight:600;font-size:15px}

/* Load page */
.loadmain{max-width:1120px;margin:0 auto;padding:40px 24px 32px}
.loadgrid{display:grid;grid-template-columns:minmax(0,1.25fr) minmax(0,1fr);gap:24px;margin-top:24px}
.drop{border:2px dashed var(--color-border-strong);border-radius:10px;background:var(--color-surface);
  padding:36px 24px;text-align:center;display:grid;justify-items:center;gap:8px}
.drop svg{color:var(--color-accent)}
.drop .big{font-size:18px;font-weight:600}
.examples{display:grid;gap:8px}
.example{display:grid;grid-template-columns:1fr auto;gap:2px 12px;align-items:center;padding:10px 12px;
  background:var(--color-surface);border:1px solid var(--color-border);border-radius:8px}
.example .n{font-family:ui-monospace,"SF Mono",Menlo,Consolas,monospace;font-weight:600}
.example .d{grid-column:1;font-size:12px;color:var(--color-text-muted)}
.example .btn{grid-row:1/3;grid-column:2}
.privacy{display:flex;gap:12px;align-items:flex-start;margin-top:24px;padding:12px 14px;border-radius:8px;
  background:var(--color-surface-sunken);font-size:13px}
.privacy svg{flex:none;color:var(--color-success);margin-top:1px}
.footer{display:flex;gap:16px;justify-content:center;font-size:12px;color:var(--color-text-muted);padding:16px;
  border-top:1px solid var(--color-border)}
.checks{list-style:none;padding:0;margin:12px 0 0;display:flex;flex-wrap:wrap;gap:6px 22px;font-size:13px}
.checks li{display:flex;gap:6px;align-items:center}
.checks .ok svg{color:var(--color-success)}
.checks .warn svg{color:var(--color-warning)}
.previewgrid{display:grid;grid-template-columns:minmax(0,1fr) 520px;gap:20px;margin-top:16px}
.datatable{border:1px solid var(--color-border);border-radius:8px;background:var(--color-surface);overflow:hidden}
.datatable .head{display:flex;justify-content:space-between;align-items:center;padding:8px 12px;border-bottom:1px solid var(--color-border)}
.datatable table{border-collapse:separate;border-spacing:0;font-size:12px;width:100%;font-variant-numeric:tabular-nums}
.datatable th,.datatable td{padding:0 8px;height:26px;text-align:right;white-space:nowrap;border-bottom:1px solid var(--color-border)}
.datatable thead th{background:var(--color-surface-sunken);font-weight:600;font-family:ui-monospace,"SF Mono",Menlo,Consolas,monospace;font-size:11px;color:var(--color-text)}
.datatable tbody th{background:var(--color-surface-sunken);font-weight:600;position:sticky;left:0}
.datatable td.z{color:var(--color-text-muted)}
.datatable tfoot td,.datatable tfoot th{font-weight:600;background:var(--color-surface-sunken);border-bottom:0}
.datatable .more{font-size:12px;color:var(--color-text-muted);padding:6px 12px}
.errorbox{border:1px solid var(--color-danger);border-left-width:4px;background:var(--color-danger-soft);border-radius:8px;padding:14px 16px}
.errorbox h2{font-size:16px;margin:0 0 4px;display:flex;gap:8px;align-items:center}
.errorbox h2 svg{color:var(--color-danger)}
.errorbox .msg{font-family:ui-monospace,"SF Mono",Menlo,Consolas,monospace;font-size:13px;margin:6px 0}
.warnbox{border:1px solid var(--color-warning);border-left-width:4px;background:var(--color-warning-soft);border-radius:8px;padding:12px 16px}
.warnbox h2{font-size:15px;margin:0 0 4px;display:flex;gap:8px;align-items:center}
.warnbox h2 svg{color:var(--color-warning)}
.excerpt{margin-top:12px;border:1px solid var(--color-border);border-radius:6px;background:var(--color-surface);
  font-family:ui-monospace,"SF Mono",Menlo,Consolas,monospace;font-size:12.5px;overflow:hidden}
.excerpt div{display:grid;grid-template-columns:48px 1fr;line-height:24px}
.excerpt div span:first-child{text-align:right;padding-right:10px;color:var(--color-text-muted);background:var(--color-surface-sunken);
  border-right:1px solid var(--color-border)}
.excerpt div span:last-child{padding-left:10px;white-space:pre}
.excerpt div.hit{background:var(--color-danger-soft)}
.excerpt mark{background:none;color:var(--color-danger);font-weight:700;text-decoration:underline wavy;text-underline-offset:3px}

/* Index board */
.swatches{display:grid;grid-template-columns:repeat(4,minmax(0,1fr));gap:8px;padding:16px}
.sw{display:flex;gap:8px;align-items:center;font-size:12px}
.sw i{width:28px;height:28px;border-radius:6px;border:1px solid var(--color-border);flex:none}
.sw code{font-size:11px}
.ctable{border-collapse:collapse;font-size:12px;margin:0 16px 16px;font-variant-numeric:tabular-nums}
.ctable th,.ctable td{border-bottom:1px solid var(--color-border);padding:4px 10px;text-align:left}
.ctable td.n{text-align:right}
.flow{display:flex;gap:0;align-items:stretch;margin:16px}
.flow .st{flex:1;background:var(--color-surface);border:1px solid var(--color-border);border-radius:8px;padding:10px 12px;font-size:12px}
.flow .st b{display:block;font-size:14px;margin-bottom:2px}
.flow .ar{display:grid;place-items:center;width:28px;color:var(--color-text-muted)}
.typescale{padding:0 16px 16px}
.typescale div{display:flex;gap:16px;align-items:baseline;border-bottom:1px solid var(--color-border);padding:6px 0}
.typescale code{width:120px;font-size:11px;color:var(--color-text-muted)}
"""


def theme_css() -> str:
    parts = []
    for name, toks in TOKENS.items():
        body = ";".join(f"{k}:{v}" for k, v in toks.items())
        parts.append(f'[data-theme="{name}"]{{{body};color-scheme:{name}}}')
    return "\n".join(parts)


ICON = {
    "lock": '<svg width="14" height="14" viewBox="0 0 16 16" fill="none" stroke="currentColor" stroke-width="1.6" aria-hidden="true"><rect x="3" y="7" width="10" height="7" rx="1.5"/><path d="M5.5 7V5a2.5 2.5 0 0 1 5 0v2"/></svg>',
    "check": '<svg width="14" height="14" viewBox="0 0 16 16" fill="none" stroke="currentColor" stroke-width="2" aria-hidden="true"><path d="M3 8.5l3 3 7-7"/></svg>',
    "warn": '<svg width="15" height="15" viewBox="0 0 16 16" fill="none" stroke="currentColor" stroke-width="1.6" aria-hidden="true"><path d="M8 1.8l6.5 11.5h-13z"/><path d="M8 6.2v3.6M8 11.6v.4"/></svg>',
    "error": '<svg width="16" height="16" viewBox="0 0 16 16" fill="none" stroke="currentColor" stroke-width="1.6" aria-hidden="true"><circle cx="8" cy="8" r="6.5"/><path d="M8 4.5v4.2M8 10.8v.5"/></svg>',
    "upload": '<svg width="36" height="36" viewBox="0 0 24 24" fill="none" stroke="currentColor" stroke-width="1.5" aria-hidden="true"><path d="M14 3H7a2 2 0 0 0-2 2v14a2 2 0 0 0 2 2h10a2 2 0 0 0 2-2V8z"/><path d="M14 3v5h5M12 18v-6M9 15l3-3 3 3"/></svg>',
    "chev": '<svg width="12" height="12" viewBox="0 0 16 16" fill="none" stroke="currentColor" stroke-width="2" aria-hidden="true"><path d="M5 3l5 5-5 5"/></svg>',
    "chevd": '<svg width="12" height="12" viewBox="0 0 16 16" fill="none" stroke="currentColor" stroke-width="2" aria-hidden="true"><path d="M3 6l5 5 5-5"/></svg>',
    "moon": '<svg width="16" height="16" viewBox="0 0 16 16" fill="none" stroke="currentColor" stroke-width="1.5" aria-hidden="true"><path d="M13.5 9.5A5.5 5.5 0 0 1 6.5 2.5a5.5 5.5 0 1 0 7 7z"/></svg>',
    "dl": '<svg width="14" height="14" viewBox="0 0 16 16" fill="none" stroke="currentColor" stroke-width="1.6" aria-hidden="true"><path d="M8 2v8M4.5 6.5L8 10l3.5-3.5M2.5 13.5h11"/></svg>',
    "copy": '<svg width="14" height="14" viewBox="0 0 16 16" fill="none" stroke="currentColor" stroke-width="1.5" aria-hidden="true"><rect x="5" y="5" width="9" height="9" rx="1.5"/><path d="M11 5V3.5A1.5 1.5 0 0 0 9.5 2h-6A1.5 1.5 0 0 0 2 3.5v6A1.5 1.5 0 0 0 3.5 11H5"/></svg>',
    "tick": '<svg width="10" height="10" viewBox="0 0 16 16" fill="none" stroke="currentColor" stroke-width="3" aria-hidden="true"><path d="M3 8.5l3 3 7-7"/></svg>',
}

LOGO = ('<svg width="22" height="22" viewBox="0 0 24 24" aria-hidden="true">'
        '<path d="M2 12c3-5 8-7 13-6 2 .4 4 1.6 5.5 3L23 7v10l-2.5-2c-1.5 1.4-3.5 2.6-5.5 3-5 1-10-1-13-6z" '
        'fill="var(--color-accent)"/><circle cx="7" cy="11" r="1.3" fill="var(--color-surface)"/>'
        '<path d="M11 8.5c1 2 1 5 0 7M14.5 8c1 2.5 1 5.5 0 8" stroke="var(--color-surface)" stroke-width="1.2" fill="none"/></svg>')


def appbar(ctx: str | None = None) -> str:
    c = ""
    if ctx:
        c = f'<div class="ctx">{ctx}</div>'
    return (f'<header class="appbar">'
            f'<div class="logo">{LOGO}<span>parrotfish</span></div>{c}<div class="spacer"></div>'
            f'<span class="local">{ICON["lock"]}Runs in your browser. Nothing is uploaded.</span>'
            f'<a class="quietlink" href="#">Help</a>'
            f'<span class="iconbtn" aria-label="Dark theme">{ICON["moon"]}</span></header>')


def syn4_ctx():
    return ('<span class="file mono">synLFQ4.csv</span>'
            f'<span class="meta">{len(SYN4_MIDS)} length classes · {len(SYN4_DATES)} samples · '
            f'{SYN4_DATES[0].isoformat()} to {SYN4_DATES[-1].isoformat()}</span>'
            '<a class="quietlink" href="#">Change data</a>')


FRAMES: list[tuple[str, str, str]] = []  # (file stem, theme, markup) of every state drawn


def page(title, slug, intro, notes, states):
    """A board file: the doc header, notes, then each state in light and dark."""
    nav = "".join(
        f'<a href="{s}.html"{" aria-current=page" if s == slug else ""}>{esc(t)}</a>'
        for s, t in BOARDS)
    body = [f'<div class="doc"><h1>{esc(title)}</h1>{intro}'
            f'<span class="mock">Mock-up: values are illustrative; plots use TropFishR\'s own '
            f'results for its example data</span><nav aria-label="Boards">{nav}</nav></div>']
    if notes:
        body.append(f'<div class="notes"><details open><summary>What this board fixes, and '
                    f'what it does not</summary><ul>{"".join(f"<li>{n}</li>" for n in notes)}'
                    f'</ul></details></div>')
    for n, (heading, sub, render) in enumerate(states, 1):
        for th in ("light", "dark"):
            FRAMES.append((f"{slug}-{n}", th, render()))
            body.append(f'<section class="state"><h2>{esc(heading)} <span>· {th}'
                        f'{" · " + esc(sub) if sub else ""}</span></h2><div class="scroller">'
                        f'<div class="theme" data-theme="{th}">{render()}</div></div></section>')
    return ("<!doctype html>\n<html lang=\"en\"><head><meta charset=\"utf-8\">"
            "<meta name=\"viewport\" content=\"width=device-width, initial-scale=1\">"
            f"<title>{esc(title)} · parrotfish design</title>"
            f"<!-- Generated by docs/design/build_boards.py; edit that, not this file. -->"
            f"<style>{theme_css()}\n{CSS}</style></head><body>{''.join(body)}"
            "<div style=\"height:40px\"></div></body></html>\n")


# --------------------------------------------------------------------------------------------
# Boards
# --------------------------------------------------------------------------------------------

BOARDS = [
    ("index", "Overview"),
    ("load", "Load and check (#22)"),
    ("restructure", "Restructured data and curves (#23)"),
    ("fit", "Fit settings and progress (#24)"),
    ("results", "Results and export (#24)"),
    ("surface", "Score surface (Target)"),
]


def field(r, p, value, unit="", hint="", cls="", err=""):
    u = f'<span class="u">{esc(unit)}</span>' if unit else ""
    h = f'<span class="hint">{hint}</span>' if hint else ""
    e = f'<span class="err">{ICON["error"]}{err}</span>' if err else ""
    return (f'<div class="field"><label><span class="r">{r}</span><span class="p">{p}</span></label>'
            f'<span class="input {cls}">{value}{u}</span>{h}{e}</div>')


def rail(state: str) -> str:
    """The settings rail: Data, Restructure, Growth curves, Fit; state = restructure|fit|running|results|surface."""
    running = state == "running"
    dis = ' aria-disabled="true"' if running else ""
    alba = state == "surface"
    data = (
        '<section class="rsec closed"><header><h2><span class="step done">1</span>Data</h2>'
        f'<span class="sum">{"alba · 14 × 7" if alba else "synLFQ4 · 72 × 25"} · cm</span></header></section>')
    ma = 7 if alba else 11
    asp = "5.77" if alba else fmt(SYN4_ASP, 2)
    if state in ("restructure",):
        restr = (
            '<section class="rsec"><header><h2><span class="step done">2</span>Restructure</h2>'
            '<span class="sum mono">lfqRestructure</span></header>'
            '<div class="field"><label><span class="r">MA</span><span class="p">Moving average</span></label>'
            f'<span><span class="stepper"><span>−</span><span>{ma}</span><span>+</span></span></span>'
            '<span class="hint">Length classes, odd. 5 is TropFishR\'s default.</span></div>'
            '<div class="check"><span class="box"></span><span><span class="mono"><b>addl.sqrt</b></span> '
            '<span class="muted">Square root of counts first</span></span></div>'
            f'<div class="readout"><span><span class="mono">ASP</span> <span class="muted">available peaks</span></span><b>{asp}</b></div>'
            '</section>')
    else:
        restr = ('<section class="rsec closed"><header><h2><span class="step done">2</span>Restructure</h2>'
                 f'<span class="sum"><span class="mono">MA</span> {ma} · <span class="mono">addl.sqrt</span> off · '
                 f'<span class="mono">ASP</span> {asp}</span></header></section>')
    if state == "restructure":
        tp = TRUE_PAR
        curves = (
            '<section class="rsec"><header><h2><span class="step done">3</span>Growth curves</h2>'
            '<span class="sum mono">lfqFitCurves</span></header>'
            '<div class="seg full" role="group" aria-label="Curves"><span>None</span>'
            '<span aria-pressed="true">Entered</span><span>Fitted</span></div>'
            + field("Linf", "Asymptotic length", f'{tp["Linf"]:g}', "cm")
            + field("K", "Growth rate", f'{tp["K"]:g}', "per year")
            + field("t_anchor", "Recruitment peak", f'{tp["t_anchor"]:g}', "of a year",
                    f'About {day_of_year(tp["t_anchor"])}')
            + '<div class="check"><span class="box on">' + ICON["tick"] + '</span><span>Seasonal growth '
            '<span class="muted">(<span class="mono">C</span>, <span class="mono">ts</span>)</span></span></div>'
            + '<div class="grid2">'
            + field("C", "Amplitude", f'{tp["C"]:g}')
            + field("ts", "Summer point", f'{tp["ts"]:g}')
            + '</div>'
            f'<div class="readout"><span><span class="mono">Rn</span> <span class="muted">score of these curves</span></span>'
            f'<b>{float(TRUE_SCORE["fESP"]):.3f}</b></div>'
            '</section>')
    elif state == "surface":
        curves = ('<section class="rsec closed"><header><h2><span class="step done">3</span>Growth curves</h2>'
                  '<span class="sum">Fitted (ELEFAN)</span></header></section>')
    else:
        src = "Fitted (ELEFAN_GA)" if state == "results" else ("Drawn when the fit ends" if running else "Entered")
        curves = ('<section class="rsec closed"><header><h2><span class="step done">3</span>Growth curves</h2>'
                  f'<span class="sum">{src}</span></header></section>')

    if state == "restructure":
        fit = ('<section class="rsec closed"><header><h2><span class="step">4</span>Fit</h2>'
               '<span class="sum">ELEFAN_GA · not run</span></header>'
               '<p class="note" style="margin-top:8px">Set the bounds and the GA settings, then run.</p>'
               '<button class="btn btn-block" style="margin-top:8px">Set up the fit ' + ICON["chevd"] + '</button></section>')
    elif state == "surface":
        fit = (
            '<section class="rsec"><header><h2><span class="step done">4</span>Fit</h2>'
            '<span class="sum mono">ELEFAN</span></header>'
            '<div class="field"><label><span class="r">Method</span></label><span class="input">ELEFAN'
            '<span class="u">' + ICON["chevd"] + '</span></span></div>'
            '<div class="disclosure">' + ICON["chevd"] + 'Grid</div>'
            '<table class="bounds"><thead><tr><th></th><th>from</th><th>to</th><th>steps</th></tr></thead><tbody>'
            '<tr><td>Linf_range</td><td><span class="input">7</span></td><td><span class="input">20</span></td><td><span class="input">30</span></td></tr>'
            '<tr><td>K_range</td><td><span class="input">0.1</span></td><td><span class="input">4</span></td><td><span class="input">30</span></td></tr>'
            '</tbody></table><p class="note"><span class="mono">K_range</span> is spaced evenly on a log scale.</p>'
            '<div class="field"><label><span class="r">t_anchor</span><span class="p">per cell</span></label>'
            '<span class="input">cross (through a bin)<span class="u">' + ICON["chevd"] + '</span></span></div>'
            '<div class="field"><label><span class="r">cross</span><span class="p">bin</span></label>'
            '<span class="input mono">1976-09-19 · 5.5 cm</span></div>'
            '<button class="btn btn-primary btn-block" style="margin-top:12px">Run ELEFAN</button>'
            '<p class="note">900 cells · about 2 s</p></section>')
    else:
        lo = {k: GA_ARGS[f"low_{k}"] for k in ("Linf", "K", "t_anchor", "C", "ts")}
        up = {k: GA_ARGS[f"up_{k}"] for k in ("Linf", "K", "t_anchor", "C", "ts")}
        rows = "".join(
            f'<tr><td>{k}</td><td><span class="input"{dis}>{lo[k]:g}</span></td>'
            f'<td><span class="input"{dis}>{up[k]:g}</span></td></tr>' for k in lo)
        ga = [("popSize", "Population", f'{int(GA_ARGS["popSize"])}', "100"),
              ("maxiter", "Generations", f'{int(GA_ARGS["maxiter"])}', "200"),
              ("run", "Stop after", f'{int(GA_ARGS["run"])}', "50"),
              ("pmutation", "Mutation", "0.1", "0.1"),
              ("pcrossover", "Crossover", "0.8", "0.8"),
              ("elitism", "Elites", '<span class="muted">2 (auto)</span>', "5% of popSize")]
        garows = "".join(
            f'<div class="field"><label><span class="r">{r}</span><span class="p">{p}</span></label>'
            f'<span class="input"{dis}>{v}</span></div>' for r, p, v, _ in ga)
        if running:
            btn = '<p class="note" style="margin-top:10px">Settings are locked while the fit runs.</p>'
        elif state == "results":
            btn = ('<button class="btn btn-block" style="margin-top:12px">Run again</button>'
                   '<p class="note">With the same seed, the same estimates. Clear the seed for a new run.</p>')
        else:
            btn = ('<button class="btn btn-primary btn-lg btn-block" style="margin-top:12px">Run ELEFAN_GA</button>'
                   '<p class="note">About 3 s on this data (50 generations of 40).</p>')
        seed = ('<span class="input"' + dis + '>1111</span>')
        fit = (
            '<section class="rsec"><header><h2><span class="step' + (" done" if state == "results" else "") +
            '">4</span>Fit</h2><span class="sum mono">ELEFAN_GA</span></header>'
            '<div class="field"><label><span class="r">Method</span></label><span class="input"' + dis + '>ELEFAN_GA'
            '<span class="u">' + ICON["chevd"] + '</span></span></div>'
            '<div class="check"><span class="box on">' + ICON["tick"] + '</span><span><span class="mono"><b>seasonalised</b></span> '
            '<span class="muted">Fit <span class="mono">C</span> and <span class="mono">ts</span></span></span></div>'
            '<div class="disclosure">' + ICON["chevd"] + 'Bounds</div>'
            '<table class="bounds"><thead><tr><th></th><th><span class="mono">low_par</span></th>'
            '<th><span class="mono">up_par</span></th></tr></thead><tbody>' + rows + '</tbody></table>'
            '<p class="note">TropFishR\'s defaults: <span class="mono">Linf</span> 0.5 to 1.5 × the largest '
            'mid-length (45.75 to 137.25), <span class="mono">K</span> 0.01 to 1, the rest 0 to 1. '
            '<a href="#">Reset</a></p>'
            '<div class="disclosure">' + ICON["chevd"] + 'Genetic algorithm</div>'
            '<div class="grid2">' + garows + '</div>'
            '<div class="field"><label><span class="r">seed</span><span class="p">Random seed</span></label>' + seed +
            '<span class="hint">Empty: a new seed, reported with the result.</span></div>'
            + btn + '</section>')
    return f'<aside class="rail" aria-label="Settings">{data}{restr}{curves}{fit}</aside>'


def plot_toolbar(view="Scores", style="Bars", shading=True):
    def seg(opts, on, label):
        return (f'<span class="seg" role="group" aria-label="{label}">' + "".join(
            f'<span{" aria-pressed=true" if o == on else ""}>{o}</span>' for o in opts) + "</span>")
    return ('<div class="toolbar">' + seg(["Scores", "Counts"], view, "Show") +
            seg(["Bars", "Heatmap"], style, "Style") +
            f'<span class="check" style="margin:0"><span class="box{" on" if shading else ""}">'
            f'{ICON["tick"] if shading else ""}</span>Shading</span>'
            '<span class="spacer"></span>'
            f'<button class="btn btn-sm btn-ghost">{ICON["dl"]}PNG</button>'
            f'<button class="btn btn-sm btn-ghost">{ICON["dl"]}SVG</button>'
            f'<button class="btn btn-sm btn-ghost">Table</button></div>')


def legend_scores(curve_label):
    curve = f'<span><i class="lg-curve"></i>{curve_label}</span>' if curve_label else ""
    return ('<div class="legend"><span><i class="lg-pos"></i>Positive score</span>'
            '<span><i class="lg-neg"></i>Negative score</span>'
            f'<span><i class="lg-shade"></i>Shading: score, negative to positive</span>{curve}</div>')


SYN4_X = (yeardec(SYN4_DATES[0]) - 0.05, yeardec(SYN4_DATES[-1]) + 0.05)


def ga_curves():
    return vbgf_curves(GA_PAR, SYN4_X[0], SYN4_X[1], SYN4_MIDS[-1] + 0.5,
                       agemax=int(GA_RESULT["agemax"]))


def true_curves():
    return lt_curves(TRUE_LT)


def side_empty():
    return ('<aside class="side" aria-label="Estimates"><h2>Estimates</h2>'
            '<div class="empty">No fit yet. The curves on the plot are the ones you entered; their score is '
            f'<b class="num">Rn {float(TRUE_SCORE["fESP"]):.3f}</b>.<br><br>Set up the fit in step 4 and run it '
            'to estimate <span class="mono">Linf</span>, <span class="mono">K</span> and '
            '<span class="mono">t_anchor</span>.</div></aside>')


def day_of_year(frac: float) -> str:
    """A fraction of a year as a day and month, for reading (2001 is not a leap year)."""
    d = date.fromordinal(date(2001, 1, 1).toordinal() + int(round(frac * 365)))
    return f"{d.day} {MONTHS[d.month - 1]}"


def est_table(par, rn, muted=False, seasonal=True):
    ta = par["t_anchor"]
    rows = [
        ("Linf", "Asymptotic length", f'{par["Linf"]:.2f}<span class="u">cm</span>', "lead"),
        ("K", "Growth rate", f'{par["K"]:.3f}<span class="u">/ year</span>', "lead"),
        ("t_anchor", "Recruitment peak", f'{ta:.3f}<span class="sub">about {day_of_year(ta)}</span>', ""),
    ]
    if seasonal:
        rows += [
            ("C", "Seasonal amplitude", f'{par["C"]:.2f}', ""),
            ("ts", "Summer point", f'{par["ts"]:.2f}', ""),
        ]
    rows += [
        ("phiL", "φ′, growth performance", f'{par["phiL"]:.2f}', ""),
        ("Rn", "Score (fit)", f'{rn:.3f}', ""),
    ]
    style = ' style="opacity:.55"' if muted else ""
    return (f'<table class="est"{style}><tbody>' + "".join(
        f'<tr class="{c}"><td class="k"><span class="r">{r}</span><span class="p">{p}</span></td>'
        f'<td class="v">{v}</td></tr>' for r, p, v, c in rows) + "</tbody></table>")


def ws_restructure():
    # Hover the bar with the largest score of the 15th sample (2007-03-03).
    i = 14
    j = max(range(len(SYN4_MIDS)), key=lambda r: SYN4_SCORES[r][i])
    hov = (i, j)
    plot = lfq_plot(SYN4_MIDS, SYN4_DATES, SYN4_SCORES, kind="scores", curves=true_curves(),
                    w=770, h=560, hover=hov, title="Restructured scores of synLFQ4 with growth curves")
    tip = tooltip_html(i, j, SYN4_MIDS, SYN4_DATES, SYN4_COUNTS, SYN4_SCORES,
                       round(HOVER_XY[0]) + 22, round(HOVER_XY[1]) - 20)
    main = ('<main class="main"><div style="display:flex;align-items:baseline;gap:12px;margin-bottom:10px">'
            '<h1 class="page" style="font-size:20px">Restructured data</h1>'
            '<span class="muted" style="font-size:13px"><span class="mono">lfqRestructure</span>, '
            '<span class="mono">MA</span> 11, with the curves you entered</span></div>'
            + plot_toolbar() + f'<div class="plotwrap">{plot}{tip}'
            + legend_scores("Entered curves: Linf 80, K 0.5, t_anchor 0.25, C 0.75, ts 0.5") +
            '</div><p class="caption">Each sample\'s bars start at its date: positive scores to the left, '
            'negative to the right, as in TropFishR\'s <span class="mono">plot.lfq</span>. '
            'Bar length is the score; the longest is half the shortest gap between samples.</p></main>')
    return appbar(syn4_ctx()) + f'<div class="ws">{rail("restructure")}{main}{side_empty()}</div>'


def ws_alt(view, style, shading):
    mat = SYN4_COUNTS if view == "Counts" else SYN4_SCORES
    kind = "counts" if view == "Counts" else "scores"
    plot = lfq_plot(SYN4_MIDS, SYN4_DATES, mat, kind=kind, style=style.lower(), shading=shading,
                    curves=true_curves() if view == "Scores" else None, w=900, h=420,
                    title=f"{view} of synLFQ4, {style.lower()}")
    if view == "Counts":
        leg = ('<div class="legend"><span><i class="lg-count"></i>Count (catch)</span>'
               '<span>Bar length is the count; the longest is half the shortest gap between samples.</span></div>')
    else:
        leg = ('<div class="legend"><span>Score</span><span class="divscale">' + "".join(
            f'<i style="background:var(--plot-div-{s})"></i>' for s in ("n3", "n2", "n1", "0", "p1", "p2", "p3"))
            + '</span><span class="num">−1 … 0 … +1 (scaled to the largest)</span>'
            '<span><i class="lg-curve" style="border-color:var(--color-text)"></i>Entered curves '
            '(in the text colour on the heatmap)</span></div>')
    return ('<div style="padding:16px 20px;width:960px">' + plot_toolbar(view, style, shading) +
            f'<div class="plotwrap">{plot}{leg}</div></div>')


def board_restructure():
    notes = [
        "Fixes the workspace layout shared by #23 and #24: the settings rail on the left (Data, "
        "Restructure, Growth curves, Fit, in the order of the work), the plot in the middle, the "
        "estimates on the right. The three columns stay put from the first restructure to the export.",
        "The plot is TropFishR's <code>plot.lfq</code>: bars per sample, positive scores filled and to "
        "the left of the date, negative hollow and to the right, over a pale shading of the same scores. "
        "Filled versus hollow carries the sign, so it survives colour-blindness, greyscale print and dark mode.",
        "Changing <code>MA</code> or <code>addl.sqrt</code> redraws at once (no Apply button); so do the "
        "entered curves, whose score <code>Rn</code> updates beside them (<code>lfqFitCurves</code>).",
        "The tooltip shows the date, length, count and score of the bar under the pointer.",
        "The plot here is R's own output: <code>lfqRestructure(synLFQ4, MA = 11)</code> and "
        "<code>lfqFitCurves</code> at synLFQ4's true parameters (Rn 0.453), from <code>reference/output/</code>.",
        "Not spec: the illustrative file name and the alternative views below, which show the switch's "
        "other states (Counts, and Heatmap). Bars are the default view; Heatmap is a toggle, for long "
        "series where the bars get thin.",
    ]
    return page(
        "Restructured data and growth curves", "restructure",
        "<p>The central view of ELEFAN (#23): the restructured scores with growth curves on top, and "
        "the rail and estimates columns of the workspace.</p>",
        notes,
        [("Workspace: restructured, curves entered", "1440 × 900", ws_restructure),
         ("Show: Counts", "the raw catch, bars", lambda: ws_alt("Counts", "Bars", False)),
         ("Style: Heatmap", "scores as cells, diverging scale", lambda: ws_alt("Scores", "Heatmap", False))])


def ws_fit(running: bool):
    upto = 32 if running else int(GA_RESULT["iter"])
    maxiter = int(GA_ARGS["maxiter"])
    best, mean = GA_SUMMARY[upto - 1]
    since = 0
    for g in range(upto - 1, 0, -1):
        if GA_SUMMARY[g - 1][0] == best:
            since += 1
        else:
            break
    plot = lfq_plot(SYN4_MIDS, SYN4_DATES, SYN4_SCORES, kind="scores",
                    curves=None if running else ga_curves(), w=770, h=470 if running else 520,
                    title="Restructured scores" if running
                    else "Restructured scores with the fitted growth curves")
    if running:
        head = ('<header><h2>Fitting: generation ' + f'{upto} of {maxiter}</h2>'
                '<span class="badge b-accent">Running</span><span class="spacer" style="flex:1"></span>'
                '<span class="muted" style="font-size:13px">0:02 elapsed</span>'
                '<button class="btn">Stop</button></header>')
        pct = upto / maxiter * 100
    else:
        head = ('<header><h2>Fit progress</h2><span class="badge b-success">Finished</span>'
                '<span class="muted" style="font-size:13px">50 of 50 generations: <span class="mono">maxiter</span> reached · 3.1 s</span>'
                '</header>')
        pct = 100
    stats = (f'<dl class="stats"><div><dt>Best Rn</dt><dd>{best:.4f}</dd></div>'
             f'<div><dt>Mean Rn</dt><dd>{mean:.4f}</dd></div>'
             f'<div><dt>No gain for</dt><dd>{since} of {int(GA_ARGS["run"])} <span class="muted" style="font-weight:400;font-size:12px">(<span class="mono">run</span>)</span></dd></div>'
             f'<div><dt>Seed</dt><dd class="mono">1111</dd></div></dl>')
    prog = (f'<section class="progress" aria-live="polite">{head}<div class="bar"><i style="width:{pct:.0f}%"></i></div>'
            f'{stats}<div style="display:flex;gap:16px;align-items:flex-end;margin-top:6px">'
            f'{fitness_plot(GA_SUMMARY, upto, maxiter, w=600, h=170)}'
            '<div class="legend" style="flex-direction:column;align-items:flex-start">'
            '<span><i class="lg-best"></i>Best of the generation</span>'
            '<span><i class="lg-mean"></i>Mean of the generation</span></div></div></section>')
    curve_label = (None if running
                   else "Fitted: Linf 75.54, K 0.589, t_anchor 0.284, C 0.42, ts 0.56")
    main = ('<main class="main"><div style="display:flex;align-items:baseline;gap:12px;margin-bottom:10px">'
            f'<h1 class="page" style="font-size:20px">{"Fitting ELEFAN_GA" if running else "Restructured data"}</h1>'
            '<span class="muted" style="font-size:13px"><span class="mono">lfqRestructure</span>, '
            '<span class="mono">MA</span> 11</span></div>'
            + plot_toolbar() + f'<div class="plotwrap">{plot}' + legend_scores(curve_label)
            + f'</div>{prog}</main>')
    if running:
        side = ('<aside class="side" aria-label="Estimates"><h2>Estimates</h2>'
                '<div class="status run">' + ICON["chev"] + '<span>Fitting. The estimates and the fitted '
                'curves appear when the fit ends, or when you stop it.</span></div></aside>')
    else:
        side = side_results()
    return appbar(syn4_ctx()) + f'<div class="ws">{rail("running" if running else "results")}{main}{side}</div>'


def side_results():
    p = GA_PAR
    rcode = ("library(TropFishR)\ndata(synLFQ4)\nfit <- ELEFAN_GA(synLFQ4, MA = 11,\n"
             "  seasonalised = TRUE,\n  low_par = list(Linf = 70, K = 0.25,\n"
             "    t_anchor = 0, C = 0, ts = 0),\n  up_par = list(Linf = 90, K = 0.7,\n"
             "    t_anchor = 1, C = 1, ts = 1),\n  popSize = 40, maxiter = 50,\n  run = 20, seed = 1111)")
    return ('<aside class="side" aria-label="Estimates"><h2>Estimates</h2>'
            '<div class="muted" style="font-size:12px"><span class="mono">ELEFAN_GA</span> · synLFQ4.csv · '
            '<span class="mono">MA</span> 11 · seed <span class="mono">1111</span></div>'
            + est_table(p, float(GA_RESULT["Rn_max"])) +
            '<div class="exports"><button class="btn btn-primary">' + ICON["dl"] + 'Estimates and settings (CSV)</button>'
            '<div style="display:grid;grid-template-columns:1fr 1fr;gap:6px">'
            '<button class="btn btn-sm">' + ICON["dl"] + 'Settings (JSON)</button>'
            '<button class="btn btn-sm">' + ICON["dl"] + 'Plot (SVG)</button></div></div>'
            '<div class="hr"></div><div style="display:flex;justify-content:space-between;align-items:center">'
            '<h2 style="font-size:14px">Run it in R</h2><button class="btn btn-sm btn-ghost">' + ICON["copy"] + 'Copy</button></div>'
            f'<div class="codeblock" style="margin-top:6px">{esc(rcode)}</div>'
            '<p class="note">Same data, settings and seed: the same estimates in TropFishR '
            f'(commit <span class="mono">{COMMIT}</span>, GA 3.2.5). Python: <a href="#">copy</a>.</p>'
            '<div class="hr"></div><h2 style="font-size:14px">This session</h2>'
            '<table class="est" style="font-size:12px;margin-top:4px"><tbody>'
            '<tr><td class="mono">#1 · seed 1111</td><td style="text-align:right" class="num">Rn 0.417 · Linf 75.5 · K 0.589</td></tr>'
            '<tr><td class="mono muted">#2 · seed 42</td><td style="text-align:right" class="num muted">Rn 0.409 · Linf 79.1 · K 0.512</td></tr>'
            '</tbody></table><p class="note">Kept in memory only, until the page is closed.</p></aside>')


def fit_validation():
    return ('<div style="width:304px;background:var(--color-surface);padding:12px 16px">'
            '<table class="bounds"><thead><tr><th></th><th><span class="mono">low_par</span></th>'
            '<th><span class="mono">up_par</span></th></tr></thead><tbody>'
            '<tr><td>Linf</td><td><span class="input">70</span></td><td><span class="input">90</span></td></tr>'
            '<tr><td>K</td><td><span class="input invalid">0.8</span></td><td><span class="input invalid">0.7</span></td></tr>'
            '</tbody></table><div class="field" style="margin-top:0"><span class="err">' + ICON["error"] +
            '<span>The lower bound of <span class="mono">K</span> (0.8) is above the upper (0.7).</span></span></div>'
            '<div class="grid2">'
            '<div class="field"><label><span class="r">popSize</span><span class="p">Population</span></label>'
            '<span class="input">40</span></div>'
            '<div class="field"><label><span class="r">elitism</span><span class="p">Elites</span></label>'
            '<span class="input invalid">60</span><span class="err" style="grid-column:1">' + ICON["error"] +
            '<span>At most <span class="mono">popSize</span> (40).</span></span></div></div>'
            '<button class="btn btn-primary btn-lg btn-block" disabled style="margin-top:12px">Run ELEFAN_GA</button>'
            '<p class="note">Fix the 2 settings marked to run.</p></div>')


def stopped():
    return ('<div style="width:840px;padding:16px 20px">'
            '<section class="progress"><header><h2>Fit stopped at generation 18 of 50</h2>'
            '<span class="badge b-warning">Stopped</span></header>'
            '<p style="font-size:13px;margin:8px 0 0">The result is the best of the 18 generations run: the same as a '
            'run with <span class="mono">maxiter = 18</span>. It is shown and exported as stopped. Keep it, or discard it.</p>'
            '<div style="display:flex;gap:8px;margin-top:10px"><button class="btn btn-primary">Keep the result</button>'
            '<button class="btn">Discard</button></div></section></div>')


def board_fit():
    notes = [
        "Running state of the workspace (#24). The Fit section is open; the other sections fold to "
        "one-line summaries. Every field shows TropFishR's argument name in mono with a plain label.",
        "Settings are locked (read-only, not hidden) while the fit runs; Stop is the only action. The "
        "progress panel updates once a generation (throttled to the screen's frame rate); the screen reader "
        "hears it every 10 generations and at the end (<code>aria-live=polite</code>).",
        "No curves or estimates are drawn while the fit runs: the progress message has no best solution, "
        "and a fit with TropFishR's defaults takes well under a second in the browser. The curves and "
        "estimates appear when the fit ends, or is stopped.",
        "The fitness chart is <code>GA::plot</code>'s: best and mean per generation. 'No gain for' is "
        "the GA's <code>run</code> counter, which stops the fit when it reaches <code>run</code>.",
        "The fitness values are R's: <code>ELEFAN_GA</code>'s example on synLFQ4 (seasonalised, "
        "<code>popSize</code> 40, <code>maxiter</code> 50, <code>run</code> 20, <code>seed</code> 1111).",
        "Below: validation (a setting the GA would reject is marked before the run, and the Run button "
        "says how many to fix) and a stopped fit (#59: stopping at generation <i>g</i> gives exactly "
        "the run with <code>maxiter = g</code>, the worker's <code>stopSignal</code>). Cancelling, which "
        "ends the worker and keeps nothing, is used only when a new run or leaving the page replaces it.",
    ]
    return page("Fit settings and progress", "fit",
                "<p>Setting up and running <code>ELEFAN_GA</code> in the Web Worker (#24, with #18).</p>",
                notes,
                [("Workspace: fit running", "generation 32 of 50", lambda: ws_fit(True)),
                 ("Settings: validation", "the rail's Fit section", fit_validation),
                 ("Progress: stopped", "the progress panel", stopped)])


def board_results():
    notes = [
        "The finished state (#24). The estimates column leads with <code>Linf</code> and <code>K</code>, "
        "then <code>t_anchor</code> (with the month it falls in), <code>C</code>, <code>ts</code>, "
        "φ′ (<code>phiL</code>) and the score <code>Rn</code>; each row has R's name in mono and a plain label.",
        "One primary action: the CSV of estimates and settings. The JSON holds the settings alone "
        "(to load them again); the SVG is the plot. Every export carries the seed.",
        "'Run it in R' is the TropFishR call that gives the same estimates bit for bit (#10, #11): the "
        "strongest reason to trust the app, so it is on the results, not in a menu. Python likewise.",
        "Numbers on screen are rounded for reading (<code>Linf</code> 2 places, <code>K</code> 3, "
        "<code>Rn</code> 3); exports have every digit (17 significant).",
        "The estimates and fitness are R's own (<code>ELEFAN_GA</code>'s example on synLFQ4). "
        "Run #2 in 'This session' is invented, to show the list (in memory only; select a run to view it).",
    ]
    return page("Results and export", "results",
                "<p>The estimates, the fitted curves on the data, and the exports (#24).</p>",
                notes, [("Workspace: fit finished", "ELEFAN_GA, seed 1111", lambda: ws_fit(False))])


def ws_surface():
    best = (RSA_RESULT["Linf"], RSA_RESULT["K"])
    plot = surface_plot(RSA_LINF, RSA_K, RSA_SCORE, best, w=770, h=540)
    main = ('<main class="main"><div style="display:flex;align-items:baseline;gap:12px;margin-bottom:10px">'
            '<h1 class="page" style="font-size:20px">Score surface</h1>'
            '<span class="muted" style="font-size:13px"><span class="mono">ELEFAN</span>, 30 × 30 cells, '
            '<span class="mono">MA</span> 7</span></div>'
            '<div class="toolbar"><span class="seg" role="group"><span aria-pressed="true">Surface</span>'
            '<span>Data and curves</span></span><span class="spacer"></span>'
            f'<button class="btn btn-sm btn-ghost">{ICON["dl"]}PNG</button>'
            f'<button class="btn btn-sm btn-ghost">{ICON["dl"]}SVG</button>'
            '<button class="btn btn-sm btn-ghost">Table</button></div>'
            f'<div class="plotwrap">{plot}'
            '<div class="legend"><span>Score <span class="mono">Rn</span> of the best curves in each cell '
            '(viridis, 9 steps)</span><span>✕ the best cell</span></div>'
            f'<div class="tooltip" style="left:{round(HOVER_XY[0]) + 26}px;top:{round(HOVER_XY[1]) - 6}px">'
            '<div class="mono">Linf 9.69 · K 2.40</div>'
            '<dl><dt>Rn</dt><dd>0.649</dd><dt>t_anchor</dt><dd>0.37</dd></dl></div></div>'
            '<p class="caption">TropFishR draws this with <span class="mono">terrain.colors</span>; parrotfish uses a '
            'perceptual scale that reads in greyscale and with colour-blindness. Click a cell to draw its curves.</p></main>')
    par = {"Linf": RSA_RESULT["Linf"], "K": RSA_RESULT["K"], "t_anchor": RSA_RESULT["t_anchor"],
           "C": 0.0, "ts": 0.0, "phiL": RSA_RESULT["phiL"]}
    side = ('<aside class="side" aria-label="Estimates"><h2>Estimates</h2>'
            '<div class="muted" style="font-size:12px"><span class="mono">ELEFAN</span> · alba · '
            '<span class="mono">MA</span> 7 · cross</div>' + est_table(par, RSA_RESULT["Rn_max"], seasonal=False) +
            '<div class="exports"><button class="btn btn-primary">' + ICON["dl"] + 'Estimates and settings (CSV)</button>'
            '<button class="btn btn-sm">' + ICON["dl"] + 'Score surface (CSV)</button></div></aside>')
    ctx = ('<span class="file mono">alba</span><span class="meta">14 length classes · 7 samples · '
           '1976-04-17 to 1977-06-24 · example data</span><a class="quietlink" href="#">Change data</a>')
    return appbar(ctx) + f'<div class="ws">{rail("surface")}{main}{side}</div>'


def board_surface():
    notes = [
        "Target: drawn for the record, not for a ticket yet. <code>ELEFAN</code> (response surface "
        "analysis, #12) is in the WebAssembly package as <code>elefanRsa</code> (#61). The method menu "
        "in the Fit section offers it beside <code>ELEFAN_GA</code> and <code>ELEFAN_SA</code>.",
        "The surface replaces the plot in the middle column ('Surface' | 'Data and curves'); the "
        "estimates column is the same component as after a GA fit, plus the surface's CSV.",
        "With <code>Linf_fix</code>, ELEFAN is a K-scan: the surface becomes a line of <code>Rn</code> "
        "over <code>K</code> (log axis), as TropFishR draws it.",
        "The values are R's: the ELEFAN vignette's 30 × 30 surface on alba (<code>elefan_vignette_cross</code>).",
    ]
    return page("Score surface (Target)", "surface",
                "<p>ELEFAN's response surface over <code>Linf</code> and <code>K</code>.</p>",
                notes, [("Workspace: ELEFAN score surface", "alba, cross", ws_surface)])


def load_empty():
    ex = [("alba", "The clam <i>Abra alba</i> (Brey et al. 1988)", f"{len(ALBA_MIDS)} length classes · {len(ALBA_DATES)} samples · 1976–77"),
          ("synLFQ4", "Synthetic, seasonal growth (Linf 80, K 0.5)", f"{len(SYN4_MIDS)} length classes · {len(SYN4_DATES)} samples · 2006–08"),
          ("synLFQ7", "Synthetic, seasonal growth (Linf 123, K 0.2)", f"{len(SYN7_MIDS)} length classes · {len(SYN7_DATES)} samples · 2016")]
    exs = "".join(f'<div class="example"><span class="n">{n}</span><span class="d">{d}<br>{m}</span>'
                  f'<button class="btn btn-sm">Open</button></div>' for n, d, m in ex)
    return (appbar() + '<div class="loadmain"><h1 class="page" style="font-size:28px">Length-frequency analysis, in your browser</h1>'
            '<p class="lead">TropFishR\'s ELEFAN, ported to Rust and run in this tab. Load length-frequency data to start.</p>'
            '<div class="loadgrid"><div><div class="drop">' + ICON["upload"] +
            '<span class="big">Drop a CSV file here</span><span class="muted">or</span>'
            '<button class="btn btn-primary btn-lg">Choose a file</button>'
            '<span class="muted" style="font-size:13px;margin-top:6px">Wide layout: a length column, then one column per sampling date.</span></div>'
            '<div style="margin-top:16px"><div class="group-label">The format</div>'
            '<div class="codeblock" style="font-size:12.5px">length,2024-01-15,2024-02-15\n10.5,0,3\n11.5,2,NA</div>'
            '<p class="note">Mid-lengths in the first column, increasing. Dates as <span class="mono">YYYY-MM-DD</span>. '
            'Empty cells, <span class="mono">NA</span> and <span class="mono">NaN</span> are missing. Comma-separated, UTF-8. '
            '<a href="#">More about the format</a></p></div></div>'
            f'<div><div class="group-label">Or try an example</div><div class="examples">{exs}</div>'
            '<p class="note">TropFishR\'s data sets, GPL-3.</p></div></div>'
            '<div class="privacy">' + ICON["lock"].replace('width="14" height="14"', 'width="18" height="18"') +
            '<div><b>Your data stays on this computer.</b> The file is read by this page and never sent anywhere: '
            'there is no server. Closing the tab discards it.</div></div></div>'
            f'<footer class="footer"><span>parrotfish 0.1.0</span><span>TropFishR <span class="mono">{COMMIT}</span></span>'
            '<a href="#" class="quietlink">Source and licence (GPL-3)</a><a href="#" class="quietlink">How it matches R</a></footer>')


def load_preview():
    tot = [sum(SYN4_COUNTS[j][i] for j in range(len(SYN4_MIDS))) for i in range(len(SYN4_DATES))]
    plot = lfq_plot(SYN4_MIDS, SYN4_DATES, SYN4_COUNTS, kind="counts", shading=False, w=820, h=560,
                    title="Counts of synLFQ4 by sample")
    cols = 7
    head = "".join(f'<th>{d.isoformat()}</th>' for d in SYN4_DATES[:cols])
    body = ""
    for j in range(0, 18):
        cells = "".join(
            f'<td class="{"z" if SYN4_COUNTS[j][i] == 0 else ""}">{grouped(SYN4_COUNTS[j][i])}</td>'
            for i in range(cols))
        body += f'<tr><th>{SYN4_MIDS[j]:g}</th>{cells}</tr>'
    foot = "".join(f'<td>{grouped(t)}</td>' for t in tot[:cols])
    table = (f'<div class="datatable"><div class="head"><h2 class="section" style="font-size:14px">The file</h2>'
             f'<span class="muted" style="font-size:12px">rows 1–18 of {len(SYN4_MIDS)} · columns 1–{cols} of {len(SYN4_DATES)} · scrolls</span></div>'
             f'<div style="overflow:hidden"><table><thead><tr><th style="text-align:right">length</th>{head}</tr></thead>'
             f'<tbody>{body}</tbody><tfoot><tr><th style="text-align:right">total</th>{foot}</tr></tfoot></table></div></div>')
    widths = {b - a for a, b in zip(SYN4_MIDS, SYN4_MIDS[1:])}
    checks = [
        ("ok", f'Mid-lengths increase in steps of {min(widths):g}'),
        ("ok", "Dates in order, none repeated"),
        ("ok", "No missing counts"),
        ("ok", "No empty samples"),
        ("ok", f'Smallest sample: {grouped(min(tot))} fish ({SYN4_DATES[tot.index(min(tot))].isoformat()})'),
    ]
    ch = "".join(f'<li class="{c}">{ICON["check"] if c == "ok" else ICON["warn"]}{t}</li>' for c, t in checks)
    return (appbar('<span class="file mono">synLFQ4.csv</span><span class="meta">read just now</span>') +
            '<div style="padding:20px 24px 28px">'
            '<div style="display:flex;align-items:flex-start;gap:16px"><div style="flex:1">'
            '<h1 class="page">Check the data</h1>'
            f'<p style="margin:6px 0 0;font-size:15px"><b class="mono">synLFQ4.csv</b> · <b class="num">{len(SYN4_MIDS)}</b> length classes, '
            f'{SYN4_MIDS[0]:g} to {SYN4_MIDS[-1]:g} · <b class="num">{len(SYN4_DATES)}</b> samples, '
            f'{SYN4_DATES[0].isoformat()} to {SYN4_DATES[-1].isoformat()} · <b class="num">{grouped(sum(tot))}</b> fish</p>'
            f'<ul class="checks">{ch}</ul></div>'
            '<div style="display:flex;gap:8px;align-items:center">'
            '<div class="field" style="margin:0 8px 0 0;grid-template-columns:auto auto"><label><span class="p" style="font-size:13px;color:var(--color-text)">Lengths in</span></label>'
            '<span class="input">cm<span class="u">' + ICON["chevd"] + '</span></span></div>'
            '<button class="btn btn-lg">Choose another file</button>'
            '<button class="btn btn-primary btn-lg">Continue to analysis</button></div></div>'
            f'<div class="previewgrid"><div class="plotwrap">{plot}'
            '<div class="legend"><span><i class="lg-count"></i>Count, by length class, to the left of each sample\'s date</span></div></div>'
            f'{table}</div></div>')


def load_error():
    return (appbar('<span class="file mono">catch_2024.csv</span><span class="meta">could not be read</span>') +
            '<div class="loadmain" style="padding-top:28px">'
            '<div class="errorbox" role="alert"><h2>' + ICON["error"] + 'This file can\'t be read</h2>'
            '<div class="msg">CSV line 1: \'15/01/2024\' is not a date in the form YYYY-MM-DD</div>'
            '<p style="margin:6px 0 0;font-size:14px">The header must hold the sampling dates as '
            '<span class="mono">YYYY-MM-DD</span>, such as <span class="mono">2024-01-15</span>. Spreadsheets often '
            'rewrite dates: format the header cells as text, or as <span class="mono">yyyy-mm-dd</span>, before saving as CSV.</p>'
            '<div class="excerpt"><div class="hit"><span>1</span><span>length,<mark>15/01/2024</mark>,15/02/2024,15/03/2024</span></div>'
            '<div><span>2</span><span>10.5,0,3,1</span></div><div><span>3</span><span>11.5,2,NA,4</span></div>'
            '<div><span>4</span><span>12.5,7,5,6</span></div></div>'
            '<div style="display:flex;gap:8px;margin-top:14px"><button class="btn btn-primary">Choose another file</button>'
            '<button class="btn">Show the format</button></div></div>'
            '<div class="group-label" style="margin-top:28px">Other messages, the same way</div>'
            '<div class="errorbox" style="margin-top:8px"><h2>' + ICON["error"] + 'This file can\'t be read</h2>'
            '<div class="msg">CSV line 37: \'n/a\' is not a number</div>'
            '<p style="margin:6px 0 0;font-size:14px">A missing count must be empty, <span class="mono">NA</span> or '
            '<span class="mono">NaN</span>.</p>'
            '<div class="excerpt"><div><span>36</span><span>44.5,12,9,0,3</span></div>'
            '<div class="hit"><span>37</span><span>45.5,8,<mark>n/a</mark>,1,2</span></div>'
            '<div><span>38</span><span>46.5,4,6,0,0</span></div></div></div>'
            '<div class="warnbox" style="margin-top:12px"><h2>' + ICON["warn"] + 'Sample 4 (2024-04-03) has no fish</h2>'
            '<p style="margin:4px 0 0;font-size:14px">ELEFAN stops on an empty sample '
            '(<span class="mono">lfqRestructure</span>). Leave it out to go on; the file is not changed.</p>'
            '<div style="display:flex;gap:8px;margin-top:10px"><button class="btn btn-primary">Leave out 2024-04-03</button>'
            '<button class="btn">Choose another file</button></div></div>'
            '</div>')


def board_load():
    notes = [
        "The first screen (#22) in three states: nothing loaded, a file read and shown for checking, "
        "and a file that can't be read.",
        "The privacy promise is in three places, in the same words: the app bar ('Runs in your browser. "
        "Nothing is uploaded.') on every screen, and the note under the drop zone. Nothing else on the "
        "page may contradict it (no analytics, no fonts or scripts from other sites).",
        "Errors quote the Rust message verbatim (the same text as in Python and Rust, with its line "
        "number), then one or two sentences of help, then the lines of the file around it, with the "
        "offending cell marked. The help text is the app's; the message is the core's.",
        "Checks before the analysis: what <code>LfqData</code> rejects is an error; what would stop "
        "a later step (an empty sample stops <code>lfqRestructure</code>) is a warning with a way on.",
        "The preview plot is <code>plot.lfq(Fname = \"catch\")</code>'s bars, without the shading; the table "
        "shows the file as read, with each sample's total.",
        "Data: synLFQ4 as TropFishR ships it. The error file names and lines are invented.",
    ]
    return page("Load and check the data", "load",
                "<p>Getting a length-frequency file in, and checking it was read right (#22).</p>",
                notes,
                [("Nothing loaded", "first visit", load_empty),
                 ("File read: check", "synLFQ4.csv", load_preview),
                 ("File can't be read", "errors and a warning", load_error)])


def index_board():
    def flow():
        steps = [("Load", "Drop a CSV or open an example", "load"),
                 ("Check", "Summary, checks, table, counts", "load"),
                 ("Restructure", "MA, addl.sqrt; scores plot", "restructure"),
                 ("Fit", "Bounds, GA settings, seed; progress", "fit"),
                 ("Read", "Estimates, curves on the data", "results"),
                 ("Export", "CSV, JSON, SVG; R and Python code", "results")]
        parts = []
        for n, (t, d, b) in enumerate(steps):
            if n:
                parts.append(f'<div class="ar">{ICON["chev"]}</div>')
            parts.append(f'<div class="st"><b>{t}</b>{d}<br><a href="{b}.html">{b}.html</a></div>')
        return f'<div class="flow">{"".join(parts)}</div>'

    def swatches():
        def sw(k):
            return (f'<div class="sw"><i style="background:var({k})"></i><span><code>{k}</code><br>'
                    f'<span class="muted">{TOKENS["light"][k]} · {TOKENS["dark"][k]}</span></span></div>')
        return f'<div class="swatches">{"".join(sw(k) for k in TOKENS["light"])}</div>'

    def ctable():
        rows = "".join(
            f'<tr><td><code>{fg}</code></td><td><code>{bg}</code></td><td class="n">{need:g}</td>'
            f'<td class="n">{lt:.2f}</td><td class="n">{dk:.2f}</td><td>{role}</td></tr>'
            for fg, bg, need, role, lt, dk in contrast_rows())
        return ('<table class="ctable"><thead><tr><th>Foreground</th><th>Background</th><th>Needs</th>'
                f'<th>Light</th><th>Dark</th><th>Role</th></tr></thead><tbody>{rows}</tbody></table>')

    def specimen():
        mids = ALBA_MIDS
        _, dates, sc = read_wide(OUT / "restructure" / "alba_ma7" / "rcounts.csv")
        par = {"Linf": RSA_RESULT["Linf"], "K": RSA_RESULT["K"], "t_anchor": RSA_RESULT["t_anchor"]}
        cur = vbgf_curves(par, yeardec(dates[0]) - .1, yeardec(dates[-1]) + .1, 15)
        p = lfq_plot(mids, dates, sc, curves=cur, w=560, h=340, small=True,
                     title="Specimen: alba, restructured, MA 7, with curves")
        return (f'<div style="padding:0 16px 16px;display:flex;gap:24px;align-items:flex-start">'
                f'<div class="plotwrap" style="flex:none">{p}{legend_scores("Curves: Linf 9.69, K 2.40")}</div>'
                '<div class="typescale" style="flex:1;padding:0">'
                '<div><code>--text-2xl 24px</code><span style="font-size:24px;font-weight:650">Check the data</span></div>'
                '<div><code>--text-xl 20px</code><span style="font-size:20px;font-weight:650">Restructured data</span></div>'
                '<div><code>--text-lg 18px</code><span style="font-size:18px;font-weight:600" class="num">75.54 cm</span></div>'
                '<div><code>--text-md 16px</code><span style="font-size:16px;font-weight:650">Estimates</span></div>'
                '<div><code>--text-base 14px</code><span>Body and controls. Run ELEFAN_GA</span></div>'
                '<div><code>--text-sm 13px</code><span style="font-size:13px">Rail labels, <span class="mono">MA</span> 11</span></div>'
                '<div><code>--text-xs 12px</code><span style="font-size:12px" class="muted num">Captions, table cells, 2006-01-01 · 3,712</span></div>'
                '<div><code>axis 11px</code><span style="font-size:11px" class="muted num">Jan Apr Jul Oct · 20 30 40</span></div>'
                '</div></div>')

    def render():
        return (appbar() + '<div style="padding:16px 8px">'
                '<h2 class="section" style="margin:0 16px">The flow</h2>' + flow() +
                '<h2 class="section" style="margin:8px 16px 0">Plot and type specimens</h2>'
                '<p class="note" style="margin:2px 16px 10px">R\'s <span class="mono">lfqRestructure(alba, MA = 7)</span>, with the curves of the ELEFAN vignette\'s fit.</p>' + specimen() +
                '<h2 class="section" style="margin:8px 16px 0">Colour tokens</h2>' + swatches() +
                '<h2 class="section" style="margin:8px 16px 8px">Contrast (WCAG 2.1)</h2>' + ctable() + '</div>')

    boards = "".join(f'<li><a href="{s}.html">{esc(t)}</a></li>' for s, t in BOARDS[1:])
    return page("parrotfish web app: design boards", "index",
                "<p>Static mock-ups of the web app's screens, drawn to <code>DESIGN.md</code>'s tokens, "
                "in light and dark. Generated by <code>docs/design/build_boards.py</code> from "
                "<code>reference/output/</code>. Boards:</p><ul>" + boards + "</ul>",
                [], [("Overview", "flow, tokens, contrast", render)])


def main():
    if "--tokens" in sys.argv:
        print(tokens_markdown())
        return
    files = {
        "index": index_board(),
        "load": board_load(),
        "restructure": board_restructure(),
        "fit": board_fit(),
        "results": board_results(),
        "surface": board_surface(),
    }
    for name, text in files.items():
        (HERE / f"{name}.html").write_text(text)
        print(f"wrote docs/design/{name}.html ({len(text) // 1024} KB)")
    if "--frames" in sys.argv:
        out = Path(sys.argv[sys.argv.index("--frames") + 1])
        out.mkdir(parents=True, exist_ok=True)
        for stem, th, markup in FRAMES:
            (out / f"{stem}-{th}.html").write_text(
                f'<!doctype html><html lang="en" data-theme="{th}"><head><meta charset="utf-8">'
                f'<style>{theme_css()}\n{CSS}\nhtml,body{{background:var(--color-page);margin:0}}'
                f'.theme{{border:0;border-radius:0}}</style></head>'
                f'<body><div class="theme" data-theme="{th}">{markup}</div></body></html>\n')
        print(f"wrote {len(FRAMES)} frames to {out}")
    fails = [(fg, bg) for fg, bg, need, _, lt, dk in contrast_rows() if min(lt, dk) < need]
    if fails:
        sys.exit(f"contrast below the minimum: {fails}")


if __name__ == "__main__":
    main()
