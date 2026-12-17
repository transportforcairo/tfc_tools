"""tfc_tools.analytics.export.charts

Chart SPECIFICATIONS plus a pure-Python SVG renderer.

Why specifications rather than images
-------------------------------------
An engine describes what it wants drawn; it never draws. The HTML exporter
renders the spec as inline SVG, the XLSX exporter renders the same spec as a
native Excel chart object. One analytic, two faithful renderings, and a third
renderer can be added later without touching any engine.

Why hand-rolled SVG rather than matplotlib or Vega-Lite
--------------------------------------------------------
The plugin currently vendors only sqlalchemy and GeoAlchemy2 through deps.py.
Adding matplotlib would be a heavy, platform-fragile dependency for output that
is worse than what a few hundred lines of SVG produce; adding a JavaScript chart
library would mean either a CDN (breaking offline use) or megabytes of vendored
JS. Inline SVG has neither problem: zero dependencies, prints cleanly, scales,
and works with the file opened straight off a USB stick.

Three chart types cover everything in Phase 1:
  BarChart    — ranked values, e.g. slowest segments, boardings per route
  Matrix      — route x interval heatmaps, the Dodoma figure 22/26 pattern
  RangeChart  — a value with a spread band, e.g. mean headway with +/- 1 sd
"""

from __future__ import annotations

import math
import re
from dataclasses import dataclass, field
from typing import List, Optional, Sequence

from . import brand


def _escape(text) -> str:
    """Minimal XML escaping for text placed inside SVG."""
    return (str(text)
            .replace("&", "&amp;")
            .replace("<", "&lt;")
            .replace(">", "&gt;")
            .replace('"', "&quot;"))


# ---------------------------------------------------------------------------
# Specifications
# ---------------------------------------------------------------------------

@dataclass
class BarChart:
    """Horizontal bar chart of labelled values, drawn in the order supplied."""

    title: str
    labels: List[str]
    values: List[float]
    value_label: str = ""
    caption: str = ""
    colours: Optional[List[str]] = None   # per-bar; defaults to brand blue
    legend: Optional[List[dict]] = None   # shared colour key, when bars are classed
    # Optional grouped bars: [{"label": str, "values": [...], "colour": str}].
    # When set, `values` is ignored and one bar per series is drawn per category,
    # which is how two related quantities (boardings and alightings) are
    # compared without needing two separate figures.
    series: Optional[List[dict]] = None
    kind: str = "bar"

    def to_svg(self, width: int = 760) -> str:
        return _bar_svg(self, width)


@dataclass
class Matrix:
    """Heatmap of one measure across two categorical axes.

    `values[r][c]` corresponds to row_labels[r] and col_labels[c].
    None entries render as an empty cell, which is meaningfully different from
    zero — it means the route does not operate in that interval.
    """

    title: str
    row_labels: List[str]
    col_labels: List[str]
    values: List[List[Optional[float]]]
    value_label: str = ""
    caption: str = ""
    ramp: Optional[Sequence[str]] = None
    reverse: bool = False   # True when low values are the concerning ones
    kind: str = "matrix"

    def to_svg(self, width: int = 760) -> str:
        return _matrix_svg(self, width)


@dataclass
class BoxPlot:
    """Distribution of a measure per category, drawn as horizontal box plots.

    This is the canonical headway regularity figure from the concept note
    (Figure 3-2): one box per route showing the spread of observed headways,
    with the coefficient of variation printed beside the route label.

    A box plot rather than a mean with error bars because headway distributions
    are strongly right-skewed — many short gaps and a few long ones — so the
    median and quartiles describe them far better than a mean and a standard
    deviation, and the outlier dots make the long gaps visible rather than
    averaging them away.

    **Horizontal rather than vertical.** The concept note sketch is vertical,
    which works for the five routes it illustrates. Real networks have dozens of
    route directions with long names, and a vertical layout has to squeeze every
    name into one column width — so the names become unreadable and the figure
    runs off the page. Turning it on its side gives each name a full line of
    readable text and lets the figure grow downwards, which the page already
    scrolls. Everything else follows the sketch.

    `views` holds one set of boxes per filter value, e.g. one per time-of-day
    interval plus an all-intervals view. When there is more than one, the
    renderer draws a dropdown and shows one view at a time.
    """

    title: str
    views: List[dict] = field(default_factory=list)   # {"label": str, "boxes": [...]}
    value_label: str = ""
    caption: str = ""
    legend: List[dict] = field(default_factory=list)
    filter_label: str = "View"
    kind: str = "box"

    def to_svg(self, width: int = 760) -> str:
        """First view only. Used for print and by renderers without scripting."""
        if not self.views:
            return ""
        return _box_svg(self, self.views[0]["boxes"], width)

    def to_html(self, width: int = 900) -> str:
        return _box_html(self, width)


@dataclass
class RangeChart:
    """A central value per category with a low-high band around it.

    Used for headway spread (mean with +/- one standard deviation) and for any
    other "value plus uncertainty" display.
    """

    title: str
    labels: List[str]
    centres: List[float]
    lows: List[float]
    highs: List[float]
    value_label: str = ""
    caption: str = ""
    kind: str = "range"

    def to_svg(self, width: int = 760) -> str:
        return _range_svg(self, width)


# ---------------------------------------------------------------------------
# SVG renderers
# ---------------------------------------------------------------------------

_ROW_HEIGHT = 22
# Label column width. Sized per chart from the longest label rather than fixed,
# because a corridor identified by the routes running over it needs far more
# room than a route name, and a fixed column silently crops it.
_LABEL_WIDTH = 210
_LABEL_WIDTH_MAX = 340
_PAD_TOP = 34
_PAD_BOTTOM = 34
_PAD_RIGHT = 70


def _svg_open(width: int, height: int) -> str:
    return (
        f'<svg xmlns="http://www.w3.org/2000/svg" width="100%" '
        f'viewBox="0 0 {width} {height}" role="img" '
        f'style="font-family:{brand.FONT_BODY};font-size:11px;'
        f'fill:{brand.TEXT_COLOUR};max-width:{width}px">'
    )


def _title(text: str, width: int) -> str:
    return (
        f'<text x="0" y="16" style="font-family:{brand.FONT_HEADING};'
        f'font-size:13px;font-weight:600;fill:{brand.TEXT_COLOUR}">'
        f'{_escape(text)}</text>'
    )


def _bar_svg(spec: BarChart, width: int) -> str:
    n = len(spec.labels)
    if n == 0:
        return ""

    series = getattr(spec, "series", None)
    n_series = len(series) if series else 1
    row_height = _ROW_HEIGHT if n_series == 1 else _ROW_HEIGHT * 0.62 * n_series + 8
    # Fit the label column to the longest label, capped so the bars keep at
    # least half the figure. Labels longer than the cap wrap onto two lines.
    char_w = 11 * 0.52
    longest = max((len(str(lbl)) for lbl in spec.labels), default=0)
    label_width = min(_LABEL_WIDTH_MAX, max(_LABEL_WIDTH, longest * char_w + 12))
    label_width = min(label_width, width * 0.45)
    label_chars = max(10, int((label_width - 12) / char_w))
    wrapped = [_wrap_label(lbl, label_chars)[:2] for lbl in spec.labels]
    if any(len(w) > 1 for w in wrapped):
        row_height = max(row_height, 30.0)

    height = int(_PAD_TOP + n * row_height + _PAD_BOTTOM)
    plot_width = width - label_width - _PAD_RIGHT

    if series:
        all_values = [v for s in series for v in s["values"]]
        clean = [0.0 if (v is None or v != v) else float(v) for v in all_values]
    else:
        clean = [0.0 if (v is None or v != v) else float(v) for v in spec.values]
    vmax = max(clean) if clean else 1.0
    vmax = vmax if vmax > 0 else 1.0

    legend_h = 0.0
    if getattr(spec, "legend", None):
        legend_h = 14.0
    height += int(legend_h)

    parts = [_svg_open(width, height), _title(spec.title, width)]

    if getattr(spec, "legend", None):
        lx = 0.0
        for entry in spec.legend:
            label = str(entry["label"])
            parts.append(
                f'<rect x="{lx:.1f}" y="22" width="13" height="9" rx="1" '
                f'fill="{entry["colour"]}" stroke="{brand.GREY_DARK}" '
                f'stroke-width="0.6"/>'
                f'<text x="{lx + 17:.1f}" y="30" font-size="9.5" '
                f'fill="{brand.GREY_DARK}">{_escape(label)}</text>'
            )
            lx += 17 + len(label) * 5.5 + 14

    # Baseline
    parts.append(
        f'<line x1="{label_width:.1f}" y1="{_PAD_TOP + legend_h - 6:.0f}" '
        f'x2="{label_width:.1f}" y2="{_PAD_TOP + legend_h + n * row_height:.0f}" '
        f'stroke="{brand.GREY_LIGHT}" stroke-width="1"/>'
    )

    def fmt(value):
        # Counts print without decimals; anything fractional keeps two.
        return brand.fmt_number(
            value, 0 if float(value).is_integer() else 2)

    for i, label in enumerate(spec.labels):
        y = _PAD_TOP + legend_h + i * row_height
        lines = wrapped[i]
        first = y + row_height / 2 + 4 - (len(lines) - 1) * 5.5
        for k, line in enumerate(lines):
            parts.append(
                f'<text x="{label_width - 8:.1f}" y="{first + k * 11:.1f}" '
                f'text-anchor="end" font-size="{10.5 if len(lines) > 1 else 11}">'
                f'{_escape(line)}<title>{_escape(label)}</title></text>'
            )

        if series:
            bar_h = (row_height - 8) / n_series
            for k, entry in enumerate(series):
                raw = entry["values"][i] if i < len(entry["values"]) else 0.0
                value = 0.0 if (raw is None or raw != raw) else float(raw)
                bar_width = max(1.0, (value / vmax) * plot_width)
                by = y + 4 + k * bar_h
                parts.append(
                    f'<rect x="{label_width:.1f}" y="{by:.1f}" '
                    f'width="{bar_width:.1f}" height="{max(2.0, bar_h - 1.5):.1f}" '
                    f'fill="{entry.get("colour", brand.BLUE_PRIMARY)}" rx="1">'
                    f'<title>{_escape(label)} — {_escape(entry["label"])}: '
                    f'{fmt(value)}</title></rect>'
                )
                parts.append(
                    f'<text x="{label_width + bar_width + 5:.1f}" '
                    f'y="{by + bar_h / 2 + 3:.1f}" font-size="9.5" '
                    f'fill="{brand.GREY_DARK}">{fmt(value)}</text>'
                )
        else:
            value = clean[i]
            bar_width = max(1.0, (value / vmax) * plot_width)
            colour = (spec.colours[i] if spec.colours and i < len(spec.colours)
                      else brand.BLUE_PRIMARY)
            parts.append(
                f'<rect x="{label_width:.1f}" y="{y + 4}" width="{bar_width:.1f}" '
                f'height="{row_height - 8:.1f}" fill="{colour}" rx="1"/>'
            )
            parts.append(
                f'<text x="{label_width + bar_width + 6:.1f}" '
                f'y="{y + row_height / 2 + 4:.1f}" '
                f'fill="{brand.GREY_DARK}">{fmt(value)}</text>'
            )

    if spec.value_label:
        parts.append(
            f'<text x="{label_width:.1f}" y="{height - 10}" '
            f'fill="{brand.GREY_DARK}">{_escape(spec.value_label)}</text>'
        )
    parts.append("</svg>")
    return "".join(parts)


def _wrap_label(text: str, max_chars: int):
    """Break a label into lines at spaces and underscores.

    The split keeps each separator attached to the token it follows, so
    concatenating the returned lines reproduces the original string exactly —
    no characters are inserted or lost. "WEEKDAY_ Morning off-peak" therefore
    wraps without gaining a space that was never there, and a name written as
    "morning_off_peak" wraps without gaining spaces either.

    A single token longer than the limit is left intact rather than hyphenated,
    since a broken route name is harder to read than a slightly wide column.
    """
    text = str(text)
    if not text:
        return [""]

    # Split after every space or underscore, keeping the separator in place.
    chunks = [c for c in re.split(r"(?<=[ _])", text) if c]

    lines, current = [], ""
    for chunk in chunks:
        candidate = current + chunk
        if len(candidate.rstrip()) <= max_chars or not current:
            current = candidate
        else:
            lines.append(current.rstrip())
            current = chunk
    if current.strip():
        lines.append(current.rstrip())
    return lines or [""]


def _matrix_svg(spec: Matrix, width: int) -> str:
    """Heatmap with horizontal, wrapped row and column labels.

    Rotated labels were previously used to fit long interval names, but they
    clipped at the viewBox edge and were hard to read. Wrapping horizontally
    keeps every character on screen and matches how the same values read in a
    plain table.
    """
    rows = len(spec.row_labels)
    cols = len(spec.col_labels)
    if rows == 0 or cols == 0:
        return ""

    row_font = 10.5
    col_font = 9.5
    line_h = 12
    legend_h = 40

    # Row-label column: wide enough for long route names, capped so the grid
    # keeps most of the width.
    label_width = 200.0
    row_chars = max(12, int((label_width - 10) / (row_font * 0.52)))
    wrapped_rows = [_wrap_label(r, row_chars) for r in spec.row_labels]

    grid_width = width - label_width - 14
    cell_w = max(46.0, grid_width / cols)
    col_chars = max(6, int((cell_w - 6) / (col_font * 0.53)))
    wrapped_cols = [_wrap_label(c, col_chars) for c in spec.col_labels]

    header_h = int(max(len(w) for w in wrapped_cols) * line_h + 30)

    # One constant row height for every row, sized to the tallest label. Letting
    # each row size itself made cells with a two-line route name visibly taller
    # than the rest, which reads as though those cells mean something different.
    # A grid of equal cells is what a heatmap has to be.
    max_row_lines = max(len(w) for w in wrapped_rows)
    row_h = max(20, max_row_lines * line_h + 6)
    height = header_h + rows * row_h + legend_h

    flat = [v for row in spec.values for v in row if v is not None and v == v]
    vmin = min(flat) if flat else 0.0
    vmax = max(flat) if flat else 1.0
    ramp = list(spec.ramp or brand.SEQUENTIAL_BLUE)
    if spec.reverse:
        ramp = list(reversed(ramp))

    parts = [_svg_open(width, height), _title(spec.title, width)]

    # Column headers: horizontal, centred over their column, bottom-aligned to
    # the grid so multi-line labels grow upward into the header space.
    for c, lines in enumerate(wrapped_cols):
        cx = label_width + c * cell_w + cell_w / 2
        first_y = header_h - 8 - (len(lines) - 1) * line_h
        for i, line in enumerate(lines):
            parts.append(
                f'<text x="{cx:.1f}" y="{first_y + i * line_h:.1f}" '
                f'text-anchor="middle" font-size="{col_font:g}" '
                f'font-weight="600">{_escape(line)}</text>'
            )

    y = header_h
    for r, lines in enumerate(wrapped_rows):
        # Row label: horizontal, right-aligned, vertically centred in its row.
        block_top = y + (row_h - len(lines) * line_h) / 2 + line_h - 3
        for i, line in enumerate(lines):
            parts.append(
                f'<text x="{label_width - 9:.1f}" y="{block_top + i * line_h:.1f}" '
                f'text-anchor="end" font-size="{row_font:g}">{_escape(line)}</text>'
            )

        for c in range(cols):
            value = spec.values[r][c] if c < len(spec.values[r]) else None
            x = label_width + c * cell_w
            if value is None or value != value:
                # Pale fill means "does not operate", which is visually
                # distinct from a genuine zero.
                parts.append(
                    f'<rect x="{x:.1f}" y="{y + 1:.1f}" width="{cell_w - 2:.1f}" '
                    f'height="{row_h - 3}" fill="{brand.OFF_WHITE}" '
                    f'stroke="{brand.GREY_VERY_LIGHT}" stroke-width="0.5"/>'
                )
                continue
            fill = brand.ramp_colour(value, vmin, vmax, ramp)
            parts.append(
                f'<rect x="{x:.1f}" y="{y + 1:.1f}" width="{cell_w - 2:.1f}" '
                f'height="{row_h - 3}" fill="{fill}"><title>'
                f'{_escape(spec.row_labels[r])} / {_escape(spec.col_labels[c])}: '
                f'{brand.fmt_number(value)} {_escape(spec.value_label)}</title></rect>'
            )
            dark_fill = fill in (brand.BLUE_DARK, brand.BLUE_PRIMARY,
                                 brand.ORANGE_STRONG, brand.BLUE_MID_DARK)
            text_fill = "#FFFFFF" if dark_fill else brand.TEXT_COLOUR
            parts.append(
                f'<text x="{x + cell_w / 2 - 1:.1f}" y="{y + row_h / 2 + 3:.1f}" '
                f'text-anchor="middle" font-size="9.5" fill="{text_fill}">'
                f'{brand.fmt_number(value, 1)}</text>'
            )
        y += row_h

    # Legend: the ramp with its range and unit annotated.
    legend_y = y + 14
    swatch_w = 26
    for i, colour in enumerate(ramp):
        parts.append(
            f'<rect x="{label_width + i * swatch_w:.1f}" y="{legend_y}" '
            f'width="{swatch_w}" height="10" fill="{colour}"/>'
        )
    parts.append(
        f'<text x="{label_width - 9:.1f}" y="{legend_y + 9}" text-anchor="end" '
        f'fill="{brand.GREY_DARK}">{_escape(spec.value_label)}</text>'
    )
    parts.append(
        f'<text x="{label_width + len(ramp) * swatch_w + 8:.1f}" '
        f'y="{legend_y + 9}" fill="{brand.GREY_DARK}">'
        f'{brand.fmt_number(vmin, 1)} – {brand.fmt_number(vmax, 1)}</text>'
    )
    parts.append("</svg>")
    return "".join(parts)


def box_stats(values, whisker_iqr: float = 1.5) -> Optional[dict]:
    """Quartiles, whiskers and outliers for one distribution.

    Whiskers extend to the furthest observation within `whisker_iqr` times the
    interquartile range of the nearer quartile, which is the Tukey convention;
    anything beyond is an outlier. Needs at least four values for quartiles to
    mean anything.
    """
    clean = sorted(float(v) for v in values
                   if v is not None and v == v)
    if len(clean) < 4:
        return None

    def quantile(q):
        pos = q * (len(clean) - 1)
        low = int(math.floor(pos))
        high = min(low + 1, len(clean) - 1)
        return clean[low] + (clean[high] - clean[low]) * (pos - low)

    q1, med, q3 = quantile(0.25), quantile(0.5), quantile(0.75)
    iqr = q3 - q1
    lo_fence, hi_fence = q1 - whisker_iqr * iqr, q3 + whisker_iqr * iqr
    inside = [v for v in clean if lo_fence <= v <= hi_fence]
    outliers = [v for v in clean if v < lo_fence or v > hi_fence]
    return {
        "q1": q1, "med": med, "q3": q3,
        "low": min(inside) if inside else q1,
        "high": max(inside) if inside else q3,
        "outliers": outliers,
        "n": len(clean),
    }


def _nice_axis_max(value: float) -> float:
    """Round an axis maximum up to a readable 1 / 2 / 5 x power of ten."""
    if value <= 0:
        return 1.0
    exponent = math.floor(math.log10(value))
    for step in (1, 2, 2.5, 5, 10):
        candidate = step * (10 ** exponent)
        if candidate >= value:
            return candidate
    return 10 ** (exponent + 1)


# Horizontal box plot geometry.
_BOX_ROW_H = 26.0          # vertical space per route
_BOX_NAME_W = 236.0        # room for a route name on one readable line
_BOX_CV_W = 190.0           # right-hand column for the coefficient of variation
_BOX_TOP = 74.0            # title, legend rows and the top axis
_BOX_AXIS_H = 34.0         # axis labels and caption beneath the plot


def _box_svg(spec: "BoxPlot", boxes, width: int = 900) -> str:
    """One horizontal box plot per category.

    Route names sit on the left at full readable size, the coefficient of
    variation on the right, and the figure grows downwards as routes are added
    rather than sideways off the page.
    """
    if not boxes:
        return ""

    plot_w = max(240.0, width - _BOX_NAME_W - _BOX_CV_W - 16)
    height = int(_BOX_TOP + len(boxes) * _BOX_ROW_H + _BOX_AXIS_H)

    # Axis maximum from the whisker tops, clipped at their 90th percentile.
    #
    # Headways across a network span a wide range — an infrequent feeder can run
    # twenty or thirty times the headway of a trunk route — so scaling the axis
    # to the single largest observation squashes every frequent route into a
    # flat line and the figure conveys nothing. Clipping keeps the bulk of the
    # network readable; rows that extend beyond the axis are marked and their
    # true extent is given in the tooltip, so nothing is hidden.
    tops = sorted(b["high"] for b in boxes)
    idx = min(len(tops) - 1, int(math.ceil(0.90 * (len(tops) - 1))))
    vmax = _nice_axis_max(tops[idx] * 1.04) if tops[idx] > 0 else 1.0
    clipped = sum(1 for b in boxes
                  if max([b["high"]] + (b["outliers"] or [])) > vmax)

    def x_of(v):
        return _BOX_NAME_W + (min(v, vmax) / vmax) * plot_w

    # The marker legend occupies the row above the top axis, so the axis labels
    # sit between them; both are positioned from _BOX_TOP.

    parts = [_svg_open(width, height), _title(spec.title, width)]

    # Vertical gridlines and axis labels along the bottom.
    ticks = 5
    axis_y = _BOX_TOP + len(boxes) * _BOX_ROW_H
    for i in range(ticks + 1):
        v = vmax * i / ticks
        x = x_of(v)
        tick_text = brand.fmt_number(v, 0 if vmax >= 10 else 1)
        # Scale printed along the top as well as the bottom. With one row per
        # route a long figure otherwise leaves the reader scrolling back to the
        # bottom to work out what a bar length means.
        parts.append(
            f'<line x1="{x:.1f}" y1="{_BOX_TOP - 4}" x2="{x:.1f}" '
            f'y2="{axis_y:.1f}" stroke="{brand.GREY_VERY_LIGHT}" '
            f'stroke-width="1"/>'
            f'<text x="{x:.1f}" y="{_BOX_TOP - 9:.1f}" text-anchor="middle" '
            f'font-size="10" fill="{brand.GREY_DARK}">{tick_text}</text>'
            f'<text x="{x:.1f}" y="{axis_y + 14:.1f}" text-anchor="middle" '
            f'font-size="10" fill="{brand.GREY_DARK}">{tick_text}</text>'
        )
    if spec.value_label:
        parts.append(
            f'<text x="{_BOX_NAME_W + plot_w / 2:.1f}" y="{axis_y + 28:.1f}" '
            f'text-anchor="middle" font-size="10.5" fill="{brand.GREY_DARK}">'
            f'{_escape(spec.value_label)}</text>'
        )

    box_h = _BOX_ROW_H * 0.54

    for i, b in enumerate(boxes):
        cy = _BOX_TOP + _BOX_ROW_H * (i + 0.5)
        y0 = cy - box_h / 2
        colour = b.get("colour", brand.BLUE_LIGHT)
        true_max = max([b["high"]] + (b["outliers"] or []))

        # Route name, left aligned and given a whole line, truncated only if it
        # would otherwise run into the plot.
        name = b["label"]
        max_chars = int(_BOX_NAME_W / 5.6)
        shown = name if len(name) <= max_chars else name[: max_chars - 1] + "…"
        parts.append(
            f'<text x="0" y="{cy + 3.6:.1f}" font-size="11">{_escape(shown)}'
            f'<title>{_escape(name)}</title></text>'
        )

        # Whiskers with caps.
        parts.append(
            f'<line x1="{x_of(b["low"]):.1f}" y1="{cy:.1f}" '
            f'x2="{x_of(b["q1"]):.1f}" y2="{cy:.1f}" '
            f'stroke="{brand.GREY_DARK}" stroke-width="1"/>'
            f'<line x1="{x_of(b["q3"]):.1f}" y1="{cy:.1f}" '
            f'x2="{x_of(min(b["high"], vmax)):.1f}" y2="{cy:.1f}" '
            f'stroke="{brand.GREY_DARK}" stroke-width="1"/>'
            f'<line x1="{x_of(b["low"]):.1f}" y1="{cy - box_h / 4:.1f}" '
            f'x2="{x_of(b["low"]):.1f}" y2="{cy + box_h / 4:.1f}" '
            f'stroke="{brand.GREY_DARK}" stroke-width="1"/>'
        )
        if b["high"] <= vmax:
            parts.append(
                f'<line x1="{x_of(b["high"]):.1f}" y1="{cy - box_h / 4:.1f}" '
                f'x2="{x_of(b["high"]):.1f}" y2="{cy + box_h / 4:.1f}" '
                f'stroke="{brand.GREY_DARK}" stroke-width="1"/>'
            )

        # The interquartile box.
        x1, x3 = x_of(b["q1"]), x_of(b["q3"])
        tip = (f'{_escape(b["label"])} — median '
               f'{brand.fmt_number(b["med"], 1)}, middle half '
               f'{brand.fmt_number(b["q1"], 1)} to {brand.fmt_number(b["q3"], 1)}, '
               f'longest gap {brand.fmt_number(true_max, 1)}, '
               f'{b.get("n", 0):,} headways')
        parts.append(
            f'<rect x="{x1:.1f}" y="{y0:.1f}" width="{max(1.5, x3 - x1):.1f}" '
            f'height="{box_h:.1f}" fill="{colour}" stroke="{brand.GREY_DARK}" '
            f'stroke-width="0.8" rx="1"><title>{tip}</title></rect>'
        )
        # Median.
        parts.append(
            f'<line x1="{x_of(b["med"]):.1f}" y1="{y0:.1f}" '
            f'x2="{x_of(b["med"]):.1f}" y2="{y0 + box_h:.1f}" '
            f'stroke="{brand.BLUE_DARK}" stroke-width="2"/>'
        )
        # Individual long gaps within the axis.
        for v in [v for v in (b["outliers"] or []) if v <= vmax][:16]:
            parts.append(
                f'<circle cx="{x_of(v):.1f}" cy="{cy:.1f}" r="2.1" '
                f'fill="{brand.ORANGE_MID}" fill-opacity="0.85"/>'
            )
        # Chevron where the distribution continues past the axis.
        if true_max > vmax:
            ex = _BOX_NAME_W + plot_w + 3
            parts.append(
                f'<path d="M{ex - 5:.1f},{cy - 4:.1f} L{ex:.1f},{cy:.1f} '
                f'L{ex - 5:.1f},{cy + 4:.1f}" fill="none" '
                f'stroke="{brand.ORANGE_STRONG}" stroke-width="1.6" '
                f'stroke-linecap="round"><title>Longest gap '
                f'{brand.fmt_number(true_max, 1)}, beyond the axis</title></path>'
            )

        # Two right-hand columns, each under its own heading. A single cell
        # holding both numbers made it impossible to tell which was which.
        if b.get("cv_text"):
            parts.append(
                f'<text x="{width - _BOX_CV_W / 2 - 4:.1f}" y="{cy + 3.6:.1f}" '
                f'text-anchor="middle" font-size="10.5" font-weight="600" '
                f'fill="{brand.GREY_DARK}">{_escape(b["cv_text"])}</text>'
            )
        if b.get("sd_text"):
            parts.append(
                f'<text x="{width - 4}" y="{cy + 3.6:.1f}" text-anchor="end" '
                f'font-size="10.5" font-weight="600" fill="{brand.GREY_DARK}">'
                f'{_escape(b["sd_text"])}</text>'
            )

    # Column heading for the coefficient, set on two lines and raised clear of
    # the top axis so it cannot collide with the last tick label.
    # Headings side by side, one over each column.
    parts.append(
        f'<text x="{width - _BOX_CV_W / 2 - 4:.1f}" y="{_BOX_TOP - 22:.1f}" '
        f'text-anchor="middle" font-size="9.5" font-weight="600" '
        f'fill="{brand.GREY_DARK}">Coefficient</text>'
        f'<text x="{width - _BOX_CV_W / 2 - 4:.1f}" y="{_BOX_TOP - 12:.1f}" '
        f'text-anchor="middle" font-size="9.5" font-weight="600" '
        f'fill="{brand.GREY_DARK}">of variation</text>'
        f'<text x="{width - 4}" y="{_BOX_TOP - 22:.1f}" text-anchor="end" '
        f'font-size="9.5" font-weight="600" fill="{brand.GREY_DARK}">'
        f'Standard</text>'
        f'<text x="{width - 4}" y="{_BOX_TOP - 12:.1f}" text-anchor="end" '
        f'font-size="9.5" font-weight="600" fill="{brand.GREY_DARK}">'
        f'deviation (min)</text>'
    )

    # Legend row one: the colour classes, laid out by measured text width so
    # entries cannot overlap however long the class names are.
    if spec.legend:
        lx = 0.0
        ly = 26.0
        for entry in spec.legend:
            label = str(entry["label"])
            block = 17 + len(label) * 5.5 + 14
            if lx + block > width:            # wrap rather than run off the edge
                lx = 0.0
                ly += 13.0
            parts.append(
                f'<rect x="{lx:.1f}" y="{ly:.1f}" width="13" height="9" rx="1" '
                f'fill="{entry["colour"]}" stroke="{brand.GREY_DARK}" '
                f'stroke-width="0.6"/>'
                f'<text x="{lx + 17:.1f}" y="{ly + 8:.1f}" font-size="9.5" '
                f'fill="{brand.GREY_DARK}">{_escape(label)}</text>'
            )
            lx += block

    # Legend row two: what the marks on each row mean. Without this the dots and
    # the arrows are unexplained decoration.
    my = _BOX_TOP - 28.0
    parts.append(
        # median tick
        f'<line x1="6" y1="{my - 4:.1f}" x2="6" y2="{my + 4:.1f}" '
        f'stroke="{brand.BLUE_DARK}" stroke-width="2"/>'
        f'<text x="13" y="{my + 3.5:.1f}" font-size="9.5" '
        f'fill="{brand.GREY_DARK}">median</text>'
        # box
        f'<rect x="66" y="{my - 4:.1f}" width="16" height="8" rx="1" '
        f'fill="{brand.GREY_VERY_LIGHT}" stroke="{brand.GREY_DARK}" '
        f'stroke-width="0.6"/>'
        f'<text x="86" y="{my + 3.5:.1f}" font-size="9.5" '
        f'fill="{brand.GREY_DARK}">middle half of headways</text>'
        # whisker
        f'<line x1="216" y1="{my:.1f}" x2="236" y2="{my:.1f}" '
        f'stroke="{brand.GREY_DARK}" stroke-width="1"/>'
        f'<line x1="216" y1="{my - 3:.1f}" x2="216" y2="{my + 3:.1f}" '
        f'stroke="{brand.GREY_DARK}" stroke-width="1"/>'
        f'<text x="240" y="{my + 3.5:.1f}" font-size="9.5" '
        f'fill="{brand.GREY_DARK}">typical range</text>'
        # outlier dot
        f'<circle cx="326" cy="{my:.1f}" r="2.6" fill="{brand.ORANGE_MID}"/>'
        f'<text x="333" y="{my + 3.5:.1f}" font-size="9.5" '
        f'fill="{brand.GREY_DARK}">one unusually long gap</text>'
        # clipping arrow
        f'<path d="M456,{my - 4:.1f} L461,{my:.1f} L456,{my + 4:.1f}" '
        f'fill="none" stroke="{brand.ORANGE_STRONG}" stroke-width="1.6" '
        f'stroke-linecap="round"/>'
        f'<text x="467" y="{my + 3.5:.1f}" font-size="9.5" '
        f'fill="{brand.GREY_DARK}">continues past the axis</text>'
    )

    if clipped:
        parts.append(
            f'<text x="{width - 4}" y="{axis_y + 28:.1f}" text-anchor="end" '
            f'font-size="9.5" fill="{brand.GREY_DARK}">{clipped} '
            f'{"rows extend" if clipped != 1 else "row extends"} beyond the '
            f'axis</text>'
        )

    parts.append("</svg>")
    return "".join(parts)


def _box_html(spec: "BoxPlot", width: int = 900) -> str:
    """Render every view, with a dropdown to switch between them.

    Each view is a complete pre-rendered SVG toggled by display, so switching is
    instantaneous and the figure still works with scripting unavailable — the
    first view simply stays on screen.
    """
    if not spec.views:
        return ""
    if len(spec.views) == 1:
        return (f'<div class="figure">{_box_svg(spec, spec.views[0]["boxes"], width)}'
                f'</div>')

    uid = "bx" + str(abs(hash((spec.title, len(spec.views)))) % 1000000)
    options = "".join(
        f'<option value="{i}">{_escape(v["label"])}</option>'
        for i, v in enumerate(spec.views)
    )
    panels = "".join(
        f'<div class="bx-view" data-i="{i}" style="display:'
        f'{"block" if i == 0 else "none"}">'
        f'{_box_svg(spec, v["boxes"], width)}</div>'
        for i, v in enumerate(spec.views)
    )
    return f"""<div class="figure bx-wrap" id="{uid}">
  <div class="bx-ctl"><label>{_escape(spec.filter_label)}
    <select id="{uid}-sel">{options}</select></label></div>
  {panels}
</div>
<script>(function(){{
  var w=document.getElementById('{uid}'), s=document.getElementById('{uid}-sel');
  if(!w||!s) return;
  s.addEventListener('change',function(){{
    w.querySelectorAll('.bx-view').forEach(function(v){{
      v.style.display = (v.getAttribute('data-i')===s.value)?'block':'none';
    }});
  }});
}})();</script>"""


def _range_svg(spec: RangeChart, width: int) -> str:
    n = len(spec.labels)
    if n == 0:
        return ""
    height = _PAD_TOP + n * _ROW_HEIGHT + _PAD_BOTTOM
    plot_width = width - _LABEL_WIDTH - _PAD_RIGHT

    highs = [0.0 if (v is None or v != v) else float(v) for v in spec.highs]
    vmax = max(highs) if highs else 1.0
    vmax = vmax if vmax > 0 else 1.0

    parts = [_svg_open(width, height), _title(spec.title, width)]
    parts.append(
        f'<line x1="{_LABEL_WIDTH}" y1="{_PAD_TOP - 6}" x2="{_LABEL_WIDTH}" '
        f'y2="{_PAD_TOP + n * _ROW_HEIGHT}" stroke="{brand.GREY_LIGHT}"/>'
    )

    def scale(v):
        return _LABEL_WIDTH + max(0.0, min(1.0, v / vmax)) * plot_width

    for i in range(n):
        y = _PAD_TOP + i * _ROW_HEIGHT
        centre = spec.centres[i] if spec.centres[i] == spec.centres[i] else 0.0
        low = max(0.0, spec.lows[i] if spec.lows[i] == spec.lows[i] else centre)
        high = spec.highs[i] if spec.highs[i] == spec.highs[i] else centre

        parts.append(
            f'<text x="{_LABEL_WIDTH - 8}" y="{y + 15}" text-anchor="end">'
            f'{_escape(spec.labels[i])}</text>'
        )
        # Spread band.
        parts.append(
            f'<rect x="{scale(low):.1f}" y="{y + 6}" '
            f'width="{max(1.0, scale(high) - scale(low)):.1f}" height="{_ROW_HEIGHT - 12}" '
            f'fill="{brand.BLUE_LIGHT}" rx="1"/>'
        )
        # Central value marker.
        parts.append(
            f'<line x1="{scale(centre):.1f}" y1="{y + 3}" x2="{scale(centre):.1f}" '
            f'y2="{y + _ROW_HEIGHT - 3}" stroke="{brand.BLUE_DARK}" stroke-width="2.5"/>'
        )
        parts.append(
            f'<text x="{scale(high) + 6:.1f}" y="{y + 15}" fill="{brand.GREY_DARK}">'
            f'{brand.fmt_number(centre)}</text>'
        )

    if spec.value_label:
        parts.append(
            f'<text x="{_LABEL_WIDTH}" y="{height - 10}" fill="{brand.GREY_DARK}">'
            f'{_escape(spec.value_label)}</text>'
        )
    parts.append("</svg>")
    return "".join(parts)


@dataclass
class ChartTabs:
    """Several charts of the same shape shown one at a time behind tabs.

    Used where one set of categories can be measured two ways — boardings as
    surveyed and scaled to the hour — and the reader needs to switch between
    them in place rather than scroll between two figures. The tab colours match
    the table's, so "orange means scaled" holds across the whole report.
    """

    tabs: List[dict] = field(default_factory=list)   # {"key","label","chart"}
    caption: str = ""
    description: str = ""
    kind: str = "charttabs"

    @property
    def title(self) -> str:
        live = [t for t in self.tabs if t.get("chart") is not None]
        return live[0]["chart"].title if live else ""

    def to_svg(self, width: int = 760) -> str:
        live = [t for t in self.tabs if t.get("chart") is not None]
        return live[0]["chart"].to_svg(width) if live else ""

    def to_html(self, width: int = 900) -> str:
        live = [t for t in self.tabs if t.get("chart") is not None]
        if not live:
            return ""
        if len(live) == 1:
            return f'<div class="figure">{live[0]["chart"].to_svg(width)}</div>'

        uid = "ct" + str(abs(hash(tuple(t["label"] for t in live))) % 1000000)
        buttons = "".join(
            f'<button class="tabbtn tab-{t.get("key", "a")}'
            f'{" active" if i == 0 else ""}" data-i="{i}">'
            f'{_escape(t["label"])}</button>'
            for i, t in enumerate(live)
        )
        panels = "".join(
            f'<div class="ct-panel figure" data-i="{i}" style="display:'
            f'{"block" if i == 0 else "none"}">{t["chart"].to_svg(width)}</div>'
            for i, t in enumerate(live)
        )
        desc = (f'<p class="tfc-map-desc">{self.description}</p>'
                if self.description else "")
        return f"""{desc}<div class="ct-wrap" id="{uid}">
  <div class="coltabs">{buttons}</div>
  {panels}
</div>
<script>(function(){{
  var w=document.getElementById('{uid}');
  if(!w) return;
  w.querySelectorAll('.coltabs button').forEach(function(b){{
    b.addEventListener('click',function(){{
      w.querySelectorAll('.coltabs button').forEach(function(o){{
        o.classList.remove('active'); }});
      b.classList.add('active');
      var want=b.getAttribute('data-i');
      w.querySelectorAll('.ct-panel').forEach(function(p){{
        p.style.display=(p.getAttribute('data-i')===want)?'block':'none';
      }});
    }});
  }});
}})();</script>"""
