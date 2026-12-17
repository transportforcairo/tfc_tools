"""tfc_tools.analytics.export.writers

The three renderers, plus the dispatcher every algorithm calls.

    write_result(result, output_folder, formats=("gpkg", "xlsx", "html"))

Each renderer reads ONLY the AnalysisResult contract, so none of them knows or
cares which analytic produced the data.

GeoPackage — layers plus tables, one file per analytic run. Written with
             geopandas/pyogrio, the same mechanism the existing tools use.
XLSX       — one sheet per table, native Excel chart objects (openpyxl, which
             ships with QGIS), brand fonts and fills.
HTML       — a single self-contained file in TfC house style: inline SVG charts,
             styled tables, provenance footer, and optionally the workbook
             embedded as a base64 download link so one file can be emailed.
"""

from __future__ import annotations

import logging

import base64
import os
from typing import Dict, Iterable, List, Optional

import pandas as pd

from . import brand
from .maps import map_css, map_head, tabs_css
from ..core.quality import describe_methods

_LOG = logging.getLogger(__name__)


# ---------------------------------------------------------------------------
# GeoPackage
# ---------------------------------------------------------------------------

def write_gpkg(result, path: str, feedback=None) -> Optional[str]:
    """Write every layer and table in the result to one GeoPackage.

    Spatial layers keep their geometry; plain tables are written as attribute-
    only tables, which QGIS lists under the same GeoPackage and which can be
    joined to the layers in a project.

    Layer names are prefixed with the analysis id so that when the umbrella
    report tool writes several analytics into one GeoPackage, nothing collides.
    """
    import geopandas as gpd

    written: List[str] = []

    for name, gdf in result.layers.items():
        if gdf is None or len(gdf) == 0:
            continue
        layer_name = f"{result.id}_{name}"
        gdf.to_file(path, layer=layer_name, driver="GPKG", index=False)
        written.append(layer_name)

    for name, df in result.tables.items():
        if df is None or df.empty:
            continue
        layer_name = f"{result.id}_{name}"
        # An attribute-only GeoDataFrame writes as a non-spatial GPKG table.
        gpd.GeoDataFrame(df.copy()).to_file(
            path, layer=layer_name, driver="GPKG", index=False
        )
        written.append(layer_name)

    # Provenance and confidence always travel with the data.
    import geopandas as _gpd
    _gpd.GeoDataFrame(result.metadata_frame()).to_file(
        path, layer=f"{result.id}_metadata", driver="GPKG", index=False)
    _gpd.GeoDataFrame(result.quality.to_frame()).to_file(
        path, layer=f"{result.id}_quality", driver="GPKG", index=False)

    if feedback is not None:
        try:
            feedback.pushInfo(f"Wrote {len(written)} layers to {path}")
        except Exception as exc:
            _LOG.debug("Could not write to the QGIS feedback: %s", exc)
    return path


# ---------------------------------------------------------------------------
# XLSX
# ---------------------------------------------------------------------------

def _safe_sheet_name(name: str, used: set) -> str:
    """Excel sheet names: 31 chars max, no : \\ / ? * [ ] and must be unique."""
    cleaned = "".join(c for c in str(name) if c not in ':\\/?*[]')[:31] or "sheet"
    candidate = cleaned
    suffix = 1
    while candidate.lower() in used:
        tail = f"_{suffix}"
        candidate = cleaned[: 31 - len(tail)] + tail
        suffix += 1
    used.add(candidate.lower())
    return candidate


def write_xlsx(result, path: str, feedback=None) -> Optional[str]:
    """Write the result as an Excel workbook with native charts.

    Uses openpyxl, which ships with QGIS on every platform, so this adds no new
    dependency. Charts are real Excel objects rather than pictures, so a client
    can restyle or re-range them.
    """
    from openpyxl import Workbook
    from openpyxl.chart import BarChart as XLBarChart, Reference
    from openpyxl.styles import Alignment, Font, PatternFill
    from openpyxl.utils import get_column_letter

    wb = Workbook()
    wb.remove(wb.active)   # drop the default empty sheet
    used_names: set = set()

    header_font = Font(name=brand.XLSX_FONT_HEADING, bold=True, color="FFFFFF", size=10)
    header_fill = PatternFill("solid", fgColor=brand.BLUE_PRIMARY.lstrip("#"))
    body_font = Font(name=brand.XLSX_FONT_BODY, color=brand.TEXT_COLOUR.lstrip("#"), size=10)

    def add_sheet(title: str, df: pd.DataFrame):
        sheet = wb.create_sheet(_safe_sheet_name(title, used_names))
        # Header row.
        for col_index, column in enumerate(df.columns, start=1):
            cell = sheet.cell(row=1, column=col_index, value=str(column))
            cell.font = header_font
            cell.fill = header_fill
            cell.alignment = Alignment(horizontal="center", vertical="center",
                                       wrap_text=True)
        # Body rows. Geometry is dropped: it belongs in the GeoPackage, and WKT
        # strings make a workbook unusable.
        for row_index, (_, row) in enumerate(df.iterrows(), start=2):
            for col_index, column in enumerate(df.columns, start=1):
                value = row[column]
                if isinstance(value, float) and value != value:
                    value = None
                elif not isinstance(value, (int, float, type(None))):
                    value = str(value)
                cell = sheet.cell(row=row_index, column=col_index, value=value)
                cell.font = body_font
                if isinstance(value, float):
                    cell.number_format = "#,##0.00"
                elif isinstance(value, int):
                    cell.number_format = "#,##0"
        # Column widths from the longest cell, capped so one long note does not
        # push a column off screen.
        for col_index, column in enumerate(df.columns, start=1):
            longest = max(
                [len(str(column))] +
                [len(str(v)) for v in df[column].head(200).tolist()]
            )
            sheet.column_dimensions[get_column_letter(col_index)].width = min(
                42, max(10, longest + 2))
        sheet.freeze_panes = "A2"
        return sheet

    # Data sheets — geometry columns removed.
    for name, df in result.tables.items():
        if df is None or df.empty:
            continue
        add_sheet(name, df.drop(columns=[c for c in ("geometry", "geom")
                                         if c in df.columns]))

    for name, gdf in result.layers.items():
        if gdf is None or len(gdf) == 0:
            continue
        flat = pd.DataFrame(gdf.drop(columns=[c for c in ("geometry", "geom")
                                              if c in gdf.columns]))
        add_sheet(f"{name}", flat)

    # Chart sheets. Bar charts become native Excel charts; matrix and range
    # charts are written as their underlying data, since Excel has no faithful
    # equivalent and a wrong chart is worse than a clean table.
    for index, spec in enumerate(result.charts, start=1):
        if getattr(spec, "kind", "") == "bar":
            if getattr(spec, "series", None):
                # Grouped bars: one column per series, so the workbook carries
                # the same comparison the figure shows.
                data = pd.DataFrame({"category": spec.labels})
                for entry in spec.series:
                    data[entry["label"]] = entry["values"]
            else:
                data = pd.DataFrame({"category": spec.labels,
                                     (spec.value_label or "value"): spec.values})
            sheet = add_sheet(f"chart {index}", data)
            chart = XLBarChart()
            chart.type = "bar"
            chart.title = spec.title
            chart.y_axis.title = spec.value_label or None
            values = Reference(sheet, min_col=2, min_row=1, max_row=len(data) + 1)
            cats = Reference(sheet, min_col=1, min_row=2, max_row=len(data) + 1)
            chart.add_data(values, titles_from_data=True)
            chart.set_categories(cats)
            chart.height = max(7, min(20, len(data) * 0.45))
            chart.width = 18
            if chart.series:
                chart.series[0].graphicalProperties.solidFill = \
                    brand.BLUE_PRIMARY.lstrip("#")
            sheet.add_chart(chart, f"D2")
        elif getattr(spec, "kind", "") == "matrix":
            rows = []
            for r, row_label in enumerate(spec.row_labels):
                record = {"row": row_label}
                for c, col_label in enumerate(spec.col_labels):
                    record[col_label] = (spec.values[r][c]
                                         if c < len(spec.values[r]) else None)
                rows.append(record)
            add_sheet(f"chart {index}", pd.DataFrame(rows))
        elif getattr(spec, "kind", "") == "charttabs":
            # Every tab shares the same categories, so one sheet carries
            # each tab's series side by side rather than one sheet per tab.
            live = [t for t in spec.tabs if t.get("chart") is not None]
            if live:
                frame = pd.DataFrame({"category": live[0]["chart"].labels})
                for t in live:
                    chart = t["chart"]
                    if getattr(chart, "series", None):
                        for entry in chart.series:
                            frame[f'{t["label"]} - {entry["label"]}'] = \
                                entry["values"]
                    else:
                        frame[t["label"]] = chart.values
                add_sheet(f"chart {index}", frame)
            continue
        elif getattr(spec, "kind", "") in ("map", "maptabs"):
            # A map has no faithful Excel equivalent. The underlying attributes
            # are already on the layer sheets, and the styled geometry is in the
            # GeoPackage, so nothing is lost by skipping it here.
            continue
        elif getattr(spec, "kind", "") == "range":
            add_sheet(f"chart {index}", pd.DataFrame({
                "category": spec.labels,
                "centre": spec.centres,
                "low": spec.lows,
                "high": spec.highs,
            }))

    # Provenance and confidence, always last so they are easy to find.
    add_sheet("metadata", result.metadata_frame())
    add_sheet("quality", result.quality.to_frame())

    wb.save(path)
    if feedback is not None:
        try:
            feedback.pushInfo(f"Wrote workbook {path}")
        except Exception as exc:
            _LOG.debug("Could not write to the QGIS feedback: %s", exc)
    return path


# ---------------------------------------------------------------------------
# HTML
# ---------------------------------------------------------------------------

_CSS = """
:root {{ --tfc-blue: {blue}; --tfc-text: {text}; --tfc-offwhite: {offwhite}; }}
* {{ box-sizing: border-box; }}
body {{ font-family: {font_body}; color: var(--tfc-text); background: #ffffff;
       margin: 0; padding: 0 0 60px 0; font-size: 13px; line-height: 1.55; }}
.wrap {{ max-width: 900px; margin: 0 auto; padding: 0 24px; }}
header.report {{ border-bottom: 3px solid var(--tfc-blue); margin-bottom: 28px;
                 padding: 30px 0 18px 0; }}
header.report .mark {{ font-family: {font_heading}; font-weight: 700;
                       color: var(--tfc-blue); letter-spacing: 0.14em;
                       font-size: 12px; text-transform: uppercase; }}
h1 {{ font-family: {font_heading}; font-size: 23px; font-weight: 600;
      margin: 8px 0 4px 0; color: var(--tfc-text); }}
h2 {{ font-family: {font_heading}; font-size: 16px; font-weight: 600;
      margin: 34px 0 10px 0; padding-bottom: 6px;
      border-bottom: 1px solid {grey_light}; }}
h3 {{ font-family: {font_heading}; font-size: 13px; font-weight: 600;
      margin: 22px 0 8px 0; }}
p.sub {{ color: {grey_dark}; margin: 2px 0; font-size: 12px; }}
p.caption {{ color: {grey_dark}; font-size: 11.5px; font-style: italic;
             margin: 6px 0 20px 0; }}
.figure {{ margin: 18px 0 6px 0; overflow-x: auto; }}
table {{ border-collapse: collapse; width: 100%; margin: 10px 0 6px 0;
         font-size: 12px; }}
th {{ background: var(--tfc-blue); color: #fff; font-family: {font_heading};
      font-weight: 600; text-align: left; padding: 7px 9px; font-size: 11.5px; }}
td {{ padding: 6px 9px; border-bottom: 1px solid {grey_vlight}; }}
tr:nth-child(even) td {{ background: var(--tfc-offwhite); }}
td.num {{ text-align: right; font-variant-numeric: tabular-nums; }}
.note {{ background: var(--tfc-offwhite); border-left: 3px solid {orange};
         padding: 10px 14px; margin: 14px 0; font-size: 12px; }}
th {{ cursor: pointer; user-select: none; vertical-align: bottom;
  white-space: normal; overflow-wrap: break-word; line-height: 1.25;
  padding: 6px 7px;
  /* A fixed header height, so switching a tab that changes which columns are
     shown does not change how tall the header is. Without it a tab whose
     longest heading wraps to two lines makes the whole row jump. */
  height: 3.6em; }}
th:hover {{ background: {blue}; filter: brightness(1.15); }}
.sort-ind {{ font-size: 9px; white-space: nowrap; }}
td {{ padding: 5px 7px; }}
td.num {{ white-space: nowrap; }}
.unitswitch {{ display: flex; align-items: center; gap: 5px; margin: 10px 0 0 0;
  font-size: 11px; }}
.unitswitch .ulabel {{ font-family: {font_heading}; font-size: 10px;
  font-weight: 600; text-transform: uppercase; letter-spacing: 0.05em;
  color: {grey_dark}; margin-right: 3px; }}
.unitswitch button {{ font-family: {font_body}; font-size: 11.5px; cursor: pointer;
  border: 1px solid {grey_light}; background: #fff; color: var(--tfc-text);
  padding: 3px 10px; border-radius: 2px; }}
.unitswitch button.active {{ background: {blue}; color: #fff;
  border-color: {blue}; }}
@media print {{ .unitswitch {{ display: none; }} }}
.coltabs {{ display: flex; gap: 4px; margin: 14px 0 0 0; flex-wrap: wrap; }}
.coltabs button {{ font-family: {font_heading}; font-size: 11.5px;
  font-weight: 600; cursor: pointer; border: 1px solid {grey_light};
  background: {offwhite}; color: {grey_dark}; padding: 5px 13px;
  border-radius: 3px; }}
.coltabs button.active {{ background: {blue}; color: #fff; border-color: {blue}; }}
.coltabs button.tab-scaled.active {{ background: {orange}; color: #fff;
  border-color: {orange}; }}
.coltabs button.tab-surveyed.active {{ background: {grey_dark}; color: #fff;
  border-color: {grey_dark}; }}
th[data-unitcol] {{ background: {blue_dark}; }}
td.unitcol {{ background: {blue_tint} !important; }}
th.tab-scaled {{ background: {orange}; }}
th.tab-surveyed {{ background: {grey_dark}; }}
td.tab-scaled {{ background: {orange_tint} !important; }}
td.tab-surveyed {{ background: {grey_tint} !important; }}
.tab-hidden {{ display: none; }}
tr.tabrow.tab-hidden {{ display: none; }}
.bx-ctl {{ margin: 4px 0 2px 0; font-size: 11.5px; }}
.bx-ctl label {{ font-family: {font_heading}; font-size: 10px; font-weight: 600;
  text-transform: uppercase; letter-spacing: 0.05em; color: {grey_dark};
  display: inline-flex; align-items: center; gap: 7px; }}
.bx-ctl select {{ font-family: {font_body}; font-size: 11.5px; font-weight: 400;
  text-transform: none; letter-spacing: 0; color: var(--tfc-text);
  border: 1px solid {grey_light}; border-radius: 2px; padding: 3px 5px;
  background: #fff; }}
@media print {{ .bx-ctl {{ display: none; }} }}
.tbl-controls {{ display: flex; flex-wrap: wrap; align-items: flex-end; gap: 10px 14px;
  margin: 12px 0 4px 0; font-size: 11.5px; color: {grey_dark}; }}
.tbl-controls label {{ display: flex; flex-direction: column; gap: 3px;
  font-family: {font_heading}; font-size: 10px; font-weight: 600;
  text-transform: uppercase; letter-spacing: 0.05em; }}
.tbl-controls select, .tbl-controls input {{ font-family: {font_body};
  font-size: 11.5px; font-weight: 400; text-transform: none; letter-spacing: 0;
  color: var(--tfc-text); border: 1px solid {grey_light}; border-radius: 2px;
  padding: 3px 5px; background: #fff; max-width: 250px; }}
.tbl-count {{ margin-left: auto; font-size: 11px; font-style: italic; }}
.checkfilter {{ position: relative; }}
.checkfilter .cf-toggle {{ font-family: {font_heading}; font-size: 10px;
  font-weight: 600; text-transform: uppercase; letter-spacing: 0.05em;
  color: {grey_dark}; background: #fff; border: 1px solid {grey_light};
  border-radius: 2px; padding: 5px 9px; cursor: pointer; }}
.checkfilter .cf-count {{ font-weight: 400; text-transform: none;
  letter-spacing: 0; }}
.checkfilter .cf-menu {{ display: none; position: absolute; z-index: 20;
  top: 100%; left: 0; margin-top: 3px; background: #fff;
  border: 1px solid {grey_light}; border-radius: 3px; padding: 7px 9px;
  box-shadow: 0 2px 8px rgba(0,0,0,0.16); min-width: 230px; }}
.checkfilter.open .cf-menu {{ display: block; }}
.checkfilter .opt {{ display: flex; flex-direction: row; align-items: center;
  gap: 7px; font-family: {font_body}; font-size: 11.5px; font-weight: 400;
  text-transform: none; letter-spacing: 0; color: var(--tfc-text);
  padding: 2px 0; white-space: nowrap; cursor: pointer; }}
.checkfilter .opt input {{ flex: 0 0 auto; margin: 0; order: 0; }}
.checkfilter .opt span {{ order: 1; }}
.checkfilter .cf-opts {{ max-height: 210px; overflow-y: auto; }}
.checkfilter .cf-search {{ width: 100%; box-sizing: border-box; margin-bottom: 5px;
  font-family: {font_body}; font-size: 11.5px; padding: 3px 6px;
  border: 1px solid {grey_light}; border-radius: 2px; }}
.checkfilter .cf-actions {{ display: flex; gap: 6px; margin-bottom: 5px;
  padding-bottom: 5px; border-bottom: 1px solid {grey_vlight}; }}
.checkfilter .cf-actions button {{ font-family: {font_body}; font-size: 11px;
  cursor: pointer; border: 1px solid {grey_light}; background: {offwhite};
  border-radius: 2px; padding: 2px 7px; }}
@media print {{ .checkfilter {{ display: none; }} }}
@media print {{ .tbl-controls {{ display: none; }} th {{ cursor: default; }} }}
.methodnote {{ border: 1px solid {grey_light}; border-left: 3px solid {blue};
  background: #fff; padding: 14px 18px; margin: 18px 0 26px 0; font-size: 12px; }}
.methodnote h3 {{ margin: 0 0 8px 0; font-size: 13px; }}
.methodnote p {{ margin: 0 0 10px 0; }}
table.keytable {{ width: auto; margin: 10px 0 4px 0; }}
table.keytable td {{ border-bottom: 1px solid {grey_vlight}; padding: 5px 12px 5px 0;
  vertical-align: top; }}
table.keytable tr:nth-child(even) td {{ background: transparent; }}
td.keycell {{ white-space: nowrap; }}
.keyswatch {{ display: inline-block; width: 15px; height: 10px; border-radius: 2px;
  margin-right: 8px; border: 1px solid {grey_light}; vertical-align: baseline; }}
ul.sources {{ margin: 4px 0 0 0; padding-left: 18px; font-size: 11.5px;
  color: {grey_dark}; }}
ul.sources li {{ margin: 2px 0; }}
ol.cell-list {{ margin: 0; padding-left: 18px; }}
ol.cell-list li {{ margin: 1px 0; }}
details.fieldguide {{ margin: 6px 0 22px 0; font-size: 12px; }}
details.fieldguide summary {{ cursor: pointer; color: {blue};
  font-family: {font_heading}; font-size: 11.5px; font-weight: 600;
  padding: 4px 0; }}
details.fieldguide dl {{ display: grid; grid-template-columns: 220px 1fr;
  gap: 4px 16px; margin: 8px 0 4px 0; padding: 10px 12px;
  background: var(--tfc-offwhite); border-left: 3px solid {blue}; }}
details.fieldguide dt {{ font-weight: 600; }}
details.fieldguide dd {{ margin: 0; }}
.downloads {{ margin: 26px 0; }}
.downloads a {{ display: inline-block; background: var(--tfc-blue); color: #fff;
                text-decoration: none; padding: 9px 18px; border-radius: 3px;
                font-family: {font_heading}; font-size: 12px; font-weight: 600; }}
footer.report {{ margin-top: 44px; padding-top: 14px;
                 border-top: 1px solid {grey_light}; color: {grey_dark};
                 font-size: 11px; }}
footer.report dl {{ display: grid; grid-template-columns: 190px 1fr;
                    gap: 2px 14px; margin: 8px 0; }}
footer.report dt {{ font-weight: 600; }}
footer.report dd {{ margin: 0; word-break: break-all; }}
@media print {{ .downloads {{ display: none; }} body {{ font-size: 11px; }} }}
"""


# Machine column names carry their unit as a suffix. For the on-screen report
# those are expanded into readable headings so a reader never has to guess
# whether a speed is in km/h or m/s. The GeoPackage and the workbook keep the
# machine names, because those are what scripts and joins rely on.
_UNIT_SUFFIXES = [
    ("_kph", " (km/h)"),
    ("_km", " (km)"),
    ("_min", " (minutes)"),
    ("_minutes", " (minutes)"),
    ("_secs", " (seconds)"),
    ("_sec", " (seconds)"),
    ("_s", " (seconds)"),
    ("_m", " (m)"),
    ("_pct", " (%)"),
]


# Column names whose readable form is not a simple sentence-casing. Without
# these, "cov_headway" renders as "Cov headway" and "n_headways" as
# "N headways", which read as typos in a client deliverable.
_COLUMN_OVERRIDES = {
    "cov_headway": "Coefficient of variation",
    "sd_headway_min": "Standard deviation (minutes)",
    "n_headways": "Observed headways",
    "n_samples": "Samples",
    "o_id": "From stop",
    "d_id": "To stop",
    "direction_id": "Direction",
    "interval_id": "Interval",
    "vehicles_per_hour": "Vehicles per hour",
    "route_speed_kph": "Route speed (km/h)",
    # "Slowest speed" left it ambiguous whether the figure described the route
    # or one segment of it. It is the slowest of the route's segment speeds.
    "slowest_speed_kph": "Slowest segment speed (km/h)",
    "fastest_speed_kph": "Fastest segment speed (km/h)",
}


def prettify_column(name: str) -> str:
    """Turn a machine column name into a readable, unit-bearing heading."""
    if str(name) in _COLUMN_OVERRIDES:
        return _COLUMN_OVERRIDES[str(name)]
    text = str(name)
    unit = ""
    for suffix, label in _UNIT_SUFFIXES:
        if text.endswith(suffix):
            text = text[: -len(suffix)]
            unit = label
            break
    text = text.replace("_", " ").strip()
    if text:
        text = text[0].upper() + text[1:]
    return f"{text}{unit}"


def _tab_heading(column, column_tabs) -> str:
    """Heading for a paired column, carrying which of the pair it is."""
    overrides = column_tabs.get("headings", {})
    if column in overrides:
        return overrides[column]
    return prettify_column(column)


def _attr(text) -> str:
    """Escape a value for use inside an HTML attribute."""
    return (str(text).replace("&", "&amp;").replace('"', "&quot;")
            .replace("<", "&lt;").replace(">", "&gt;"))


def _is_filterable(series, max_options: int = 60) -> bool:
    """Whether a column should get a dropdown filter.

    Text columns qualify when they have more than one distinct value but few
    enough that a dropdown beats typing — route names do.

    Continuous numeric columns never qualify. A menu of thirty distinct speeds
    is not a filter, it is noise; those columns are served by sorting and by the
    free-text search instead. Numeric columns are only offered when they are
    plainly categorical: whole numbers with a handful of distinct values, such
    as a direction flag.
    """
    import pandas as _pd

    try:
        values = series.dropna()
        distinct = values.nunique()
    except Exception:
        return False

    if distinct <= 1:
        return False

    if _pd.api.types.is_numeric_dtype(series):
        if distinct > 12:
            return False
        try:
            return bool((values.astype(float) % 1 == 0).all())
        except Exception:
            return False

    return distinct <= max_options


def _table_html(df: pd.DataFrame, max_rows: int = 600,
                table_id: str = "t", column_tabs: Optional[dict] = None) -> str:
    """Render a DataFrame as a sortable, filterable table.

    Sorting and filtering are done in the browser on the rows already present,
    with no library: click a header to sort by it, click again to reverse. Each
    cell carries a `data-v` attribute holding a sort key — the raw number for
    numeric columns, lower-cased text otherwise — so sorting never depends on
    parsing the formatted display value back out.

    Low-cardinality columns get a dropdown filter, and a free-text box searches
    every column at once. A row count updates as filters are applied, so it is
    always clear how much of the table is being shown.
    """
    if df is None or df.empty:
        return '<p class="sub">No rows.</p>'

    display = df.drop(columns=[c for c in ("geometry", "geom") if c in df.columns])
    cap = (column_tabs or {}).get("max_rows", max_rows)
    truncated = len(display) > cap
    shown = display.head(cap)

    # Paired columns: the same measure surveyed and scaled. Only one of each
    # pair is shown at a time, chosen by the tab above the table, and each is
    # tinted so a reader can never mistake which they are looking at.
    # A tab can switch columns, rows, or both. Column switching shows the same
    # rows measured two ways; row switching shows two levels of aggregation of
    # the same measures. The second needs a marker column in the data, named by
    # "rowfilter", whose values say which tab each row belongs to.
    rowfilter = (column_tabs or {}).get("rowfilter")
    row_tab_col = None
    if rowfilter and rowfilter.get("column") in shown.columns:
        row_tab_col = list(shown.columns).index(rowfilter["column"])

    tab_of = {}
    if column_tabs:
        for tab_key, columns in column_tabs.get("columns", {}).items():
            for column in columns:
                if column in shown.columns:
                    tab_of.setdefault(
                        list(shown.columns).index(column), set()).add(tab_key)
    default_tab = (column_tabs or {}).get("default")

    list_columns = set((column_tabs or {}).get("list_columns", []))

    # Unit switch. Columns holding a duration are written once in minutes and
    # once in seconds and the control shows one at a time, rather than carrying
    # both as separate columns and doubling the width of the table.
    units = (column_tabs or {}).get("units")

    unit_cols = set()
    if units:
        for column in units.get("columns", []):
            if column in shown.columns:
                unit_cols.add(list(shown.columns).index(column))

    def th_class(i):
        tabs = tab_of.get(i)
        if not tabs:
            return ""
        hidden = "" if default_tab in tabs else " tab-hidden"
        classes = " ".join(f"tab-{t}" for t in sorted(tabs))
        return f' class="tabcol {classes}{hidden}" data-tab="{"|".join(sorted(tabs))}"'

    # The tab-driving column is normally plumbing and hidden. Where a report
    # says it is informative at one level — a time-of-day row is far more
    # readable with its interval named — it is shown instead, and the rows of
    # the other levels simply repeat their level's label.
    show_tab_column = (column_tabs or {}).get("show_tab_column_on")
    hidden_cols = (set() if show_tab_column
                   else ({row_tab_col} if row_tab_col is not None else set()))

    def col_style(i):
        return ' style="display:none"' if i in hidden_cols else ""

    def th_text(i, c):
        label = (prettify_column(c) if not column_tabs
                 else _tab_heading(c, column_tabs))
        if i not in unit_cols:
            return label, ""
        base = label.replace(" (minutes)", "").replace(" (seconds)", "")
        min_head, sec_head = f"{base} (minutes)", f"{base} (seconds)"
        default = (units.get("default") if units else "minutes")
        shown_head = sec_head if default == "seconds" else min_head
        attrs = (f' data-unit-head="1" data-head-min="{_attr(min_head)}" '
                 f'data-head-sec="{_attr(sec_head)}"')
        return shown_head, attrs

    head_cells = []
    for i, c in enumerate(shown.columns):
        label, attrs = th_text(i, c)
        if i in unit_cols:
            attrs += ' data-unitcol="1"'
        head_cells.append(
            f'<th{th_class(i)}{col_style(i)}{attrs} data-col="{i}" '
            f'title="Click to sort">{label}<span class="sort-ind"></span></th>'
        )
    head = "".join(head_cells)

    body_rows = []
    for _, row in shown.iterrows():
        cells = []
        for ci, column in enumerate(shown.columns):
            value = row[column]
            tabs = tab_of.get(ci)
            extra = ""
            if tabs:
                hidden = "" if default_tab in tabs else " tab-hidden"
                extra = (" tabcol "
                         + " ".join(f"tab-{t}" for t in sorted(tabs)) + hidden)
            style = col_style(ci)
            if ci in unit_cols:
                extra += " unitcol"
            if isinstance(value, (int, float)) and not isinstance(value, bool):
                if value != value:      # NaN
                    cells.append(
                        f'<td class="num{extra}"{style} data-v="">—</td>')
                    continue
                decimals = 0 if float(value).is_integer() else 2
                if ci in unit_cols:
                    seconds = float(value) * 60.0
                    default = (units.get("default") if units else "minutes")
                    display = (brand.fmt_number(seconds, 0)
                               if default == "seconds"
                               else brand.fmt_number(value, decimals))
                    raw = seconds if default == "seconds" else float(value)
                    cells.append(
                        f'<td class="num{extra}"{style} data-v="{raw}" '
                        f'data-unit-min="{brand.fmt_number(value, decimals)}" '
                        f'data-unit-sec="{brand.fmt_number(seconds, 0)}" '
                        f'data-raw-min="{float(value)}" '
                        f'data-raw-sec="{seconds}">{display}</td>'
                    )
                else:
                    cells.append(
                        f'<td class="num{extra}"{style} data-v="{float(value)}">'
                        f'{brand.fmt_number(value, decimals)}</td>'
                    )
            else:
                text = "—" if value is None else str(value)
                cls = f' class="{extra.strip()}"' if extra else ""
                if column in list_columns and "," in text:
                    # A long comma string is unreadable in a cell; numbering it
                    # also tells the reader how many there are without counting.
                    items = "".join(
                        f"<li>{item.strip()}</li>" for item in text.split(",")
                        if item.strip())
                    cells.append(
                        f'<td{cls}{style} data-v="{_attr(text.lower())}">'
                        f'<ol class="cell-list">{items}</ol></td>')
                else:
                    cells.append(
                        f'<td{cls}{style} data-v="{_attr(text.lower())}">{text}</td>')
        row_attr = ""
        if row_tab_col is not None:
            value = str(row.iloc[row_tab_col])
            labels = (column_tabs or {}).get("labels", {})
            owner = next((k for k in labels if rowfilter.get(k) == value), None)
            if owner is None:
                # Rows that match no named value belong to the remaining tab.
                # A row-switching column usually holds one fixed label for the
                # summary level and many different values for the detail level,
                # so the detail tab is defined by exclusion rather than by
                # listing every interval name.
                named = {k for k in labels if k in rowfilter}
                rest = [k for k in labels if k not in named]
                owner = rest[0] if len(rest) == 1 else None
            if owner:
                hidden = "" if owner == default_tab else " tab-hidden"
                row_attr = f' class="tabrow tab-{owner}{hidden}" data-tab="{owner}"'
        body_rows.append(f"<tr{row_attr}>" + "".join(cells) + "</tr>")

    # Filter controls. Capped at a few dropdowns: a control strip with a dozen
    # selectors is harder to use than the table it is filtering, and the free
    # text box below already covers every column.
    # Columns the report explicitly wants filters on come first, so a cap of
    # three never spends a slot on an incidental column.
    priority = (column_tabs or {}).get("filter_priority", [])
    order = ([list(shown.columns).index(c) for c in priority
              if c in shown.columns]
             + [i for i in range(len(shown.columns))
                if shown.columns[i] not in priority])

    split_columns = set((column_tabs or {}).get("split_columns", []))
    max_filters = int((column_tabs or {}).get("max_filters", 3))
    forced = set((column_tabs or {}).get("force_filters", []))
    always_search = set((column_tabs or {}).get("search_filters", []))

    controls = []
    offered = 0
    for i in order:
        column = shown.columns[i]
        is_split = column in split_columns
        if offered >= max_filters:
            continue
        if (not is_split and column not in forced
                and not _is_filterable(shown[column])):
            continue
        offered += 1
        if is_split:
            # One option per distinct item across every cell's list.
            values = set()
            for cell in shown[column].dropna():
                for item in str(cell).split(","):
                    item = item.strip()
                    if item:
                        values.add(item)
        else:
            values = {str(v) for v in shown[column].dropna()}
        if not values:
            continue
        if i == row_tab_col:
            # This column also drives the tabs. Its checklist offers only the
            # detail values, never the summary label — the tab already chooses
            # between the two levels, and listing the summary label here would
            # let the two controls contradict each other.
            values -= {str(v) for v in (rowfilter or {}).values()}
            if not values:
                continue
        order_hint = (column_tabs or {}).get("option_order", {}).get(column)
        if order_hint:
            # Categories with a meaningful ranking are listed in that order, not
            # alphabetically: a class list reading "feeder, hybrid, independent,
            # trunk" tells the reader nothing about the hierarchy.
            options = ([v for v in order_hint if v in values]
                       + sorted(v for v in values if v not in order_hint))
        else:
            def sort_key(v):
                try:
                    return (0, float(v), "")
                except ValueError:
                    return (1, 0.0, v)
            options = sorted(values, key=sort_key)
        opts = "".join(f'<option value="{_attr(o)}">{o}</option>' for o in options)
        # A checklist rather than a single-choice dropdown, so several values
        # can be shown at once — a reader comparing two peaks should not have to
        # choose between one of them and everything.
        boxes = "".join(
            f'<label class="opt"><input type="checkbox" value="{_attr(o)}" '
            f'checked/><span>{o}</span></label>'
            for o in options
        )
        # A search box inside the checklist, shown once the list is long enough
        # that scanning it by eye is slower than typing, or wherever the report
        # asks for one so the control looks the same between projects.
        search_html = ""
        if len(options) > 4 or column in always_search:
            search_html = ('<input type="search" class="cf-search" '
                           'placeholder="Search"/>')
        controls.append(
            f'<div class="checkfilter" data-col="{i}"'
            f'{" data-split=\"1\"" if is_split else ""}>'
            f'<button type="button" class="cf-toggle">'
            f'{_tab_heading(column, column_tabs) if column_tabs else prettify_column(column)}'
            f'<span class="cf-count"></span></button>'
            f'<div class="cf-menu">{search_html}'
            f'<div class="cf-actions"><button type="button" data-all="1">'
            f'Select all</button><button type="button" data-none="1">Clear'
            f'</button></div><div class="cf-opts">{boxes}</div></div></div>'
        )

    # No separate name search: the name column's own checklist now carries a
    # search box, so a second control over the same column would be redundant
    # and the two could disagree.

    controls.append(
        f'<label>Search<input type="search" data-search="1" '
        f'placeholder="any column"/></label>'
    )
    unit_html = ""
    if units:
        buttons = "".join(
            f'<button type="button" class="unitbtn{" active" if k == units.get("default") else ""}" '
            f'data-unit="{k}">{_attr(v)}</button>'
            for k, v in units.get("labels", {}).items()
        )
        unit_html = (f'<div class="unitswitch" id="{table_id}-units">'
                     f'<span class="ulabel">Show durations in</span>{buttons}</div>')

    tabs_html = ""
    if column_tabs:
        buttons = "".join(
            f'<button class="tabbtn tab-{k}{" active" if k == default_tab else ""}" '
            f'data-tab="{k}">{_attr(v)}</button>'
            for k, v in column_tabs.get("labels", {}).items()
        )
        tabs_html = (f'<div class="coltabs" id="{table_id}-tabs">{buttons}</div>')

    controls_html = (tabs_html + unit_html
                     + f'<div class="tbl-controls" id="{table_id}-ctl">'
                     + "".join(controls)
                     + f'<span class="tbl-count" id="{table_id}-count"></span></div>')

    note = ""
    if truncated:
        note = (f'<p class="sub">Showing the first {cap:,} of '
                f'{len(display):,} rows. The complete table is in the '
                f'GeoPackage and the workbook.</p>')

    row_tab_col_js = "null" if row_tab_col is None else str(row_tab_col)
    detail_tab = None
    if rowfilter:
        labels = (column_tabs or {}).get("labels", {})
        rest = [k for k in labels if k not in rowfilter]
        detail_tab = rest[0] if len(rest) == 1 else None
    row_tab_detail_js = "null" if detail_tab is None else f'"{detail_tab}"'

    script = f"""<script>(function(){{
  var tbl=document.getElementById('{table_id}');
  if(!tbl) return;
  var tb=tbl.tBodies[0], ctl=document.getElementById('{table_id}-ctl');
  var count=document.getElementById('{table_id}-count');
  var rows=Array.prototype.slice.call(tb.rows);
  var dir={{}};

  function val(r,i){{ var c=r.cells[i]; return c?c.getAttribute('data-v'):''; }}

  function sortBy(i){{
    dir[i] = dir[i]==='asc' ? 'desc' : 'asc';
    var sign = dir[i]==='asc' ? 1 : -1;
    // Numeric when every populated cell parses as a number; blanks always sort
    // last so missing data never masquerades as a low value.
    var numeric = rows.every(function(r){{
      var v=val(r,i); return v==='' || !isNaN(parseFloat(v)); }});
    rows.sort(function(a,b){{
      var x=val(a,i), y=val(b,i);
      if(x==='' && y==='') return 0;
      if(x==='') return 1;
      if(y==='') return -1;
      if(numeric) return sign*(parseFloat(x)-parseFloat(y));
      return sign*x.localeCompare(y);
    }});
    rows.forEach(function(r){{ tb.appendChild(r); }});
    Array.prototype.forEach.call(tbl.tHead.rows[0].cells,function(th,j){{
      var ind=th.querySelector('.sort-ind');
      if(ind) ind.textContent = (j===i) ? (dir[i]==='asc'?' \u25b2':' \u25bc') : '';
    }});
  }}

  Array.prototype.forEach.call(tbl.tHead.rows[0].cells,function(th){{
    th.addEventListener('click',function(){{
      sortBy(parseInt(th.getAttribute('data-col'),10)); }});
  }});

  var checks=ctl.querySelectorAll('.checkfilter[data-col]');
  var tabBar=document.getElementById('{table_id}-tabs');
  var ROWTABCOL={row_tab_col_js};
  var ROWTABDETAIL={row_tab_detail_js};

  function applyFilters(){{
    var sels=ctl.querySelectorAll('select[data-col]');
    var box=ctl.querySelector('input[data-search]');

    var q=(box&&box.value||'').toLowerCase().trim();

    var visible=0;
    rows.forEach(function(r){{
      var ok=true;
      Array.prototype.forEach.call(checks,function(cf){{
        if(!ok) return;
        var boxes=cf.querySelectorAll('input[type=checkbox]');
        var wanted=[];
        Array.prototype.forEach.call(boxes,function(b){{
          if(b.checked) wanted.push(b.value); }});
        // Every box ticked is the same as no filter, so nothing is excluded.
        if(wanted.length===boxes.length) return;
        var c=r.cells[parseInt(cf.getAttribute('data-col'),10)];
        if(!c){{ ok=false; return; }}
        if(cf.hasAttribute('data-split')){{
          // The cell holds a list, so it matches when any of its items is
          // ticked rather than when the whole string matches.
          var items=c.textContent.split(',').map(function(t){{
            return t.trim(); }}).filter(Boolean);
          var hit=items.some(function(it){{ return wanted.indexOf(it)!==-1; }});
          if(!hit) ok=false;
        }} else if(wanted.indexOf(c.textContent.trim())===-1) ok=false;
      }});
      Array.prototype.forEach.call(sels,function(sel){{
        if(!ok||!sel.value) return;
        var c=r.cells[parseInt(sel.getAttribute('data-col'),10)];
        if(!c||c.textContent.trim()!==sel.value) ok=false;
      }});
      if(ok&&q) ok = r.textContent.toLowerCase().indexOf(q)!==-1;
      // A row switched off by the tab stays off whatever the filters say.
      if(r.classList.contains('tabrow')&&r.classList.contains('tab-hidden')) ok=false;
      r.style.display = ok?'':'none';
      if(ok) visible++;
    }});
    // Rows switched off by the tab are not part of the total either, otherwise
    // a route-level view reports "15 of 45 rows" when 15 is all there is.
    var inTab=rows.filter(function(r){{
      return !(r.classList.contains('tabrow')
               && r.classList.contains('tab-hidden')); }}).length;
    count.textContent = visible===inTab
      ? inTab+' rows'
      : visible+' of '+inTab+' rows';
  }}
  ctl.addEventListener('change',function(){{ syncCounts(); applyFilters(); }});
  ctl.addEventListener('input',applyFilters);

  function syncCounts(){{
    Array.prototype.forEach.call(checks,function(cf){{
      var boxes=cf.querySelectorAll('input[type=checkbox]');
      var n=0;
      Array.prototype.forEach.call(boxes,function(b){{ if(b.checked) n++; }});
      var lbl=cf.querySelector('.cf-count');
      lbl.textContent = (n===boxes.length) ? ' (all)' : ' ('+n+')';
    }});
  }}
  Array.prototype.forEach.call(checks,function(cf){{
    cf.querySelector('.cf-toggle').addEventListener('click',function(e){{
      e.stopPropagation();
      var open=cf.classList.contains('open');
      Array.prototype.forEach.call(checks,function(o){{ o.classList.remove('open'); }});
      cf.classList.toggle('open',!open);
    }});
    var cfSearch=cf.querySelector('.cf-search');
    if(cfSearch){{
      cfSearch.addEventListener('click',function(e){{ e.stopPropagation(); }});
      cfSearch.addEventListener('input',function(){{
        var q=cfSearch.value.toLowerCase();
        cf.querySelectorAll('.opt').forEach(function(o){{
          o.style.display = o.textContent.toLowerCase().indexOf(q)===-1
            ? 'none' : 'flex';
        }});
      }});
    }}
    cf.querySelectorAll('.cf-actions button').forEach(function(b){{
      b.addEventListener('click',function(e){{
        e.stopPropagation();
        var want=b.hasAttribute('data-all');
        cf.querySelectorAll('.opt').forEach(function(o){{
          if(o.style.display==='none') return;
          var x=o.querySelector('input[type=checkbox]');
          if(x) x.checked=want;
        }});
        function syncTabControls(){{
    if(ROWTABCOL===null) return;
    var active=tabBar && tabBar.querySelector('button.active');
    var want=active?active.getAttribute('data-tab'):null;
    Array.prototype.forEach.call(checks,function(cf){{
      if(parseInt(cf.getAttribute('data-col'),10)===ROWTABCOL){{
        cf.style.display=(want===ROWTABDETAIL)?'':'none';
      }}
    }});
  }}

  syncCounts(); applyFilters();
      }});
    }});
  }});
  document.addEventListener('click',function(){{
    Array.prototype.forEach.call(checks,function(o){{ o.classList.remove('open'); }});
  }});
  function syncTabControls(){{
    if(ROWTABCOL===null) return;
    var active=tabBar && tabBar.querySelector('button.active');
    var want=active?active.getAttribute('data-tab'):null;
    Array.prototype.forEach.call(checks,function(cf){{
      if(parseInt(cf.getAttribute('data-col'),10)===ROWTABCOL){{
        cf.style.display=(want===ROWTABDETAIL)?'':'none';
      }}
    }});
  }}

  syncCounts();

  // Declared before syncTabControls uses it.
  if(tabBar){{
    tabBar.addEventListener('click',function(e){{
      var b=e.target.closest('button[data-tab]');
      if(!b) return;
      var want=b.getAttribute('data-tab');
      tabBar.querySelectorAll('button').forEach(function(o){{
        o.classList.toggle('active', o.getAttribute('data-tab')===want); }});
      tbl.querySelectorAll('.tabcol').forEach(function(c){{
        // A column may belong to several tabs, so membership is tested by
        // class rather than by a single data-tab value.
        c.classList.toggle('tab-hidden', !c.classList.contains('tab-'+want));
      }});
      tbl.querySelectorAll('.tabrow').forEach(function(r){{
        r.classList.toggle('tab-hidden', r.getAttribute('data-tab')!==want);
      }});
      // The tab column's own checklist is meaningless on the summary level,
      // where every row carries the same value, so it is hidden there.
      syncTabControls();
      applyFilters();
    }});
  }}
  var unitBar=document.getElementById('{table_id}-units');
  if(unitBar){{
    unitBar.addEventListener('click',function(e){{
      var b=e.target.closest('button[data-unit]');
      if(!b) return;
      var want=b.getAttribute('data-unit');
      unitBar.querySelectorAll('button').forEach(function(o){{
        o.classList.toggle('active', o.getAttribute('data-unit')===want); }});
      tbl.querySelectorAll('[data-unit-min]').forEach(function(c){{
        var v = want==='seconds' ? c.getAttribute('data-unit-sec')
                                 : c.getAttribute('data-unit-min');
        c.textContent = v;
        // Keep the sort key in step with what is displayed.
        c.setAttribute('data-v', c.getAttribute(
          want==='seconds' ? 'data-raw-sec' : 'data-raw-min'));
      }});
      tbl.querySelectorAll('th[data-unit-head]').forEach(function(h){{
        var ind=h.querySelector('.sort-ind');
        h.textContent = h.getAttribute(
          want==='seconds' ? 'data-head-sec' : 'data-head-min');
        if(ind) h.appendChild(ind);
      }});
    }});
  }}

  syncTabControls();
  applyFilters();
}})();</script>"""

    return (controls_html
            + f'<table id="{table_id}" class="sortable"><thead><tr>{head}</tr>'
            + "</thead><tbody>" + "".join(body_rows) + "</tbody></table>"
            + note + script)


def write_html(result, path: str, xlsx_path: Optional[str] = None,
               embed_xlsx: bool = True, feedback=None) -> Optional[str]:
    """Write a single self-contained HTML report in TfC house style.

    When `embed_xlsx` is on and a workbook exists, it is embedded as a base64
    data URI behind a download button, so the one HTML file carries the data
    with it. Base64 inflates the payload by about a third; above roughly 12 MB
    we skip embedding and link relatively instead, because very large data URIs
    make browsers unresponsive.
    """
    has_map = any(getattr(c, "kind", "") in ("map", "maptabs")
                  for c in result.charts)

    css = _CSS.format(
        blue=brand.TFC_BLUE, text=brand.TEXT_COLOUR, offwhite=brand.OFF_WHITE,
        font_body=brand.FONT_BODY, font_heading=brand.FONT_HEADING,
        grey_light=brand.GREY_LIGHT, grey_vlight=brand.GREY_VERY_LIGHT,
        grey_dark=brand.GREY_DARK, orange=brand.ORANGE_PRIMARY,
        orange_tint="#FDF0E6", grey_tint="#F0F0EF",
        blue_dark=brand.BLUE_DARK, blue_tint="#EAF0FA",
    )

    parts: List[str] = [
        "<!DOCTYPE html><html lang='en'><head><meta charset='utf-8'>",
        "<meta name='viewport' content='width=device-width, initial-scale=1'>",
        f"<title>{result.title} — Transport for Cairo</title>",
        # MapLibre assets are only pulled in when the result actually has a
        # map, so a chart-only report stays fully self-contained.
        (map_head() if has_map else ""),
        f"<style>{css}{(map_css() + tabs_css()) if has_map else ''}</style>",
        "</head><body><div class='wrap'>",
        "<header class='report'><div class='mark'>Transport for Cairo</div>",
        f"<h1>{result.title}</h1>",
        f"<p class='sub'>{result.metadata.get('source', '')}</p>",
        f"<p class='sub'>Generated {result.metadata.get('run_at', '')}</p>",
        "</header>",
    ]

    # Confidence statement up front — the reader should know what they are
    # looking at before they look at it.
    parts.append(f"<div class='note'><strong>Data confidence.</strong> "
                 f"{result.quality.statement()}")
    method_sentence = describe_methods(result.quality.method_counts)
    if method_sentence:
        parts.append(f" {method_sentence}")
    parts.append("</div>")

    for warning in result.quality.warnings:
        parts.append(f"<div class='note'><strong>Note.</strong> {warning}</div>")

    # How to read the report: the classification, its thresholds and its
    # justification, placed before the first figure so the colours mean
    # something the moment they are seen.
    note = result.method_note or {}
    if note:
        parts.append("<div class='methodnote'>")
        if note.get("title"):
            parts.append(f"<h3>{note['title']}</h3>")
        if note.get("body"):
            parts.append(f"<p>{note['body']}</p>")
        if note.get("rows"):
            parts.append("<table class='keytable'><tbody>")
            for row in note["rows"]:
                swatch = (f"<span class='keyswatch' style=\"background:"
                          f"{row.get('colour', brand.GREY_LIGHT)}\"></span>")
                parts.append(
                    f"<tr><td class='keycell'>{swatch}<strong>"
                    f"{row.get('label', '')}</strong></td>"
                    f"<td>{row.get('detail', '')}</td></tr>"
                )
            parts.append("</tbody></table>")
        if note.get("sources"):
            items = "".join(f"<li>{src}</li>" for src in note["sources"])
            parts.append(f"<p class='sub'><strong>Sources</strong></p>"
                         f"<ul class='sources'>{items}</ul>")
        parts.append("</div>")

    # Narrative notes written by the engine.
    if result.notes:
        parts.append("<h2>Summary</h2>")
        for note in result.notes:
            parts.append(f"<p>{note}</p>")

    # Charts.
    if result.charts:
        parts.append("<h2>Figures</h2>")
        for index, spec in enumerate(result.charts, start=1):
            if getattr(spec, "kind", "") == "box" and hasattr(spec, "to_html"):
                # Box plots carry one view per time interval, so they render as
                # HTML with a selector rather than as a single static SVG.
                body = spec.to_html()
                if not body:
                    continue
                parts.append(body)
            elif getattr(spec, "kind", "") in ("maptabs", "charttabs"):
                body = spec.to_html()
                if not body:
                    continue
                parts.append(body)
            elif getattr(spec, "kind", "") in ("map", "maptabs"):
                # Maps render as an interactive MapLibre canvas, which carries
                # its own title, legend and basemap switcher.
                body = spec.to_html()
                if not body:
                    continue
                parts.append(body)
            else:
                svg = spec.to_svg()
                if not svg:
                    continue
                parts.append(f"<div class='figure'>{svg}</div>")
            caption = getattr(spec, "caption", "")
            # A tabbed group carries its title inside each tab, so the figure
            # caption names the group rather than repeating one tab's title.
            title = getattr(spec, "title", None)
            if title is None and getattr(spec, "kind", "") in ("maptabs", "charttabs"):
                live = [t["label"] for t in spec.tabs if t.get("figure")]
                title = " / ".join(live)
            parts.append(
                f"<p class='caption'>Figure {index} {title}. "
                f"{caption} Source: calculations by TfC.</p>"
            )

    # Tables.
    if result.tables:
        parts.append("<h2>Tables</h2>")
        for name, df in result.tables.items():
            if df is None or df.empty:
                continue
            heading = name.replace("_", " ")
            heading = heading[0].upper() + heading[1:]
            parts.append(f"<h3>{heading}</h3>")

            docs = result.table_docs.get(name, {})
            if docs.get("_intro"):
                parts.append(f"<p>{docs['_intro']}</p>")

            parts.append(_table_html(
                df, table_id=f"{result.id}-{name}",
                column_tabs=result.table_docs.get(name, {}).get("_tabs")))

            # Field guide, collapsed by default so it explains without
            # crowding out the numbers.
            field_rows = [
                (column, docs[column]) for column in df.columns if column in docs
            ]
            if field_rows:
                items = "".join(
                    f"<dt>{prettify_column(c)}</dt><dd>{text}</dd>"
                    for c, text in field_rows
                )
                parts.append(
                    f"<details class='fieldguide'><summary>What each field means"
                    f"</summary><dl>{items}</dl></details>"
                )

    # Embedded workbook.
    if xlsx_path and embed_xlsx and os.path.exists(xlsx_path):
        size = os.path.getsize(xlsx_path)
        if size < 12 * 1024 * 1024:
            with open(xlsx_path, "rb") as handle:
                payload = base64.b64encode(handle.read()).decode("ascii")
            mime = ("data:application/vnd.openxmlformats-officedocument"
                    ".spreadsheetml.sheet;base64,")
            parts.append(
                f"<div class='downloads'><a download='{os.path.basename(xlsx_path)}' "
                f"href='{mime}{payload}'>Download the data as a spreadsheet</a></div>"
            )
        else:
            parts.append(
                f"<div class='downloads'><a download "
                f"href='{os.path.basename(xlsx_path)}'>Download the data as a "
                f"spreadsheet</a></div>"
                f"<p class='sub'>The workbook is too large to embed, so it sits "
                f"beside this file in the same folder.</p>"
            )

    # Provenance footer.
    parts.append("<footer class='report'><strong>Provenance</strong><dl>")
    for _, row in result.metadata_frame().iterrows():
        parts.append(f"<dt>{row['item']}</dt><dd>{row['value']}</dd>")
    parts.append("</dl></footer></div></body></html>")

    with open(path, "w", encoding="utf-8") as handle:
        handle.write("".join(parts))

    if feedback is not None:
        try:
            feedback.pushInfo(f"Wrote report {path}")
        except Exception as exc:
            _LOG.debug("Could not write to the QGIS feedback: %s", exc)
    return path


# ---------------------------------------------------------------------------
# Dispatcher
# ---------------------------------------------------------------------------

def write_result(result, output_folder: str,
                 formats: Iterable[str] = ("gpkg", "xlsx", "html"),
                 embed_xlsx: bool = True, feedback=None) -> Dict[str, str]:
    """Render one AnalysisResult in the requested formats.

    Returns a mapping of format -> written path, which the algorithm hands back
    to QGIS Processing as its outputs.

    A failure in one renderer is reported and skipped rather than aborting the
    run, so a locked Excel file cannot cost the user their GeoPackage.
    """
    os.makedirs(output_folder, exist_ok=True)
    formats = [f.lower() for f in formats]
    written: Dict[str, str] = {}

    if result.is_empty():
        if feedback is not None:
            try:
                feedback.reportError(
                    f"{result.title}: the analysis produced no rows, so no files "
                    f"were written. Check that the source contains the required "
                    f"tables and that at least one interval is active."
                )
            except Exception as exc:
                _LOG.debug("Could not write to the QGIS feedback: %s", exc)
        return written

    stem = result.id

    if "gpkg" in formats:
        gpkg_path = os.path.join(output_folder, f"{stem}.gpkg")
        try:
            if os.path.exists(gpkg_path):
                os.remove(gpkg_path)   # a stale file would keep old layers
            written["gpkg"] = write_gpkg(result, gpkg_path, feedback)
        except Exception as exc:
            if feedback is not None:
                feedback.reportError(f"Could not write the GeoPackage: {exc}")

    xlsx_path = None
    if "xlsx" in formats:
        xlsx_path = os.path.join(output_folder, f"{stem}.xlsx")
        try:
            written["xlsx"] = write_xlsx(result, xlsx_path, feedback)
        except Exception as exc:
            xlsx_path = None
            if feedback is not None:
                feedback.reportError(f"Could not write the workbook: {exc}")

    if "html" in formats:
        html_path = os.path.join(output_folder, f"{stem}.html")
        try:
            written["html"] = write_html(result, html_path, xlsx_path,
                                         embed_xlsx, feedback)
        except Exception as exc:
            if feedback is not None:
                feedback.reportError(f"Could not write the report: {exc}")

    return written
