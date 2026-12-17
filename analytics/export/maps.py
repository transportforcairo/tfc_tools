"""tfc_tools.analytics.export.maps

Interactive maps for the HTML report.

Approach
--------
The map is a MapLibre GL canvas over a CartoDB basemap, with the analysis layer
carried inline in the file as GeoJSON. This matches the pattern already proven
in the LOOM QGIS plugin's webmap export, so the two products behave the same way
for a reader.

Using a real mapping library brings three things a hand-rolled SVG cannot:

* a **basemap**, so the reader can see which roads the network follows,
* a **scale bar that tracks the zoom level**, because MapLibre recomputes it on
  every move rather than it being drawn once at the fitted extent,
* proper zoom, pan and pointer behaviour without us writing it.

Offline fallback
----------------
MapLibre and the basemap style come from a CDN, so a reader with no internet
would otherwise get an empty box. Every map therefore also carries a **static
inline SVG** of the same layer, rendered at build time. If the library fails to
load, the SVG is shown instead and a short note explains why. The fallback
deliberately has no pan or zoom: it is a fixed-extent figure, so its drawn scale
bar stays truthful. The same fallback is what prints.

Classification
--------------
Values are classified into discrete classes (quantiles by default) rather than
shaded continuously. Five classes with stated breaks read far better on paper
and make the legend meaningful.
"""

from __future__ import annotations

import logging

import json
import math
from dataclasses import dataclass, field
from typing import Dict, List, Optional, Sequence

from . import brand

_LOG = logging.getLogger(__name__)

# Web Mercator radius, used only by the static SVG fallback.
_R = 6378137.0

# Basemap styles offered by the switcher. Light leads because TfC reports are
# printed on white and a light basemap keeps the network legible in ink.
BASEMAP_STYLES = {
    "light": "https://basemaps.cartocdn.com/gl/positron-gl-style/style.json",
    "streets": "https://basemaps.cartocdn.com/gl/voyager-gl-style/style.json",
    "dark": "https://basemaps.cartocdn.com/gl/dark-matter-gl-style/style.json",
}

# Heat surface colours: the shared performance scale, low activity through to
# high. PERFORMANCE_RAMP runs worst to best (red to green), so it is reversed
# here — a reader who has learned the scale on the speed and regularity maps
# reads density the same way, green through amber to red.
HEATMAP_RAMP = list(reversed(brand.PERFORMANCE_RAMP))

MAPLIBRE_JS = "https://unpkg.com/maplibre-gl@3.6.2/dist/maplibre-gl.js"
MAPLIBRE_CSS = "https://unpkg.com/maplibre-gl@3.6.2/dist/maplibre-gl.css"


def _project(lon: float, lat: float):
    """Longitude and latitude in degrees to Web Mercator metres (SVG fallback)."""
    lat = max(min(lat, 89.5), -89.5)
    return (_R * math.radians(lon),
            _R * math.log(math.tan(math.pi / 4.0 + math.radians(lat) / 2.0)))


def _escape(text) -> str:
    return (str(text)
            .replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;")
            .replace('"', "&quot;"))


def _quantile_breaks(values: Sequence[float], classes: int = 5) -> List[float]:
    """Interior break points splitting values into roughly equal-count classes.

    Falls back to equal intervals when the data is too tied for quantiles to
    produce distinct breaks, which happens with heavily imputed values that
    repeat exactly.
    """
    clean = sorted(v for v in values if v is not None and v == v)
    if len(clean) < 2:
        return []
    breaks = []
    for i in range(1, classes):
        position = i / classes * (len(clean) - 1)
        low = int(math.floor(position))
        high = min(low + 1, len(clean) - 1)
        weight = position - low
        breaks.append(clean[low] * (1 - weight) + clean[high] * weight)

    if len(set(round(b, 6) for b in breaks)) < len(breaks):
        lo, hi = clean[0], clean[-1]
        if hi > lo:
            step = (hi - lo) / classes
            breaks = [lo + step * i for i in range(1, classes)]
    return breaks


def _class_index(value: float, breaks: Sequence[float]) -> int:
    if value is None or value != value:
        return -1
    for i, threshold in enumerate(breaks):
        if value <= threshold:
            return i
    return len(breaks)


@dataclass
class MapFigure:
    """A classified map, rendered as MapLibre with a static SVG fallback.

    Built by `map_from_gdf`; engines do not construct this directly.
    """

    title: str
    geojson: dict = field(default_factory=dict)
    legend: List[dict] = field(default_factory=list)
    bounds: tuple = (0.0, 0.0, 1.0, 1.0)   # min lon, min lat, max lon, max lat
    value_label: str = ""                  # includes the unit, e.g. "Speed (km/h)"
    caption: str = ""
    geometry_kind: str = "line"            # "line" or "point"
    # Set when point size carries a magnitude. Circle AREA is scaled to the
    # value, not radius: scaling radius makes a value four times larger look
    # sixteen times bigger. Holds {"min": v, "max": v, "label": str}.
    size_scale: Optional[dict] = None
    # Renders as a MapLibre heatmap surface instead of discrete symbols. Used
    # where the question is "where is activity concentrated" rather than "how
    # does this node compare with that one".
    heatmap: bool = False
    # Draw parallel routes side by side instead of stacked on top of one
    # another. Purely a display device: the geometry is genuinely coincident.
    offset_lines: bool = False
    # Some analyses have no use for a place search.
    show_search: bool = True
    # Numerals printed on the symbols, and their on/off switch.
    show_values: bool = True
    # Column holding a per-feature sideways offset, in offset units. Set where
    # coincident lines must be drawn side by side; the engine decides the
    # ordering, since only it knows what the parallel lines mean.
    offset_col: Optional[str] = None
    # Shown above the map, explaining what this view is and how to read it.
    description: str = ""
    # Populated only for filterable maps: the dropdown options, as
    # [{"key": "all", "label": "All intervals"}, ...]. Each key k corresponds to
    # feature properties "c_k" (colour) and "v_k" (value).
    filters: List[dict] = field(default_factory=list)
    filter_label: str = "Filter"
    unit: str = ""
    kind: str = "map"

    def to_html(self, width: int = 900) -> str:
        return _map_html(self, width)

    def to_svg(self, width: int = 760) -> str:
        """Static fallback, also used for printing."""
        return _map_svg(self, width)


def map_from_gdf(gdf, value_col: str, title: str, value_label: str = "",
                 label_cols: Optional[Sequence[str]] = None,
                 ramp: Optional[Sequence[str]] = None,
                 classes: int = 5, caption: str = "", reverse: bool = False,
                 categorical_col: Optional[str] = None,
                 category_colours: Optional[Dict[str, str]] = None,
                 unit: str = "",
                 size_col: Optional[str] = None,
                 heatmap: bool = False,
                 offset_lines: bool = False,
                 show_search: bool = True,
                 show_values: bool = True,
                 offset_col: Optional[str] = None,
                 description: str = "",
                 filter_col: Optional[str] = None,
                 group_cols: Optional[Sequence[str]] = None,
                 filter_order: Optional[Sequence[str]] = None,
                 filter_label: str = "Filter",
                 all_label: Optional[str] = None) -> Optional[MapFigure]:
    """Build a MapFigure from a GeoDataFrame.

    Parameters
    ----------
    value_col
        Numeric column driving the classification and the colour.
    value_label
        Legend heading. Always state the unit here — "Speed (km/h)", not "Speed".
    unit
        Unit appended to each tooltip value, e.g. "km/h".
    categorical_col / category_colours
        Use these when the layer is already classified (a regularity grade, for
        example), so the legend shows the real classes rather than invented
        numeric breaks.
    filter_col / group_cols
        Together these turn the map into a filterable one. `gdf` then holds one
        row per (geometry, filter value) — for example one row per segment per
        time interval — and `group_cols` identifies the geometry. The map draws
        one feature per geometry carrying a value for every filter value, and a
        dropdown switches between them.

        Classification breaks are computed **once over all filter values
        pooled**, so a colour means the same speed whichever interval is on
        screen. Classifying each interval separately would make peak look like
        off-peak.

    Returns None when there is nothing mappable, so the caller can skip the
    figure without a conditional.
    """
    if gdf is None or len(gdf) == 0 or "geometry" not in gdf.columns:
        return None

    # Everything the SDI produces is EPSG:4326. Reproject anything else, since
    # both GeoJSON and the Mercator maths below assume degrees.
    try:
        if gdf.crs is not None and gdf.crs.to_epsg() != 4326:
            gdf = gdf.to_crs(4326)
    except Exception as exc:
        # Draw what we have; a wrong CRS shows up as a misplaced map, not a crash.
        _LOG.warning("Could not reproject map layer to EPSG:4326: %s", exc)

    if filter_col is not None and group_cols:
        return _filterable_map(gdf, value_col, title, value_label, label_cols,
                               ramp, classes, caption, reverse, unit,
                               filter_col, list(group_cols), filter_order,
                               filter_label, all_label,
                               categorical_col, category_colours, size_col,
                               heatmap, description, offset_lines,
                               show_search, show_values, offset_col)

    use_categories = categorical_col is not None and categorical_col in gdf.columns

    if not use_categories:
        if value_col not in gdf.columns:
            return None
        values = [v for v in gdf[value_col] if v is not None and v == v]
        if not values:
            return None
        breaks = _quantile_breaks(values, classes)
        palette = list(ramp or brand.SEQUENTIAL_BLUE)
        if reverse:
            palette = list(reversed(palette))
        n_classes = len(breaks) + 1
        if len(palette) < n_classes:
            palette = (palette * n_classes)[:n_classes]
        else:
            step = len(palette) / n_classes
            palette = [palette[min(len(palette) - 1, int(i * step))]
                       for i in range(n_classes)]

    features = []
    geometry_kind = "line"

    for _, row in gdf.iterrows():
        geom = row["geometry"]
        if geom is None or geom.is_empty:
            continue

        if use_categories:
            key = str(row[categorical_col])
            colour = (category_colours or {}).get(key, brand.GREY_LIGHT)
            value_text = key
        else:
            raw = row[value_col]
            value = None if (raw is None or raw != raw) else float(raw)
            colour = (brand.GREY_VERY_LIGHT if value is None
                      else palette[_class_index(value, breaks)])
            value_text = ("no value" if value is None
                          else f"{brand.fmt_number(value, 1)} {unit}".strip())

        # The label carries only the descriptive columns. The value is joined
        # on at render time, so including it here too would print it twice.
        parts = []
        for column in (label_cols or []):
            if column in gdf.columns and row[column] is not None:
                text = str(row[column])
                if text not in ("", "nan", "None"):
                    parts.append(text)
        tooltip = " — ".join(parts)

        geo = _geometry_to_geojson(geom)
        if geo is None:
            continue
        if geo["type"] in ("Point", "MultiPoint"):
            geometry_kind = "point"

        # Property names are deliberately identical to those emitted by
        # _filterable_map. The renderer reads "c_all"/"v_all"/"name" for every
        # map, so a simple map that wrote "colour"/"tooltip" instead would
        # render with no colour at all and be filtered out entirely.
        props = {"name": tooltip, "c_all": colour, "v_all": value_text}
        if offset_col and offset_col in gdf.columns:
            raw_off = row[offset_col]
            if raw_off is not None and raw_off == raw_off:
                props["_off"] = float(raw_off)
        if size_col and size_col in gdf.columns:
            raw_size = row[size_col]
            if raw_size is not None and raw_size == raw_size:
                props["s_all"] = float(raw_size)
        features.append({"type": "Feature", "geometry": geo,
                         "properties": props})

    if not features:
        return None

    if offset_lines and not offset_col:
        # No engine-supplied ordering: fall back to alternating either side of
        # the true line, capped so nothing is drawn far from its real geometry.
        max_offset = 4
        for i, f in enumerate(features):
            half = (i + 1) // 2
            step = ((half - 1) % max_offset) + 1
            f["properties"]["_off"] = step if i % 2 else -step

    minx, miny, maxx, maxy = gdf.total_bounds

    legend = []
    if use_categories:
        seen = []
        for _, row in gdf.iterrows():
            key = str(row[categorical_col])
            if key not in seen:
                seen.append(key)
        for key in seen:
            legend.append({"colour": (category_colours or {}).get(
                key, brand.GREY_LIGHT), "label": key})
    elif len(palette) == 1 or (breaks == [] and len(set(
            f["properties"].get("c_all") for f in features)) == 1):
        # One colour across the whole layer carries no information, so a colour
        # key would be a second key describing nothing. Where the magnitude is
        # encoded as line width, the width key is the only key needed.
        legend = []
    elif heatmap:
        # A heat surface colours a continuous density, not discrete classes.
        # Emitting class swatches here would describe a symbology that is
        # not on the map — and in colours the map never uses — so the
        # gradient key is the whole legend.
        legend = []
    elif len(set(palette)) == 1:
        # One colour across the whole layer carries no information, so a
        # colour key would be a second key describing nothing. Where the
        # magnitude is encoded as line width, the width key is the only
        # key the reader needs.
        legend = []
    else:
        edges = [min(values)] + list(breaks) + [max(values)]
        for i in range(len(edges) - 1):
            legend.append({
                "colour": palette[i],
                "label": (f"{brand.fmt_number(edges[i], 1)} – "
                          f"{brand.fmt_number(edges[i + 1], 1)}"),
            })

    size_scale = None
    if size_col and size_col in gdf.columns:
        sizes = [f["properties"]["s_all"] for f in features
                 if "s_all" in f["properties"]]
        if sizes:
            size_scale = _size_bands(sizes, size_col.replace("_", " "))
            # Snap every feature to its band, so circles take a small number of
            # discrete sizes a reader can actually match against the key.
            for f in features:
                v = f["properties"].get("s_all")
                if v is not None:
                    # n_all keeps the true value for the numeral drawn on the
                    # circle, h_all the raw magnitude for heatmap weighting;
                    # s_all becomes the band index that drives radius.
                    f["properties"]["n_all"] = brand.fmt_number(v, 0)
                    f["properties"]["h_all"] = float(v)
                    f["properties"]["s_all"] = float(
                        _band_index(v, size_scale["bands"]))

    return MapFigure(
        title=title,
        geojson={"type": "FeatureCollection", "features": features},
        legend=legend,
        bounds=(float(minx), float(miny), float(maxx), float(maxy)),
        value_label=value_label or unit,
        caption=caption,
        geometry_kind=geometry_kind,
        size_scale=size_scale,
        unit=unit,
        heatmap=heatmap,
        offset_lines=offset_lines,
        show_search=show_search,
        show_values=show_values,
        offset_col=offset_col,
        description=description,
    )


def _filterable_map(gdf, value_col, title, value_label, label_cols, ramp,
                    classes, caption, reverse, unit, filter_col, group_cols,
                    filter_order, filter_label, all_label=None,
                    categorical_col=None, category_colours=None,
                    size_col=None, heatmap=False, description="",
                    offset_lines=False, show_search=True,
                    show_values=True,
                    offset_col=None) -> Optional[MapFigure]:
    """Build a map whose colouring can be switched between filter values.

    The input holds one row per (geometry, filter value). The output holds one
    feature per geometry, carrying a colour and a value for every filter value
    plus an "all" aggregate, so switching the dropdown is a paint change rather
    than a data reload.

    Supports both numeric classification and pre-classified categories. With
    categories the legend shows the real class names, and the "all" view uses
    the class the geometry falls into when its values are pooled — not a
    majority vote across intervals, which could report a class the route never
    actually had.
    """
    if value_col not in gdf.columns or filter_col not in gdf.columns:
        return None

    use_categories = (categorical_col is not None
                      and categorical_col in gdf.columns
                      and category_colours is not None)

    pooled = [v for v in gdf[value_col] if v is not None and v == v]
    if not pooled:
        return None

    # One classification over every filter value pooled, so a colour means the
    # same value in every interval.
    breaks = _quantile_breaks(pooled, classes)
    palette = list(ramp or brand.SEQUENTIAL_BLUE)
    if reverse:
        palette = list(reversed(palette))
    n_classes = len(breaks) + 1
    if len(palette) < n_classes:
        palette = (palette * n_classes)[:n_classes]
    else:
        step = len(palette) / n_classes
        palette = [palette[min(len(palette) - 1, int(i * step))]
                   for i in range(n_classes)]

    # Dropdown options, in the order supplied by the caller where given.
    # The builder supplies its own all-values entry, so any row already
    # carrying that label is excluded from the per-value list. Without this an
    # engine that adds its own all-values rows produces two entries with the
    # same label and different numbers behind them.
    reserved = {str(all_label or f"All {filter_label.lower()}").lower(),
                "all intervals", "all"}
    seen = [v for v in dict.fromkeys(str(v) for v in gdf[filter_col].dropna())
            if v.lower() not in reserved]
    if filter_order:
        ordered = [v for v in filter_order if v in seen]
        ordered += [v for v in seen if v not in ordered]
    else:
        ordered = seen
    keys = {name: f"f{i}" for i, name in enumerate(ordered)}

    features = []
    geometry_kind = "line"

    for group_values, chunk in gdf.groupby(group_cols, dropna=False, sort=False):
        geom = chunk["geometry"].iloc[0]
        if geom is None or geom.is_empty:
            continue
        geo = _geometry_to_geojson(geom)
        if geo is None:
            continue
        if geo["type"] in ("Point", "MultiPoint"):
            geometry_kind = "point"

        name_parts = []
        for column in (label_cols or []):
            if column in chunk.columns:
                text = str(chunk[column].iloc[0])
                if text not in ("", "nan", "None"):
                    name_parts.append(text)

        properties = {"name": " — ".join(name_parts)}
        size_values = ([v for v in chunk[size_col] if v is not None and v == v]
                       if size_col and size_col in chunk.columns else [])

        # The all-values aggregate.
        values = [v for v in chunk[value_col] if v is not None and v == v]
        if values:
            mean_value = sum(values) / len(values)
            if use_categories:
                # Classify the pooled mean through the same grader the engine
                # used, so the "all" view names a class the data supports.
                label = _category_for(mean_value, gdf, categorical_col,
                                      value_col)
                properties["v_all"] = label
                properties["c_all"] = category_colours.get(
                    label, brand.GREY_LIGHT)
            else:
                properties["v_all"] = round(float(mean_value), 2)
                properties["c_all"] = palette[_class_index(mean_value, breaks)]

        # One value and colour per filter value present for this geometry.
        for _, row in chunk.iterrows():
            name = str(row[filter_col])
            key = keys.get(name)
            if key is None:
                continue
            raw = row[value_col]
            if raw is None or raw != raw:
                continue
            if use_categories:
                label = str(row[categorical_col])
                properties[f"v_{key}"] = label
                properties[f"c_{key}"] = category_colours.get(
                    label, brand.GREY_LIGHT)
            else:
                properties[f"v_{key}"] = round(float(raw), 2)
                properties[f"c_{key}"] = palette[_class_index(float(raw), breaks)]

        if size_values:
            properties["_size_all"] = sum(size_values) / len(size_values)
            for _, row in chunk.iterrows():
                key = keys.get(str(row[filter_col]))
                raw_size = row[size_col] if size_col in chunk.columns else None
                if key and raw_size is not None and raw_size == raw_size:
                    properties[f"_size_{key}"] = float(raw_size)

        if "c_all" not in properties:
            if not use_categories:
                continue
            # A categorical layer with no numeric value still has a class —
            # typically "not enough data". Dropping those geometries would
            # silently remove routes from the map, which misrepresents network
            # coverage; showing them greyed states the gap honestly.
            labels = [str(v) for v in chunk[categorical_col].dropna()]
            if not labels:
                continue
            properties["v_all"] = labels[0]
            properties["c_all"] = category_colours.get(labels[0],
                                                       brand.GREY_LIGHT)
            for _, row in chunk.iterrows():
                key = keys.get(str(row[filter_col]))
                if key and f"c_{key}" not in properties:
                    label = str(row[categorical_col])
                    properties[f"v_{key}"] = label
                    properties[f"c_{key}"] = category_colours.get(
                        label, brand.GREY_LIGHT)
        features.append({"type": "Feature", "geometry": geo,
                         "properties": properties})

    if not features:
        return None

    if heatmap:
        # A heat surface colours a continuous density, not discrete classes.
        # Class swatches here would describe a symbology that is not on the
        # map, in colours the map never uses — the gradient key is the whole
        # legend. Same rule as the simple path; without it a heatmap that
        # gained a filter silently grew a spurious legend back.
        legend = []
    elif use_categories:
        # Legend in the order the caller defined its colours, so bands read
        # best-to-worst rather than in whatever order the data happened to
        # appear. Only classes actually present are shown.
        present = set(gdf[categorical_col].dropna().astype(str))
        legend = [{"colour": colour, "label": label}
                  for label, colour in category_colours.items()
                  if label in present]
    elif len(set(palette)) == 1:
        # Same rule as the simple path: one colour across the layer says
        # nothing, so the width key stands alone.
        legend = []
    else:
        edges = [min(pooled)] + list(breaks) + [max(pooled)]
        legend = [{"colour": palette[i],
                   "label": (f"{brand.fmt_number(edges[i], 1)} – "
                             f"{brand.fmt_number(edges[i + 1], 1)}")}
                  for i in range(len(edges) - 1)]

    filters = [{"key": "all", "label": all_label or f"All {filter_label.lower()}"}]
    filters += [{"key": keys[name], "label": name} for name in ordered]

    # Size bands, computed once across every filter value pooled so a circle
    # means the same magnitude whichever interval is on screen.
    size_scale = None
    if size_col:
        pooled_sizes = [v for f in features for k, v in f["properties"].items()
                        if k.startswith("_size_")]
        if pooled_sizes:
            size_scale = _size_bands(pooled_sizes, size_col.replace("_", " "))
            for f in features:
                for k in [k for k in f["properties"] if k.startswith("_size_")]:
                    raw = f["properties"].pop(k)
                    suffix = k[len("_size_"):]
                    f["properties"][f"n_{suffix}"] = brand.fmt_number(raw, 0)
                    f["properties"][f"h_{suffix}"] = float(raw)
                    f["properties"][f"s_{suffix}"] = float(
                        _band_index(raw, size_scale["bands"]))

    minx, miny, maxx, maxy = gdf.total_bounds
    return MapFigure(
        title=title,
        geojson={"type": "FeatureCollection", "features": features},
        legend=legend,
        bounds=(float(minx), float(miny), float(maxx), float(maxy)),
        value_label=value_label or unit,
        caption=caption,
        geometry_kind=geometry_kind,
        filters=filters,
        filter_label=filter_label,
        unit=unit,
        size_scale=size_scale,
        heatmap=heatmap,
        offset_lines=offset_lines,
        show_search=show_search,
        show_values=show_values,
        offset_col=offset_col,
        description=description,
    )


def _category_for(value, gdf, categorical_col, value_col) -> str:
    """Label the pooled value by the category of the nearest observed value.

    Used for the "all" view of a categorical filterable map. Taking the nearest
    observed pairing keeps the aggregate consistent with the engine's own
    banding without this module needing to know the thresholds.
    """
    pairs = gdf[[value_col, categorical_col]].dropna()
    if pairs.empty:
        return ""
    diffs = (pairs[value_col].astype(float) - float(value)).abs()
    return str(pairs.loc[diffs.idxmin(), categorical_col])


def _size_bands(values, label: str, target: int = 4) -> dict:
    """Build size bands from the data rather than from hard-coded thresholds.

    Classed rather than continuously proportional, because a reader cannot
    judge a continuous circle scale accurately — the classic finding is that
    large circles are systematically underestimated. A handful of discrete
    sizes, each with a stated range, is read correctly.

    Breaks follow a **geometric** progression rather than quantiles. Transit
    magnitudes are heavily skewed — in a typical network most stops serve one
    route and a handful serve a dozen — so quantile breaks bunch at the bottom
    and produce classes like "1", "2", "3 or more", which tells the reader
    nothing about the top of the range. A geometric scale gives the familiar
    1 / 2–4 / 5–9 / 10+ shape and adapts on its own: a city whose main terminal
    serves forty routes gets wider upper bands, with nothing hard-coded.
    """
    clean = sorted(float(v) for v in values if v is not None and v == v)
    clean = [v for v in clean if v > 0]
    if not clean:
        return {"bands": [(0.0, 0.0, "0")], "label": label}

    lo, hi = clean[0], clean[-1]
    integral = all(float(v).is_integer() for v in clean)

    if hi <= lo:
        text = brand.fmt_number(lo, 0 if integral else 1)
        return {"bands": [(lo, hi, text)], "label": label,
                "min": lo, "max": hi, "integral": integral}

    # Geometric edges between the smallest and largest value.
    n = max(2, target)
    ratio = (hi / lo) ** (1.0 / n) if lo > 0 else 2.0
    edges = [lo]
    while len(edges) < n and edges[-1] < hi:
        nxt = edges[-1] * ratio
        if integral:
            nxt = float(max(int(round(nxt)), int(edges[-1]) + 1))
        if nxt >= hi:
            break
        edges.append(nxt)
    edges.append(hi + (1.0 if integral else 0.0))

    bands = []
    for i in range(len(edges) - 1):
        start_v = edges[i]
        top = edges[i + 1] - (1.0 if integral else 0.0)
        if top < start_v:
            continue
        last = (i == len(edges) - 2)
        if integral:
            if last and top > start_v:
                text = f"{brand.fmt_number(start_v, 0)}+"
            elif top <= start_v:
                text = brand.fmt_number(start_v, 0)
            else:
                text = (f"{brand.fmt_number(start_v, 0)}–"
                        f"{brand.fmt_number(top, 0)}")
        else:
            text = (f"{brand.fmt_number(start_v, 1)}–"
                    f"{brand.fmt_number(top, 1)}")
        bands.append((start_v, top, text))
    return {"bands": bands, "label": label, "min": lo, "max": hi,
            "integral": integral}


def _band_index(value, bands) -> int:
    """Which band a value falls in. Values above the top band clamp to it."""
    for i, (start, end, _) in enumerate(bands):
        if value <= end:
            return i
    return len(bands) - 1


def _geometry_to_geojson(geom) -> Optional[dict]:
    """Shapely geometry to a GeoJSON geometry dict, rounded for file size.

    Five decimal places is roughly one metre, well beyond what a network map
    needs, and it keeps the embedded GeoJSON compact.
    """
    def rounded(coords):
        return [[round(float(x), 5), round(float(y), 5)] for x, y in coords]

    kind = geom.geom_type
    if kind == "LineString":
        return {"type": "LineString", "coordinates": rounded(geom.coords)}
    if kind == "MultiLineString":
        return {"type": "MultiLineString",
                "coordinates": [rounded(p.coords) for p in geom.geoms]}
    if kind == "Point":
        return {"type": "Point",
                "coordinates": [round(geom.x, 5), round(geom.y, 5)]}
    if kind == "MultiPoint":
        return {"type": "MultiPoint",
                "coordinates": [[round(p.x, 5), round(p.y, 5)]
                                for p in geom.geoms]}
    if kind == "Polygon":
        return {"type": "Polygon", "coordinates": [rounded(geom.exterior.coords)]}
    if kind == "MultiPolygon":
        return {"type": "MultiPolygon",
                "coordinates": [[rounded(p.exterior.coords)] for p in geom.geoms]}
    return None


# ---------------------------------------------------------------------------
# MapLibre rendering
# ---------------------------------------------------------------------------

MAP_CSS = """
.tfc-map-wrap {{ position: relative; margin: 18px 0 6px 0;
  border: 1px solid {grey_light}; border-radius: 3px; overflow: hidden; }}
.tfc-map {{ width: 100%; height: 500px; background: {offwhite}; }}
.tfc-map-title {{ font-family: {font_heading}; font-size: 13px; font-weight: 600;
  color: {text}; margin: 22px 0 8px 0; }}
.tfc-legend {{ position: absolute; top: 12px; right: 12px; z-index: 2;
  background: rgba(255,255,255,0.94); border: 1px solid {grey_light};
  border-radius: 3px; padding: 9px 11px; font-size: 11px; color: {text};
  box-shadow: 0 1px 4px rgba(0,0,0,0.12); max-width: 210px; }}
.tfc-legend h4 {{ font-family: {font_heading}; font-size: 11.5px;
  font-weight: 600; margin: 0 0 6px 0; }}
.tfc-legend .row {{ display: flex; align-items: center; gap: 7px; margin: 3px 0; }}
.tfc-legend .sw {{ width: 16px; height: 10px; border-radius: 1px; flex: 0 0 auto; }}
.tfc-legend .sizekey {{ margin-top: 9px; padding-top: 8px;
  border-top: 1px solid {grey_light}; }}
.tfc-legend .sizekey .row {{ gap: 5px; }}
.tfc-legend .heatkey {{ min-width: 150px; }}
.tfc-legend .heatkey .ramp {{ display: flex; border-radius: 2px;
  overflow: hidden; }}
.tfc-legend .heatkey .ends {{ display: flex; justify-content: space-between;
  font-size: 10px; color: {grey_dark}; margin-top: 3px; }}
.tfc-legend .heatkey .note {{ font-size: 9.5px; color: {grey_dark};
  font-style: italic; margin-top: 2px; }}
.tfc-basemap {{ position: absolute; top: 12px; left: 12px; z-index: 2;
  background: rgba(255,255,255,0.94); border: 1px solid {grey_light};
  border-radius: 3px; padding: 6px 7px; font-size: 11px;
  box-shadow: 0 1px 4px rgba(0,0,0,0.12); }}
.tfc-basemap .lbl {{ font-family: {font_heading}; font-weight: 600;
  font-size: 10px; color: {grey_dark}; text-transform: uppercase;
  letter-spacing: 0.06em; margin-bottom: 4px; }}
.tfc-basemap button {{ font-family: {font_body}; font-size: 11px; cursor: pointer;
  border: 1px solid {grey_light}; background: #fff; color: {text};
  padding: 3px 9px; margin-right: 3px; border-radius: 2px; }}
.tfc-basemap button.active {{ background: {blue}; color: #fff;
  border-color: {blue}; }}
.tfc-controls {{ position: absolute; bottom: 12px; right: 12px; z-index: 2;
  display: flex; flex-direction: column; align-items: flex-end; gap: 6px; }}
.tfc-filter {{ background: rgba(255,255,255,0.94);
  border: 1px solid {grey_light}; border-radius: 3px; padding: 6px 8px;
  font-size: 11px; box-shadow: 0 1px 4px rgba(0,0,0,0.12); }}
.tfc-filter .lbl {{ font-family: {font_heading}; font-weight: 600; font-size: 10px;
  color: {grey_dark}; text-transform: uppercase; letter-spacing: 0.06em;
  margin-bottom: 4px; }}
.tfc-filter select {{ font-family: {font_body}; font-size: 11.5px; color: {text};
  border: 1px solid {grey_light}; border-radius: 2px; padding: 3px 5px;
  background: #fff; max-width: 230px; }}
.tfc-tools {{ display: flex; gap: 6px; align-items: center;
  justify-content: flex-end; flex-wrap: wrap; }}
.tfc-tools label {{ background: rgba(255,255,255,0.94);
  border: 1px solid {grey_light}; border-radius: 3px; padding: 4px 8px;
  font-size: 11.5px; color: {text}; display: flex; align-items: center;
  gap: 5px; box-shadow: 0 1px 4px rgba(0,0,0,0.12); }}
.tfc-tools input[type=search] {{ border: none; outline: none; font-size: 11.5px;
  font-family: {font_body}; width: 120px; background: transparent; }}
.tfc-map-desc {{ font-size: 12px; color: {text}; margin: 0 0 8px 0; }}
.tfc-map-fallback {{ display: none; padding: 8px; }}
.tfc-map-note {{ display: none; font-size: 11.5px; color: {grey_dark};
  font-style: italic; padding: 0 8px 8px 8px; }}
.maplibregl-popup-content {{ font-family: {font_body}; font-size: 11.5px;
  color: {text}; padding: 6px 10px; border-radius: 3px; }}
@media print {{
  .tfc-map, .tfc-basemap, .tfc-legend, .tfc-filter,
  .tfc-controls {{ display: none; }}
  .tfc-map-fallback {{ display: block !important; }}
}}
"""


def map_css() -> str:
    """CSS for every map in the report. Emitted once by the HTML writer."""
    return MAP_CSS.format(
        grey_light=brand.GREY_LIGHT, offwhite=brand.OFF_WHITE,
        text=brand.TEXT_COLOUR, font_heading=brand.FONT_HEADING,
        font_body=brand.FONT_BODY, grey_dark=brand.GREY_DARK,
        blue=brand.TFC_BLUE,
    )


def map_head() -> str:
    """Script and stylesheet tags for MapLibre. Emitted once, in <head>."""
    return (f'<link href="{MAPLIBRE_CSS}" rel="stylesheet"/>'
            f'<script src="{MAPLIBRE_JS}"></script>')


_BAND_MIN_R = 5.0
_BAND_MAX_R = 21.0


def _band_radius(frac: float) -> float:
    """Radius for a band at position `frac` (0 = smallest, 1 = largest).

    Interpolates on area, then takes the root, so the steps look evenly spaced
    to the eye rather than to the arithmetic.
    """
    lo_area, hi_area = _BAND_MIN_R ** 2, _BAND_MAX_R ** 2
    return math.sqrt(lo_area + frac * (hi_area - lo_area))


def _map_html(spec: MapFigure, width: int = 900) -> str:
    """Render the interactive map, with the static SVG hidden behind it."""
    uid = ("tfcmap"
           + str(abs(hash((spec.title, len(spec.geojson.get("features", [])))))
                 % 1000000))
    minx, miny, maxx, maxy = spec.bounds

    legend_rows = "".join(
        f'<div class="row"><span class="sw" style="background:{e["colour"]}">'
        f'</span><span>{_escape(e["label"])}</span></div>'
        for e in spec.legend[:12]
    )

    # Size key: three reference circles, so a reader can read magnitude off the
    # map rather than only comparing symbols with one another.
    size_key = ""
    if spec.heatmap:
        # A circle-size key makes no sense for a continuous surface: nothing on
        # the map is a circle. The key is the colour ramp itself, annotated
        # with what the ends mean.
        swatches = "".join(
            f'<span style="flex:1;height:11px;background:{c}"></span>'
            for c in HEATMAP_RAMP
        )
        # Deliberately unnumbered. A heat surface colours DENSITY, which is
        # not a per-node quantity: each node's weight is spread over a radius
        # and overlapping contributions add together, so a red patch may be one
        # very busy node or several moderate ones close by. On top of that the
        # weighting saturates at the 95th percentile, so any number printed at
        # the top of the ramp would describe a ceiling the map does not use.
        # Relative wording is the only honest label here; the ranked chart and
        # the table carry the actual magnitudes.
        size_key = (
            f'<div class="sizekey heatkey">'
            f'<div class="ramp">{swatches}</div>'
            f'<div class="ends"><span>lower</span><span>higher</span></div>'
            f'</div>'
        )
    elif spec.size_scale and spec.geometry_kind == "line":
        # Draw the key in the colour the map actually uses, so a passenger-flow
        # map does not carry a blue key.
        key_colour = brand.BLUE_PRIMARY
        for feature in spec.geojson.get("features", []):
            colour = feature["properties"].get("c_all")
            if colour:
                key_colour = colour
                break
        # A line map encodes magnitude as WIDTH, so the key shows lines of
        # varying width. Circles here would describe a symbology the map never
        # draws — the same mistake the heat key made before it was fixed.
        bands = spec.size_scale["bands"]
        parts_key = []
        for i in range(len(bands) - 1, -1, -1):
            frac = i / max(len(bands) - 1, 1)
            w = 1.4 + frac * 8.6
            parts_key.append(
                f'<div class="row"><svg width="34" height="{max(w, 4) + 4:.0f}" '
                f'aria-hidden="true"><line x1="2" y1="{(max(w, 4) + 4) / 2:.1f}" '
                f'x2="32" y2="{(max(w, 4) + 4) / 2:.1f}" '
                f'stroke="{key_colour}" stroke-width="{w:.1f}" '
                f'stroke-linecap="round"/></svg>'
                f'<span>{_escape(bands[i][2])}</span></div>'
            )
        size_key = (f'<div class="sizekey"><h4>{_escape(spec.size_scale["label"])}'
                    f'</h4>{"".join(parts_key)}</div>')
    elif spec.size_scale:
        bands = spec.size_scale["bands"]
        parts_key = []
        for i in range(len(bands) - 1, -1, -1):
            r = _band_radius(i / max(len(bands) - 1, 1))
            parts_key.append(
                f'<div class="row"><svg width="{_BAND_MAX_R * 2 + 6:.0f}" '
                f'height="{r * 2 + 3:.0f}" aria-hidden="true">'
                f'<circle cx="{_BAND_MAX_R + 3:.0f}" cy="{r + 1.5:.0f}" '
                f'r="{r:.1f}" fill="none" stroke="{brand.GREY_DARK}" '
                f'stroke-width="1"/></svg>'
                f'<span>{_escape(bands[i][2])}</span></div>'
            )
        size_key = (f'<div class="sizekey"><h4>{_escape(spec.size_scale["label"])}'
                    f'</h4>{"".join(parts_key)}</div>')

    # Search box, and a switch for the numerals drawn on the symbols. Both are
    # omitted where they would do nothing.
    tools = []
    if spec.show_search:
        tools.append(
            f'<label class="find"><input type="search" id="{uid}-find" '
            f'placeholder="Find a place"/></label>'
        )
    if spec.size_scale and spec.show_values:
        tools.append(
            f'<label class="tog"><input type="checkbox" id="{uid}-num-tog" '
            f'checked/> Show values</label>'
        )
    tools_html = (f'<div class="tfc-tools">{"".join(tools)}</div>'
                  if tools else "")

    # Filter dropdown, only when the figure carries filter values.
    filter_html = ""
    if spec.filters:
        options = "".join(
            f'<option value="{f["key"]}">{_escape(f["label"])}</option>'
            for f in spec.filters
        )
        filter_html = (
            f'<div class="tfc-filter"><div class="lbl">'
            f'{_escape(spec.filter_label)}</div>'
            f'<select id="{uid}-flt">{options}</select></div>'
        )

    # Line width grows with zoom so the network stays readable close in without
    # becoming a blanket of colour at city scale.
    size_stops_js = "null"
    if spec.heatmap:
        # Weighted by the measure, so a node with heavy activity contributes
        # more heat than a quiet one. Intensity rises with zoom so the surface
        # stays legible as the reader moves in.
        paint = (
            "paint:{'heatmap-weight':"
            "['interpolate',['linear'],"
            "['to-number',['coalesce',['get',HEAT],0]],0,0,HEATMAX,1],"
            "'heatmap-intensity':['interpolate',['linear'],['zoom'],10,1.4,16,4],"
            # A wider kernel than the MapLibre default. Interchange nodes are
            # hundreds of metres apart, so a tight radius renders as isolated
            # dots and defeats the point of a surface, which is to show where
            # activity pools across a district.
            "'heatmap-radius':['interpolate',['linear'],['zoom'],10,34,13,60,16,90],"
            "'heatmap-opacity':0.75,"
            # The first stop must be fully transparent, otherwise the whole
            # map is tinted where there is no data at all.
            "'heatmap-color':['interpolate',['linear'],['heatmap-density'],"
            "0,'rgba(255,255,255,0)',"
            + ",".join(
                f"{(i + 1) / len(HEATMAP_RAMP):.2f},'{c}'"
                for i, c in enumerate(HEATMAP_RAMP)
            )
            + "]}"
        )
        layer_type = "heatmap"
        colour_prop = "heatmap-opacity"
    elif spec.geometry_kind == "point":
        if spec.size_scale:
            # One radius per band. Radii follow a square-root progression so
            # circle AREA steps evenly between bands — scaling radius directly
            # would make the top band look far larger than it is.
            n_bands = len(spec.size_scale["bands"])
            stops = []
            for i in range(n_bands):
                frac = i / max(n_bands - 1, 1)
                stops.append(f"{i},{_band_radius(frac):.1f}")
            radius = ("['interpolate',['linear'],"
                      "['to-number',['coalesce',['get',SIZ],0]],"
                      + ",".join(stops) + "]")
            size_stops_js = "[" + ",".join(stops) + "]"
        else:
            radius = "['interpolate',['linear'],['zoom'],10,3,16,7]"
            size_stops_js = "null"
        paint = ("paint:{'circle-radius':" + radius + ","
                 "'circle-color':['get',COL],'circle-stroke-width':1,"
                 "'circle-stroke-color':'#ffffff','circle-opacity':0.9}")
        layer_type = "circle"
        colour_prop = "circle-color"
    else:
        size_stops_js = "null"
        if spec.size_scale:
            # Width carries the magnitude on line maps. It is the natural
            # encoding for a quantity along a line, and it stays legible where
            # a pale end of a colour ramp does not.
            n_bands = len(spec.size_scale["bands"])
            widths = []
            for i in range(n_bands):
                frac = i / max(n_bands - 1, 1)
                widths.append(f"{i},{1.4 + frac * 8.6:.1f}")
            width_expr = ("['interpolate',['linear'],"
                          "['to-number',['coalesce',['get',SIZ],0]],"
                          + ",".join(widths) + "]")
            size_stops_js = "[" + ",".join(widths) + "]"
        else:
            width_expr = "['interpolate',['linear'],['zoom'],9,1.6,13,3.2,17,7]"

        offset_expr = ""
        if spec.offset_lines:
            # Nudge each feature sideways by its index within the corridor so
            # coincident routes can be told apart. Offsets are in screen pixels,
            # so the bundle separates as the reader zooms in and closes up as
            # they zoom out.
            offset_expr = (",'line-offset':['interpolate',['linear'],['zoom'],"
                           "10,['*',['coalesce',['get','_off'],0],1.2],"
                           "16,['*',['coalesce',['get','_off'],0],3.4]]")
        paint = ("layout:{'line-cap':'round','line-join':'round'},"
                 "paint:{'line-width':" + width_expr + ","
                 "'line-color':['get',COL],'line-opacity':0.95"
                 + offset_expr + "}")
        layer_type = "line"
        colour_prop = "line-color"

    # The value printed inside each circle. Only drawn where the symbol is big
    # enough to hold it, so small stops stay clean.
    numeral_js = ""
    min_band = 0
    if not spec.show_values:
        numeral_js = ""
    elif spec.heatmap and spec.size_scale:
        # The heat surface shows where activity pools but names nothing, so the
        # busiest nodes are labelled with the same values the symbol views print
        # on their circles, behind the same toggle.
        min_band = max(0, len(spec.size_scale["bands"]) - 2)
        numeral_js = (
            f"map.addLayer({{id:'{uid}-num',type:'symbol',source:'{uid}-src',"
            f"filter:['>=',['to-number',['coalesce',['get','s_all'],0]],"
            f"{min_band}],"
            "layout:{'text-field':['concat',['coalesce',['get','name'],''],"
            "'  ',['coalesce',['get','n_all'],'']],'text-size':11,"
            "'text-offset':[0,0.2],'text-allow-overlap':false},"
            "paint:{'text-color':'#3A3A3A','text-halo-color':'#ffffff',"
            "'text-halo-width':1.6}});"
        )
    elif spec.geometry_kind == "point" and spec.size_scale:
        min_band = max(0, len(spec.size_scale["bands"]) - 3)
        numeral_js = (
            f"map.addLayer({{id:'{uid}-num',type:'symbol',source:'{uid}-src',"
            f"filter:['>=',['to-number',['get','s_all']],{min_band}],"
            "layout:{'text-field':['get','n_all'],'text-size':11,"
            "'text-allow-overlap':true,'text-ignore-placement':true},"
            "paint:{'text-color':'#ffffff','text-halo-color':'rgba(0,0,0,0.35)',"
            "'text-halo-width':1}});"
        )

    description_html = (f'<p class="tfc-map-desc">{spec.description}</p>'
                        if spec.description else "")

    size_prop_js = ("'line-width'" if spec.geometry_kind == "line"
                    else "'circle-radius'")

    heat_max = 1.0
    if spec.heatmap:
        values = [v for f in spec.geojson.get("features", [])
                  for k, v in f["properties"].items()
                  if k.startswith("h_") and isinstance(v, (int, float))]
        if values:
            # Weight against a high percentile rather than the maximum, so one
            # dominant node does not flatten every other into invisibility.
            ordered_values = sorted(values)
            heat_max = max(
                ordered_values[int(0.95 * (len(ordered_values) - 1))], 1e-6)
    heatmap_flag = "true" if spec.heatmap else "false"

    data_json = json.dumps(spec.geojson, separators=(",", ":"))
    styles_json = json.dumps(BASEMAP_STYLES)
    unit_json = json.dumps(spec.unit or "")

    return f"""
<div class="tfc-map-title">{_escape(spec.title)}</div>
{description_html}
<div class="tfc-map-wrap">
  <div class="tfc-basemap" id="{uid}-bm">
    <div class="lbl">Basemap</div>
    <button class="active" data-s="light">Light</button><button data-s="streets">Streets</button><button data-s="dark">Dark</button>
  </div>
  <div class="tfc-legend"><h4>{_escape(spec.value_label)}</h4>{legend_rows}{size_key}</div>
  <div class="tfc-controls">{tools_html}{filter_html}</div>
  <div class="tfc-map" id="{uid}"></div>
  <div class="tfc-map-fallback" id="{uid}-fb">{spec.to_svg()}</div>
  <div class="tfc-map-note" id="{uid}-note">The interactive basemap could not be loaded, so a static version of the same layer is shown.</div>
</div>
<script>(function(){{
  var HEATMAP={heatmap_flag};
  var HEATMAX={heat_max};
  var STYLES={styles_json};
  var DATA={data_json};
  var BOUNDS=[[{minx},{miny}],[{maxx},{maxy}]];
  var UNIT={unit_json};
  var COL='c_all', VAL='v_all', SIZ='s_all', NUM='n_all', HEAT='h_all';
  var SIZESTOPS={size_stops_js};
  var SIZEPROP={size_prop_js};
  function sizeExpr(){{ return SIZESTOPS?['interpolate',['linear'],
    ['to-number',['coalesce',['get',SIZ],0]]].concat(SIZESTOPS):null; }}
  var SIZEXPR=null;

  // No MapLibre (offline, or the CDN is blocked): show the static SVG instead.
  if(typeof maplibregl==='undefined'){{
    document.getElementById('{uid}').style.display='none';
    document.getElementById('{uid}-bm').style.display='none';
    var f=document.querySelector('#{uid}-flt'); if(f) f.parentNode.style.display='none';
    document.getElementById('{uid}-fb').style.display='block';
    document.getElementById('{uid}-note').style.display='block';
    return;
  }}

  var map=new maplibregl.Map({{
    container:'{uid}', style:STYLES.light,
    bounds:BOUNDS, fitBoundsOptions:{{padding:34}},
    attributionControl:true
  }});
  map.addControl(new maplibregl.NavigationControl({{showCompass:false}}),'top-right');
  // ScaleControl recomputes on every move, so the bar tracks the zoom level.
  map.addControl(new maplibregl.ScaleControl({{maxWidth:130,unit:'metric'}}),'bottom-left');

  function addLayer(){{
    if(map.getSource('{uid}-src')) return;
    map.addSource('{uid}-src',{{type:'geojson',data:DATA}});
    map.addLayer({{id:'{uid}-lyr',type:'{layer_type}',source:'{uid}-src',{paint}}});
    {numeral_js}
    applyFilter();
  }}
  map.on('load',addLayer);
  // Re-add the analysis layer after a basemap switch, which resets the style.
  map.on('styledata',addLayer);

  function applyFilter(){{
    if(!map.getLayer('{uid}-lyr')) return;
    // Recolour by the selected property, and hide any feature that has no
    // value for it — a segment simply does not run in that interval, which is
    // different from it running at zero.
    if(HEATMAP){{
      map.setPaintProperty('{uid}-lyr','heatmap-weight',
        ['interpolate',['linear'],
         ['to-number',['coalesce',['get',HEAT],0]],0,0,HEATMAX,1]);
      map.setFilter('{uid}-lyr',['has',HEAT]);
      if(map.getLayer('{uid}-num')){{
        map.setFilter('{uid}-num',['all',['has',NUM],
          ['>=',['to-number',['coalesce',['get',SIZ],0]],{min_band}]]);
      }}
      return;
    }}
    map.setPaintProperty('{uid}-lyr','{colour_prop}',['get',COL]);
    map.setFilter('{uid}-lyr',['has',COL]);
    if(map.getLayer('{uid}-num')){{
      map.setLayoutProperty('{uid}-num','text-field',['get',NUM]);
      map.setFilter('{uid}-num',['all',['has',NUM],
        ['>=',['to-number',['coalesce',['get',SIZ],0]],{min_band}]]);
    }}
    SIZEXPR=sizeExpr();
    if(map.getLayer('{uid}-lyr') && SIZEXPR){{
      // A line layer sizes by 'line-width' and a point layer by
      // 'circle-radius'. Updating only the circle property left every line map
      // frozen at its all-intervals widths, so switching interval changed the
      // tooltip values but nothing visible on the map.
      map.setPaintProperty('{uid}-lyr',SIZEPROP,SIZEXPR);
    }}
  }}

  var sel=document.getElementById('{uid}-flt');
  if(sel){{
    sel.addEventListener('change',function(){{
      COL = 'c_'+sel.value; VAL = 'v_'+sel.value;
      SIZ = 's_'+sel.value; NUM = 'n_'+sel.value; HEAT = 'h_'+sel.value;
      applyFilter();
    }});
  }}

  var popup=new maplibregl.Popup({{closeButton:false,closeOnClick:false}});
  map.on('mousemove','{uid}-lyr',function(e){{
    map.getCanvas().style.cursor='pointer';
    var p=e.features[0].properties, v=p[VAL];
    var txt=(p.name?p.name+' — ':'')+(v===undefined||v===null?'no value':(typeof v==='number'?v+' '+UNIT:v));
    popup.setLngLat(e.lngLat).setHTML(txt).addTo(map);
  }});
  map.on('mouseleave','{uid}-lyr',function(){{
    map.getCanvas().style.cursor=''; popup.remove();
  }});

  var findBox=document.getElementById('{uid}-find');
  if(findBox){{
    findBox.addEventListener('input',function(){{
      var q=findBox.value.trim().toLowerCase();
      if(!map.getLayer('{uid}-lyr')) return;
      // Matching features stay full strength; the rest fade rather than
      // disappearing, so the searched place is seen in its context.
      var op = q
        ? ['case',['in',q,['downcase',['coalesce',['get','name'],'']]],0.95,0.12]
        : 0.9;
      map.setPaintProperty('{uid}-lyr',
        HEATMAP?'heatmap-opacity':'circle-opacity', HEATMAP?0.82:op);
      if(map.getLayer('{uid}-num')){{
        map.setPaintProperty('{uid}-num','text-opacity', q
          ? ['case',['in',q,['downcase',['coalesce',['get','name'],'']]],1,0.15]
          : 1);
      }}
    }});
  }}

  var numTog=document.getElementById('{uid}-num-tog');
  if(numTog){{
    numTog.addEventListener('change',function(){{
      if(map.getLayer('{uid}-num')){{
        map.setLayoutProperty('{uid}-num','visibility',
          numTog.checked?'visible':'none');
      }}
    }});
  }}

  document.querySelectorAll('#{uid}-bm button').forEach(function(b){{
    b.addEventListener('click',function(){{
      document.querySelectorAll('#{uid}-bm button').forEach(function(o){{
        o.classList.remove('active');
      }});
      b.classList.add('active');
      map.setStyle(STYLES[b.getAttribute('data-s')]);
    }});
  }});
}})();</script>"""


# ---------------------------------------------------------------------------
# Static SVG fallback
# ---------------------------------------------------------------------------

_SVG_HEIGHT = 430
_SVG_LEGEND_W = 178


def _map_svg(spec: MapFigure, width: int = 760) -> str:
    """Fixed-extent SVG of the same layer, for print and for offline readers.

    Deliberately has no pan or zoom: at a fixed extent the drawn scale bar is
    correct, which is exactly what a printed figure needs.
    """
    features = spec.geojson.get("features", [])
    if not features:
        return ""

    lines, points = [], []
    minx = miny = float("inf")
    maxx = maxy = float("-inf")

    for feature in features:
        geom = feature["geometry"]
        props = feature["properties"]
        # Filterable maps store the default colouring under "c_all"/"v_all" and
        # the label under "name"; simple maps use "colour"/"tooltip". The static
        # fallback always shows the all-values view.
        colour = props.get("c_all", props.get("colour", brand.GREY_LIGHT))
        # Simple maps put the whole label in "name"; filterable maps put the
        # route name in "name" and the value in "v_all".
        tooltip = props.get("tooltip")
        if tooltip is None:
            name = props.get("name")
            value = props.get("v_all")
            parts = [name] if name else []
            if value is not None and str(value) not in parts:
                parts.append(str(value))
            tooltip = " — ".join(parts)
        rings, pts = [], []
        if geom["type"] == "LineString":
            rings = [geom["coordinates"]]
        elif geom["type"] in ("MultiLineString", "Polygon"):
            rings = geom["coordinates"]
        elif geom["type"] == "MultiPolygon":
            rings = [r[0] for r in geom["coordinates"]]
        elif geom["type"] == "Point":
            pts = [geom["coordinates"]]
        elif geom["type"] == "MultiPoint":
            pts = geom["coordinates"]

        for ring in rings:
            projected = []
            for lon, lat in ring:
                x, y = _project(lon, lat)
                projected.append((x, y))
                minx, maxx = min(minx, x), max(maxx, x)
                miny, maxy = min(miny, y), max(maxy, y)
            if len(projected) >= 2:
                lines.append((projected, colour, tooltip))
        for lon, lat in pts:
            x, y = _project(lon, lat)
            points.append(((x, y), colour, tooltip, props.get("s_all")))
            minx, maxx = min(minx, x), max(maxx, x)
            miny, maxy = min(miny, y), max(maxy, y)

    if minx == float("inf"):
        return ""

    plot_width = width - _SVG_LEGEND_W
    height = _SVG_HEIGHT
    pad = 14
    span_x = max(maxx - minx, 1e-9)
    span_y = max(maxy - miny, 1e-9)
    # One scale for both axes, so the network keeps its true shape.
    scale = min((plot_width - 2 * pad) / span_x, (height - 2 * pad) / span_y)
    off_x = (plot_width - span_x * scale) / 2.0
    off_y = (height - span_y * scale) / 2.0

    def to_xy(x, y):
        return off_x + (x - minx) * scale, height - (off_y + (y - miny) * scale)

    parts = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="100%" '
        f'viewBox="0 0 {width} {height}" role="img" '
        f'style="font-family:{brand.FONT_BODY};font-size:11px;'
        f'fill:{brand.TEXT_COLOUR};max-width:{width}px;'
        f'background:{brand.OFF_WHITE}">'
    ]

    for path, colour, tooltip in lines:
        coords = " ".join(f"{px:.1f},{py:.1f}"
                          for px, py in (to_xy(x, y) for x, y in path))
        parts.append(
            f'<polyline points="{coords}" fill="none" stroke="{colour}" '
            f'stroke-width="2" stroke-linecap="round" stroke-linejoin="round">'
            f'<title>{_escape(tooltip)}</title></polyline>'
        )
    for (x, y), colour, tooltip, size in points:
        px, py = to_xy(x, y)
        # Same square-root scaling as the interactive map so the printed
        # fallback is not a different figure from the one on screen.
        if spec.size_scale and size is not None:
            lo = math.sqrt(max(float(spec.size_scale["min"]), 0.0))
            hi = math.sqrt(max(float(spec.size_scale["max"]), 1.0))
            frac = ((math.sqrt(max(float(size), 0.0)) - lo) / (hi - lo)
                    if hi > lo else 0.0)
            radius = 2.5 + max(0.0, min(1.0, frac)) * 13.0
        else:
            radius = 3.2
        parts.append(
            f'<circle cx="{px:.1f}" cy="{py:.1f}" r="{radius:.1f}" '
            f'fill="{colour}" fill-opacity="0.9" stroke="#fff" '
            f'stroke-width="0.6"><title>{_escape(tooltip)}</title></circle>'
        )

    # Scale bar, correct because this figure never zooms.
    centre_lat = math.degrees(2 * math.atan(math.exp(((miny + maxy) / 2) / _R))
                              - math.pi / 2)
    metres_per_unit = math.cos(math.radians(centre_lat))
    span_km = span_x * metres_per_unit / 1000.0
    bar_km = _nice_round(span_km / 5.0) if span_km > 0 else None
    if bar_km:
        bar_px = (bar_km * 1000.0 / metres_per_unit) * scale
        bar_y = height - 16
        if 20 < bar_px < plot_width * 0.6:
            parts.append(
                f'<line x1="{pad}" y1="{bar_y}" x2="{pad + bar_px:.1f}" '
                f'y2="{bar_y}" stroke="{brand.GREY_DARK}" stroke-width="2"/>'
                f'<line x1="{pad}" y1="{bar_y - 4}" x2="{pad}" y2="{bar_y + 4}" '
                f'stroke="{brand.GREY_DARK}" stroke-width="2"/>'
                f'<line x1="{pad + bar_px:.1f}" y1="{bar_y - 4}" '
                f'x2="{pad + bar_px:.1f}" y2="{bar_y + 4}" '
                f'stroke="{brand.GREY_DARK}" stroke-width="2"/>'
                f'<text x="{pad}" y="{bar_y - 7}" fill="{brand.GREY_DARK}">'
                f'{brand.fmt_number(bar_km, 0)} km</text>'
            )

    legend_x = plot_width + 12
    parts.append(
        f'<text x="{legend_x}" y="18" style="font-family:{brand.FONT_HEADING};'
        f'font-weight:600;font-size:11.5px">{_escape(spec.value_label)}</text>'
    )
    for i, entry in enumerate(spec.legend[:12]):
        y = 32 + i * 19
        parts.append(
            f'<rect x="{legend_x}" y="{y}" width="15" height="11" rx="1" '
            f'fill="{entry["colour"]}"/>'
            f'<text x="{legend_x + 21}" y="{y + 10}">'
            f'{_escape(entry["label"])}</text>'
        )
    parts.append("</svg>")
    return "".join(parts)


def _nice_round(value: float) -> float:
    """Round to a readable scale-bar length: 1, 2 or 5 times a power of ten."""
    if value <= 0:
        return 1.0
    exponent = math.floor(math.log10(value))
    base = value / (10 ** exponent)
    for candidate in (1, 2, 5, 10):
        if base <= candidate:
            return candidate * (10 ** exponent)
    return 10 ** (exponent + 1)


# ---------------------------------------------------------------------------
# Tabbed groups of maps
# ---------------------------------------------------------------------------

@dataclass
class MapTabs:
    """Several MapFigures shown one at a time behind a row of tabs.

    Used where the same geography carries more than one measure — interchange
    nodes sized by routes served, then by boardings, then by alightings. Tabs
    rather than three stacked maps because the reader is comparing the same
    places under different measures, and switching in place makes the
    comparison possible; three separate maps three screens apart does not.
    """

    tabs: List[dict] = field(default_factory=list)   # {"label": str, "figure": MapFigure}
    caption: str = ""
    kind: str = "maptabs"

    def to_html(self, width: int = 900) -> str:
        live = [t for t in self.tabs if t.get("figure") is not None]
        if not live:
            return ""
        if len(live) == 1:
            return live[0]["figure"].to_html(width)

        uid = "mt" + str(abs(hash(tuple(t["label"] for t in live))) % 1000000)
        buttons = "".join(
            f'<button class="{"active" if i == 0 else ""}" data-i="{i}">'
            f'{_escape(t["label"])}</button>'
            for i, t in enumerate(live)
        )
        panels = "".join(
            f'<div class="mt-panel" data-i="{i}" style="display:'
            f'{"block" if i == 0 else "none"}">{t["figure"].to_html(width)}</div>'
            for i, t in enumerate(live)
        )
        return f"""<div class="mt-wrap" id="{uid}">
  <div class="mt-tabs">{buttons}</div>
  {panels}
</div>
<script>(function(){{
  var w=document.getElementById('{uid}');
  if(!w) return;
  w.querySelectorAll('.mt-tabs button').forEach(function(b){{
    b.addEventListener('click',function(){{
      w.querySelectorAll('.mt-tabs button').forEach(function(o){{
        o.classList.remove('active'); }});
      b.classList.add('active');
      var want=b.getAttribute('data-i');
      w.querySelectorAll('.mt-panel').forEach(function(p){{
        p.style.display=(p.getAttribute('data-i')===want)?'block':'none';
      }});
      // MapLibre sizes its canvas on creation, so a map first shown while
      // hidden renders at zero height until it is told to re-measure.
      window.dispatchEvent(new Event('resize'));
    }});
  }});
}})();</script>"""

    def to_svg(self, width: int = 760) -> str:
        """Print and offline fallback: the first tab only."""
        live = [t for t in self.tabs if t.get("figure") is not None]
        return live[0]["figure"].to_svg(width) if live else ""


TABS_CSS = """
.mt-tabs {{ display: flex; gap: 4px; margin: 18px 0 0 0; flex-wrap: wrap; }}
.mt-tabs button {{ font-family: {font_heading}; font-size: 11.5px;
  font-weight: 600; cursor: pointer; border: 1px solid {grey_light};
  border-bottom: none; background: {offwhite}; color: {grey_dark};
  padding: 6px 14px; border-radius: 3px 3px 0 0; }}
.mt-tabs button.active {{ background: {blue}; color: #fff; border-color: {blue}; }}
.mt-wrap .tfc-map-wrap {{ margin-top: 0; border-radius: 0 3px 3px 3px; }}
@media print {{ .mt-tabs {{ display: none; }} }}
"""


def tabs_css() -> str:
    return TABS_CSS.format(
        font_heading=brand.FONT_HEADING, grey_light=brand.GREY_LIGHT,
        offwhite=brand.OFF_WHITE, grey_dark=brand.GREY_DARK,
        blue=brand.TFC_BLUE,
    )
