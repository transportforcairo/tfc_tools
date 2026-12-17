"""tfc_tools.analytics.speed_delay.engine

Commercial speed and delay.

Answers: where and when does the network slow down.

Everything here comes from tables the plugin already produces — transit_od_stats
supplies segment distance and duration by interval and vehicle type, and
transit_trips_view supplies route identity and length. No new survey data, no
schema change.

Averaging policy (TfC house style)
----------------------------------
Segment speed is distance divided by duration. Every aggregate speed reported
here is a plain ARITHMETIC MEAN of the constituent segment speeds. No harmonic
means are used anywhere.

Separately, the route summary carries `route_speed_kph`, which is the route's
total length divided by its total running time. That is not a mean of anything —
it is simply the speed of the route end to end, and it is the figure that
matches a timetable or a GTFS trip duration. Where the two columns diverge
sharply, that divergence is itself the delay signal: a route with a healthy mean
segment speed but a poor end-to-end speed is losing its time in a few bad
segments rather than uniformly along its length.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Optional

import numpy as np
import pandas as pd

from ..core.labels import resolve_label_field
from ..core.quality import build_quality
from ..core.result import AnalysisResult
from ..core.scaling import (interval_display_labels,
                            interval_display_order, interval_table)
from ..export import brand
from ..export.charts import BarChart, Matrix
from ..export.maps import map_from_gdf


# Label for rows that pool every interval rather than describing one.
WHOLE_PERIOD_LABEL = "Whole survey period"


@dataclass
class SpeedDelayConfig:
    """User-settable parameters, mirrored by the algorithm dialog."""

    # Which column of transit_trips_view names a route in the outputs.
    # "auto" walks LABEL_FIELD_PREFERENCE, which starts at route_long.
    route_label_field: str = "auto"

    # Segments faster than this are implausible for urban popular transport and
    # usually indicate a bad GPS fix or a mis-snapped stop. Excluded, and
    # counted in the quality warnings.
    max_plausible_speed_kph: float = 90.0
    # Segments slower than this imply a vehicle at walking pace for the whole
    # segment; nearly always a duplicated timestamp.
    min_plausible_speed_kph: float = 1.0
    # Include segments whose duration was interpolated rather than measured.
    # On by default: excluding them leaves holes in the network map. The share
    # is always reported, so the map states its own confidence either way.
    include_imputed: bool = True
    # How many segments to list in the slowest-segments table and chart.
    slowest_n: int = 20
    # Only report a route/interval cell when at least this many segments back it.
    min_segments_per_cell: int = 1


class SpeedDelayEngine:
    """Compute commercial speed and delay from an AnalysisContext."""

    ID = "speed_delay"
    TITLE = "Commercial speed and delay"

    def __init__(self, context, config: Optional[SpeedDelayConfig] = None):
        self.ctx = context
        self.config = config or SpeedDelayConfig()

    # ---- main entry point --------------------------------------------------

    def run(self) -> AnalysisResult:
        result = AnalysisResult(id=self.ID, title=self.TITLE)
        warnings = []

        od = self.ctx.od_stats
        if od is None or od.empty:
            result.quality.warnings.append(
                "transit_od_stats is empty, so no speeds could be calculated."
            )
            return result.stamp(self.ctx.describe_source(), vars(self.config))

        n_input = len(od)
        segments = self._prepare_segments(od, warnings)

        if segments.empty:
            result.quality.warnings.append(
                "No segments passed the plausibility filters. Check the minimum "
                "and maximum speed parameters against the data."
            )
            return result.stamp(self.ctx.describe_source(), vars(self.config))

        # ---- outputs --------------------------------------------------------
        segment_layer = self._segment_layer(segments)
        result.layers["segments"] = segment_layer
        route_summary = self._route_summary(segments)
        # The table carries both the whole-period figures and the same routes
        # split by interval, chosen by a tab. Speeds differ sharply between peak
        # and off-peak, so a reader needs to be able to look at one interval on
        # its own without cross-referencing the heatmap.
        result.tables["route_summary"] = self._combined_table(
            route_summary, segments)
        result.table_docs["route_summary"] = self._route_summary_docs()
        # The route-by-interval pivot feeds the heatmap. It is deliberately NOT
        # added to result.tables: printing the same numbers twice in the report
        # once as a heatmap and once as a wide table adds nothing, and the wide
        # form is unreadable past a handful of intervals. The values still reach
        # the workbook through the chart's own data sheet, and every underlying
        # segment is in the GeoPackage.
        matrix_df = self._route_interval_matrix(segments)

        # ---- charts ---------------------------------------------------------
        # map_from_gdf returns None when there is nothing mappable, so any
        # empty figure is dropped rather than rendering a blank box.
        result.charts.extend(
            c for c in self._charts(route_summary, matrix_df, segments,
                                    segment_layer)
            if c is not None
        )

        # ---- narrative ------------------------------------------------------
        result.notes.extend(self._notes(segments, route_summary))

        result.quality = build_quality(
            output_df=segments,
            input_rows=n_input,
            source_df=segments,
            warnings=warnings,
        )
        return result.stamp(self.ctx.describe_source(), vars(self.config))

    # ---- preparation -------------------------------------------------------

    def _prepare_segments(self, od, warnings) -> pd.DataFrame:
        """Filter and enrich transit_od_stats into an analysis-ready frame.

        transit_od_stats already carries a `speed` column in km/h, but it is
        recomputed here from dist and duration so the result does not depend on
        whichever producer wrote the table, and so the plausibility filters act
        on a value we can trace.
        """
        df = od.copy()

        # Recompute speed from first principles: metres / seconds -> km/h.
        with np.errstate(divide="ignore", invalid="ignore"):
            df["speed_kph"] = np.where(
                (df["duration"] > 0) & df["dist"].notna(),
                (df["dist"] / df["duration"]) * 3.6,
                np.nan,
            )

        before = len(df)
        df = df[df["speed_kph"].notna()].copy()
        if before - len(df):
            warnings.append(
                f"{before - len(df):,} segments had no usable duration and were "
                f"excluded."
            )

        # Plausibility filters.
        implausible = (
            (df["speed_kph"] > self.config.max_plausible_speed_kph) |
            (df["speed_kph"] < self.config.min_plausible_speed_kph)
        )
        if implausible.any():
            warnings.append(
                f"{int(implausible.sum()):,} segments fell outside the plausible "
                f"speed range of {self.config.min_plausible_speed_kph:g} to "
                f"{self.config.max_plausible_speed_kph:g} km/h and were excluded."
            )
            df = df[~implausible].copy()

        # Optionally drop interpolated durations.
        if not self.config.include_imputed and "calc_method" in df.columns:
            keep = df["calc_method"].eq("calculated")
            dropped = int((~keep).sum())
            if dropped:
                warnings.append(
                    f"{dropped:,} segments with interpolated durations were "
                    f"excluded at the user's request."
                )
            df = df[keep].copy()

        # Attach route identity. transit_od_stats is keyed on stops, not routes,
        # so route labels come from the trip stop sequence: a segment belongs to
        # every trip whose consecutive stop pair matches it.
        df = self._attach_routes(df)

        # Delay measures, expressed against the network mean so they are
        # readable without a reference speed being supplied by the user.
        network_mean = df["speed_kph"].mean()
        df["speed_vs_network_kph"] = df["speed_kph"] - network_mean
        df["speed_index"] = df["speed_kph"] / network_mean if network_mean else np.nan

        # Excess running time: seconds lost on this segment relative to
        # covering the same distance at the network mean speed. Positive means
        # the segment is slower than the network average.
        if network_mean and network_mean > 0:
            reference_duration = df["dist"] / (network_mean / 3.6)
            df["excess_seconds_vs_network"] = df["duration"] - reference_duration
        else:
            df["excess_seconds_vs_network"] = np.nan

        return df

    def _attach_routes(self, df: pd.DataFrame) -> pd.DataFrame:
        """Map each (o_id, d_id) segment to the routes that traverse it.

        transit_trip_stops_sequence gives the ordered stops per trip; taking
        each stop and its successor produces the trip's segment list, which is
        joined to transit_trips_view for route identity.

        A segment shared by several routes produces several rows, which is
        correct: the same piece of road is genuinely part of several routes, and
        the route-level summaries need it counted for each.
        """
        tss = self.ctx.trip_stops_sequence
        trips = self.ctx.trips_view

        if tss is None or tss.empty or trips is None or len(trips) == 0:
            df["route_label"] = "unassigned"
            df["direction_id"] = np.nan
            return df

        seq = tss.sort_values(["t_id", "stop_sequence"]).copy()
        seq["next_stop_id"] = seq.groupby("t_id")["stop_id"].shift(-1)
        seq = seq[seq["next_stop_id"].notna()].copy()
        seq["o_id"] = seq["stop_id"].astype(str)
        seq["d_id"] = seq["next_stop_id"].astype(str)

        # Route identity per trip.
        #
        # The label field matters more than it looks. In TfC's schema
        # `route_short` usually carries the MODE (for example "Daladala"), not
        # the service, so labelling by it collapses every route in the city into
        # one row. `route_long` carries the origin-to-destination service name
        # ("Machinga Complex - Nzuguni"), which is what a reader expects to see.
        # The default order therefore puts route_long first, and the user can
        # override it from the algorithm dialog.
        trip_cols = pd.DataFrame({"t_id": pd.to_numeric(trips.get("gid"),
                                                        errors="coerce")})
        for candidate in ("route_long", "trip_short", "route_short", "route_id",
                          "observer_id"):
            if candidate in trips.columns:
                trip_cols[candidate] = trips[candidate].astype(str)
        if "direction_id" in trips.columns:
            trip_cols["direction_id"] = pd.to_numeric(trips["direction_id"],
                                                      errors="coerce")
        if "origin" in trips.columns:
            trip_cols["origin"] = trips["origin"].astype(str)
        if "destination" in trips.columns:
            trip_cols["destination"] = trips["destination"].astype(str)

        label_source = resolve_label_field(trips, self.config.route_label_field)
        if label_source and label_source in trip_cols.columns:
            trip_cols["route_label"] = trip_cols[label_source]
        else:
            trip_cols["route_label"] = trip_cols["t_id"].astype(str)

        keep = ["t_id", "route_label"] + [
            c for c in ("direction_id", "origin", "destination")
            if c in trip_cols.columns
        ]
        seq = seq.merge(trip_cols[keep], on="t_id", how="left")

        # Deduplicate: one row per (segment, route, direction).
        pair_cols = ["o_id", "d_id", "route_label"] + (
            ["direction_id"] if "direction_id" in seq.columns else []
        )
        pairs = seq[pair_cols + [c for c in ("origin", "destination")
                                 if c in seq.columns]].drop_duplicates()

        df = df.copy()
        df["o_id"] = df["o_id"].astype(str)
        df["d_id"] = df["d_id"].astype(str)
        merged = df.merge(pairs, on=["o_id", "d_id"], how="left")
        merged["route_label"] = merged["route_label"].fillna("unassigned")
        return merged

    # ---- outputs -----------------------------------------------------------

    def _segment_layer(self, segments: pd.DataFrame):
        """Styled network layer, one feature per segment and interval.

        Deduplicated back to one row per (segment, interval, vehicle) so the map
        does not draw the same line several times where routes overlap; the
        route labels are collapsed into a single comma-separated column instead.
        """
        import geopandas as gpd

        group_cols = [c for c in ("o_id", "d_id", "interval_id", "interval_name",
                                  "vehicle_name") if c in segments.columns]

        aggregated = segments.groupby(group_cols, dropna=False).agg(
            speed_kph=("speed_kph", "mean"),
            dist_m=("dist", "first"),
            duration_s=("duration", "first"),
            excess_seconds=("excess_seconds_vs_network", "first"),
            speed_index=("speed_index", "first"),
            calc_method=("calc_method", "first"),
            n_samples=("n_samples", "first"),
            route_count=("route_label", "nunique"),
            routes=("route_label", lambda s: ", ".join(sorted(set(s.dropna())))[:250]),
        ).reset_index()

        geometry = segments.drop_duplicates(subset=group_cols)[
            group_cols + ["geometry"]]
        aggregated = aggregated.merge(geometry, on=group_cols, how="left")

        gdf = gpd.GeoDataFrame(aggregated, geometry="geometry",
                               crs=getattr(segments, "crs", "EPSG:4326"))

        # A colour column so the layer reads correctly even before a style is
        # applied. Slow is orange (attention), fast is blue.
        vmin = float(gdf["speed_kph"].quantile(0.05))
        vmax = float(gdf["speed_kph"].quantile(0.95))
        gdf["colour"] = [
            brand.ramp_colour(v, vmin, vmax, brand.SPEED_RAMP)
            for v in gdf["speed_kph"]
        ]
        return gdf

    def _route_summary(self, segments: pd.DataFrame) -> pd.DataFrame:
        """One row per route and direction.

        Distance and duration are reported per route, not summed across the
        survey. Summing every segment across every interval produced figures
        like "1,015 km" for a 30 km route, which is the total surveyed length
        rather than anything a reader can interpret.

        Instead:

        * ``route_length_km`` — each physical segment counted once, so this is
          the length of the route on the ground.
        * ``mean_run_time_min`` — the sum of each segment's mean duration across
          intervals, which is the average end-to-end running time for one trip.
          Built this way rather than by averaging per-interval totals so a route
          that is missing from one interval is not penalised for it.
        * ``route_speed_kph`` — route length over mean run time. Not a mean of
          anything: it is the end-to-end speed of the route, comparable with a
          timetable.
        * ``mean_segment_speed_kph`` — the arithmetic mean of the individual
          segment speeds, as house style requires.
        """
        group_cols = ["route_label"]
        if "direction_id" in segments.columns:
            group_cols.append("direction_id")

        # One row per (route, direction, segment, interval): a segment shared
        # with another route must not be double counted within this route.
        dedupe_cols = group_cols + [c for c in ("o_id", "d_id", "interval_id")
                                    if c in segments.columns]
        unique = segments.drop_duplicates(subset=dedupe_cols)

        # Origin and destination name the ends of the route, which is what a
        # reader uses to place it; the route name alone is not always enough
        # where a service runs under a shared name.
        for col in ("origin", "destination"):
            if col in unique.columns:
                group_cols_extra = None

        summary = unique.groupby(group_cols, dropna=False).agg(
            observation_count=("speed_kph", "size"),
            mean_segment_speed_kph=("speed_kph", "mean"),
            median_segment_speed_kph=("speed_kph", "median"),
            # Named for what they are — the slowest and fastest speed recorded
            # anywhere on the route. "Slowest segment" read as though the column
            # held a segment rather than a speed.
            slowest_speed_kph=("speed_kph", "min"),
            fastest_speed_kph=("speed_kph", "max"),
        ).reset_index()

        # Collapse intervals: one row per physical segment, carrying its mean
        # duration and its distance.
        segment_keys = group_cols + [c for c in ("o_id", "d_id")
                                     if c in unique.columns]
        per_segment = unique.groupby(segment_keys, dropna=False).agg(
            dist_m=("dist", "first"),
            mean_duration_s=("duration", "mean"),
            mean_excess_s=("excess_seconds_vs_network", "mean"),
        ).reset_index()

        route_totals = per_segment.groupby(group_cols, dropna=False).agg(
            segment_count=("dist_m", "size"),
            route_length_m=("dist_m", "sum"),
            mean_run_time_s=("mean_duration_s", "sum"),
            excess_run_time_s=("mean_excess_s", "sum"),
        ).reset_index()

        summary = summary.merge(route_totals, on=group_cols, how="left")

        ends = [c for c in ("origin", "destination") if c in unique.columns]
        if ends:
            lookup = unique.drop_duplicates(subset=group_cols)[group_cols + ends]
            summary = summary.merge(lookup, on=group_cols, how="left")

        summary["route_length_km"] = summary["route_length_m"] / 1000.0
        summary["mean_run_time_min"] = summary["mean_run_time_s"] / 60.0
        summary["excess_run_time_min"] = summary["excess_run_time_s"] / 60.0
        summary["route_speed_kph"] = np.where(
            summary["mean_run_time_s"] > 0,
            (summary["route_length_m"] / summary["mean_run_time_s"]) * 3.6,
            np.nan,
        )

        summary = summary.drop(columns=["route_length_m", "mean_run_time_s",
                                        "excess_run_time_s"])

        # "route_label" is the internal working name; the reader sees
        # "route name", which is what the column actually holds.
        summary = summary.rename(columns={"route_label": "route_name"})

        # Column order: identity, then the route on the ground, then the
        # headline speed a passenger experiences, then the segment-level
        # speed detail, then the evidence base.
        preferred = ["route_name", "direction_id", "origin", "destination",
                     "route_length_km", "route_speed_kph",
                     "mean_segment_speed_kph", "median_segment_speed_kph",
                     "slowest_speed_kph", "fastest_speed_kph",
                     "segment_count", "observation_count"]
        cols = [c for c in preferred if c in summary.columns]
        # Anything not named above keeps its place at the end rather than being
        # dropped, so adding a measure to the engine cannot silently lose it.
        cols += [c for c in summary.columns if c not in cols]
        summary = summary[cols]

        # Alphabetical by route, then by direction, as the default order. The
        # reader can re-sort any column in the report itself.
        sort_cols = [c for c in ("route_name", "direction_id")
                     if c in summary.columns]
        return summary.sort_values(sort_cols).reset_index(drop=True)

    def _combined_table(self, route_summary, segments) -> pd.DataFrame:
        """Whole-period rows and per-interval rows in one filterable table."""
        pooled = route_summary.copy()
        pooled.insert(2, "interval", WHOLE_PERIOD_LABEL)

        per_interval = pd.DataFrame()
        # The segment frame carries the internal working name; the summary uses
        # the reader-facing one.
        segments = segments.rename(columns={"route_label": "route_name"})
        if "interval_name" in segments.columns and "route_name" in segments.columns:
            group_cols = ["route_name"]
            if "direction_id" in segments.columns:
                group_cols.append("direction_id")
            group_cols.append("interval_name")

            dedupe = group_cols + [c for c in ("o_id", "d_id")
                                   if c in segments.columns]
            unique = segments.drop_duplicates(subset=dedupe)
            per_interval = unique.groupby(group_cols, dropna=False).agg(
                observation_count=("speed_kph", "size"),
                mean_segment_speed_kph=("speed_kph", "mean"),
                median_segment_speed_kph=("speed_kph", "median"),
                slowest_speed_kph=("speed_kph", "min"),
                fastest_speed_kph=("speed_kph", "max"),
                route_length_m=("dist", "sum"),
                run_time_s=("duration", "sum"),
                segment_count=("dist", "size"),
            ).reset_index()
            per_interval["route_length_km"] = per_interval["route_length_m"] / 1000.0
            per_interval["mean_run_time_min"] = per_interval["run_time_s"] / 60.0
            per_interval["route_speed_kph"] = np.where(
                per_interval["run_time_s"] > 0,
                (per_interval["route_length_m"] / per_interval["run_time_s"]) * 3.6,
                np.nan)
            display = interval_display_labels(self.ctx.intervals)
            per_interval["interval"] = per_interval["interval_name"].map(
                display).fillna(per_interval["interval_name"])
            per_interval = per_interval.drop(
                columns=["interval_name", "route_length_m", "run_time_s"])

        columns = [c for c in pooled.columns]
        for column in columns:
            if column not in per_interval.columns:
                per_interval[column] = np.nan
        combined = (pd.concat([pooled[columns], per_interval[columns]],
                              ignore_index=True)
                    if not per_interval.empty else pooled[columns])

        rank = {WHOLE_PERIOD_LABEL: -1}
        for i, name in enumerate(interval_display_order(self.ctx.intervals)):
            rank[name] = i
        combined["_r"] = combined["interval"].map(rank).fillna(len(rank))
        sort_cols = [c for c in ("route_name", "direction_id", "_r")
                     if c in combined.columns]
        return combined.sort_values(sort_cols).drop(
            columns="_r").reset_index(drop=True)

    def _route_summary_docs(self) -> dict:
        """Plain-language definition and data source for every summary field.

        Rendered as a collapsible field guide under the table in the report, so
        a reader never has to guess what a column means or which SDI table it
        came from. Keeping it next to the numbers rather than in a separate
        document is the only way it stays true as the analysis changes.
        """
        return {
            "_tabs": {
                "default": "period",
                "labels": {"period": "Whole survey period",
                           "interval": "By time of day"},
                "columns": {},
                "rowfilter": {"column": "interval",
                              "period": WHOLE_PERIOD_LABEL},
                "units": {
                    "default": "minutes",
                    "labels": {"minutes": "Minutes", "seconds": "Seconds"},
                    "columns": ["mean_run_time_min", "excess_run_time_min"],
                },
            },
            "_intro": (
                "<strong>Two levels, chosen by the tab above.</strong> The "
                "whole-period rows pool every interval; the time-of-day rows "
                "split the same routes by interval, so a route that runs freely "
                "off-peak and crawls in the peak can be seen without reading it "
                "off the heatmap."
                "<br><br>"
                "One row per route and direction. Speeds come from "
                "<code>transit_od_stats</code>, which stores the distance and "
                "travel time of every stop-to-stop segment for each time "
                "interval. Route names and directions come from "
                "<code>transit_trips_view</code>, and segments are matched to "
                "routes through <code>transit_trip_stops_sequence</code>. Rows "
                "are listed alphabetically by route, then by direction."
            ),
            "route_name": (
                "Service name, taken from <code>route_long</code> in "
                "<code>transit_trips_view</code> unless another field was "
                "chosen in the algorithm dialog."
            ),
            "direction_id": (
                "Direction of travel, from <code>transit_trips_view</code>. The "
                "two directions of a route are reported separately because they "
                "often differ in both length and congestion."
            ),
            "mean_segment_speed_kph": (
                "Arithmetic mean of the speeds of the individual segments making "
                "up the route, across all time intervals. Each segment speed is "
                "its distance divided by its travel time, both from "
                "<code>transit_od_stats</code>. Every segment counts equally, "
                "regardless of how long it is."
            ),
            "route_speed_kph": (
                "Route length divided by average end-to-end run time. This is "
                "the speed a passenger experiences over a whole trip, and it is "
                "the figure comparable with a timetable. It sits below the mean "
                "segment speed wherever time is lost at a few slow points rather "
                "than evenly along the route, so a large gap between the two "
                "columns is itself a delay signal."
            ),
            "median_segment_speed_kph": (
                "Middle value of the segment speeds. Compare it with the mean: a "
                "much lower mean indicates a few very slow segments dragging the "
                "average down."
            ),
            "slowest_speed_kph": (
                "The lowest speed recorded on any segment of the route."
            ),
            "fastest_speed_kph": (
                "The highest speed recorded on any segment of the route."
            ),
            "origin": (
                "Name of the route's starting terminal, from "
                "<code>transit_trips_view</code>."
            ),
            "destination": (
                "Name of the route's ending terminal. With the origin it places "
                "a service that the route name alone may not identify."
            ),
            "route_length_km": (
                "Length of the route on the ground, adding up each physical "
                "segment once from the <code>dist</code> field of "
                "<code>transit_od_stats</code>. It is slightly shorter than the "
                "full trip geometry because it runs from the first surveyed stop "
                "to the last, excluding any tail beyond them."
            ),
            "mean_run_time_min": (
                "Average time to run the route end to end, built by adding up "
                "each segment's mean travel time across the intervals in which "
                "it was observed. Constructed this way rather than by averaging "
                "whole-route times, so a route missing from one interval is not "
                "penalised for it."
            ),
            "excess_run_time_min": (
                "Minutes lost per trip compared with covering the same distance "
                "at the network-wide mean speed. Positive means the route is "
                "slower than the network average; negative means faster."
            ),
            "segment_count": (
                "Number of distinct stop-to-stop segments making up the route."
            ),
            "observation_count": (
                "Number of segment-and-interval combinations behind this row, "
                "that is, the size of the evidence base. Some of these are "
                "interpolated rather than measured; the split is reported in the "
                "data confidence note at the top of this report."
            ),
        }

    def _route_interval_matrix(self, segments: pd.DataFrame) -> pd.DataFrame:
        """Route x interval mean speed — the Dodoma figure 26 pattern.

        Columns come out in chronological interval order, not alphabetical,
        because "Evening peak" would otherwise sort before "Morning peak".
        """
        if "interval_name" not in segments.columns:
            return pd.DataFrame()

        counts = segments.groupby(["route_label", "interval_name"]).size()
        pivot = segments.pivot_table(
            index="route_label", columns="interval_name",
            values="speed_kph", aggfunc="mean",
        )

        # Suppress thinly-evidenced cells.
        if self.config.min_segments_per_cell > 1:
            for (route, interval), count in counts.items():
                if (count < self.config.min_segments_per_cell
                        and route in pivot.index and interval in pivot.columns):
                    pivot.loc[route, interval] = np.nan

        # Chronological column order from transit_intervals.
        iv = interval_table(self.ctx.intervals, active_only=False)
        if not iv.empty and "interval_name" in iv.columns:
            order = [n for n in iv["interval_name"].tolist() if n in pivot.columns]
            order += [c for c in pivot.columns if c not in order]
            pivot = pivot[order]

        pivot = pivot.round(2)
        pivot.index.name = "route"
        return pivot.reset_index()

    # ---- charts and narrative ---------------------------------------------

    def _speed_map(self, segment_layer):
        """Network map of segment speed, filterable by time of day.

        The segment layer holds one row per segment AND interval. Rather than
        dissolving that away, the whole thing is handed to the map builder with
        `group_cols` naming the geometry and `filter_col` naming the interval:
        the map then draws one line per physical segment carrying a value for
        every interval, and the dropdown switches between them. Colour classes
        are computed once across all intervals pooled, so the same colour means
        the same speed whichever interval is displayed.
        """
        import geopandas as gpd

        keys = [c for c in ("o_id", "d_id") if c in segment_layer.columns]
        if not keys or "interval_name" not in segment_layer.columns:
            # No interval labels: fall back to a single dissolved map.
            aggregated = segment_layer.groupby(keys, dropna=False).agg(
                speed_kph=("speed_kph", "mean"),
                routes=("routes", "first"),
            ).reset_index()
            geometry = segment_layer.drop_duplicates(subset=keys)[keys + ["geometry"]]
            mapped = gpd.GeoDataFrame(aggregated.merge(geometry, on=keys, how="left"),
                                      geometry="geometry", crs=segment_layer.crs)
            return map_from_gdf(
                mapped, value_col="speed_kph",
                title="Commercial speed by network segment",
                value_label="Speed (km/h)", unit="km/h",
                label_cols=["routes"], ramp=list(brand.SPEED_RAMP_TRAFFIC),
                classes=5,
                caption=("Each line is one stop-to-stop segment, coloured by "
                         "mean speed. Red is slow, green is fast."),
            )

        # Chronological interval order for the dropdown, with each label
        # carrying the interval name and its window: projects routinely define a
        # weekday and a weekend interval that share the same clock times, and a
        # label showing only one of the two cannot tell them apart.
        display = interval_display_labels(self.ctx.intervals)
        segment_layer = segment_layer.assign(
            interval_label=segment_layer["interval_name"].map(display).fillna(
                segment_layer["interval_name"]))
        order = interval_display_order(self.ctx.intervals) or None

        return map_from_gdf(
            segment_layer,
            value_col="speed_kph",
            title="Commercial speed by network segment",
            value_label="Speed (km/h)",
            unit="km/h",
            label_cols=["routes"],
            ramp=list(brand.SPEED_RAMP_TRAFFIC),
            classes=5,
            filter_col="interval_label",
            group_cols=keys,
            filter_order=order,
            filter_label="Time of day",
            all_label="All intervals",
            caption=("Each line is one stop-to-stop segment. Red is slow and "
                     "green is fast, on a scale fixed across all intervals so "
                     "colours are comparable between them. Use the time-of-day "
                     "selector to switch interval; segments that do not operate "
                     "in the selected interval are hidden."),
        )

    def _charts(self, route_summary, matrix_df, segments, segment_layer=None) -> list:
        """Figures in reading order: where, then when, then which.

        The map answers "where is the network slow", the heatmap answers "and at
        what time of day", and the ranked bar chart answers "which routes are
        worst overall". That is the order a reader works through the question in,
        so it is the order the report presents.
        """
        charts = []

        # 1. Where. Speeds averaged across intervals so each physical segment
        # draws once rather than once per interval.
        if segment_layer is not None and len(segment_layer):
            charts.append(self._speed_map(segment_layer))

        # 2. When.
        if matrix_df is not None and not matrix_df.empty and len(matrix_df.columns) > 1:
            trimmed = matrix_df.head(28)
            col_labels = [c for c in trimmed.columns if c != "route"]
            values = []
            for _, row in trimmed.iterrows():
                values.append([
                    None if pd.isna(row[c]) else float(row[c]) for c in col_labels
                ])
            charts.append(Matrix(
                title="Mean commercial speed by route and time of day (km/h)",
                row_labels=[str(v) for v in trimmed["route"]],
                col_labels=[str(c) for c in col_labels],
                values=values,
                value_label="km/h",
                # Same five-step performance scale as the map, so a colour means
                # the same speed on both figures.
                ramp=list(brand.PERFORMANCE_RAMP),
                caption=("Warmer cells indicate slower operation. Blank cells "
                         "mean the route does not operate in that interval."),
            ))

        # 3. Which.
        if not route_summary.empty:
            # The summary table is ordered alphabetically, so the ranking is
            # applied here rather than inherited from it.
            slowest = route_summary.sort_values("route_speed_kph").head(20)
            labels = []
            for _, row in slowest.iterrows():
                label = str(row["route_name"])
                if "direction_id" in slowest.columns and pd.notna(row.get("direction_id")):
                    label += f" (dir {int(row['direction_id'])})"
                labels.append(label)
            charts.append(BarChart(
                title="Slowest routes by end-to-end route speed (km/h)",
                labels=labels,
                values=[float(v) for v in slowest["route_speed_kph"]],
                value_label="Route speed (km/h)",
                caption=("Routes are ranked from slowest to fastest by route "
                         "speed, which is route length divided by average "
                         "end-to-end run time. This is the speed a passenger "
                         "experiences over the whole trip, so it sits below the "
                         "mean of the individual segment speeds wherever time "
                         "is lost at a few slow points."),
            ))

        return charts

    def _notes(self, segments: pd.DataFrame, route_summary: pd.DataFrame) -> list:
        """Narrative lines, TfC house style: sentence case, UK English, no
        contractions, numbers formatted per the style guide."""
        notes = []
        mean_speed = segments["speed_kph"].mean()
        notes.append(
            f"The network operates at a mean segment speed of "
            f"{brand.fmt_number(mean_speed, 1)} km/h across "
            f"{len(segments):,} route segments."
        )

        if "interval_name" in segments.columns:
            by_interval = segments.groupby("interval_name")["speed_kph"].mean()
            if len(by_interval) > 1:
                slowest_interval = by_interval.idxmin()
                fastest_interval = by_interval.idxmax()
                notes.append(
                    f"Operation is slowest during {slowest_interval} at "
                    f"{brand.fmt_number(by_interval.min(), 1)} km/h and fastest "
                    f"during {fastest_interval} at "
                    f"{brand.fmt_number(by_interval.max(), 1)} km/h, a difference "
                    f"of {brand.fmt_number(by_interval.max() - by_interval.min(), 1)} "
                    f"km/h."
                )

        if not route_summary.empty and route_summary["mean_segment_speed_kph"].notna().any():
            # Find the slowest route explicitly. The summary table is ordered
            # alphabetically, so taking the first row would name whichever
            # service sorts first rather than the slowest one.
            worst = route_summary.loc[
                route_summary["mean_segment_speed_kph"].idxmin()]
            notes.append(
                f"Route {worst['route_name']} records the lowest mean segment "
                f"speed at {brand.fmt_number(worst['mean_segment_speed_kph'], 1)} "
                f"km/h, against an end-to-end route speed of "
                f"{brand.fmt_number(worst['route_speed_kph'], 1)} km/h over a "
                f"route length of "
                f"{brand.fmt_number(worst['route_length_km'], 1)} km."
            )

        return notes
