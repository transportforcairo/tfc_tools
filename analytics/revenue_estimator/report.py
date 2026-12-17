"""tfc_tools.analytics.revenue_estimator.report

Reporting layer for the Trip and Route Revenue Estimator.

Like the Flow reporter, this reads back the GeoPackage the estimator has
already written rather than recomputing anything, so the numbers in the report
are by construction the numbers in the data and a working estimator is left
untouched.

Input
-----
`revenue_route_direction_summary` — one row per route direction, in **wide**
form: six identifying columns, four whole-period columns, and then five columns
for every time interval:

    headway_secs__<interval>, vehicle_trips__<interval>,
    sample_avg_trip_revenue__<interval>, interval_revenue__<interval>,
    active__<interval>

Why the table is reshaped
-------------------------
On a six-interval network that is forty-one columns, and it grows by five for
every interval a project adds. A forty-one column table cannot be read on a
page: the reader scrolls sideways looking for one interval's figures among the
rest, and no filter can help because each interval lives in different columns
rather than different rows.

It is therefore unpivoted to long form — one row per route direction per
interval, plus a whole-period row — which is the shape every other analytic in
the suite uses. That makes the interval a value rather than part of a column
name, so the same tab and checklist controls work here as everywhere else, and
the table stays eleven columns wide whether a project has three intervals or
thirty.
"""

from __future__ import annotations

import logging

import re
from typing import Optional

import numpy as np
import pandas as pd

from ..core.result import AnalysisResult, QualityFlags
from ..core.scaling import interval_display_labels, interval_display_order
from ..export import brand

_LOG = logging.getLogger(__name__)


SUMMARY_LAYER = "revenue_route_direction_summary"
# Fixed query text (no string building): the layer name is a constant.
_SUMMARY_SQL = 'SELECT * FROM "revenue_route_direction_summary"'

# Label for the rows that describe a whole day rather than one interval.
WHOLE_PERIOD_LABEL = "Whole survey period"

# Label for the rows that combine a route's directions into one line.
ROUTE_TOTAL_LABEL = "Both directions combined"

# The wide columns, and the long column each becomes.
INTERVAL_PREFIXES = {
    "headway_secs__": "headway_secs",
    "vehicle_trips__": "vehicle_trips",
    "sample_avg_trip_revenue__": "avg_trip_revenue",
    "interval_revenue__": "interval_revenue",
    "active__": "interval_active",
}

IDENTITY_COLUMNS = ["route_name", "route_id", "direction_id", "origin",
                    "destination", "vehicle_name", "full_fare"]


class RevenueReport:
    """Build an AnalysisResult from the Revenue Estimator's own output."""

    ID = "revenue_estimation"
    TITLE = "Trip and route revenue estimation"

    def __init__(self, gpkg_path: str, intervals: Optional[pd.DataFrame] = None,
                 trips: Optional[pd.DataFrame] = None,
                 route_label_field: str = "auto", feedback=None):
        self.gpkg_path = gpkg_path
        # transit_trips_view, so the route identifier the estimator records can
        # be resolved to the service name a reader recognises.
        self.trips = trips
        self.route_label_field = route_label_field
        # transit_intervals, where available, so interval labels carry their
        # clock times and sort chronologically as in every other report.
        self.intervals = intervals
        self.feedback = feedback

    def log(self, message: str) -> None:
        if self.feedback is not None:
            try:
                self.feedback.pushInfo(message)
            except Exception as exc:  # feedback object gone (e.g. task cancelled)
                _LOG.debug("Could not write to the QGIS feedback: %s", exc)

    # ---- main entry point --------------------------------------------------

    def run(self) -> AnalysisResult:
        import sqlite3

        result = AnalysisResult(id=self.ID, title=self.TITLE)
        warnings: list = []

        try:
            with sqlite3.connect(self.gpkg_path) as conn:
                wide = pd.read_sql_query(_SUMMARY_SQL, conn)
        except Exception as exc:
            result.quality.warnings.append(
                f"Could not read '{SUMMARY_LAYER}' from the revenue output: "
                f"{exc}"
            )
            return result.stamp(self.gpkg_path, {})

        if wide is None or wide.empty:
            result.quality.warnings.append(
                "The revenue output contains no route directions, so there is "
                "nothing to report."
            )
            return result.stamp(self.gpkg_path, {})

        wide = self._name_routes(wide, warnings)
        by_route, long = self._to_long(wide, warnings)

        # Two tables rather than three tabs on one. The route-level view answers
        # a different question from the directional detail — what a service
        # earns, as against how those earnings break down — and it carries a
        # different set of columns. Folding it into the same table meant most
        # of its columns were blank or repeated.
        result.tables["revenue_by_route"] = by_route
        result.table_docs["revenue_by_route"] = self._route_docs()
        result.tables["revenue_by_direction"] = long
        result.table_docs["revenue_by_direction"] = self._docs()
        result.method_note = self._method_note(wide)
        result.notes.extend(self._notes(wide, long))

        graded = int((wide.get("sample_trip_count", pd.Series(dtype=float))
                      .fillna(0) > 0).sum())
        result.quality = QualityFlags(
            n_input_rows=int(len(wide)),
            n_output_rows=int(len(long)),
            method_counts={
                "calculated": graded,
                "insufficient_samples": int(len(wide) - graded),
            },
            warnings=warnings,
        )
        return result.stamp(f"Revenue output {self.gpkg_path}",
                            {"source_layer": SUMMARY_LAYER})

    def _name_routes(self, wide: pd.DataFrame, warnings: list) -> pd.DataFrame:
        """Replace the route identifier with the service name.

        The estimator records `route_id` as it appears in
        `transit_trips_view`, which is an identifier rather than a name. A
        reader cannot place a route from it, so it is resolved against the same
        table the estimator read, using the shared label rule — route_long
        first, because route_short usually carries the mode.
        """
        from ..core.labels import resolve_label_field

        wide = wide.copy()
        if self.trips is None or len(self.trips) == 0:
            warnings.append(
                "transit_trips_view was unavailable, so routes are identified "
                "by their identifier rather than their name."
            )
            wide["route_name"] = wide.get("route_id")
            return wide

        label_source = resolve_label_field(self.trips, self.route_label_field)
        if label_source is None or "route_id" not in self.trips.columns:
            wide["route_name"] = wide.get("route_id")
            return wide

        lookup = (self.trips[["route_id", label_source]]
                  .dropna(subset=["route_id"])
                  .drop_duplicates(subset="route_id"))
        names = dict(zip(lookup["route_id"].astype(str),
                         lookup[label_source].astype(str)))
        wide["route_name"] = wide["route_id"].astype(str).map(names)
        unresolved = int(wide["route_name"].isna().sum())
        if unresolved:
            warnings.append(
                f"{unresolved:,} route directions could not be matched to a "
                f"name in transit_trips_view and are shown by identifier."
            )
        wide["route_name"] = wide["route_name"].fillna(
            wide["route_id"].astype(str))
        return wide

    # ---- reshaping ---------------------------------------------------------

    def _to_long(self, wide: pd.DataFrame, warnings: list) -> pd.DataFrame:
        """Unpivot the per-interval columns into rows."""
        identity = [c for c in IDENTITY_COLUMNS if c in wide.columns]

        # Discover the intervals from the column names rather than assuming a
        # fixed set, so a project with different intervals needs no change.
        interval_names = []
        for column in wide.columns:
            for prefix in INTERVAL_PREFIXES:
                if column.startswith(prefix):
                    name = column[len(prefix):]
                    if name not in interval_names:
                        interval_names.append(name)
        if not interval_names:
            warnings.append(
                "The summary carries no per-interval columns, so only the "
                "whole-period figures are reported."
            )

        display = interval_display_labels(self.intervals)

        frames = []
        for name in interval_names:
            block = wide[identity].copy()
            block["interval"] = display.get(name, name)
            for prefix, target in INTERVAL_PREFIXES.items():
                column = f"{prefix}{name}"
                block[target] = (pd.to_numeric(wide[column], errors="coerce")
                                 if column in wide.columns else np.nan)
            frames.append(block)

        detail = (pd.concat(frames, ignore_index=True) if frames
                  else pd.DataFrame(columns=identity + ["interval"]))
        if not detail.empty:
            # An interval a route does not operate in carries no revenue and is
            # dropped, rather than filling the table with empty rows.
            detail = detail[~(detail["vehicle_trips"].isna()
                              & detail["interval_revenue"].isna())]
            detail["headway_min"] = detail["headway_secs"] / 60.0
            detail = detail.drop(columns=["headway_secs"])

        whole = wide[identity].copy()
        whole["interval"] = WHOLE_PERIOD_LABEL
        for source, target in (("sample_trip_count", "sample_trip_count"),
                               ("sample_total_board", "sample_total_board"),
                               ("sample_avg_trip_revenue", "avg_trip_revenue"),
                               ("daily_estimated_revenue", "daily_revenue"),
                               ("active_interval_count", "active_intervals")):
            if source in wide.columns:
                whole[target] = pd.to_numeric(wide[source], errors="coerce")

        # ---- route level: the two directions combined --------------------
        # A route's earnings are what an operator or a regulator asks about;
        # the directional split is an operational detail below that. Revenue
        # and survey counts add across directions because they are totals;
        # revenue per trip is averaged, because adding an average of one
        # direction to an average of the other would be meaningless.
        route_level = pd.DataFrame()
        if "route_name" in wide.columns and "daily_revenue" in whole.columns:
            grouped = whole.groupby("route_name", dropna=False)
            route_level = grouped.agg(
                vehicle_name=("vehicle_name", "first"),
                full_fare=("full_fare", "first"),
                daily_revenue=("daily_revenue", "sum"),
                sample_trip_count=("sample_trip_count", "sum"),
                sample_total_board=("sample_total_board", "sum"),
            ).reset_index()
            route_level = route_level.sort_values(
                "daily_revenue", ascending=False).reset_index(drop=True)

        columns = ["route_name", "direction_id", "origin", "destination",
                   "vehicle_name", "interval", "full_fare", "headway_min",
                   "vehicle_trips", "avg_trip_revenue", "interval_revenue",
                   "daily_revenue", "sample_trip_count", "sample_total_board",
                   "active_intervals"]
        frames = [f for f in (whole, detail) if not f.empty]
        for frame in frames:
            for column in columns:
                if column not in frame.columns:
                    frame[column] = np.nan

        combined = pd.concat([f[columns] for f in frames], ignore_index=True)

        rank = {WHOLE_PERIOD_LABEL: -1}
        for i, name in enumerate(interval_display_order(self.intervals)):
            rank[name] = i
        combined["_r"] = combined["interval"].map(rank).fillna(len(rank))
        sort_cols = [c for c in ("route_name", "_r", "direction_id")
                     if c in combined.columns]
        combined = combined.sort_values(sort_cols).drop(
            columns="_r").reset_index(drop=True)
        return route_level, combined

    # ---- narrative and documentation ---------------------------------------

    def _notes(self, wide, long) -> list:
        notes = []
        notes.append(
            f"Revenue was estimated for {len(wide):,} route directions."
        )

        if "daily_estimated_revenue" in wide.columns:
            daily = pd.to_numeric(wide["daily_estimated_revenue"],
                                  errors="coerce")
            if daily.notna().any():
                top = wide.loc[daily.idxmax()]
                notes.append(
                    f"Estimated daily revenue across the network totals "
                    f"{brand.fmt_number(daily.sum(), 0)}, of which the highest "
                    f"single route direction is {top.get('route_id')} "
                    f"(direction {int(top.get('direction_id'))}) at "
                    f"{brand.fmt_number(daily.max(), 0)}."
                )
                # Concentration is the finding a revenue table is usually read
                # for, and it is not visible from the rows themselves.
                ordered = daily.dropna().sort_values(ascending=False)
                if len(ordered) >= 5 and ordered.sum() > 0:
                    share = ordered.head(5).sum() / ordered.sum() * 100
                    notes.append(
                        f"The five highest-earning route directions account for "
                        f"{brand.fmt_percent(share)} of estimated network "
                        f"revenue."
                    )

        if "sample_trip_count" in wide.columns:
            samples = pd.to_numeric(wide["sample_trip_count"], errors="coerce")
            thin = int((samples.fillna(0) < 3).sum())
            notes.append(
                f"Estimates rest on a median of "
                f"{brand.fmt_number(samples.median(), 0)} surveyed trips per "
                f"route direction."
                + (f" {thin} route directions were surveyed fewer than three "
                   f"times, so their figures should be treated as indicative."
                   if thin else "")
            )

        return notes

    def _method_note(self, wide) -> dict:
        return {
            "title": "How to read this report",
            "body": (
                "<strong>Revenue is estimated, not counted.</strong> The "
                "estimator observes what passengers actually paid on surveyed "
                "trips, averages that to a revenue per vehicle trip, and "
                "multiplies by the number of vehicle trips each interval "
                "supports at the surveyed headway. No fare box is read and no "
                "operator accounts are used, so these are modelled figures for "
                "a typical day rather than a record of money taken."
                "<br><br>"
                "<strong>Two levels, chosen by the tab above the table.</strong> "
                "The whole-period rows carry the daily estimate and the survey "
                "counts behind it. The time-of-day rows break the same route "
                "directions down by interval, showing the headway, the vehicle "
                "trips it supports, the average revenue per trip observed in "
                "that interval, and the revenue that produces."
                "<br><br>"
                "<strong>The estimator writes this table with five columns per "
                "interval.</strong> On a six-interval network that is over "
                "forty columns, which cannot be read across a page. Here the "
                "intervals are rows instead, so the same filters work as in "
                "every other report and the table stays the same width however "
                "many intervals a project defines."
                "<br><br>"
                "<strong>Sample size governs confidence.</strong> A route "
                "direction surveyed twice carries the same column headings as "
                "one surveyed twelve times and deserves far less weight; the "
                "surveyed trip count is in the table for exactly that reason."
            ),
            "rows": [],
            "sources": [
                "Figures are produced by the TfC Tools Trip and Route Revenue "
                "Estimator from observed onboard fare payments and surveyed "
                "headways. This report describes that output rather than "
                "recomputing it.",
            ],
        }

    def _route_docs(self) -> dict:
        return {
            "_tabs": {
                # Route and vehicle type. Nothing else at this level is worth
                # narrowing by, and extra controls would suggest there is.
                "filter_priority": ["route_name", "vehicle_name"],
                "force_filters": ["vehicle_name"],
                "search_filters": ["route_name", "vehicle_name"],
                "max_filters": 2,
                "headings": {
                    "route_name": "Route",
                    "daily_revenue": "Daily estimated revenue",
                },
            },
            "_intro": (
                "<strong>What each route earns in a day, both directions "
                "combined.</strong> Revenue and the survey counts behind it are "
                "summed across the two directions, because they are totals. "
                "Ordered by estimated revenue, so the network's earners are at "
                "the top."
                "<br><br>"
                "Average revenue per trip is deliberately absent here: it is a "
                "property of a single direction's trips, and averaging one "
                "direction's average with the other's would produce a figure "
                "that describes nothing. It is in the table below, at the level "
                "where it means something."
            ),
            "route_name": (
                "Service name, resolved from <code>transit_trips_view</code> "
                "against the route identifier the estimator records."
            ),
            "vehicle_name": "Vehicle type operating the service.",
            "full_fare": "The full fare recorded for the service.",
            "daily_revenue": (
                "Estimated revenue for a whole day across both directions, "
                "being each direction's interval estimates summed."
            ),
            "sample_trip_count": (
                "Number of surveyed trips behind the estimate, across both "
                "directions. The best guide to how much weight the row "
                "deserves."
            ),
            "sample_total_board": (
                "Total boardings observed across the surveyed trips."
            ),
        }

    def _docs(self) -> dict:
        return {
            "_tabs": {
                "default": "period",
                "labels": {"period": "By direction",
                           "interval": "By time of day"},
                # Columns that only mean something at one level are shown at
                # that level alone: a headway belongs to an interval, a
                # surveyed trip count to the whole survey, and a direction
                # count only to a row that has combined the directions.
                "columns": {
                    "period": ["daily_revenue", "active_intervals",
                               "sample_trip_count", "sample_total_board"],
                    "interval": ["headway_min", "vehicle_trips",
                                 "interval_revenue"],
                },
                "rowfilter": {"column": "interval",
                              "period": WHOLE_PERIOD_LABEL},
                "units": {
                    "default": "minutes",
                    "labels": {"minutes": "Minutes", "seconds": "Seconds"},
                    "columns": ["headway_min"],
                },
                "headings": {
                    "route_name": "Route",
                    "daily_revenue": "Daily estimated revenue",
                    "interval_revenue": "Estimated revenue in interval",
                    "avg_trip_revenue": "Average revenue per trip",
                    "vehicle_trips": "Vehicle trips in interval",
                },
                # Route first, then direction, then interval, with the vehicle
                # type last before the free-text search.
                "filter_priority": ["route_name", "direction_id", "interval",
                                    "vehicle_name"],
                # The vehicle-type filter is always offered, even where a city
                # runs a single type. A control that appears in one project's
                # report and not another's reads as a fault rather than as a
                # property of the data.
                "force_filters": ["vehicle_name"],
                # Search boxes on the long-tailed controls, and on vehicle type
                # so it looks the same in a city with one operator as in one
                # with twenty.
                "search_filters": ["route_name", "vehicle_name", "interval"],
                "max_filters": 4,
                # The interval column drives the tabs, but on the time-of-day
                # level it is also the most useful thing in the row, so it is
                # shown there rather than hidden as plumbing.
                "show_tab_column_on": "interval",
                "max_rows": 1500,
            },
            "_intro": (
                "<strong>Three levels, chosen by the tab above.</strong>"
                "<br><br>"
                "<strong>By route</strong> combines a route's two directions "
                "into one line. Revenue and survey counts are summed across "
                "the directions, because they are totals; revenue per trip is "
                "averaged, because adding one direction's average to the "
                "other's would mean nothing. This is the level to read when "
                "the question is what a route earns."
                "<br><br>"
                "<strong>By direction</strong> gives each direction its own "
                "daily estimate. Directions of the same route often differ "
                "markedly, so this is where an imbalance shows."
                "<br><br>"
                "<strong>By time of day</strong> breaks each direction down by "
                "interval, showing the headway, the vehicle trips it supports, "
                "and the revenue that produces."
                "<br><br>"
                "Reshaped from the estimator's output, where every interval "
                "occupies five separate columns."
            ),
            "route_name": (
                "Service name, resolved from <code>transit_trips_view</code> "
                "against the route identifier the estimator records."
            ),
            "direction_id": "Direction of travel.",
            "origin": "Terminal the direction starts from.",
            "destination": "Terminal the direction ends at.",
            "vehicle_name": (
                "Vehicle type operating the service. Revenue depends on it "
                "through both capacity and fare."
            ),
            "interval": (
                "The time interval the row describes, or the whole survey "
                "period for the daily rows."
            ),
            "full_fare": "The full fare recorded for the service.",
            "headway_min": (
                "Mean surveyed headway in the interval. This is what sets how "
                "many vehicle trips the interval supports, and so how the "
                "observed revenue per trip scales up."
            ),
            "vehicle_trips": (
                "Vehicle trips the interval supports, being its length divided "
                "by the headway. A total for the window, not a rate."
            ),
            "avg_trip_revenue": (
                "Mean revenue observed on a surveyed trip. On the whole-period "
                "rows this pools every surveyed trip; on the interval rows it "
                "uses only trips surveyed in that interval."
            ),
            "interval_revenue": (
                "Estimated revenue in the interval: average revenue per trip "
                "multiplied by the vehicle trips the interval supports."
            ),
            "daily_revenue": (
                "Estimated revenue for a whole day, being the interval "
                "estimates summed. On the by-route rows it is also summed "
                "across the two directions."
            ),
            "sample_trip_count": (
                "Number of surveyed trips behind the estimate. The single most "
                "important guide to how much weight a row deserves — a route "
                "surveyed twice carries the same headings as one surveyed "
                "twelve times."
            ),
            "sample_total_board": (
                "Total boardings observed across the surveyed trips."
            ),
            "active_intervals": (
                "Number of intervals in which the service is recorded as "
                "operating."
            ),

        }
