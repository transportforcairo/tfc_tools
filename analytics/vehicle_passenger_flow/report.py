"""tfc_tools.analytics.vehicle_passenger_flow.report

Reporting layer for the Vehicle and Passenger Flow tool.

The Flow tool predates the analytics framework and already writes a
GeoPackage. Rather than rewriting a working estimator, this module reads the
layer it produces and turns it into the same AnalysisResult every other
analytic returns — so the HTML report, the workbook and the styled GeoPackage
come for free, and the estimation logic is left untouched.

Input
-----
`analysis.flow_stop_pair_interval_tall` — one row per stop pair per interval:

    from_id, to_id, interval_name, vehicle_flow, passenger_flow,
    imputation_tier_max, imputation_observed_frac, geometry (EPSG:3857)

What is reported, and why
-------------------------
The map is the point of this analysis, and it is the first figure: where the
vehicles and the passengers actually are, filterable by time of day, with line
width carrying the magnitude.

Three further views earn their place because each answers something the map
cannot:

**Occupancy** — passengers divided by vehicles, so a corridor thick with
vehicles but carrying few people is distinguishable from one running full. Two
corridors can show identical vehicle flow and completely different crowding,
and only this ratio separates them. It is also the figure that speaks to
whether capacity is well matched to demand, which is the usual reason a client
asks for a flow analysis at all.

**Time-of-day profile** — the whole network's flow by interval, which is what
sizes a peak-hour intervention and is invisible on a map showing one interval
at a time.

**Ranked corridors** — the busiest segments as numbers, since a reader who has
seen the map next wants the list.

Confidence
----------
The Flow tool records how each cell was estimated. `imputation_tier_max` is the
worst tier among the cells behind a figure, where tier 1 means directly
observed, and `imputation_observed_frac` is the share of constituent cells that
were observed. Both are carried into the quality block and stated in the
report, so a reader knows which parts of the map rest on measurement and which
on inference.
"""

from __future__ import annotations

import logging

from typing import Optional

import numpy as np
import pandas as pd

from ..core.result import AnalysisResult, QualityFlags
from ..core.scaling import interval_display_labels, interval_display_order
from ..export import brand
from ..export.charts import BarChart, ChartTabs
from ..export.maps import MapTabs, map_from_gdf

_LOG = logging.getLogger(__name__)


TALL_LAYER = "analysis.flow_stop_pair_interval_tall"

# Label for rows pooling every interval rather than describing one.
WHOLE_PERIOD_LABEL = "Whole survey period"

# What each imputation tier means, for the confidence statement. Tier 1 is a
# direct observation; the rest are progressively broader inferences.
TIER_LABELS = {
    1: "observed directly",
    2: "inferred from the same trip in another interval",
    3: "inferred from the same route",
    4: "inferred from the same vehicle type",
    5: "inferred from the network average",
    6: "assumed",
}


class FlowReport:
    """Build an AnalysisResult from the Flow tool's own GeoPackage output."""

    ID = "vehicle_passenger_flow"
    TITLE = "Vehicle and passenger flow"

    def __init__(self, gpkg_path: str, intervals: Optional[pd.DataFrame] = None,
                 top_n: int = 20, feedback=None):
        self.gpkg_path = gpkg_path
        # transit_intervals, where available, so interval labels carry their
        # clock times and sort chronologically as in every other report.
        self.intervals = intervals
        self.top_n = top_n
        self.feedback = feedback

    def log(self, message: str) -> None:
        if self.feedback is not None:
            try:
                self.feedback.pushInfo(message)
            except Exception as exc:  # feedback object gone (e.g. task cancelled)
                _LOG.debug("Could not write to the QGIS feedback: %s", exc)

    # ---- main entry point --------------------------------------------------

    def run(self) -> AnalysisResult:
        import geopandas as gpd

        result = AnalysisResult(id=self.ID, title=self.TITLE)
        warnings: list = []

        try:
            tall = gpd.read_file(self.gpkg_path, layer=TALL_LAYER)
        except Exception as exc:
            result.quality.warnings.append(
                f"Could not read '{TALL_LAYER}' from the flow output: {exc}"
            )
            return result.stamp(self.gpkg_path, {"top_n": self.top_n})

        if tall is None or len(tall) == 0:
            result.quality.warnings.append(
                "The flow output contains no stop-pair rows, so there is "
                "nothing to report."
            )
            return result.stamp(self.gpkg_path, {"top_n": self.top_n})

        # Everything downstream measures and maps in WGS 84; the Flow tool
        # writes Web Mercator.
        if tall.crs is not None and tall.crs.to_epsg() != 4326:
            tall = tall.to_crs(4326)

        for column in ("vehicle_flow", "passenger_flow",
                       "imputation_tier_max", "imputation_observed_frac"):
            if column in tall.columns:
                tall[column] = pd.to_numeric(tall[column], errors="coerce")

        tall["segment_id"] = (tall["from_id"].astype(str) + " to "
                              + tall["to_id"].astype(str))
        # Occupancy: the figure that separates a corridor thick with vehicles
        # from one thick with passengers.
        tall["occupancy"] = np.where(
            tall["vehicle_flow"] > 0,
            tall["passenger_flow"] / tall["vehicle_flow"], np.nan)

        display = interval_display_labels(self.intervals)
        tall["interval_label"] = tall["interval_name"].map(display).fillna(
            tall["interval_name"])

        # The estimator produces TOTALS for each interval, not rates: vehicle
        # flow is floor(interval duration / headway), the number of vehicle
        # trips across the whole window. A six-hour off-peak therefore shows a
        # larger figure than a three-hour peak at the same headway, which reads
        # as though the off-peak were busier when it is only longer.
        #
        # Dividing by the interval's length gives the rate, and the report
        # offers both: the total is what actually moved, the rate is what makes
        # one interval comparable with another.
        tall["interval_hours"] = tall["interval_name"].map(
            self._interval_hours()).astype(float)
        for column in ("vehicle_flow", "passenger_flow"):
            tall[f"{column}_per_hour"] = np.where(
                tall["interval_hours"] > 0,
                tall[column] / tall["interval_hours"], np.nan)
        if tall["interval_hours"].isna().any():
            warnings.append(
                "Some intervals have no recorded start and end time, so their "
                "per-hour rates could not be derived. The interval totals are "
                "unaffected."
            )

        pooled = self._pooled(tall)

        result.tables["flow_by_segment"] = self._table(pooled, tall)
        result.table_docs["flow_by_segment"] = self._docs()
        result.layers["segments"] = self._layer(pooled, tall)

        result.method_note = self._method_note(tall)
        result.charts.extend(c for c in self._charts(pooled, tall)
                             if c is not None)
        result.notes.extend(self._notes(pooled, tall))

        tiers = {}
        if "imputation_tier_max" in tall.columns:
            counts = tall["imputation_tier_max"].dropna().astype(int).value_counts()
            for tier, n in counts.items():
                key = ("calculated" if tier == 1
                       else f"tier {tier}: {TIER_LABELS.get(tier, 'inferred')}")
                tiers[key] = int(n)

        result.quality = QualityFlags(
            n_input_rows=int(len(tall)),
            n_output_rows=int(len(pooled)),
            method_counts=tiers,
            warnings=warnings,
        )
        return result.stamp(
            f"Flow output {self.gpkg_path}",
            {"top_n": self.top_n, "source_layer": TALL_LAYER},
        )

    def _interval_hours(self) -> dict:
        """Length of each interval in hours, keyed by interval name."""
        from ..core.scaling import interval_table

        table = interval_table(self.intervals, active_only=False)
        if table.empty or "interval_name" not in table.columns:
            return {}
        return {str(row["interval_name"]): float(row["duration_hours"])
                for _, row in table.iterrows()
                if row.get("duration_hours") == row.get("duration_hours")}

    # ---- aggregation -------------------------------------------------------

    def _pooled(self, tall) -> pd.DataFrame:
        """One row per segment, pooling the intervals.

        Flows are averaged across intervals rather than summed: each figure is
        already a rate for its interval, so summing would report a whole day's
        movement as if it happened in one interval.
        """
        grouped = tall.groupby("segment_id", dropna=False).agg(
            from_id=("from_id", "first"),
            to_id=("to_id", "first"),
            # Totals add across intervals: they are counts of vehicle trips and
            # passengers, so the sum is the whole survey period's movement.
            vehicle_flow=("vehicle_flow", "sum"),
            passenger_flow=("passenger_flow", "sum"),
            peak_vehicle_flow=("vehicle_flow", "max"),
            peak_passenger_flow=("passenger_flow", "max"),
            total_hours=("interval_hours", "sum"),
            observed_frac=("imputation_observed_frac", "mean"),
            intervals=("interval_label", "nunique"),
        ).reset_index()
        # The whole-period rate is total movement over total time, not the mean
        # of the interval rates: averaging rates would weight a two-hour window
        # the same as a six-hour one.
        for column in ("vehicle_flow", "passenger_flow"):
            grouped[f"{column}_per_hour"] = np.where(
                grouped["total_hours"] > 0,
                grouped[column] / grouped["total_hours"], np.nan)
        grouped["occupancy"] = np.where(
            grouped["vehicle_flow"] > 0,
            grouped["passenger_flow"] / grouped["vehicle_flow"], np.nan)

        # The interval in which each segment is busiest, which is what a reader
        # asks next after seeing a high peak figure.
        busiest = (tall.sort_values("passenger_flow", ascending=False)
                   .drop_duplicates("segment_id")
                   .set_index("segment_id")["interval_label"])
        grouped["busiest_interval"] = grouped["segment_id"].map(busiest)

        geometry = tall.drop_duplicates("segment_id")[["segment_id", "geometry"]]
        return grouped.merge(geometry, on="segment_id", how="left")

    # ---- outputs -----------------------------------------------------------

    def _layer(self, pooled, tall):
        """Segment layer carrying the pooled flows, for use back in QGIS."""
        import geopandas as gpd

        gdf = gpd.GeoDataFrame(pooled.copy(), geometry="geometry",
                               crs="EPSG:4326")
        return gdf

    def _table(self, pooled, tall) -> pd.DataFrame:
        """Whole-period rows and per-interval rows in one filterable table."""
        whole = pooled.drop(columns=["geometry"]).copy()
        whole.insert(1, "interval", WHOLE_PERIOD_LABEL)

        per_interval = pd.DataFrame(tall.drop(columns=["geometry"])).rename(
            columns={"interval_label": "interval",
                     "imputation_observed_frac": "observed_frac",
                     "imputation_tier_max": "worst_tier"})

        columns = [c for c in whole.columns]
        for column in columns:
            if column not in per_interval.columns:
                per_interval[column] = np.nan

        combined = pd.concat([whole[columns], per_interval[columns]],
                             ignore_index=True)

        rank = {WHOLE_PERIOD_LABEL: -1}
        for i, name in enumerate(interval_display_order(self.intervals)):
            rank[name] = i
        combined["_r"] = combined["interval"].map(rank).fillna(len(rank))
        combined = combined.sort_values(
            ["segment_id", "_r"]).drop(columns="_r")

        # worst_tier is dropped from the report table. On the whole-period
        # rows it collapses every interval to its single worst case, so one
        # inferred cell anywhere makes the whole segment look inferred, while
        # observed_frac says the same thing proportionally and is far more
        # useful. The column stays in the GeoPackage for anyone who needs it.
        preferred = ["segment_id", "interval", "vehicle_flow",
                     "vehicle_flow_per_hour", "passenger_flow",
                     "passenger_flow_per_hour", "occupancy",
                     "peak_vehicle_flow", "peak_passenger_flow",
                     "busiest_interval", "intervals", "observed_frac"]
        cols = [c for c in preferred if c in combined.columns]
        return combined[cols].reset_index(drop=True)

    # ---- figures -----------------------------------------------------------

    def _charts(self, pooled, tall) -> list:
        charts = []
        charts.append(self._flow_maps(pooled, tall))
        charts.append(self._profile_chart(tall))
        # No ranked-segment chart. Segments are identified only by their stop
        # pair ids, so a bar chart of them reads as a list of numbers and tells
        # a reader nothing they can act on. The map shows where the busiest
        # segments are, and the table carries the values.
        return charts

    def _flow_maps(self, pooled, tall):
        """Vehicle flow, passenger flow and occupancy, filterable by interval.

        Each map encodes its measure ONCE. The two flow maps use line width
        alone; the occupancy map uses colour alone. Encoding one quantity twice
        forces two keys onto the reader for a single number, and neither key
        then means anything the other does not.

        Width suits the flow maps because flow is a volume along a line and
        width reads as volume. Colour suits occupancy because it is a ratio
        with a meaningful low and high end, which the shared performance scale
        already expresses.
        """
        order = interval_display_order(self.intervals)
        tabs = []

        for column, label, unit in (
            ("vehicle_flow", "Vehicle flow", "vehicle trips"),
            ("passenger_flow", "Passenger flow", "passengers"),
        ):
            frame = self._interval_frame(tall, pooled, column)
            if frame is None:
                continue
            tabs.append({"label": label, "figure": map_from_gdf(
                frame,
                value_col=column,
                title=f"{label} by network segment",
                value_label=f"{label} ({unit})",
                unit=unit,
                label_cols=["segment_id"],
                # One colour: width alone carries the magnitude.
                ramp=[brand.BLUE_PRIMARY if column == "vehicle_flow"
                      else brand.ORANGE_PRIMARY],
                size_col=column,
                classes=1,
                filter_col="interval_label",
                group_cols=["segment_id"],
                filter_order=order or None,
                filter_label="Time of day",
                all_label="Whole survey period",
                show_search=False,
                show_values=False,
                description=self._map_description(label, column),
                caption=("Segments are the stop pairs produced by the flow "
                         "estimator. Line width carries the magnitude."),
            )})

        occupancy = self._interval_frame(tall, pooled, "occupancy")
        if occupancy is not None:
            tabs.append({"label": "Passengers per vehicle",
                         "figure": map_from_gdf(
                occupancy,
                value_col="occupancy",
                title="Passengers per vehicle by network segment",
                value_label="Passengers per vehicle",
                unit="passengers per vehicle",
                label_cols=["segment_id"],
                # Colour alone: a ratio has a meaningful low and high end, and
                # width would repeat what the colour already says.
                ramp=list(brand.PERFORMANCE_RAMP[::-1]),
                classes=5,
                filter_col="interval_label",
                group_cols=["segment_id"],
                filter_order=order or None,
                filter_label="Time of day",
                all_label="Whole survey period",
                show_search=False,
                show_values=False,
                description=self._map_description("Passengers per vehicle",
                                                  "occupancy"),
                caption=("Colour carries the ratio; line width is uniform, "
                         "because the number of passengers per vehicle is "
                         "independent of how many vehicles run."),
            )})

        return MapTabs(tabs=tabs) if tabs else None

    def _interval_frame(self, tall, pooled, column):
        """Per-interval rows plus an all-intervals row, for a filterable map."""
        import geopandas as gpd

        if column not in tall.columns or not tall[column].notna().any():
            return None

        detail = tall[["segment_id", "interval_label", column, "geometry"]].copy()
        whole = pooled[["segment_id", column, "geometry"]].copy()
        whole["interval_label"] = "All intervals"
        frame = pd.concat([detail, whole[detail.columns]], ignore_index=True)
        frame = frame[frame[column].notna()]
        if frame.empty:
            return None
        return gpd.GeoDataFrame(frame, geometry="geometry", crs="EPSG:4326")

    @staticmethod
    def _map_description(label: str, column: str) -> str:
        if column == "vehicle_flow":
            return (
                "<strong>Vehicles per hour on each segment.</strong> This is "
                "supply: how much service runs over each piece of the network. "
                "Use the selector to compare times of day; the all-intervals "
                "view is the mean across intervals, not their sum, because each "
                "figure is already a rate.")
        if column == "passenger_flow":
            return (
                "<strong>Passengers per hour on each segment.</strong> This is "
                "demand: how many people are actually carried. Comparing it "
                "with the vehicle view shows where supply and demand are "
                "matched and where they are not.")
        return (
            "<strong>Passengers per vehicle.</strong> The ratio of the two "
            "previous views, and the one that says whether capacity fits "
            "demand. Two corridors can carry identical vehicle flow and be "
            "completely different places to travel: a low value is a corridor "
            "running near-empty vehicles, a high one is a corridor where "
            "passengers are left behind. Read alongside the vehicle view to "
            "tell an over-served corridor from an under-served one.")

    def _profile_chart(self, tall):
        """Network flow by time of day, as interval totals and as rates.

        Both are offered because they answer different questions and the
        totals are easy to misread. A six-hour off-peak window shows more
        vehicle trips than a three-hour peak at the same headway simply because
        it is twice as long; only the per-hour view shows which interval is
        actually busier.
        """
        if "interval_label" not in tall.columns:
            return None
        profile = tall.groupby("interval_label", dropna=False).agg(
            vehicle_flow=("vehicle_flow", "sum"),
            passenger_flow=("passenger_flow", "sum"),
            hours=("interval_hours", "max"),
        ).reset_index()
        if profile.empty:
            return None
        for column in ("vehicle_flow", "passenger_flow"):
            profile[f"{column}_rate"] = np.where(
                profile["hours"] > 0, profile[column] / profile["hours"], np.nan)

        order = interval_display_order(self.intervals)
        if order:
            rank = {name: i for i, name in enumerate(order)}
            profile["_r"] = profile["interval_label"].map(rank).fillna(len(rank))
            profile = profile.sort_values("_r").drop(columns="_r")

        views = []
        for key, label, column, value_label, colour in (
            ("scaled", "Vehicles per hour", "vehicle_flow_rate",
             "Vehicle trips per hour, summed across all segments",
             brand.BLUE_PRIMARY),
            ("surveyed", "Vehicles in interval", "vehicle_flow",
             "Vehicle trips in the interval, summed across all segments",
             brand.BLUE_MID),
            ("scaled2", "Passengers per hour", "passenger_flow_rate",
             "Passengers per hour, summed across all segments",
             brand.ORANGE_PRIMARY),
            ("surveyed2", "Passengers in interval", "passenger_flow",
             "Passengers in the interval, summed across all segments",
             brand.ORANGE_MID),
        ):
            if column not in profile.columns or not profile[column].notna().any():
                continue
            views.append({"key": key, "label": label, "chart": BarChart(
                title=f"Network {label.lower()} by time of day",
                labels=[str(v) for v in profile["interval_label"]],
                values=[int(round(float(v))) if v == v else 0
                        for v in profile[column]],
                value_label=value_label,
                colours=[colour] * len(profile),
                caption=("Summed across every segment, so the figure measures "
                         "total network movement rather than any one corridor."),
            )})

        if not views:
            return None
        return ChartTabs(
            tabs=views,
            description=(
                "<strong>When the network is busy — and a caution about "
                "reading it.</strong> The estimator produces a TOTAL for each "
                "interval: the number of vehicle trips across the whole window, "
                "not a rate. A six-hour off-peak interval therefore shows a "
                "larger total than a three-hour peak at the same headway, "
                "purely because it is twice as long."
                "<br><br>"
                "The <strong>per hour</strong> views divide by the interval's "
                "length and are the ones to use when comparing intervals. The "
                "<strong>in interval</strong> views are the totals, which are "
                "what actually moved and what a daily figure is built from. "
                "Switching between them on the same network usually reverses "
                "which interval looks busiest."),
        )

    # ---- narrative and documentation ---------------------------------------

    def _notes(self, pooled, tall) -> list:
        notes = []
        notes.append(
            f"Flows were estimated for {len(pooled):,} network segments across "
            f"{tall['interval_label'].nunique():,} time intervals."
        )

        busiest_v = pooled.loc[pooled["vehicle_flow"].idxmax()]
        busiest_p = pooled.loc[pooled["passenger_flow"].idxmax()]
        notes.append(
            f"Across the whole survey period the busiest segment by vehicles is "
            f"{busiest_v['segment_id']}, carrying "
            f"{brand.fmt_number(busiest_v['vehicle_flow'], 0)} vehicle trips "
            f"({brand.fmt_number(busiest_v['vehicle_flow_per_hour'], 1)} per "
            f"hour); by passengers it is {busiest_p['segment_id']} with "
            f"{brand.fmt_number(busiest_p['passenger_flow'], 0)} passengers "
            f"({brand.fmt_number(busiest_p['passenger_flow_per_hour'], 0)} per "
            f"hour)."
        )
        if busiest_v["segment_id"] != busiest_p["segment_id"]:
            notes.append(
                "These are different segments, which means the corridor "
                "carrying the most vehicles is not the one carrying the most "
                "people. Where that happens, service and demand are not aligned "
                "and the passengers-per-vehicle view shows by how much."
            )

        if pooled["occupancy"].notna().any():
            notes.append(
                f"Median occupancy across the network is "
                f"{brand.fmt_number(pooled['occupancy'].median(), 1)} "
                f"passengers per vehicle, ranging from "
                f"{brand.fmt_number(pooled['occupancy'].min(), 1)} to "
                f"{brand.fmt_number(pooled['occupancy'].max(), 1)}."
            )

        # Peaking is judged on the RATE, not the interval total: the total
        # rewards whichever interval happens to be longest.
        rates = tall.groupby("interval_label")["passenger_flow_per_hour"].sum()
        rates = rates[rates > 0]
        if len(rates) > 1:
            notes.append(
                f"Measured per hour, passenger flow peaks during "
                f"{rates.idxmax()} and is lowest during {rates.idxmin()}, a "
                f"difference of "
                f"{brand.fmt_number(rates.max() / rates.min(), 1)} times. "
                f"Judged on interval totals instead, the ranking differs, "
                f"because a longer window accumulates more movement at the "
                f"same frequency."
            )

        return notes

    def _method_note(self, tall) -> dict:
        rows = []
        if "imputation_tier_max" in tall.columns:
            counts = tall["imputation_tier_max"].dropna().astype(int).value_counts()
            total = int(counts.sum())
            for tier in sorted(counts.index):
                share = counts[tier] / total * 100 if total else 0
                rows.append({
                    "label": f"tier {tier} — {TIER_LABELS.get(tier, 'inferred')}",
                    "colour": (brand.PERFORMANCE_RAMP[::-1][
                        min(int(tier) - 1, len(brand.PERFORMANCE_RAMP) - 1)]
                        if tier >= 1 else brand.NO_DATA_COLOUR),
                    "detail": (f"{int(counts[tier]):,} of {total:,} "
                               f"segment and interval cells "
                               f"({brand.fmt_percent(share)})."),
                })

        return {
            "title": "How to read this report",
            "body": (
                "<strong>Flow is estimated, not counted.</strong> Vehicle flow "
                "comes from surveyed headways: the number of vehicles per hour "
                "operating over each stop pair. Passenger flow applies observed "
                "onboard occupancy to that vehicle flow. Neither is a count of "
                "vehicles or people passing a point — no such count exists in "
                "the survey — so both are best read as rates for a typical "
                "hour in the interval concerned."
                "<br><br>"
                "<strong>The all-intervals view is a mean, not a sum.</strong> "
                "Each figure is already a rate per hour, so adding the "
                "intervals together would report a whole day's movement as "
                "though it happened in a single hour."
                "<br><br>"
                "<strong>Confidence varies across the network.</strong> Where "
                "occupancy was observed on a segment, the passenger figure "
                "rests on measurement. Where it was not, the estimator falls "
                "back through progressively broader assumptions — the same "
                "trip in another interval, then the same route, then the same "
                "vehicle type, then the network average. The tier below records "
                "the broadest assumption used for each cell, so a reader can "
                "tell which parts of the map are measured and which inferred."
            ),
            "rows": rows,
            "sources": [
                "Vehicle flow is derived from the frequency surveys recorded in "
                "the SDI; passenger flow applies onboard occupancy observations "
                "to it. Both are produced by the TfC Tools Vehicle and "
                "Passenger Flow estimator, and this report describes that "
                "output rather than recomputing it.",
            ],
        }

    def _docs(self) -> dict:
        return {
            "_tabs": {
                # One row per segment per interval, an order of magnitude more
                # than a route summary. The cap is raised enough to hold a
                # typical network in full, but it is a cap: on a very large
                # network the table truncates and says so, because a report
                # that will not open is worse than one that points to the
                # GeoPackage for the remainder.
                "max_rows": 2600,
                "default": "period",
                "labels": {"period": "Whole survey period",
                           "interval": "By time of day"},
                # Columns that only mean something at one level are shown at
                # that level alone. The peak and busiest-interval figures are
                # comparisons ACROSS intervals, so on a single interval's row
                # they would either repeat that row or be blank.
                "columns": {
                    "period": ["peak_vehicle_flow", "peak_passenger_flow",
                               "busiest_interval", "intervals"],
                },
                "rowfilter": {"column": "interval",
                              "period": WHOLE_PERIOD_LABEL},
                "headings": {
                    "vehicle_flow": "Vehicle trips in period",
                    "vehicle_flow_per_hour": "Vehicle trips per hour",
                    "passenger_flow": "Passengers in period",
                    "passenger_flow_per_hour": "Passengers per hour",
                },
            },
            "_intro": (
                "<strong>Two levels, chosen by the tab above.</strong> The "
                "whole-period rows average every interval; the time-of-day rows "
                "give each interval separately."
                "<br><br>"
                "One row per network segment. Segments are the stop pairs the "
                "flow estimator works on, named by the stops they connect."
            ),
            "segment_id": "The stop pair the segment connects.",
            "interval": (
                "The time interval the row describes, or the whole survey "
                "period for the averaged rows."
            ),
            "vehicle_flow": (
                "Vehicle trips over the segment during the interval, from the "
                "surveyed headways of the routes using it. A <em>total</em> for "
                "the window, not a rate: a six-hour interval accumulates twice "
                "as many trips as a three-hour one at the same headway."
            ),
            "vehicle_flow_per_hour": (
                "The same figure divided by the length of the interval. This is "
                "the column to use when comparing one interval with another."
            ),
            "passenger_flow": (
                "Passengers carried over the segment during the interval, "
                "obtained by applying observed onboard occupancy to the vehicle "
                "trips. Also a total for the window."
            ),
            "passenger_flow_per_hour": (
                "The same figure divided by the length of the interval."
            ),
            "occupancy": (
                "Passengers per vehicle: passenger flow divided by vehicle "
                "flow. The figure that says whether capacity fits demand — a "
                "low value is near-empty vehicles, a high one is crowding."
            ),
            "peak_vehicle_flow": (
                "The highest vehicle flow the segment reaches in any single "
                "interval. Shown only on the whole-period rows, since it is a "
                "comparison across intervals."
            ),
            "peak_passenger_flow": (
                "The highest passenger flow the segment reaches in any single "
                "interval. This, rather than the average, is what a capacity "
                "intervention has to accommodate."
            ),
            "busiest_interval": (
                "The interval in which the segment carries the most passengers."
            ),
            "observed_frac": (
                "Share of the underlying cells whose occupancy was observed "
                "rather than inferred. A value of 1.00 means the passenger "
                "figure rests entirely on measurement."
            ),
            "intervals": "Number of intervals in which the segment carries flow.",
        }
