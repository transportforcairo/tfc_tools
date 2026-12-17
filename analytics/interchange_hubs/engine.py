"""tfc_tools.analytics.interchange_hubs.engine

Interchange hubs and stop-level service.

Answers: where do passengers change between services, and which of those places
carry enough service to be worth investing in.

Why clustering is not optional
------------------------------
`transit_stops` records a stop as surveyed, so the same physical interchange
appears once per route alignment that passes through it. In the West Bank
export "Machinga Complex" appears five times at five slightly different
coordinates. Counted naively the city's principal terminal reads as seven
routes when the true figure is higher, and the ranking of every hub below it is
wrong too.

Stops are therefore clustered into **interchange nodes** before anything is
counted. Two rules apply, in order:

1. A stop falling inside a terminal polygon, or within the clustering distance
   of one, belongs to that terminal.
2. Remaining stops are grouped with any other stop within the clustering
   distance, transitively, so a chain of stops along a junction becomes one
   node.

The distance defaults to 100 m and is exposed in the algorithm dialog, because
the right value depends on the city: a compact stage in a dense市 centre needs a
tighter threshold than a sprawling terminal apron. The value used is stated in
the report so a reader knows what was merged.

Measures
--------
**Routes served** — the count of distinct route directions calling at the node.
This is degree centrality in the network-analysis sense and is the standard
first screen for interchange importance.

**Departures per hour** — summed across the routes calling, from the headway of
each. This separates a node where many routes meet but service is thin from one
that genuinely offers turn-up-and-go connections.

**Boardings and alightings** — observed passenger activity from `raw_stops`,
with the gender split where recorded. This is what distinguishes a busy
interchange from a merely well-connected one.

A note on what this does not do
-------------------------------
Routes-per-node is degree centrality. The literature consistently finds
betweenness centrality a stronger predictor of transfer volume, because a stop
can serve many routes without lying on many shortest paths. Computing it needs a
route graph rather than a stop list, so it is deliberately left out here and
noted as a limitation rather than approximated.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Optional

import numpy as np
import pandas as pd

from ..core.labels import resolve_label_field
from ..core.nodes import build_nodes
from ..core.result import AnalysisResult, QualityFlags
from ..core.scaling import (SECONDS_PER_HOUR, interval_display_labels,
                            interval_display_order, interval_table)
from ..export import brand
from ..export.charts import BarChart, ChartTabs
from ..export.maps import MapTabs, map_from_gdf


# Node classes, best-connected first. Terminals are a category of their own
# rather than a rung on the ladder: they are a different kind of place, managed
# by operator associations, and a reader needs to see them as such.
NODE_CLASSES = ["terminal", "primary interchange", "secondary interchange",
                "minor interchange", "single-route stop"]

# Terminals get a distinct hue. The interchange tiers use a single-hue
# sequential ramp, which is the cartographically correct choice for a magnitude:
# more routes is neither good nor bad, it is simply more.
CLASS_COLOURS = {
    "terminal": brand.ORANGE_STRONG,
    "primary interchange": brand.BLUE_DARK,
    "secondary interchange": brand.BLUE_PRIMARY,
    "minor interchange": brand.BLUE_MID,
    "single-route stop": brand.BLUE_LIGHTEST,
}

# Interchange tiers are NOT fixed thresholds. They are derived from the
# distribution of routes per node in the data being analysed, using the same
# geometric banding that drives the symbol sizes on the map — so the colour a
# node is given and the size it is drawn at always agree, and both adapt to the
# network.
#
# Fixed thresholds were the earlier approach and they do not travel. "Five or
# more routes is a primary interchange" is reasonable for a city whose busiest
# node serves twelve, and meaningless for one whose busiest serves forty, where
# it would label a third of the network primary. The one genuinely fixed rule is
# that a node serving a single route is not an interchange at all, since no
# connection is possible there — that is a property of the number one, not of
# any particular city.
SINGLE_ROUTE = 1

# A stop offering a departure at least this often is treated as frequent enough
# that a passenger need not consult a timetable. The 20-minute headway (a mean
# wait of about 10 minutes) is the threshold used in the published open-data
# urban indicator literature.
FREQUENT_HEADWAY_MIN = 20.0


@dataclass
class InterchangeHubsConfig:
    """User-settable parameters, mirrored by the algorithm dialog."""

    # Which column of transit_trips_view names a route in the outputs.
    route_label_field: str = "auto"

    # Stops within this distance of one another are treated as one interchange
    # node, and stops within this distance of a terminal belong to it.
    cluster_distance_m: float = 100.0

    # Assign stops to terminal polygons where terminals are available.
    use_terminals: bool = True

    # How many nodes to list in the ranked chart.
    top_n: int = 20


class InterchangeHubsEngine:
    """Compute interchange hubs from an AnalysisContext."""

    ID = "interchange_hubs"
    TITLE = "Interchange hubs and stop-level service"

    def __init__(self, context, config: Optional[InterchangeHubsConfig] = None):
        self.ctx = context
        self.config = config or InterchangeHubsConfig()

    # ---- main entry point --------------------------------------------------

    def run(self) -> AnalysisResult:
        result = AnalysisResult(id=self.ID, title=self.TITLE)
        warnings: list = []

        stops = self.ctx.stops
        if stops is None or len(stops) == 0:
            result.quality.warnings.append(
                "transit_stops is empty, so interchange nodes cannot be built."
            )
            return result.stamp(self.ctx.describe_source(), vars(self.config))

        sequence = self.ctx.trip_stops_sequence
        if sequence is None or sequence.empty:
            result.quality.warnings.append(
                "transit_trip_stops_sequence is empty, so no route can be "
                "matched to a stop."
            )
            return result.stamp(self.ctx.describe_source(), vars(self.config))

        nodes = self._build_nodes(stops, warnings)
        nodes = self._attach_service(nodes, sequence, warnings)
        nodes = self._attach_demand(nodes, warnings)
        nodes = self._classify(nodes)

        table = self._node_table(nodes)
        result.tables["interchange_nodes"] = table
        result.table_docs["interchange_nodes"] = self._node_docs()

        result.layers["nodes"] = self._node_layer(nodes)
        result.method_note = self._method_note(nodes)
        result.charts.extend(c for c in self._charts(nodes) if c is not None)
        result.notes.extend(self._notes(nodes, stops))

        result.quality = QualityFlags(
            n_input_rows=int(len(stops)),
            n_output_rows=int(len(nodes)),
            method_counts={
                "calculated": int((nodes["routes_served"] > 0).sum()),
                "insufficient_samples": int((nodes["routes_served"] == 0).sum()),
            },
            warnings=warnings,
        )
        return result.stamp(self.ctx.describe_source(), vars(self.config))

    # ---- clustering --------------------------------------------------------

    def _build_nodes(self, stops, warnings) -> pd.DataFrame:
        """Group stops into interchange nodes.

        Delegates to core.nodes so the corridor analytic sees exactly the same
        nodes; see that module for the clustering rules.
        """
        agg, pts, lookup = build_nodes(
            self.ctx, stops,
            distance=float(self.config.cluster_distance_m),
            use_terminals=self.config.use_terminals,
            warnings=warnings,
        )
        self._stop_points = pts
        self._member_lookup = lookup
        return agg

    # ---- service and demand ------------------------------------------------

    def _attach_service(self, nodes, sequence, warnings) -> pd.DataFrame:
        """Routes served and departures per hour at each node."""
        trips = self.ctx.trips_view
        label_source = resolve_label_field(trips, self.config.route_label_field)

        seq = sequence.copy()
        seq["node_key"] = seq["stop_id"].astype(str).map(self._member_lookup)
        seq = seq[seq["node_key"].notna()]

        lookup = pd.DataFrame({"t_id": pd.to_numeric(trips["gid"], errors="coerce")})
        lookup["route_name"] = (trips[label_source].astype(str) if label_source
                                else lookup["t_id"].astype(str))
        if "direction_id" in trips.columns:
            lookup["direction_id"] = pd.to_numeric(trips["direction_id"],
                                                   errors="coerce")
        seq = seq.merge(lookup, on="t_id", how="left")

        # A route direction counts once per node however many of its stops fall
        # inside that node after clustering.
        seq["route_dir"] = seq["route_name"].astype(str)
        if "direction_id" in seq.columns:
            seq["route_dir"] += " |" + seq["direction_id"].astype(str)

        service = seq.groupby("node_key").agg(
            routes_served=("route_name", "nunique"),
            route_directions=("route_dir", "nunique"),
            trips_calling=("t_id", "nunique"),
            routes=("route_name",
                    lambda s: ", ".join(sorted(set(s.dropna().astype(str))))[:400]),
        ).reset_index()

        # Departures per hour: sum 3600 / headway over the trips calling.
        intervals = self.ctx.trips_intervals
        if intervals is not None and not intervals.empty:
            headways = intervals.groupby("trip_id")["headway_secs"].mean()
            per_trip = seq.drop_duplicates(subset=["node_key", "t_id"]).copy()
            per_trip["dep_per_hour"] = per_trip["t_id"].map(
                headways).rdiv(SECONDS_PER_HOUR)
            departures = per_trip.groupby("node_key")["dep_per_hour"].sum(
                ).reset_index(name="departures_per_hour")
            service = service.merge(departures, on="node_key", how="left")
        else:
            service["departures_per_hour"] = np.nan
            warnings.append(
                "transit_trips_intervals is unavailable, so departures per hour "
                "could not be calculated."
            )

        nodes = nodes.merge(service, on="node_key", how="left")
        for col in ("routes_served", "route_directions", "trips_calling"):
            nodes[col] = nodes[col].fillna(0).astype(int)
        nodes["routes"] = nodes["routes"].fillna("")

        # Mean headway implied by the combined service at the node.
        nodes["combined_headway_min"] = np.where(
            nodes["departures_per_hour"] > 0,
            60.0 / nodes["departures_per_hour"], np.nan,
        )
        nodes["frequent_service"] = (
            nodes["combined_headway_min"] <= FREQUENT_HEADWAY_MIN)
        nodes = nodes.rename(columns={"stop_count": "merged_stop_records"})
        return nodes

    def _attach_demand(self, nodes, warnings) -> pd.DataFrame:
        """Observed passenger activity, both as surveyed and scaled per hour.

        Two figures are produced for every node, because they answer different
        questions and neither substitutes for the other.

        **Surveyed** — the raw count of passengers seen boarding or alighting
        during the survey. Honest about what was observed, but it carries the
        survey effort with it: a route ridden ten times contributes ten times
        the boardings of one ridden once, whatever the demand.

        **Per hour** — the survey effort divided out and the service scaled up:

            boardings per hour = mean boardings per observed run
                                 x vehicles per hour on that route

        The mean per run removes the effort bias, and multiplying by vehicles
        per hour scales one vehicle's load to the whole service. Computed per
        route and per interval, then summed across the routes calling at the
        node, so a node served by a frequent route ranks above one served by an
        infrequent route carrying the same load per vehicle.

        Events are attributed to a run through
        raw_stops.onboard_instance_observer_id, which carries the trip and the
        interval, and to a node spatially using the clustering distance.
        """
        import geopandas as gpd

        blank = ["boardings_surveyed", "alightings_surveyed",
                 "boardings_female_surveyed", "boardings_male_surveyed",
                 "boardings_per_hour", "alightings_per_hour"]
        for col in blank:
            nodes[col] = np.nan

        raw = self.ctx.raw_stops
        if raw is None or len(raw) == 0:
            warnings.append(
                "raw_stops is unavailable, so observed boardings and alightings "
                "are not reported."
            )
            self._demand_by_interval = pd.DataFrame()
            return nodes

        crs = self._stop_points.crs
        events = raw.to_crs(crs).copy()
        node_points = gpd.GeoDataFrame(
            self._stop_points[["node_key"]],
            geometry=self._stop_points.geometry, crs=crs,
        )
        # A clustering distance of zero disables merging, but an event still has
        # to reach the stop it was recorded at, so the search radius is floored.
        search_radius = max(float(self.config.cluster_distance_m), 25.0)
        joined = gpd.sjoin_nearest(
            events, node_points, how="left",
            max_distance=search_radius, distance_col="_dist",
        )
        joined = joined[~joined.index.duplicated(keep="first")]

        unmatched = int(joined["node_key"].isna().sum())
        if unmatched:
            warnings.append(
                f"{unmatched:,} of {len(events):,} observed stop events fell "
                f"more than {search_radius:g} m from any surveyed stop and are "
                f"not attributed to a node. Observed events carry their own "
                f"recorded position rather than a stop reference, so an event "
                f"logged between stops cannot be assigned to one."
            )
        joined = joined.dropna(subset=["node_key"]).copy()

        for col in ("board", "alight", "board_female", "board_male"):
            if col in joined.columns:
                joined[col] = pd.to_numeric(joined[col], errors="coerce")
            else:
                joined[col] = np.nan

        # ---- attach the run, and through it the route and the interval ------
        onboard = self.ctx.raw_onboard_instances
        scaled_ok = False
        if (onboard is not None and not onboard.empty
                and "onboard_instance_observer_id" in joined.columns):
            run_key = "id" if "id" in onboard.columns else "observer_id"
            keep = [c for c in (run_key, "trip_id", "interval", "status",
                                "deleted_at") if c in onboard.columns]
            runs = onboard[keep].copy()
            if "status" in runs.columns:
                runs = runs[runs["status"].astype(str).str.lower().eq("finished")]
            if "deleted_at" in runs.columns:
                runs = runs[runs["deleted_at"].isna()]
            runs = runs.rename(columns={run_key: "_run_id"})
            joined["_run_id"] = joined["onboard_instance_observer_id"]
            joined = joined.merge(runs, on="_run_id", how="left")
            scaled_ok = joined["trip_id"].notna().any()

        if not scaled_ok:
            warnings.append(
                "Observed stop events could not be matched to their survey "
                "runs, so only surveyed totals are reported and the per-hour "
                "estimates are unavailable."
            )

        # ---- surveyed totals -------------------------------------------------
        surveyed = joined.groupby("node_key").agg(
            boardings_surveyed=("board", "sum"),
            alightings_surveyed=("alight", "sum"),
            boardings_female_surveyed=("board_female", "sum"),
            boardings_male_surveyed=("board_male", "sum"),
        ).reset_index()

        # ---- scaled per-hour estimates ---------------------------------------
        per_interval = pd.DataFrame()
        scaled = pd.DataFrame()
        if scaled_ok:
            joined["interval_key"] = (joined["interval"].astype(str)
                                      if "interval" in joined.columns else "all")
            # Step one: mean boardings per observed run, per node, route and
            # interval. Dividing by the run count is what removes survey effort.
            per_run = joined.groupby(
                ["node_key", "trip_id", "interval_key"]
            ).agg(
                board_total=("board", "sum"),
                alight_total=("alight", "sum"),
                runs=("_run_id", "nunique"),
            ).reset_index()
            per_run["board_per_run"] = per_run["board_total"] / per_run["runs"]
            per_run["alight_per_run"] = per_run["alight_total"] / per_run["runs"]

            # Step two: multiply by the vehicles per hour that route runs in
            # that interval.
            vph = self._vehicles_per_hour_lookup()
            per_run["trip_key"] = per_run["trip_id"].astype(str)
            per_run["vehicles_per_hour"] = [
                vph.get((t, i), np.nan)
                for t, i in zip(per_run["trip_key"], per_run["interval_key"])
            ]
            per_run["boardings_per_hour"] = (per_run["board_per_run"]
                                             * per_run["vehicles_per_hour"])
            per_run["alightings_per_hour"] = (per_run["alight_per_run"]
                                              * per_run["vehicles_per_hour"])

            missing_vph = int(per_run["vehicles_per_hour"].isna().sum())
            if missing_vph:
                warnings.append(
                    f"{missing_vph:,} node, route and interval combinations had "
                    f"no headway recorded, so they contribute to the surveyed "
                    f"totals but not to the per-hour estimates."
                )

            per_run["interval_name"] = self._interval_names(
                per_run["interval_key"])

            # Kept for the per-interval map tabs.
            per_interval = per_run.groupby(
                ["node_key", "interval_name"]
            ).agg(
                boardings_per_hour=("boardings_per_hour", "sum"),
                alightings_per_hour=("alightings_per_hour", "sum"),
            ).reset_index()

            # The all-intervals view is the mean across the intervals a node is
            # served in, not the sum: summing would report the boardings of a
            # whole day as if they happened in one hour.
            scaled = per_interval.groupby("node_key").agg(
                boardings_per_hour=("boardings_per_hour", "mean"),
                alightings_per_hour=("alightings_per_hour", "mean"),
            ).reset_index()

        self._demand_by_interval = per_interval

        nodes = nodes.drop(columns=blank)
        nodes = nodes.merge(surveyed, on="node_key", how="left")
        if not scaled.empty:
            nodes = nodes.merge(scaled, on="node_key", how="left")
        else:
            nodes["boardings_per_hour"] = np.nan
            nodes["alightings_per_hour"] = np.nan

        nodes["female_share_pct"] = np.where(
            nodes["boardings_surveyed"] > 0,
            nodes["boardings_female_surveyed"] / nodes["boardings_surveyed"] * 100.0,
            np.nan,
        )
        nodes["male_share_pct"] = np.where(
            nodes["boardings_surveyed"] > 0,
            nodes["boardings_male_surveyed"] / nodes["boardings_surveyed"] * 100.0,
            np.nan,
        )
        return nodes

    def _vehicles_per_hour_lookup(self) -> dict:
        """(observer trip id, interval key) -> vehicles per hour.

        Keyed on the Observer identifiers the survey tables use, since that is
        what raw_onboard_instances carries.
        """
        trips = self.ctx.trips_view
        intervals = self.ctx.trips_intervals
        sdi_intervals = self.ctx.intervals
        if trips is None or intervals is None or intervals.empty:
            return {}

        observer_by_gid = {}
        if "observer_id" in trips.columns:
            observer_by_gid = {int(g): str(o) for g, o
                               in zip(trips["gid"], trips["observer_id"])
                               if pd.notna(g) and pd.notna(o)}

        # transit_trips_intervals keys intervals by gid; the survey tables key
        # them by the Observer id, so a translation is needed.
        observer_by_interval = {}
        if (sdi_intervals is not None and not sdi_intervals.empty
                and "observer_id" in sdi_intervals.columns
                and "gid" in sdi_intervals.columns):
            observer_by_interval = {
                int(g): str(o) for g, o
                in zip(sdi_intervals["gid"], sdi_intervals["observer_id"])
                if pd.notna(g) and pd.notna(o)
            }

        lookup = {}
        for _, row in intervals.iterrows():
            headway = row.get("headway_secs")
            if headway is None or headway != headway or headway <= 0:
                continue
            trip_observer = observer_by_gid.get(int(row["trip_id"])) \
                if pd.notna(row.get("trip_id")) else None
            interval_observer = observer_by_interval.get(int(row["interval_id"])) \
                if pd.notna(row.get("interval_id")) else None
            if trip_observer is None or interval_observer is None:
                continue
            lookup[(trip_observer, interval_observer)] = \
                SECONDS_PER_HOUR / float(headway)
        return lookup

    def _interval_names(self, keys: pd.Series) -> pd.Series:
        """Resolve interval identifiers to the names in transit_intervals."""
        iv = self.ctx.intervals
        text = keys.astype(str).str.replace(r"\.0$", "", regex=True)
        if iv is None or iv.empty or "name" not in iv.columns:
            return text
        name_map = {}
        for key_col in ("observer_id", "gid"):
            if key_col in iv.columns:
                name_map.update({str(k): v for k, v
                                 in zip(iv[key_col], iv["name"])
                                 if pd.notna(k) and pd.notna(v)})
        return text.map(name_map).fillna(text)

    # ---- classification ----------------------------------------------------

    def _class_thresholds(self, nodes) -> list:
        """Derive the interchange tier boundaries from this network's data.

        Uses the same geometric banding as the map symbol sizes, so a node's
        colour and its circle size never tell different stories. Returns
        [(lower_bound, class_name), ...] ordered from the highest tier down.

        Nodes serving one route are excluded from the banding: they are not
        interchanges, and including them would drag every boundary downwards.
        """
        from ..export.maps import _size_bands

        counts = [int(v) for v in nodes["routes_served"] if v and v > SINGLE_ROUTE]
        tiers = ["primary interchange", "secondary interchange",
                 "minor interchange"]
        if not counts:
            # Nothing but single-route stops in this network.
            return [(SINGLE_ROUTE + 1, "minor interchange")]

        bands = _size_bands(counts, "routes", target=len(tiers))["bands"]
        # _size_bands returns lowest first; tiers run highest first.
        lower_bounds = [int(b[0]) for b in bands][::-1]
        return list(zip(lower_bounds, tiers[:len(lower_bounds)]))

    def _classify(self, nodes) -> pd.DataFrame:
        """Assign each node to its class, using thresholds derived from the data."""
        thresholds = self._class_thresholds(nodes)
        self._thresholds = thresholds

        def classify(row):
            if row["is_terminal"]:
                return "terminal"
            routes = row["routes_served"]
            for lower, name in thresholds:
                if routes >= lower:
                    return name
            return "single-route stop"

        nodes = nodes.copy()
        nodes["node_class"] = nodes.apply(classify, axis=1)
        nodes["colour"] = nodes["node_class"].map(CLASS_COLOURS).fillna(
            brand.GREY_LIGHT)
        return nodes.sort_values(
            ["routes_served", "departures_per_hour"], ascending=False
        ).reset_index(drop=True)

    # ---- outputs -----------------------------------------------------------

    # Columns that do not change with the surveyed / per-hour choice.
    FIXED_COLUMNS = ["node_name", "node_class", "routes_served",
                     "route_directions", "merged_stop_records", "routes"]

    # (surveyed column, per-hour column) pairs. The report shows one of each
    # pair at a time, chosen by the tab above the table.
    PAIRED_COLUMNS = [
        ("boardings_surveyed", "boardings_per_hour"),
        ("alightings_surveyed", "alightings_per_hour"),
        ("departures_surveyed", "departures_per_hour"),
    ]

    def _node_table(self, nodes) -> pd.DataFrame:
        """One row per node, carrying both the surveyed and the scaled figures.

        Both sets of columns are present; the report shows one set at a time
        through a tab, so a reader is never comparing a surveyed figure on one
        row with a scaled one on another.
        """
        table = nodes.copy()

        # There is no separate "surveyed" departures figure — departures come
        # from headway, not from counting. The column is carried so the tab has
        # something to show, with the combined headway as its surveyed analogue.
        table["departures_surveyed"] = table["combined_headway_min"]

        preferred = ([c for c in self.FIXED_COLUMNS[:4]
                      if c != "route_directions"]
                     + [c for pair in self.PAIRED_COLUMNS for c in pair]
                     + ["female_share_pct", "male_share_pct",
                        "merged_stop_records", "routes"])
        cols = [c for c in preferred if c in table.columns]
        table = table[cols]
        # Alphabetical so a reader can look a place up; ranking is the charts'
        # job, and every column is sortable in the report.
        return table.sort_values("node_name").reset_index(drop=True)

    def _node_layer(self, nodes):
        """Point layer, one feature per interchange node."""
        import geopandas as gpd
        from shapely.geometry import Point

        gdf = gpd.GeoDataFrame(
            nodes.drop(columns=[c for c in ("member_stop_ids",)
                                if c in nodes.columns]),
            geometry=[Point(lon, lat) for lon, lat
                      in zip(nodes["lon"], nodes["lat"])],
            crs="EPSG:4326",
        )
        return gdf

    def _charts(self, nodes) -> list:
        """A tabbed map, then two rankings.

        The map carries the same places under four measures behind tabs, because
        importance looks different depending on whether you count the routes
        calling, the passengers boarding, or where activity concentrates —
        and the reader needs to switch in place to see that.
        """
        charts = []
        layer = self._node_layer(nodes)

        tabs = [{"label": "Routes served", "figure": map_from_gdf(
            layer,
            value_col="routes_served",
            title="Interchange nodes by routes served",
            value_label="Node class",
            unit="routes",
            label_cols=["node_name"],
            categorical_col="node_class",
            category_colours=CLASS_COLOURS,
            size_col="routes_served",
            description=(
                "<strong>Routes served.</strong> How many routes call at each "
                "node — a direct count, not an estimate. Circle size shows the "
                "route count and colour the node class. This is the standard "
                "screen for interchange importance: the more services meet at a "
                "place, the more passengers can change there."),
            caption=(f"Stops within {self.config.cluster_distance_m:g} m of one "
                     f"another, or of a terminal, are merged into one node."),
        )}]

        scaled_note = (
            "<strong>These figures are scaled estimates, not counts.</strong> "
            "Mean passengers per observed survey run, multiplied by the vehicles "
            "per hour that route operates in the interval, summed across the "
            "routes calling. Scaling removes the effect of some routes being "
            "surveyed more often than others, so nodes can be compared with one "
            "another — but the result is an estimate of a typical hour, not a "
            "measured total. The surveyed counts are in the table below."
        )
        for measure, label in (("boardings_per_hour", "Boardings per hour"),
                               ("alightings_per_hour", "Alightings per hour")):
            figure = self._demand_map(nodes, measure, label, scaled_note)
            if figure is not None:
                tabs.append({"label": label, "figure": figure})

        heat = self._activity_heatmap(nodes)
        if heat is not None:
            tabs.append({"label": "Activity heatmap", "figure": heat})

        charts.append(MapTabs(tabs=tabs))

        # 1. Routes served.
        ranked = nodes[nodes["routes_served"] > 0].nlargest(
            self.config.top_n, "routes_served")
        if not ranked.empty:
            charts.append(BarChart(
                title="Interchange nodes ranked by routes served",
                labels=[str(v) for v in ranked["node_name"]],
                values=[int(v) for v in ranked["routes_served"]],
                value_label="Routes calling at the node",
                colours=[CLASS_COLOURS.get(c, brand.GREY_LIGHT)
                         for c in ranked["node_class"]],
                legend=[{"label": c, "colour": CLASS_COLOURS[c]}
                        for c in NODE_CLASSES],
                caption=("The standard first screen for prioritising stop "
                         "infrastructure: the nodes where the most services "
                         "meet are where the most passengers change."),
            ))

        # 2. Boardings and alightings, surveyed and scaled.
        activity = self._activity_chart(nodes)
        if activity is not None:
            charts.append(activity)

        return charts

    def _demand_map(self, nodes, measure: str, label: str,
                    description: str = ""):
        """Node map of a demand measure, filterable by time of day."""
        per_interval = getattr(self, "_demand_by_interval", None)
        if per_interval is None or per_interval.empty:
            return None
        if not nodes[measure].notna().any():
            return None

        import geopandas as gpd
        from shapely.geometry import Point

        # One row per node and interval, plus an all-intervals row carrying the
        # mean, so the filter has a whole-day option like the other analytics.
        base = nodes[["node_key", "node_name", "node_class", "lon", "lat"]]
        rows = per_interval.merge(base, on="node_key", how="inner")

        display = interval_display_labels(self.ctx.intervals)
        rows["interval_label"] = rows["interval_name"].map(display).fillna(
            rows["interval_name"])

        all_rows = base.merge(
            nodes[["node_key", measure]], on="node_key", how="left")
        all_rows["interval_label"] = "All intervals"
        rows = pd.concat([rows[base.columns.tolist()
                               + ["interval_label", measure]],
                          all_rows], ignore_index=True)
        rows = rows[rows[measure].notna()]
        if rows.empty:
            return None

        gdf = gpd.GeoDataFrame(
            rows,
            geometry=[Point(x, y) for x, y in zip(rows["lon"], rows["lat"])],
            crs="EPSG:4326",
        )
        # The map builder adds its own all-values entry, so the interval order
        # must list only the real intervals. Including "All intervals" here as
        # well produced two entries with that label carrying different values —
        # one the builder's mean, one this frame's own all-intervals rows.
        order = interval_display_order(self.ctx.intervals)

        return map_from_gdf(
            gdf,
            value_col=measure,
            title=f"Interchange nodes by {label.lower()}",
            value_label="Node class",
            unit="per hour",
            label_cols=["node_name"],
            categorical_col="node_class",
            category_colours=CLASS_COLOURS,
            size_col=measure,
            filter_col="interval_label",
            group_cols=["node_key"],
            filter_order=order,
            filter_label="Time of day",
            all_label="All intervals",
            description=description,
            caption=(f"Circle size shows {label.lower()} at the node. Use the "
                     f"selector to compare times of day; the all-intervals view "
                     f"is the mean across the intervals in which the node is "
                     f"served."),
        )

    def _activity_chart(self, nodes):
        """Boardings and alightings per node, as surveyed and scaled.

        Ranked by the **sum** of boardings and alightings, since the chart shows
        both and ranking on one alone would put a heavy-alighting node below a
        lighter one that happened to board more. Each tab ranks on its own
        totals, so the order can differ between them — which is itself
        informative, because a node can look important only because its routes
        were surveyed often.
        """
        views = []
        for key, label, board_col, alight_col, suffix in (
            ("scaled", "Per hour (scaled estimate)", "boardings_per_hour",
             "alightings_per_hour", "scaled"),
            ("surveyed", "As surveyed (raw counts)", "boardings_surveyed",
             "alightings_surveyed", "surveyed"),
        ):
            if board_col not in nodes.columns:
                continue
            subset = nodes.copy()
            subset["_total"] = (subset[board_col].fillna(0)
                                + subset[alight_col].fillna(0))
            subset = subset[subset["_total"] > 0]
            if subset.empty:
                continue
            subset = subset.nlargest(self.config.top_n, "_total")

            decimals = 0 if suffix == "surveyed" else 1
            views.append({
                "key": key,
                "label": label,
                "chart": BarChart(
                    title=(f"Interchange nodes ranked by boardings and "
                           f"alightings ({suffix})"),
                    labels=[str(v) for v in subset["node_name"]],
                    values=[],
                    series=[
                        {"label": "Boardings", "colour": brand.BLUE_PRIMARY,
                         "values": [round(float(v), decimals)
                                    for v in subset[board_col].fillna(0)]},
                        {"label": "Alightings", "colour": brand.ORANGE_PRIMARY,
                         "values": [round(float(v), decimals)
                                    for v in subset[alight_col].fillna(0)]},
                    ],
                    legend=[{"label": "Boardings", "colour": brand.BLUE_PRIMARY},
                            {"label": "Alightings",
                             "colour": brand.ORANGE_PRIMARY}],
                    value_label=("Passengers per hour" if suffix == "scaled"
                                 else "Passengers observed during the survey"),
                    caption=("Nodes are ranked by boardings and alightings "
                             "combined. A node boarding far more than it "
                             "alights is an origin, typically residential; the "
                             "reverse is a destination."),
                ),
            })

        if not views:
            return None
        return ChartTabs(
            tabs=views,
            description=(
                "<strong>Two views of the same nodes.</strong> "
                "<span style=\"color:#EE7D2F\"><strong>Per hour</strong></span> "
                "is a scaled estimate: mean passengers per observed run "
                "multiplied by vehicles per hour, which makes nodes comparable "
                "with one another. "
                "<span style=\"color:#7F8080\"><strong>As surveyed</strong></span> "
                "is the raw count of what was observed, which carries the survey "
                "effort with it. The ranking can differ between the two, and "
                "where it does the surveyed view is reflecting how often a route "
                "was ridden rather than how busy it is."
            ),
        )

    def _activity_heatmap(self, nodes):
        """Where passenger activity concentrates, as a continuous surface.

        Boardings and alightings combined, because this view answers where the
        network is busy rather than which direction people travel — the ranked
        chart separates those. Uses the scaled per-hour figures so the surface
        is not shaped by how often each route was surveyed.

        A heatmap rather than symbols because a reader looking for
        concentration is served better by a continuous surface: overlapping
        circles in a busy centre hide exactly the pattern they should show.
        """
        if not {"boardings_per_hour", "alightings_per_hour"} <= set(nodes.columns):
            return None

        per_interval = getattr(self, "_demand_by_interval", None)
        import geopandas as gpd
        from shapely.geometry import Point

        base = nodes[["node_key", "node_name", "node_class", "lon", "lat"]]
        all_rows = base.copy()
        all_rows["activity_per_hour"] = (nodes["boardings_per_hour"].fillna(0)
                                         + nodes["alightings_per_hour"].fillna(0))
        all_rows["interval_label"] = "All intervals"

        frames = [all_rows]
        if per_interval is not None and not per_interval.empty:
            rows = per_interval.copy()
            rows["activity_per_hour"] = (rows["boardings_per_hour"].fillna(0)
                                         + rows["alightings_per_hour"].fillna(0))
            display = interval_display_labels(self.ctx.intervals)
            rows["interval_label"] = rows["interval_name"].map(display).fillna(
                rows["interval_name"])
            rows = rows.merge(base, on="node_key", how="inner")
            frames.append(rows[all_rows.columns])

        frame = pd.concat(frames, ignore_index=True)
        frame = frame[frame["activity_per_hour"] > 0]
        if frame.empty:
            return None

        gdf = gpd.GeoDataFrame(
            frame,
            geometry=[Point(x, y) for x, y in zip(frame["lon"], frame["lat"])],
            crs="EPSG:4326",
        )

        return map_from_gdf(
            gdf,
            value_col="activity_per_hour",
            title="Concentration of passenger activity",
            value_label="Activity",
            unit="per hour",
            label_cols=["node_name"],
            size_col="activity_per_hour",
            heatmap=True,
            show_search=False,
            filter_col="interval_label",
            group_cols=["node_key"],
            filter_order=interval_display_order(self.ctx.intervals),
            filter_label="Time of day",
            all_label="All intervals",
            description=(
                "<strong>Boardings and alightings combined, using the scaled "
                "per-hour estimates</strong> — the same figures as the two tabs "
                "before this one, not the surveyed counts, so the surface shows "
                "where demand concentrates rather than where surveying was "
                "concentrated. Warmer areas carry more activity. Use the "
                "selector to compare times of day."
                "<br><br>"
                "The key shows <em>relative concentration</em> and is "
                "deliberately unnumbered. A heat "
                "surface colours density: each node\'s activity is spread over "
                "a radius and overlapping contributions add together, so a warm "
                "patch may be one very busy node or several moderate ones close "
                "together, and no point on the map equals a single node\'s "
                "value. The scale also saturates at the 95th percentile, so "
                "that one dominant terminal does not wash out everywhere else. "
                "Read this view for <em>where</em> activity pools; read the "
                "ranked chart and the table below for <em>how much</em>."),
            caption=("Derived from the same scaled estimates as the boarding "
                     "and alighting views."),
        )

    def _notes(self, nodes, stops) -> list:
        notes = []
        n_nodes = len(nodes)
        notes.append(
            f"{len(stops):,} surveyed stops were grouped into {n_nodes:,} "
            f"interchange nodes using a clustering distance of "
            f"{self.config.cluster_distance_m:g} metres. Grouping matters "
            f"because a stop is recorded once per route alignment that passes "
            f"through it, so an unclustered count understates the largest "
            f"interchanges."
        )

        counts = nodes["node_class"].value_counts()
        parts = [f"{int(counts[c])} {c}" for c in NODE_CLASSES if c in counts.index]
        if parts:
            notes.append("The network comprises " + ", ".join(parts) + ".")

        interchanges = nodes[nodes["routes_served"] > SINGLE_ROUTE]
        if len(nodes):
            notes.append(
                f"{len(interchanges):,} nodes "
                f"({brand.fmt_percent(len(interchanges) / n_nodes * 100)} of "
                f"the network) serve more than one route and therefore offer a "
                f"connection between services."
            )

        top = nodes.iloc[0] if len(nodes) else None
        if top is not None and top["routes_served"] > 0:
            notes.append(
                f"{top['node_name']} is the most connected node with "
                f"{int(top['routes_served'])} routes calling and "
                f"{brand.fmt_number(top['departures_per_hour'], 1)} departures "
                f"per hour."
            )

        frequent = nodes[nodes["frequent_service"].fillna(False)]
        if len(nodes):
            notes.append(
                f"{len(frequent):,} nodes offer a combined headway of "
                f"{FREQUENT_HEADWAY_MIN:g} minutes or better, the threshold at "
                f"which a passenger can reasonably arrive without consulting a "
                f"timetable."
            )

        return notes

    # ---- report blocks -----------------------------------------------------

    def _method_note(self, nodes) -> dict:
        thresholds = getattr(self, "_thresholds", [])
        bounds = {name: lower for lower, name in thresholds}

        def tier_label(name: str) -> str:
            """Describe a tier by the bounds actually used for this network."""
            lower = bounds.get(name)
            if lower is None:
                return name
            higher = [lim for lim, _n in thresholds if lim > lower]
            if not higher:
                return f"{name} — {lower} or more routes"
            upper = min(higher) - 1
            if upper <= lower:
                return f"{name} — {lower} routes"
            return f"{name} — {lower} to {upper} routes"

        rows = [
            {"label": "terminal",
             "colour": CLASS_COLOURS["terminal"],
             "detail": ("A named terminal from <code>transit_terminals</code>, "
                        "together with every surveyed stop inside it or within "
                        "the clustering distance. Terminals are shown as their "
                        "own class rather than ranked among the interchanges, "
                        "because they are a different kind of place: managed "
                        "spaces where operator associations organise departures "
                        "rather than a point on a road. Their circle is sized "
                        "on the same scale as every other node, so a quiet "
                        "terminal draws small and a busy one draws large.")},
            {"label": tier_label("primary interchange"),
             "colour": CLASS_COLOURS["primary interchange"],
             "detail": ("The busiest connection points outside the terminals. "
                        "These are the first candidates for shelter, lighting, "
                        "paving and signage investment.")},
            {"label": tier_label("secondary interchange"),
             "colour": CLASS_COLOURS["secondary interchange"],
             "detail": ("Meaningful connection opportunities, typically at "
                        "junctions where two corridors cross.")},
            {"label": tier_label("minor interchange"),
             "colour": CLASS_COLOURS["minor interchange"],
             "detail": ("A single connection is available. Worth recording, "
                        "but rarely worth infrastructure on its own.")},
            {"label": "single-route stop",
             "colour": CLASS_COLOURS["single-route stop"],
             "detail": ("No connection is possible here. In most networks these "
                        "are the large majority of stops.")},
        ]

        return {
            "title": "How to read this report",
            "body": (
                "This analysis identifies where passengers can change between "
                "services, and how much service each of those places carries."
                "<br><br>"
                "<strong>Stops are clustered into interchange nodes first.</strong> "
                "A stop is recorded once for each route alignment surveyed "
                "through it, so the same physical interchange appears several "
                "times in <code>transit_stops</code> at slightly different "
                "coordinates. Counting routes without merging them understates "
                "the largest interchanges and mis-ranks everything below them. "
                "Stops within <strong>"
                f"{self.config.cluster_distance_m:g} metres</strong> of one "
                "another are treated as one node, and stops inside a terminal "
                "polygon or within that distance of one belong to the terminal. "
                "The distance is a parameter, because the right value differs "
                "between a dense city centre and a sprawling terminal apron."
                "<br><br>"
                "On the map, <strong>circle size shows how many routes call at "
                "the node</strong> and <strong>colour shows the node class</strong>. "
                "Sizing by magnitude and colouring by category is the standard "
                "form for this analysis, and it lets a reader see at once that "
                "a large orange circle is a busy terminal while a large blue "
                "one is an on-street interchange."
                "<br><br>"
                "<strong>The tier boundaries are derived from this network, "
                "not fixed.</strong> They come from the distribution of routes "
                "per node in the data being analysed, using the same banding "
                "that sets the symbol sizes on the map — so a node\'s colour "
                "and its circle size always agree. A city whose busiest node "
                "serves forty routes gets different boundaries from one whose "
                "busiest serves twelve, which is the point: a fixed threshold "
                "that suits one network mislabels the other. The boundaries "
                "used here are given in the key below."
                "<br><br>"
                "Routes served is <em>degree centrality</em> in network terms. "
                "It is the standard first screen, but it is not the whole "
                "story: the literature consistently finds betweenness "
                "centrality a stronger predictor of actual transfer volume, "
                "because a node can serve many routes without lying on many "
                "journeys. Computing it requires a route graph rather than a "
                "stop list, and it is not attempted here."
            ),
            "rows": rows,
            "sources": [
                "Derrible, S. (2012), 'Network centrality of metro systems', "
                "<em>PLOS ONE</em> 7(7) — degree centrality as the conventional "
                "means of identifying transfer hubs, and the case for "
                "betweenness centrality as a stronger measure.",
                "Bertolini, L. (1999), 'Spatial development patterns and public "
                "transport: the application of an analytical model in the "
                "Netherlands', <em>Planning Practice and Research</em> 14(2) — "
                "the node-place model, in which the number of accessible "
                "directions and the service frequency at a station define its "
                "node value.",
                "Garcia-Martinez, A. et al. (2018), 'Transfer penalties in "
                "multimodal public transport networks', <em>Transportation "
                "Research Part A</em> 114 — the passenger cost of interchange, "
                "which is what makes the location of transfers worth knowing.",
                f"The {FREQUENT_HEADWAY_MIN:g}-minute headway threshold, "
                "equivalent to a mean wait of about ten minutes, follows the "
                "convention used in comparative open-data urban indicator "
                "studies of public transport service adequacy.",
            ],
        }

    def _node_docs(self) -> dict:
        return {
            "_tabs": {
                "list_columns": ["routes"],
                # The routes column holds a comma-joined set, so its checklist
                # is built from the individual routes rather than the whole
                # string: a reader filtering to a route wants every node that
                # route calls at, not nodes whose route list matches exactly.
                "split_columns": ["routes"],
                "filter_priority": ["node_class", "routes"],
                "option_order": {"node_class": NODE_CLASSES},
                "default": "scaled",
                "labels": {"scaled": "Per hour (scaled estimate)",
                           "surveyed": "As surveyed (raw counts)"},
                "columns": {
                    "scaled": ["boardings_per_hour", "alightings_per_hour",
                               "departures_per_hour"],
                    "surveyed": ["boardings_surveyed", "alightings_surveyed",
                                 "departures_surveyed"],
                },
                "headings": {
                    "routes_served": "No. of routes served",
                    "route_directions": "No. of route directions",
                    "boardings_per_hour": "Boardings per hour",
                    "alightings_per_hour": "Alightings per hour",
                    "departures_per_hour": "Departures per hour",
                    "boardings_surveyed": "Boardings observed",
                    "alightings_surveyed": "Alightings observed",
                    "departures_surveyed": "Combined headway (minutes)",
                },
            },
            "_intro": (
                "<strong>Two views of the same nodes.</strong> The tab above "
                "the table switches between them, and the switching columns are "
                "tinted so it is always clear which is on screen. "
                "<strong>As surveyed</strong> is the raw count of passengers "
                "seen during the survey — honest about what was observed, but "
                "it carries the survey effort with it, so a route ridden ten "
                "times contributes ten times the boardings of one ridden once "
                "whatever the demand. <strong>Per hour</strong> divides the "
                "effort out and scales the service up: mean boardings per "
                "observed run, multiplied by the vehicles per hour that route "
                "operates in that interval, summed across the routes calling. "
                "Use the surveyed view to know what was counted and the "
                "per-hour view to compare one node with another."
                "<br><br>"
                "One row per interchange node. Nodes are groups of surveyed "
                "stops from <code>transit_stops</code> lying within "
                f"{self.config.cluster_distance_m:g} metres of one another, or "
                "of a terminal polygon in <code>transit_terminals</code>. "
                "Routes are matched to stops through "
                "<code>transit_trip_stops_sequence</code>, headways come from "
                "<code>transit_trips_intervals</code>, and observed passenger "
                "activity comes from <code>raw_stops</code>."
            ),
            "node_name": (
                "Name of the terminal, or the most common stop name among the "
                "stops merged into the node."
            ),
            "node_class": (
                "Terminal, or an interchange tier set by the number of routes "
                "served. Thresholds are given at the top of this report."
            ),
            "routes_served": (
                "Number of distinct routes calling at the node. This is degree "
                "centrality, the standard measure of interchange importance."
            ),
            "route_directions": (
                "Distinct route directions calling. Higher than the route count "
                "where both directions of a route stop at the node, which is "
                "what makes a genuine two-way connection possible."
            ),
            "departures_per_hour": (
                "Departures per hour summed across every route calling, derived "
                "from each route's headway. A node can serve many routes but "
                "still offer little service if all of them are infrequent."
            ),
            "combined_headway_min": (
                "Average minutes between departures of any route at the node, "
                "that is sixty divided by departures per hour. This is what a "
                "passenger who will take any of the services actually waits."
            ),
            "boardings": (
                "Passengers observed boarding at the node during the survey, "
                "from <code>raw_stops</code>. A count of what was observed, not "
                "a daily total."
            ),
            "alightings": (
                "Passengers observed alighting at the node during the survey."
            ),
            "female_share_pct": (
                "Female share of observed boardings. Gender-disaggregated stop "
                "activity is rarely available in this sector, and where it is "
                "it supports assessing whether interchange conditions serve "
                "women equitably."
            ),
            "stop_count": (
                "How many surveyed stop records were merged into this node. A "
                "high value indicates a large interchange recorded from several "
                "route alignments."
            ),
            "routes": "The routes calling at the node.",
        }
