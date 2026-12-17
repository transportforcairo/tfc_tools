"""tfc_tools.analytics.core.context

AnalysisContext — one cached reader over the SDI, shared by every analytic.

Why this exists
---------------
Today each tool builds its own SDISource and re-reads the tables it needs. When
the "Network report" umbrella tool runs seven analytics in one go, that would
mean reading transit_od_stats seven times. AnalysisContext reads each table at
most once per run and hands out the cached frame.

It also gives us ONE place to:
  * normalise the PostGIS / GeoPackage naming differences,
  * fail with a readable message when a required table is missing, instead of a
    KeyError surfacing from deep inside an engine,
  * coerce the numeric columns that arrive as text from GeoPackage.

Table reference (as produced by Refresh SDI / the RouteLab export)
------------------------------------------------------------------
transit_od_stats
    gid, o_id, d_id, interval_id, interval_name, interval_start, vehicle_name,
    dist (metres), duration (seconds), speed (km/h), calc_method, n_samples,
    geometry (EPSG:4326)
transit_trip_stops_sequence
    gid, t_id, observer_trip_id, stop_id, stop_name, distance, distance_frac,
    vehicle_name, distance_from_prev, stop_sequence
transit_trips_view
    gid, observer_id, route_id, direction_id, origin, destination,
    vehicle_name, passenger_capacity, len_km, fare, route_short, route_long,
    trip_short, geometry
transit_trips_intervals
    trip_id (-> transit_trips_view.gid), interval_id, headway_secs,
    headway_estimation_method
transit_intervals
    gid, observer_id, name, start_time, end_time, active
raw_frequency_instances
    trip_id (observer id), interval, avg_headway_sec, origin, destination,
    status, ... (one row per frequency survey instance)
"""

from __future__ import annotations

import logging

from typing import Any, Dict, Optional

import pandas as pd

# Relative import: analytics/core/context.py -> tfc_tools/tfc_tools_common/
from ...tfc_tools_common.sdi_io import SDISource, read_df, read_gdf
from .schema import normalise_columns

_LOG = logging.getLogger(__name__)


class MissingTableError(RuntimeError):
    """Raised when an analytic needs a table the source does not contain."""


class AnalysisContext:
    """Lazily-cached access to the SDI tables an analytic needs.

    Usage inside an engine:

        ctx = AnalysisContext(source)
        od = ctx.od_stats          # read on first access, cached thereafter
        trips = ctx.trips_view     # already in memory if another analytic read it
    """

    def __init__(self, source: SDISource, feedback=None):
        self.source = source
        self.feedback = feedback
        self._cache: Dict[str, Any] = {}

    # ---- logging helpers ---------------------------------------------------

    def log(self, message: str) -> None:
        """Write to the QGIS Processing log when running inside QGIS."""
        if self.feedback is not None:
            try:
                self.feedback.pushInfo(message)
            except Exception as exc:  # feedback object gone (e.g. task cancelled)
                _LOG.debug("Could not write to the QGIS feedback: %s", exc)

    def warn(self, message: str) -> None:
        if self.feedback is not None:
            try:
                self.feedback.reportError(message)
            except Exception as exc:  # feedback object gone (e.g. task cancelled)
                _LOG.debug("Could not write to the QGIS feedback: %s", exc)

    # ---- generic cached readers -------------------------------------------

    def table(self, postgres_name: str, required: bool = True) -> pd.DataFrame:
        """Read a non-spatial table once and cache it.

        `postgres_name` is always the Postgres-style name (e.g. "transit.od_stats").
        sdi_io.gpkg_table_name() maps it to the GeoPackage name when needed, so
        callers never have to care which source mode is in use.
        """
        key = f"df::{postgres_name}"
        if key not in self._cache:
            try:
                self._cache[key] = read_df(self.source, postgres_name)
                self.log(f"Read {postgres_name}: {len(self._cache[key]):,} rows")
            except Exception as exc:
                if required:
                    raise MissingTableError(
                        f"Could not read '{postgres_name}' from the selected source. "
                        f"Run 'Refresh SDI derived layers' first if this is a "
                        f"GeoPackage that predates the table. Underlying error: {exc}"
                    ) from exc
                self.warn(f"Optional table '{postgres_name}' unavailable: {exc}")
                self._cache[key] = pd.DataFrame()
        return self._cache[key]

    def layer(self, postgres_name: str, geom_col: Optional[str] = None,
              required: bool = True):
        """Read a spatial table once and cache it as a GeoDataFrame."""
        key = f"gdf::{postgres_name}::{geom_col}"
        if key not in self._cache:
            try:
                if geom_col:
                    gdf = read_gdf(self.source, postgres_name, None, geom_col)
                else:
                    gdf = read_gdf(self.source, postgres_name)
                self._cache[key] = gdf
                self.log(f"Read {postgres_name}: {len(gdf):,} features")
            except Exception as exc:
                if required:
                    raise MissingTableError(
                        f"Could not read spatial table '{postgres_name}'. "
                        f"Underlying error: {exc}"
                    ) from exc
                self.warn(f"Optional layer '{postgres_name}' unavailable: {exc}")
                self._cache[key] = None
        return self._cache[key]

    # ---- named accessors ---------------------------------------------------
    # One property per SDI table an analytic might want. Adding a new analytic
    # should not mean writing new read code.

    @property
    def od_stats(self):
        """Segment travel times. Spatial — geometry is the stop-to-stop line.

        Read via the geometry column because both producers (the Postgres
        materialised view and the GeoPackage rebuild) write "geometry".
        Numeric coercion happens here because the GeoPackage path can deliver
        these as text.
        """
        key = "od_stats_prepared"
        if key not in self._cache:
            gdf = self.layer("transit.od_stats")
            gdf = gdf.copy()
            for col in ("dist", "duration", "speed", "n_samples", "interval_id"):
                if col in gdf.columns:
                    gdf[col] = pd.to_numeric(gdf[col], errors="coerce")
            if "calc_method" in gdf.columns:
                gdf["calc_method"] = gdf["calc_method"].astype(str)

            # Backfill the readable interval name.
            #
            # Not every producer writes interval_name into transit_od_stats:
            # the PostGIS materialised view and the Refresh SDI rebuild do, but
            # some export paths emit only interval_id and interval_start. Without
            # a name the time-of-day analyses silently lose their labels, so the
            # name is joined here from transit_intervals once, for every analytic.
            if "interval_name" not in gdf.columns and "interval_id" in gdf.columns:
                gdf["interval_name"] = self._interval_names(gdf["interval_id"])
                self.log("transit_od_stats had no interval_name column; "
                         "names were joined from transit_intervals.")

            self._cache[key] = gdf
        return self._cache[key]

    def _interval_names(self, interval_ids: pd.Series) -> pd.Series:
        """Map interval identifiers to readable names from transit_intervals.

        Matches on gid first, then on observer_id, because different tables key
        intervals differently. Anything unmatched falls back to the identifier
        itself so a label always exists.
        """
        iv = self.intervals
        if iv is None or iv.empty or "name" not in iv.columns:
            return interval_ids.astype(str)

        name_map = {}
        for key_col in ("gid", "observer_id"):
            if key_col in iv.columns:
                name_map.update({
                    str(k): v for k, v in zip(iv[key_col], iv["name"])
                    if pd.notna(k) and pd.notna(v)
                })

        as_text = interval_ids.astype(str)
        # Numeric ids read back as "1.0" from some drivers; normalise to "1".
        normalised = as_text.str.replace(r"\.0$", "", regex=True)
        return normalised.map(name_map).fillna(normalised)

    @property
    def trips_view(self):
        """Trip geometry and route attributes."""
        key = "trips_view_prepared"
        if key not in self._cache:
            gdf = self.layer("transit.trips_view").copy()
            for col in ("gid", "len_km", "fare", "passenger_capacity", "direction_id"):
                if col in gdf.columns:
                    gdf[col] = pd.to_numeric(gdf[col], errors="coerce")
            self._cache[key] = gdf
        return self._cache[key]

    @property
    def trip_stops_sequence(self) -> pd.DataFrame:
        """Ordered stops per trip, with inter-stop and cumulative distance."""
        key = "tss_prepared"
        if key not in self._cache:
            df = self.table("transit.trip_stops_sequence").copy()
            for col in ("t_id", "distance", "distance_frac",
                        "distance_from_prev", "stop_sequence"):
                if col in df.columns:
                    df[col] = pd.to_numeric(df[col], errors="coerce")
            if "stop_id" in df.columns:
                df["stop_id"] = df["stop_id"].astype(str)
            self._cache[key] = df
        return self._cache[key]

    @property
    def trips_intervals(self) -> pd.DataFrame:
        """Headway per (trip, interval). trip_id refers to transit_trips_view.gid."""
        key = "ti_prepared"
        if key not in self._cache:
            df = self.table("transit.trips_intervals").copy()
            for col in ("trip_id", "interval_id", "headway_secs"):
                if col in df.columns:
                    df[col] = pd.to_numeric(df[col], errors="coerce")
            self._cache[key] = df
        return self._cache[key]

    @property
    def intervals(self) -> pd.DataFrame:
        """Time-of-day intervals, with start/end and the active flag.

        Column names are normalised here so that engines see one spelling
        regardless of which tool wrote the file: the RouteLab export names the
        interval "interval_name" while the external export tool names it
        "name". See core/schema.py, which is the single place to edit when the
        two writers are standardised.
        """
        key = "iv_prepared"
        if key not in self._cache:
            df = normalise_columns(
                self.table("transit.intervals").copy(),
                "transit.intervals", log=self.log,
            )
            for col in ("gid", "active"):
                if col in df.columns:
                    df[col] = pd.to_numeric(df[col], errors="coerce")
            self._cache[key] = df
        return self._cache[key]

    @property
    def vehicles(self) -> pd.DataFrame:
        """Vehicle types and passenger capacity."""
        key = "veh_prepared"
        if key not in self._cache:
            df = self.table("transit.vehicles", required=False).copy()
            for col in ("gid", "passenger_capacity"):
                if col in df.columns:
                    df[col] = pd.to_numeric(df[col], errors="coerce")
            self._cache[key] = df
        return self._cache[key]

    @property
    def raw_frequency_instances(self) -> pd.DataFrame:
        """Individual frequency surveys — the spread the GTFS export averages away.

        Optional: older GeoPackages may not carry it, in which case the headway
        regularity analytic reports that it cannot run rather than crashing.
        """
        key = "freq_prepared"
        if key not in self._cache:
            df = self.table("raw.frequency_instances", required=False).copy()
            if not df.empty:
                for col in ("avg_headway_sec", "headway_sec", "avg_headway_secs"):
                    if col in df.columns:
                        df[col] = pd.to_numeric(df[col], errors="coerce")
            self._cache[key] = df
        return self._cache[key]

    @property
    def raw_frequency_instance_observations(self) -> pd.DataFrame:
        """Individual vehicle sightings within each frequency survey session.

        This is the table that makes a true headway regularity analysis
        possible. Each row is one vehicle observed at the survey point, with
        `arrived_at` and `departed_at` timestamps, so successive departures
        within a session give real observed headways.

        Before this table existed the only available figure was
        raw_frequency_instances.avg_headway_sec, which is the session average
        (duration divided by count) and therefore carries no spread at all.

        Optional: GeoPackages exported before the table was added will not have
        it, in which case the analytic reports that clearly rather than failing.
        """
        key = "freq_obs_prepared"
        if key not in self._cache:
            df = self.table("raw.frequency_instance_observations",
                            required=False).copy()
            if not df.empty:
                for col in ("arrived_at", "departed_at", "onboarding_at",
                            "created_at", "deleted_at"):
                    if col in df.columns:
                        df[col] = pd.to_datetime(df[col], errors="coerce",
                                                 utc=True)
                if "pre_arrival" in df.columns:
                    # Arrives as boolean, 0/1 or "true"/"false" depending on
                    # whether the source was PostGIS or a GeoPackage.
                    df["pre_arrival"] = (
                        df["pre_arrival"].astype(str).str.lower()
                        .isin(("true", "1", "1.0", "t", "yes"))
                    )
            self._cache[key] = df
        return self._cache[key]

    @property
    def terminals(self):
        """Terminal polygons. Optional — older exports may not carry them."""
        key = "terminals_prepared"
        if key not in self._cache:
            gdf = self.layer("transit.terminals", required=False)
            self._cache[key] = gdf
        return self._cache[key]

    @property
    def stops(self):
        """Stop points, with coordinates coerced to numbers."""
        key = "stops_prepared"
        if key not in self._cache:
            gdf = self.layer("transit.stops", required=False)
            if gdf is not None:
                gdf = gdf.copy()
                for col in ("stop_lon", "stop_lat", "gid"):
                    if col in gdf.columns:
                        gdf[col] = pd.to_numeric(gdf[col], errors="coerce")
                if "stop_id" in gdf.columns:
                    gdf["stop_id"] = gdf["stop_id"].astype(str)
            self._cache[key] = gdf
        return self._cache[key]

    @property
    def raw_onboard_instances(self) -> pd.DataFrame:
        """Onboard survey runs. Each row is one observed vehicle journey.

        Needed to scale observed stop activity: raw_stops records what was seen
        on a particular run, so the run count is the denominator that turns a
        raw survey total into a per-run average.
        """
        key = "onboard_prepared"
        if key not in self._cache:
            gdf = self.layer("raw.onboard_instances", required=False)
            df = pd.DataFrame() if gdf is None else pd.DataFrame(
                gdf.drop(columns=[c for c in ("geometry",) if c in gdf.columns]))
            self._cache[key] = df
        return self._cache[key]

    @property
    def raw_stops(self):
        """Observed stop events, including board/alight and the gender split."""
        key = "raw_stops_prepared"
        if key not in self._cache:
            gdf = self.layer("raw.stops", required=False)
            if gdf is not None:
                gdf = gdf.copy()
                for col in ("board", "alight", "board_male", "board_female",
                            "alight_male", "alight_female"):
                    if col in gdf.columns:
                        gdf[col] = pd.to_numeric(gdf[col], errors="coerce")
            self._cache[key] = gdf
        return self._cache[key]

    # ---- description used in provenance ------------------------------------

    def describe_source(self) -> str:
        """Short human-readable description of where the data came from."""
        if getattr(self.source, "mode", None) == "postgres":
            return f"PostGIS SDI connection '{getattr(self.source, 'conn_name', '?')}'"
        return f"GeoPackage {getattr(self.source, 'gpkg_path', '?')}"
