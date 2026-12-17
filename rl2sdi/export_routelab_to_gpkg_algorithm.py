# -*- coding: utf-8 -*-

"""Export RouteLab (Observer) PostGIS to an SDI GeoPackage (read-only).

This tool connects to a RouteLab Postgres/PostGIS database (Observer schema) and
produces a GeoPackage which follows the agreed SDI GeoPackage schema
(transit_*, raw_*, tfc_meta) WITHOUT writing anything back to the RouteLab DB.

Implementation approach (Option A):
  - Use SELECT-only PostGIS queries (CTEs) to reproduce the spatial parts of RL2SDI
    (stop clustering/snapping, stop sequencing, OD stats).
  - Use pandas for headway estimation (same logic as RL2SDI), then apply an
    optional user-provided fallback headway for any remaining null values.
"""

from __future__ import annotations

import os
import contextlib
import sqlite3
from datetime import datetime

import pandas as pd
import geopandas as gpd

from qgis.PyQt.QtCore import QCoreApplication
from qgis.core import (
    QgsProcessingAlgorithm,
    QgsProcessingParameterProviderConnection,
    QgsProcessingParameterString,
    QgsProcessingParameterFileDestination,
    QgsProcessingParameterBoolean,
    QgsProcessingParameterNumber,
)

from ..tfc_tools_common.deps import ensure_deps
from ..tfc_tools_common.sdi_io import postgres_engine_from_qgis_connection
from ..tfc_tools_common.layer_styles import embed_default_forms
from ..tfc_tools_common import sdi_derived
from ..tfc_tools_common.stop_params import (
    StopParams,
    add_stop_params_to_algorithm,
    read_stop_params_from_algorithm,
)

# for icon
from qgis.PyQt.QtGui import QIcon

def _icon_path(*parts):
    # __file__ is inside tfc_tools/rl2sdi/
    here = os.path.dirname(__file__)
    root = os.path.abspath(os.path.join(here, ".."))     # tfc_tools/
    return os.path.join(root, *parts)

def _sqlite_type_from_series(s: pd.Series) -> str:
    if pd.api.types.is_integer_dtype(s):
        return "INTEGER"
    elif pd.api.types.is_float_dtype(s):
        return "REAL"
    elif pd.api.types.is_bool_dtype(s):
        return "INTEGER"
    else:
        return "TEXT"


def _write_df(conn: sqlite3.Connection, name: str, df: pd.DataFrame):
    df = df.copy()

    # Prefer existing gid; create one only if missing or unusable
    use_existing_gid = False
    if "gid" in df.columns:
        gid_test = pd.to_numeric(df["gid"], errors="coerce")
        if gid_test.notna().all() and not gid_test.duplicated().any():
            df["gid"] = gid_test.astype("int64")
            use_existing_gid = True

    if not use_existing_gid:
        if "gid" in df.columns:
            df = df.drop(columns=["gid"])
        df.insert(0, "gid", range(1, len(df) + 1))

    columns_sql = []
    for col in df.columns:
        if col == "gid":
            columns_sql.append('"gid" INTEGER PRIMARY KEY')
        else:
            sql_type = _sqlite_type_from_series(df[col])
            columns_sql.append(f'"{col}" {sql_type}')

    conn.execute(f'DROP TABLE IF EXISTS "{name}"')
    conn.execute(f'CREATE TABLE "{name}" ({", ".join(columns_sql)})')

    df.to_sql(name=name, con=conn, if_exists="append", index=False)


def _write_gdf(gpkg_path: str, layer: str, gdf: gpd.GeoDataFrame):
    if gdf is None:
        return
    if gdf.crs is None:
        gdf = gdf.set_crs("EPSG:4326")
    else:
        gdf = gdf.to_crs("EPSG:4326")
    mode = "w" if not os.path.exists(gpkg_path) else "a"
    gdf.to_file(gpkg_path, layer=layer, driver="GPKG", index=False, mode=mode)


class ExportRouteLabToGeoPackageAlgorithm(QgsProcessingAlgorithm):
    RL_CONN = "rl_connection"
    PROJECT_ID = "project_id"
    OUT_GPKG = "out_gpkg"
    OVERWRITE = "overwrite"
    INCLUDE_RAW = "include_raw"
    INCLUDE_QA = "include_qa"
    FALLBACK_HEADWAY = "fallback_headway"

    def tr(self, s: str) -> str:
        return QCoreApplication.translate(self.__class__.__name__, s)

    def name(self):
        return "export_routelab_to_gpkg"

    def displayName(self):
        return self.tr("Export RouteLab to GeoPackage")

    def group(self):
        return self.tr("01 RouteLab Tools")

    def groupId(self):
        return "rl_tools"
    
    def shortHelpString(self):
        return self.tr("""
    <b>Purpose of the Plugin</b>
    This tool exports RouteLab field survey data into a GeoPackage format.
    The output follows TfC’s standardized schema and can be used without requiring a database connection.<br>

    <b>How to Use the Plugin</b>
    The plugin requires the following inputs:
    1. RouteLab database connection (credentials provided by TfC)
    2. Project ID — the unique identifier for your RouteLab project
    3. Output folder
    4. Local time zone of the survey city (IANA name, e.g. Africa/Cairo) — survey times are
       matched to the intervals in local time; stored in the GeoPackage for later refreshes<br>
                       
    <b>Advanced Parameters</b>
    • Headway fallback value (optional, for trips with missing headway data).
    • Stop-extraction tuning — DBSCAN clustering, snap/terminal/spacing thresholds (meters), direction tolerance, and per-vehicle vs. pooled OD travel-time speeds.<br>

    <b>Outputs</b>
    • GeoPackage containing standardized tables (raw and transit equivalents)<br>
    • A default QGIS edit form embedded in the GeoPackage: the recomputed
    transit_trips_view columns are read-only, and stop_id / agency_id carry
    not-null / unique constraints (supports the edit-in-QGIS, re-export-GTFS workflow).<br>

    <b>Use Cases</b>
    • Offline analysis without PostgreSQL
    • Sharing data across teams
    • Input to GIS2GTFS, Flow, and Revenue Estimator tools<br>

    <b>Documentation</b>
    For more information, refer to the User Guide.
    <a href="https://github.com/transportforcairo/tfc_tools/blob/main/tfc_tools_user_guide.pdf">TfC Tools User Guide</a>
    """)

    def createInstance(self):
        return ExportRouteLabToGeoPackageAlgorithm()
    
    def icon(self):
        return QIcon(_icon_path("icons", "RL-icon.svg"))
    # Optional: some QGIS builds prefer this for SVG
    def svgIconPath(self):
        return _icon_path("icons", "RL-icon.svg")

    # ---- connections -------------------------------------------------
    def _dbapi_conn_from_qgis_connection(self, conn_name: str):
        """Return (engine, dbapi_conn) for a QGIS-managed Postgres connection.

        We intentionally use a DBAPI connection (engine.raw_connection()) for
        pandas/geopandas read_sql/read_postgis to avoid edge-case incompatibilities
        with SQLAlchemy engines in some QGIS/Python combos.
        """
        engine = postgres_engine_from_qgis_connection(conn_name)
        conn = engine.raw_connection()  # DBAPI connection (typically psycopg2)
        return engine, conn

    def _psycopg2_conn_from_qgis_connection(self, conn_name: str):
        """Backward-compatible helper returning a DBAPI connection.

        Some earlier iterations called this method name. We keep it to avoid
        breaking call sites, but internally we still use SQLAlchemy to build
        the connection string, then return a DBAPI connection.
        """
        engine, conn = self._dbapi_conn_from_qgis_connection(conn_name)
        # Stash engine so we can dispose it when closing the DBAPI connection.
        self._dbapi_engine = engine
        return conn

    def initAlgorithm(self, config=None):
        self.addParameter(
            QgsProcessingParameterProviderConnection(
                self.RL_CONN,
                self.tr("RouteLab PostGIS connection"),
                provider="postgres",
            )
        )
        self.addParameter(
            QgsProcessingParameterString(
                self.PROJECT_ID,
                self.tr("RouteLab Project ID"),
            )
        )
        self.addParameter(
            QgsProcessingParameterFileDestination(
                self.OUT_GPKG,
                self.tr("Output GeoPackage"),
                fileFilter="GeoPackage (*.gpkg)",
            )
        )
        self.addParameter(
            QgsProcessingParameterBoolean(
                self.OVERWRITE,
                self.tr("Overwrite output if exists"),
                defaultValue=True,
            )
        )
        self.addParameter(
            QgsProcessingParameterBoolean(
                self.INCLUDE_RAW,
                self.tr("Include raw_* layers"),
                defaultValue=True,
            )
        )
        self.addParameter(
            QgsProcessingParameterBoolean(
                self.INCLUDE_QA,
                self.tr("Include QA layers (clusters, stops_auto)"),
                defaultValue=True,
            )
        )

        p = QgsProcessingParameterNumber(
            self.FALLBACK_HEADWAY,
            self.tr("Headway (seconds) for empty values (optional)"),
            type=QgsProcessingParameterNumber.Type.Integer,
            defaultValue=None,
            optional=True,
        )
        # Older QGIS versions may not expose FlagAdvanced on this parameter type.
        with contextlib.suppress(Exception):
            p.setFlags(p.flags() | QgsProcessingParameterNumber.Flag.FlagAdvanced)
        self.addParameter(p)

        # Local time zone (required: RouteLab has none) + stop-extraction
        # parameters (advanced). Shared with "Refresh SDI Derived Layers" so that
        # editing stops/trips in GIS and refreshing reproduces the same pipeline.
        add_stop_params_to_algorithm(self, timezone_required=True)

    def checkParameterValues(self, parameters, context):
        tz = (self.parameterAsString(parameters, "local_timezone", context) or "").strip()
        try:
            sdi_derived.validate_timezone(tz)
        except ValueError as e:
            return (False, str(e) if tz else
                    "Please give the local time zone of the survey city (e.g. Africa/Cairo). "
                    "It is used to match survey times to the intervals.")
        return super().checkParameterValues(parameters, context)

    # ---- SQL builders -------------------------------------------------
    # All user values are bound via pyformat placeholders (%(name)s) and
    # supplied through a params= dict at execute time. The builders below
    # expect the following binds:
    #   %(pid)s               — RouteLab project_id from the dialog
    #   %(sid)s               — resolved setting_id (UUID from settings table)
    # The derived layers (stops, trip_stops_sequence, od_stats) are built in
    # Python by tfc_tools_common/sdi_derived.py — the same code as "Refresh SDI
    # derived layers" in GeoPackage mode — from the base and raw tables read here.
    # Literal % signs in SQL (e.g. in LIKE '%test%') are escaped as %%.
    @staticmethod
    def _sql_setting_id() -> str:
        # Use ORDER BY id DESC to avoid relying on created_at.
        return (
            "SELECT id FROM settings "
            "WHERE project_id = %(pid)s AND deleted_at IS NULL "
            "ORDER BY id DESC LIMIT 1"
        )

    @staticmethod
    def _cte_vehicles() -> str:
        return """
        rl_agencies AS (
            SELECT * FROM agencies WHERE setting_id = %(sid)s AND deleted_at IS NULL
        ),
        transit_vehicles AS (
            SELECT
                ROW_NUMBER() OVER (ORDER BY name) AS gid,
                name,
                NULL::int AS passenger_capacity
            FROM (
                SELECT DISTINCT name FROM rl_agencies WHERE name IS NOT NULL
            ) x
        )
        """

    @staticmethod
    def _cte_agencies() -> str:
        return """
        rl_agencies AS (
            SELECT * FROM agencies WHERE setting_id = %(sid)s AND deleted_at IS NULL
        ),
        transit_vehicles AS (
            SELECT
                ROW_NUMBER() OVER (ORDER BY name) AS gid,
                name,
                NULL::int AS passenger_capacity
            FROM (
                SELECT DISTINCT name FROM rl_agencies WHERE name IS NOT NULL
            ) x
        ),
        transit_agencies AS (
            SELECT
                ROW_NUMBER() OVER (ORDER BY a.id) AS gid,
                a.name::text AS agency_id,
                a.name::text AS agency_name,
                NULL::text AS agency_url,
                NULL::text AS agency_timezone,
                a.name::text AS common_name,
                (a.serial IS NOT NULL) AS has_serial,
                v.gid AS vehicle_id
            FROM rl_agencies a
            LEFT JOIN transit_vehicles v ON v.name = a.name
        )
        """

    @staticmethod
    def _cte_terminals() -> str:
        return """
        transit_terminals AS (
            SELECT
                ROW_NUMBER() OVER (ORDER BY t.id) AS gid,
                t.name,
                t.id::text AS observer_id,
                -- ST_Multi promotes Polygon to MultiPolygon. The bare
                -- ::geometry(MULTIPOLYGON,4326) typmod cast only *asserts* the
                -- type, it does not convert, so any terminal digitised as a
                -- single Polygon aborted the whole export.
                ST_Multi(t.geometry)::geometry(MULTIPOLYGON,4326) AS geom
            FROM terminals t
            WHERE t.setting_id = %(sid)s
              AND t.deleted_at IS NULL
              AND t.status = 'accepted'
              AND t.geometry IS NOT NULL
              AND ST_IsValid(t.geometry)
              AND (t.name IS NULL OR lower(t.name) NOT LIKE '%%test%%')
        )
        """

    @staticmethod
    def _cte_intervals() -> str:
        return """
        transit_intervals AS (
            SELECT
                ROW_NUMBER() OVER (ORDER BY i.start, i.end, i.id) AS gid,
                to_char(i.start::time, 'HH24:MI:SS') AS start_time,
                to_char(i.end::time,   'HH24:MI:SS') AS end_time,
                i.id::text AS observer_id,
                i.name::text AS name,
                (i.deleted_at IS NULL) AS active
            FROM intervals i
            JOIN frequency_setting_intervals fsi ON i.id = fsi.interval_id
            JOIN frequency_settings fs ON fsi.frequency_setting_id = fs.id
            WHERE fs.setting_id = %(sid)s
        )
        """

    @staticmethod
    def _cte_trips() -> str:
        # trips with stable gid ordering. The f-string here only composes
        # fellow CTE builders that emit their own %%(sid)s bindings — there
        # is no user value interpolated at Python level.
        return f"""
        {ExportRouteLabToGeoPackageAlgorithm._cte_agencies()},
        {ExportRouteLabToGeoPackageAlgorithm._cte_terminals()},
        trips_raw AS (
            SELECT
                v.id::text AS observer_id,
                v.route_id::text AS observer_route_id,
                v.direction::int AS direction_id,
                v.origin_id::text AS origin_id,
                v.destination_id::text AS destination_id,
                v.agency::text AS agency,
                v.bus_number::text AS agency_serial,
                NULLIF(v.fare::text,'')::double precision AS fare,
                v.geometry::geometry(LINESTRING,4326) AS geom
            FROM v_trips_ext v
            WHERE v.setting_id = %(sid)s
              AND v.deleted_at IS NULL
              AND v.geometry IS NOT NULL
              AND ST_IsValid(v.geometry)
        ),
        transit_trips AS (
            SELECT
                ROW_NUMBER() OVER (ORDER BY tr.observer_id) AS gid,
                o.gid AS o_id,
                d.gid AS d_id,
                a.gid AS agency_id,
                tr.direction_id,
                tr.observer_id,
                tr.observer_route_id,
                COALESCE(tr.fare, (
                    SELECT CEIL(AVG(fare)) FROM trips_raw WHERE fare IS NOT NULL
                )) AS fare,
                tr.agency_serial,
                3 AS route_type,
                'Ground_Daily'::text AS service_id,
                tr.geom
            FROM trips_raw tr
            JOIN transit_terminals o ON o.observer_id = tr.origin_id
            JOIN transit_terminals d ON d.observer_id = tr.destination_id
            JOIN transit_agencies a ON a.agency_id = tr.agency
            WHERE (o.name IS NULL OR lower(o.name) NOT LIKE '%%test%%')
              AND (d.name IS NULL OR lower(d.name) NOT LIKE '%%test%%')
        )
        """  # nosec B608 — only composes sibling builders; no user values in f-string

    @staticmethod
    def _sql_trips_view() -> str:
        return f"""
        WITH
        {ExportRouteLabToGeoPackageAlgorithm._cte_trips()}
        SELECT
            t0.gid AS gid,
            t0.observer_route_id AS route_id,
            t0.route_type AS route_type,
            t0.service_id AS service_id,
            CONCAT(t1.common_name, ' ', t0.agency_serial) AS route_short,
            CASE
                WHEN LOWER(origin_terminal.name) > LOWER(dest_terminal.name)
                    THEN CONCAT(dest_terminal.name,' - ',origin_terminal.name)
                ELSE CONCAT(origin_terminal.name,' - ',dest_terminal.name)
            END AS route_long,
            t0.observer_id AS observer_id,
            t0.direction_id AS direction_id,
            t0.o_id AS o_id,
            t0.d_id AS d_id,
            t0.geom AS geom,
            origin_terminal.name AS origin,
            dest_terminal.name AS destination,
            t1.agency_id AS agency_id,
            v.name AS vehicle_name,
            v.passenger_capacity AS passenger_capacity,
            CONCAT(origin_terminal.name, '-', dest_terminal.name) AS trip_short,
            t0.fare AS fare,
            ST_Length(t0.geom::geography)/1000.0 AS len_km
        FROM transit_trips t0
        LEFT JOIN transit_agencies t1 ON t0.agency_id = t1.gid
        LEFT JOIN transit_vehicles v ON t1.vehicle_id = v.gid
        LEFT JOIN transit_terminals origin_terminal ON t0.o_id = origin_terminal.gid
        LEFT JOIN transit_terminals dest_terminal ON t0.d_id = dest_terminal.gid
        """  # nosec B608 — only composes sibling builders; no user values in f-string

    @staticmethod
    def _cte_raw_stops() -> str:
        # raw stop events from onboard_instance_stops
        return """
        r AS (
            SELECT id AS route_id FROM routes WHERE setting_id = %(sid)s AND deleted_at IS NULL
        ),
        t AS (
            SELECT id AS trip_id FROM trips JOIN r ON trips.route_id = r.route_id WHERE deleted_at IS NULL
        ),
        oi AS (
            SELECT id AS oi_id, onboard_instances.trip_id, status, valid
            FROM onboard_instances JOIN t ON onboard_instances.trip_id = t.trip_id
            WHERE deleted_at IS NULL
        ),
        raw_stops AS (
            SELECT
                ROW_NUMBER() OVER () AS gid,
                NULLIF(TRIM(tp.name), '') AS raw_name,
                tp.onboard_instance_id::text AS onboard_instance_observer_id,
                oi.trip_id::text AS onboard_trip_id,   -- links to transit_trips.observer_id → direction_id
                tp.created_at AS created_at,
                tp.alight As alight,
                tp.board AS board,
                NULLIF(BTRIM(tp.board_categorized  ->> 'male'),   '')::numeric AS board_male,
                NULLIF(BTRIM(tp.board_categorized  ->> 'female'), '')::numeric AS board_female,
                NULLIF(BTRIM(tp.alight_categorized ->> 'male'),   '')::numeric AS alight_male,
                NULLIF(BTRIM(tp.alight_categorized ->> 'female'), '')::numeric AS alight_female,
                tp.geometry::geometry(POINT,4326) AS geom
            FROM onboard_instance_stops tp
            JOIN oi ON tp.onboard_instance_id = oi.oi_id
            WHERE tp.deleted_at IS NULL
              AND tp.geometry IS NOT NULL
              AND ST_IsValid(tp.geometry)
        )
        """

    # ---- main ---------------------------------------------------------
    def processAlgorithm(self, parameters, context, feedback):
        ensure_deps(show_ui=True)

        rl_conn = self.parameterAsConnectionName(parameters, self.RL_CONN, context)
        project_id = self.parameterAsString(parameters, self.PROJECT_ID, context)
        out_gpkg = self.parameterAsFileOutput(parameters, self.OUT_GPKG, context)
        overwrite = self.parameterAsBool(parameters, self.OVERWRITE, context)
        include_raw = self.parameterAsBool(parameters, self.INCLUDE_RAW, context)
        include_qa = self.parameterAsBool(parameters, self.INCLUDE_QA, context)
        fallback = self.parameterAsInt(parameters, self.FALLBACK_HEADWAY, context)
        if fallback is not None and fallback <= 0:
            fallback = None

        # Read stop-extraction parameters (advanced; defaults preserved if untouched).
        stop_params = read_stop_params_from_algorithm(self, parameters, context)
        feedback.pushInfo(f"Stop-extraction parameters: {stop_params.describe()}")

        if os.path.exists(out_gpkg):
            if overwrite:
                os.remove(out_gpkg)
            else:
                raise Exception(f"Output already exists: {out_gpkg}")

        # If file exists (overwrite=False), verify it's a real gpkg/sqlite
        if os.path.exists(out_gpkg):
            con = sqlite3.connect(out_gpkg)
            try:
                cur = con.cursor()
                cur.execute("SELECT name FROM sqlite_master WHERE type='table' AND name='gpkg_spatial_ref_sys'")
                ok = cur.fetchone() is not None
            finally:
                con.close()
            if not ok:
                raise Exception("Output file exists but is not a valid GeoPackage. Delete it or enable overwrite.")

        pg_conn = self._psycopg2_conn_from_qgis_connection(rl_conn)
        feedback.pushInfo("Connecting to RouteLab Postgres (read-only)…")

        # Resolve setting_id — project_id bound via params, never interpolated.
        setting_df = pd.read_sql_query(
            self._sql_setting_id(),
            con=pg_conn,
            params={"pid": project_id},
        )
        if setting_df.empty:
            raise Exception(f"Could not find setting_id for project_id={project_id}")
        setting_id = str(setting_df.iloc[0]["id"])
        feedback.pushInfo(f"Using setting_id={setting_id}")

        # Single bind dict used by every subsequent query. psycopg2 ignores
        # keys a given query doesn't reference, so reusing one dict is safe.
        q = {
            "sid":                 setting_id,
            "pid":                 project_id,
        }
        local_timezone = sdi_derived.validate_timezone(stop_params.local_timezone)

        # Base tables
        vehicles_sql  = f"WITH {self._cte_vehicles()}  SELECT * FROM transit_vehicles"   # nosec B608 — composes parameterized builder
        agencies_sql  = f"WITH {self._cte_agencies()}  SELECT * FROM transit_agencies"   # nosec B608 — composes parameterized builder
        intervals_sql = f"WITH {self._cte_intervals()} SELECT * FROM transit_intervals"  # nosec B608 — composes parameterized builder
        terminals_sql = f"WITH {self._cte_terminals()} SELECT * FROM transit_terminals"  # nosec B608 — composes parameterized builder
        trips_sql     = f"WITH {self._cte_trips()}     SELECT * FROM transit_trips"      # nosec B608 — composes parameterized builder

        vehicles  = pd.read_sql_query(vehicles_sql,  con=pg_conn, params=q)
        agencies  = pd.read_sql_query(agencies_sql,  con=pg_conn, params=q)
        agencies["agency_timezone"] = local_timezone   # GTFS agency_timezone
        intervals = pd.read_sql_query(intervals_sql, con=pg_conn, params=q)
        terminals = gpd.read_postgis(terminals_sql,  con=pg_conn, geom_col="geom", params=q)
        trips     = gpd.read_postgis(trips_sql,      con=pg_conn, geom_col="geom", params=q)

        # trips_view
        feedback.pushInfo("Computing transit.trips_view …")
        trips_view = gpd.read_postgis(self._sql_trips_view(), con=pg_conn, geom_col="geom", params=q)

        # Headway estimation (pandas) using frequency instances
        feedback.pushInfo("Estimating headways …")
        freq = pd.read_sql_query(
            "select * from v_frequency_instances_ext "
            "where setting_id = %(sid)s and deleted_at is null",
            con=pg_conn,
            params=q,
        )
        # Filter + aggregate (same logic as RL2SDI)
        if not freq.empty:
            freq = freq.copy()
            # Some deployments may have null origin/destination
            freq["origin"] = freq.get("origin")
            freq["destination"] = freq.get("destination")
            mask = True
            if "origin" in freq.columns:
                mask = mask & (~freq.origin.astype(str).str.lower().str.contains("test", na=False))
            if "destination" in freq.columns:
                mask = mask & (~freq.destination.astype(str).str.lower().str.contains("test", na=False))
            if "status" in freq.columns:
                mask = mask & (freq.status == "finished")
            freq2 = (
                freq.loc[mask, ["trip_id", "interval", "avg_headway_sec"]]
                .groupby(["trip_id", "interval"], as_index=False)
                .agg({"avg_headway_sec": "mean"})
            )
        else:
            freq2 = pd.DataFrame(columns=["trip_id", "interval", "avg_headway_sec"])

        intervals_map = intervals[["gid", "observer_id"]].rename(columns={"gid": "interval_gid", "observer_id": "interval"})
        trips_df = trips.drop(columns=["geom"]).copy()
        # cross join
        trips_x = trips_df.merge(intervals_map, how="cross")
        trips_x = trips_x.merge(
            freq2,
            left_on=["observer_id", "interval"],
            right_on=["trip_id", "interval"],
            how="left",
        )
        # Fill within route+interval
        trips_x["avg_headway_sec"] = trips_x.groupby(["observer_route_id", "interval"], dropna=False)["avg_headway_sec"].transform(lambda s: s.ffill().bfill())
        trips_x["avg_headway_agency_interval"] = trips_x.groupby(["agency_id", "interval"], dropna=False)["avg_headway_sec"].transform("mean")
        trips_x["ratio_headway"] = trips_x["avg_headway_sec"] / trips_x["avg_headway_agency_interval"]
        trips_x["avg_ratio_headway"] = trips_x.groupby(["observer_route_id"], dropna=False)["ratio_headway"].transform("mean")
        trips_x["headway_estimation_method"] = trips_x["avg_headway_sec"].isna().map(lambda x: "from_similar_agency_interval" if x else "from_own_freq_surveys")
        trips_x["final_headway"] = (trips_x["avg_headway_sec"].fillna(trips_x["avg_ratio_headway"] * trips_x["avg_headway_agency_interval"]).apply(pd.to_numeric, errors="coerce")).apply(lambda v: None if pd.isna(v) else float(v))
        # floor
        trips_x["final_headway"] = trips_x["final_headway"].apply(lambda v: None if pd.isna(v) else float(int(v // 1)))
        if fallback is not None:
            miss = trips_x["final_headway"].isna()
            if miss.any():
                trips_x.loc[miss, "final_headway"] = float(fallback)
                trips_x.loc[miss, "headway_estimation_method"] = "from_user_default"

        trips_intervals = trips_x[["gid", "final_headway", "interval_gid", "headway_estimation_method"]].rename(
            columns={"gid": "trip_id", "final_headway": "headway_secs", "interval_gid": "interval_id"}
        )

        # Raw layers (optional)
        raw_stops = raw_trackpoints = raw_onboard = raw_identification = raw_frequency = None
        raw_frequency_observations = None
        # Survey stops, trackpoints and instances are always read: the derived
        # layers are built from them. They are written out only if include_raw.
        feedback.pushInfo("Reading survey layers …")
        raw_stops = gpd.read_postgis(
            f"""
            WITH {self._cte_raw_stops()}
            SELECT *
            FROM raw_stops
            """,  # nosec B608 — composes parameterized builder
            con=pg_conn,
            geom_col="geom",
            params=q,
        )
        raw_trackpoints = gpd.read_postgis(
            """
            WITH
            r AS (SELECT id AS route_id FROM routes WHERE setting_id = %(sid)s AND deleted_at IS NULL),
            t AS (SELECT id AS trip_id FROM trips JOIN r ON trips.route_id = r.route_id WHERE deleted_at IS NULL),
            oi AS (
                SELECT id AS oi_id, status, valid
                FROM onboard_instances JOIN t ON onboard_instances.trip_id = t.trip_id
                WHERE deleted_at IS NULL
            )
            SELECT
                ROW_NUMBER() OVER () AS gid,
                tp.timestamp AS timestamp,
                tp.onboard_instance_id::text AS onboard_instance_id,
                oi.status AS onboard_instance_status,
                oi.valid AS onboard_instance_valid,
                tp.geometry::geometry(POINT,4326) AS geom
            FROM onboard_instance_track_points tp
            JOIN oi ON tp.onboard_instance_id = oi.oi_id
            WHERE tp.deleted_at IS NULL AND tp.geometry IS NOT NULL AND ST_IsValid(tp.geometry)
            """,
            con=pg_conn,
            geom_col="geom",
            params=q,
        )
        raw_onboard = gpd.read_postgis(
            "select * from v_onboard_instances_ext "
            "where project_id = %(pid)s and deleted_at is null "
            "and geometry is not null and ST_IsValid(geometry)",
            con=pg_conn,
            geom_col="geometry",
            params=q,
        )
        if include_raw:
            feedback.pushInfo("Exporting raw layers …")
            raw_identification = gpd.read_postgis(
                """
                select *
                from v_terminal_trips_ext
                where project_id = %(pid)s
                and deleted_at is null
                and geometry is not null
                and ST_IsValid(geometry)
                """,
                con=pg_conn,
                geom_col="geometry",
                params=q,
            )

            raw_frequency = gpd.read_postgis(
                """
                select *
                from v_frequency_instances_ext
                where project_id = %(pid)s
                and deleted_at is null
                and geometry is not null
                and ST_IsValid(geometry)
                """,
                con=pg_conn,
                geom_col="geometry",
                params=q,
            )

            # One row per observed vehicle passage -- the rows that
            # v_frequency_instances_ext.avg_headway_sec aggregates over.
            # frequency_instance_observations.geometry is a nullable point, so
            # it is COALESCEd onto the parent instance's survey-point geometry;
            # geom_source records which one was used.
            try:
                raw_frequency_observations = gpd.read_postgis(
                    """
                    select
                        o.id,
                        o.frequency_instance_id,
                        o.status,
                        o.pre_arrival,
                        o.departed_occupancy,
                        o.arrived_occupancy,
                        o.arrived_at,
                        o.onboarding_at,
                        o.departed_at,
                        o.created_at,
                        o.deleted_at,
                        o.updated_at,
                        o.metadata::text            as metadata,
                        o.geometry_properties::text as geometry_properties,
                        f.trip_id                   as trip_id,
                        f."interval"                as "interval",
                        f.status                    as frequency_instance_status,
                        f.project_id                as project_id,
                        f.setting_id                as setting_id,
                        case
                            when o.geometry is not null then 'observation'
                            when f.geometry is not null then 'frequency_instance'
                        end                         as geom_source,
                        coalesce(o.geometry, f.geometry) as geometry
                    from frequency_instance_observations o
                    join v_frequency_instances_ext f
                      on o.frequency_instance_id = f.id
                    where f.project_id = %(pid)s
                      and o.deleted_at is null
                      and (
                            coalesce(o.geometry, f.geometry) is null
                            or ST_IsValid(coalesce(o.geometry, f.geometry))
                          )
                    """,
                    con=pg_conn,
                    geom_col="geometry",
                    params=q,
                )
            except Exception as e:
                # Non-fatal: supplementary QA layer, and this tool is read-only.
                feedback.reportError(
                    f"Warning: raw_frequency_instance_observations was not exported ({e}). "
                    "Continuing without it."
                )
                raw_frequency_observations = None

        pg_conn.close()
        # Best-effort cleanup: engine disposal can fail if already closed. Non-fatal.
        with contextlib.suppress(Exception):
            getattr(self, "_dbapi_engine", None) and self._dbapi_engine.dispose()

        # Derived layers (shared with "Refresh SDI derived layers", GeoPackage mode)
        feedback.pushInfo("Building stops, trip stop sequence and OD stats …")
        onboard_df = pd.DataFrame(raw_onboard.drop(columns=raw_onboard.geometry.name))
        derived = sdi_derived.build_derived_layers(
            trips=trips, trips_view=trips_view, agencies=agencies, vehicles=vehicles,
            intervals=intervals, raw_stops=raw_stops, onboard=onboard_df,
            trackpoints=raw_trackpoints, existing_stops=None, params=stop_params,
            local_timezone=local_timezone, rebuild_stops=True, feedback=feedback,
        )
        stops = derived["stops"]
        stops_auto = derived["stops_auto"]
        stop_clusters = derived["stop_clusters"]
        stop_points = derived["stop_points"]
        trip_stops_sequence = derived["trip_stops_sequence"]
        od_stats = derived["od_stats"]

        # Write GeoPackage
        feedback.pushInfo("Writing GeoPackage…")

        _write_gdf(out_gpkg, "transit_terminals", terminals)

        with sqlite3.connect(out_gpkg) as conn:
            meta = pd.DataFrame(
                [
                    {
                        "schema_name": "tfc_rl_sdi_gpkg",
                        "schema_version": "0.2",
                        "exported_at": datetime.now().isoformat(timespec="seconds"),
                        "routelab_project_id": project_id,
                        "generator": "TfC Tools: Export RouteLab to GeoPackage (read-only)",
                        "notes": None,
                    }
                ]
            )
            _write_df(conn, "tfc_meta", meta)
            _write_df(conn, "transit_vehicles", vehicles)
            _write_df(conn, "transit_agencies", agencies)
            # _write_df(conn, "transit_intervals", intervals.rename(columns={"name": "interval_name"}) if "name" in intervals.columns and "interval_name" not in intervals.columns else intervals)
            _write_df(conn, "transit_intervals", intervals)
            _write_df(conn, "transit_trips_intervals", trips_intervals)
            _write_df(conn, "transit_trip_stops_sequence", trip_stops_sequence)

        _write_gdf(out_gpkg, "transit_trips", trips)
        _write_gdf(out_gpkg, "transit_trips_view", trips_view)
        _write_gdf(out_gpkg, "transit_stops", stops)
        _write_gdf(out_gpkg, "transit_od_stats", od_stats)

        if stops_auto is not None and not stops_auto.empty:
            _write_gdf(out_gpkg, sdi_derived.STOPS_AUTO_LAYER, stops_auto)
        if include_qa:
            for layer, g in ((sdi_derived.STOP_POINTS_LAYER, stop_points),
                             (sdi_derived.STOP_CLUSTERS_LAYER, stop_clusters)):
                if g is not None and not g.empty:
                    _write_gdf(out_gpkg, layer, g)

        if include_raw:
            if raw_stops is not None:
                _write_gdf(out_gpkg, "raw_stops", raw_stops)
            if raw_trackpoints is not None:
                _write_gdf(out_gpkg, "raw_trackpoints", raw_trackpoints)
            if raw_onboard is not None:
                _write_gdf(out_gpkg, "raw_onboard_instances", raw_onboard)
            if raw_identification is not None:
                _write_gdf(out_gpkg, "raw_identification_instances", raw_identification)
            if raw_frequency is not None:
                _write_gdf(out_gpkg, "raw_frequency_instances", raw_frequency)
            if raw_frequency_observations is not None:
                _write_gdf(out_gpkg, "raw_frequency_instance_observations", raw_frequency_observations)

        import json
        sdi_derived.write_build_info_gpkg(out_gpkg, {
            "local_timezone": local_timezone,
            "metric_epsg": derived["metric_epsg"],
            "params": json.dumps(stop_params.as_dict(), sort_keys=True),
            "built_at": datetime.now().isoformat(timespec="seconds"),
        })
        embed_default_forms(out_gpkg, feedback)
        feedback.pushInfo(f"GeoPackage written: {out_gpkg}")
        return {"OUT_GPKG": out_gpkg}
