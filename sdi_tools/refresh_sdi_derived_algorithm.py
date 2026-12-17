# -*- coding: utf-8 -*-

from __future__ import annotations

import os
import sqlite3
import contextlib
from dataclasses import dataclass
from typing import Optional

import pandas as pd
import geopandas as gpd

from qgis.PyQt.QtCore import QCoreApplication
from qgis.core import (
    QgsProcessingAlgorithm,
    QgsProcessingParameterEnum,
    QgsProcessingParameterProviderConnection,
    QgsProcessingParameterFile,
    QgsProcessingParameterBoolean,
    QgsProcessingParameterDefinition,
)

from ..tfc_tools_common import ensure_paths, ensure_deps
from ..tfc_tools_common.sdi_source_toggle_wrapper import source_toggle_metadata
from ..tfc_tools_common.sdi_io import SDISource, postgres_engine_from_qgis_connection, read_df
from ..tfc_tools_common.layer_styles import embed_default_forms
from ..validation.gtfs_attributes import validate_gtfs_attributes
from ..validation.key_repair import plan_key_repairs, apply_key_repairs
from ..tfc_tools_common.stop_params import (
    StopParams,
    add_stop_params_to_algorithm,
    read_stop_params_from_algorithm,
)
from ..tfc_tools_common import sdi_derived
from ..tfc_tools_common.sdi_derived_sql import rebuild_postgres_derived

# for icon
from qgis.PyQt.QtGui import QIcon

def _icon_path(*parts):
    # __file__ is inside tfc_tools/rl2sdi/
    here = os.path.dirname(__file__)
    root = os.path.abspath(os.path.join(here, ".."))     # tfc_tools/
    return os.path.join(root, *parts)

ensure_paths()


def _sqlite_type_from_series(s: pd.Series) -> str:
    if pd.api.types.is_integer_dtype(s):
        return "INTEGER"
    if pd.api.types.is_float_dtype(s):
        return "REAL"
    if pd.api.types.is_bool_dtype(s):
        return "INTEGER"
    return "TEXT"


def _write_df(conn: sqlite3.Connection, name: str, df: pd.DataFrame):
    df = df.copy()
    if "gid" in df.columns:
        df["gid"] = pd.to_numeric(df["gid"], errors="coerce")
        if df["gid"].isna().any():
            raise ValueError(f"Table '{name}': existing 'gid' contains null/non-numeric values.")
        if df["gid"].duplicated().any():
            raise ValueError(f"Table '{name}': existing 'gid' is not unique.")
        df["gid"] = df["gid"].astype("int64")
    else:
        df.insert(0, "gid", range(1, len(df) + 1))

    cols_sql = []
    for col in df.columns:
        if col == "gid":
            cols_sql.append('"gid" INTEGER PRIMARY KEY')
        else:
            cols_sql.append(f'"{col}" {_sqlite_type_from_series(df[col])}')

    conn.execute(f'DROP TABLE IF EXISTS "{name}"')
    conn.execute(f'CREATE TABLE "{name}" ({", ".join(cols_sql)})')
    df.to_sql(name=name, con=conn, if_exists="append", index=False)


def _write_gdf(gpkg_path: str, layer: str, gdf: gpd.GeoDataFrame):
    gdf = gdf.copy()
    if gdf.crs is None:
        gdf = gdf.set_crs("EPSG:4326")
    else:
        gdf = gdf.to_crs("EPSG:4326")
    gdf.to_file(gpkg_path, layer=layer, driver="GPKG", index=False)


@dataclass
class LayerRequirement:
    postgres_name: str
    gpkg_name: str
    spatial: bool = False
    geom_col: str = "geom"
    required: bool = True


class RefreshSDIDerivedLayersAlgorithm(QgsProcessingAlgorithm):
    SDI_SOURCE = "SDI_SOURCE"
    SDI_CONNECTION = "SDI_CONNECTION"
    SDI_GPKG = "SDI_GPKG"
    INCLUDE_QA = "INCLUDE_QA"
    STRICT_VALIDATION = "STRICT_VALIDATION"
    APPLY_KEY_REPAIRS = "APPLY_KEY_REPAIRS"
    REBUILD_STOPS = "REBUILD_STOPS"
    FORCE_FULL = "FORCE_FULL"

    def tr(self, s: str) -> str:
        return QCoreApplication.translate(self.__class__.__name__, s)

    def name(self):
        return "refresh_sdi_derived_layers"

    def displayName(self):
        return self.tr("Refresh SDI derived layers")

    def group(self):
        return self.tr("02 GIS Tools")

    def groupId(self):
        return "gis_tools"

    def createInstance(self):
        return RefreshSDIDerivedLayersAlgorithm()
    
    def shortHelpString(self):
        return """
        <b>Purpose of the Plugin</b>
        This tool refreshes SDI-derived layers in either:
        • a Postgres SDI database connection, or
        • an SDI GeoPackage exported by TfC Tools.
        It rebuilds the derived layers that are within scope of the refresher.<br>

        <b>Core refreshed layers:</b>
        • <code>transit_stop_clusters</code>
        • <code>transit_stops_auto</code>
        • <code>transit_trips_view</code>
        • <code>transit_trip_stops_sequence</code>
        • <code>transit_od_stats</code><br>

        <b>How to Use the Plugin</b>
        The plugin requires the following inputs:
        1. Input type / source selector
        2. Postgres connection OR GeoPackage path
        3. Include QA layers: if checked, the tool also attempts to refresh QA outputs<br>
                       
        <b>GTFS editing workflow</b>
        This tool is the hub for the "edit layers in QGIS, then re-export GTFS" workflow.
        Before rebuilding, it validates the GTFS-bound source attributes (stop/agency ids,
        route_type, agency timezone, interval times, headways, and cross-layer foreign keys)
        and reports any problems. Exported GeoPackages also carry a default edit form that
        marks the recomputed <code>transit_trips_view</code> columns (route_short, route_long,
        origin, destination, vehicle_name, passenger_capacity, …) read-only, and enforces
        not-null / unique constraints on <code>stop_id</code> and <code>agency_id</code>.<br>

        <b>Advanced Parameters</b>
        • Strict validation — abort the refresh if any GTFS-attribute error is found. Default
        off: issues are reported as warnings and the refresh continues.<br>
        • Apply safe key repairs — write the unambiguous key fixes back to the GeoPackage
        (agency_id stored as a gid → its text code; integer FK columns stored as "1.0" → 1).
        Default off: the fixes are only reported, never applied automatically.<br>
        • Stop-extraction tuning — DBSCAN clustering, snap/terminal/spacing thresholds (meters),
        direction tolerance, and per-vehicle vs. pooled OD travel-time speeds.<br>
        • Force a full rebuild (PostGIS) — re-create the views even when the settings are unchanged.<br>

        <b>Local time zone</b>
        Survey times are matched to the intervals in the city's local time. Give the IANA name
        (e.g. Africa/Cairo) once; it is stored with the data and reused by later refreshes.
        If none is given or stored, the agencies' agency_timezone is used (with a warning).<br>

        <b>Stops</b>
        Rows of transit_stops with stop_source = 'auto' are rebuilt from the survey; every other
        row (e.g. 'manual') is kept. A transit_stops layer without a stop_source column is never
        changed (the new auto stops are written to transit_stops_auto instead).<br>

        <b>Outputs</b>
        Updated tables inside the SDI or GeoPackage<br>

        <b>Notes</b>
        • In GeoPackage mode, layers/tables are overwritten in place.
        • If optional QA layers are requested but missing, the tool warns and continues.
        • This tool only refreshes layers that have an equivalent supported in the GeoPackage workflow.<br>

        <b>Documentation</b>
        For more information, refer to the User Guide.
        <a href="https://github.com/transportforcairo/tfc_tools/blob/main/tfc_tools_user_guide.pdf">TfC Tools User Guide</a>
        """

    def icon(self):
        return QIcon(_icon_path("icons", "GIS-icon.svg"))
    # Optional: some QGIS builds prefer this for SVG
    def svgIconPath(self):
        return _icon_path("icons", "GIS-icon.svg")
    
    def initAlgorithm(self, config=None):
        src_param = QgsProcessingParameterEnum(
            self.SDI_SOURCE,
            self.tr("SDI data source"),
            options=[
                "PostGIS (QGIS connection)",
                "GeoPackage (RouteLab / SDI export)",
            ],
            defaultValue=0,
        )
        src_param.setMetadata(source_toggle_metadata({
            "0": [self.SDI_CONNECTION],
            "1": [self.SDI_GPKG],
        }))
        self.addParameter(src_param)

        self.addParameter(
            QgsProcessingParameterProviderConnection(
                self.SDI_CONNECTION,
                self.tr("SDI PostGIS connection (required when SDI data source = PostGIS)"),
                provider="postgres",
            )
        )
        self.parameterDefinition(self.SDI_CONNECTION).setFlags(
            self.parameterDefinition(self.SDI_CONNECTION).flags() | QgsProcessingParameterDefinition.Flag.FlagOptional
        )

        self.addParameter(
            QgsProcessingParameterFile(
                self.SDI_GPKG,
                self.tr("SDI GeoPackage (required when SDI data source = GeoPackage)"),
                behavior=QgsProcessingParameterFile.Behavior.File,
                fileFilter="GeoPackage (*.gpkg)",
                optional=True,
            )
        )

        self.addParameter(
            QgsProcessingParameterBoolean(
                self.INCLUDE_QA,
                self.tr("Include QA layers (_stop_points, _stop_clusters)"),
                defaultValue=False,
            )
        )

        self.addParameter(
            QgsProcessingParameterBoolean(
                self.REBUILD_STOPS,
                self.tr("Rebuild the auto stops in transit_stops (rows with stop_source = 'auto'; "
                        "other rows are always kept)"),
                defaultValue=True,
            )
        )

        force_param = QgsProcessingParameterBoolean(
            self.FORCE_FULL,
            self.tr("PostGIS: force a full rebuild of the views (instead of a refresh)"),
            defaultValue=False,
        )
        with contextlib.suppress(Exception):
            force_param.setFlags(force_param.flags() | QgsProcessingParameterDefinition.Flag.FlagAdvanced)
        self.addParameter(force_param)

        # Pre-flight validation of GTFS-bound source attributes. Always runs and
        # reports; strict mode aborts the refresh if any ERROR-level issue is
        # found instead of merely warning.
        strict_param = QgsProcessingParameterBoolean(
            self.STRICT_VALIDATION,
            self.tr("Strict validation (abort on GTFS attribute errors)"),
            defaultValue=False,
        )
        with contextlib.suppress(Exception):
            strict_param.setFlags(strict_param.flags() | QgsProcessingParameterDefinition.Flag.FlagAdvanced)
        self.addParameter(strict_param)

        # Safe key repairs (spec section 9). Detection always runs and reports;
        # this flag controls whether the unambiguous fixes (agency gid->code,
        # numeric-key canonicalization) are actually written back to the gpkg.
        repair_param = QgsProcessingParameterBoolean(
            self.APPLY_KEY_REPAIRS,
            self.tr("Apply safe key repairs (agency gid→code, numeric key fixes)"),
            defaultValue=False,
        )
        with contextlib.suppress(Exception):
            repair_param.setFlags(repair_param.flags() | QgsProcessingParameterDefinition.Flag.FlagAdvanced)
        self.addParameter(repair_param)

        # Stop-extraction parameters (all advanced, all with sensible defaults).
        # Must match the defaults used by rl2sdi so that re-running refresh
        # after editing stops/trips in GIS reproduces the same pipeline.
        add_stop_params_to_algorithm(self)

    def checkParameterValues(self, parameters, context):
        source_mode = self.parameterAsEnum(parameters, self.SDI_SOURCE, context)
        connection_name = self.parameterAsString(parameters, self.SDI_CONNECTION, context)
        gpkg_path = self.parameterAsFile(parameters, self.SDI_GPKG, context)

        if source_mode == 0:
            if not connection_name:
                return (False, self.tr("Please choose an SDI PostGIS connection."))
        else:
            if not gpkg_path:
                return (False, self.tr("Please select an SDI GeoPackage file."))
            if not os.path.exists(gpkg_path):
                return (False, self.tr("The selected GeoPackage path does not exist."))
            if not gpkg_path.lower().endswith(".gpkg"):
                return (False, self.tr("The selected file is not a .gpkg GeoPackage."))

        tz = (self.parameterAsString(parameters, "local_timezone", context) or "").strip()
        if tz:
            try:
                sdi_derived.validate_timezone(tz)
            except ValueError as e:
                return (False, str(e))
        return super().checkParameterValues(parameters, context)

    def processAlgorithm(self, parameters, context, feedback):
        source_mode = self.parameterAsEnum(parameters, self.SDI_SOURCE, context)
        include_qa = self.parameterAsBool(parameters, self.INCLUDE_QA, context)
        strict = self.parameterAsBool(parameters, self.STRICT_VALIDATION, context)
        apply_repairs = self.parameterAsBool(parameters, self.APPLY_KEY_REPAIRS, context)
        rebuild_stops = self.parameterAsBool(parameters, self.REBUILD_STOPS, context)
        force_full = self.parameterAsBool(parameters, self.FORCE_FULL, context)

        # Read stop-extraction parameters (defaults preserved if untouched).
        stop_params = read_stop_params_from_algorithm(self, parameters, context)
        feedback.pushInfo(f"Stop-extraction parameters: {stop_params.describe()}")

        if source_mode == 0:
            ensure_deps(show_ui=True)
            conn_name = self.parameterAsConnectionName(parameters, self.SDI_CONNECTION, context)
            source = SDISource(mode="postgres", conn_name=conn_name)
            self._run_preflight_validation(source, strict, feedback)
            self._refresh_postgres(conn_name, include_qa, stop_params, feedback,
                                   rebuild_stops=rebuild_stops, force_full=force_full)
            return {"SDI_CONNECTION": conn_name}

        gpkg_path = self.parameterAsFile(parameters, self.SDI_GPKG, context)
        source = SDISource(mode="gpkg", gpkg_path=gpkg_path)
        self._run_preflight_validation(source, strict, feedback)
        self._run_key_repairs(source, gpkg_path, apply_repairs, feedback)
        self._refresh_gpkg(gpkg_path, include_qa, stop_params, feedback, rebuild_stops=rebuild_stops)
        return {"SDI_GPKG": gpkg_path}

    # ---------------- Safe key repairs (spec section 9) ----------------

    # Physical layer name -> SDI table read for key repair.
    _REPAIR_TABLES = {
        "transit_agencies": "transit.agencies",
        "transit_trips_view": "transit.trips_view",
        "transit_trips": "transit.trips",
        "transit_trips_intervals": "transit.trips_intervals",
    }

    def _run_key_repairs(self, source: SDISource, gpkg_path: str, apply_repairs: bool, feedback):
        """Detect (and optionally apply) the safe cross-source key repairs.

        Detection + reporting always runs. The gpkg is only mutated when
        apply_repairs is True. Runs before the rebuild so cleaner keys flow into
        the derived-layer joins. GeoPackage mode only — the PostGIS source is
        read-only materialized views.
        """
        tables = {}
        for phys, logical in self._REPAIR_TABLES.items():
            try:
                tables[phys] = read_df(source, logical)
            except Exception:
                tables[phys] = None

        try:
            plan = plan_key_repairs(tables)
        except Exception as e:
            feedback.reportError(f"Key-repair detection failed ({e}); skipping.")
            return

        if plan.is_empty:
            feedback.pushInfo("Key repairs: none needed.")
            return

        feedback.pushInfo("Safe key repairs detected:")
        for line in plan.to_lines():
            feedback.pushInfo(f"  - {line}")

        if not apply_repairs:
            feedback.pushInfo(
                "Report-only. Enable 'Apply safe key repairs' to write these fixes to the GeoPackage."
            )
            return

        try:
            summary = apply_key_repairs(gpkg_path, plan)
            feedback.pushInfo(
                f"Applied key repairs: {summary['agency_remapped']} agency_id remap(s), "
                f"{summary['columns_coerced']} column(s) coerced to INTEGER."
            )
        except Exception as e:
            feedback.reportError(f"Applying key repairs failed ({e}); GeoPackage left unchanged.")

    # ---------------- Pre-flight GTFS attribute validation ----------------

    # Logical name -> SDI table read for validation. Only the source (authored)
    # layers are checked; derived layers are the Refresh tool's own output.
    _VALIDATION_TABLES = {
        "agencies": "transit.agencies",
        "vehicles": "transit.vehicles",
        "intervals": "transit.intervals",
        "trips_intervals": "transit.trips_intervals",
        "stops": "transit.stops",
        "terminals": "transit.terminals",
        "trips_view": "transit.trips_view",
    }

    def _run_preflight_validation(self, source: SDISource, strict: bool, feedback):
        """Validate GTFS-bound source attributes before rebuilding derived layers.

        Reports every issue as processing feedback. In strict mode, raises so the
        refresh aborts when any ERROR-level issue is present; otherwise it only
        warns and lets the refresh continue.
        """
        from qgis.core import QgsProcessingException

        feedback.pushInfo("Validating GTFS-bound source attributes …")
        tables = {}
        for key, tbl in self._VALIDATION_TABLES.items():
            try:
                tables[key] = read_df(source, tbl)
            except Exception as e:
                tables[key] = None
                feedback.pushInfo(f"  (skipped {tbl}: {e})")

        try:
            result = validate_gtfs_attributes(tables, strict=strict)
        except Exception as e:
            # Validation must never itself break the refresh. Surface and move on.
            feedback.reportError(f"Validation step failed to run ({e}); continuing without it.")
            return

        for issue in result.issues:
            line = issue.format()
            if issue.severity == "ERROR":
                feedback.reportError(line)
            else:
                feedback.pushWarning(line) if hasattr(feedback, "pushWarning") else feedback.pushInfo(line)

        n_err, n_warn = len(result.errors), len(result.warnings)
        feedback.pushInfo(f"Validation complete: {n_err} error(s), {n_warn} warning(s).")

        if strict and result.has_errors:
            raise QgsProcessingException(
                f"Strict validation failed with {n_err} error(s). "
                "Fix the reported source-attribute issues, or disable strict "
                "validation, then re-run the refresh."
            )

    # ---------------- Postgres path ----------------

    def _refresh_postgres(self, conn_name: str, include_qa: bool, stop_params: StopParams, feedback,
                          rebuild_stops: bool = True, force_full: bool = False):
        """Refresh (settings unchanged) or rebuild the derived views; see
        tfc_tools_common/sdi_derived_sql.py."""
        engine = postgres_engine_from_qgis_connection(conn_name)
        raw = engine.raw_connection()
        try:
            rebuild_postgres_derived(
                raw.dbapi_connection if hasattr(raw, "dbapi_connection") else raw,
                stop_params, feedback,
                rebuild_stops=rebuild_stops, include_qa=include_qa, force_full=force_full,
                plugin_version=_plugin_version(),
            )
        finally:
            with contextlib.suppress(Exception):
                raw.close()
            engine.dispose()
        feedback.pushInfo("Refresh completed.")

    # ---------------- GeoPackage path ----------------

    def _refresh_gpkg(self, gpkg_path: str, include_qa: bool, stop_params: StopParams, feedback,
                      rebuild_stops: bool = True):
        source = SDISource(mode="gpkg", gpkg_path=gpkg_path)
        layers = self._gpkg_layer_names(gpkg_path)

        trips_view = self._try_build_trips_view(source, layers, feedback)
        if trips_view is not None:
            _write_gdf(gpkg_path, "transit_trips_view", trips_view)
            feedback.pushInfo("Overwrote transit_trips_view")
        else:
            trips_view = self._load_existing_gdf(gpkg_path, "transit_trips_view")

        def _opt_df(name):
            return self._load_required_df(source, layers, name) if name in layers else None

        def _opt_gdf(name):
            return self._load_required_gdf(source, layers, name) if name in layers else None

        trips = _opt_gdf("transit_trips")
        if trips is None:
            trips = trips_view
        agencies = _opt_df("transit_agencies")
        info = sdi_derived.read_build_info_gpkg(gpkg_path)
        tz, tz_source = sdi_derived.resolve_local_timezone(
            stop_params.local_timezone, info.get("local_timezone", ""),
            list(agencies["agency_timezone"]) if agencies is not None and "agency_timezone" in agencies.columns else [],
            feedback,
        )
        feedback.pushInfo(f"Local time zone: {tz} ({tz_source}).")

        out = sdi_derived.build_derived_layers(
            trips=trips,
            trips_view=trips_view,
            agencies=agencies,
            vehicles=_opt_df("transit_vehicles"),
            intervals=self._load_required_df(source, layers, "transit_intervals"),
            raw_stops=_opt_gdf("raw_stops"),
            onboard=_opt_df("raw_onboard_instances"),
            trackpoints=self._load_required_gdf(source, layers, "raw_trackpoints"),
            existing_stops=_opt_gdf("transit_stops"),
            params=stop_params,
            local_timezone=tz,
            rebuild_stops=rebuild_stops,
            feedback=feedback,
        )

        if out.get("stops_auto") is not None and not out["stops_auto"].empty:
            _write_gdf(gpkg_path, sdi_derived.STOPS_AUTO_LAYER, out["stops_auto"])
            feedback.pushInfo(f"Overwrote {sdi_derived.STOPS_AUTO_LAYER}")
        if include_qa:
            for layer, key in ((sdi_derived.STOP_POINTS_LAYER, "stop_points"),
                               (sdi_derived.STOP_CLUSTERS_LAYER, "stop_clusters")):
                g = out.get(key)
                if g is not None and not g.empty:
                    _write_gdf(gpkg_path, layer, g)
                    feedback.pushInfo(f"Overwrote {layer}")
        if out.get("stops") is not None:
            _write_gdf(gpkg_path, "transit_stops", out["stops"])
            feedback.pushInfo("Overwrote transit_stops (auto rows rebuilt, other rows kept)")

        with sqlite3.connect(gpkg_path) as conn:
            _write_df(conn, "transit_trip_stops_sequence", out["trip_stops_sequence"])
        feedback.pushInfo("Overwrote transit_trip_stops_sequence")

        _write_gdf(gpkg_path, "transit_od_stats", out["od_stats"])
        feedback.pushInfo("Overwrote transit_od_stats")

        if agencies is not None and "agency_timezone" in agencies.columns:
            with sqlite3.connect(gpkg_path) as conn:
                n = conn.execute(
                    "UPDATE transit_agencies SET agency_timezone = ? "
                    "WHERE agency_timezone IS NULL OR trim(agency_timezone) = ''", (tz,)).rowcount
            if n:
                feedback.pushInfo(f"Filled agency_timezone = {tz} on {n} agencies (GTFS needs it).")

        import json
        from datetime import datetime, timezone
        sdi_derived.write_build_info_gpkg(gpkg_path, {
            "local_timezone": tz,
            "metric_epsg": out["metric_epsg"],
            "params": json.dumps(stop_params.as_dict(), sort_keys=True),
            "plugin_version": _plugin_version(),
            "built_at": datetime.now(timezone.utc).isoformat(timespec="seconds"),
        })

        # Re-assert the default edit-form (read-only derived columns + key
        # constraints) so the lock survives the layer rewrite above and older
        # gpkgs get upgraded on refresh.
        embed_default_forms(gpkg_path, feedback)
        feedback.pushInfo("GeoPackage refresh completed.")

    def _gpkg_layer_names(self, gpkg_path: str) -> set[str]:
        with sqlite3.connect(gpkg_path) as conn:
            df = pd.read_sql_query(
                """
                SELECT name AS table_name
                FROM sqlite_master
                WHERE type IN ('table', 'view')
                AND name NOT LIKE 'gpkg_%'
                AND name NOT LIKE 'rtree_%'
                AND name NOT LIKE 'sqlite_%'
                """,
                conn,
            )
        return set(df["table_name"].astype(str))

    def _load_existing_gdf(self, gpkg_path: str, layer: str) -> gpd.GeoDataFrame:
        gdf = gpd.read_file(gpkg_path, layer=layer)
        if gdf.crs is None:
            gdf = gdf.set_crs("EPSG:4326")
        return gdf

    def _load_required_gdf(self, source: SDISource, layers: set[str], layer: str) -> gpd.GeoDataFrame:
        if layer not in layers:
            raise FileNotFoundError(layer)
        gdf = gpd.read_file(source.gpkg_path, layer=layer)
        if gdf.crs is None:
            gdf = gdf.set_crs("EPSG:4326")
        return gdf

    @staticmethod
    def _safe_identifier(name: str) -> str:
        """Validate a SQLite identifier for safe inline use in a query.

        SQLite does not accept bound parameters for table or column names, so
        when we select from a user-provided layer we must interpolate the name
        into the SQL text. To prevent any form of SQL injection we reject any
        name that is not a simple identifier (letters, digits, underscores).
        Callers should only pass hard-coded names from elsewhere in this
        codebase; this guard is defensive.
        """
        import re
        if not isinstance(name, str) or not re.fullmatch(r"[A-Za-z_][A-Za-z0-9_]*", name):
            # Intentionally not an f-string: Bandit's B608 pattern matcher
            # flags f-strings containing 'SELECT' / 'FROM' / etc. even when
            # they're inside a ValueError message, because it cannot tell the
            # difference. Keeping this as a plain constant keeps the scanner
            # quiet without concatenating the untrusted identifier into the
            # message at all.
            raise ValueError("Unsafe SQL identifier rejected")
        return name

    def _load_required_df(self, source: SDISource, layers: set[str], layer: str) -> pd.DataFrame:
        safe_layer = self._safe_identifier(layer)
        with sqlite3.connect(source.gpkg_path) as conn:
            exists = pd.read_sql_query(
                """
                SELECT COUNT(*) AS n
                FROM sqlite_master
                WHERE type IN ('table', 'view') AND name = ?
                """,
                conn,
                params=[layer],
            )["n"].iloc[0]
            if not exists:
                raise FileNotFoundError(layer)
        # safe_layer has been validated to match [A-Za-z_][A-Za-z0-9_]* above,
        # so the only possible values are plain SQL identifiers.
        return pd.read_sql_query(f'SELECT * FROM "{safe_layer}"', conn)  # nosec B608 — identifier validated above

    def _warn_skip(self, feedback, label: str, reason: str):
        feedback.reportError(f"Warning: {label} was not refreshed: {reason}")

    def _try_build_trips_view(self, source: SDISource, layers: set[str], feedback) -> Optional[gpd.GeoDataFrame]:
        if "transit_trips" not in layers:
            # No base table (older SDI-export gpkgs). We can't fully rebuild —
            # route_short needs the per-trip agency_serial that the view drops —
            # but we CAN recompute the columns that depend on the currently
            # editable source layers: origin/destination (terminals), route_long
            # / trip_short (from those), len_km (geometry), and vehicle_name /
            # passenger_capacity (agency -> vehicle). This is the second-layer
            # safety net so terminal/vehicle edits still propagate even when the
            # base table is missing. (Current exports ship transit_trips, so this
            # path is only hit by legacy files.)
            if "transit_trips_view" in layers:
                feedback.pushInfo(
                    "transit_trips base layer not present; recomputing terminal/"
                    "vehicle/geometry-derived columns from the existing "
                    "transit_trips_view (route_short left as-is — needs the base table)."
                )
                return self._recompute_view_from_view(source, layers, feedback)
            self._warn_skip(feedback, "transit_trips_view",
                            "neither transit_trips nor transit_trips_view found")
            return None

        trips = self._load_required_gdf(source, layers, "transit_trips")
        agencies = self._load_required_df(source, layers, "transit_agencies") if "transit_agencies" in layers else pd.DataFrame()
        vehicles = self._load_required_df(source, layers, "transit_vehicles") if "transit_vehicles" in layers else pd.DataFrame()
        terminals = self._load_required_gdf(source, layers, "transit_terminals") if "transit_terminals" in layers else gpd.GeoDataFrame()

        df = trips.copy()

        # If an existing transit_trips_view is in the GeoPackage (from rl2gpkg),
        # its vehicle_name / passenger_capacity / origin / destination columns
        # are the authoritative values (they were joined at export time using
        # proper PostgreSQL joins). Pull them into our working df keyed on gid
        # so the downstream agencies→vehicles chain merge only fills gaps,
        # never overwrites correct values with NULLs from broken FK links.
        if "transit_trips_view" in layers and "gid" in df.columns:
            try:
                existing_view = self._load_existing_gdf(source.gpkg_path, "transit_trips_view")
                enrich_cols = [c for c in ["vehicle_name", "passenger_capacity", "origin", "destination"]
                               if c in existing_view.columns and c not in df.columns]
                if enrich_cols and "gid" in existing_view.columns:
                    ev = existing_view[["gid"] + enrich_cols].copy()
                    # Coerce gid on both sides to str to tolerate type mismatches.
                    ev["gid"] = ev["gid"].astype(str)
                    df["gid"] = df["gid"].astype(str)
                    df = df.merge(ev, on="gid", how="left")
                    if feedback:
                        feedback.pushInfo(
                            f"Preserved columns from existing transit_trips_view: {enrich_cols}"
                        )
            except Exception as e:
                if feedback:
                    feedback.pushInfo(f"Could not read existing transit_trips_view for enrichment: {e}")

        if not agencies.empty and "agency_id" in df.columns:
            # As in rl2sdi/updated_trips_view.sql: transit_trips.agency_id is the
            # agency's gid, and the view shows the agency's text code
            # (agencies.agency_id) plus its common_name in route_short. Older
            # files may already hold the code on trips, so join on whichever
            # key the values actually match.
            ag = agencies.copy()
            key = _key_text(df["agency_id"])
            by_gid = ("gid" in ag.columns
                      and key.isin(_key_text(ag["gid"])).sum()
                      >= key.isin(_key_text(ag.get("agency_id", pd.Series(dtype=str)))).sum())
            join_col = "gid" if by_gid else "agency_id"
            keep = [c for c in ["gid", "agency_id", "common_name", "vehicle_id"] if c in ag.columns]
            ag = ag[keep].rename(columns={c: f"_ag_{c}" for c in keep})
            ag["_ag_key"] = _key_text(ag[f"_ag_{join_col}"])
            df["_ag_key"] = key
            ag = ag[ag["_ag_key"].notna()].drop_duplicates("_ag_key")
            df = df.merge(ag, on="_ag_key", how="left")
            if "_ag_agency_id" in df.columns:
                # Show the code; keep the stored value where the agency is unknown.
                df["agency_id"] = df["_ag_agency_id"].where(df["_ag_agency_id"].notna(), df["agency_id"])
            if "_ag_common_name" in df.columns:
                df["common_name"] = df["_ag_common_name"]
            if "_ag_vehicle_id" in df.columns:
                df["vehicle_id"] = df["_ag_vehicle_id"]
            df = df.drop(columns=[c for c in df.columns if c.startswith("_ag_")])
        if not vehicles.empty and "vehicle_id" in df.columns:
            veh = vehicles.copy()
            keep = [c for c in ["gid", "name", "passenger_capacity"] if c in veh.columns]
            veh = veh[keep].rename(columns={"gid": "vehicle_gid", "name": "vehicle_name"})
            if "vehicle_gid" in veh.columns:
                veh["vehicle_gid"] = _key_text(veh["vehicle_gid"])
                veh = veh[veh["vehicle_gid"].notna()]
            df["vehicle_id"] = _key_text(df["vehicle_id"])
            # Preserve any vehicle_name / passenger_capacity already present on
            # trips (rl2gpkg populates them directly) so the chained merge below
            # can't silently overwrite authoritative values with NULLs when
            # agency_id / vehicle_id mappings are incomplete. After the merge we
            # combine: original wins where populated, merged fills the gaps.
            _orig_vn = df["vehicle_name"] if "vehicle_name" in df.columns else None
            _orig_pc = df["passenger_capacity"] if "passenger_capacity" in df.columns else None
            if _orig_vn is not None:
                df = df.drop(columns=["vehicle_name"])
            if _orig_pc is not None:
                df = df.drop(columns=["passenger_capacity"])
            df = df.merge(veh, left_on="vehicle_id", right_on="vehicle_gid", how="left")
            if _orig_vn is not None:
                df["vehicle_name"] = _orig_vn.where(_orig_vn.notna(), df.get("vehicle_name"))
            if _orig_pc is not None:
                df["passenger_capacity"] = _orig_pc.where(_orig_pc.notna(), df.get("passenger_capacity"))
        if not terminals.empty:
            tt = terminals[[c for c in ["gid", "name"] if c in terminals.columns]].copy()
            # Same preservation pattern as vehicle_name above: if trips already
            # has origin / destination from the enriched transit_trips_view, keep
            # the originals and let the terminal merge only fill gaps.
            _orig_origin = df["origin"] if "origin" in df.columns else None
            _orig_destination = df["destination"] if "destination" in df.columns else None
            if _orig_origin is not None:
                df = df.drop(columns=["origin"])
            if _orig_destination is not None:
                df = df.drop(columns=["destination"])
            df = df.merge(tt.rename(columns={"gid": "o_id", "name": "origin"}), on="o_id", how="left")
            df = df.merge(tt.rename(columns={"gid": "d_id", "name": "destination"}), on="d_id", how="left")
            if _orig_origin is not None:
                df["origin"] = _orig_origin.where(_orig_origin.notna(), df.get("origin"))
            if _orig_destination is not None:
                df["destination"] = _orig_destination.where(_orig_destination.notna(), df.get("destination"))

        agency_common = df["common_name"] if "common_name" in df.columns else pd.Series([None] * len(df), index=df.index)
        agency_serial = df["agency_serial"] if "agency_serial" in df.columns else pd.Series([None] * len(df), index=df.index)
        df["route_short"] = (agency_common.fillna("").astype(str).str.strip() + " " + agency_serial.fillna("").astype(str).str.strip()).str.strip()
        df["route_long"] = df.apply(
            lambda r: f"{r['destination']} - {r['origin']}" if str(r.get('origin', '')).lower() > str(r.get('destination', '')).lower() else f"{r.get('origin', '')} - {r.get('destination', '')}",
            axis=1,
        )
        df["trip_short"] = df.apply(lambda r: f"{r.get('origin', '')}-{r.get('destination', '')}", axis=1)
        df["len_km"] = _length_km(df)
        keep = [
            "gid", "observer_route_id", "route_type", "service_id", "route_short", "route_long",
            "observer_id", "direction_id", "o_id", "d_id", "origin", "destination", "agency_id",
            "vehicle_name", "passenger_capacity", "trip_short", "fare", "len_km", df.geometry.name,
        ]
        keep = [c for c in keep if c in df.columns]
        out = df[keep].rename(columns={"observer_route_id": "route_id", df.geometry.name: "geometry"})
        # The joins above compare keys as text. Give the key columns back the
        # type they have in transit_trips, so the rewritten view keeps integer
        # ids (GIS2GTFS and other readers join on them).
        _restore_key_types(out, trips, ("gid", "o_id", "d_id"))
        return gpd.GeoDataFrame(out, geometry="geometry", crs=trips.crs)

    def _recompute_view_from_view(self, source: SDISource, layers: set[str], feedback) -> Optional[gpd.GeoDataFrame]:
        """Fallback rebuild of transit_trips_view when the base table is absent.

        Recomputes only the columns recoverable from the view + editable source
        layers: origin/destination (from terminals via o_id/d_id), route_long /
        trip_short (from those), len_km (geometry), and vehicle_name /
        passenger_capacity (agency_id -> agencies.vehicle_id -> vehicles). Every
        overwrite is gap-safe: an unresolved key keeps the existing value rather
        than blanking it. route_short is NOT touched (needs agency_serial).
        """
        df = self._load_existing_gdf(source.gpkg_path, "transit_trips_view")
        if df.empty:
            return None

        def _str(s):
            return s.astype(str).str.strip()

        # origin / destination from terminals (gid -> name).
        if "transit_terminals" in layers and {"o_id", "d_id"}.issubset(df.columns):
            terminals = self._load_required_gdf(source, layers, "transit_terminals")
            if "gid" in terminals.columns and "name" in terminals.columns:
                tmap = dict(zip(_str(terminals["gid"]), terminals["name"]))
                new_o = _str(df["o_id"]).map(tmap)
                new_d = _str(df["d_id"]).map(tmap)
                df["origin"] = new_o.where(new_o.notna(), df.get("origin"))
                df["destination"] = new_d.where(new_d.notna(), df.get("destination"))

        # vehicle_name / passenger_capacity via agency_id -> agencies.vehicle_id -> vehicles.
        if "transit_agencies" in layers and "transit_vehicles" in layers and "agency_id" in df.columns:
            agencies = self._load_required_df(source, layers, "transit_agencies")
            vehicles = self._load_required_df(source, layers, "transit_vehicles")
            if {"agency_id", "vehicle_id"}.issubset(agencies.columns) and "gid" in vehicles.columns:
                veh_name = dict(zip(_str(vehicles["gid"]),
                                    vehicles["name"] if "name" in vehicles.columns else vehicles["gid"]))
                veh_cap = dict(zip(_str(vehicles["gid"]),
                                   vehicles["passenger_capacity"])) if "passenger_capacity" in vehicles.columns else {}
                ag_veh = dict(zip(_str(agencies["agency_id"]), _str(agencies["vehicle_id"])))
                veh_id = _str(df["agency_id"]).map(ag_veh)
                new_vn = veh_id.map(veh_name)
                df["vehicle_name"] = new_vn.where(new_vn.notna(), df.get("vehicle_name"))
                if veh_cap:
                    new_pc = veh_id.map(veh_cap)
                    df["passenger_capacity"] = new_pc.where(new_pc.notna(), df.get("passenger_capacity"))

        # route_long / trip_short from the (possibly updated) origin/destination.
        if {"origin", "destination"}.issubset(df.columns):
            df["route_long"] = df.apply(
                lambda r: f"{r['destination']} - {r['origin']}"
                if str(r.get("origin", "")).lower() > str(r.get("destination", "")).lower()
                else f"{r.get('origin', '')} - {r.get('destination', '')}",
                axis=1,
            )
            df["trip_short"] = df.apply(
                lambda r: f"{r.get('origin', '')}-{r.get('destination', '')}", axis=1
            )

        # len_km from geometry (skipped if the CRS transform is unavailable).
        with contextlib.suppress(Exception):
            df["len_km"] = _length_km(df)

        return df


def _length_km(gdf: gpd.GeoDataFrame) -> pd.Series:
    """Line length in km, measured in the local UTM zone (as the SQL does)."""
    return gdf.to_crs(sdi_derived.metric_epsg_for(gdf)).geometry.length / 1000.0


def _key_text(s: pd.Series) -> pd.Series:
    """Ids as comparable text: 4, 4.0 and "4" all become "4"; codes stay as-is."""
    num = pd.to_numeric(s, errors="coerce")
    integral = num.notna() & (num == num.round())
    out = s.astype(str).str.strip().astype(object)
    out[integral] = num[integral].astype("int64").astype(str)
    out[s.isna()] = None
    return out


def _restore_key_types(out: pd.DataFrame, base: pd.DataFrame, cols) -> None:
    """Cast id columns of ``out`` back to their numeric type in ``base``.

    Only columns that are numeric in ``base`` are touched; text codes (for
    example an agency_id such as "SB") stay text. Ids that do not parse stay
    missing rather than raising, and missing values use pandas' nullable Int64.
    """
    for c in cols:
        if c not in out.columns or c not in base.columns:
            continue
        if not pd.api.types.is_numeric_dtype(base[c]):
            continue
        vals = pd.to_numeric(out[c], errors="coerce")
        if pd.api.types.is_integer_dtype(base[c]) or str(base[c].dtype) == "Int64":
            vals = vals.astype("Int64") if vals.isna().any() else vals.astype("int64")
        out[c] = vals


def _plugin_version() -> str:
    """Version from metadata.txt (informational, stored with the build)."""
    path = _icon_path("metadata.txt")
    with contextlib.suppress(Exception):
        with open(path, encoding="utf-8") as f:
            for line in f:
                if line.strip().lower().startswith("version="):
                    return line.split("=", 1)[1].strip()
    return ""
