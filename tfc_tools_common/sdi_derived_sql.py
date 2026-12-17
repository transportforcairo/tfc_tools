# -*- coding: utf-8 -*-
"""tfc_tools_common.sdi_derived_sql — build the SDI derived views in PostGIS.

One entry point, rebuild_postgres_derived(), used by both
  * rl2sdi (RouteLab → SDI PostGIS), after loading the base tables, and
  * Refresh SDI derived layers (PostGIS mode).

It fills every placeholder of the SQL files in rl2sdi/ (one place, so the two
tools can't drift), and records what the views were built with in
transit._derived_build_info. A later refresh with the same settings and the
same SQL just runs REFRESH MATERIALIZED VIEW (and reloads the auto stops);
anything else — other settings, a plugin update that changed the SQL, or a
database built by an older version — triggers a full rebuild.
"""

from __future__ import annotations

import hashlib
import json
import os
from datetime import datetime, timezone

from .sdi_derived import DAY_COLUMNS, resolve_local_timezone, utm_epsg

SQL_DIR = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "rl2sdi"))
SQL_FILES = [
    "sdi_functions.sql",
    "updated_trips_view.sql",
    "create_processed_stops.sql",
    "load_stops.sql",
    "trips_stops_sequence.sql",
    "od_stats.sql",
]
BUILD_INFO = "transit._derived_build_info"
# Fixed statement text (no string building) for the build-info table.
_SQL_READ_BUILD_INFO = "SELECT key, value FROM transit._derived_build_info"
_SQL_WRITE_BUILD_INFO = (
    "INSERT INTO transit._derived_build_info (key, value, updated_at) VALUES (%s, %s, now()) "
    "ON CONFLICT (key) DO UPDATE SET value = EXCLUDED.value, updated_at = now()")
# REFRESH statements for the views a quick refresh re-runs, keyed by view.
_SQL_REFRESH = {
    "transit.trips_view": "REFRESH MATERIALIZED VIEW transit.trips_view",
    "transit._stop_points": "REFRESH MATERIALIZED VIEW transit._stop_points",
    "transit._stop_clusters": "REFRESH MATERIALIZED VIEW transit._stop_clusters",
    "transit.stops_auto": "REFRESH MATERIALIZED VIEW transit.stops_auto",
}


class _NullFeedback:
    def pushInfo(self, m):
        pass

    def reportError(self, m, fatal=False):
        pass


def _warn(fb, m):
    (fb.pushWarning if hasattr(fb, "pushWarning") else fb.reportError)(m)


def _read_sql(name: str) -> str:
    with open(os.path.join(SQL_DIR, name), "r", encoding="utf-8") as f:
        return f.read()


def _q(cur, sql, args=None):
    cur.execute(sql, args)
    return cur.fetchall()


def _exists(cur, schema, table) -> bool:
    return bool(_q(cur, "SELECT to_regclass(%s) IS NOT NULL", (f"{schema}.{table}",))[0][0])


def _columns(cur, schema, table) -> dict:
    rows = _q(cur, """SELECT column_name, data_type FROM information_schema.columns
                      WHERE table_schema = %s AND table_name = %s""", (schema, table))
    return {r[0]: r[1] for r in rows}


def _sql_literal(s: str) -> str:
    return "'" + str(s).replace("'", "''") + "'"


def detect_context(cur) -> dict:
    """Facts about this database that the SQL depends on."""
    ctx = {}
    ext = _q(cur, "SELECT ST_XMin(e), ST_YMin(e), ST_XMax(e), ST_YMax(e) FROM "
                  "(SELECT ST_Extent(geom)::box2d AS e FROM transit.trips WHERE geom IS NOT NULL) x")[0]
    if ext[0] is None:
        raise ValueError("transit.trips has no geometry; cannot build the derived views.")
    ctx["metric_srid"] = utm_epsg((ext[0] + ext[2]) / 2.0, (ext[1] + ext[3]) / 2.0)

    tp = _columns(cur, "raw", "trackpoints")
    ts_type = (tp.get("timestamp") or "").lower()
    if ts_type == "timestamp with time zone":
        ctx["tp_time_expr"] = "tp.timestamp"
    elif ts_type == "timestamp without time zone":
        # RouteLab stores UTC; a naive column is read as UTC.
        ctx["tp_time_expr"] = "(tp.timestamp AT TIME ZONE 'UTC')"
    else:
        ctx["tp_time_expr"] = "tp.timestamp::timestamptz"
    ctx["tp_time_type"] = ts_type or "unknown"

    oi = _columns(cur, "raw", "onboard_instances")
    ctx["inst_has_vehicle_id"] = "vehicle_id" in oi
    iv = _columns(cur, "transit", "intervals")
    ctx["interval_has_days"] = all(d in iv for d in DAY_COLUMNS)
    rs = _columns(cur, "raw", "stops")
    ctx["raw_stop_name_col"] = "name" if "name" in rs else ("raw_name" if "raw_name" in rs else None)
    st = _columns(cur, "transit", "stops") if _exists(cur, "transit", "stops") else None
    ctx["stops_exists"] = st is not None
    ctx["stops_managed"] = bool(st) and "stop_source" in st
    ag = _columns(cur, "transit", "agencies")
    ctx["agency_timezones"] = ([r[0] for r in _q(cur, "SELECT DISTINCT agency_timezone FROM transit.agencies")]
                               if "agency_timezone" in ag else [])
    return ctx


def build_substitutions(params, tz: str, ctx: dict) -> dict:
    """Every placeholder used by the SQL files in rl2sdi/."""
    subs = {k: v for k, v in params.numeric_dict().items()}
    per_vehicle = bool(params.distinguish_speeds_by_vehicle)
    subs.update(
        metric_srid=ctx["metric_srid"],
        raw_stop_name_expr=(f"s.{ctx['raw_stop_name_col']}::text" if ctx.get("raw_stop_name_col") else "NULL::text"),
        tp_time_expr=ctx["tp_time_expr"],
        local_timezone_literal=_sql_literal(tz),
        inst_vehicle_join=("LEFT JOIN transit.vehicles vi ON vi.gid::text = oi.vehicle_id::text"
                           if ctx.get("inst_has_vehicle_id") else
                           "LEFT JOIN (SELECT NULL::text AS name) vi ON FALSE"),
        interval_day_filter=_day_filter() if ctx.get("interval_has_days") else "",
    )
    if per_vehicle:
        subs.update(
            seg_key_cols="o_id, d_id, vehicle_name",
            obs_vehicle_join="AND sk.vehicle_name = a.inst_vehicle",
            obs_vehicle_expr="a.inst_vehicle",
            vehicle_join_condition_t1_s="AND t1.vehicle_name = s.vehicle_name",
            vehicle_join_condition_c_t1="AND c.vehicle_name = t1.vehicle_name",
            tier3_group_keys="o_id, d_id, vehicle_name",
            tier3_join_condition_b_t3=("b.o_id = t3.o_id AND b.d_id = t3.d_id "
                                       "AND b.vehicle_name = t3.vehicle_name"),
        )
    else:
        subs.update(
            seg_key_cols="o_id, d_id",
            obs_vehicle_join="",
            obs_vehicle_expr="'_pooled_'::text",
            vehicle_join_condition_t1_s="",
            vehicle_join_condition_c_t1="",
            tier3_group_keys="o_id, d_id",
            tier3_join_condition_b_t3="b.o_id = t3.o_id AND b.d_id = t3.d_id",
        )
    return subs


def _day_filter() -> str:
    # Day of the local departure; an early-morning departure inside an interval
    # that wraps past midnight belongs to the previous day's interval.
    cases = " ".join(f"WHEN {k + 1} THEN i.{d}::text" for k, d in enumerate(DAY_COLUMNS))
    return (
        "AND COALESCE(CASE EXTRACT(ISODOW FROM (o.o_local - CASE WHEN i.end_time <= i.start_time "
        "AND o.o_local::time < i.end_time THEN INTERVAL '1 day' ELSE INTERVAL '0' END))::int "
        f"{cases} END, 'true') IN ('true', 't', '1')"
    )


def render(name: str, subs: dict) -> str:
    sql = _read_sql(name)
    if name == "updated_trips_view.sql":
        body = sql.strip().rstrip(";")
        return ("DROP MATERIALIZED VIEW IF EXISTS transit.trips_view CASCADE;\n"
                f"CREATE MATERIALIZED VIEW transit.trips_view AS\n{body};\n")
    return sql.format(**subs)


def fingerprint(params, tz: str, ctx: dict) -> str:
    payload = {
        "params": params.numeric_dict(),
        "per_vehicle": bool(params.distinguish_speeds_by_vehicle),
        "tz": tz,
        "ctx": {k: v for k, v in ctx.items() if k not in ("agency_timezones", "stops_exists", "stops_managed")},
        "sql": {n: hashlib.sha256(_read_sql(n).encode()).hexdigest() for n in SQL_FILES},
    }
    return hashlib.sha256(json.dumps(payload, sort_keys=True, default=str).encode()).hexdigest()


def read_build_info(cur) -> dict:
    if not _exists(cur, "transit", "_derived_build_info"):
        return {}
    return dict(_q(cur, _SQL_READ_BUILD_INFO))


def _write_build_info(cur, info: dict):
    for k, v in info.items():
        cur.execute(_SQL_WRITE_BUILD_INFO, (k, None if v is None else str(v)))


def _prepare_stops_table(cur, ctx, fb) -> bool:
    """Create transit.stops if missing; make sure the columns the SQL reads
    exist. Returns True when the auto stops may be (re)loaded into it."""
    if not ctx["stops_exists"]:
        cur.execute("""
            CREATE TABLE transit.stops (
              gid           SERIAL PRIMARY KEY,
              stop_id       TEXT GENERATED ALWAYS AS (gid::text) STORED,
              stop_name     TEXT,
              stop_desc     TEXT,
              location_type INT,
              stop_group    TEXT,
              stop_type     TEXT,
              heading_deg   DOUBLE PRECISION,
              stop_source   TEXT DEFAULT 'auto',   -- 'auto' (rebuilt) | anything else (kept)
              geom          geometry(Point, 4326)
            );
            CREATE UNIQUE INDEX IF NOT EXISTS transit_stops_stop_id_uidx ON transit.stops (stop_id);
            CREATE INDEX IF NOT EXISTS transit_stops_geom_gist ON transit.stops USING GIST (geom);
        """)
        fb.pushInfo("Created transit.stops.")
        return True
    # Nullable column used to match stops to trips by direction; harmless on any table.
    cur.execute("ALTER TABLE transit.stops ADD COLUMN IF NOT EXISTS heading_deg double precision")
    if not ctx["stops_managed"]:
        _warn(fb,
              "transit.stops has no stop_source column: it was created before auto stops were "
              "managed (2.3 or older), or curated by hand. It was NOT changed; the new auto stops "
              "are in transit.stops_auto. To let the tool replace the auto rows, run: "
              "ALTER TABLE transit.stops ADD COLUMN stop_source text DEFAULT 'auto'; then set "
              "stop_source = 'manual' on every row to keep.")
        return False
    for col, typ in (("stop_desc", "text"), ("location_type", "int"), ("stop_group", "text"),
                     ("stop_type", "text")):
        cur.execute(f"ALTER TABLE transit.stops ADD COLUMN IF NOT EXISTS {col} {typ}")
    return True


def rebuild_postgres_derived(conn, params, feedback=None, *, rebuild_stops: bool = True,
                             include_qa: bool = True, force_full: bool = False,
                             plugin_version: str = "") -> dict:
    """Build or refresh trips_view, stops, trip_stops_sequence and od_stats.

    ``conn`` is a DB-API (psycopg2) connection; everything runs in one
    transaction, committed at the end (rolled back on error).
    Returns a small summary dict.
    """
    fb = feedback or _NullFeedback()
    cur = conn.cursor()
    try:
        ctx = detect_context(cur)
        info = read_build_info(cur)
        tz, tz_source = resolve_local_timezone(params.local_timezone, info.get("local_timezone", ""),
                                               ctx["agency_timezones"], fb)
        _q(cur, "SELECT now() AT TIME ZONE %s", (tz,))  # Postgres must know it too
        fb.pushInfo(f"Local time zone: {tz} ({tz_source}). Distances in EPSG:{ctx['metric_srid']}. "
                    f"Trackpoint timestamps: {ctx['tp_time_type']}.")
        subs = build_substitutions(params, tz, ctx)
        fp = fingerprint(params, tz, ctx)
        quick = (not force_full) and info.get("fingerprint") == fp
        if not quick:
            why = ("forced" if force_full else
                   "no build record (database built by an older version)" if not info else
                   "settings or SQL changed since the last build")
            fb.pushInfo(f"Full rebuild of the derived views: {why}.")

        cur.execute(render("sdi_functions.sql", subs))
        may_load_stops = _prepare_stops_table(cur, ctx, fb) if rebuild_stops else False
        if not rebuild_stops:
            fb.pushInfo("Auto stops not reloaded into transit.stops (option off).")

        if quick:
            fb.pushInfo("Settings unchanged since the last build: refreshing the views.")
            for v in _SQL_REFRESH:
                if v in ("transit._stop_clusters",) and not include_qa:
                    continue
                fb.pushInfo(f"Refreshing {v} …")
                cur.execute(_SQL_REFRESH[v])
        else:
            for name in ("updated_trips_view.sql", "create_processed_stops.sql"):
                fb.pushInfo(f"Building from {name} …")
                cur.execute(render(name, subs))

        if may_load_stops:
            cur.execute(render("load_stops.sql", subs))
            fb.pushInfo("Reloaded the auto stops into transit.stops (other rows kept).")

        if quick:
            fb.pushInfo("Refreshing transit.trip_stops_sequence …")
            cur.execute("REFRESH MATERIALIZED VIEW transit.trip_stops_sequence")
            fb.pushInfo("Refreshing transit._survey_stop_times and transit.od_stats …")
            cur.execute("REFRESH MATERIALIZED VIEW transit._survey_stop_times")
            cur.execute("ANALYZE transit._survey_stop_times")   # row counts for the od_stats plan
            cur.execute("REFRESH MATERIALIZED VIEW transit.od_stats")
        else:
            for name in ("trips_stops_sequence.sql", "od_stats.sql"):
                fb.pushInfo(f"Building from {name} …")
                cur.execute(render(name, subs))

        filled = 0
        if "agency_timezone" in _columns(cur, "transit", "agencies"):
            cur.execute("UPDATE transit.agencies SET agency_timezone = %s "
                        "WHERE agency_timezone IS NULL OR btrim(agency_timezone) = ''", (tz,))
            filled = cur.rowcount
        if filled:
            fb.pushInfo(f"Filled agency_timezone = {tz} on {filled} agencies (GTFS needs it).")

        summary = dict(_q(cur, """
            SELECT 'stops_auto', count(*) FROM transit.stops_auto
            UNION ALL SELECT 'stops', count(*) FROM transit.stops
            UNION ALL SELECT 'trip_stops_sequence', count(*) FROM transit.trip_stops_sequence
            UNION ALL SELECT 'od_stats', count(*) FROM transit.od_stats"""))
        summary["calc_method"] = dict(_q(cur, "SELECT calc_method, count(*) FROM transit.od_stats GROUP BY 1"))
        summary["mode"] = "refresh" if quick else "full rebuild"
        _write_build_info(cur, {
            "fingerprint": fp,
            "local_timezone": tz,
            "metric_srid": ctx["metric_srid"],
            "params": json.dumps(params.as_dict(), sort_keys=True),
            "plugin_version": plugin_version,
            "built_at": datetime.now(timezone.utc).isoformat(timespec="seconds"),
        })
        conn.commit()
        fb.pushInfo(f"Derived views done ({summary['mode']}): stops_auto {summary['stops_auto']}, "
                    f"stops {summary['stops']}, trip_stops_sequence {summary['trip_stops_sequence']}, "
                    f"od_stats {summary['od_stats']} {summary['calc_method']}.")
        return summary
    except Exception:
        conn.rollback()
        raise
    finally:
        cur.close()
