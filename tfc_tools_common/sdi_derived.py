# -*- coding: utf-8 -*-
"""tfc_tools_common.sdi_derived — QGIS-free builders for the SDI derived layers.

Used by the GeoPackage tools:
  * Refresh SDI derived layers (GeoPackage mode)
  * Export RouteLab to GeoPackage
The PostGIS tools (rl2sdi, Refresh SDI derived in PostGIS mode) run the SQL
files in rl2sdi/ through sdi_derived_sql.py. Both implementations follow the
rules below, and tests/test_sdi_derived_parity.py checks that they agree.

Distances
    Measured in the local UTM zone of the data (utm_epsg()). The SQL uses the
    same zone ({metric_srid}), so both sides measure the same metres.

Direction of travel ("heading")
    The compass bearing of a trip line at a point, from 10 m before to 10 m
    after it along the line. A raw stop's heading is taken from the trip of
    the survey it was recorded on. GTFS direction_id is NOT used: it is only
    meaningful within one route, so it cannot say which side of the road a
    stop is on when several routes share a street.

Stops (transit_stops_auto)
    1. Per trip: DBSCAN(eps, minpoints) on that trip's raw stops. Clustering
       per trip stops busy corridors from chaining hundreds of metres of
       stops (from many routes) into one.
    2. Each per-trip cluster snaps onto its own trip line (<= snap_max_m).
    3. Merge across trips: two snapped clusters are linked when they are
       within eps AND their headings differ by at most heading_tolerance_deg;
       linked groups (chains allowed) become one stop. So different routes'
       clusters at the same place and facing the same way merge, and opposite
       directions never do. The stop is the n_points-weighted mean, snapped to
       the nearest of its trips, and takes that line's heading. Terminal =
       within terminal_m of that trip's start/end.
    4. Coverage rescue (rescue_gap_m > 0): unclustered raw stops, snapped to
       their own trip, with no compatible stop within rescue_gap_m, are thinned
       along each trip to one every rescue_gap_m (walking from the start,
       keeping a point when it is rescue_gap_m past the last kept one), then
       merged across trips like the clusters (within eps, compatible heading).
    5. Pairing: two stops with opposite headings (difference >=
       180 - heading_tolerance_deg) within pair_max_m are paired when each is
       the other's nearest such stop. Pairs share a name and stop_group.

trip_stops_sequence
    A stop is on a trip when it is within stop_trip_buffer_m of the trip line
    and its heading is within heading_tolerance_deg of the trip's direction
    at that point (stops without a heading, e.g. hand-made ones, match either
    way). Along each trip, a stop is kept when it is at least
    min_stop_spacing_m past the LAST KEPT stop; stop_sequence is numbered
    1..n after that filter.

od_stats
    Segments are consecutive stops of each trip. A survey (onboard instance)
    observes segment O->D when O and D are both on its own trip, O comes
    first, the trip's along-line distance O->D matches the segment's length
    (within max(50 m, 20 %)), and it left D after O. Time at a stop = last
    trackpoint within trackpoint_buffer_m of it. Per-vehicle mode: only
    surveys whose own vehicle type equals the segment's count, from any
    route, so every trip of that vehicle type adds to the sample. Pooled
    mode: every survey counts. Intervals are matched on the LOCAL time of
    departure from O (local_timezone), as [start, end); an interval whose
    end is before its start wraps past midnight. When the intervals table
    has mon..sun columns, the day must be flagged too. Tiers 2-6 then fill
    segment/interval rows without observations.
"""

from __future__ import annotations

import math
import re
from collections import Counter, defaultdict
from typing import Iterable, Optional

import numpy as np
import pandas as pd
import geopandas as gpd
from shapely import STRtree
from shapely.geometry import Point
from shapely.ops import substring

# ---------------------------------------------------------------------------
# Constants shared with the SQL (keep in sync with rl2sdi/*.sql)
# ---------------------------------------------------------------------------

DAY_COLUMNS = ("mon", "tue", "wed", "thu", "fri", "sat", "sun")
HEADING_HALF_WINDOW_M = 10.0
PATH_TOLERANCE_ABS_M = 50.0
PATH_TOLERANCE_REL = 0.2
_TRUE = {"true", "t", "1", "yes", "y"}

STOP_POINTS_LAYER = "transit__stop_points"
STOP_CLUSTERS_LAYER = "transit__stop_clusters"
STOPS_AUTO_LAYER = "transit_stops_auto"
BUILD_INFO_TABLE = "tfc_derived_build_info"
_SQL_GPKG_READ_BUILD_INFO = 'SELECT key, value FROM "tfc_derived_build_info"'
_SQL_GPKG_CREATE_BUILD_INFO = ('CREATE TABLE IF NOT EXISTS "tfc_derived_build_info" '
                               "(key TEXT PRIMARY KEY, value TEXT)")
_SQL_GPKG_WRITE_BUILD_INFO = ('INSERT OR REPLACE INTO "tfc_derived_build_info" '
                              "(key, value) VALUES (?, ?)")


class _NullFeedback:
    def pushInfo(self, m):
        pass

    def reportError(self, m, fatal=False):
        pass


def _fb(feedback):
    return feedback if feedback is not None else _NullFeedback()


def _warn(feedback, msg):
    fb = _fb(feedback)
    if hasattr(fb, "pushWarning"):
        fb.pushWarning(msg)
    else:
        fb.reportError(msg)


# ---------------------------------------------------------------------------
# Small helpers
# ---------------------------------------------------------------------------

def truthy(values) -> pd.Series:
    """'True'/'true'/1/True → True; everything else (incl. NULL) → False."""
    s = pd.Series(values)
    return s.astype(str).str.strip().str.lower().isin(_TRUE)


def clean_name(v) -> Optional[str]:
    """Collapse internal whitespace and trim; empty → None (mirrors the SQL)."""
    if v is None or (isinstance(v, float) and math.isnan(v)):
        return None
    try:
        if pd.isna(v):
            return None
    except (TypeError, ValueError):
        pass
    s = re.sub(r"\s+", " ", str(v)).strip(" ")
    return s or None


def modal_name(names: Iterable) -> str:
    """Most frequent non-empty name; ties → smallest by code point
    (SQL: ORDER BY cnt DESC, name COLLATE "C"). None → 'Unnamed'."""
    vals = [n for n in (clean_name(x) for x in names) if n]
    if not vals:
        return "Unnamed"
    counts = Counter(vals)
    return sorted(counts.items(), key=lambda kv: (-kv[1], kv[0]))[0][0]


def utm_epsg(lon: float, lat: float) -> int:
    zone = int((lon + 180.0) // 6.0) % 60 + 1
    return (32600 if lat >= 0 else 32700) + zone


def metric_epsg_for(gdf: gpd.GeoDataFrame) -> int:
    """UTM zone of the centre of the layer's extent (same rule as the SQL)."""
    g = gdf if gdf.crs is None or gdf.crs.to_epsg() == 4326 else gdf.to_crs(4326)
    g = g[g.geometry.notna() & ~g.geometry.is_empty]
    if g.empty:
        raise ValueError("Cannot pick a metric CRS: the layer has no geometry.")
    minx, miny, maxx, maxy = g.total_bounds
    return utm_epsg((minx + maxx) / 2.0, (miny + maxy) / 2.0)


def norm_deg(x: float) -> float:
    if x is None or (isinstance(x, float) and math.isnan(x)):
        return float("nan")
    return x - 360.0 * math.floor(x / 360.0)


def angle_diff(a, b) -> float:
    """Absolute difference between two bearings, 0..180 (NaN if either is NaN)."""
    if a is None or b is None:
        return float("nan")
    a = float(a); b = float(b)
    if math.isnan(a) or math.isnan(b):
        return float("nan")
    d = a - b
    d = d - 360.0 * math.floor((d + 180.0) / 360.0)
    return abs(d)


def bearing_at(line, s_m: float, half_m: float = HEADING_HALF_WINDOW_M) -> float:
    """Compass bearing (0..360, clockwise from grid north) of a metric line at
    distance s_m along it, from s-half to s+half (clamped to the line)."""
    L = line.length
    if not L or L <= 0:
        return float("nan")
    a = line.interpolate(min(max(s_m - half_m, 0.0), L))
    b = line.interpolate(min(max(s_m + half_m, 0.0), L))
    dx, dy = b.x - a.x, b.y - a.y
    if dx == 0 and dy == 0:
        return float("nan")
    return norm_deg(math.degrees(math.atan2(dx, dy)))


def circular_mean(degs: Iterable[float]) -> float:
    vals = [float(d) for d in degs if d is not None and not math.isnan(float(d))]
    if not vals:
        return float("nan")
    s = sum(math.sin(math.radians(d)) for d in vals)
    c = sum(math.cos(math.radians(d)) for d in vals)
    if s == 0 and c == 0:
        return float("nan")
    return norm_deg(math.degrees(math.atan2(s, c)))


def dbscan_labels(coords: np.ndarray, eps: float, minpoints: int) -> list:
    """DBSCAN with PostGIS ST_ClusterDBSCAN semantics (a point counts itself;
    distance <= eps). Returns a label per point, None for noise."""
    n = len(coords)
    if n == 0:
        return []
    coords = np.asarray(coords, dtype=float)
    try:
        from scipy.spatial import cKDTree
        tree = cKDTree(coords)
        neighbors = tree.query_ball_point(coords, r=eps)
    except ImportError:  # pragma: no cover - scipy ships with QGIS
        neighbors = []
        for i in range(n):
            d = np.hypot(coords[:, 0] - coords[i, 0], coords[:, 1] - coords[i, 1])
            neighbors.append(list(np.where(d <= eps)[0]))

    UNVISITED = -99
    labels = [UNVISITED] * n
    cid = 0
    for i in range(n):
        if labels[i] != UNVISITED:
            continue
        nbrs = neighbors[i]
        if len(nbrs) < minpoints:
            labels[i] = None
            continue
        labels[i] = cid
        seeds = [j for j in nbrs if j != i]
        seen = set(seeds) | {i}
        k = 0
        while k < len(seeds):
            j = seeds[k]
            if labels[j] is None:
                labels[j] = cid
            if labels[j] != UNVISITED:
                k += 1
                continue
            labels[j] = cid
            jn = neighbors[j]
            if len(jn) >= minpoints:
                for q in jn:
                    if q not in seen:
                        seen.add(q)
                        seeds.append(q)
            k += 1
        cid += 1
    return [None if v == UNVISITED else v for v in labels]


def link_components(xy: np.ndarray, headings, radius: float, tol: float) -> list:
    """Connected groups of points: two points are linked when they are within
    radius AND their headings differ by at most tol (a missing heading links
    either way). Same rule as the recursive closure in the SQL. Returns a
    group label per point (the smallest index in the group)."""
    n = len(xy)
    parent = list(range(n))

    def find(i):
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i

    if n > 1:
        from scipy.spatial import cKDTree
        for i, j in cKDTree(np.asarray(xy, dtype=float)).query_pairs(r=radius):
            if math.hypot(xy[i][0] - xy[j][0], xy[i][1] - xy[j][1]) > radius:
                continue
            if angle_diff(headings[i], headings[j]) > tol:   # NaN → False → linked
                continue
            a, b = find(i), find(j)
            if a != b:
                parent[max(a, b)] = min(a, b)
    return [find(i) for i in range(n)]


def _to_metric(gdf: gpd.GeoDataFrame, epsg: int) -> gpd.GeoDataFrame:
    g = gdf.copy()
    if g.crs is None:
        g = g.set_crs(4326)
    g = g[g.geometry.notna() & ~g.geometry.is_empty]
    return g.to_crs(epsg)


# ---------------------------------------------------------------------------
# Time zone
# ---------------------------------------------------------------------------

def validate_timezone(name: str) -> str:
    """Return the IANA name if pandas knows it, else raise ValueError."""
    name = (name or "").strip()
    if not name:
        raise ValueError("No time zone given.")
    try:
        pd.Timestamp("2020-01-01", tz=name)
    except Exception:
        raise ValueError(
            f"Unknown time zone '{name}'. Use an IANA name such as "
            "Africa/Cairo, Africa/Dar_es_Salaam or Africa/Tunis."
        ) from None
    return name


def resolve_local_timezone(explicit: str = "", stored: str = "", agency_timezones=None, feedback=None):
    """Pick the time zone used to match survey times to intervals.

    Order: the tool parameter → the one stored at the last build → the
    agencies' agency_timezone (only if they all agree). Returns
    (timezone, source). Raises ValueError when none is available, because
    silently using UTC is what made intervals 2-3 h off before.
    """
    if explicit and explicit.strip():
        return validate_timezone(explicit), "tool parameter"
    if stored and stored.strip():
        return validate_timezone(stored), "stored with the data at the last build"
    vals = sorted({str(v).strip() for v in (agency_timezones or [])
                   if v is not None and str(v).strip() and str(v).lower() not in ("nan", "none")})
    if len(vals) == 1:
        tz = validate_timezone(vals[0])
        _warn(feedback,
              f"Local time zone taken from transit agencies' agency_timezone: {tz}. "
              "Check it is right for this city (set the 'Local time zone' "
              "parameter to override); intervals are matched in this time zone.")
        return tz, "agency_timezone"
    if len(vals) > 1:
        raise ValueError(
            "Agencies disagree on agency_timezone (" + ", ".join(vals) + "). "
            "Set the 'Local time zone' parameter."
        )
    raise ValueError(
        "No local time zone is known for this data. Set the 'Local time zone' "
        "parameter (an IANA name such as Africa/Cairo). It is needed to match "
        "survey times to the intervals, and it is stored for later refreshes."
    )


def to_utc(values) -> pd.Series:
    """Parse timestamps to tz-aware UTC. Naive values are taken to be UTC
    (RouteLab stores UTC), mirroring the SQL for 'timestamp without time zone'."""
    s = pd.Series(values)
    if pd.api.types.is_datetime64_any_dtype(s):
        out = s
    else:
        out = pd.to_datetime(s, errors="coerce", utc=False, format="ISO8601")
        if out.dtype == object:  # mixed offsets
            out = pd.to_datetime(s, errors="coerce", utc=True, format="ISO8601")
    if getattr(out.dt, "tz", None) is None:
        return out.dt.tz_localize("UTC")
    return out.dt.tz_convert("UTC")


# ---------------------------------------------------------------------------
# Vehicles
# ---------------------------------------------------------------------------

def _veh_name_by_gid(vehicles: Optional[pd.DataFrame]) -> dict:
    if vehicles is None or vehicles.empty or "gid" not in vehicles.columns:
        return {}
    names = vehicles["name"] if "name" in vehicles.columns else vehicles["gid"]
    return {str(g).split(".")[0]: n for g, n in zip(vehicles["gid"], names) if pd.notna(g)}


def trip_vehicle_names(trips: pd.DataFrame, agencies: Optional[pd.DataFrame],
                       vehicles: Optional[pd.DataFrame]) -> dict:
    """trip gid → vehicle name. A populated trips.vehicle_name wins (rl2gpkg
    writes it directly); otherwise agency → vehicle_id → vehicles.name, with
    the agency matched on its code (agency_id) and then on its gid."""
    out = {}
    veh = _veh_name_by_gid(vehicles)
    ag_by_code, ag_by_gid = {}, {}
    if agencies is not None and not agencies.empty and "vehicle_id" in agencies.columns:
        for _, r in agencies.iterrows():
            vid = None if pd.isna(r.get("vehicle_id")) else str(r.get("vehicle_id")).split(".")[0]
            if "agency_id" in agencies.columns and pd.notna(r.get("agency_id")):
                ag_by_code[str(r["agency_id"])] = vid
            if "gid" in agencies.columns and pd.notna(r.get("gid")):
                ag_by_gid[str(r["gid"]).split(".")[0]] = vid
    for _, r in trips.iterrows():
        gid = r.get("gid")
        if pd.isna(gid):
            continue
        vn = r.get("vehicle_name") if "vehicle_name" in trips.columns else None
        if vn is None or pd.isna(vn):
            vn = None
            a = r.get("agency_id")
            if a is not None and not pd.isna(a):
                key = str(a)
                vid = ag_by_code.get(key)
                if vid is None:
                    vid = ag_by_gid.get(key.split(".")[0])
                vn = veh.get(vid) if vid is not None else None
        out[int(gid)] = vn
    return out


def instance_context(onboard: pd.DataFrame, trips: pd.DataFrame, trip_vehicle: dict,
                     agencies: Optional[pd.DataFrame], vehicles: Optional[pd.DataFrame]) -> pd.DataFrame:
    """Valid, finished surveys with their trip gid and own vehicle type.

    Own vehicle = onboard.vehicle_id → vehicles, else onboard.agency (name) →
    agencies → vehicles, else the vehicle of the trip it was recorded on.
    """
    oi = onboard.copy()
    if "valid" in oi.columns:
        oi = oi[truthy(oi["valid"]).values]
    if "status" in oi.columns:
        oi = oi[oi["status"].astype(str).str.strip().str.lower().eq("finished").values]
    trip_gid_by_obs = {str(o): int(g) for o, g in zip(trips["observer_id"], trips["gid"]) if pd.notna(o) and pd.notna(g)}
    veh = _veh_name_by_gid(vehicles)
    ag_vid = {}
    if agencies is not None and not agencies.empty and "vehicle_id" in agencies.columns:
        for c in ("agency_id", "agency_name", "common_name"):
            if c in agencies.columns:
                for k, v in zip(agencies[c], agencies["vehicle_id"]):
                    if pd.notna(k) and pd.notna(v):
                        ag_vid.setdefault(str(k), str(v).split(".")[0])
    rows = []
    for _, r in oi.iterrows():
        t_id = trip_gid_by_obs.get(str(r.get("trip_id")))
        if t_id is None:
            continue
        own = None
        if "vehicle_id" in oi.columns and pd.notna(r.get("vehicle_id")):
            own = veh.get(str(r.get("vehicle_id")).split(".")[0])
        if own is None and "agency" in oi.columns and pd.notna(r.get("agency")):
            vid = ag_vid.get(str(r.get("agency")))
            own = veh.get(vid) if vid else None
        if own is None:
            own = trip_vehicle.get(t_id)
        rows.append({"instance_id": str(r.get("id")), "t_id": t_id, "inst_vehicle": own})
    return pd.DataFrame(rows, columns=["instance_id", "t_id", "inst_vehicle"])


# ---------------------------------------------------------------------------
# 1. Stops
# ---------------------------------------------------------------------------

def _nearest_line(point, gids, lines_by_gid):
    best = None
    for g in sorted(set(gids)):
        line = lines_by_gid.get(g)
        if line is None:
            continue
        d = line.distance(point)
        if best is None or d < best[0]:
            best = (d, g)
    return best


def _snap(point, trip_gid, lines_by_gid, terminal_m):
    line = lines_by_gid[trip_gid]
    s = line.project(point)
    snapped = line.interpolate(s)
    heading = bearing_at(line, s)
    coords = line.coords
    is_term = (snapped.distance(Point(coords[0])) <= terminal_m
               or snapped.distance(Point(coords[-1])) <= terminal_m)
    return snapped, heading, is_term


def build_stops(raw_stops: gpd.GeoDataFrame, onboard: pd.DataFrame, trips: gpd.GeoDataFrame,
                params, epsg: int, feedback=None):
    """Build the auto stops from raw survey stops.

    Returns (stop_points, stop_clusters, stops_auto), GeoDataFrames in
    EPSG:4326; stop_points/stop_clusters are QA layers.
    """
    eps = float(params.dbscan_eps_m)
    minpts = int(params.dbscan_minpoints)
    snap_max = float(params.snap_max_m)
    terminal_m = float(params.terminal_m)
    pair_max = float(params.pair_max_m)
    rescue = float(params.rescue_gap_m)
    tol = float(params.heading_tolerance_deg)

    tm = _to_metric(trips, epsg)
    tm = tm[tm.geometry.length > 0]
    lines_by_gid = {int(g): geom for g, geom in zip(tm["gid"], tm.geometry)}
    gid_by_obs = {str(o): int(g) for o, g in zip(tm["observer_id"], tm["gid"]) if pd.notna(o)}
    trip_by_inst = {}
    for iid, tid in zip(onboard.get("id", []), onboard.get("trip_id", [])):
        g = gid_by_obs.get(str(tid))
        if g is not None:
            trip_by_inst[str(iid)] = g

    rs = _to_metric(raw_stops, epsg)
    name_col = "name" if "name" in rs.columns else ("raw_name" if "raw_name" in rs.columns else None)
    src_col = "gid" if "gid" in rs.columns else None
    pts = []
    for idx, r in rs.iterrows():
        g = trip_by_inst.get(str(r.get("onboard_instance_observer_id")))
        if g is None:
            continue
        line = lines_by_gid[g]
        p = r.geometry
        pts.append({
            "src_id": r.get(src_col) if src_col else idx,
            "raw_name": clean_name(r.get(name_col)) if name_col else None,
            "trip_gid": g,
            "x": p.x, "y": p.y,
            "heading": bearing_at(line, line.project(p)),
        })
    empty = (gpd.GeoDataFrame(geometry=[], crs=4326),) * 3
    if not pts:
        _warn(feedback, "No raw stops could be linked to a trip (raw_stops → "
                        "raw_onboard_instances.trip_id → transit_trips.observer_id).")
        return empty
    P = pd.DataFrame(pts)
    P["cid"] = None
    for t, g in P.groupby("trip_gid"):
        P.loc[g.index, "cid"] = pd.Series(dbscan_labels(g[["x", "y"]].values, eps, minpts),
                                          index=g.index, dtype="object")

    stop_points = gpd.GeoDataFrame(
        P[["src_id", "raw_name", "trip_gid", "heading", "cid"]].rename(columns={"heading": "heading_deg", "cid": "cluster_id"}),
        geometry=gpd.points_from_xy(P.x, P.y), crs=epsg).to_crs(4326)

    # ---- Tier A, step 1: per-trip clusters snapped onto their own trip ----
    clusters, cand = [], []
    for (t, cid), g in P[P.cid.notna()].groupby(["trip_gid", "cid"]):
        c = Point(g.x.mean(), g.y.mean())
        row = {"trip_gid": int(t), "cluster_id": int(cid), "n_points": len(g),
               "heading_deg": circular_mean(g.heading), "mode_name": modal_name(g.raw_name),
               "merged_into": None, "geometry": c}
        clusters.append(row)
        line = lines_by_gid[int(t)]
        if line.distance(c) > snap_max:
            continue
        snapped, h, _ = _snap(c, int(t), lines_by_gid, terminal_m)
        cand.append({"k": len(clusters) - 1, "trip_gid": int(t), "x": snapped.x, "y": snapped.y,
                     "heading": h, "n": len(g), "names": list(g.raw_name)})

    # ---- Tier A, step 2: merge clusters of different trips at the same place and direction ----
    tierA = []
    if cand:
        C = pd.DataFrame(cand)
        C["mid"] = link_components(C[["x", "y"]].values, C["heading"].values, eps, tol)
        for mid, g in C.groupby("mid"):
            w = g.n.values.astype(float)
            rep = Point(float((g.x * w).sum() / w.sum()), float((g.y * w).sum() / w.sum()))
            best = _nearest_line(rep, g.trip_gid, lines_by_gid)
            snapped, h, is_term = _snap(rep, best[1], lines_by_gid, terminal_m)
            for k in g.k:
                clusters[k]["merged_into"] = int(mid)
            tierA.append({"stop_name": modal_name([n for names in g.names for n in names]),
                          "n_points": int(w.sum()), "geom": snapped, "heading": h,
                          "stop_type": "Terminal" if is_term else "Informal"})
    stop_clusters = gpd.GeoDataFrame(clusters, geometry="geometry", crs=epsg).to_crs(4326) \
        if clusters else gpd.GeoDataFrame(columns=["trip_gid", "cluster_id", "n_points", "heading_deg", "mode_name",
                                                   "merged_into", "geometry"], geometry="geometry", crs=4326)

    # ---- Tier B: coverage rescue ----
    # Unclustered raw stops on their own trip, not near a compatible stop,
    # thinned along each trip to one every rescue_gap_m, then merged across
    # trips like the clusters.
    rescued = []
    if rescue > 0:
        N = P[P.cid.isna()]
        kept = []
        for t, g in N.groupby("trip_gid"):
            line = lines_by_gid[int(t)]
            cands = []
            for r in g.itertuples(index=False):
                p = Point(r.x, r.y)
                if line.distance(p) > snap_max:
                    continue
                s_m = line.project(p)
                snapped = line.interpolate(s_m)
                h = bearing_at(line, s_m)
                if any(a["geom"].distance(snapped) <= rescue and not (angle_diff(a["heading"], h) > tol)
                       for a in tierA):
                    continue
                cands.append((s_m, str(r.src_id), snapped, h, r.raw_name))
            cands.sort(key=lambda c: (c[0], c[1]))
            last = None
            for s_m, _sid, snapped, h, nm in cands:
                if last is None or s_m - last >= rescue:
                    kept.append({"trip_gid": int(t), "s_m": s_m, "src_id": _sid, "x": snapped.x, "y": snapped.y,
                                 "heading": h, "raw_name": nm})
                    last = s_m
        if kept:
            K = pd.DataFrame(kept).sort_values(["trip_gid", "s_m", "src_id"]).reset_index(drop=True)
            K["mid"] = link_components(K[["x", "y"]].values, K["heading"].values, eps, tol)
            for _, g in K.groupby("mid"):
                rep = Point(float(g.x.mean()), float(g.y.mean()))
                best = _nearest_line(rep, g.trip_gid, lines_by_gid)
                snapped, h, is_term = _snap(rep, best[1], lines_by_gid, terminal_m)
                rescued.append({"stop_name": modal_name(g.raw_name), "n_points": len(g), "geom": snapped,
                                "heading": h, "stop_type": "Terminal" if is_term else "Informal"})

    stops = tierA + rescued
    if not stops:
        _warn(feedback, "No auto stops after snapping / rescue.")
        return stop_points, stop_clusters, gpd.GeoDataFrame(geometry=[], crs=4326)
    stops.sort(key=lambda s: (s["geom"].x, s["geom"].y))
    for i, s in enumerate(stops, start=1):
        s["auto_id"] = i
        s["stop_group"] = None

    # ---- Pairing: mutual nearest opposite-heading stop within pair_max ----
    geoms = np.array([[s["geom"].x, s["geom"].y] for s in stops])
    nearest = {}
    if len(stops) > 1 and pair_max > 0:
        from scipy.spatial import cKDTree
        tree = cKDTree(geoms)
        for i, nb in enumerate(tree.query_ball_point(geoms, r=pair_max)):
            best = None
            for j in nb:
                if j == i:
                    continue
                ad = angle_diff(stops[i]["heading"], stops[j]["heading"])
                if math.isnan(ad) or ad < 180.0 - tol:
                    continue
                d = stops[i]["geom"].distance(stops[j]["geom"])
                if d > pair_max:
                    continue
                key = (d, stops[j]["auto_id"])
                if best is None or key < best[0]:
                    best = (key, j)
            if best is not None:
                nearest[i] = best[1]
    for i, j in nearest.items():
        if i < j and nearest.get(j) == i:
            a, b = stops[i], stops[j]
            name = sorted([a, b], key=lambda s: (s["stop_name"] == "Unnamed", -s["n_points"], s["stop_name"]))[0]["stop_name"]
            grp = f"g{min(a['auto_id'], b['auto_id'])}"
            a["stop_group"] = b["stop_group"] = grp
            a["stop_name"] = b["stop_name"] = name

    stops_auto = gpd.GeoDataFrame(
        [{"auto_id": s["auto_id"], "stop_name": s["stop_name"],
          "heading_deg": None if math.isnan(s["heading"]) else s["heading"],
          "location_type": 0, "stop_type": s["stop_type"], "n_points": s["n_points"],
          "stop_group": s["stop_group"], "geometry": s["geom"]} for s in stops],
        geometry="geometry", crs=epsg).to_crs(4326)
    fb = _fb(feedback)
    n_pairs = int(stops_auto["stop_group"].notna().sum() // 2)
    fb.pushInfo(f"Auto stops: {len(tierA)} from clusters, {len(rescued)} rescued, "
                f"{n_pairs} opposite-direction pairs.")
    return stop_points, stop_clusters, stops_auto


def merge_stops(existing: Optional[gpd.GeoDataFrame], stops_auto: gpd.GeoDataFrame, feedback=None):
    """Replace the auto rows of transit_stops, keep everything else.

    Returns the new stops layer, or None when the existing layer has no
    stop_source column: such a layer was made before stops were managed
    (or by hand) and is left untouched.
    """
    def _auto_rows(start_gid):
        df = stops_auto.copy()
        df["gid"] = range(start_gid, start_gid + len(df))
        df["stop_id"] = df["gid"].astype(str)
        df["stop_desc"] = df["stop_name"]
        df["stop_source"] = "auto"
        return df[["gid", "stop_id", "stop_name", "stop_desc", "location_type", "stop_group",
                   "stop_type", "heading_deg", "stop_source", "geometry"]]

    if existing is None or existing.empty:
        return gpd.GeoDataFrame(_auto_rows(1), geometry="geometry", crs=4326)
    if "stop_source" not in existing.columns:
        _warn(feedback,
              "transit_stops has no stop_source column, so it was made before auto "
              "stops were managed (or by hand). It was left unchanged; the new auto "
              "stops are in transit_stops_auto. To let the tool manage it, add a "
              "stop_source column: 'auto' on rows it may replace, 'manual' on rows to keep.")
        return None
    ex = existing.copy()
    if ex.crs is None:
        ex = ex.set_crs(4326)
    ex = ex.to_crs(4326)
    if ex.geometry.name != "geometry":
        ex = ex.rename_geometry("geometry")
    keep = ex[ex["stop_source"].astype(str).str.lower() != "auto"].copy()
    start = int(pd.to_numeric(keep.get("gid"), errors="coerce").max()) + 1 if len(keep) and "gid" in keep.columns else 1
    out = pd.concat([keep, _auto_rows(start)], ignore_index=True)
    return gpd.GeoDataFrame(out, geometry="geometry", crs=4326)


# ---------------------------------------------------------------------------
# 2. trip_stops_sequence
# ---------------------------------------------------------------------------

def stop_keys(stops: pd.DataFrame) -> pd.Series:
    """Key used for stops in trip_stops_sequence / od_stats: stop_id when every
    row has one, else gid (PostGIS: stop_id is generated from gid)."""
    if "stop_id" in stops.columns and stops["stop_id"].notna().all():
        return stops["stop_id"].astype(str)
    return stops["gid"].astype(str).str.replace(r"\.0$", "", regex=True)


def build_trip_stops_sequence(trips: gpd.GeoDataFrame, stops: gpd.GeoDataFrame, trip_vehicle: dict,
                              params, epsg: int) -> pd.DataFrame:
    buf = float(params.stop_trip_buffer_m)
    spacing = float(params.min_stop_spacing_m)
    tol = float(params.heading_tolerance_deg)

    tm = _to_metric(trips, epsg)
    sm = _to_metric(stops, epsg)
    sm = sm.assign(_key=stop_keys(sm).values)
    name_col = "stop_name" if "stop_name" in sm.columns else ("name" if "name" in sm.columns else None)
    head = sm["heading_deg"].astype(float).values if "heading_deg" in sm.columns else np.full(len(sm), np.nan)
    keys, names = sm["_key"].values, (sm[name_col].values if name_col else np.full(len(sm), None))
    sgeoms = np.asarray(sm.geometry.values)
    tree = STRtree(sgeoms)
    tgeoms = np.asarray(tm.geometry.values)
    pairs = tree.query(tgeoms, predicate="dwithin", distance=buf)
    cand = defaultdict(list)
    for ti, si in zip(pairs[0].tolist(), pairs[1].tolist()):
        cand[ti].append(si)

    rows = []
    gid = 1
    for ti in range(len(tm)):
        if ti not in cand:
            continue
        line = tgeoms[ti]
        L = line.length
        if L <= 0:
            continue
        t_gid = int(tm["gid"].iloc[ti])
        obs = tm["observer_id"].iloc[ti] if "observer_id" in tm.columns else None
        hits = []
        for si in cand[ti]:
            s = line.project(sgeoms[si])
            h = head[si]
            if not math.isnan(h) and angle_diff(bearing_at(line, s), h) > tol:
                continue
            hits.append((s / L, keys[si], s, si))
        hits.sort(key=lambda x: (x[0], x[1]))
        last = None
        seq = 1
        for frac, key, s, si in hits:
            if last is not None and s - last < spacing:
                continue
            rows.append({"gid": gid, "t_id": t_gid, "observer_trip_id": obs, "stop_id": str(key),
                         "stop_name": names[si], "distance": float(s), "distance_frac": float(frac),
                         "vehicle_name": trip_vehicle.get(t_gid),
                         "distance_from_prev": None if last is None else float(s - last),
                         "stop_sequence": seq})
            last = s
            seq += 1
            gid += 1
    cols = ["gid", "t_id", "observer_trip_id", "stop_id", "stop_name", "distance", "distance_frac",
            "vehicle_name", "distance_from_prev", "stop_sequence"]
    if not rows:
        raise ValueError("No stop-to-trip matches were found while building trip_stops_sequence.")
    return pd.DataFrame(rows, columns=cols)


# ---------------------------------------------------------------------------
# 3. od_stats
# ---------------------------------------------------------------------------

def _to_seconds_of_day(v) -> Optional[float]:
    if v is None or (isinstance(v, float) and math.isnan(v)):
        return None
    if hasattr(v, "hour") and not isinstance(v, str):
        return v.hour * 3600 + v.minute * 60 + v.second + getattr(v, "microsecond", 0) / 1e6
    s = str(v).strip()
    m = re.match(r"^(\d{1,2}):(\d{2})(?::(\d{2})(?:\.(\d+))?)?", s)
    if not m:
        ts = pd.to_datetime(s, errors="coerce")
        if pd.isna(ts):
            return None
        return ts.hour * 3600 + ts.minute * 60 + ts.second
    h, mi, se = int(m.group(1)), int(m.group(2)), int(m.group(3) or 0)
    frac = float("0." + m.group(4)) if m.group(4) else 0.0
    return h * 3600 + mi * 60 + se + frac


def prepare_intervals(intervals: pd.DataFrame) -> pd.DataFrame:
    iv = intervals.copy()
    if "active" in iv.columns:
        iv = iv[truthy(iv["active"]).values]
    if "interval_name" in iv.columns and "name" not in iv.columns:
        iv = iv.rename(columns={"interval_name": "name"})
    iv["s_sec"] = iv["start_time"].apply(_to_seconds_of_day)
    iv["e_sec"] = iv["end_time"].apply(_to_seconds_of_day)
    iv = iv[iv["s_sec"].notna() & iv["e_sec"].notna()].copy()
    iv["interval_start"] = iv["s_sec"].apply(
        lambda x: f"{int(x)//3600:02d}:{int(x)%3600//60:02d}:{int(x)%60:02d}")
    if "name" not in iv.columns:
        iv["name"] = iv["gid"].astype(str)
    return iv


def match_intervals(local: pd.Series, iv: pd.DataFrame) -> pd.DataFrame:
    """Rows (obs index, interval gid) for local departure times. [start, end);
    end <= start wraps past midnight; mon..sun flags checked when present."""
    sec = (local.dt.hour * 3600 + local.dt.minute * 60 + local.dt.second
           + local.dt.microsecond / 1e6).values
    has_days = all(d in iv.columns for d in DAY_COLUMNS)
    out = []
    for _, r in iv.iterrows():
        s, e = r["s_sec"], r["e_sec"]
        if e > s:
            m = (sec >= s) & (sec < e)
            early = np.zeros(len(sec), dtype=bool)
        else:
            early = sec < e
            m = (sec >= s) | early
        if has_days:
            eff = local - pd.to_timedelta(early.astype(int), unit="D")
            dow = eff.dt.dayofweek.values  # Mon=0
            flags = []
            for d in DAY_COLUMNS:
                v = r[d]
                flags.append(True if (v is None or (isinstance(v, float) and math.isnan(v)))
                             else str(v).strip().lower() in _TRUE)
            m = m & np.array([flags[k] for k in dow], dtype=bool)
        for k in np.where(m)[0]:
            out.append((local.index[k], r["gid"]))
    return pd.DataFrame(out, columns=["obs_idx", "interval_id"])


def build_od_stats(trips: gpd.GeoDataFrame, tss: pd.DataFrame, stops: gpd.GeoDataFrame,
                   trackpoints: gpd.GeoDataFrame, inst: pd.DataFrame, intervals: pd.DataFrame,
                   params, local_timezone: str, epsg: int, feedback=None) -> gpd.GeoDataFrame:
    fb = _fb(feedback)
    per_vehicle = bool(params.distinguish_speeds_by_vehicle)

    # ---- segments ----
    tm = _to_metric(trips, epsg)
    line_by_gid = {int(g): geom for g, geom in zip(tm["gid"], tm.geometry)}
    segs = []
    for t_id, g in tss.sort_values(["t_id", "stop_sequence"]).groupby("t_id", sort=False):
        line = line_by_gid.get(int(t_id))
        if line is None or len(g) < 2:
            continue
        sid, fr, di, vn = g["stop_id"].values, g["distance_frac"].values, g["distance"].values, g["vehicle_name"].values
        for i in range(len(g) - 1):
            a = min(max(float(fr[i]), 0.0), 1.0)
            b = min(max(float(fr[i + 1]), 0.0), 1.0)
            dist = float(di[i + 1]) - float(di[i])
            if a >= 1.0 or b <= a or dist <= 0:
                continue
            geom = substring(line, a, b, normalized=True)
            if geom.is_empty or geom.geom_type != "LineString":
                continue
            segs.append({"o_id": str(sid[i]), "d_id": str(sid[i + 1]), "vehicle_name": vn[i],
                         "dist": dist, "geometry": geom, "geom_key": geom.wkb_hex})
    if not segs:
        raise ValueError("No OD segments could be built from trip_stops_sequence.")
    seg = pd.DataFrame(segs)
    od_segments = seg.groupby(["o_id", "d_id", "vehicle_name", "geom_key"], dropna=False, as_index=False) \
        .agg(dist=("dist", "mean"), geometry=("geometry", "first"))
    by_key = od_segments.groupby(["o_id", "d_id", "vehicle_name"], dropna=False, as_index=False)["dist"].mean()
    key_cols = ["o_id", "d_id", "vehicle_name"] if per_vehicle else ["o_id", "d_id"]
    seg_keys = by_key.groupby(key_cols, dropna=False, as_index=False)["dist"].mean()

    # ---- survey times at the stops of their own trip ----
    inst_stops = inst.merge(tss[["t_id", "stop_id", "stop_sequence", "distance"]], on="t_id")
    if inst_stops.empty:
        raise ValueError("No valid finished survey is linked to a trip that has stops.")
    sm = _to_metric(stops, epsg).assign(_key=lambda d: stop_keys(d).values)
    stop_geom = dict(zip(sm["_key"], sm.geometry))
    tp = _to_metric(trackpoints, epsg)
    tp = tp.assign(instance_id=tp["onboard_instance_id"].astype(str), t=to_utc(tp["timestamp"]))
    tp = tp[tp["t"].notna() & tp["instance_id"].isin(set(inst["instance_id"]))]
    buf = float(params.trackpoint_buffer_m)
    times = []
    for iid, g in inst_stops.groupby("instance_id"):
        pts = tp[tp["instance_id"] == iid]
        if pts.empty:
            continue
        tree = STRtree(np.asarray(pts.geometry.values))
        tvals = pts["t"].values
        for r in g.itertuples(index=False):
            sg = stop_geom.get(r.stop_id)
            if sg is None:
                continue
            hit = tree.query(sg, predicate="dwithin", distance=buf)
            if len(hit):
                times.append((iid, r.inst_vehicle, r.stop_id, r.stop_sequence, r.distance, tvals[hit].max()))
    T = pd.DataFrame(times, columns=["instance_id", "inst_vehicle", "stop_id", "stop_sequence", "distance", "t"])
    if T.empty:
        raise ValueError(f"No survey trackpoints within {buf} m of the stops on their own trips.")

    # ---- observations of segments ----
    a = T.merge(seg_keys, left_on="stop_id", right_on="o_id")
    if per_vehicle:
        a = a[a["inst_vehicle"].astype(str) == a["vehicle_name"].astype(str)]
    ab = a.merge(T[["instance_id", "stop_id", "stop_sequence", "distance", "t"]],
                 left_on=["instance_id", "d_id"], right_on=["instance_id", "stop_id"], suffixes=("_o", "_d"))
    path = ab["distance_d"] - ab["distance_o"]
    ok = ((ab["stop_sequence_d"] > ab["stop_sequence_o"]) & (ab["t_d"] > ab["t_o"])
          & ((path - ab["dist"]).abs() <= np.maximum(PATH_TOLERANCE_ABS_M, PATH_TOLERANCE_REL * ab["dist"])))
    obs = ab[ok].copy()
    obs["time_diff"] = (obs["t_d"] - obs["t_o"]).dt.total_seconds()
    if not per_vehicle:
        obs["vehicle_name"] = "_pooled_"
    if obs.empty:
        raise ValueError("No survey observed any segment (check stops, trackpoint buffer and vehicles).")
    fb.pushInfo(f"OD observations: {len(obs)} from {obs['instance_id'].nunique()} surveys.")

    # ---- local time → intervals ----
    iv = prepare_intervals(intervals)
    if iv.empty:
        raise ValueError("No active intervals with parseable start/end times were found.")
    t_o = pd.DatetimeIndex(obs["t_o"])
    if t_o.tz is None:          # numpy drops the zone; the values are UTC
        t_o = t_o.tz_localize("UTC")
    local = pd.Series(t_o.tz_convert(local_timezone).tz_localize(None), index=obs.index)
    mi = match_intervals(local, iv)
    if mi.empty:
        raise ValueError("No OD observations fall inside an active interval (check the local time zone).")
    ob = obs.loc[mi["obs_idx"]].reset_index(drop=True)
    ob["interval_id"] = mi["interval_id"].values

    tier1 = ob.groupby(["o_id", "d_id", "interval_id", "vehicle_name"], dropna=False, as_index=False) \
        .agg(duration=("time_diff", "mean"), n_samples=("time_diff", "count"))
    tier1["from_id"] = tier1["o_id"]
    tier1["to_id"] = tier1["d_id"]
    tier1["duration"] = tier1["duration"].round().astype(int)
    tier1["calc_method"] = "calculated"

    # ---- candidates and tiers ----
    ivm = iv[["gid", "name", "interval_start"]].rename(columns={"gid": "interval_id", "name": "interval_name"})
    candidates = od_segments.merge(ivm, how="cross")
    merge_keys = ["o_id", "d_id", "vehicle_name"] if per_vehicle else ["o_id", "d_id"]
    t1 = tier1.drop(columns=["vehicle_name"]) if not per_vehicle else tier1
    merged = candidates.merge(
        t1[merge_keys + ["interval_id", "from_id", "to_id", "duration", "n_samples", "calc_method"]],
        on=merge_keys + ["interval_id"], how="left")
    merged["key_dist"] = merged.groupby(["o_id", "d_id", "vehicle_name"], dropna=False)["dist"].transform("mean")
    merged = fill_tier2_trip_neighbors(merged, tss)
    merged = fill_tier3_other_intervals(merged, merge_keys)
    merged = fill_tier4_trip_avg_speed(merged, tss)
    merged = fill_tier5_vehicle_citywide(merged)
    merged = fill_tier6_global(merged)
    before = len(merged)
    merged = merged[merged["duration"].notna()].copy()
    if before - len(merged):
        fb.pushInfo(f"Dropped {before - len(merged)} OD rows that no tier could fill.")
    if merged.empty:
        raise ValueError("No OD segment durations could be calculated or estimated.")
    merged["n_samples"] = merged["n_samples"].fillna(0).astype(int)
    merged["duration"] = merged["duration"].round().astype(int)
    out = gpd.GeoDataFrame(merged, geometry="geometry", crs=epsg).to_crs(4326)
    out.insert(0, "gid", range(1, len(out) + 1))
    out["speed"] = (out["dist"] / out["duration"].replace(0, np.nan)) * 3.6
    fb.pushInfo(f"OD stats by calc_method: {out['calc_method'].value_counts().to_dict()}")
    keep = ["gid", "o_id", "d_id", "interval_id", "interval_name", "interval_start", "vehicle_name",
            "dist", "duration", "speed", "calc_method", "n_samples", "geometry"]
    return out[keep]


# ---- tiered estimation (unchanged rules from 2.1–2.4) ----

def _segments_of_trips(tss: pd.DataFrame) -> pd.DataFrame:
    t = tss.sort_values(["t_id", "stop_sequence"]).copy()
    t["o_id"] = t["stop_id"].astype(str)
    t["d_id"] = t.groupby("t_id")["stop_id"].shift(-1)
    t = t[t["d_id"].notna()].copy()
    t["d_id"] = t["d_id"].astype(str)
    return t


def _calc_speeds(merged):
    """Calculated rows, one per (segment, vehicle, interval), with speed from the
    segment's mean length (SQL: tier1_with_speed over od_segments_by_key)."""
    f = merged[merged["calc_method"] == "calculated"].copy()
    f = f.drop_duplicates(["o_id", "d_id", "vehicle_name", "interval_id"])
    f["speed_mps"] = f["key_dist"] / f["duration"]
    return f


def _apply(merged, idx, speed, method):
    dist = merged.at[idx, "dist"]
    if speed is None or pd.isna(speed) or speed <= 0 or pd.isna(dist) or dist <= 0:
        return False
    merged.at[idx, "duration"] = float(dist) / float(speed)
    merged.at[idx, "calc_method"] = method
    return True


def fill_tier2_trip_neighbors(merged: pd.DataFrame, tss: pd.DataFrame) -> pd.DataFrame:
    """Tier 2: inverse-sequence-distance weighted speed of the nearest calculated
    segments before/after on the same trip, interval and vehicle (first trip wins)."""
    f = _calc_speeds(merged)
    if f.empty or tss.empty:
        return merged
    speed = f.set_index(["o_id", "d_id", "vehicle_name", "interval_id"])["speed_mps"].to_dict()
    t = _segments_of_trips(tss)
    est = {}
    ivs = sorted(merged["interval_id"].dropna().unique().tolist())
    for _, g in t.groupby("t_id", sort=True):
        g = g.sort_values("stop_sequence")
        o, d, v = g["o_id"].values, g["d_id"].values, g["vehicle_name"].values
        n = len(g)
        for iv in ivs:
            sp = np.array([speed.get((o[i], d[i], v[i], iv), np.nan) for i in range(n)], dtype=float)
            fin = np.where(np.isfinite(sp))[0]
            if not len(fin):
                continue
            for i in range(n):
                if np.isfinite(sp[i]):
                    continue
                L = fin[fin < i]; R = fin[fin > i]
                lo = L[-1] if len(L) else None; r = R[0] if len(R) else None
                if lo is not None and r is not None:
                    wl, wr = 1.0 / (i - lo), 1.0 / (r - i)
                    s = (wl * sp[lo] + wr * sp[r]) / (wl + wr)
                elif lo is not None:
                    s = sp[lo]
                else:
                    s = sp[r]
                est.setdefault((o[i], d[i], v[i], iv), float(s))
    for idx in merged.index[merged["duration"].isna()]:
        k = tuple(merged.at[idx, c] for c in ("o_id", "d_id", "vehicle_name", "interval_id"))
        _apply(merged, idx, est.get(k), "interpolated_segment_neighbors")
    return merged


def fill_tier3_other_intervals(merged: pd.DataFrame, merge_keys: list) -> pd.DataFrame:
    """Tier 3: same segment's calculated speed averaged over the other intervals."""
    f = _calc_speeds(merged)
    if f.empty:
        return merged
    sp = f.groupby(merge_keys, dropna=False)["speed_mps"].mean().to_dict()
    for idx in merged.index[merged["duration"].isna()]:
        k = tuple(merged.at[idx, c] for c in merge_keys)
        k = k[0] if len(k) == 1 else k
        _apply(merged, idx, sp.get(k), "interpolated_same_segment_other_interval")
    return merged


def fill_tier4_trip_avg_speed(merged: pd.DataFrame, tss: pd.DataFrame) -> pd.DataFrame:
    """Tier 4: average calculated speed of the trips the segment is on (same vehicle, interval)."""
    f = _calc_speeds(merged)
    if f.empty or tss.empty:
        return merged
    t = _segments_of_trips(tss)
    seg_trips = t.groupby(["o_id", "d_id", "vehicle_name"], dropna=False)["t_id"].apply(list).to_dict()
    f["_t"] = [seg_trips.get((a, b, c), []) for a, b, c in zip(f["o_id"], f["d_id"], f["vehicle_name"])]
    ex = f.explode("_t").dropna(subset=["_t"])
    if ex.empty:
        return merged
    trip_speed = ex.groupby(["_t", "vehicle_name", "interval_id"], dropna=False)["speed_mps"].mean().to_dict()
    for idx in merged.index[merged["duration"].isna()]:
        v, iv = merged.at[idx, "vehicle_name"], merged.at[idx, "interval_id"]
        ss = [trip_speed.get((tid, v, iv)) for tid in seg_trips.get((merged.at[idx, "o_id"], merged.at[idx, "d_id"], v), [])]
        ss = [s for s in ss if s is not None and not pd.isna(s) and s > 0]
        if ss:
            _apply(merged, idx, sum(ss) / len(ss), "estimated_route_avg")
    return merged


def fill_tier5_vehicle_citywide(merged: pd.DataFrame) -> pd.DataFrame:
    """Tier 5: citywide calculated speed for the same vehicle and interval."""
    f = _calc_speeds(merged)
    if f.empty:
        return merged
    sp = f.groupby(["vehicle_name", "interval_id"], dropna=False)["speed_mps"].mean().to_dict()
    for idx in merged.index[merged["duration"].isna()]:
        _apply(merged, idx, sp.get((merged.at[idx, "vehicle_name"], merged.at[idx, "interval_id"])),
               "estimated_vehicle_avg")
    return merged


def fill_tier6_global(merged: pd.DataFrame) -> pd.DataFrame:
    """Tier 6: citywide speed per interval, then overall."""
    f = _calc_speeds(merged)
    if f.empty:
        return merged
    by_iv = f.groupby("interval_id", dropna=False)["speed_mps"].mean().to_dict()
    glob = float(f["speed_mps"].mean())
    for idx in merged.index[merged["duration"].isna()]:
        _apply(merged, idx, by_iv.get(merged.at[idx, "interval_id"], glob), "estimated_citywide")
    return merged


# ---------------------------------------------------------------------------
# Orchestration
# ---------------------------------------------------------------------------

def build_derived_layers(*, trips, trips_view, agencies, vehicles, intervals, raw_stops, onboard,
                         trackpoints, existing_stops, params, local_timezone, rebuild_stops=True,
                         feedback=None) -> dict:
    """Build every derived layer from in-memory tables (GeoPackage tools).

    Returns a dict with stop_points, stop_clusters, stops_auto (QA),
    stops (new transit_stops, or None if left unchanged), trip_stops_sequence,
    od_stats and metric_epsg.
    """
    fb = _fb(feedback)
    tz = validate_timezone(local_timezone)
    epsg = metric_epsg_for(trips)
    fb.pushInfo(f"Distances measured in EPSG:{epsg} (local UTM zone); local time zone {tz}.")
    out = {"metric_epsg": epsg, "stop_points": None, "stop_clusters": None, "stops_auto": None, "stops": None}

    if raw_stops is not None and onboard is not None and not raw_stops.empty:
        sp, sc, sa = build_stops(raw_stops, onboard, trips, params, epsg, feedback)
        out.update(stop_points=sp, stop_clusters=sc, stops_auto=sa)
        if rebuild_stops and sa is not None and not sa.empty:
            out["stops"] = merge_stops(existing_stops, sa, feedback)
    elif rebuild_stops:
        _warn(feedback, "raw_stops / raw_onboard_instances missing: stops not rebuilt.")
    stops = out["stops"] if out["stops"] is not None else existing_stops
    if stops is None or stops.empty:
        raise ValueError("There are no stops to sequence (transit_stops is empty).")

    trip_vehicle = trip_vehicle_names(trips_view if trips_view is not None else trips, agencies, vehicles)
    tss_trips = trips_view if trips_view is not None else trips
    tss = build_trip_stops_sequence(tss_trips, stops, trip_vehicle, params, epsg)
    out["trip_stops_sequence"] = tss
    fb.pushInfo(f"trip_stops_sequence: {len(tss)} rows on {tss['t_id'].nunique()} trips.")

    inst = instance_context(onboard, trips, trip_vehicle, agencies, vehicles)
    mism = 0
    if not inst.empty:
        tv = inst["t_id"].map(trip_vehicle)
        mism = int(((inst["inst_vehicle"].astype(str) != tv.astype(str)) & tv.notna()).sum())
    if mism:
        fb.pushInfo(f"{mism} survey(s) recorded a vehicle type different from their trip's; "
                    "they count toward their own vehicle type.")
    out["od_stats"] = build_od_stats(tss_trips, tss, stops, trackpoints, inst, intervals, params, tz, epsg, feedback)
    return out


# ---------------------------------------------------------------------------
# Build info (GeoPackage)
# ---------------------------------------------------------------------------

def read_build_info_gpkg(gpkg_path: str) -> dict:
    import sqlite3
    with sqlite3.connect(gpkg_path) as con:
        ok = con.execute("SELECT 1 FROM sqlite_master WHERE name = ?", (BUILD_INFO_TABLE,)).fetchone()
        if not ok:
            return {}
        return dict(con.execute(_SQL_GPKG_READ_BUILD_INFO).fetchall())


def write_build_info_gpkg(gpkg_path: str, info: dict) -> None:
    import sqlite3
    with sqlite3.connect(gpkg_path) as con:
        con.execute(_SQL_GPKG_CREATE_BUILD_INFO)
        for k, v in info.items():
            con.execute(_SQL_GPKG_WRITE_BUILD_INFO, (k, None if v is None else str(v)))
