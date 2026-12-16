/*==============================================================================
   STOP PROCESSING  —  direction of travel from the survey's own trip (v3)
   ----------------------------------------------------------------------------
   Same rules as tfc_tools_common/sdi_derived.py::build_stops (see its module
   docstring); tests check that the two agree.

   Why not GTFS direction_id: it only means something within one route. Two
   routes on the same street can label the same direction 0 and 1, so grouping
   stops by direction_id city-wide merged opposite carriageways and split stops
   on the same kerb. Instead each raw stop takes the bearing of the trip it was
   surveyed on ("heading"), and stops are clustered with that bearing.

   Steps: per-trip DBSCAN → snap onto own trip → merge clusters of different
   trips within eps whose headings agree (connected groups) → rescue isolated
   stops → pair opposite-direction stops.

   Matviews:
     transit._stop_points   (QA)  each raw stop, its trip, heading and per-trip cluster
     transit._stop_clusters (QA)  one row per per-trip cluster
     transit.stops_auto           the auto stops (loaded into transit.stops
                                  by load_stops.sql, keeping manual stops)

   PLACEHOLDERS (filled by tfc_tools_common/sdi_derived_sql.py):
     {metric_srid} {raw_stop_name_expr} {dbscan_eps_m} {dbscan_minpoints}
     {snap_max_m} {terminal_m} {pair_max_m} {rescue_gap_m} {heading_tolerance_deg}
   Requires sdi_functions.sql.
==============================================================================*/

DROP MATERIALIZED VIEW IF EXISTS transit.stops_auto CASCADE;
DROP MATERIALIZED VIEW IF EXISTS transit._stop_clusters CASCADE;
DROP MATERIALIZED VIEW IF EXISTS transit._stop_points CASCADE;

/*----------------------------------------------------------------------------
 1. Raw stops with the heading of their own trip; DBSCAN per trip, so busy
    corridors (many routes) don't chain hundreds of metres of stops into one.
----------------------------------------------------------------------------*/
CREATE MATERIALIZED VIEW transit._stop_points AS
WITH trips_m AS (
  SELECT gid, observer_id::text AS observer_id, ST_Transform(geom, {metric_srid}) AS gm
  FROM transit.trips
  WHERE geom IS NOT NULL AND NOT ST_IsEmpty(geom)
),
attributed AS (
  SELECT s.gid                                   AS src_id,
         NULLIF(BTRIM(regexp_replace({raw_stop_name_expr}, '\s+', ' ', 'g'), ' '), '') AS raw_name,
         t.gid                                   AS trip_gid,
         ST_Transform(s.geom, {metric_srid})     AS pm,
         t.gm
  FROM raw.stops s
  JOIN raw.onboard_instances oi ON s.onboard_instance_observer_id::text = oi.id::text
  JOIN trips_m t ON oi.trip_id::text = t.observer_id
  WHERE s.geom IS NOT NULL AND ST_Length(t.gm) > 0
),
headed AS (
  SELECT src_id, raw_name, trip_gid, pm,
         transit._tfc_bearing_at(gm, ST_LineLocatePoint(gm, pm) * ST_Length(gm)) AS heading
  FROM attributed
)
SELECT
  src_id,
  raw_name,
  trip_gid,
  heading AS heading_deg,
  ST_ClusterDBSCAN(pm, eps := {dbscan_eps_m}, minpoints := {dbscan_minpoints})
    OVER (PARTITION BY trip_gid) AS cluster_id,
  ST_Transform(pm, 4326)::geometry(Point, 4326) AS geom
FROM headed;

CREATE INDEX IF NOT EXISTS _stop_points_geom_gix ON transit._stop_points USING GIST (geom);

/*----------------------------------------------------------------------------
 2. QA: one row per cluster.
----------------------------------------------------------------------------*/
CREATE MATERIALIZED VIEW transit._stop_clusters AS
WITH name_counts AS (
  SELECT trip_gid, cluster_id, raw_name, COUNT(*) AS cnt
  FROM transit._stop_points
  WHERE cluster_id IS NOT NULL AND raw_name IS NOT NULL
  GROUP BY trip_gid, cluster_id, raw_name
),
name_mode AS (
  SELECT DISTINCT ON (trip_gid, cluster_id) trip_gid, cluster_id, raw_name AS mode_name
  FROM name_counts
  ORDER BY trip_gid, cluster_id, cnt DESC, raw_name COLLATE "C"
)
SELECT
  p.trip_gid,
  p.cluster_id,
  COUNT(*) AS n_points,
  transit._tfc_norm_deg(degrees(atan2(SUM(sin(radians(p.heading_deg))),
                                      SUM(cos(radians(p.heading_deg)))))) AS heading_deg,
  COALESCE(n.mode_name, 'Unnamed') AS mode_name,
  ST_Transform(ST_Centroid(ST_Collect(ST_Transform(p.geom, {metric_srid}))), 4326)::geometry(Point, 4326) AS centroid
FROM transit._stop_points p
LEFT JOIN name_mode n USING (trip_gid, cluster_id)
WHERE p.cluster_id IS NOT NULL
GROUP BY p.trip_gid, p.cluster_id, n.mode_name;

CREATE INDEX IF NOT EXISTS _stop_clusters_centroid_gix ON transit._stop_clusters USING GIST (centroid);

/*----------------------------------------------------------------------------
 3. stops_auto: snap clusters onto their own trips, rescue isolated stops,
    pair opposite-direction stops.
----------------------------------------------------------------------------*/
CREATE MATERIALIZED VIEW transit.stops_auto AS
WITH RECURSIVE
trips_m AS (
  SELECT gid, ST_Transform(geom, {metric_srid}) AS gm
  FROM transit.trips
  WHERE geom IS NOT NULL AND NOT ST_IsEmpty(geom)
),
pts AS (
  SELECT src_id, raw_name, trip_gid, heading_deg, cluster_id, ST_Transform(geom, {metric_srid}) AS pm
  FROM transit._stop_points
),
-- ---- Tier A, step 1: per-trip clusters snapped onto their own trip ----
cl AS (
  SELECT trip_gid, cluster_id, COUNT(*) AS n_points, ST_Centroid(ST_Collect(pm)) AS c_m
  FROM pts WHERE cluster_id IS NOT NULL
  GROUP BY trip_gid, cluster_id
),
-- Snapping: the position along the line is taken once, from the point being
-- snapped, and both the snapped point and the heading come from it (re-locating
-- the snapped point can land on the other pass of an out-and-back trip).
cand AS (
  SELECT c.trip_gid, c.cluster_id, c.n_points, t.gm,
         ST_LineLocatePoint(t.gm, c.c_m) * ST_Length(t.gm) AS s_m
  FROM cl c JOIN trips_m t ON t.gid = c.trip_gid
  WHERE ST_Distance(t.gm, c.c_m) <= {snap_max_m}
),
cand_h AS (
  SELECT trip_gid, cluster_id, n_points,
         ST_LineInterpolatePoint(gm, s_m / ST_Length(gm)) AS g_m,
         transit._tfc_bearing_at(gm, s_m) AS heading
  FROM cand
),
-- ---- Tier A, step 2: merge clusters of different trips at the same place and direction ----
-- Linked when within eps AND headings within the tolerance; groups = connected
-- components (recursive closure), labelled by their smallest node id.
cand_n AS (
  SELECT ROW_NUMBER() OVER (ORDER BY trip_gid, cluster_id) AS nid, c.* FROM cand_h c
),
-- Neighbour searches use a grid (cell = search radius) and an equality join
-- on neighbouring cells, so they stay linear on city-size data (a CTE has no
-- spatial index); ST_DWithin then applies the exact distance.
cand_g AS (
  SELECT c.*, floor(ST_X(c.g_m) / GREATEST({dbscan_eps_m}, 0.001))::bigint AS cx,
              floor(ST_Y(c.g_m) / GREATEST({dbscan_eps_m}, 0.001))::bigint AS cy
  FROM cand_n c
),
cand_e AS (
  SELECT a.nid AS src, b.nid AS dst
  FROM cand_g a
  CROSS JOIN (VALUES (-1,-1),(-1,0),(-1,1),(0,-1),(0,0),(0,1),(1,-1),(1,0),(1,1)) AS d(dx, dy)
  JOIN cand_g b ON b.cx = a.cx + d.dx AND b.cy = a.cy + d.dy
  WHERE ST_DWithin(a.g_m, b.g_m, {dbscan_eps_m})
    AND COALESCE(transit._tfc_angle_diff(a.heading, b.heading) <= {heading_tolerance_deg}, TRUE)
),
cand_reach AS (
  SELECT src, dst FROM cand_e
  UNION
  SELECT r.src, e.dst FROM cand_reach r JOIN cand_e e ON e.src = r.dst
),
cand_m AS (
  SELECT c.*, g.mid
  FROM cand_n c JOIN (SELECT src, MIN(dst) AS mid FROM cand_reach GROUP BY src) g ON g.src = c.nid
),
merged AS (
  SELECT mid, SUM(n_points) AS n_points,
         ST_SetSRID(ST_MakePoint(SUM(ST_X(g_m) * n_points) / SUM(n_points),
                                 SUM(ST_Y(g_m) * n_points) / SUM(n_points)), {metric_srid}) AS rep,
         array_agg(DISTINCT trip_gid) AS trips
  FROM cand_m GROUP BY mid
),
merged_names AS (
  SELECT DISTINCT ON (mid) mid, raw_name AS mode_name
  FROM (SELECT m.mid, p.raw_name, COUNT(*) AS cnt
        FROM cand_m m JOIN pts p ON p.trip_gid = m.trip_gid AND p.cluster_id = m.cluster_id
        WHERE p.raw_name IS NOT NULL
        GROUP BY m.mid, p.raw_name) z
  ORDER BY mid, cnt DESC, raw_name COLLATE "C"
),
tierA_snap AS (
  SELECT m.n_points, COALESCE(n.mode_name, 'Unnamed') AS stop_name, sn.gm,
         ST_LineLocatePoint(sn.gm, m.rep) * ST_Length(sn.gm) AS s_m
  FROM merged m
  LEFT JOIN merged_names n USING (mid)
  JOIN LATERAL (
    SELECT t.gm FROM trips_m t WHERE t.gid = ANY (m.trips)
    ORDER BY ST_Distance(t.gm, m.rep), t.gid
    LIMIT 1
  ) sn ON TRUE
),
tierA AS (
  SELECT stop_name, n_points, g_m,
         transit._tfc_bearing_at(gm, s_m) AS heading,
         CASE WHEN ST_DWithin(g_m, ST_StartPoint(gm), {terminal_m})
                OR ST_DWithin(g_m, ST_EndPoint(gm), {terminal_m})
              THEN 'Terminal' ELSE 'Informal' END AS stop_type
  FROM (SELECT stop_name, n_points, gm, s_m,
               ST_LineInterpolatePoint(gm, s_m / ST_Length(gm)) AS g_m FROM tierA_snap) x
),
-- ---- Tier B: coverage rescue ----
-- Unclustered raw stops on their own trip with no compatible stop within
-- rescue_gap, thinned along each trip to one every rescue_gap (walk from the
-- start, keep a point rescue_gap past the last kept one), merged across trips.
noise AS (
  SELECT p.src_id, p.raw_name, p.trip_gid, t.gm,
         ST_LineLocatePoint(t.gm, p.pm) * ST_Length(t.gm) AS s_m
  FROM pts p JOIN trips_m t ON t.gid = p.trip_gid
  WHERE p.cluster_id IS NULL
    AND {rescue_gap_m} > 0
    AND ST_Distance(t.gm, p.pm) <= {snap_max_m}
),
noise_h AS (
  SELECT src_id, raw_name, trip_gid, s_m,
         ST_LineInterpolatePoint(gm, s_m / ST_Length(gm)) AS g_m,
         transit._tfc_bearing_at(gm, s_m) AS heading
  FROM noise
),
tierA_g AS (
  SELECT a.g_m, a.heading,
         floor(ST_X(a.g_m) / GREATEST({rescue_gap_m}, 0.001))::bigint AS cx,
         floor(ST_Y(a.g_m) / GREATEST({rescue_gap_m}, 0.001))::bigint AS cy
  FROM tierA a
),
noise_blocked AS (
  SELECT DISTINCT n.src_id
  FROM (SELECT n.*, floor(ST_X(n.g_m) / GREATEST({rescue_gap_m}, 0.001))::bigint AS cx,
                    floor(ST_Y(n.g_m) / GREATEST({rescue_gap_m}, 0.001))::bigint AS cy
        FROM noise_h n) n
  CROSS JOIN (VALUES (-1,-1),(-1,0),(-1,1),(0,-1),(0,0),(0,1),(1,-1),(1,0),(1,1)) AS d(dx, dy)
  JOIN tierA_g a ON a.cx = n.cx + d.dx AND a.cy = n.cy + d.dy
  WHERE ST_DWithin(a.g_m, n.g_m, {rescue_gap_m})
    AND NOT COALESCE(transit._tfc_angle_diff(a.heading, n.heading) > {heading_tolerance_deg}, false)
),
noise_free AS (
  SELECT n.* FROM noise_h n
  WHERE n.src_id NOT IN (SELECT src_id FROM noise_blocked)
),
noise_ord AS (
  SELECT n.*, ROW_NUMBER() OVER (PARTITION BY trip_gid ORDER BY s_m, src_id::text COLLATE "C") AS rn
  FROM noise_free n
),
noise_walk AS (
  SELECT trip_gid, rn, s_m AS last_kept, TRUE AS keep FROM noise_ord WHERE rn = 1
  UNION ALL
  SELECT o.trip_gid, o.rn,
         CASE WHEN o.s_m - w.last_kept >= {rescue_gap_m} THEN o.s_m ELSE w.last_kept END,
         o.s_m - w.last_kept >= {rescue_gap_m}
  FROM noise_walk w JOIN noise_ord o ON o.trip_gid = w.trip_gid AND o.rn = w.rn + 1
),
noise_kept AS (
  SELECT ROW_NUMBER() OVER (ORDER BY o.trip_gid, o.s_m, o.src_id::text COLLATE "C") AS nid, o.*
  FROM noise_ord o JOIN noise_walk w USING (trip_gid, rn)
  WHERE w.keep
),
noise_kg AS (
  SELECT k.*, floor(ST_X(k.g_m) / GREATEST({dbscan_eps_m}, 0.001))::bigint AS cx,
              floor(ST_Y(k.g_m) / GREATEST({dbscan_eps_m}, 0.001))::bigint AS cy
  FROM noise_kept k
),
noise_e AS (
  SELECT a.nid AS src, b.nid AS dst
  FROM noise_kg a
  CROSS JOIN (VALUES (-1,-1),(-1,0),(-1,1),(0,-1),(0,0),(0,1),(1,-1),(1,0),(1,1)) AS d(dx, dy)
  JOIN noise_kg b ON b.cx = a.cx + d.dx AND b.cy = a.cy + d.dy
  WHERE ST_DWithin(a.g_m, b.g_m, {dbscan_eps_m})
    AND COALESCE(transit._tfc_angle_diff(a.heading, b.heading) <= {heading_tolerance_deg}, TRUE)
),
noise_reach AS (
  SELECT src, dst FROM noise_e
  UNION
  SELECT r.src, e.dst FROM noise_reach r JOIN noise_e e ON e.src = r.dst
),
noise_cl AS (
  SELECT k.*, g.ncid
  FROM noise_kept k JOIN (SELECT src, MIN(dst) AS ncid FROM noise_reach GROUP BY src) g ON g.src = k.nid
),
noise_rep AS (
  SELECT ncid, COUNT(*) AS n_points, ST_Centroid(ST_Collect(g_m)) AS rep,
         array_agg(DISTINCT trip_gid) AS trips
  FROM noise_cl GROUP BY ncid
),
noise_names AS (
  SELECT DISTINCT ON (ncid) ncid, raw_name AS mode_name
  FROM (SELECT ncid, raw_name, COUNT(*) AS cnt FROM noise_cl
        WHERE raw_name IS NOT NULL GROUP BY ncid, raw_name) z
  ORDER BY ncid, cnt DESC, raw_name COLLATE "C"
),
rescue_snap AS (
  SELECT r.n_points, COALESCE(nn.mode_name, 'Unnamed') AS stop_name, sn.gm,
         ST_LineLocatePoint(sn.gm, r.rep) * ST_Length(sn.gm) AS s_m
  FROM noise_rep r
  LEFT JOIN noise_names nn USING (ncid)
  JOIN LATERAL (
    SELECT t.gm FROM trips_m t WHERE t.gid = ANY (r.trips)
    ORDER BY ST_Distance(t.gm, r.rep), t.gid
    LIMIT 1
  ) sn ON TRUE
),
rescue_typed AS (
  SELECT stop_name, n_points, g_m,
         transit._tfc_bearing_at(gm, s_m) AS heading,
         CASE WHEN ST_DWithin(g_m, ST_StartPoint(gm), {terminal_m})
                OR ST_DWithin(g_m, ST_EndPoint(gm), {terminal_m})
              THEN 'Terminal' ELSE 'Informal' END AS stop_type
  FROM (SELECT stop_name, n_points, gm, s_m,
               ST_LineInterpolatePoint(gm, s_m / ST_Length(gm)) AS g_m FROM rescue_snap) x
),
rescued AS (
  SELECT * FROM rescue_typed
),
auto AS (
  SELECT ROW_NUMBER() OVER (ORDER BY ST_X(g_m), ST_Y(g_m)) AS auto_id, u.*
  FROM (
    SELECT stop_name, n_points, g_m, heading, stop_type FROM tierA
    UNION ALL
    SELECT stop_name, n_points, g_m, heading, stop_type FROM rescued
  ) u
),
-- ---- Pairing: mutual nearest opposite-heading stop within pair_max ----
auto_g AS (
  SELECT a.auto_id, a.g_m, a.heading,
         floor(ST_X(a.g_m) / GREATEST({pair_max_m}, 0.001))::bigint AS cx,
         floor(ST_Y(a.g_m) / GREATEST({pair_max_m}, 0.001))::bigint AS cy
  FROM auto a
),
opp AS (
  SELECT a.auto_id AS a_id, b.auto_id AS b_id, ST_Distance(a.g_m, b.g_m) AS d
  FROM auto_g a
  CROSS JOIN (VALUES (-1,-1),(-1,0),(-1,1),(0,-1),(0,0),(0,1),(1,-1),(1,0),(1,1)) AS d(dx, dy)
  JOIN auto_g b ON b.cx = a.cx + d.dx AND b.cy = a.cy + d.dy AND a.auto_id <> b.auto_id
  WHERE ST_DWithin(a.g_m, b.g_m, {pair_max_m})
    AND transit._tfc_angle_diff(a.heading, b.heading) >= 180.0 - {heading_tolerance_deg}
),
nn AS (
  SELECT DISTINCT ON (a_id) a_id, b_id FROM opp ORDER BY a_id, d, b_id
),
pairs AS (
  SELECT n1.a_id, n1.b_id
  FROM nn n1 JOIN nn n2 ON n2.a_id = n1.b_id AND n2.b_id = n1.a_id
  WHERE n1.a_id < n1.b_id
),
pair_name AS (
  SELECT p.a_id, p.b_id,
         (SELECT x.stop_name FROM auto x WHERE x.auto_id IN (p.a_id, p.b_id)
          ORDER BY (x.stop_name = 'Unnamed'), x.n_points DESC, x.stop_name COLLATE "C"
          LIMIT 1) AS best
  FROM pairs p
),
members AS (
  SELECT a_id AS auto_id, 'g' || a_id AS grp, best FROM pair_name
  UNION ALL
  SELECT b_id AS auto_id, 'g' || a_id AS grp, best FROM pair_name
)
SELECT
  a.auto_id,
  COALESCE(m.best, a.stop_name)  AS stop_name,
  a.heading                      AS heading_deg,
  0                              AS location_type,   -- GTFS stop/platform
  a.stop_type,
  a.n_points,
  m.grp                          AS stop_group,
  ST_Transform(a.g_m, 4326)::geometry(Point, 4326) AS geom
FROM auto a
LEFT JOIN members m USING (auto_id);

CREATE INDEX IF NOT EXISTS stops_auto_name_idx ON transit.stops_auto (stop_name);
CREATE INDEX IF NOT EXISTS stops_auto_geom_gix ON transit.stops_auto USING GIST (geom);
CREATE INDEX IF NOT EXISTS trips_geom_gix ON transit.trips USING GIST (geom);
