/*==============================================================================
   trip_stops_sequence  —  stops along each trip, in order
   ----------------------------------------------------------------------------
   Same rules as tfc_tools_common/sdi_derived.py::build_trip_stops_sequence.
   * A stop is on a trip when it is within {stop_trip_buffer_m} of the trip
     line AND its heading is within {heading_tolerance_deg} of the trip's
     direction at that point (stops with no heading match either way).
   * Walking along the trip, a stop is kept when it is at least
     {min_stop_spacing_m} past the LAST KEPT stop (not the previous candidate).
   * stop_sequence is numbered 1..n after that filter; one partition key (t_id).
   Distances are metres in the local UTM zone ({metric_srid}).
   Requires sdi_functions.sql and transit.stops.heading_deg.
==============================================================================*/

DROP MATERIALIZED VIEW IF EXISTS transit.trip_stops_sequence CASCADE;
CREATE MATERIALIZED VIEW transit.trip_stops_sequence AS
WITH RECURSIVE
trips_m AS (
  SELECT tv.gid, tv.observer_id, tv.vehicle_name::text AS vehicle_name,
         ST_Transform(tv.geom, {metric_srid}) AS gm
  FROM transit.trips_view tv
  WHERE tv.geom IS NOT NULL AND NOT ST_IsEmpty(tv.geom)
),
stops_m AS (
  SELECT s.gid, s.stop_name, s.heading_deg, ST_Transform(s.geom, {metric_srid}) AS pm
  FROM transit.stops s
  WHERE s.geom IS NOT NULL
),
cand AS (
  SELECT t.gid AS t_id, t.observer_id AS observer_trip_id, s.gid::text AS stop_id, s.stop_name,
         t.vehicle_name, s.heading_deg, t.gm,
         ST_LineLocatePoint(t.gm, s.pm)                    AS frac,
         ST_LineLocatePoint(t.gm, s.pm) * ST_Length(t.gm)  AS dist
  FROM trips_m t
  JOIN stops_m s ON ST_DWithin(t.gm, s.pm, {stop_trip_buffer_m})
  WHERE ST_Length(t.gm) > 0
),
cand_ok AS (
  SELECT c.t_id, c.observer_trip_id, c.stop_id, c.stop_name, c.vehicle_name, c.frac, c.dist,
         ROW_NUMBER() OVER (PARTITION BY c.t_id ORDER BY c.frac, c.stop_id COLLATE "C") AS rn
  FROM cand c
  WHERE c.heading_deg IS NULL
     OR transit._tfc_angle_diff(transit._tfc_bearing_at(c.gm, c.dist), c.heading_deg) <= {heading_tolerance_deg}
),
walk AS (
  SELECT t_id, rn, dist AS last_kept, TRUE AS keep, NULL::double precision AS from_prev
  FROM cand_ok WHERE rn = 1
  UNION ALL
  SELECT c.t_id, c.rn,
         CASE WHEN c.dist - w.last_kept >= {min_stop_spacing_m} THEN c.dist ELSE w.last_kept END,
         c.dist - w.last_kept >= {min_stop_spacing_m},
         c.dist - w.last_kept
  FROM walk w
  JOIN cand_ok c ON c.t_id = w.t_id AND c.rn = w.rn + 1
)
SELECT
  ROW_NUMBER() OVER (ORDER BY c.t_id, c.rn)          AS gid,
  c.t_id,
  c.observer_trip_id,
  c.stop_id,
  c.stop_name,
  c.dist                                              AS distance,
  c.frac                                              AS distance_frac,
  c.vehicle_name,
  w.from_prev                                         AS distance_from_prev,   -- from the previous KEPT stop
  ROW_NUMBER() OVER (PARTITION BY c.t_id ORDER BY c.rn) AS stop_sequence
FROM cand_ok c
JOIN walk w USING (t_id, rn)
WHERE w.keep;

CREATE INDEX IF NOT EXISTS trip_stops_sequence_idx ON transit.trip_stops_sequence (t_id, stop_sequence);
CREATE INDEX IF NOT EXISTS trip_stops_sequence_stop_idx ON transit.trip_stops_sequence (stop_id);
