/*==============================================================================
   od_stats  —  travel time per segment, interval and vehicle type
   ----------------------------------------------------------------------------
   Same rules as tfc_tools_common/sdi_derived.py::build_od_stats.

   PHASE 1 (observed, "calculated"):
   * Segments = consecutive stops of each trip in trip_stops_sequence
     (positions clamped to 0..1; zero-length / backwards segments skipped).
   * A survey (valid, finished onboard instance) is timed only at the stops of
     its OWN trip: last trackpoint within {trackpoint_buffer_m} m of each stop.
   * It observes segment O->D when O and D are both on its trip, O first, its
     own along-trip distance O->D matches the segment length within
     max(50 m, 20 %), and it reached D after O.
   * Per vehicle type: only surveys whose own vehicle type equals the
     segment's count — from any route, so all trips of that vehicle type add
     to the sample. Pooled mode: all surveys count for every vehicle type.
   * Intervals are matched on LOCAL departure time from O in {local_timezone_literal}:
     [start, end), wrapping past midnight when end <= start, and on the
     weekday flags when transit.intervals has mon..sun columns.
   PHASE 2: tiers 2-6 estimate segment/interval rows without observations.

   Distances in metres in the local UTM zone ({metric_srid}).
==============================================================================*/

CREATE INDEX IF NOT EXISTS trackpoints_instance_idx ON raw.trackpoints (onboard_instance_id);
CREATE INDEX IF NOT EXISTS trackpoints_m{metric_srid}_gix ON raw.trackpoints USING GIST (ST_Transform(geom, {metric_srid}));
CREATE INDEX IF NOT EXISTS stops_m{metric_srid}_gix ON transit.stops USING GIST (ST_Transform(geom, {metric_srid}));

-- ----------------------------------------------------------------------------
-- QA + planner aid: when each valid, finished survey passed each stop of its
-- own trip (last trackpoint within {trackpoint_buffer_m} m). A real table, so
-- Postgres has row counts for it (CTE estimates of 1 row made od_stats pick
-- nested loops that grow quadratically).
-- ----------------------------------------------------------------------------
DROP MATERIALIZED VIEW IF EXISTS transit.od_stats CASCADE;
DROP MATERIALIZED VIEW IF EXISTS transit._survey_stop_times CASCADE;
CREATE MATERIALIZED VIEW transit._survey_stop_times AS
WITH
    valid_oi AS (
    SELECT oi.id::text AS instance_id,
           t.gid       AS t_id,
           COALESCE(vi.name, vt.name)::text AS inst_vehicle
    FROM raw.onboard_instances oi
    JOIN transit.trips t ON t.observer_id::text = oi.trip_id::text
    {inst_vehicle_join}
    LEFT JOIN transit.agencies ta ON ta.gid = t.agency_id
    LEFT JOIN transit.vehicles vt ON vt.gid = ta.vehicle_id
    WHERE lower(oi.valid::text) IN ('true', 't', '1', 'yes')
      AND lower(oi.status::text) = 'finished'
),
inst_stops AS (
    SELECT v.instance_id, v.t_id, v.inst_vehicle, ts.stop_id, ts.stop_sequence, ts.distance
    FROM valid_oi v
    JOIN transit.trip_stops_sequence ts ON ts.t_id = v.t_id
),
-- Trackpoint ↔ stop matches, found once for all surveys (cost grows with
-- the number of matches, not with surveys × stops); MATERIALIZED keeps the
-- planner from turning it into a per-survey nested loop.
tp_near AS MATERIALIZED (
    SELECT tp.onboard_instance_id::text AS instance_id,
           s.gid::text                  AS stop_id,
           MAX({tp_time_expr})          AS t
    FROM raw.trackpoints tp
    JOIN transit.stops s
      ON ST_DWithin(ST_Transform(tp.geom, {metric_srid}), ST_Transform(s.geom, {metric_srid}),
                    {trackpoint_buffer_m})
    WHERE s.geom IS NOT NULL
      AND tp.onboard_instance_id::text IN (SELECT instance_id FROM valid_oi)
    GROUP BY 1, 2
)
SELECT i.instance_id, i.t_id, i.inst_vehicle, i.stop_id, i.stop_sequence, i.distance, n.t
FROM inst_stops i
JOIN tp_near n ON n.instance_id = i.instance_id AND n.stop_id = i.stop_id;

CREATE INDEX IF NOT EXISTS _survey_stop_times_idx ON transit._survey_stop_times (instance_id, stop_id);
ANALYZE transit._survey_stop_times;

CREATE MATERIALIZED VIEW transit.od_stats AS (
    WITH RECURSIVE
    -- ========================================================================
    -- PHASE 1: segments and observed (Tier-1) durations
    -- ========================================================================
    trips_m AS (
        SELECT gid, ST_Transform(geom, {metric_srid}) AS gm
        FROM transit.trips_view
        WHERE geom IS NOT NULL
    ),
    tss_pairs AS (
        SELECT ts.t_id,
               ts.stop_id AS o_id,
               LEAD(ts.stop_id) OVER w AS d_id,
               ts.vehicle_name,
               LEAST(GREATEST(ts.distance_frac, 0.0), 1.0) AS o_frac,
               LEAST(GREATEST(LEAD(ts.distance_frac) OVER w, 0.0), 1.0) AS d_frac,
               LEAD(ts.distance) OVER w - ts.distance AS dist
        FROM transit.trip_stops_sequence ts
        WINDOW w AS (PARTITION BY ts.t_id ORDER BY ts.stop_sequence)
    ),
    od_segments AS (
        SELECT o_id, d_id, vehicle_name, AVG(dist) AS dist, geom, COUNT(*) AS n_trips
        FROM (
            SELECT p.o_id, p.d_id, p.vehicle_name, p.dist,
                   ST_Transform(ST_LineSubstring(t.gm, p.o_frac, p.d_frac), 4326) AS geom
            FROM tss_pairs p
            JOIN trips_m t ON t.gid = p.t_id
            WHERE p.d_id IS NOT NULL AND p.o_frac < 1 AND p.d_frac > p.o_frac AND p.dist > 0
        ) x
        GROUP BY o_id, d_id, vehicle_name, geom
    ),
    seg_keys AS (
        SELECT {seg_key_cols}, AVG(dist) AS dist
        FROM (SELECT o_id, d_id, vehicle_name, AVG(dist) AS dist FROM od_segments
              GROUP BY o_id, d_id, vehicle_name) k
        GROUP BY {seg_key_cols}
    ),
    od_raw AS (
        SELECT a.instance_id,
               a.stop_id AS o_id,
               b.stop_id AS d_id,
               {obs_vehicle_expr} AS vehicle_name,
               a.t AS o_time,
               EXTRACT(EPOCH FROM (b.t - a.t))::double precision AS time_diff
        FROM transit._survey_stop_times a
        JOIN seg_keys sk ON sk.o_id = a.stop_id {obs_vehicle_join}
        JOIN transit._survey_stop_times b
          ON b.instance_id = a.instance_id
         AND b.stop_id = sk.d_id
         AND b.stop_sequence > a.stop_sequence
        WHERE b.t > a.t
          AND ABS((b.distance - a.distance) - sk.dist) <= GREATEST(50.0, 0.2 * sk.dist)
    ),
    od_local AS (
        SELECT o.*, (o.o_time AT TIME ZONE {local_timezone_literal}) AS o_local
        FROM od_raw o
    ),
    od_observations AS (
        SELECT o.o_id, o.d_id, o.vehicle_name,
               o.o_id AS from_id, o.d_id AS to_id,
               o.time_diff,
               i.gid AS interval_id, i.name AS interval_name, i.start_time AS interval_start
        FROM od_local o
        JOIN transit.intervals i
          ON i.active
         AND CASE WHEN i.end_time > i.start_time
                  THEN o.o_local::time >= i.start_time AND o.o_local::time < i.end_time
                  ELSE o.o_local::time >= i.start_time OR o.o_local::time < i.end_time
             END
         {interval_day_filter}
    ),
    -- Tier 1 — CALCULATED: one average per (segment, interval, vehicle type);
    -- vehicle_name is '_pooled_' in pooled mode.
    tier1_calculated AS (
        SELECT
            obs.o_id,
            obs.d_id,
            obs.interval_id,
            min(obs.interval_name) as interval_name,
            obs.vehicle_name,
            min(obs.from_id) as from_id,
            min(obs.to_id) as to_id,
            min(obs.interval_start) as interval_start,
            avg(obs.time_diff)::int as duration,
            count(*) as n_samples,
            'calculated'::text as calc_method
        FROM od_observations obs
        GROUP BY obs.o_id, obs.d_id, obs.interval_id, obs.vehicle_name
    ),
    -- ========================================================================
    -- PHASE 2: Build the full candidate set (od_segments × intervals) and layer
    -- on tiered estimations. All estimation tiers (2-6) draw from
    -- tier1_calculated ONLY (no cascade), so behavior does not depend on CTE
    -- evaluation order.
    -- ========================================================================
    intervals_active AS (
        SELECT gid AS interval_id,
               name AS interval_name,
               to_char(start_time, 'HH24:MI:SS') AS interval_start
        FROM transit.intervals WHERE active = true
    ),
    -- Every candidate OD row: one per (segment × interval).
    candidates AS (
        SELECT seg.o_id, seg.d_id, seg.vehicle_name, seg.dist, seg.geom,
               iv.interval_id, iv.interval_name, iv.interval_start
        FROM od_segments seg CROSS JOIN intervals_active iv
    ),
    -- Tier 1 speed per (o_id, d_id, vehicle_name, interval_id). Used by tiers 2-6.
    -- In pool mode, tier1_calculated.vehicle_name is '_pooled_' -sentinel is dropped
    -- from the join condition, so one pooled row matches every vehicle's segment.
    --
    -- NOTE: `od_segments` may contain multiple rows for the same (o_id,d_id,vehicle_name)
    -- if different trips produced slightly-different geometric substrings of that
    -- segment (same is true in the Python side). Since the per-segment `dist` is
    -- already averaged inside `od_segments`, the distinct geom rows carry the same
    -- dist value. We pre-aggregate to one row per key here so downstream joins on
    -- `base` don't multiply candidate rows.
    od_segments_by_key AS (
        SELECT o_id, d_id, vehicle_name, AVG(dist) AS dist
        FROM od_segments
        GROUP BY o_id, d_id, vehicle_name
    ),
    tier1_with_speed AS (
        SELECT t1.o_id, t1.d_id, t1.interval_id,
               t1.vehicle_name AS t1_vehicle_name,
               s.vehicle_name  AS vehicle_name,
               s.dist          AS seg_dist,
               t1.duration, t1.n_samples,
               (s.dist::float / NULLIF(t1.duration, 0))::float AS speed_mps
        FROM tier1_calculated t1
        JOIN od_segments_by_key s
          ON t1.o_id = s.o_id AND t1.d_id = s.d_id
         {vehicle_join_condition_t1_s}
    ),
    -- Apply Tier 1 to candidates; null duration/calc_method for rows without a match.
    base AS (
        SELECT c.o_id, c.d_id, c.vehicle_name, c.dist, c.geom,
               c.interval_id, c.interval_name, c.interval_start,
               t1.from_id, t1.to_id,
               t1.duration AS t1_duration,
               t1.n_samples AS t1_n_samples,
               t1.calc_method AS t1_calc_method,
               t1w.speed_mps AS t1_speed_mps
        FROM candidates c
        LEFT JOIN tier1_calculated t1
          ON c.o_id = t1.o_id AND c.d_id = t1.d_id AND c.interval_id = t1.interval_id
          {vehicle_join_condition_c_t1}
        LEFT JOIN tier1_with_speed t1w
          ON c.o_id = t1w.o_id AND c.d_id = t1w.d_id AND c.interval_id = t1w.interval_id
          AND c.vehicle_name = t1w.vehicle_name
    ),
    -- ---- Trip-sequence context for Tier 2 ----
    -- Each (o_id, d_id, vehicle_name) segment may belong to multiple trips.
    -- To mirror Python _fill_tier2_trip_neighbors — which walks each trip
    -- independently and uses setdefault() (first-writer-wins across trips) —
    -- we must expose a candidate row on EVERY trip that contains its segment,
    -- not a single representative trip. A previous version used a
    -- seg_trip_one CTE picking the lowest t_id; that missed cases where a
    -- candidate's segment and its tier-1 neighbor are on the same trip but
    -- the neighbor's "representative" trip was a different one.
    tss_segments AS (
        SELECT t_id,
               stop_id::text AS o_id,
               LEAD(stop_id, 1) OVER (PARTITION BY t_id ORDER BY stop_sequence)::text AS d_id,
               vehicle_name,
               stop_sequence
        FROM transit.trip_stops_sequence
    ),
    -- Expand base: one row per (candidate × trip containing its segment).
    -- For rows whose segment appears on no trip (unlikely, but possible),
    -- the LEFT JOIN keeps them with NULL t_id so the tier-3/4/5/6 fallbacks
    -- can still fire downstream.
    with_trip_ctx_all AS (
        SELECT b.*, st.t_id, st.stop_sequence
        FROM base b
        LEFT JOIN tss_segments st
          ON b.o_id = st.o_id AND b.d_id = st.d_id AND b.vehicle_name = st.vehicle_name
         AND st.d_id IS NOT NULL
    ),
    -- ---- Tier 2: running-fill across same trip + interval + vehicle ----
    -- Use the array_agg(FILTER)[idx] trick as a PG 12-compatible substitute for
    -- LAST_VALUE / FIRST_VALUE ... IGNORE NULLS (which is PG 16+).
    --
    -- prev_speed: the last non-null tier-1 speed at or before the current row,
    --             within the same (t_id, interval_id, vehicle_name) partition.
    -- next_speed: the first non-null tier-1 speed at or after the current row.
    -- prev_seq/next_seq: the stop_sequence of those neighbors, used for the
    --                   inverse-distance weighting.
    with_neighbors AS (
        SELECT w.*,
            MAX(stop_sequence) FILTER (WHERE t1_speed_mps IS NOT NULL)
              OVER (PARTITION BY t_id, interval_id, vehicle_name
                    ORDER BY stop_sequence
                    ROWS BETWEEN UNBOUNDED PRECEDING AND CURRENT ROW) AS prev_seq,
            (array_agg(t1_speed_mps) FILTER (WHERE t1_speed_mps IS NOT NULL)
              OVER (PARTITION BY t_id, interval_id, vehicle_name
                    ORDER BY stop_sequence
                    ROWS BETWEEN UNBOUNDED PRECEDING AND CURRENT ROW))[
                array_length(
                    array_agg(t1_speed_mps) FILTER (WHERE t1_speed_mps IS NOT NULL)
                      OVER (PARTITION BY t_id, interval_id, vehicle_name
                            ORDER BY stop_sequence
                            ROWS BETWEEN UNBOUNDED PRECEDING AND CURRENT ROW), 1)
              ] AS prev_speed,
            MIN(stop_sequence) FILTER (WHERE t1_speed_mps IS NOT NULL)
              OVER (PARTITION BY t_id, interval_id, vehicle_name
                    ORDER BY stop_sequence
                    ROWS BETWEEN CURRENT ROW AND UNBOUNDED FOLLOWING) AS next_seq,
            (array_agg(t1_speed_mps) FILTER (WHERE t1_speed_mps IS NOT NULL)
              OVER (PARTITION BY t_id, interval_id, vehicle_name
                    ORDER BY stop_sequence
                    ROWS BETWEEN CURRENT ROW AND UNBOUNDED FOLLOWING))[1] AS next_speed
        FROM with_trip_ctx_all w
    ),
    -- Per-trip tier-2 candidate: inverse-sequence-distance-weighted avg of
    -- neighbor speeds (or single-sided where only one side has a match).
    t2_per_trip AS (
        SELECT o_id, d_id, vehicle_name, interval_id, t_id,
               CASE
                   WHEN prev_seq IS NOT NULL AND next_seq IS NOT NULL THEN
                       ((1.0/(stop_sequence - prev_seq)) * prev_speed
                      + (1.0/(next_seq - stop_sequence)) * next_speed)
                     / ((1.0/(stop_sequence - prev_seq))
                      + (1.0/(next_seq - stop_sequence)))
                   WHEN prev_seq IS NOT NULL THEN prev_speed
                   WHEN next_seq IS NOT NULL THEN next_speed
                   ELSE NULL
               END AS t2_speed
        FROM with_neighbors
        WHERE t1_duration IS NULL           -- only fill rows actually missing tier 1
          AND t_id IS NOT NULL              -- only rows that landed on a trip
    ),
    -- Collapse to one tier-2 speed per (o,d,veh,iv). Python uses setdefault()
    -- → first-writer-wins; here that's DISTINCT ON ordered by t_id ASC, which
    -- is deterministic and consistent with the lowest-trip-id winning.
    t2_speed AS (
        SELECT DISTINCT ON (o_id, d_id, vehicle_name, interval_id)
               o_id, d_id, vehicle_name, interval_id, t2_speed
        FROM t2_per_trip
        WHERE t2_speed IS NOT NULL
        ORDER BY o_id, d_id, vehicle_name, interval_id, t_id
    ),
    -- ---- Tier 3: same segment (o,d[,vehicle]), averaged across other intervals ----
    -- The grouping keys depend on distinguish_speeds_by_vehicle. The
    -- {tier3_group_keys} placeholder expands to "o_id, d_id, vehicle_name"
    -- in distinguish mode, or "o_id, d_id" in pool mode. The corresponding
    -- join condition {tier3_join_condition_b_t3} matches.
    tier3_speed AS (
        SELECT {tier3_group_keys},
               AVG(speed_mps) AS t3_speed
        FROM tier1_with_speed
        GROUP BY {tier3_group_keys}
    ),
    -- ---- Tier 4: same trip + vehicle + interval avg speed ----
    -- Python walks each trip this segment belongs to (seg_to_trips), fetches
    -- the per-(trip, vehicle, interval) avg speed for each, and averages
    -- those. We mirror by (a) exploding each tier-1 segment across all trips
    -- it appears on, (b) computing per-(trip, vehicle, interval) avg,
    -- (c) re-aggregating back per-(segment, interval) by averaging across
    -- the trips this segment belongs to.
    t1_trip_link AS (
        SELECT t1w.o_id, t1w.d_id, t1w.vehicle_name, t1w.interval_id,
               t1w.speed_mps, st.t_id
        FROM tier1_with_speed t1w
        JOIN tss_segments st
          ON t1w.o_id = st.o_id AND t1w.d_id = st.d_id AND t1w.vehicle_name = st.vehicle_name
        WHERE st.d_id IS NOT NULL
    ),
    tier4_trip_speed AS (
        -- per-(trip, vehicle, interval) average speed
        SELECT t_id, vehicle_name, interval_id, AVG(speed_mps) AS trip_speed
        FROM t1_trip_link
        GROUP BY t_id, vehicle_name, interval_id
    ),
    seg_all_trips AS (
        -- each segment → list of trips it appears on
        SELECT DISTINCT o_id, d_id, vehicle_name, t_id
        FROM tss_segments
        WHERE d_id IS NOT NULL
    ),
    tier4_speed AS (
        -- average the per-trip speeds across all trips this segment belongs to
        SELECT sat.o_id, sat.d_id, sat.vehicle_name, tts.interval_id,
               AVG(tts.trip_speed) AS t4_speed
        FROM seg_all_trips sat
        JOIN tier4_trip_speed tts
          ON sat.t_id = tts.t_id AND sat.vehicle_name = tts.vehicle_name
        GROUP BY sat.o_id, sat.d_id, sat.vehicle_name, tts.interval_id
    ),
    -- ---- Tier 5: same vehicle + interval citywide ----
    tier5_speed AS (
        SELECT vehicle_name, interval_id, AVG(speed_mps) AS t5_speed
        FROM tier1_with_speed
        GROUP BY vehicle_name, interval_id
    ),
    -- ---- Tier 6: per-interval global, with overall-global fallback ----
    tier6_per_interval AS (
        SELECT interval_id, AVG(speed_mps) AS t6_speed_iv
        FROM tier1_with_speed GROUP BY interval_id
    ),
    tier6_global AS (
        SELECT AVG(speed_mps) AS t6_speed_all FROM tier1_with_speed
    ),
    -- Gather candidate speeds from every tier (each is nullable).
    -- We read from `base` (1 row per candidate) and left-join each tier's
    -- per-key speed. Previously assembled read from `with_neighbors`, but
    -- that CTE is now trip-exploded (see with_trip_ctx_all comments).
    assembled AS (
        SELECT
            b.o_id, b.d_id, b.vehicle_name,
            b.interval_id, b.interval_name, b.interval_start,
            b.dist, b.geom, b.from_id, b.to_id,
            b.t1_duration, b.t1_n_samples, b.t1_calc_method,
            t2.t2_speed,
            t3.t3_speed, t4.t4_speed, t5.t5_speed, t6iv.t6_speed_iv,
            (SELECT t6_speed_all FROM tier6_global) AS t6_speed_all
        FROM base b
        LEFT JOIN t2_speed t2
          ON b.o_id = t2.o_id AND b.d_id = t2.d_id
         AND b.vehicle_name = t2.vehicle_name AND b.interval_id = t2.interval_id
        LEFT JOIN tier3_speed t3
          ON {tier3_join_condition_b_t3}
        LEFT JOIN tier4_speed t4
          ON b.o_id = t4.o_id AND b.d_id = t4.d_id
         AND b.vehicle_name = t4.vehicle_name AND b.interval_id = t4.interval_id
        LEFT JOIN tier5_speed t5
          ON b.vehicle_name = t5.vehicle_name AND b.interval_id = t5.interval_id
        LEFT JOIN tier6_per_interval t6iv
          ON b.interval_id = t6iv.interval_id
    ),
    -- Final: pick the duration and calc_method by tier priority.
    final AS (
        SELECT a.*,
            CASE
                WHEN a.t1_duration IS NOT NULL THEN a.t1_duration
                WHEN a.t2_speed IS NOT NULL AND a.t2_speed > 0 THEN (a.dist / a.t2_speed)::int
                WHEN a.t3_speed IS NOT NULL AND a.t3_speed > 0 THEN (a.dist / a.t3_speed)::int
                WHEN a.t4_speed IS NOT NULL AND a.t4_speed > 0 THEN (a.dist / a.t4_speed)::int
                WHEN a.t5_speed IS NOT NULL AND a.t5_speed > 0 THEN (a.dist / a.t5_speed)::int
                WHEN a.t6_speed_iv IS NOT NULL AND a.t6_speed_iv > 0 THEN (a.dist / a.t6_speed_iv)::int
                WHEN a.t6_speed_all IS NOT NULL AND a.t6_speed_all > 0 THEN (a.dist / a.t6_speed_all)::int
                ELSE NULL
            END AS duration_final,
            CASE
                WHEN a.t1_duration IS NOT NULL THEN a.t1_calc_method
                WHEN a.t2_speed IS NOT NULL AND a.t2_speed > 0 THEN 'interpolated_segment_neighbors'
                WHEN a.t3_speed IS NOT NULL AND a.t3_speed > 0 THEN 'interpolated_same_segment_other_interval'
                WHEN a.t4_speed IS NOT NULL AND a.t4_speed > 0 THEN 'estimated_route_avg'
                WHEN a.t5_speed IS NOT NULL AND a.t5_speed > 0 THEN 'estimated_vehicle_avg'
                WHEN a.t6_speed_iv IS NOT NULL AND a.t6_speed_iv > 0 THEN 'estimated_citywide'
                WHEN a.t6_speed_all IS NOT NULL AND a.t6_speed_all > 0 THEN 'estimated_citywide'
                ELSE NULL
            END AS calc_method_final
        FROM assembled a
    )
    SELECT
        row_number() over () as gid,
        f.o_id, f.d_id,
        f.interval_id, f.interval_name, f.interval_start,
        f.vehicle_name,
        f.dist,
        f.duration_final as duration,
        (f.dist / NULLIF(f.duration_final, 0)) * 3.6 as speed,
        f.calc_method_final as calc_method,
        COALESCE(f.t1_n_samples, 0) as n_samples,
        f.geom::geometry(LINESTRING, 4326)
    FROM final f
    WHERE f.duration_final IS NOT NULL
); -- semicolon required by run_ddl_sql in script4plugin.py
