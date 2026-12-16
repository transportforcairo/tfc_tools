/*==============================================================================
   Helper functions for the SDI derived views (stops, trip_stops_sequence).
   Mirrors tfc_tools_common/sdi_derived.py: bearing_at(), angle_diff(), norm_deg().
   CREATE OR REPLACE keeps the views that depend on them.
==============================================================================*/

CREATE EXTENSION IF NOT EXISTS postgis;

-- Bearing in 0..360 clockwise from (grid) north.
CREATE OR REPLACE FUNCTION transit._tfc_norm_deg(x double precision)
RETURNS double precision LANGUAGE sql IMMUTABLE PARALLEL SAFE AS $$
  SELECT x - 360.0 * floor(x / 360.0)
$$;

-- Absolute difference between two bearings, 0..180 (NULL if either is NULL).
CREATE OR REPLACE FUNCTION transit._tfc_angle_diff(a double precision, b double precision)
RETURNS double precision LANGUAGE sql IMMUTABLE PARALLEL SAFE AS $$
  SELECT abs((a - b) - 360.0 * floor(((a - b) + 180.0) / 360.0))
$$;

-- Direction of travel of a (metric) line at s_m metres along it, measured
-- from s_m - half_m to s_m + half_m, clamped to the line.
CREATE OR REPLACE FUNCTION transit._tfc_bearing_at(line geometry, s_m double precision,
                                                    half_m double precision DEFAULT 10.0)
RETURNS double precision LANGUAGE sql IMMUTABLE PARALLEL SAFE AS $$
  SELECT CASE WHEN ST_Length(line) > 0 THEN
    transit._tfc_norm_deg(degrees(ST_Azimuth(
      ST_LineInterpolatePoint(line, GREATEST(LEAST(s_m - half_m, ST_Length(line)), 0.0) / ST_Length(line)),
      ST_LineInterpolatePoint(line, GREATEST(LEAST(s_m + half_m, ST_Length(line)), 0.0) / ST_Length(line))
    )))
  END
$$;

-- Build bookkeeping: what the derived views were last built with.
CREATE TABLE IF NOT EXISTS transit._derived_build_info (
  key        text PRIMARY KEY,
  value      text,
  updated_at timestamptz DEFAULT now()
);
