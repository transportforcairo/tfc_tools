/*==============================================================================
   Load the auto stops into transit.stops, keeping every row that is not
   stop_source = 'auto' (hand-added / curated stops survive every rebuild).
   Run by tfc_tools_common/sdi_derived_sql.py only when transit.stops has a
   stop_source column; a table without one is never touched.
==============================================================================*/

DELETE FROM transit.stops WHERE stop_source = 'auto';

-- Number the auto stops from just after the highest kept stop, so their ids
-- stay the same from one refresh to the next while the survey doesn't change
-- (same numbering as the GeoPackage tools). No-op if gid is not a serial.
SELECT setval(pg_get_serial_sequence('transit.stops', 'gid'),
              COALESCE((SELECT MAX(gid) FROM transit.stops), 0) + 1, false);

INSERT INTO transit.stops
  (stop_name, stop_desc, location_type, stop_group, stop_type, heading_deg, stop_source, geom)
SELECT
  sa.stop_name,
  sa.stop_name,
  sa.location_type,
  sa.stop_group,
  sa.stop_type,
  sa.heading_deg,
  'auto',
  sa.geom
FROM transit.stops_auto sa
ORDER BY sa.auto_id;
