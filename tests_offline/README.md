# Offline tests (no QGIS needed)

```
python -m pytest tests_offline
```

`test_sdi_derived.py` checks the derived-layer rules in
`tfc_tools_common/sdi_derived.py` on small synthetic streets with known answers
(`synthetic_sdi.py`): stops per side of a dual carriageway when routes label
their directions differently, spacing from the last kept stop, per-vehicle
pooling of OD times, local time zone, intervals that wrap past midnight and
weekday flags.

The PostGIS SQL in `rl2sdi/` follows the same rules. To check that the two
implementations agree on real data, build the same survey with
"Refresh SDI derived layers" in PostGIS mode and in GeoPackage mode and compare
the stops with `validation/compare_stops.py --parity`, then
trip_stops_sequence and od_stats row by row.
