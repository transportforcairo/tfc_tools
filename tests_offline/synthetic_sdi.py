# -*- coding: utf-8 -*-
"""Small synthetic SDI datasets with known answers, for the derived-layer tests.

A straight dual carriageway runs east-west through Cairo's UTM zone (EPSG:32636).
Eastbound traffic uses the lane at y = +7 m, westbound y = -7 m. Routes, trips,
survey stops and trackpoints are generated on it; the tables have the same
columns as a TfC SDI GeoPackage (transit_trips, raw_stops, raw_trackpoints, …).
"""

from __future__ import annotations

from datetime import datetime, timedelta, timezone

import pandas as pd
import geopandas as gpd
from shapely.geometry import LineString, Point

EPSG = 32636
X0, Y0 = 330000.0, 3320000.0
LENGTH = 2000.0
LANE = 7.0


def _line(eastbound: bool) -> LineString:
    y = Y0 + (LANE if eastbound else -LANE)
    a, b = (X0, y), (X0 + LENGTH, y)
    return LineString([a, b] if eastbound else [b, a])


def make_dataset(trips_spec, stops_x=(500.0, 1500.0), surveys_per_trip=2,
                 start_utc=datetime(2026, 3, 2, 5, 0, tzinfo=timezone.utc),  # Monday 07:00 Cairo
                 speed_mps=10.0, dwell_s=20.0, intervals=None):
    """trips_spec: list of dicts with keys route, direction_id, eastbound, agency, vehicle,
    and optionally survey_agency (the vehicle type the surveyor recorded) and
    start_offsets (minutes after start_utc, one per survey)."""
    vehicles = sorted({t["vehicle"] for t in trips_spec} | {t.get("survey_vehicle", t["vehicle"]) for t in trips_spec})
    veh = pd.DataFrame({"gid": range(1, len(vehicles) + 1), "name": vehicles, "passenger_capacity": None})
    vid = dict(zip(veh.name, veh.gid))
    agencies = sorted({(t["agency"], t["vehicle"]) for t in trips_spec}
                      | {(t.get("survey_agency", t["agency"]), t.get("survey_vehicle", t["vehicle"])) for t in trips_spec})
    ag = pd.DataFrame({"gid": range(1, len(agencies) + 1),
                       "agency_id": [a for a, _ in agencies], "agency_name": [a for a, _ in agencies],
                       "agency_timezone": None, "common_name": [a for a, _ in agencies],
                       "vehicle_id": [vid[v] for _, v in agencies]})
    agid = dict(zip(ag.agency_id, ag.gid))

    trips, oi, rs, tp = [], [], [], []
    for k, t in enumerate(trips_spec, start=1):
        line = _line(t["eastbound"])
        trips.append({"gid": k, "observer_id": f"T{k}", "observer_route_id": t["route"],
                      "direction_id": t["direction_id"], "agency_id": agid[t["agency"]],
                      "o_id": 1, "d_id": 2, "fare": 1.0, "agency_serial": t["route"],
                      "route_type": 3, "service_id": "Ground_Daily", "geometry": line})
        offsets = t.get("start_offsets", [0, 30][:surveys_per_trip])
        for s, off in enumerate(offsets):
            iid = f"I{k}_{s}"
            oi.append({"id": iid, "trip_id": f"T{k}", "status": "finished", "valid": "True",
                       "agency": t.get("survey_agency", t["agency"])})
            # stops along this trip, in travel order
            xs = sorted(stops_x, reverse=not t["eastbound"])
            clock = start_utc + timedelta(minutes=off)
            # distance along the line to each stop
            stop_pos = [(x - 0.0) if t["eastbound"] else (LENGTH - x) for x in xs]
            for d in range(0, int(LENGTH) + 1, 10):
                p = line.interpolate(d)
                tp.append({"timestamp": clock.isoformat().replace("+00:00", "Z"), "onboard_instance_id": iid,
                           "onboard_instance_status": "finished", "onboard_instance_valid": "True",
                           "geometry": Point(p.x, p.y + (1.0 if s % 2 else -1.0))})
                if any(abs(d - sp) < 1e-6 for sp in stop_pos):
                    # dwell: a few trackpoints at the stop, and a recorded raw stop
                    for _ in range(int(dwell_s // 5)):
                        clock += timedelta(seconds=5)
                        tp.append({"timestamp": clock.isoformat().replace("+00:00", "Z"), "onboard_instance_id": iid,
                                   "onboard_instance_status": "finished", "onboard_instance_valid": "True",
                                   "geometry": Point(p.x, p.y)})
                    rs.append({"gid": len(rs) + 1, "raw_name": f"Stop {int(p.x - X0)}",
                               "onboard_instance_observer_id": iid,
                               "geometry": Point(p.x + (2.0 if s % 2 else -2.0), p.y + (1.5 if s % 2 else -1.5))})
                clock += timedelta(seconds=10.0 / speed_mps)
    if intervals is None:
        intervals = pd.DataFrame([
            {"gid": 1, "start_time": "06:00:00", "end_time": "10:00:00", "name": "morning", "active": 1},
            {"gid": 2, "start_time": "10:00:00", "end_time": "16:00:00", "name": "midday", "active": 1},
            {"gid": 3, "start_time": "22:00:00", "end_time": "02:00:00", "name": "night", "active": 1},
        ])
    to4326 = lambda rows: gpd.GeoDataFrame(rows, geometry="geometry", crs=EPSG).to_crs(4326)
    trips = to4326(trips)
    tv = trips.copy()
    tv["vehicle_name"] = [t["vehicle"] for t in trips_spec]
    tv = tv.rename(columns={"observer_route_id": "route_id"})
    return dict(trips=trips, trips_view=tv, agencies=ag, vehicles=veh, intervals=intervals,
                raw_stops=to4326(rs), onboard=pd.DataFrame(oi), trackpoints=to4326(tp))


def dual_carriageway_swapped_labels():
    """Route A: direction 0 = eastbound. Route B: direction 0 = WESTBOUND.
    Same stops at x = 500 and 1500 m on both sides of the road."""
    return make_dataset([
        dict(route="A", direction_id=0, eastbound=True, agency="Bus Co", vehicle="Bus"),
        dict(route="A", direction_id=1, eastbound=False, agency="Bus Co", vehicle="Bus"),
        dict(route="B", direction_id=0, eastbound=False, agency="Micro Co", vehicle="Microbus"),
        dict(route="B", direction_id=1, eastbound=True, agency="Micro Co", vehicle="Microbus"),
    ])
