# -*- coding: utf-8 -*-
"""Tests for tfc_tools_common/sdi_derived.py (no QGIS needed).

    python -m pytest tests_offline
(run from the repo root; no QGIS needed)
"""
import importlib.util
import math
import os
import sys

import numpy as np
import pandas as pd
import pytest

HERE = os.path.dirname(__file__)
ROOT = os.path.abspath(os.path.join(HERE, ".."))
sys.path.insert(0, HERE)


def _load(name, rel):
    spec = importlib.util.spec_from_file_location(name, os.path.join(ROOT, rel))
    mod = importlib.util.module_from_spec(spec)
    sys.modules[name] = mod          # dataclasses look the module up by name
    spec.loader.exec_module(mod)
    return mod


D = _load("sdi_derived", "tfc_tools_common/sdi_derived.py")
SP = _load("stop_params", "tfc_tools_common/stop_params.py")
import synthetic_sdi as S  # noqa: E402


def build(ds, tz="Africa/Cairo", **params):
    return D.build_derived_layers(
        trips=ds["trips"], trips_view=ds["trips_view"], agencies=ds["agencies"], vehicles=ds["vehicles"],
        intervals=ds["intervals"], raw_stops=ds["raw_stops"], onboard=ds["onboard"],
        trackpoints=ds["trackpoints"], existing_stops=None, params=SP.StopParams(**params),
        local_timezone=tz)


# ---------------------------------------------------------------- helpers

def test_angle_and_bearing():
    assert D.angle_diff(350, 10) == pytest.approx(20)
    assert D.angle_diff(90, 270) == pytest.approx(180)
    assert math.isnan(D.angle_diff(float("nan"), 3))
    from shapely.geometry import LineString
    east = LineString([(0, 0), (100, 0)])
    north = LineString([(0, 0), (0, 100)])
    assert D.bearing_at(east, 50) == pytest.approx(90)
    assert D.bearing_at(north, 50) == pytest.approx(0)
    assert D.circular_mean([350, 10]) == pytest.approx(0, abs=1e-9) or D.circular_mean([350, 10]) == pytest.approx(360)


def test_utm_zone():
    assert D.utm_epsg(31.24, 30.04) == 32636      # Cairo
    assert D.utm_epsg(35.74, -6.17) == 32736      # Dodoma
    assert D.utm_epsg(10.64, 35.83) == 32632      # Sousse


def test_timezone_resolution():
    assert D.resolve_local_timezone("Africa/Cairo")[0] == "Africa/Cairo"
    assert D.resolve_local_timezone("", "Africa/Tunis")[0] == "Africa/Tunis"
    assert D.resolve_local_timezone("", "", ["Africa/Dar_es_Salaam", None])[1] == "agency_timezone"
    with pytest.raises(ValueError):
        D.resolve_local_timezone("", "", [])
    with pytest.raises(ValueError):
        D.resolve_local_timezone("Africa/Cario")
    with pytest.raises(ValueError):
        D.resolve_local_timezone("", "", ["Africa/Cairo", "Africa/Tunis"])


def test_link_components_respects_heading():
    xy = np.array([[0, 0], [30, 0], [60, 0], [0, 10]])
    lab = D.link_components(xy, [90, 90, 90, 270], radius=40, tol=60)
    assert lab[0] == lab[1] == lab[2]          # chain along the same direction
    assert lab[3] != lab[0]                    # opposite direction never links


# ---------------------------------------------------------------- intervals

def test_intervals_half_open_wrap_and_days():
    iv = D.prepare_intervals(pd.DataFrame([
        {"gid": 1, "start_time": "06:00:00", "end_time": "10:00:00", "name": "am", "active": 1,
         "mon": 1, "tue": 1, "wed": 1, "thu": 1, "fri": 1, "sat": 0, "sun": 0},
        {"gid": 2, "start_time": "10:00:00", "end_time": "16:00:00", "name": "mid", "active": 1,
         "mon": 1, "tue": 1, "wed": 1, "thu": 1, "fri": 1, "sat": 1, "sun": 1},
        {"gid": 3, "start_time": "22:00:00", "end_time": "02:00:00", "name": "night", "active": 1,
         "mon": 0, "tue": 0, "wed": 0, "thu": 0, "fri": 1, "sat": 0, "sun": 0},
        {"gid": 4, "start_time": "07:00:00", "end_time": "09:00:00", "name": "off", "active": 0,
         "mon": 1, "tue": 1, "wed": 1, "thu": 1, "fri": 1, "sat": 1, "sun": 1},
    ]))
    local = pd.Series(pd.to_datetime([
        "2026-03-02 10:00:00",   # Mon 10:00 → mid only (end is exclusive)
        "2026-03-07 08:00:00",   # Sat 08:00 → none (am is weekdays only)
        "2026-03-06 23:30:00",   # Fri 23:30 → night
        "2026-03-07 01:30:00",   # Sat 01:30 → night (belongs to Friday's night)
        "2026-03-08 01:30:00",   # Sun 01:30 → none (Saturday's night is off)
    ]))
    m = D.match_intervals(local, iv)
    got = m.groupby("obs_idx")["interval_id"].apply(sorted).to_dict()
    assert got == {0: [2], 2: [3], 3: [3]}


# ---------------------------------------------------------------- stops

def test_swapped_direction_labels_give_one_stop_per_side():
    """Two routes on a dual carriageway label the directions oppositely.
    There must be one stop per side per location (4), paired across the road,
    and every trip must only call at the stops on its own side."""
    ds = S.dual_carriageway_swapped_labels()
    out = build(ds)
    sa = out["stops_auto"].to_crs(S.EPSG)
    assert len(sa) == 4
    sides = sorted(np.sign(sa.geometry.y - S.Y0).tolist())
    assert sides == [-1, -1, 1, 1]                       # two on each side
    assert sa["stop_group"].notna().all()                 # every stop paired
    assert sa.groupby("stop_group").size().eq(2).all()
    for _, r in sa.iterrows():                            # eastbound side faces east
        assert D.angle_diff(r.heading_deg, 90 if r.geometry.y > S.Y0 else 270) < 1
    tss = out["trip_stops_sequence"]
    stops = out["stops"].to_crs(S.EPSG).set_index("stop_id")
    for t_id, g in tss.groupby("t_id"):
        east = bool(ds["trips"].to_crs(S.EPSG).set_index("gid").geometry[t_id].coords[0][0] < S.X0 + 1)
        ys = stops.loc[g.stop_id].geometry.y
        assert len(g) == 2
        assert ((ys > S.Y0) if east else (ys < S.Y0)).all()


def test_spacing_from_last_kept_stop_and_contiguous_numbering():
    # Stops every 60 m: with a 100 m rule, keep 0, 120, 240, ... (from the last KEPT one)
    ds = S.make_dataset([dict(route="A", direction_id=0, eastbound=True, agency="Bus Co", vehicle="Bus")],
                        stops_x=[100 + 60 * i for i in range(10)], surveys_per_trip=2)
    out = build(ds, dbscan_eps_m=20)
    tss = out["trip_stops_sequence"].sort_values("stop_sequence")
    assert tss["stop_sequence"].tolist() == list(range(1, len(tss) + 1))
    gaps = np.diff(tss["distance"].values)
    assert (gaps >= 100 - 1e-6).all() and (gaps <= 125).all()
    assert len(tss) == 5


def test_rescue_zero_disables_rescue():
    ds = S.make_dataset([dict(route="A", direction_id=0, eastbound=True, agency="Bus Co", vehicle="Bus",
                              start_offsets=[0])])   # one survey → every raw stop is DBSCAN noise
    with pytest.raises(ValueError):
        build(ds, rescue_gap_m=0)                     # no stops at all → nothing to sequence
    out = build(ds, rescue_gap_m=300)
    assert len(out["stops_auto"]) == 2


# ---------------------------------------------------------------- od_stats

def _calc(out):
    od = out["od_stats"]
    return od[od.calc_method == "calculated"]


def test_per_vehicle_pools_trips_of_same_vehicle_only():
    """Two bus routes and one microbus route on the same eastbound stops. In
    per-vehicle mode the bus segment averages both bus routes' surveys (4) and
    never the microbus ones; pooled mode averages all six."""
    spec = [dict(route="A", direction_id=0, eastbound=True, agency="Bus Co", vehicle="Bus"),
            dict(route="B", direction_id=0, eastbound=True, agency="Bus Co", vehicle="Bus"),
            dict(route="M", direction_id=0, eastbound=True, agency="Micro Co", vehicle="Microbus")]
    ds = S.make_dataset(spec)
    per = _calc(build(ds))
    bus = per[per.vehicle_name == "Bus"]
    assert len(bus) and (bus.n_samples == 4).all()
    micro = per[per.vehicle_name == "Microbus"]
    assert len(micro) and (micro.n_samples == 2).all()
    pooled = _calc(build(ds, distinguish_speeds_by_vehicle=False))
    assert (pooled.n_samples == 6).all()


def test_survey_counts_for_its_own_vehicle_type():
    """A survey on route A recorded as a microbus counts for microbus segments,
    not for the bus route it was on."""
    spec = [dict(route="A", direction_id=0, eastbound=True, agency="Bus Co", vehicle="Bus",
                 survey_agency="Micro Co", survey_vehicle="Microbus"),
            dict(route="M", direction_id=0, eastbound=True, agency="Micro Co", vehicle="Microbus")]
    per = _calc(build(S.make_dataset(spec)))
    assert set(per.vehicle_name) == {"Microbus"}
    assert (per.n_samples == 4).all()


def test_local_time_zone_moves_interval():
    # Surveys at 05:00 UTC = 07:00 in Cairo (morning) but 05:00 UTC is before 06:00 (no interval)
    ds = S.dual_carriageway_swapped_labels()
    cairo = _calc(build(ds, tz="Africa/Cairo"))
    assert set(cairo.interval_name) == {"morning"}
    with pytest.raises(ValueError):
        build(ds, tz="UTC")          # 05:xx UTC falls in no interval


def test_opposite_direction_survey_does_not_time_segment():
    """The eastbound segment 500→1500 is only timed by eastbound surveys, even
    though westbound surveys pass both stops (in the other order, other side)."""
    out = build(S.dual_carriageway_swapped_labels())
    calc = _calc(out)
    stops = out["stops"].to_crs(S.EPSG).set_index("stop_id")
    for r in calc.itertuples():
        yo, yd = stops.geometry.y[r.o_id], stops.geometry.y[r.d_id]
        assert np.sign(yo - S.Y0) == np.sign(yd - S.Y0)
        assert r.n_samples == 2
