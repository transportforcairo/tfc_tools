"""tfc_tools.analytics.core.scaling

Shared time-of-day logic. Every analytic that touches intervals uses these
helpers, so the rules live in exactly one place.

This is where `_interval_duration_secs` from revenue_estimator/engine.py moves
to, so Revenue, Flow and all new analytics stop carrying their own copies.

House rule on averaging
-----------------------
TfC reports arithmetic means. Where a mean is taken over intervals of unequal
length, use `duration_weighted_mean` so a 3-hour off-peak interval does not
count the same as a 1-hour peak interval — that is still an arithmetic mean,
just a weighted one.

We deliberately do NOT use harmonic means for speed. Where an end-to-end figure
is wanted, report `total distance / total duration` as a separate, clearly
labelled column (see speed_delay.engine.route_speed_kph). That is not a mean of
anything: it is simply the speed of the route.
"""

from __future__ import annotations

import datetime as _dt
from typing import Optional

import numpy as np
import pandas as pd

SECONDS_PER_HOUR = 3600.0


def parse_clock(value) -> Optional[_dt.time]:
    """Coerce a start_time / end_time cell to a datetime.time.

    Handles the three shapes these arrive in: a real time object (PostGIS), a
    "HH:MM:SS" string (GeoPackage), and a pandas Timestamp.
    """
    if value is None or (isinstance(value, float) and np.isnan(value)):
        return None
    if isinstance(value, _dt.time):
        return value
    if isinstance(value, _dt.datetime):
        return value.time()
    if isinstance(value, pd.Timestamp):
        return value.time()
    text = str(value).strip()
    if not text or text.lower() in ("none", "nan", "nat"):
        return None
    # 24-hour forms come from transit_intervals; the 12-hour forms with a
    # meridiem come from the Observer survey tables, which store times as
    # display strings such as "06:30 AM".
    for fmt in ("%H:%M:%S", "%H:%M", "%H:%M:%S.%f",
                "%I:%M %p", "%I:%M:%S %p", "%I %p"):
        try:
            return _dt.datetime.strptime(text.upper(), fmt).time()
        except ValueError:
            continue
    return None


def interval_duration_secs(start, end) -> float:
    """Length of a time-of-day interval, in seconds.

    Intervals that wrap past midnight (e.g. 22:00 to 02:00) are handled by
    adding a day to the end. Returns NaN when either end cannot be parsed, so
    downstream weighting drops the row rather than silently treating it as zero.
    """
    start_t = parse_clock(start)
    end_t = parse_clock(end)
    if start_t is None or end_t is None:
        return float("nan")
    base = _dt.date(2000, 1, 1)
    start_dt = _dt.datetime.combine(base, start_t)
    end_dt = _dt.datetime.combine(base, end_t)
    if end_dt <= start_dt:
        end_dt += _dt.timedelta(days=1)
    return (end_dt - start_dt).total_seconds()


def interval_table(intervals: pd.DataFrame, active_only: bool = True) -> pd.DataFrame:
    """Normalise transit_intervals into the shape the analytics expect.

    Returns columns: interval_id, interval_name, start_time, end_time,
    duration_secs, duration_hours, active.

    Sorted by start time so heatmap columns come out in chronological order
    rather than alphabetical — otherwise "Evening peak" sorts before "Morning
    peak", which reads badly in a report.
    """
    if intervals is None or intervals.empty:
        return pd.DataFrame(columns=[
            "interval_id", "interval_name", "start_time", "end_time",
            "duration_secs", "duration_hours", "active",
        ])

    df = intervals.copy()
    rename = {}
    if "gid" in df.columns:
        rename["gid"] = "interval_id"
    if "name" in df.columns:
        rename["name"] = "interval_name"
    df = df.rename(columns=rename)

    if "active" not in df.columns:
        df["active"] = 1
    df["active"] = pd.to_numeric(df["active"], errors="coerce").fillna(0).astype(int)

    if active_only:
        df = df[df["active"] == 1].copy()

    df["duration_secs"] = [
        interval_duration_secs(s, e)
        for s, e in zip(df.get("start_time"), df.get("end_time"))
    ]
    df["duration_hours"] = df["duration_secs"] / SECONDS_PER_HOUR

    # Sort chronologically by parsed start time.
    df["_sort_key"] = [
        (t.hour * 3600 + t.minute * 60 + t.second) if t is not None else 10 ** 9
        for t in (parse_clock(v) for v in df.get("start_time"))
    ]
    df = df.sort_values("_sort_key").drop(columns="_sort_key")

    keep = [c for c in ["interval_id", "interval_name", "start_time", "end_time",
                        "duration_secs", "duration_hours", "active"]
            if c in df.columns]
    return df[keep].reset_index(drop=True)


def duration_weighted_mean(values: pd.Series, weights: pd.Series) -> float:
    """Arithmetic mean weighted by interval duration.

    Rows where either the value or the weight is missing are dropped, and a
    zero total weight returns NaN rather than raising.
    """
    v = pd.to_numeric(values, errors="coerce")
    w = pd.to_numeric(weights, errors="coerce")
    mask = v.notna() & w.notna() & (w > 0)
    if not mask.any():
        return float("nan")
    return float((v[mask] * w[mask]).sum() / w[mask].sum())


def vehicles_per_hour(headway_secs) -> float:
    """Convert a headway in seconds to vehicle departures per hour.

    Guards against zero and negative headways, which appear in survey data when
    two vehicles are recorded at the same timestamp.
    """
    h = pd.to_numeric(headway_secs, errors="coerce")
    if pd.isna(h) or h <= 0:
        return float("nan")
    return SECONDS_PER_HOUR / float(h)


def coefficient_of_variation(values: pd.Series) -> float:
    """Standard deviation divided by the mean.

    Uses the sample standard deviation (ddof=1) because frequency instances are
    a sample of operations, not the full population. Needs at least two
    observations; returns NaN otherwise so single-survey routes are reported as
    "not enough data" rather than as perfectly regular.
    """
    v = pd.to_numeric(values, errors="coerce").dropna()
    if len(v) < 2:
        return float("nan")
    mean = v.mean()
    if mean == 0:
        return float("nan")
    return float(v.std(ddof=1) / mean)


def interval_display_labels(intervals: pd.DataFrame) -> dict:
    """Map interval name -> "Name (06:30 to 09:30)" for use in filter controls.

    Projects routinely define intervals that share a start and end time but
    apply to different day types — a weekday morning peak and a weekend morning
    can both run 07:00 to 09:30. A filter listing only times cannot tell them
    apart, and a filter listing only names leaves the reader guessing when the
    interval actually is. The label carries both.

    Returns an empty mapping when transit_intervals is unavailable, so callers
    fall back to the bare name.
    """
    table = interval_table(intervals, active_only=False)
    if table.empty or "interval_name" not in table.columns:
        return {}

    labels = {}
    for _, row in table.iterrows():
        name = row.get("interval_name")
        if name is None or str(name).strip() == "":
            continue
        start_t = parse_clock(row.get("start_time"))
        end_t = parse_clock(row.get("end_time"))
        if start_t and end_t:
            labels[str(name)] = (f"{name} ({start_t.strftime('%H:%M')} to "
                                 f"{end_t.strftime('%H:%M')})")
        else:
            labels[str(name)] = str(name)
    return labels


def interval_display_order(intervals: pd.DataFrame) -> list:
    """Display labels in chronological order, for populating a filter."""
    table = interval_table(intervals, active_only=False)
    labels = interval_display_labels(intervals)
    if table.empty:
        return []
    return [labels.get(str(n), str(n)) for n in table["interval_name"]]
