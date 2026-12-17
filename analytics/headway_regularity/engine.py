"""tfc_tools.analytics.headway_regularity.engine

Headway regularity and reliability.

Answers: how dependable is the service, as distinct from how frequent it is.

Data source
-----------
`raw_frequency_instance_observations` — one row per vehicle observed at the
survey point, with arrival and departure timestamps. Successive departures
within a survey session give real observed headways, so this analytic measures
actual spread rather than inferring it.

This is deliberately NOT built on `raw_frequency_instances.avg_headway_sec`,
which is the session average (observation duration divided by vehicle count).
That figure is an average by construction and carries no spread, so it can
report the level of service but never its regularity.

Departure rather than arrival timestamps
----------------------------------------
Departure headway is what governs the service a passenger receives downstream
of the survey point. The two are materially different here because terminal
dwell is long and variable, so the choice is a real methodological decision
rather than a detail, and it is stated in the report.

Measures
--------
**Coefficient of variation of headway** — standard deviation over mean. The
standard measure of headway adherence, and the one used throughout the bunching
literature.

**Excess waiting time** — the headline passenger-facing measure:

    E[W] = (mean headway / 2) x (1 + CoV^2)

A passenger arriving at random waits half the headway when service is perfectly
even. Irregularity adds to that, because more passengers arrive during the long
gaps than during the short ones. The difference between E[W] and half the mean
headway is the time irregularity costs the passenger, in minutes. It needs no
banding to be interpretable, which is why it leads.

Why the bands are not the TCQSM bands
--------------------------------------
The Transit Capacity and Quality of Service Manual grades headway adherence with
CoV thresholds of roughly 0.21 / 0.30 / 0.39 / 0.52, calibrated for scheduled
fixed-route services running to a timetable. Applied to popular transport those
thresholds have no discriminating power: every route in a typical paratransit
network exceeds the top threshold, so every route earns the same worst grade and
the grading says nothing.

The bands used here are anchored instead on the **Poisson benchmark**. When
vehicles depart independently of one another — each driver leaving when full,
with no coordination — departures follow a Poisson process and the headways are
exponentially distributed, which gives a coefficient of variation of exactly
1.0. That is a meaningful, testable reference point for demand-responsive
operation, and the report states it explicitly so the grading is auditable:

    CoV <= 0.50   coordinated       — markedly more even than random arrivals
    CoV <= 0.75   semi-coordinated  — some regularity beyond random
    CoV <= 1.10   random            — indistinguishable from uncoordinated
                                      departures (the Poisson benchmark)
    CoV <= 1.50   bunched           — more clustered than random
    CoV >  1.50   heavily bunched   — severe clustering, long gaps between bursts

A grade of "random" is not a failure. It is the expected outcome where drivers
depart when full and no despatcher coordinates them, and it is the baseline any
service reform would have to improve on.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Optional

import numpy as np
import pandas as pd

from ..core.labels import resolve_label_field
from ..core.result import AnalysisResult, QualityFlags
from ..core.scaling import (SECONDS_PER_HOUR, interval_table,
                            parse_clock)
from ..export import brand
from ..export.charts import BarChart, BoxPlot, Matrix, box_stats
from ..export.maps import map_from_gdf


# Paratransit-calibrated bands, anchored on the Poisson benchmark of CoV = 1.0.
REGULARITY_BANDS = [
    (0.50, "coordinated"),
    (0.75, "semi-coordinated"),
    (1.10, "random"),
    (1.50, "bunched"),
    (float("inf"), "heavily bunched"),
]

POISSON_BENCHMARK = 1.0

# Label for the rows that pool every survey rather than describing one interval.
# "All surveys" read as though it might be a filter option alongside the
# intervals; it is a different level of aggregation, so it is named as one.
WHOLE_PERIOD_LABEL = "Whole survey period"

# Grade colours come from the shared performance scale in brand.py, the same
# five steps the speed analysis uses. Green is the good end (coordinated
# departures) and red the bad end (heavily bunched), matching green for fast and
# red for slow on the speed map, so a reader who has learned the colours on one
# figure reads the next without consulting its legend.
#
# PERFORMANCE_RAMP runs worst to best, so it is reversed here: the grades are
# listed best to worst.
GRADE_ORDER = ["coordinated", "semi-coordinated", "random", "bunched",
               "heavily bunched", "not enough data"]

GRADE_COLOURS = dict(
    zip(GRADE_ORDER[:5], list(reversed(brand.PERFORMANCE_RAMP)))
)
GRADE_COLOURS["not enough data"] = brand.NO_DATA_COLOUR


def grade_cov(cov: float) -> str:
    """Map a coefficient of variation to its regularity band."""
    if cov is None or cov != cov:
        return "not enough data"
    for threshold, label in REGULARITY_BANDS:
        if cov <= threshold:
            return label
    return "heavily bunched"


def excess_wait_minutes(mean_headway_secs: float, cov: float):
    """Expected passenger waiting time, and the part of it caused by spread.

    Returns (expected_wait_min, even_headway_wait_min, excess_min).

    Under perfectly even headways a randomly-arriving passenger waits half the
    headway. Irregularity increases the expectation to (h/2)(1 + CoV^2), because
    more passengers accumulate during long gaps than during short ones. The
    excess is what irregularity costs, in minutes.
    """
    if (mean_headway_secs is None or mean_headway_secs != mean_headway_secs
            or mean_headway_secs <= 0):
        return (float("nan"), float("nan"), float("nan"))
    even = mean_headway_secs / 2.0 / 60.0
    if cov is None or cov != cov:
        return (float("nan"), even, float("nan"))
    expected = even * (1.0 + cov ** 2)
    return (expected, even, expected - even)


@dataclass
class HeadwayRegularityConfig:
    """User-settable parameters, mirrored by the algorithm dialog."""

    # Which column of transit_trips_view names a route in the outputs.
    route_label_field: str = "auto"

    # Departure timestamps govern the service delivered downstream of the survey
    # point; arrival timestamps describe what a passenger waiting at the survey
    # point sees. These differ materially wherever terminal dwell is long.
    timestamp_field: str = "departed_at"

    # A coefficient of variation needs at least two headways to exist. Groups
    # below the reporting floor are still listed, with their headway level and
    # an explicit "not enough data" grade, rather than being dropped: a route
    # surveyed only once is still a route, and hiding it would misrepresent
    # network coverage.
    min_headways_to_grade: int = 5

    # Headways longer than this are a survey that ran across a service gap
    # rather than a genuine headway.
    max_plausible_headway_min: float = 180.0

    # Default 0 keeps every observed headway. Very short headways are real in
    # popular transport — vehicles genuinely depart in bursts — so they are not
    # filtered out by default, but a project can exclude them if it decides the
    # surveyor was logging a queue rather than separate departures.
    min_plausible_headway_sec: float = 0.0


class HeadwayRegularityEngine:
    """Compute headway regularity from an AnalysisContext."""

    ID = "headway_regularity"
    TITLE = "Headway regularity and reliability"

    def __init__(self, context, config: Optional[HeadwayRegularityConfig] = None):
        self.ctx = context
        self.config = config or HeadwayRegularityConfig()
        self._headways_cache = None
        self._label_map_cache = None

    # ---- main entry point --------------------------------------------------

    def run(self) -> AnalysisResult:
        result = AnalysisResult(id=self.ID, title=self.TITLE)
        warnings: list = []

        observations = self.ctx.raw_frequency_instance_observations
        if observations is None or observations.empty:
            result.quality.warnings.append(
                "raw_frequency_instance_observations is not present in this "
                "source, so observed headways cannot be recovered. Re-export "
                "the GeoPackage with a version of the export tool that includes "
                "the per-vehicle frequency observations, or run this tool "
                "against the PostGIS SDI."
            )
            return result.stamp(self.ctx.describe_source(), vars(self.config))

        headways = self._derive_headways(observations, warnings)
        if headways.empty:
            result.quality.warnings.append(
                "No usable headways could be derived. Each survey session needs "
                "at least two vehicle observations carrying the selected "
                "timestamp."
            )
            return result.stamp(self.ctx.describe_source(), vars(self.config))

        # Kept so interval labelling can fall back to observed clock times.
        self._headways_cache = headways
        stats = self._compute_stats(headways)
        stats = self._attach_identity(stats)
        route_summary = self._route_summary(headways, stats)

        # The table carries both the pooled figures and the per-interval ones,
        # distinguished by the "interval" column. Headways genuinely differ
        # between peak and off-peak, so a reader needs to be able to look at one
        # interval on its own; keeping them in a single table means the existing
        # column filter does that job without a second table to cross-reference.
        result.tables["route_summary"] = self._combined_table(route_summary, stats)
        result.table_docs["route_summary"] = self._route_summary_docs()
        layer = self._route_layer(route_summary, stats)
        if layer is not None:
            result.layers["routes"] = layer

        result.method_note = self._method_note()

        result.charts.extend(
            c for c in self._charts(route_summary, stats, layer, headways)
            if c is not None
        )
        result.notes.extend(self._notes(headways, stats, route_summary))

        gradable = int(route_summary["cov_headway"].notna().sum())
        sparse = int(len(route_summary) - gradable)
        if sparse:
            warnings.append(
                f"{sparse} of {len(route_summary)} route directions carried "
                f"fewer than {self.config.min_headways_to_grade} observed "
                f"headways and are listed with their headway level but without "
                f"a regularity grade."
            )

        result.quality = QualityFlags(
            n_input_rows=int(len(observations)),
            n_output_rows=int(len(headways)),
            method_counts={"calculated": gradable,
                           "insufficient_samples": sparse},
            warnings=warnings,
        )
        return result.stamp(self.ctx.describe_source(), vars(self.config))

    # ---- headway derivation ------------------------------------------------

    def _derive_headways(self, observations: pd.DataFrame,
                         warnings: list) -> pd.DataFrame:
        """Turn per-vehicle observations into observed headways.

        A headway is the gap between one vehicle's departure and the next
        within the same survey session. Sessions are the unit because a gap
        spanning two sessions is not a headway, it is the time between surveys.
        """
        df = observations.copy()
        started = len(df)

        # Completed surveys only. Rejected and cancelled sessions were discarded
        # by the surveyor or by QA and must not contribute.
        if "frequency_instance_status" in df.columns:
            df = df[df["frequency_instance_status"].astype(str).str.lower()
                    .eq("finished")]
        if "deleted_at" in df.columns:
            df = df[df["deleted_at"].isna()]

        # Vehicles already standing at the survey point when the session opened.
        # No headway precedes them, so including them would invent a gap that
        # was never observed.
        if "pre_arrival" in df.columns:
            df = df[~df["pre_arrival"].astype(bool)]

        field = self.config.timestamp_field
        if field not in df.columns:
            raise ValueError(
                f"raw_frequency_instance_observations has no '{field}' column."
            )
        df = df[df[field].notna()]

        if df.empty:
            return df

        session_col = next(
            (c for c in ("frequency_instance_id", "frequency_instance",
                         "instance_id") if c in df.columns), None
        )
        if session_col is None:
            raise ValueError(
                "raw_frequency_instance_observations has no survey session "
                "identifier column."
            )

        df = df.sort_values([session_col, field])
        df["headway_secs"] = (
            df.groupby(session_col)[field].diff().dt.total_seconds()
        )
        headways = df[df["headway_secs"].notna()].copy()

        # Non-positive gaps mean two vehicles carry the same timestamp, so no
        # interval was actually observed between them.
        non_positive = int((headways["headway_secs"] <= 0).sum())
        if non_positive:
            warnings.append(
                f"{non_positive:,} observations shared a timestamp with the "
                f"preceding vehicle and produced no measurable headway."
            )
            headways = headways[headways["headway_secs"] > 0]

        too_long = headways["headway_secs"] > self.config.max_plausible_headway_min * 60
        too_short = headways["headway_secs"] < self.config.min_plausible_headway_sec
        excluded = int((too_long | too_short).sum())
        if excluded:
            warnings.append(
                f"{excluded:,} headways fell outside the plausible range and "
                f"were excluded."
            )
            headways = headways[~(too_long | too_short)]

        headways["session_id"] = headways[session_col].astype(str)
        headways["trip_key"] = headways["trip_id"].astype(str)
        headways["interval_key"] = (
            headways["interval"].astype(str) if "interval" in headways.columns
            else "all day"
        )
        if len(headways):
            self.ctx.log(
                f"Derived {len(headways):,} observed headways from "
                f"{started:,} vehicle observations."
            )
        return headways

    # ---- statistics --------------------------------------------------------

    def _compute_stats(self, headways: pd.DataFrame) -> pd.DataFrame:
        """Regularity per trip and interval.

        The sample standard deviation (ddof = 1) is used because the observed
        vehicles are a sample of operations, not the full population.
        """
        grouped = headways.groupby(["trip_key", "interval_key"], dropna=False)

        stats = grouped["headway_secs"].agg(
            n_headways="count",
            mean_headway_secs="mean",
            median_headway_secs="median",
            sd_headway_secs=lambda s: s.std(ddof=1),
            min_headway_secs="min",
            max_headway_secs="max",
        ).reset_index()

        sessions = grouped["session_id"].nunique().reset_index(
            name="survey_sessions")
        stats = stats.merge(sessions, on=["trip_key", "interval_key"], how="left")

        return self._add_derived(stats)

    def _add_derived(self, stats: pd.DataFrame) -> pd.DataFrame:
        """Attach the coefficient of variation, grade and waiting times."""
        stats["cov_headway"] = np.where(
            (stats["mean_headway_secs"] > 0) & stats["sd_headway_secs"].notna(),
            stats["sd_headway_secs"] / stats["mean_headway_secs"],
            np.nan,
        )
        # Below the reporting floor the estimate is too weak to grade, so the
        # coefficient is withheld rather than presented as if it were solid.
        insufficient = stats["n_headways"] < self.config.min_headways_to_grade
        stats.loc[insufficient, "cov_headway"] = np.nan

        stats["regularity_grade"] = [grade_cov(v) for v in stats["cov_headway"]]

        waits = [excess_wait_minutes(h, c) for h, c
                 in zip(stats["mean_headway_secs"], stats["cov_headway"])]
        stats["expected_wait_min"] = [w[0] for w in waits]
        stats["even_headway_wait_min"] = [w[1] for w in waits]
        stats["excess_wait_min"] = [w[2] for w in waits]

        stats["mean_headway_min"] = stats["mean_headway_secs"] / 60.0
        stats["median_headway_min"] = stats["median_headway_secs"] / 60.0
        stats["sd_headway_min"] = stats["sd_headway_secs"] / 60.0
        stats["vehicles_per_hour"] = np.where(
            stats["mean_headway_secs"] > 0,
            SECONDS_PER_HOUR / stats["mean_headway_secs"], np.nan,
        )
        # One standard deviation either side of the mean, floored at zero:
        # what the spread chart draws.
        stats["headway_low_min"] = (stats["mean_headway_min"]
                                    - stats["sd_headway_min"]).clip(lower=0)
        stats["headway_high_min"] = (stats["mean_headway_min"]
                                     + stats["sd_headway_min"])
        return stats

    def _attach_identity(self, stats: pd.DataFrame) -> pd.DataFrame:
        """Join route names and readable interval names onto the statistics.

        The observations carry the Observer trip id, which corresponds to
        transit_trips_view.observer_id rather than to its gid.
        """
        trips = self.ctx.trips_view
        if trips is not None and len(trips) and "observer_id" in trips.columns:
            label_source = resolve_label_field(trips, self.config.route_label_field)
            lookup = pd.DataFrame({
                "trip_key": trips["observer_id"].astype(str),
                "route_name": (trips[label_source].astype(str) if label_source
                               else trips["observer_id"].astype(str)),
            })
            for col in ("direction_id", "origin", "destination", "vehicle_name"):
                if col in trips.columns:
                    lookup[col] = trips[col].values
            lookup = lookup.drop_duplicates(subset="trip_key")
            stats = stats.merge(lookup, on="trip_key", how="left")
            stats["route_name"] = stats["route_name"].fillna(stats["trip_key"])
        else:
            stats["route_name"] = stats["trip_key"]

        stats["interval_name"] = self._interval_names(stats["interval_key"])

        ordered = ["route_name", "direction_id", "origin", "destination",
                   "vehicle_name", "interval_name", "mean_headway_min",
                   "vehicles_per_hour", "median_headway_min", "sd_headway_min",
                   "cov_headway", "regularity_grade", "expected_wait_min",
                   "even_headway_wait_min", "excess_wait_min",
                   "headway_low_min", "headway_high_min",
                   "n_headways", "survey_sessions"]
        cols = [c for c in ordered if c in stats.columns]
        cols += [c for c in stats.columns if c not in cols]
        return stats[cols].sort_values(
            ["route_name", "direction_id", "interval_name"], na_position="last"
        ).reset_index(drop=True)

    def _interval_names(self, keys: pd.Series) -> pd.Series:
        """Survey interval identifiers to finished display labels."""
        mapping = self._interval_label_map()
        text = keys.astype(str).str.replace(r"\.0$", "", regex=True)
        return text.map({k: v[0] for k, v in mapping.items()}).fillna(text)

    def _interval_label_map(self) -> dict:
        """Resolve every survey interval to {key: (label, sort_minutes)}.

        Built once and cached, and used by the data labels, the figure filters
        and the table ordering alike, so those three can never disagree about
        what an interval is called or where it sits in the day. An earlier
        version derived the order from one window and the labels from another,
        which silently produced an order list that matched nothing.

        Labels always read "Name (06:30 to 09:30)". Two intervals can share a
        window while applying to different day types, so the name alone is
        ambiguous; the window alone is equally ambiguous the other way.

        Resolution order:

        1. Direct match of the survey identifier on ``observer_id`` or ``gid``.
        2. Overlap between the survey window recorded in
           ``raw_frequency_instances`` and each transit interval's window.
        3. Nearest interval by midpoint, flagged as approximate.
        4. Failing all three, the survey window alone.
        """
        if self._label_map_cache is not None:
            return self._label_map_cache

        intervals = self._transit_interval_windows()
        windows = self._interval_windows()

        by_id = {}
        iv = self.ctx.intervals
        if iv is not None and not iv.empty and "name" in iv.columns:
            for key_col in ("observer_id", "gid"):
                if key_col in iv.columns:
                    for k, name in zip(iv[key_col], iv["name"]):
                        if pd.notna(k) and pd.notna(name):
                            by_id[str(k)] = str(name)

        keys = set(windows) | set(by_id)
        mapping, by_overlap, approximate = {}, 0, 0

        for key in keys:
            name = by_id.get(key)
            window_text = windows[key][2] if key in windows else None
            sort_min = windows[key][0] if key in windows else None

            if name is None and key in windows and intervals:
                start_min, end_min, _ = windows[key]
                name, exact = self._best_overlap(start_min, end_min, intervals)
                if name and exact:
                    by_overlap += 1
                elif name:
                    approximate += 1

            if name:
                if window_text is None and name in intervals:
                    istart, iend = intervals[name]
                    window_text = f"{self._hhmm(istart)} to {self._hhmm(iend)}"
                    sort_min = istart
                label = f"{name} ({window_text})" if window_text else name
            elif window_text:
                label = window_text
            else:
                continue

            if sort_min is None and name in intervals:
                sort_min = intervals[name][0]
            mapping[key] = (label, sort_min if sort_min is not None else 10 ** 6)

        if by_overlap:
            self.ctx.log(f"Matched {by_overlap} survey interval(s) to "
                         f"transit_intervals by overlapping time window.")
        if approximate:
            self.ctx.warn(
                f"{approximate} survey interval(s) do not overlap any interval "
                f"in transit_intervals and were matched to the nearest one by "
                f"time of day. The names shown for them are indicative; check "
                f"that transit_intervals covers the periods actually surveyed."
            )
        if not intervals:
            self.ctx.warn(
                "transit_intervals holds no usable start and end times, so "
                "survey intervals are labelled by their observed window only."
            )

        self._label_map_cache = mapping
        return mapping

    @staticmethod
    def _hhmm(minutes: int) -> str:
        """Minutes past midnight as HH:MM."""
        minutes = int(minutes) % (24 * 60)
        return f"{minutes // 60:02d}:{minutes % 60:02d}"

    @staticmethod
    def _best_overlap(start_min, end_min, intervals):
        """Best-matching transit interval for a survey window.

        Scored by how *similar* the two windows are — shared minutes divided by
        the minutes either covers — rather than by raw shared minutes alone.

        That distinction matters. A weekend interval of 07:00 to 09:30 shares
        every one of its minutes with a weekday peak of 06:30 to 09:30, so on
        raw overlap the two score identically and the wrong one can win. On
        similarity the weekend interval scores 1.00 against its own window and
        0.83 against the weekday one, so it resolves correctly. Projects
        routinely define near-identical weekday and weekend intervals, which is
        exactly when this goes wrong.

        Where nothing overlaps at all — the two were defined against different
        day structures — the interval with the nearest midpoint is used and the
        caller flags the result as approximate, so a name is still shown rather
        than the reader being left with a bare time range.

        Returns (name, matched_by_overlap).
        """
        if not intervals:
            return (None, False)

        best_name, best_score = None, 0.0
        for name, (istart, iend) in intervals.items():
            overlap = min(end_min, iend) - max(start_min, istart)
            if overlap <= 0:
                continue
            union = max(end_min, iend) - min(start_min, istart)
            score = overlap / union if union > 0 else 0.0
            if score > best_score:
                best_name, best_score = name, score
        if best_name is not None:
            return (best_name, True)

        midpoint = (start_min + end_min) / 2.0
        nearest, best_gap = None, None
        for name, (istart, iend) in intervals.items():
            gap = abs(((istart + iend) / 2.0) - midpoint)
            if best_gap is None or gap < best_gap:
                nearest, best_gap = name, gap
        return (nearest, False)

    def _transit_interval_windows(self) -> dict:
        """Each transit interval's window as {name: (start_min, end_min)}.

        Minutes past midnight, so windows can be compared arithmetically
        regardless of whether the source stored them as time objects, 24-hour
        strings or 12-hour strings with a meridiem.
        """
        iv = self.ctx.intervals
        if iv is None or iv.empty or "name" not in iv.columns:
            return {}
        windows = {}
        for _, row in iv.iterrows():
            start_t = parse_clock(row.get("start_time"))
            end_t = parse_clock(row.get("end_time"))
            if start_t is None or end_t is None:
                continue
            windows[str(row["name"])] = (
                start_t.hour * 60 + start_t.minute,
                end_t.hour * 60 + end_t.minute,
            )
        return windows

    def _interval_windows(self) -> dict:
        """Declared start and end of each survey interval, from the sessions.

        Returns {interval_key: (start_minutes, end_minutes, "06:30 to 09:30")}.
        """
        sessions = self.ctx.raw_frequency_instances
        if (sessions is None or sessions.empty
                or "interval_start" not in sessions.columns
                or "interval" not in sessions.columns):
            return {}

        windows = {}
        for key, chunk in sessions.groupby("interval", dropna=True):
            start_t = parse_clock(chunk["interval_start"].iloc[0])
            end_t = parse_clock(chunk["interval_end"].iloc[0]
                                if "interval_end" in chunk.columns else None)
            if start_t is None or end_t is None:
                continue
            windows[str(key)] = (
                start_t.hour * 60 + start_t.minute,
                end_t.hour * 60 + end_t.minute,
                f"{start_t.strftime('%H:%M')} to {end_t.strftime('%H:%M')}",
            )
        return windows

    def _ordered_interval_labels(self) -> list:
        """Resolved interval labels in chronological order.

        Taken from the same map as the data labels, so the ordering list and the
        values it orders are guaranteed to be identical strings.
        """
        mapping = self._interval_label_map()
        ordered = sorted(mapping.values(), key=lambda pair: pair[1])
        seen, labels = set(), []
        for label, _ in ordered:
            if label not in seen:
                seen.add(label)
                labels.append(label)
        return labels

    def _route_summary(self, headways: pd.DataFrame,
                       stats: pd.DataFrame) -> pd.DataFrame:
        """One row per route and direction.

        Recomputed from the underlying headways rather than averaged from the
        interval rows, so a route surveyed heavily in one interval and lightly
        in another is not distorted by giving both intervals equal weight.
        """
        lookup = stats.drop_duplicates(subset="trip_key").set_index("trip_key")

        grouped = headways.groupby("trip_key")["headway_secs"].agg(
            n_headways="count",
            mean_headway_secs="mean",
            median_headway_secs="median",
            sd_headway_secs=lambda s: s.std(ddof=1),
            min_headway_secs="min",
            max_headway_secs="max",
        ).reset_index()

        sessions = headways.groupby("trip_key")["session_id"].nunique(
            ).reset_index(name="survey_sessions")
        intervals = headways.groupby("trip_key")["interval_key"].nunique(
            ).reset_index(name="intervals_surveyed")
        grouped = grouped.merge(sessions, on="trip_key", how="left")
        grouped = grouped.merge(intervals, on="trip_key", how="left")

        grouped = self._add_derived(grouped)

        for col in ("route_name", "direction_id", "origin", "destination",
                    "vehicle_name"):
            if col in lookup.columns:
                grouped[col] = grouped["trip_key"].map(lookup[col])
        if "route_name" not in grouped.columns:
            grouped["route_name"] = grouped["trip_key"]

        # Identity first, then what the service is, then how regular it is,
        # then the evidence behind it. Survey counts sit at the end: they
        # qualify the figures rather than being findings themselves.
        preferred = ["route_name", "direction_id", "origin", "destination",
                     "vehicle_name", "mean_headway_min", "vehicles_per_hour",
                     "median_headway_min", "sd_headway_min", "cov_headway",
                     "regularity_grade", "expected_wait_min", "excess_wait_min",
                     "n_headways", "survey_sessions", "intervals_surveyed"]
        cols = [c for c in preferred if c in grouped.columns]
        cols += [c for c in grouped.columns if c not in cols]

        sort_cols = [c for c in ("route_name", "direction_id")
                     if c in grouped.columns]
        return grouped[cols].sort_values(sort_cols).reset_index(drop=True)

    # ---- outputs -----------------------------------------------------------

    def _combined_table(self, route_summary: pd.DataFrame,
                        stats: pd.DataFrame) -> pd.DataFrame:
        """Pooled and per-interval rows in one filterable table.

        The pooled rows are labelled "All surveys" so that filtering the
        interval column to that value reproduces the whole-network view, and
        selecting any interval gives that interval alone.
        """
        pooled = route_summary.copy()
        pooled.insert(2, "interval", WHOLE_PERIOD_LABEL)

        per_interval = stats.copy()
        if "interval_name" in per_interval.columns:
            # interval_name is already the finished label used by the map and
            # the box-plot selector, so the table lines up against the figures
            # without any further formatting.
            per_interval = per_interval.rename(columns={"interval_name": "interval"})

        columns = [c for c in pooled.columns if c in per_interval.columns
                   or c == "interval"]
        for col in columns:
            if col not in per_interval.columns:
                per_interval[col] = np.nan

        combined = pd.concat([pooled[columns], per_interval[columns]],
                             ignore_index=True)

        # "All surveys" first within each route, then intervals in the order
        # transit_intervals defines, so the table reads chronologically.
        rank = {WHOLE_PERIOD_LABEL: -1}
        for i, name in enumerate(self._ordered_interval_labels()):
            rank[name] = i
        combined["_r"] = combined["interval"].map(rank).fillna(len(rank))

        sort_cols = [c for c in ("route_name", "direction_id", "_r")
                     if c in combined.columns]
        combined = combined.sort_values(sort_cols).drop(columns="_r")
        # trip_key is the Observer identifier used to join the tables together.
        # It is plumbing, not information, and means nothing to a reader.
        # Drop the joining keys and the raw working columns. The seconds
        # versions are no longer needed as columns because the unit switch
        # derives them from the minutes values on the fly.
        drop = ["trip_key", "interval_key", "mean_headway_secs",
                "median_headway_secs", "sd_headway_secs", "min_headway_secs",
                "max_headway_secs", "even_headway_wait_min",
                "headway_low_min", "headway_high_min"]
        combined = combined.drop(
            columns=[c for c in drop if c in combined.columns])
        return combined.reset_index(drop=True)

    def _route_layer(self, summary: pd.DataFrame, stats: pd.DataFrame):
        """Trip geometry carrying regularity, one row per route and interval.

        Built at interval grain rather than route grain so the report map can be
        filtered by time of day, exactly as the speed map is. The all-intervals
        view is carried alongside as its own pseudo-interval, so a reader can
        switch between the whole-day picture and any single interval.
        """
        trips = self.ctx.trips_view
        if trips is None or len(trips) == 0:
            return None
        label_source = resolve_label_field(trips, self.config.route_label_field)
        if label_source is None:
            return None

        import geopandas as gpd

        geo = trips.copy()
        geo["route_name"] = geo[label_source].astype(str)
        merge_cols = ["route_name"]
        if "direction_id" in stats.columns and "direction_id" in geo.columns:
            merge_cols.append("direction_id")

        carry = [c for c in ("interval_name", "cov_headway", "regularity_grade",
                             "mean_headway_min", "expected_wait_min",
                             "excess_wait_min", "n_headways")
                 if c in stats.columns]
        keep_geo = [c for c in ("route_name", "direction_id", "origin",
                                "destination", "vehicle_name", "geometry")
                    if c in geo.columns]

        merged = geo[keep_geo].merge(stats[merge_cols + carry],
                                     on=merge_cols, how="inner")
        if merged.empty:
            return None

        merged["colour"] = merged["regularity_grade"].map(
            GRADE_COLOURS).fillna(brand.GREY_LIGHT)
        return gpd.GeoDataFrame(merged, geometry="geometry",
                                crs=getattr(trips, "crs", "EPSG:4326"))

    # ---- charts ------------------------------------------------------------

    def _charts(self, route_summary, stats, layer, headways) -> list:
        """Three figures, each answering a question the others cannot.

        Deliberately kept to three. Earlier drafts also ranked routes by the
        coefficient of variation and drew a headway-and-spread range chart, but
        both restated what the box plot and the map already show. A reader given
        five views of the same measure reads none of them carefully.

        What survives, and why each earns its place:

        1. **Spread of observed headways per route** — the concept note's
           Figure 3-2, and the analytic's defining figure. A box plot rather
           than a mean with error bars because headway distributions are
           strongly right-skewed, so quartiles describe them honestly where a
           mean and standard deviation flatter them.
        2. **Map, filterable by time of day** — where irregularity occurs. The
           interval filter also answers the "when" question, which is why the
           separate route-by-interval heatmap was dropped.
        3. **Extra waiting time** — what irregularity costs a passenger in
           minutes, which is the figure a client acts on.
        """
        charts = []

        # 1. The main figure: spread of observed headways per route.
        box = self._headway_box_plot(route_summary, stats, headways)
        if box is not None:
            charts.append(box)

        # 2. Where, and when — the interval filter carries the time dimension.
        if layer is not None and len(layer):
            # interval_name already carries the finished "Name (start to end)"
            # label, so it is used directly rather than mapped again.
            order = self._ordered_interval_labels() or None
            group_cols = [c for c in ("route_name", "direction_id")
                          if c in layer.columns]
            charts.append(map_from_gdf(
                layer,
                value_col="cov_headway",
                title="Service regularity by route",
                value_label="Regularity grade",
                label_cols=["route_name"],
                categorical_col="regularity_grade",
                category_colours=GRADE_COLOURS,
                filter_col="interval_name",
                group_cols=group_cols,
                filter_order=order,
                filter_label="Time of day",
                all_label="All intervals",
                caption=("Routes are coloured by the regularity of their "
                         "observed departures. Blue is more even than random "
                         "arrivals, amber is indistinguishable from random, and "
                         "orange is bunched. Use the selector to switch between "
                         "the whole day and a single interval."),
            ))

        # 3. What it costs the passenger.
        graded = route_summary[route_summary["excess_wait_min"].notna()]
        if not graded.empty:
            worst = graded.sort_values("excess_wait_min", ascending=False).head(20)
            charts.append(BarChart(
                title="Extra waiting time caused by irregular headways (minutes)",
                labels=[self._label(r) for _, r in worst.iterrows()],
                values=[float(v) for v in worst["excess_wait_min"]],
                value_label="Additional minutes waited per passenger",
                # Coloured by the route's regularity grade rather than by
                # arbitrary minute thresholds, so this chart shares one key with
                # the box plot and the map instead of introducing a third.
                colours=[GRADE_COLOURS.get(g, brand.NO_DATA_COLOUR)
                         for g in worst["regularity_grade"]],
                legend=[{"label": g, "colour": GRADE_COLOURS[g]}
                        for g in GRADE_ORDER if g in GRADE_COLOURS],
                caption=("Minutes a passenger waits beyond what the same average "
                         "headway would require if departures were evenly "
                         "spaced. It combines how infrequent a service is with "
                         "how irregular it is, so it is the figure that "
                         "translates directly into passenger experience."),
            ))

        return charts

    def _headway_box_plot(self, route_summary, stats, headways):
        """Spread of observed headways per route, in the concept note's style.

        One box per route direction, coloured by regularity band, with the
        coefficient of variation alongside — Figure 3-2 of the concept note,
        turned on its side so route names stay readable and the figure can grow
        to any number of routes.

        Built once per time-of-day interval as well as for all surveys pooled,
        because headways genuinely differ between peak and off-peak: a service
        that is tight in the morning peak and erratic at midday reads as merely
        average when the two are combined. The dropdown switches between them.

        The axis is fixed across every view, so a box in the peak view is
        directly comparable with the same box off-peak rather than being
        rescaled to whatever that interval happens to contain.
        """
        if headways is None or headways.empty:
            return None

        def build(subset, order_source):
            """Boxes for one view, ordered by the pooled coefficient so route
            order stays identical across views and the eye can track a route
            from one interval to the next."""
            boxes = []
            for _, row in order_source.iterrows():
                values = subset.loc[subset["trip_key"] == row["trip_key"],
                                    "headway_secs"] / 60.0
                stat = box_stats(values)
                if stat is None:
                    # Fewer than four headways: quartiles would be meaningless,
                    # so the route is omitted from this view rather than drawn
                    # as a box the data cannot support. It stays in the table.
                    continue
                cov = row.get("cov_headway")
                sd = row.get("sd_headway_min")
                stat.update({
                    "label": self._label(row),
                    # Both measures, because they answer different questions.
                    # The standard deviation says how many minutes the gaps vary
                    # by, which is what a passenger feels; the coefficient
                    # divides that by the mean, which is what makes a
                    # five-minute service comparable with an hourly one. Neither
                    # substitutes for the other, and the literature reports both.
                    "cv_text": (brand.fmt_number(cov, 2) if cov == cov
                                else "not graded"),
                    "sd_text": (brand.fmt_number(sd, 1) if sd == sd else "—"),
                    "colour": GRADE_COLOURS.get(row.get("regularity_grade"),
                                                brand.GREY_LIGHT),
                })
                boxes.append(stat)
            return boxes

        ordered = route_summary.sort_values("cov_headway", na_position="last")

        views = [{"label": "All surveys", "boxes": build(headways, ordered)}]

        # One view per interval, in chronological order where known.
        if "interval_name" in stats.columns:
            names = self._interval_names(headways["interval_key"])
            headways = headways.assign(interval_name=names)
            # Chronological order, expressed in the same finished labels that
            # _interval_names produces, so the two cannot disagree.
            known = self._ordered_interval_labels()
            present = list(dict.fromkeys(headways["interval_name"].dropna()))
            order = [n for n in known if n in present]
            order += [n for n in present if n not in order]

            for name in order:
                subset = headways[headways["interval_name"] == name]
                if subset.empty:
                    continue
                # Colour and coefficient come from that interval's own figures,
                # so a route that is regular off-peak and bunched in the peak
                # changes colour between views rather than carrying its pooled
                # grade everywhere.
                per_interval = stats[stats["interval_name"] == name]
                merged = ordered[["trip_key"]].merge(
                    per_interval[["trip_key", "cov_headway", "regularity_grade"]],
                    on="trip_key", how="left")
                merged["route_name"] = merged["trip_key"].map(
                    ordered.set_index("trip_key")["route_name"])
                if "direction_id" in ordered.columns:
                    merged["direction_id"] = merged["trip_key"].map(
                        ordered.set_index("trip_key")["direction_id"])
                boxes = build(subset, merged)
                if boxes:
                    views.append({"label": name, "boxes": boxes})

        if not views[0]["boxes"]:
            return None

        # The full five-class key is always shown, even where the current view
        # contains only some of the classes. A legend that changes as the reader
        # switches interval makes two views look incomparable when they are not.
        legend = [{"label": g, "colour": GRADE_COLOURS[g]} for g in GRADE_ORDER]

        return BoxPlot(
            title="Spread of observed headways per route",
            views=views,
            value_label="Observed headway (minutes)",
            legend=legend,
            filter_label="Time of day",
            caption=("Each bar spans the middle half of the observed headways "
                     "for that route, the darker line inside it is the median, "
                     "and the thin lines reach the furthest headway within one "
                     "and a half times that spread. Orange dots are individual "
                     "long gaps beyond it. The coefficient of variation on the "
                     "right is the standard deviation divided by the mean: "
                     f"{POISSON_BENCHMARK:.1f} is the benchmark for vehicles "
                     "departing independently of one another, so lower is more "
                     "even and higher is more bunched. Use the selector to "
                     "compare one time of day with another."),
        )

    @staticmethod
    def _label(row) -> str:
        name = str(row["route_name"])
        if "direction_id" in row.index and pd.notna(row.get("direction_id")):
            name += f" (dir {int(row['direction_id'])})"
        return name

    # ---- narrative ---------------------------------------------------------

    def _notes(self, headways, stats, route_summary) -> list:
        notes = []
        field_label = ("departure" if self.config.timestamp_field == "departed_at"
                       else "arrival")
        notes.append(
            f"{len(headways):,} observed headways were measured from successive "
            f"vehicle {field_label}s across "
            f"{headways['session_id'].nunique():,} survey sessions, covering "
            f"{len(route_summary):,} route directions."
        )

        graded = route_summary[route_summary["cov_headway"].notna()]
        if not graded.empty:
            median_cov = graded["cov_headway"].median()
            notes.append(
                f"The median coefficient of variation of headway is "
                f"{brand.fmt_number(median_cov, 2)}, against a benchmark of "
                f"{POISSON_BENCHMARK:.1f} for vehicles departing independently "
                f"of one another. Departures across the network are therefore "
                f"{'close to random' if 0.85 <= median_cov <= 1.15 else ('more even than random' if median_cov < 0.85 else 'more bunched than random')}, "
                f"which is the pattern expected where each driver departs when "
                f"full and no despatcher coordinates the service."
            )

            counts = graded["regularity_grade"].value_counts()
            ordered = [f"{int(counts[g])} {g}" for g in GRADE_ORDER
                       if g in counts.index]
            if ordered:
                notes.append(
                    "Across graded route directions the distribution is "
                    + ", ".join(ordered) + "."
                )

            worst = graded.loc[graded["excess_wait_min"].idxmax()]
            notes.append(
                f"Irregularity is most costly to passengers on "
                f"{self._label(worst)}, where the average wait is "
                f"{brand.fmt_number(worst['expected_wait_min'], 1)} minutes "
                f"against {brand.fmt_number(worst['even_headway_wait_min'], 1)} "
                f"minutes if the same number of departures were evenly spaced, "
                f"an additional "
                f"{brand.fmt_number(worst['excess_wait_min'], 1)} minutes."
            )

            total_excess = graded["excess_wait_min"].median()
            notes.append(
                f"Across the network the median route direction costs its "
                f"passengers an additional "
                f"{brand.fmt_number(total_excess, 1)} minutes of waiting per "
                f"trip through irregularity alone, independent of how frequent "
                f"the service is."
            )

        return notes

    # ---- field guides ------------------------------------------------------

    def _method_note(self) -> dict:
        """The classification, its thresholds and its justification.

        Rendered before the first figure. Every figure in this report is
        coloured by the regularity grade, so a reader who meets the colours
        without the thresholds has no way to judge what they are looking at.
        Putting the reasoning up front also makes the choice of thresholds
        auditable rather than something the reader has to take on trust.
        """
        details = {
            "coordinated": (
                "Departures are markedly more even than they would be by "
                "chance. Some form of coordination is taking place, whether by "
                "a despatcher, a queue discipline at the terminal or an "
                "association rule."
            ),
            "semi-coordinated": (
                "More even than random, but not consistently so. Typically a "
                "terminal where departures are loosely managed."
            ),
            "random": (
                "Indistinguishable from vehicles departing independently of one "
                "another. This is the expected result where each driver leaves "
                "when the vehicle is full and nobody coordinates the service, "
                "and it is the baseline any reform would have to improve on. It "
                "is not a failure, but it does mean passengers cannot predict "
                "when the next vehicle will come."
            ),
            "bunched": (
                "More clustered than random. Vehicles arrive in groups "
                "separated by longer gaps than the average headway suggests, so "
                "passengers wait longer than the frequency implies."
            ),
            "heavily bunched": (
                "Severe clustering. Several vehicles depart together and are "
                "then followed by a long gap, which wastes capacity on the "
                "vehicles that leave together and concentrates crowding on the "
                "one that follows the gap."
            ),
            "not enough data": (
                "Fewer than "
                f"{self.config.min_headways_to_grade} observed headways, which "
                "is too few to estimate variability. The headway level is still "
                "reported; the grade is withheld."
            ),
        }

        edges = ["up to 0.50", "over 0.50 and up to 0.75",
                 "over 0.75 and up to 1.10", "over 1.10 and up to 1.50",
                 "over 1.50", ""]

        rows = []
        for grade, edge in zip(GRADE_ORDER, edges):
            label = grade if not edge else f"{grade} — CoV {edge}"
            rows.append({"label": label,
                         "colour": GRADE_COLOURS.get(grade, brand.NO_DATA_COLOUR),
                         "detail": details.get(grade, "")})

        return {
            "title": "How to read this report",
            "body": (
                "Every figure below is coloured by how regular a route's "
                "departures are. Regularity is measured by the <strong>"
                "coefficient of variation of headway</strong> — the standard "
                "deviation of the observed gaps between vehicles divided by "
                "their mean. This is the standard measure of headway adherence "
                "in the Transit Capacity and Quality of Service Manual and "
                "throughout the bus bunching literature."
                "<br><br>"
                "The bands below are anchored on the <strong>benchmark of "
                f"{POISSON_BENCHMARK:.1f}</strong>. When vehicles depart "
                "independently of one another, with no coordination between "
                "drivers, departures follow a Poisson process, the gaps between "
                "them are exponentially distributed, and the coefficient of "
                "variation is exactly 1.0. That gives a meaningful and testable "
                "reference point for demand-responsive operation: below 1.0 "
                "departures are more even than chance would produce, above it "
                "they are more clustered."
                "<br><br>"
                "The thresholds published for scheduled transit — roughly 0.21, "
                "0.30, 0.39 and 0.52 — are deliberately <em>not</em> used here. "
                "They assume services running to a timetable, and applied to "
                "popular transport they place every route in a single worst "
                "band, so they cannot distinguish one route from another."
            ),
            "rows": rows,
            "sources": [
                "Transit Cooperative Research Program (2013), <em>Transit "
                "Capacity and Quality of Service Manual</em>, 3rd edition, "
                "Washington DC: Transportation Research Board — headway "
                "adherence measured as the coefficient of variation of headways.",
                "Cats, O. et al. (2011), 'Mesoscopic modeling of bus public "
                "transportation', <em>Transportation Research Record</em> — "
                "coefficient of headway variation as the measure of bunching "
                "magnitude.",
                "The Poisson benchmark follows from the standard result that "
                "the interarrival times of a Poisson process are exponentially "
                "distributed, for which the mean and the standard deviation are "
                "equal and the coefficient of variation is therefore 1.0.",
            ],
        }

    def _route_summary_docs(self) -> dict:
        field = ("departure" if self.config.timestamp_field == "departed_at"
                 else "arrival")
        return {
            "_tabs": {
                # Two levels of aggregation rather than two measures. The
                # summary pools every survey; the time-of-day view splits the
                # same services by interval. Keeping them in one table means the
                # reader is never cross-referencing two.
                "default": "period",
                "labels": {"period": "Summary (whole survey period)",
                           "interval": "By time of day"},
                "columns": {},
                "rowfilter": {"column": "interval",
                              "period": WHOLE_PERIOD_LABEL},
                "units": {
                    "default": "minutes",
                    "labels": {"minutes": "Minutes", "seconds": "Seconds"},
                    "columns": ["mean_headway_min", "median_headway_min",
                                "sd_headway_min", "expected_wait_min",
                                "excess_wait_min"],
                },
                "option_order": {"regularity_grade": GRADE_ORDER},
            },
            "_intro": (
                "<strong>Two levels, chosen by the tab above.</strong> The "
                "summary pools every survey for a route into one row; the "
                "time-of-day view splits the same services by interval, so a "
                "route that is regular off-peak and bunched in the peak can be "
                "seen. Durations are shown in minutes or seconds using the "
                "switch above, rather than as separate columns."
                "<br><br>"
                "One row per route and direction. Headways are measured from "
                "successive vehicle " + field + "s recorded in "
                "<code>raw_frequency_instance_observations</code>, where each "
                "row is one vehicle observed at the survey point. Route names "
                "and directions come from <code>transit_trips_view</code>. "
                "Figures are computed from all observed headways pooled, not by "
                "averaging the time intervals, so an interval surveyed more "
                "heavily carries proportionally more weight."
            ),
            "route_name": (
                "Service name, from <code>route_long</code> in "
                "<code>transit_trips_view</code> unless another field was "
                "chosen in the algorithm dialog."
            ),
            "direction_id": (
                "Direction of travel. The two directions are reported "
                "separately because they are surveyed at different terminals "
                "and often operate differently."
            ),
            "mean_headway_min": (
                "Average observed gap between consecutive vehicle " + field +
                "s, in minutes. This describes how frequent the service is, not "
                "how regular."
            ),
            "vehicles_per_hour": (
                "Departures per hour implied by the mean headway."
            ),
            "cov_headway": (
                "Coefficient of variation of headway: the standard deviation "
                "divided by the mean. The standard measure of headway "
                "regularity. A value of 1.0 is the benchmark for vehicles "
                "departing independently of one another with no coordination; "
                "below 1.0 departures are more even than random, above 1.0 they "
                "are bunched. Blank where fewer than "
                f"{self.config.min_headways_to_grade} headways were observed."
            ),
            "regularity_grade": (
                "Band derived from the coefficient of variation: coordinated up "
                "to 0.50, semi-coordinated up to 0.75, random up to 1.10, "
                "bunched up to 1.50, and heavily bunched above that. These "
                "bands are anchored on the benchmark for uncoordinated "
                "departures rather than on scheduled-transit thresholds, which "
                "grade every popular transport service identically."
            ),
            "expected_wait_min": (
                "Average time a passenger arriving at random waits for a "
                "vehicle, calculated as half the mean headway multiplied by one "
                "plus the square of the coefficient of variation. Irregularity "
                "increases it because more passengers accumulate during long "
                "gaps than during short ones."
            ),
            "excess_wait_min": (
                "The part of the expected wait caused by irregularity alone: "
                "the expected wait minus the wait the same average headway "
                "would produce if departures were evenly spaced. This is what "
                "irregularity costs a passenger, in minutes, and it is the most "
                "directly actionable figure in this table."
            ),
            "median_headway_min": (
                "Middle observed headway. A median well below the mean "
                "indicates many short gaps punctuated by a few long ones, which "
                "is the signature of bunching."
            ),
            "sd_headway_min": (
                "Standard deviation of the observed headways, in minutes."
            ),
            "n_headways": (
                "Number of observed headways behind this row. Each is one gap "
                "between consecutive vehicles, so a session observing n "
                "vehicles yields n minus one headways."
            ),
            "survey_sessions": (
                "Number of separate frequency survey sessions contributing. "
                "Where this is one, the figures describe a single survey and "
                "cannot capture day-to-day variation."
            ),
            "intervals_surveyed": (
                "Number of distinct time-of-day intervals in which this route "
                "direction was surveyed."
            ),
        }

    def _interval_detail_docs(self) -> dict:
        return {
            "_intro": (
                "The same measures broken down by time-of-day interval, so a "
                "service that is regular off-peak but bunched in the peak can "
                "be identified. Columns carry the same meanings as in the route "
                "summary above. Rows with fewer than "
                f"{self.config.min_headways_to_grade} observed headways are "
                "listed with their headway level but are not graded."
            ),
            "interval_name": (
                "Time-of-day interval, from <code>transit_intervals</code>."
            ),
        }
