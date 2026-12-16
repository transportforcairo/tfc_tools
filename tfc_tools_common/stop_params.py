"""tfc_tools_common.stop_params

Single source of truth for the parameters controlling stop extraction,
trip-stop sequencing and OD travel times in the TfC SDI pipeline.

These parameters are exposed in three tools:
  - rl2sdi (RouteLab → SDI PostGIS)
  - rl2sdi export (RouteLab → GeoPackage)
  - sdi_tools.refresh_sdi_derived (rebuild derived layers after GIS edits)

Keeping defaults and parameter keys identical across the tools ensures that
the "edit in GIS, refresh" workflow reproduces the same result as a fresh
export from RouteLab.

All distances are in metres, measured in the local UTM zone of the data
(both the PostGIS SQL and the GeoPackage Python use the same zone, so the two
produce the same distances).
"""

from __future__ import annotations

import contextlib
from dataclasses import dataclass, asdict


# ---------------------------------------------------------------------------
# Defaults
# ---------------------------------------------------------------------------

# Stop clustering (DBSCAN on raw operator-tagged stops). Points are clustered
# together with their direction of travel (see sdi_derived.py), so eps is the
# radius on a single carriageway. Validated on the Sousse export at 40 m / 2.
DEFAULT_DBSCAN_EPS_M = 40.0
DEFAULT_DBSCAN_MINPOINTS = 2

# Stop snapping / sequencing
DEFAULT_SNAP_MAX_M = 40.0           # max cluster-to-trip snap distance
DEFAULT_TERMINAL_M = 75.0           # distance from trip start/end for Terminal
DEFAULT_PAIR_MAX_M = 40.0           # max separation to pair opposite-direction stops
DEFAULT_RESCUE_GAP_M = 300.0        # coverage rescue: keep an isolated on-route raw
                                    # stop (DBSCAN noise) as a stop when no stop with
                                    # the same direction of travel is within this
                                    # distance. 0 disables rescue.
DEFAULT_STOP_TRIP_BUFFER_M = 1.0    # stop-to-trip join radius for sequence
DEFAULT_MIN_STOP_SPACING_M = 100.0  # min distance from the last KEPT stop on a trip
DEFAULT_HEADING_TOLERANCE_DEG = 60.0  # max angle between a stop's direction of
                                      # travel and a trip's to count as the same
                                      # side of the road

# OD stats (travel-time computation)
DEFAULT_TRACKPOINT_BUFFER_M = 30.0  # trackpoint → stop snap radius
# When True, travel times are averaged per (segment, interval, vehicle type):
# every survey trip whose own vehicle type matches contributes, whichever route
# it was on, so samples are pooled across trips of the same vehicle type.
# When False, all vehicle types are pooled into one average per (segment,
# interval). Output rows are still emitted per vehicle type.
DEFAULT_DISTINGUISH_SPEEDS_BY_VEHICLE = True

# Local time zone of the survey city (IANA name). Empty = reuse the one stored
# with the data (build info, then agency_timezone).
DEFAULT_LOCAL_TIMEZONE = ""


# ---------------------------------------------------------------------------
# Parameter keys (stable strings, used as QGIS parameter names)
# ---------------------------------------------------------------------------

class StopParamKeys:
    """QGIS parameter names. Kept identical across algorithms."""
    DBSCAN_EPS_M        = "dbscan_eps_m"
    DBSCAN_MINPOINTS    = "dbscan_minpoints"
    SNAP_MAX_M          = "snap_max_m"
    TERMINAL_M          = "terminal_m"
    PAIR_MAX_M          = "pair_max_m"
    RESCUE_GAP_M        = "rescue_gap_m"
    STOP_TRIP_BUFFER_M  = "stop_trip_buffer_m"
    MIN_STOP_SPACING_M  = "min_stop_spacing_m"
    HEADING_TOLERANCE_DEG = "heading_tolerance_deg"
    TRACKPOINT_BUFFER_M = "trackpoint_buffer_m"
    DISTINGUISH_SPEEDS_BY_VEHICLE = "distinguish_speeds_by_vehicle"
    LOCAL_TIMEZONE      = "local_timezone"


# ---------------------------------------------------------------------------
# Dataclass carrying the resolved values
# ---------------------------------------------------------------------------

@dataclass
class StopParams:
    """Resolved parameters for a single pipeline run."""

    dbscan_eps_m:        float = DEFAULT_DBSCAN_EPS_M
    dbscan_minpoints:    int   = DEFAULT_DBSCAN_MINPOINTS
    snap_max_m:          float = DEFAULT_SNAP_MAX_M
    terminal_m:          float = DEFAULT_TERMINAL_M
    pair_max_m:          float = DEFAULT_PAIR_MAX_M
    rescue_gap_m:        float = DEFAULT_RESCUE_GAP_M
    stop_trip_buffer_m:  float = DEFAULT_STOP_TRIP_BUFFER_M
    min_stop_spacing_m:  float = DEFAULT_MIN_STOP_SPACING_M
    heading_tolerance_deg: float = DEFAULT_HEADING_TOLERANCE_DEG
    trackpoint_buffer_m: float = DEFAULT_TRACKPOINT_BUFFER_M
    distinguish_speeds_by_vehicle: bool = DEFAULT_DISTINGUISH_SPEEDS_BY_VEHICLE
    local_timezone:      str   = DEFAULT_LOCAL_TIMEZONE

    # --------------------------------------------------------------
    # Convenience
    # --------------------------------------------------------------
    def as_dict(self) -> dict:
        return asdict(self)

    def numeric_dict(self) -> dict:
        """Parameters that are substituted into the SQL templates."""
        d = self.as_dict()
        d.pop("distinguish_speeds_by_vehicle", None)
        d.pop("local_timezone", None)
        return d

    def describe(self) -> str:
        """One-line summary for feedback.pushInfo()."""
        vehicle_mode = ("per vehicle type (pooled across trips of the same type)"
                        if self.distinguish_speeds_by_vehicle
                        else "pooled across vehicle types")
        tz = self.local_timezone or "(from stored data)"
        return (
            f"DBSCAN(eps={self.dbscan_eps_m}m, minpoints={self.dbscan_minpoints}), "
            f"snap<={self.snap_max_m}m, pair<={self.pair_max_m}m, "
            f"rescue-gap>{self.rescue_gap_m}m, "
            f"terminal<={self.terminal_m}m, stop-trip<={self.stop_trip_buffer_m}m, "
            f"min-spacing>={self.min_stop_spacing_m}m, "
            f"heading-tolerance<={self.heading_tolerance_deg}deg, "
            f"trackpoint<={self.trackpoint_buffer_m}m, "
            f"OD speeds {vehicle_mode}, local time zone {tz}"
        )


# ---------------------------------------------------------------------------
# QGIS parameter-registration helper (imported only when QGIS is available)
# ---------------------------------------------------------------------------

def add_stop_params_to_algorithm(algorithm, timezone_required: bool = False) -> None:
    """Register all parameters on a QgsProcessingAlgorithm.

    The local time zone is shown in the main dialog; everything else is
    flagged Advanced so it stays out of the way.
    """
    from qgis.core import (
        QgsProcessingParameterNumber,
        QgsProcessingParameterBoolean,
        QgsProcessingParameterString,
        QgsProcessingParameterDefinition,
    )

    def _mark_advanced(p):
        with contextlib.suppress(Exception):
            p.setFlags(p.flags() | QgsProcessingParameterDefinition.Flag.FlagAdvanced)
        return p

    def _add_number(key, label, default, is_int=False, min_val=0.0, max_val=None):
        ptype = (QgsProcessingParameterNumber.Type.Integer if is_int
                 else QgsProcessingParameterNumber.Type.Double)
        kwargs = dict(type=ptype, defaultValue=default, minValue=min_val)
        if max_val is not None:
            kwargs["maxValue"] = max_val
        p = QgsProcessingParameterNumber(key, label, **kwargs)
        algorithm.addParameter(_mark_advanced(p))

    def _add_bool(key, label, default):
        p = QgsProcessingParameterBoolean(key, label, defaultValue=default)
        algorithm.addParameter(_mark_advanced(p))

    # --- Local time zone (main dialog) ---
    tz_label = (
        "Local time zone of the survey city (IANA name, e.g. Africa/Cairo, "
        "Africa/Dar_es_Salaam, Africa/Tunis)"
    )
    if not timezone_required:
        tz_label += " — leave empty to reuse the one stored with the data"
    algorithm.addParameter(
        QgsProcessingParameterString(
            StopParamKeys.LOCAL_TIMEZONE, tz_label,
            defaultValue=DEFAULT_LOCAL_TIMEZONE, optional=not timezone_required,
        )
    )

    # --- Stop clustering (DBSCAN) ---
    _add_number(
        StopParamKeys.DBSCAN_EPS_M,
        "DBSCAN eps — stop clustering neighborhood radius (m)",
        DEFAULT_DBSCAN_EPS_M,
    )
    _add_number(
        StopParamKeys.DBSCAN_MINPOINTS,
        "DBSCAN minpoints — min neighbors to form a cluster core",
        DEFAULT_DBSCAN_MINPOINTS,
        is_int=True, min_val=1,
    )

    # --- Stop snapping / sequencing ---
    _add_number(
        StopParamKeys.SNAP_MAX_M,
        "Max cluster-to-trip snap distance (m)",
        DEFAULT_SNAP_MAX_M,
    )
    _add_number(
        StopParamKeys.TERMINAL_M,
        "Terminal classification radius from trip endpoints (m)",
        DEFAULT_TERMINAL_M,
    )
    _add_number(
        StopParamKeys.PAIR_MAX_M,
        "Max separation to pair opposite-direction stops (m)",
        DEFAULT_PAIR_MAX_M,
    )
    _add_number(
        StopParamKeys.RESCUE_GAP_M,
        "Coverage rescue gap — keep an isolated on-route stop when no other stop "
        "in the same direction is within this distance (m); 0 disables",
        DEFAULT_RESCUE_GAP_M,
    )
    _add_number(
        StopParamKeys.STOP_TRIP_BUFFER_M,
        "Stop-to-trip buffer for sequencing (m)",
        DEFAULT_STOP_TRIP_BUFFER_M,
    )
    _add_number(
        StopParamKeys.MIN_STOP_SPACING_M,
        "Min spacing from the previous kept stop on a trip (m)",
        DEFAULT_MIN_STOP_SPACING_M,
    )
    _add_number(
        StopParamKeys.HEADING_TOLERANCE_DEG,
        "Direction tolerance — max angle between a stop's and a trip's direction "
        "of travel to treat them as the same side of the road (degrees)",
        DEFAULT_HEADING_TOLERANCE_DEG,
        min_val=1.0, max_val=89.0,
    )

    # --- OD stats (travel time) ---
    _add_number(
        StopParamKeys.TRACKPOINT_BUFFER_M,
        "Trackpoint-to-stop buffer for OD travel-time (m)",
        DEFAULT_TRACKPOINT_BUFFER_M,
    )
    _add_bool(
        StopParamKeys.DISTINGUISH_SPEEDS_BY_VEHICLE,
        "Distinguish speeds by vehicle type "
        "(uncheck to pool durations across vehicle types when per-vehicle "
        "trackpoint samples are too small)",
        DEFAULT_DISTINGUISH_SPEEDS_BY_VEHICLE,
    )


def read_stop_params_from_algorithm(algorithm, parameters, context) -> StopParams:
    """Pull the parameter values out of a QGIS parameter dict.

    A value of 0 is kept as 0 (e.g. rescue gap 0 = rescue disabled); only a
    missing value falls back to the default.
    """
    def _num(key, default):
        if parameters.get(key) is None:
            return default
        return float(algorithm.parameterAsDouble(parameters, key, context))

    def _int(key, default):
        if parameters.get(key) is None:
            return default
        return int(algorithm.parameterAsInt(parameters, key, context))

    def _bool(key, default):
        if parameters.get(key) is None:
            return default
        return bool(algorithm.parameterAsBool(parameters, key, context))

    tz = ""
    if parameters.get(StopParamKeys.LOCAL_TIMEZONE) is not None:
        tz = (algorithm.parameterAsString(parameters, StopParamKeys.LOCAL_TIMEZONE, context) or "").strip()

    return StopParams(
        dbscan_eps_m        = _num(StopParamKeys.DBSCAN_EPS_M, DEFAULT_DBSCAN_EPS_M),
        dbscan_minpoints    = max(1, _int(StopParamKeys.DBSCAN_MINPOINTS, DEFAULT_DBSCAN_MINPOINTS)),
        snap_max_m          = _num(StopParamKeys.SNAP_MAX_M, DEFAULT_SNAP_MAX_M),
        terminal_m          = _num(StopParamKeys.TERMINAL_M, DEFAULT_TERMINAL_M),
        pair_max_m          = _num(StopParamKeys.PAIR_MAX_M, DEFAULT_PAIR_MAX_M),
        rescue_gap_m        = _num(StopParamKeys.RESCUE_GAP_M, DEFAULT_RESCUE_GAP_M),
        stop_trip_buffer_m  = _num(StopParamKeys.STOP_TRIP_BUFFER_M, DEFAULT_STOP_TRIP_BUFFER_M),
        min_stop_spacing_m  = _num(StopParamKeys.MIN_STOP_SPACING_M, DEFAULT_MIN_STOP_SPACING_M),
        heading_tolerance_deg = _num(StopParamKeys.HEADING_TOLERANCE_DEG, DEFAULT_HEADING_TOLERANCE_DEG),
        trackpoint_buffer_m = _num(StopParamKeys.TRACKPOINT_BUFFER_M, DEFAULT_TRACKPOINT_BUFFER_M),
        distinguish_speeds_by_vehicle = _bool(StopParamKeys.DISTINGUISH_SPEEDS_BY_VEHICLE,
                                              DEFAULT_DISTINGUISH_SPEEDS_BY_VEHICLE),
        local_timezone      = tz,
    )
