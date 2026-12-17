"""tfc_tools.analytics.core.labels

How a route is named in the outputs.

This lives in core rather than inside one analytic because every analytic must
label routes the same way — otherwise the speed table and the regularity table
cannot be read side by side, and the umbrella report contradicts itself.

The important detail
--------------------
In TfC's schema `route_short` generally carries the MODE — "Daladala",
"Microbus", "Minibus" — which is identical for every service in a city.
Labelling by it collapses an entire network into a single row. `route_long`
carries the origin-to-destination service name ("Machinga Complex - Nzuguni"),
which is what a reader expects and what belongs in a report.

The automatic order therefore starts at route_long. Users can override it per
analytic from the algorithm dialog when a particular project populates the
columns differently.
"""

from __future__ import annotations

from typing import Optional

# Tried in order when the label field is left on "automatic".
LABEL_FIELD_PREFERENCE = ("route_long", "trip_short", "route_short",
                          "route_id", "observer_id")

# Options offered in the algorithm dialogs. Index 0 is the automatic mode.
LABEL_FIELD_OPTIONS = ["Automatic (route_long, then trip_short, then route_short)",
                       "route_long", "trip_short", "route_short", "route_id",
                       "observer_id"]
LABEL_FIELD_KEYS = ["auto", "route_long", "trip_short", "route_short",
                    "route_id", "observer_id"]


def resolve_label_field(trips, requested: str = "auto") -> Optional[str]:
    """Choose which column of transit_trips_view names a route.

    Parameters
    ----------
    trips
        transit_trips_view as a (Geo)DataFrame.
    requested
        Either "auto" or an explicit column name.

    An explicitly requested column that is missing or entirely blank falls back
    to the automatic order, so a mis-set parameter degrades to a sensible label
    rather than producing a table of empty strings.
    """
    if trips is None or len(trips) == 0:
        return None

    def usable(column: str) -> bool:
        if column not in trips.columns:
            return False
        series = trips[column]
        return bool(series.notna().any()
                    and series.astype(str).str.strip().ne("").any())

    if requested and requested != "auto" and usable(requested):
        return requested
    for candidate in LABEL_FIELD_PREFERENCE:
        if usable(candidate):
            return candidate
    return None
