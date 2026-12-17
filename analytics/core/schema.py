"""tfc_tools.analytics.core.schema

Column-name aliases, in one place.

Why this exists
---------------
The same SDI table can reach the analytics with slightly different column names
depending on which tool wrote it. ``transit_intervals`` is the current example:
the RouteLab GeoPackage export writes the interval's name as ``interval_name``,
while the external export tool writes it as ``name``. Both are valid files and
both must work.

The alternative — every engine testing for both spellings wherever it touches a
column — spreads the problem across the codebase and guarantees that the next
analytic added will handle one variant and not the other. Instead the aliases
are resolved **once, at the point the table is read** (see
``AnalysisContext``), so from an engine's point of view there is exactly one
spelling and no engine contains any knowledge of the variants at all.

Removing an alias later
-----------------------
When the writers are standardised, retiring a variant is a one-line deletion
from ``COLUMN_ALIASES`` below and nothing else in the codebase changes. Deleting
the whole entry for a table is equally safe: ``normalise_columns`` simply
becomes a no-op for it.

To check what a given file actually contains, run the analytic with the
Processing log open — ``AnalysisContext`` reports every rename it applies.
"""

from __future__ import annotations

from typing import Dict, Optional

import pandas as pd


# Canonical column name -> accepted alternatives, keyed by SDI table.
#
# The canonical name on the left is what engines use. Alternatives on the right
# are renamed to it on read. Order matters only in that the first alternative
# actually present wins.
COLUMN_ALIASES: Dict[str, Dict[str, tuple]] = {
    "transit.intervals": {
        # RouteLab export writes "interval_name"; the external export tool
        # writes "name". Canonical is "name".
        "name": ("interval_name", "interval_label", "label"),
        "start_time": ("interval_start", "start", "from_time"),
        "end_time": ("interval_end", "end", "to_time"),
        "observer_id": ("observer_interval_id",),
    },
}


def normalise_columns(df: Optional[pd.DataFrame], table: str,
                      log=None) -> Optional[pd.DataFrame]:
    """Rename known column variants to their canonical names.

    Only renames when the canonical column is absent, so a file that already
    uses the canonical spelling is never disturbed, and a file that happens to
    carry both keeps the canonical one.

    Returns the frame unchanged when the table has no registered aliases, so
    adding a new table to the analytics costs nothing until it needs one.
    """
    if df is None or not isinstance(df, pd.DataFrame) or df.empty:
        return df

    aliases = COLUMN_ALIASES.get(table)
    if not aliases:
        return df

    renames = {}
    for canonical, alternatives in aliases.items():
        if canonical in df.columns:
            continue
        for alternative in alternatives:
            if alternative in df.columns:
                renames[alternative] = canonical
                break

    if not renames:
        return df

    if log is not None:
        described = ", ".join(f"{old} to {new}" for old, new in renames.items())
        log(f"{table}: renamed {described} to match the expected schema.")
    return df.rename(columns=renames)
