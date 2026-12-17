"""tfc_tools.analytics.core.result

THE OUTPUT CONTRACT.

Every analytic in the "03 Analytics" group returns exactly one AnalysisResult.
The exporters (GeoPackage / XLSX / HTML) consume ONLY this object — they never
know which analytic produced it. That is the whole point: add a new analytic and
it gets all three output formats for free; add a new exporter (GeoParquet, PDF)
and every existing analytic gains it for free.

Design rules
------------
* `tables`  — plain pandas DataFrames. Non-spatial results.
* `layers`  — GeoDataFrames. Written to the GeoPackage and styled in QGIS.
* `charts`  — chart SPECIFICATIONS (see export/charts.py), never rendered images.
              The renderer decides how to draw them: SVG in the HTML report,
              native Excel chart objects in the workbook.
* `metadata`— what was run, with which parameters, against which source, when.
              This is what makes a result reproducible six months later.
* `quality` — how much of the result is measured vs imputed, and how many
              observations sit behind it. Every TfC output should be able to
              state its own confidence; making that structural rather than
              something an analyst remembers to add is the point.
* `notes`   — caption / narrative lines, written in TfC house style
              (sentence case, UK English, no contractions).

Nothing here imports QGIS or geopandas at module level beyond what is needed,
so this module is testable in a plain Python session outside QGIS.
"""

from __future__ import annotations

import datetime as _dt
from dataclasses import dataclass, field
from typing import Any, Dict, List, Optional

import pandas as pd


# Bumped whenever the contract itself changes shape, so an old GeoPackage can be
# identified. Not the same as the plugin version.
CONTRACT_VERSION = "1.0"


@dataclass
class QualityFlags:
    """Confidence and provenance for one analytic.

    `method_counts` generalises what transit_od_stats.calc_method already does:
    a mapping of method label -> number of rows produced by that method, e.g.
    {"calculated": 812, "interpolated_trip": 140, "interpolated_interval": 33}.

    The exporters turn this into a one-line confidence statement printed under
    every table, chart and map. Do not leave it empty.
    """

    n_input_rows: int = 0
    n_output_rows: int = 0
    method_counts: Dict[str, int] = field(default_factory=dict)
    warnings: List[str] = field(default_factory=list)

    def measured_share(self) -> Optional[float]:
        """Fraction of output rows derived from directly measured observations.

        Returns None when the analytic did not report method counts, so the
        caller can distinguish "no imputation happened" from "not tracked".
        """
        if not self.method_counts:
            return None
        total = sum(self.method_counts.values())
        if total <= 0:
            return None
        # "calculated" is the label transit_od_stats uses for Tier 1 (directly
        # observed). Anything else is some tier of estimation.
        return float(self.method_counts.get("calculated", 0)) / float(total)

    def statement(self) -> str:
        """One sentence, TfC house style, describing the confidence of a result."""
        share = self.measured_share()
        parts = [f"{self.n_output_rows:,} rows produced"]
        if self.n_input_rows:
            parts.append(f"from {self.n_input_rows:,} input observations")
        if share is not None:
            parts.append(f"of which {share * 100:.1f}% derive from direct measurement")
        return ", ".join(parts) + "."

    def to_frame(self) -> pd.DataFrame:
        """Tabular form, written into the GeoPackage and the workbook."""
        rows = [
            {"item": "input rows", "value": self.n_input_rows},
            {"item": "output rows", "value": self.n_output_rows},
        ]
        for method, count in sorted(self.method_counts.items()):
            rows.append({"item": f"method: {method}", "value": count})
        for i, warning in enumerate(self.warnings, start=1):
            rows.append({"item": f"warning {i}", "value": warning})
        return pd.DataFrame(rows)


@dataclass
class AnalysisResult:
    """The single object every analytic returns.

    Parameters
    ----------
    id
        Stable machine identifier, e.g. "speed_delay". Used as a filename stem
        and as the GeoPackage layer-name prefix, so keep it lowercase with
        underscores only.
    title
        Human-readable heading, sentence case, e.g. "Commercial speed and delay".
    """

    id: str
    title: str
    tables: Dict[str, pd.DataFrame] = field(default_factory=dict)
    layers: Dict[str, Any] = field(default_factory=dict)  # name -> GeoDataFrame
    charts: List[Any] = field(default_factory=list)       # ChartSpec objects
    metadata: Dict[str, Any] = field(default_factory=dict)
    quality: QualityFlags = field(default_factory=QualityFlags)
    notes: List[str] = field(default_factory=list)
    # Documentation for the output tables, keyed by table name:
    #   {"route_summary": {"_intro": "one sentence about the table",
    #                      "column_name": "what it means and where it comes from"}}
    # The HTML writer renders this as a collapsible field guide under the table.
    # A reader should never have to guess what a column means or which SDI table
    # it came from, and the answer belongs next to the numbers rather than in a
    # separate document that will drift.
    table_docs: Dict[str, Dict[str, str]] = field(default_factory=dict)
    # An optional "how to read this report" block, rendered near the top, before
    # any figure. Where an analytic classifies results into named bands, the
    # reader needs the thresholds and their justification before the first
    # coloured figure rather than buried in a field guide at the bottom.
    # Keys: "title", "body" (HTML), "rows" (list of {"label","colour","detail"}),
    # "sources" (list of HTML strings).
    method_note: Dict[str, Any] = field(default_factory=dict)

    def stamp(self, source_description: str, parameters: Dict[str, Any],
              plugin_version: str = "3.0") -> "AnalysisResult":
        """Record provenance. Call this once at the end of every engine run.

        Keeping this in one place means every analytic reports provenance the
        same way, and the HTML report can print a uniform footer.
        """
        self.metadata.update({
            "analysis_id": self.id,
            "analysis_title": self.title,
            "source": source_description,
            "parameters": parameters,
            "run_at": _dt.datetime.now().strftime("%Y-%m-%d %H:%M:%S"),
            "plugin_version": plugin_version,
            "contract_version": CONTRACT_VERSION,
        })
        return self

    def metadata_frame(self) -> pd.DataFrame:
        """Flatten metadata to a two-column table for writing out.

        Nested parameter dicts are flattened to "parameters.max_speed_kph" style
        keys so the result stays a flat, readable table in Excel.
        """
        rows = []
        for key, value in self.metadata.items():
            if isinstance(value, dict):
                for sub_key, sub_value in value.items():
                    rows.append({"item": f"{key}.{sub_key}", "value": str(sub_value)})
            else:
                rows.append({"item": key, "value": str(value)})
        return pd.DataFrame(rows)

    def is_empty(self) -> bool:
        """True when the analytic produced nothing worth exporting.

        Engines should still return a stamped result rather than raising, so the
        umbrella report tool can note "no data" for one section and carry on
        with the rest instead of aborting the whole run.
        """
        has_tables = any(not df.empty for df in self.tables.values())
        has_layers = any(len(gdf) > 0 for gdf in self.layers.values())
        return not (has_tables or has_layers)
