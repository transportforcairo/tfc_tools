"""tfc_tools.analytics.core.quality

Helpers for populating the QualityFlags block on an AnalysisResult.

The principle: every number TfC publishes should be able to say how it was
produced and how many observations sit behind it. transit_od_stats already
carries `calc_method` and `n_samples`; this module generalises that so all
analytics report confidence in the same shape and the exporters can print a
uniform statement under every table, chart and map.
"""

from __future__ import annotations

from typing import Dict, Optional

import pandas as pd

from .result import QualityFlags


# Human-readable labels for the calc_method values transit_od_stats emits.
# Used in report captions so a client does not have to decode "tier2".
METHOD_LABELS = {
    "calculated": "measured directly from onboard surveys",
    "interpolated_trip": "interpolated from neighbouring segments on the same trip",
    "interpolated_interval": "interpolated from the same segment in other intervals",
    "interpolated_network": "estimated from network-wide averages",
}


def method_counts(df: pd.DataFrame, column: str = "calc_method") -> Dict[str, int]:
    """Count rows by estimation method.

    Returns an empty dict when the column is absent, which QualityFlags reads as
    "not tracked" rather than "nothing was imputed".
    """
    if df is None or df.empty or column not in df.columns:
        return {}
    counts = df[column].astype(str).value_counts().to_dict()
    return {str(k): int(v) for k, v in counts.items()}


def build_quality(
    output_df: Optional[pd.DataFrame] = None,
    input_rows: int = 0,
    method_column: str = "calc_method",
    source_df: Optional[pd.DataFrame] = None,
    warnings: Optional[list] = None,
) -> QualityFlags:
    """Assemble a QualityFlags block.

    Parameters
    ----------
    output_df
        The main result table, used for the output row count.
    input_rows
        How many source observations were read before aggregation.
    source_df
        Frame carrying the calc_method column. Defaults to output_df when the
        method column survived aggregation.
    """
    n_out = 0 if output_df is None else int(len(output_df))
    frame_for_methods = source_df if source_df is not None else output_df
    return QualityFlags(
        n_input_rows=int(input_rows),
        n_output_rows=n_out,
        method_counts=method_counts(frame_for_methods, method_column),
        warnings=list(warnings or []),
    )


def describe_methods(counts: Dict[str, int]) -> str:
    """Turn method counts into a readable sentence for a report caption.

    Example output:
        "Of 985 segments, 812 were measured directly from onboard surveys and
        173 were interpolated from neighbouring segments on the same trip."
    """
    if not counts:
        return ""
    total = sum(counts.values())
    ordered = sorted(counts.items(), key=lambda kv: -kv[1])
    clauses = [
        f"{count:,} were {METHOD_LABELS.get(method, method)}"
        for method, count in ordered
    ]
    if len(clauses) == 1:
        body = clauses[0]
    else:
        body = ", ".join(clauses[:-1]) + " and " + clauses[-1]
    return f"Of {total:,} rows, {body}."
