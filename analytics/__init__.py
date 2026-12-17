"""tfc_tools.analytics

The "03 Analytics" division of TfC Tools.

Structure
---------
core/     the analysis foundation: cached SDI context, the AnalysisResult
          output contract, shared temporal scaling, confidence flags
export/   the renderers: GeoPackage, Excel workbook, HTML report, plus the
          TfC brand constants and the chart specifications they share
<name>/   one folder per analytic, each with engine.py (pure Python, testable
          outside QGIS) and algorithm.py (the QGIS Processing wrapper)

Adding an analytic means writing one engine that returns an AnalysisResult and
one thin algorithm wrapper. It then gets all three output formats, the source
selector, provenance and confidence reporting for free.
"""
