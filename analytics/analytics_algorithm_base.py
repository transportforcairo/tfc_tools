"""tfc_tools.analytics.analytics_algorithm_base

Shared QGIS Processing base class for every tool in the "03 Analytics" group.

It provides, once, what all analytics need:
  * the PostGIS / GeoPackage source selector, using the existing
    SDISourceToggleWidgetWrapper so the dialog behaves exactly like the other
    TfC tools,
  * the output folder,
  * the output-format multi-select (GeoPackage / XLSX / HTML) and the
    "embed spreadsheet in report" switch,
  * validation of the chosen source before the algorithm runs,
  * group() returning "03 Analytics".

A concrete analytic therefore needs only its name, its help text, its own
specific parameters, and a call into its engine.
"""

from __future__ import annotations

import os

from qgis.PyQt.QtCore import QCoreApplication
from qgis.PyQt.QtGui import QIcon
from qgis.core import (
    QgsProcessingAlgorithm,
    QgsProcessingParameterBoolean,
    QgsProcessingParameterEnum,
    QgsProcessingParameterFile,
    QgsProcessingParameterFolderDestination,
    QgsProcessingParameterProviderConnection,
)

from ..tfc_tools_common.deps import ensure_deps
from ..tfc_tools_common.sdi_io import SDISource
from ..tfc_tools_common.sdi_source_toggle_wrapper import SDISourceToggleWidgetWrapper
from .core.context import AnalysisContext
from .export.writers import write_result


# Index positions of the output-format enum. Kept as constants so the algorithms
# and the writers never disagree about the ordering.
FORMAT_OPTIONS = ["GeoPackage (.gpkg)", "Excel workbook (.xlsx)", "HTML report"]
FORMAT_KEYS = ["gpkg", "xlsx", "html"]


def icon_path(*parts) -> str:
    """Resolve a path inside the plugin's icons folder."""
    here = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    return os.path.join(here, "icons", *parts)


class TfCAnalyticsAlgorithmBase(QgsProcessingAlgorithm):
    """Base class for TfC Tools analytics algorithms."""

    # Shared parameter names.
    SDI_SOURCE = "SDI_SOURCE"
    SDI_CONNECTION = "SDI_CONNECTION"
    SDI_GPKG = "SDI_GPKG"
    OUTPUT_FOLDER = "OUTPUT_FOLDER"
    OUTPUT_FORMATS = "OUTPUT_FORMATS"
    EMBED_XLSX = "EMBED_XLSX"

    # ---- identity ----------------------------------------------------------

    def tr(self, string: str) -> str:
        return QCoreApplication.translate(self.__class__.__name__, string)

    def group(self):
        # The new third division. Revenue Estimator and Vehicle and Passenger
        # Flow move here alongside every analytic added in V3.
        return self.tr("03 Analytics")

    def groupId(self):
        return "analytics"

    # Every tool in the Analytics group shares one icon. Defined here rather
    # than repeated per algorithm, so a future icon change is a one-line edit.
    ICON_FILE = "Analytics-icon.svg"

    def icon(self):
        return QIcon(icon_path(self.ICON_FILE))

    def svgIconPath(self):
        return icon_path(self.ICON_FILE)

    # ---- parameters --------------------------------------------------------

    def add_common_parameters(self, default_formats=(0, 2)):
        """Add the source selector, output folder and format controls.

        Call this first from initAlgorithm(), then add the analytic's own
        parameters, so the dialog reads source -> options -> outputs.

        `default_formats` selects GeoPackage and HTML by default: the
        GeoPackage because it is what makes the result usable back in QGIS, and
        the report because it is the shareable deliverable. The workbook is one
        click away for anyone who wants the numbers.
        """
        source_param = QgsProcessingParameterEnum(
            self.SDI_SOURCE,
            self.tr("SDI source"),
            options=[self.tr("PostGIS SDI connection"),
                     self.tr("GeoPackage file")],
            defaultValue=1,
        )
        # Grey out whichever input does not apply to the chosen source, the
        # same behaviour as the existing RouteLab and GIS tools.
        source_param.setMetadata({
            "widget_wrapper": {
                "class": SDISourceToggleWidgetWrapper,
                "enable_map": {
                    "0": [self.SDI_CONNECTION],
                    "1": [self.SDI_GPKG],
                },
            }
        })
        self.addParameter(source_param)

        self.addParameter(QgsProcessingParameterProviderConnection(
            self.SDI_CONNECTION,
            self.tr("PostGIS connection"),
            "postgres",
            optional=True,
        ))

        self.addParameter(QgsProcessingParameterFile(
            self.SDI_GPKG,
            self.tr("SDI GeoPackage"),
            behavior=QgsProcessingParameterFile.Behavior.File,
            fileFilter="GeoPackage (*.gpkg)",
            optional=True,
        ))

        formats_param = QgsProcessingParameterEnum(
            self.OUTPUT_FORMATS,
            self.tr("Output formats"),
            options=FORMAT_OPTIONS,
            allowMultiple=True,
            defaultValue=list(default_formats),
        )
        self.addParameter(formats_param)

        self.addParameter(QgsProcessingParameterBoolean(
            self.EMBED_XLSX,
            self.tr("Embed the spreadsheet inside the HTML report"),
            defaultValue=True,
        ))

        self.addParameter(QgsProcessingParameterFolderDestination(
            self.OUTPUT_FOLDER,
            self.tr("Output folder"),
        ))

    # ---- validation --------------------------------------------------------

    def checkParameterValues(self, parameters, context):
        """Fail early, in the dialog, rather than part-way through a long run."""
        source_mode = self.parameterAsEnum(parameters, self.SDI_SOURCE, context)

        if source_mode == 0:
            conn = self.parameterAsConnectionName(parameters,
                                                  self.SDI_CONNECTION, context)
            if not conn:
                return (False, self.tr("Select a PostGIS connection."))
        else:
            gpkg = self.parameterAsFile(parameters, self.SDI_GPKG, context)
            if not gpkg:
                return (False, self.tr("Select an SDI GeoPackage."))
            if not os.path.exists(gpkg):
                return (False, self.tr("The selected GeoPackage does not exist."))
            if not gpkg.lower().endswith(".gpkg"):
                return (False, self.tr("The selected file is not a .gpkg GeoPackage."))

        formats = self.parameterAsEnums(parameters, self.OUTPUT_FORMATS, context)
        if not formats:
            return (False, self.tr("Select at least one output format."))

        return super().checkParameterValues(parameters, context)

    # ---- shared run plumbing ----------------------------------------------

    def build_context(self, parameters, context, feedback) -> AnalysisContext:
        """Turn the dialog's source parameters into a cached AnalysisContext."""
        source_mode = self.parameterAsEnum(parameters, self.SDI_SOURCE, context)
        if source_mode == 0:
            source = SDISource(
                mode="postgres",
                conn_name=self.parameterAsConnectionName(
                    parameters, self.SDI_CONNECTION, context),
            )
        else:
            source = SDISource(
                mode="gpkg",
                gpkg_path=self.parameterAsFile(parameters, self.SDI_GPKG, context),
            )
        return AnalysisContext(source, feedback=feedback)

    def selected_formats(self, parameters, context):
        """Map the enum selection to writer keys."""
        indices = self.parameterAsEnums(parameters, self.OUTPUT_FORMATS, context)
        return [FORMAT_KEYS[i] for i in indices if 0 <= i < len(FORMAT_KEYS)]

    def finish(self, result, parameters, context, feedback):
        """Write the result in the requested formats and report the outputs.

        Every analytic ends by calling this, so output behaviour is identical
        across the whole group.
        """
        output_folder = self.parameterAsString(parameters, self.OUTPUT_FOLDER,
                                               context)
        formats = self.selected_formats(parameters, context)
        embed = self.parameterAsBool(parameters, self.EMBED_XLSX, context)

        written = write_result(result, output_folder, formats,
                               embed_xlsx=embed, feedback=feedback)

        # Log the confidence statement so it appears in the Processing log even
        # when only a GeoPackage was requested.
        feedback.pushInfo("")
        feedback.pushInfo(f"{result.title}: {result.quality.statement()}")
        for note in result.notes:
            feedback.pushInfo(f"  {note}")

        outputs = {"OUTPUT_FOLDER": output_folder}
        if "gpkg" in written:
            outputs["OUTPUT_GPKG"] = written["gpkg"]
        if "xlsx" in written:
            outputs["OUTPUT_XLSX"] = written["xlsx"]
        if "html" in written:
            outputs["OUTPUT_HTML"] = written["html"]
        return outputs

    def prepare_run(self):
        """Install the vendored dependencies before touching the database."""
        ensure_deps(show_ui=True)
