"""tfc_tools.analytics.headway_regularity.algorithm

QGIS Processing wrapper for the headway regularity analytic.
"""

from __future__ import annotations

from qgis.core import (
    QgsProcessingParameterEnum,
    QgsProcessingParameterNumber,
)

from ..analytics_algorithm_base import TfCAnalyticsAlgorithmBase
from ..core.labels import LABEL_FIELD_KEYS, LABEL_FIELD_OPTIONS
from .engine import HeadwayRegularityConfig, HeadwayRegularityEngine


class HeadwayRegularityAlgorithm(TfCAnalyticsAlgorithmBase):
    """How dependable is the service, as distinct from how frequent it is."""

    ROUTE_LABEL_FIELD = "ROUTE_LABEL_FIELD"
    TIMESTAMP_FIELD = "TIMESTAMP_FIELD"
    MIN_HEADWAYS = "MIN_HEADWAYS"
    MAX_HEADWAY_MIN = "MAX_HEADWAY_MIN"
    MIN_HEADWAY_SEC = "MIN_HEADWAY_SEC"

    def name(self):
        return "headway_regularity"

    def displayName(self):
        return self.tr("Headway Regularity and Reliability")

    def createInstance(self):
        return HeadwayRegularityAlgorithm()

    def shortHelpString(self):
        return self.tr(
            "<p>Measures how dependable a service is, as distinct from how "
            "frequent it is, using the individual vehicle observations recorded "
            "during frequency surveys.</p>"
            "<p><b>Inputs.</b> Reads "
            "<code>raw_frequency_instance_observations</code>, where each row is "
            "one vehicle seen at the survey point. Successive departures within "
            "a survey session give real observed headways. "
            "<code>transit_trips_view</code> and <code>transit_intervals</code> "
            "supply names.</p>"
            "<p>This tool is not built on <code>avg_headway_sec</code> in "
            "<code>raw_frequency_instances</code>, which is a session average "
            "and therefore carries no spread. An older GeoPackage exported "
            "before the observations table was added will not work; re-export "
            "it or run against the PostGIS SDI.</p>"
            "<p><b>Measures.</b></p><ul>"
            "<li><b>Excess waiting time</b> — the minutes a passenger waits "
            "beyond what the same average headway would require if departures "
            "were evenly spaced. The headline figure, because it converts "
            "irregularity into passenger time.</li>"
            "<li><b>Coefficient of variation of headway</b> — standard "
            "deviation over mean, the standard diagnostic for regularity.</li>"
            "</ul>"
            "<p><b>Grading.</b> Bands are anchored on the benchmark for "
            "vehicles departing independently of one another, where the "
            "coefficient of variation is 1.0:</p><ul>"
            "<li>up to 0.50 — coordinated</li>"
            "<li>up to 0.75 — semi-coordinated</li>"
            "<li>up to 1.10 — random, that is indistinguishable from "
            "uncoordinated departures</li>"
            "<li>up to 1.50 — bunched</li>"
            "<li>above 1.50 — heavily bunched</li></ul>"
            "<p>Scheduled-transit thresholds are deliberately not used: they "
            "place every popular transport service in a single worst band and "
            "so cannot distinguish one route from another.</p>"
            "<p><b>Outputs.</b> A route summary, a breakdown by time of day, a "
            "route layer coloured by grade, and figures covering where "
            "irregularity occurs, what it costs passengers, and when it is "
            "worst.</p>"
        )

    def initAlgorithm(self, config=None):
        self.add_common_parameters()

        # Same route naming rule as every other analytic.
        self.addParameter(QgsProcessingParameterEnum(
            self.ROUTE_LABEL_FIELD,
            self.tr("Route name field"),
            options=LABEL_FIELD_OPTIONS,
            defaultValue=0,
        ))

        # Departure headway governs the service delivered downstream of the
        # survey point; arrival headway describes what a passenger waiting at
        # the survey point sees. These differ wherever terminal dwell is long.
        self.addParameter(QgsProcessingParameterEnum(
            self.TIMESTAMP_FIELD,
            self.tr("Measure headways between"),
            options=[self.tr("Vehicle departures (recommended)"),
                     self.tr("Vehicle arrivals")],
            defaultValue=0,
        ))

        self.addParameter(QgsProcessingParameterNumber(
            self.MIN_HEADWAYS,
            self.tr("Minimum observed headways required to grade a service"),
            type=QgsProcessingParameterNumber.Type.Integer,
            defaultValue=5, minValue=2, maxValue=100,
        ))
        self.addParameter(QgsProcessingParameterNumber(
            self.MAX_HEADWAY_MIN,
            self.tr("Maximum plausible observed headway (minutes)"),
            type=QgsProcessingParameterNumber.Type.Double,
            defaultValue=180.0, minValue=5.0, maxValue=1440.0,
        ))
        self.addParameter(QgsProcessingParameterNumber(
            self.MIN_HEADWAY_SEC,
            self.tr("Minimum plausible observed headway (seconds)"),
            type=QgsProcessingParameterNumber.Type.Double,
            defaultValue=0.0, minValue=0.0, maxValue=600.0,
        ))

    def processAlgorithm(self, parameters, context, feedback):
        self.prepare_run()

        cfg = HeadwayRegularityConfig(
            route_label_field=LABEL_FIELD_KEYS[
                self.parameterAsEnum(parameters, self.ROUTE_LABEL_FIELD, context)],
            timestamp_field=["departed_at", "arrived_at"][
                self.parameterAsEnum(parameters, self.TIMESTAMP_FIELD, context)],
            min_headways_to_grade=self.parameterAsInt(
                parameters, self.MIN_HEADWAYS, context),
            max_plausible_headway_min=self.parameterAsDouble(
                parameters, self.MAX_HEADWAY_MIN, context),
            min_plausible_headway_sec=self.parameterAsDouble(
                parameters, self.MIN_HEADWAY_SEC, context),
        )

        ctx = self.build_context(parameters, context, feedback)
        feedback.pushInfo("Reading the frequency survey observations ...")
        result = HeadwayRegularityEngine(ctx, cfg).run()

        feedback.pushInfo("Writing outputs ...")
        return self.finish(result, parameters, context, feedback)
