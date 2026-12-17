"""tfc_tools.analytics.speed_delay.algorithm

QGIS Processing wrapper for the commercial speed and delay analytic.

All of the dialog plumbing - source selector, output folder, output formats -
comes from TfCAnalyticsAlgorithmBase, so this file only declares what is
specific to this analysis.
"""

from __future__ import annotations

from qgis.core import (
    QgsProcessingParameterBoolean,
    QgsProcessingParameterEnum,
    QgsProcessingParameterNumber,
)

from ..analytics_algorithm_base import TfCAnalyticsAlgorithmBase
from ..core.labels import LABEL_FIELD_KEYS, LABEL_FIELD_OPTIONS
from .engine import SpeedDelayConfig, SpeedDelayEngine


class SpeedDelayAlgorithm(TfCAnalyticsAlgorithmBase):
    """Where and when does the network slow down."""

    ROUTE_LABEL_FIELD = "ROUTE_LABEL_FIELD"
    MAX_SPEED = "MAX_SPEED"
    MIN_SPEED = "MIN_SPEED"
    INCLUDE_IMPUTED = "INCLUDE_IMPUTED"
    SLOWEST_N = "SLOWEST_N"
    MIN_SEGMENTS_PER_CELL = "MIN_SEGMENTS_PER_CELL"

    def name(self):
        # Stable machine id. Changing this breaks saved models, so it is fixed.
        return "speed_delay"

    def displayName(self):
        return self.tr("Commercial Speed and Delay")

    def createInstance(self):
        return SpeedDelayAlgorithm()

    def shortHelpString(self):
        return self.tr(
            "<p>Calculates commercial speed by network segment, time of day and "
            "vehicle type, and identifies where running time is lost.</p>"
            "<p><b>Inputs.</b> Reads <code>transit_od_stats</code>, "
            "<code>transit_trip_stops_sequence</code>, "
            "<code>transit_trips_view</code> and <code>transit_intervals</code>. "
            "No additional survey data is required.</p>"
            "<p><b>Outputs.</b></p><ul>"
            "<li><b>segments</b> - a styled line layer, one feature per segment "
            "and interval, coloured by speed</li>"
            "<li><b>route_summary</b> - mean segment speed and end-to-end route "
            "speed per route and direction</li>"
            "<li><b>slowest_segments</b> - segments ranked by excess running "
            "time relative to the network mean</li>"
            "<li><b>route_interval_speed</b> - a route by interval speed matrix</li>"
            "</ul>"
            "<p><b>Route names.</b> Routes are named from "
            "<code>transit_trips_view</code>. The automatic setting prefers "
            "<code>route_long</code>, which holds the origin-to-destination "
            "service name. <code>route_short</code> often holds the mode "
            "instead, which would collapse every service into one row.</p>"
            "<p><b>On averaging.</b> Aggregate speeds are arithmetic means of "
            "the constituent segment speeds. The route summary also reports "
            "<code>route_speed_kph</code>, which is total distance divided by "
            "total running time - the route's end-to-end speed, comparable with "
            "a timetable. A large gap between the two indicates that time is "
            "lost in a few poor segments rather than uniformly along the route.</p>"
            "<p><b>Confidence.</b> <code>transit_od_stats</code> flags whether "
            "each segment duration was measured or interpolated. The share of "
            "each is reported in the log, the report and the quality table.</p>"
        )

    def initAlgorithm(self, config=None):
        # Source, formats and output folder.
        self.add_common_parameters()

        # Which column of transit_trips_view names a route in the outputs.
        # Automatic prefers route_long, because route_short usually carries the
        # mode ("Daladala") rather than the service.
        self.addParameter(QgsProcessingParameterEnum(
            self.ROUTE_LABEL_FIELD,
            self.tr("Route name field"),
            options=LABEL_FIELD_OPTIONS,
            defaultValue=0,
        ))

        # Analysis-specific parameters.
        self.addParameter(QgsProcessingParameterNumber(
            self.MAX_SPEED,
            self.tr("Maximum plausible segment speed (km/h)"),
            type=QgsProcessingParameterNumber.Type.Double,
            defaultValue=90.0, minValue=1.0, maxValue=200.0,
        ))
        self.addParameter(QgsProcessingParameterNumber(
            self.MIN_SPEED,
            self.tr("Minimum plausible segment speed (km/h)"),
            type=QgsProcessingParameterNumber.Type.Double,
            defaultValue=1.0, minValue=0.0, maxValue=30.0,
        ))
        self.addParameter(QgsProcessingParameterBoolean(
            self.INCLUDE_IMPUTED,
            self.tr("Include segments with interpolated durations"),
            defaultValue=True,
        ))
        self.addParameter(QgsProcessingParameterNumber(
            self.SLOWEST_N,
            self.tr("Number of slowest segments to list"),
            type=QgsProcessingParameterNumber.Type.Integer,
            defaultValue=20, minValue=5, maxValue=200,
        ))
        self.addParameter(QgsProcessingParameterNumber(
            self.MIN_SEGMENTS_PER_CELL,
            self.tr("Minimum segments required to report a route/interval cell"),
            type=QgsProcessingParameterNumber.Type.Integer,
            defaultValue=1, minValue=1, maxValue=50,
        ))

    def processAlgorithm(self, parameters, context, feedback):
        self.prepare_run()

        cfg = SpeedDelayConfig(
            route_label_field=LABEL_FIELD_KEYS[
                self.parameterAsEnum(parameters, self.ROUTE_LABEL_FIELD, context)],
            max_plausible_speed_kph=self.parameterAsDouble(
                parameters, self.MAX_SPEED, context),
            min_plausible_speed_kph=self.parameterAsDouble(
                parameters, self.MIN_SPEED, context),
            include_imputed=self.parameterAsBool(
                parameters, self.INCLUDE_IMPUTED, context),
            slowest_n=self.parameterAsInt(parameters, self.SLOWEST_N, context),
            min_segments_per_cell=self.parameterAsInt(
                parameters, self.MIN_SEGMENTS_PER_CELL, context),
        )

        ctx = self.build_context(parameters, context, feedback)
        feedback.pushInfo("Reading the SDI ...")
        result = SpeedDelayEngine(ctx, cfg).run()

        feedback.pushInfo("Writing outputs ...")
        return self.finish(result, parameters, context, feedback)
