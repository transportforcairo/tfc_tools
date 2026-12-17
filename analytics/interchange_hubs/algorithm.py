"""tfc_tools.analytics.interchange_hubs.algorithm

QGIS Processing wrapper for the interchange hubs analytic.
"""

from __future__ import annotations

from qgis.core import (
    QgsProcessingParameterBoolean,
    QgsProcessingParameterEnum,
    QgsProcessingParameterNumber,
)

from ..analytics_algorithm_base import TfCAnalyticsAlgorithmBase
from ..core.labels import LABEL_FIELD_KEYS, LABEL_FIELD_OPTIONS
from .engine import InterchangeHubsConfig, InterchangeHubsEngine


class InterchangeHubsAlgorithm(TfCAnalyticsAlgorithmBase):
    """Where passengers change between services."""

    ROUTE_LABEL_FIELD = "ROUTE_LABEL_FIELD"
    CLUSTER_DISTANCE = "CLUSTER_DISTANCE"
    USE_TERMINALS = "USE_TERMINALS"
    TOP_N = "TOP_N"

    def name(self):
        return "interchange_hubs"

    def displayName(self):
        return self.tr("Interchange Hubs and Stop-level Service")

    def createInstance(self):
        return InterchangeHubsAlgorithm()

    def shortHelpString(self):
        return self.tr(
            "<p>Identifies where passengers can change between services, and "
            "how much service each of those places carries.</p>"
            "<p><b>Inputs.</b> Reads <code>transit_stops</code>, "
            "<code>transit_trip_stops_sequence</code>, "
            "<code>transit_trips_view</code> and "
            "<code>transit_trips_intervals</code>. Uses "
            "<code>transit_terminals</code> where present, and "
            "<code>raw_stops</code> for observed boardings and alightings.</p>"
            "<p><b>Clustering.</b> A stop is recorded once for each route "
            "alignment surveyed through it, so the same physical interchange "
            "appears several times in <code>transit_stops</code> at slightly "
            "different coordinates. Counting routes without merging them "
            "understates the largest interchanges. Stops within the clustering "
            "distance of one another are therefore treated as one node, and "
            "stops inside a terminal polygon, or within that distance of one, "
            "belong to the terminal.</p>"
            "<p>The default of 100 metres suits most cities, but a dense city "
            "centre may need a tighter value and a sprawling terminal apron a "
            "wider one. The distance used is stated in the report.</p>"
            "<p><b>Outputs.</b> A node layer sized by routes served and "
            "coloured by class, rankings by routes served and by observed "
            "boardings, and a node table with departures per hour, combined "
            "headway and the gender split of boardings where recorded.</p>"
            "<p><b>Limitation.</b> Routes served is degree centrality. The "
            "literature finds betweenness centrality a stronger predictor of "
            "transfer volume, but it needs a route graph rather than a stop "
            "list and is not computed here.</p>"
        )

    def initAlgorithm(self, config=None):
        self.add_common_parameters()

        self.addParameter(QgsProcessingParameterEnum(
            self.ROUTE_LABEL_FIELD,
            self.tr("Route name field"),
            options=LABEL_FIELD_OPTIONS,
            defaultValue=0,
        ))

        # The parameter that most changes the result, so it sits first among
        # the analysis options and is reported in the output.
        self.addParameter(QgsProcessingParameterNumber(
            self.CLUSTER_DISTANCE,
            self.tr("Clustering distance between stops (metres)"),
            type=QgsProcessingParameterNumber.Type.Double,
            defaultValue=100.0, minValue=0.0, maxValue=2000.0,
        ))
        self.addParameter(QgsProcessingParameterBoolean(
            self.USE_TERMINALS,
            self.tr("Group stops into terminals where terminal polygons exist"),
            defaultValue=True,
        ))
        self.addParameter(QgsProcessingParameterNumber(
            self.TOP_N,
            self.tr("Number of nodes to show in the ranked charts"),
            type=QgsProcessingParameterNumber.Type.Integer,
            defaultValue=20, minValue=5, maxValue=100,
        ))

    def processAlgorithm(self, parameters, context, feedback):
        self.prepare_run()

        cfg = InterchangeHubsConfig(
            route_label_field=LABEL_FIELD_KEYS[
                self.parameterAsEnum(parameters, self.ROUTE_LABEL_FIELD, context)],
            cluster_distance_m=self.parameterAsDouble(
                parameters, self.CLUSTER_DISTANCE, context),
            use_terminals=self.parameterAsBool(
                parameters, self.USE_TERMINALS, context),
            top_n=self.parameterAsInt(parameters, self.TOP_N, context),
        )

        ctx = self.build_context(parameters, context, feedback)
        feedback.pushInfo("Building interchange nodes ...")
        result = InterchangeHubsEngine(ctx, cfg).run()

        feedback.pushInfo("Writing outputs ...")
        return self.finish(result, parameters, context, feedback)
