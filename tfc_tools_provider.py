# -*- coding: utf-8 -*-

"""
/***************************************************************************
 TfCTools
                                 A QGIS plugin
 A suite of Transport for Cairo tools: RouteLab to SDI migration, GIS2GTFS,
 and the Analytics suite.
                              -------------------
        begin                : 2025-08-28
        copyright            : (C) 2025 by Transport for Cairo
        email                : info@transportforcairo.com
 ***************************************************************************/

/***************************************************************************
 *                                                                         *
 *   This program is free software; you can redistribute it and/or modify  *
 *   it under the terms of the GNU General Public License as published by  *
 *   the Free Software Foundation; either version 2 of the License, or     *
 *   (at your option) any later version.                                   *
 *                                                                         *
 ***************************************************************************/
"""

__author__ = 'Transport for Cairo'
__date__ = '2025-08-28'
__copyright__ = '(C) 2025 by Transport for Cairo'

# This will get replaced with a git SHA1 when you do a git archive

__revision__ = '$Format:%H$'

import os

from qgis.core import QgsProcessingProvider
from qgis.PyQt.QtGui import QIcon
from qgis.PyQt.QtCore import QCoreApplication

# ---- 01 RouteLab Tools -----------------------------------------------------
from .rl2sdi.rl2sdi_algorithm import RL2SDIAlgorithm
from .rl2sdi.export_routelab_to_gpkg_algorithm import ExportRouteLabToGeoPackageAlgorithm
from .sdi_tools.export_sdi_to_gpkg_algorithm import ExportSDIToGeoPackageAlgorithm

# ---- 02 GIS Tools ----------------------------------------------------------
from .gis2gtfs.gis2gtfs_algorithm import GIS2GTFSAlgorithm
from .sdi_tools.refresh_sdi_derived_algorithm import RefreshSDIDerivedLayersAlgorithm

# ---- 03 Analytics ----------------------------------------------------------
# The two existing analysis tools keep their current module locations, so
# nothing inside them has to change. Only their group() label moves them into
# the new division. The new V3 analytics live under the analytics/ package.
from .revenue_estimator.revenue_estimator_algorithm import RevenueEstimatorAlgorithm
from .vehicle_passenger_flow.vehicle_passenger_flow_algorithm import VehiclePassengerFlowAlgorithm
from .analytics.speed_delay.algorithm import SpeedDelayAlgorithm
from .analytics.headway_regularity.algorithm import HeadwayRegularityAlgorithm
from .analytics.interchange_hubs.algorithm import InterchangeHubsAlgorithm


class TfCToolsProvider(QgsProcessingProvider):
    """Processing provider for the whole TfC Tools suite.

    The toolbox tree is controlled by each algorithm's group() and groupId().
    As of V3 there are three divisions:

        01 RouteLab Tools  (groupId "rl_tools")   — survey data migration
        02 GIS Tools       (groupId "gis_tools")  — GTFS and SDI maintenance
        03 Analytics       (groupId "analytics")  — analysis and reporting

    Note that moving an algorithm between groups does NOT change its unique id,
    which is provider id + name() — for example "tfc_tools:revenue_estimator".
    Saved models, scripts and processing.run() calls therefore keep working
    across this change.
    """

    def __init__(self):
        QgsProcessingProvider.__init__(self)

    def unload(self):
        """Tear-down hook. Nothing to release."""
        pass

    def id(self):
        """Stable, lowercase, no spaces or hyphens. Do not localise."""
        return 'tfc_tools'

    def name(self):
        """Label shown at the top level of the Processing Toolbox."""
        return self.tr('TfC Tools')

    def longName(self):
        return self.name()

    def icon(self):
        icon_path = os.path.join(os.path.dirname(__file__), "icons",
                                 "TfC-tools-icon.svg")
        return QIcon(icon_path)

    def loadAlgorithms(self):
        """Register every algorithm. Grouping is handled by each algorithm."""
        # 01 RouteLab Tools
        self.addAlgorithm(RL2SDIAlgorithm())
        self.addAlgorithm(ExportRouteLabToGeoPackageAlgorithm())
        self.addAlgorithm(ExportSDIToGeoPackageAlgorithm())

        # 02 GIS Tools
        self.addAlgorithm(GIS2GTFSAlgorithm())
        self.addAlgorithm(RefreshSDIDerivedLayersAlgorithm())

        # 03 Analytics
        self.addAlgorithm(RevenueEstimatorAlgorithm())
        self.addAlgorithm(VehiclePassengerFlowAlgorithm())
        self.addAlgorithm(SpeedDelayAlgorithm())
        self.addAlgorithm(HeadwayRegularityAlgorithm())
        self.addAlgorithm(InterchangeHubsAlgorithm())

    def tr(self, string):
        return QCoreApplication.translate("TfCToolsProvider", string)
