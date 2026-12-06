# -*- coding: utf-8 -*-
# Copyright (C) 2026 The MGWR_QGIS authors
# SPDX-License-Identifier: GPL-2.0-or-later
#
# This program is free software; you can redistribute it and/or modify it
# under the terms of the GNU General Public License as published by the Free
# Software Foundation; either version 2 of the License, or (at your option)
# any later version.
"""provider.py —— 把 MGWR 算法注册到 QGIS 工具箱（Processing）中。"""

from qgis.core import QgsProcessingProvider

from ..plugin_utils import plugin_icon
from .mgwr_algorithm import MGWRAlgorithm


class MGWRProvider(QgsProcessingProvider):

    def id(self):
        return "mgwr"

    def name(self):
        return "MGWR 多尺度地理加权回归"

    def longDescription(self):
        return ("多尺度地理加权回归（Multiscale GWR）与地理加权回归（GWR），"
                "可为每个自变量单独估计空间带宽，功能对应 ArcGIS Pro 的 "
                "Multiscale Geographically Weighted Regression 工具。")

    def icon(self):
        return plugin_icon()

    def loadAlgorithms(self):
        self.addAlgorithm(MGWRAlgorithm())
