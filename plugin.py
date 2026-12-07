# -*- coding: utf-8 -*-
# Copyright (C) 2026 The MGWR_QGIS authors
# SPDX-License-Identifier: GPL-2.0-or-later
#
# This program is free software; you can redistribute it and/or modify it
# under the terms of the GNU General Public License as published by the Free
# Software Foundation; either version 2 of the License, or (at your option)
# any later version.
"""plugin.py —— 插件入口：注册工具箱算法、工具栏按钮与菜单项。"""

from qgis.PyQt import QtGui, QtWidgets
from qgis.PyQt.QtGui import QIcon
from qgis.core import QgsApplication

from .plugin_utils import plugin_icon

# QAction lives in QtGui on Qt6 (QGIS 4) and in QtWidgets on Qt5 (QGIS 3).
# Resolve it dynamically so that neither import is hard-coded to the wrong module.
QAction = getattr(QtGui, "QAction", None)
if QAction is None:
    QAction = getattr(QtWidgets, "QAction")


class MGWRPlugin(object):

    def __init__(self, iface):
        self.iface = iface
        self.provider = None
        self.action = None
        self.toolbar = None

    # ------------------------------------------------------------------
    def initGui(self):
        from .alg.provider import MGWRProvider

        self.provider = MGWRProvider()
        QgsApplication.processingRegistry().addProvider(self.provider)

        icon = plugin_icon()
        if icon.isNull():
            icon = QIcon()
        self.action = QAction(icon, "MGWR 多尺度地理加权回归", self.iface.mainWindow())
        self.action.setObjectName("mgwrRunAction")
        self.action.setStatusTip("对图层做 MGWR / GWR 局部回归，输出局部系数与诊断报告")
        self.action.triggered.connect(self.run)

        self.toolbar = self.iface.addToolBar("MGWR")
        self.toolbar.setObjectName("mgwrToolBar")
        self.toolbar.addAction(self.action)
        self.iface.addPluginToMenu("&MGWR 多尺度地理加权回归", self.action)

    def unload(self):
        if self.action is not None:
            self.iface.removePluginMenu("&MGWR 多尺度地理加权回归", self.action)
        if self.toolbar is not None:
            self.toolbar.removeAction(self.action)
            self.iface.mainWindow().removeToolBar(self.toolbar)
            self.toolbar.deleteLater()
            self.toolbar = None
        if self.provider is not None:
            QgsApplication.processingRegistry().removeProvider(self.provider)
            self.provider = None
        self.action = None

    # ------------------------------------------------------------------
    def run(self):
        """打开算法对话框（走 Processing 框架，参数界面自动生成）。"""
        try:
            import processing
            processing.execAlgorithmDialog("mgwr:mgwr_regression")
        except Exception:
            # 少数环境（如 Processing 未启用）时给出明确提示
            from qgis.PyQt.QtWidgets import QMessageBox
            QMessageBox.warning(
                self.iface.mainWindow(), "MGWR",
                "无法打开算法对话框，请先在“插件 → 管理并安装插件”中启用 "
                "Processing（处理）插件，再从“处理工具箱 → MGWR 多尺度地理加权回归”运行。")
