# -*- coding: utf-8 -*-
# Copyright (C) 2026 The MGWR_QGIS authors
# SPDX-License-Identifier: GPL-2.0-or-later
#
# This program is free software; you can redistribute it and/or modify it
# under the terms of the GNU General Public License as published by the Free
# Software Foundation; either version 2 of the License, or (at your option)
# any later version.
"""MGWR 多尺度地理加权回归 —— QGIS 插件入口。"""


def classFactory(iface):  # noqa: N802  (QGIS 规定的函数名)
    from .plugin import MGWRPlugin
    return MGWRPlugin(iface)
