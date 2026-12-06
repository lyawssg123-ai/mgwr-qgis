# -*- coding: utf-8 -*-
# Copyright (C) 2026 The MGWR_QGIS authors
# SPDX-License-Identifier: GPL-2.0-or-later
#
# This program is free software; you can redistribute it and/or modify it
# under the terms of the GNU General Public License as published by the Free
# Software Foundation; either version 2 of the License, or (at your option)
# any later version.
"""plugin_utils.py —— 插件路径与图标的小工具。"""

import os

from qgis.PyQt.QtGui import QIcon


def plugin_dir():
    return os.path.dirname(os.path.abspath(__file__))


def plugin_icon():
    path = os.path.join(plugin_dir(), "icons", "mgwr.svg")
    if os.path.isfile(path):
        return QIcon(path)
    return QIcon()
