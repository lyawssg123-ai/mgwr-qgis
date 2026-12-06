# -*- coding: utf-8 -*-
# Copyright (C) 2026 The MGWR_QGIS authors
# SPDX-License-Identifier: GPL-2.0-or-later
#
# This program is free software; you can redistribute it and/or modify it
# under the terms of the GNU General Public License as published by the Free
# Software Foundation; either version 2 of the License, or (at your option)
# any later version.
"""与官方 mgwr 包对标（可选，需 pip install mgwr 且能下载 Georgia 示例数据）。

用法：
    python MGWR_QGIS/test/validate_against_mgwr.py

输出各项指标的官方值与本插件值及差异。没有 mgwr 环境时会自动跳过。
"""
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from core import mgwr_core as mc  # noqa: E402

try:
    from mgwr.gwr import GWR, MGWR
    from mgwr.sel_bw import Sel_BW
    import libpysal
except Exception as exc:  # pragma: no cover
    print("跳过：未安装 mgwr / libpysal（%s）" % exc)
    print("如需对标：pip install mgwr libpysal geopandas")
    raise SystemExit(0)


def load_georgia():
    path = libpysal.examples.get_path("GData_utm.csv")
    import pandas as pd
    df = pd.read_csv(path).dropna()
    coords = np.column_stack([df["X"], df["Y"]]).astype(float)
    y = df["PctBach"].values.astype(float)
    X = df[["PctRural", "PctPov", "PctBlack"]].values.astype(float)
    return coords, y, X


def main():
    coords, y, X = load_georgia()
    n = len(y)
    Xc = np.column_stack([np.ones(n), X])       # 本插件要求含截距列

    print("样本量 n = %d" % n)

    # ---------- GWR ----------
    print("\n[1] GWR 单带宽选择")
    bw_ref = Sel_BW(coords, y.reshape(-1, 1), X).search(criterion="AICc")
    bw_my = int(mc.select_bw(coords, y, Xc)[0])
    print("    官方 bw = %d ；本插件 bw = %d ；%s"
          % (bw_ref, bw_my, "一致" if int(bw_ref) == bw_my else "不一致"))

    g_ref = GWR(coords, y.reshape(-1, 1), X, bw_ref).fit()
    g_my = mc.gwr_fit(coords, y, Xc, bw_my)
    print("    tr(S)  官方 %.6f / 本插件 %.6f" % (g_ref.tr_S, g_my["tr_s"]))
    print("    AICc   官方 %.6f / 本插件 %.6f" % (g_ref.aicc, g_my["aicc"]))
    print("    R2     官方 %.6f / 本插件 %.6f" % (g_ref.R2, g_my["rsquared"]))
    print("    系数最大相对误差 %.2e"
          % np.nanmax(np.abs(g_ref.params - g_my["betas"])
                      / np.maximum(np.abs(g_ref.params), 1e-12)))

    # ---------- MGWR ----------
    print("\n[2] MGWR 多带宽")
    sel = Sel_BW(coords, y.reshape(-1, 1), X, multi=True)
    bws = sel.search(criterion="AICc")
    m_ref = MGWR(coords, y.reshape(-1, 1), X, sel).fit()
    m_my = mc.mgwr_fit(coords, y, Xc, inference="exact", bw_refit_iters=-1)
    print("    官方带宽 %s ；本插件带宽 %s"
          % ([int(b) for b in np.atleast_1d(bws)],
             [int(round(b)) for b in m_my["bws"]]))
    print("    官方 ENP %s" % np.round(np.atleast_1d(m_ref.ENP_j), 4))
    print("    本插件 ENP %s" % np.round(np.atleast_1d(m_my["enp_j"]), 4))
    print("    官方 tr(S) %.6f / 本插件 %.6f"
          % (m_ref.tr_S, m_my["tr_s"]))
    print("    官方 AICc %.6f / 本插件 %.6f"
          % (m_ref.aicc, m_my["aicc"]))
    print("    系数最大相对误差 %.2e"
          % np.nanmax(np.abs(m_ref.params - m_my["betas"])
                      / np.maximum(np.abs(m_ref.params), 1e-12)))


if __name__ == "__main__":
    main()


