# -*- coding: utf-8 -*-
# Copyright (C) 2026 The MGWR_QGIS authors
# SPDX-License-Identifier: GPL-2.0-or-later
#
# This program is free software; you can redistribute it and/or modify it
# under the terms of the GNU General Public License as published by the Free
# Software Foundation; either version 2 of the License, or (at your option)
# any later version.
"""
coef_maps.py —— 结果图层加载完成后，自动生成各变量的「系数专题图」。

为什么用后处理器而不是在 processAlgorithm 里建图层：
Processing 算法在后台线程执行，而往 QgsProject 里加图层、改渲染器必须在
主线程做。QgsProcessingLayerPostProcessorInterface.postProcessLayer() 正是
QGIS 为这个场景提供的官方钩子（图层加载完成后在主线程回调），因此这里把
出图逻辑挂在它上面，既安全又不会影响结果图层的写出。

每个变量生成一到两个只含几何与必要字段的内存图层，并套用渲染器：

* 系数分级图：10 分位分级填色，蓝—白—红发散色带（负—零—正），
  符合 MGWR 论文里局部系数图的惯例；
* 显著性分类图：按 FDR 校正后的 q 值与本地点系数符号分成
  「显著正 / 显著负 / 不显著」三类（即 LISA 式的三色图）。

所有渲染都做了降级处理：任何一步失败只提示警告，绝不中断主流程。
"""

from __future__ import annotations

import logging

from qgis.core import (
    QgsFeatureRequest,
    QgsFillSymbol,
    QgsGraduatedSymbolRenderer,
    QgsGradientColorRamp,
    QgsGradientStop,
    QgsLineSymbol,
    QgsMarkerSymbol,
    QgsProject,
    QgsRuleBasedRenderer,
    QgsSymbol,
    QgsWkbTypes,
)

try:  # QGIS >= 3.6 才有后处理器接口
    from qgis.core import QgsProcessingLayerPostProcessorInterface

    _HAS_PP = True
except ImportError:  # pragma: no cover
    QgsProcessingLayerPostProcessorInterface = object
    _HAS_PP = False

try:
    from qgis.core import QgsLayerTreeGroup
except ImportError:  # pragma: no cover
    QgsLayerTreeGroup = None

from qgis.PyQt.QtGui import QColor

_LOG = logging.getLogger(__name__)

# 正负系数发散色带：负（蓝）— 零（近白）— 正（红）
POS_COLOR = QColor(178, 24, 43)
NEG_COLOR = QColor(33, 102, 172)
MID_COLOR = QColor(247, 247, 247)
NEUTRAL_COLOR = QColor(200, 200, 200)
GROUP_NAME = "MGWR 系数专题图"

# 图层上限：n × 变量数超过这个量级就不再复制图层，避免大样本时把 QGIS 拖垮
MAX_COPY_FEATURES = 300000


def available():
    """当前 QGIS 是否支持后处理器（决定算法里是否挂出图钩子）。"""
    return _HAS_PP


class CoefMapPostProcessor(QgsProcessingLayerPostProcessorInterface):
    """
    在结果图层加载后，生成每个变量的系数分级图 / 显著性分类图。

    terms 为 [{"name": 变量名, "b": 系数字段名, "q": FDR q 值字段名}, ...]，
    mode 取 1（仅系数分级图）或 2（系数分级图 + 显著性分类图）。
    """

    def __init__(self, terms, mode=1, max_copies=MAX_COPY_FEATURES):
        try:
            super().__init__()
        except Exception as exc:  # pragma: no cover  SIP 接口可能没有 __init__
            _LOG.debug("后处理器基类初始化跳过：%s", exc)
        self._terms = list(terms or [])
        self._mode = int(mode)
        self._max_copies = int(max_copies)

    # ------------------------------------------------------------------
    def postProcessLayer(self, layer, context, feedback):
        try:
            self._apply(layer, feedback)
        except Exception as exc:  # 出图失败不影响算法结果
            if feedback is not None:
                feedback.pushWarning("系数专题图生成失败（结果图层不受影响）：%s" % exc)

    # ------------------------------------------------------------------
    def _apply(self, layer, feedback):
        if layer is None or not self._terms:
            return
        try:
            n = int(layer.featureCount())
        except Exception:
            n = -1
        if n == 0:
            return
        needed = (n if n > 0 else 1) * len(self._terms) * (2 if self._mode >= 2 else 1)
        if needed > self._max_copies:
            if feedback is not None:
                feedback.pushWarning(
                    "样本量较大（n=%d），已跳过多生成 %d 个系数专题图层以免占用过多内存；"
                    "结果图层里的字段完整，可自行按 b_* / q_* 字段做分级设色。"
                    % (max(n, 0), len(self._terms) * 2))
            return

        fields = layer.fields()
        group = None
        made = 0
        for term in self._terms:
            ib = fields.lookupField(term.get("b", ""))
            iq = fields.lookupField(term.get("q", "")) if term.get("q") else -1
            if ib < 0:
                continue
            idxs = [ib] + ([iq] if (self._mode >= 2 and iq >= 0) else [])
            mem = _materialize(layer, idxs, "系数：%s" % term.get("name", ""))
            if mem is None:
                continue
            _apply_graduated(mem, term.get("b"))
            group = _push(mem, group, feedback)
            made += 1
            if self._mode >= 2 and iq >= 0:
                mem2 = _materialize(layer, idxs, "显著性：%s" % term.get("name", ""))
                if mem2 is not None:
                    _apply_significance(mem2, term.get("b"), term.get("q"))
                    group = _push(mem2, group, feedback)
                    made += 1
        if made and feedback is not None:
            feedback.pushInfo(
                "已生成 %d 个系数专题图层，放在图层树的「%s」组里（上色方案：负=蓝、正=红；"
                "显著性分类按 FDR 校正后的 q<0.05 判定）。" % (made, GROUP_NAME))


# ======================================================================
# 内部工具
# ======================================================================
def _materialize(layer, idxs, name):
    """复制一个只含 geometry + 指定字段的内存图层（失败返回 None）。"""
    try:
        req = QgsFeatureRequest().setSubsetOfAttributes(idxs, layer.fields())
        mem = layer.materialize(req)
    except Exception:
        mem = None
    if mem is None:
        return None
    try:
        mem.setName(name)
    except Exception:
        return None
    return mem


def _push(mem, group, feedback):
    """把图层加入工程，并放进同名图层组（没有组则新建）。"""
    root = QgsProject.instance().layerTreeRoot()
    if group is None and QgsLayerTreeGroup is not None:
        try:
            group = QgsLayerTreeGroup(GROUP_NAME)
            root.insertChildNode(0, group)
        except Exception:
            group = None
    try:
        QgsProject.instance().addMapLayer(mem, False)
        if group is not None:
            group.addLayer(mem)
        else:
            root.addLayer(mem)
    except Exception as exc:
        if feedback is not None:
            feedback.pushWarning("图层「%s」加入工程失败：%s" % (mem.name(), exc))
    return group


def _ramp():
    """蓝—白—红发散色带，中间 0.5 处为近白，便于区分正负系数。"""
    try:
        return QgsGradientColorRamp(
            NEG_COLOR, POS_COLOR, False, [QgsGradientStop(0.5, MID_COLOR)])
    except Exception:  # pragma: no cover
        return QgsGradientColorRamp(NEG_COLOR, POS_COLOR)


def _apply_graduated(layer, field):
    """10 分位分级的发散色带渲染。"""
    if not field:
        return
    try:
        # 只用关键字参数：Qt5/Qt6 与其他版本 QGIS 的形参顺序差异都能兼容
        renderer = QgsGraduatedSymbolRenderer.createRenderer(
            layer, field, 10, mode=QgsGraduatedSymbolRenderer.Quantile,
            ramp=_ramp())
        if renderer is not None:
            layer.setRenderer(renderer)
            layer.triggerRepaint()
    except Exception as exc:
        _LOG.debug("系数分级渲染失败（字段 %s）：%s", field, exc)


def _symbol(layer, color, size=2.0):
    """按几何类型造一个纯色符号。"""
    try:
        gtype = layer.geometryType()
    except Exception:
        gtype = None
    # PyQt5 的几何类型可直接与 0/1 比较，PyQt6 必须比枚举成员，两种都兼容
    point = getattr(QgsWkbTypes, "PointGeometry", 0)
    line = getattr(QgsWkbTypes, "LineGeometry", 1)
    try:
        if gtype == point or gtype == 0:      # 点
            sym = QgsMarkerSymbol.createSimple({
                "name": "circle", "size": str(size),
                "color": color.name(), "outline_color": "255,255,255,255",
                "outline_width": "0.2"})
        elif gtype == line or gtype == 1:     # 线
            sym = QgsLineSymbol.createSimple({
                "color": color.name(), "width": "0.8"})
        else:                                 # 面
            sym = QgsFillSymbol.createSimple({
                "color": color.name(), "outline_color": "110,110,110,255",
                "outline_width": "0.15"})
        return sym
    except Exception as exc:
        _LOG.debug("构造符号失败，回退默认符号：%s", exc)
        sym = QgsSymbol.defaultSymbol(layer.geometryType())
        setter = getattr(sym, "setColor", None)
        if callable(setter):
            setter(color)
        return sym


def _apply_significance(layer, bfield, qfield):
    """
    三色显著性分类（规则渲染，不新增字段）：

    q < 0.05 且 b > 0 → 显著正；q < 0.05 且 b < 0 → 显著负；其余 → 不显著。
    """
    if not bfield or not qfield:
        return
    try:
        root = QgsRuleBasedRenderer.Rule(None)
        cls = [
            ("q < 0.05 且系数为负", '"%s" < 0.05 AND "%s" < 0' % (qfield, bfield),
             NEG_COLOR, "显著负（q<0.05）"),
            ("q < 0.05 且系数为正", '"%s" < 0.05 AND "%s" > 0' % (qfield, bfield),
             POS_COLOR, "显著正（q<0.05）"),
            ("其余", "", NEUTRAL_COLOR, "不显著"),
        ]
        for i, (label, expr, color, legend) in enumerate(cls):
            # 只用关键字参数，让比例尺阈值保留默认值（否则规则可能永不匹配）
            rule = QgsRuleBasedRenderer.Rule(
                _symbol(layer, color), filterExp=expr, label=legend,
                description=label, elseRule=(i == len(cls) - 1))
            root.appendChild(rule)
        layer.setRenderer(QgsRuleBasedRenderer(root))
        layer.triggerRepaint()
    except Exception as exc:
        _LOG.debug("显著性分类渲染失败（%s / %s）：%s", bfield, qfield, exc)


__all__ = ["CoefMapPostProcessor", "available", "GROUP_NAME", "MAX_COPY_FEATURES"]
