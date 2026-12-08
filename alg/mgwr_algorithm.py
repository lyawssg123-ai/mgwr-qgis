# -*- coding: utf-8 -*-
# Copyright (C) 2026 The MGWR_QGIS authors
# SPDX-License-Identifier: GPL-2.0-or-later
#
# This program is free software; you can redistribute it and/or modify it
# under the terms of the GNU General Public License as published by the Free
# Software Foundation; either version 2 of the License, or (at your option)
# any later version.
"""
mgwr_algorithm.py —— QGIS Processing 算法：多尺度地理加权回归（MGWR / GWR）

只做三件事：
  1. 把 QGIS 图层读成 numpy 数组（顺便处理质心、经纬度投影、缺失值）；
  2. 调用 core.mgwr_core 完成 OLS / GWR / MGWR 估计；
  3. 把逐点结果写回图层、导出系数 CSV、生成 HTML 报告。

几何与统计算法全部在 core 里，便于脱离 QGIS 单独测试。
"""

from __future__ import annotations

import csv
import math
import re
import traceback

import numpy as np

from qgis.PyQt.QtCore import QCoreApplication
from qgis.PyQt.QtGui import QIcon
from qgis.core import (
    QgsCoordinateReferenceSystem,
    QgsCoordinateTransform,
    QgsFeature,
    QgsFeatureSink,
    QgsField,
    QgsFields,
    QgsProcessing,
    QgsProcessingAlgorithm,
    QgsProcessingException,
    QgsProcessingParameterBoolean,
    QgsProcessingParameterEnum,
    QgsProcessingParameterFeatureSink,
    QgsProcessingParameterFeatureSource,
    QgsProcessingParameterField,
    QgsProcessingParameterFileDestination,
    QgsProcessingParameterNumber,
    QgsPointXY,
    QgsProject,
    QgsWkbTypes,
)

try:  # PyQt5 / PyQt6 兼容的字段类型
    from qgis.PyQt.QtCore import QVariant

    _DOUBLE = QVariant.Double
except (ImportError, AttributeError):  # pragma: no cover
    from qgis.PyQt.QtCore import QMetaType

    _DOUBLE = QMetaType.Type.Double

from ..core import mgwr_core as core
from ..core import report as report_mod
from . import coef_maps

KERNEL_ITEMS = ["自适应双平方核（bisquare，推荐）",
                "自适应高斯核（gaussian）",
                "固定双平方核（bisquare）",
                "固定高斯核（gaussian）"]
CRITERION_ITEMS = ["AICc（推荐）", "AIC", "BIC", "CV"]
MODEL_ITEMS = ["MGWR：多带宽（每个变量各自尺度，推荐）",
               "GWR：单带宽（所有变量同一尺度，更快）"]
COEF_MAP_ITEMS = ["不生成（最快）",
                  "系数分级图（每个变量一张）",
                  "系数分级图 + 显著性分类图（每个变量两张）"]


class _Cancelled(Exception):
    pass


def _uniq(used, name):
    """生成不与已有字段冲突、长度 ≤10 的字段名（兼容 shapefile）。"""
    name = re.sub(r"[^0-9A-Za-z_]", "_", name)
    if not name or not name[0].isalpha():
        name = "f" + name
    cand, i = name[:10], 1
    while cand.lower() in used:
        suffix = str(i)
        cand = name[:10 - len(suffix)] + suffix
        i += 1
    used.add(cand.lower())
    return cand


class MGWRAlgorithm(QgsProcessingAlgorithm):
    INPUT = "INPUT"
    Y_FIELD = "Y_FIELD"
    X_FIELDS = "X_FIELDS"
    MODEL = "MODEL"
    KERNEL = "KERNEL"
    CRITERION = "CRITERION"
    STANDARDIZE = "STANDARDIZE"
    MAX_ITER = "MAX_ITER"
    BW_REFIT = "BW_REFIT"
    INFERENCE = "INFERENCE"
    BW_MIN = "BW_MIN"
    BW_MAX = "BW_MAX"
    FDR = "FDR"
    COEF_MAPS = "COEF_MAPS"
    OUTPUT = "OUTPUT"
    COEF_CSV = "COEF_CSV"
    REPORT = "REPORT"

    # ------------------------------------------------------------------
    def tr(self, string):
        return QCoreApplication.translate("MGWRAlgorithm", string)

    def createInstance(self):
        return MGWRAlgorithm()

    def name(self):
        return "mgwr_regression"

    def displayName(self):
        return self.tr("多尺度地理加权回归（MGWR / GWR）")

    def group(self):
        return self.tr("空间统计")

    def groupId(self):
        return "spatialstats"

    def icon(self):
        try:
            from ..plugin_utils import plugin_icon
            return plugin_icon()
        except Exception:
            return QIcon()

    def shortHelpString(self):
        return self.tr(
            "为每个要素估计一套局部回归系数，并可为每个自变量单独选择带宽"
            "（MGWR），功能对应 ArcGIS Pro 的“多尺度地理加权回归”工具。\n\n"
            "【输入】点图层，或面/线图层（自动取质心）。因变量与自变量均须为数值字段，"
            "含空值的要素会被自动剔除。\n\n"
            "【输出】\n"
            "• 结果图层：原始字段 + yhat / resid / localR2 / 局部条件数，"
            "以及各变量的局部系数、标准误、t 值、p 值与 FDR 校正后的 q 值；\n"
            "• 系数专题图：可选，自动为每个变量生成系数分级图与显著性分类图，"
            "按“负=蓝、正=红”发散配色，直接可用于出图；\n"
            "• 系数表 CSV；\n"
            "• HTML 报告（模型比较、带宽表、系数统计、诊断信息）。\n\n"
            "【提示】样本量 2000 以上建议先用 GWR 模式；经纬度图层会自动等距投影后再算距离。"
            "运行中可随时点“取消”，带宽搜索阶段也会立即响应。"
        )

    # ------------------------------------------------------------------
    def initAlgorithm(self, config=None):
        self.addParameter(QgsProcessingParameterFeatureSource(
            self.INPUT, self.tr("输入图层"), [QgsProcessing.TypeVectorAnyGeometry]))

        self.addParameter(QgsProcessingParameterField(
            self.Y_FIELD, self.tr("因变量（数值字段）"),
            parentLayerParameterName=self.INPUT,
            type=QgsProcessingParameterField.Numeric))

        self.addParameter(QgsProcessingParameterField(
            self.X_FIELDS, self.tr("自变量（可多选，数值字段）"),
            parentLayerParameterName=self.INPUT,
            type=QgsProcessingParameterField.Numeric,
            allowMultiple=True))

        self.addParameter(QgsProcessingParameterEnum(
            self.MODEL, self.tr("模型类型"), options=MODEL_ITEMS, defaultValue=0))

        self.addParameter(QgsProcessingParameterEnum(
            self.KERNEL, self.tr("空间核函数"), options=KERNEL_ITEMS, defaultValue=0))

        self.addParameter(QgsProcessingParameterEnum(
            self.CRITERION, self.tr("带宽选择准则"), options=CRITERION_ITEMS,
            defaultValue=0))

        self.addParameter(QgsProcessingParameterBoolean(
            self.STANDARDIZE, self.tr("自变量标准化（z-score，便于比较系数大小）"),
            defaultValue=False, optional=True))

        self.addParameter(QgsProcessingParameterNumber(
            self.MAX_ITER, self.tr("反拟合最大迭代次数"),
            type=QgsProcessingParameterNumber.Integer,
            defaultValue=200, minValue=1, maxValue=5000, optional=True))

        self.addParameter(QgsProcessingParameterNumber(
            self.BW_REFIT, self.tr("前 N 轮迭代重新选择带宽（-1 = 每轮都重选）"),
            type=QgsProcessingParameterNumber.Integer, defaultValue=-1,
            minValue=-1, maxValue=5000, optional=True))

        self.addParameter(QgsProcessingParameterEnum(
            self.INFERENCE, self.tr("标准误推断方式"),
            options=["自动（推荐）",
                     "精确推断（R 矩阵，与 ArcGIS 一致，较慢）",
                     "近似推断（很快，样本量很大时用）"],
            defaultValue=0, optional=True))

        self.addParameter(QgsProcessingParameterNumber(
            self.BW_MIN, self.tr("带宽下限（0 = 自动）"),
            type=QgsProcessingParameterNumber.Double, defaultValue=0.0,
            minValue=0.0, optional=True))

        self.addParameter(QgsProcessingParameterNumber(
            self.BW_MAX, self.tr("带宽上限（0 = 自动）"),
            type=QgsProcessingParameterNumber.Double, defaultValue=0.0,
            minValue=0.0, optional=True))

        self.addParameter(QgsProcessingParameterBoolean(
            self.FDR, self.tr("输出 FDR 校正后的显著性（Benjamini-Hochberg）"),
            defaultValue=True, optional=True))

        self.addParameter(QgsProcessingParameterEnum(
            self.COEF_MAPS, self.tr("系数专题图（自动出图）"),
            options=COEF_MAP_ITEMS, defaultValue=1, optional=True))

        self.addParameter(QgsProcessingParameterFeatureSink(
            self.OUTPUT, self.tr("结果图层（含局部系数）"),
            type=QgsProcessing.TypeVectorAnyGeometry, createByDefault=True))

        self.addParameter(QgsProcessingParameterFileDestination(
            self.COEF_CSV, self.tr("系数表 CSV（可选）"),
            fileFilter="CSV 文件 (*.csv)", optional=True, createByDefault=False))

        self.addParameter(QgsProcessingParameterFileDestination(
            self.REPORT, self.tr("HTML 报告（可选）"),
            fileFilter="HTML 文件 (*.html)", optional=True, createByDefault=True))

    # ------------------------------------------------------------------
    def processAlgorithm(self, parameters, context, feedback):
        try:
            return self._run(parameters, context, feedback)
        except (_Cancelled, core.CancelledByUser):
            feedback.pushInfo("用户已取消。")
            return {}
        except QgsProcessingException:
            raise
        except Exception as exc:  # 让错误在 QGIS 里以可读方式呈现
            feedback.reportError(traceback.format_exc())
            raise QgsProcessingException("计算出错：%s" % exc)

    # ------------------------------------------------------------------
    def _field_names(self, parameters, name, context):
        """读取多选字段参数，兼容 Qt6/Qt5 与新老 QGIS（parameterAsFields 已弃用）。"""
        raw = parameters.get(name)
        if isinstance(raw, str):
            names = [s for s in raw.replace(";", ",").split(",")]
        elif raw is None:
            names = []
        else:
            try:
                names = [str(s) for s in raw]
            except TypeError:
                names = [str(raw)]
        if not names:
            try:
                names = [str(s) for s in
                         self.parameterAsFields(parameters, name, context)]
            except Exception:
                names = []
        return [s.strip() for s in names if s and s.strip()]

    def _run(self, parameters, context, feedback):
        src = self.parameterAsSource(parameters, self.INPUT, context)
        if src is None:
            raise QgsProcessingException("无法读取输入图层")

        y_name = self.parameterAsString(parameters, self.Y_FIELD, context)
        x_names = self._field_names(parameters, self.X_FIELDS, context)
        if not y_name:
            raise QgsProcessingException("请选择因变量")
        if not x_names:
            raise QgsProcessingException("请至少选择一个自变量")

        model_idx = self.parameterAsEnum(parameters, self.MODEL, context)
        kernel_idx = self.parameterAsEnum(parameters, self.KERNEL, context)
        crit_idx = self.parameterAsEnum(parameters, self.CRITERION, context)
        standardize = self.parameterAsBool(parameters, self.STANDARDIZE, context)
        max_iter = self.parameterAsInt(parameters, self.MAX_ITER, context)
        bw_refit = self.parameterAsInt(parameters, self.BW_REFIT, context)
        inf_idx = self.parameterAsEnum(parameters, self.INFERENCE, context)
        bw_min = self.parameterAsDouble(parameters, self.BW_MIN, context) or None
        bw_max = self.parameterAsDouble(parameters, self.BW_MAX, context) or None
        use_fdr = self.parameterAsBool(parameters, self.FDR, context)
        map_mode = self.parameterAsEnum(parameters, self.COEF_MAPS, context)
        cancel = feedback.isCanceled

        kernel, fixed = _kernel_from_index(kernel_idx)
        criterion = ["AICc", "AIC", "BIC", "CV"][crit_idx]
        inference = ["auto", "exact", "approx"][inf_idx]

        # ---------------- 1. 读数据 ----------------
        feedback.setProgress(1)
        feedback.pushInfo("读取图层要素……")
        fields = src.fields()
        iy = fields.lookupField(y_name)
        ix = [fields.lookupField(n) for n in x_names]
        if iy < 0 or any(i < 0 for i in ix):
            raise QgsProcessingException("字段不存在，请重新选择")

        n_all = src.featureCount()
        total = n_all if n_all and n_all > 0 else 10000

        values, pts, geoms, attrs_all, skipped = [], [], [], [], 0
        for k, f in enumerate(src.getFeatures()):
            if k % 100 == 0:
                if feedback.isCanceled():
                    raise _Cancelled()
                feedback.setProgress(int(30.0 * min(1.0, k / total)))
            g = f.geometry()
            if g is None or g.isEmpty():
                skipped += 1
                continue
            c = g.centroid()
            if c.isEmpty():
                skipped += 1
                continue
            row, ok = [], True
            for idx in [iy] + ix:
                v = f.attribute(idx)
                if v is None:
                    ok = False
                    break
                try:
                    v = float(v)
                except (TypeError, ValueError):
                    ok = False
                    break
                if not math.isfinite(v):
                    ok = False
                    break
                row.append(v)
            if not ok:
                skipped += 1
                continue
            p = c.asPoint()
            values.append(row)
            pts.append((p.x(), p.y()))
            geoms.append(g)
            attrs_all.append(f.attributes())

        n = len(values)
        need = max(10, 3 * (len(x_names) + 1))
        if n < need:
            raise QgsProcessingException(
                "有效样本仅 %d 个，无法估计（至少需要约 %d 个）" % (n, need))
        feedback.pushInfo("有效样本 %d 个，跳过 %d 个（空几何或空值）" % (n, skipped))
        feedback.setProgress(30)

        data = np.asarray(values, dtype=float)
        y = data[:, 0]
        Xraw = data[:, 1:]
        pt_arr = np.asarray(pts, dtype=float)

        # ---------------- 2. 坐标：经纬度则投影为等距平面 ----------------
        crs = src.sourceCrs()
        coords, geo_note = _working_coords(pt_arr, crs, feedback)

        # ---------------- 3. 标准化（可选） ----------------
        notes = []
        if standardize:
            mu = Xraw.mean(axis=0)
            sd = Xraw.std(axis=0, ddof=0)
            sd[sd == 0] = 1.0
            Xstd = (Xraw - mu) / sd
            notes.append("自变量已 z-score 标准化：系数表示自变量每增加 1 个标准差时"
                         "因变量的变化量。")
        else:
            Xstd = Xraw

        X = np.column_stack([np.ones(n), Xstd])
        term_names = ["常数项"] + list(x_names)
        bw_kwargs = dict(kernel=kernel, fixed=fixed, criterion=criterion,
                         bw_min=bw_min, bw_max=bw_max)

        # ---------------- 3.5 共线性预检（跑完才发现太浪费） ----------------
        try:
            vif_pre = core.vif(X)
            bad = []
            for j in range(1, len(term_names)):
                v = float(vif_pre[j])
                if np.isfinite(v) and v > 10.0:
                    bad.append("%s（VIF=%.1f）" % (term_names[j], v))
            if bad:
                feedback.pushWarning(
                    "共线性预检未通过：%s 的 VIF > 10，局部系数会不稳定。"
                    "建议剔除或合并这些变量后重新运行（结果仍会给出，请谨慎解释）。"
                    % "、".join(bad))
            elif np.isfinite(vif_pre[1:]).any():
                feedback.pushInfo("共线性预检通过（所有自变量 VIF ≤ 10）。")
        except Exception as exc:                     # 预检失败不影响主流程
            feedback.pushWarning("共线性预检跳过：%s" % exc)

        # ---------------- 4. 建模 ----------------
        feedback.pushInfo("拟合 OLS 基准模型……")
        ols = core.ols_fit(y, X)

        feedback.setProgress(34)
        feedback.pushInfo("选择 GWR 带宽（%s）……" % criterion)
        bw_gwr, score_gwr, _ = core.select_bw(
            coords, y, X, cancel=cancel,
            on_eval=_eval_progress(feedback, 34, 2), **bw_kwargs)
        feedback.pushInfo("GWR 最优带宽：%s（%s = %.3f）"
                          % (_bw_text(bw_gwr, fixed), criterion, score_gwr))
        gwr = core.gwr_fit(coords, y, X, bw_gwr, kernel=kernel, fixed=fixed,
                           cancel=cancel)
        gwr["bw"] = bw_gwr

        mgwr = None
        if model_idx == 0:
            feedback.pushInfo("开始 MGWR 迭代反拟合（每个变量单独选带宽）……")

            def _p(frac):
                if feedback.isCanceled():
                    raise _Cancelled()
                feedback.setProgress(int(40 + 52 * frac))

            mgwr = core.mgwr_fit(
                coords, y, X, init_bw=bw_gwr, max_iter=max_iter,
                bw_refit_iters=(10 ** 9 if bw_refit < 0 else bw_refit),
                inference=inference, progress=_p, cancel=cancel,
                log=feedback.pushInfo, **bw_kwargs)
            feedback.pushInfo("MGWR 迭代 %d 轮，各变量带宽：%s"
                              % (mgwr["iters"],
                                 "，".join("%s=%s" % (nm, _bw_text(b, fixed))
                                          for nm, b in zip(term_names, mgwr["bws"]))))

        best = mgwr if mgwr is not None else gwr
        feedback.setProgress(93)

        # ---------------- 5. 诊断与 p 值 ----------------
        diag = core.model_diagnostics(y, X, best["resid"], coords)
        df_t = max(n - best["tr_s"], 1.0)
        pvals = core.pvalues_two_sided(best["tvalues"], df_t)
        qvals = core.fdr_bh(pvals) if use_fdr else None
        if qvals is not None:
            sig_raw = float(np.mean(pvals < 0.05) * 100.0)
            sig_fdr = float(np.mean(qvals < 0.05) * 100.0)
            feedback.pushInfo(
                "显著性（p<0.05）占 %.1f%%；FDR 校正后（q<0.05）占 %.1f%%，"
                "两者之差即为多重检验造成的假阳性部分。" % (sig_raw, sig_fdr))

        local_r2 = best.get("local_r2")
        if local_r2 is None:
            local_r2 = np.full(n, np.nan)
        cond = best.get("cond")
        if cond is None:
            cond = np.full(n, np.nan)
        std_resid = _standardized(best["resid"])

        # ---------------- 6. 写结果图层 ----------------
        feedback.setProgress(95)
        used = set(f.name().lower() for f in fields)
        stat_names = [_uniq(used, "yhat"), _uniq(used, "resid"),
                      _uniq(used, "std_resid"), _uniq(used, "localR2"),
                      _uniq(used, "cond_num")]
        coef_names = []
        for j, nm in enumerate(term_names):
            base_nm = "Cons" if j == 0 else (re.sub(r"[^0-9A-Za-z_]", "_", nm)[:6]
                                             or "V%d" % j)
            entry = {
                "b": _uniq(used, "b_" + base_nm),
                "se": _uniq(used, "se_" + base_nm),
                "t": _uniq(used, "t_" + base_nm),
                "p": _uniq(used, "p_" + base_nm),
                "q": (_uniq(used, "q_" + base_nm) if use_fdr else ""),
            }
            coef_names.append(entry)

        out_fields = QgsFields()
        for f in fields:
            out_fields.append(f)
        for nm in stat_names:
            out_fields.append(_new_field(nm))
        coef_keys = ("b", "se", "t", "p", "q") if use_fdr else ("b", "se", "t", "p")
        for cn in coef_names:
            for key in coef_keys:
                out_fields.append(_new_field(cn[key]))

        wkb = src.wkbType()
        if wkb == QgsWkbTypes.Unknown:
            wkb = QgsWkbTypes.Point
        sink, dest_id = self.parameterAsSink(
            parameters, self.OUTPUT, context, out_fields, wkb, crs)
        if sink is None:
            raise QgsProcessingException("无法创建输出图层（请检查输出路径与格式）")

        for i in range(n):
            if i % 200 == 0:
                if feedback.isCanceled():
                    raise _Cancelled()
                feedback.setProgress(95 + int(3.0 * i / n))
            attrs = list(attrs_all[i])
            attrs.extend([_num(best["predy"][i]), _num(best["resid"][i]),
                          _num(std_resid[i]), _num(local_r2[i]), _num(cond[i])])
            for j in range(len(term_names)):
                attrs.extend([_num(best["betas"][i, j]), _num(best["se"][i, j]),
                              _num(best["tvalues"][i, j]), _num(pvals[i, j])])
                if use_fdr:
                    attrs.append(_num(qvals[i, j]))
            feat = QgsFeature(out_fields)
            feat.setGeometry(geoms[i])
            feat.setAttributes(attrs)
            sink.addFeature(feat, QgsFeatureSink.FastInsert)

        outputs = {self.OUTPUT: dest_id}

        # ---------------- 6.5 系数专题图（挂到图层加载后的主线程回调） ----------------
        if map_mode > 0:
            _attach_coef_maps(context, dest_id, term_names, coef_names,
                              map_mode, use_fdr, feedback)

        # ---------------- 7. 系数 CSV ----------------
        csv_path = self.parameterAsFileOutput(parameters, self.COEF_CSV, context)
        if csv_path:
            feedback.pushInfo("导出系数表：%s" % csv_path)
            _write_csv(csv_path, term_names, pt_arr, y, best, pvals, qvals)
            outputs[self.COEF_CSV] = csv_path

        # ---------------- 8. HTML 报告 ----------------
        report_path = self.parameterAsFileOutput(parameters, self.REPORT, context)
        if report_path:
            feedback.pushInfo("生成报告：%s" % report_path)
            ctx = _report_context(
                _source_name(src), n, skipped, y_name, x_names, model_idx,
                kernel_idx, criterion, fixed, ols, gwr, mgwr, diag, term_names,
                best, pvals, local_r2, cond, geo_note, notes, qvals=qvals)
            with open(report_path, "w", encoding="utf-8") as fh:
                fh.write(report_mod.build_html(ctx))
            outputs[self.REPORT] = report_path

        feedback.setProgress(100)
        _summary(feedback, best, mgwr, gwr, ols, term_names, fixed,
                 pvals=pvals, qvals=qvals)
        return outputs


# ======================================================================
# 辅助函数
# ======================================================================
def _kernel_from_index(idx):
    return [("bisquare", False), ("gaussian", False),
            ("bisquare", True), ("gaussian", True)][idx]


def _new_field(name):
    """构造 Double 类型字段。QGIS ≥3.38 用 QMetaType，老版本退回 QVariant。"""
    try:
        from qgis.PyQt.QtCore import QMetaType

        return QgsField(name, QMetaType.Type.Double)
    except Exception:
        return QgsField(name, _DOUBLE)


def _source_name(src):
    """QgsProcessingFeatureSource 上取图层名：优先 sourceName()，退回 name()。"""
    for attr in ("sourceName", "name"):
        fn = getattr(src, attr, None)
        if callable(fn):
            try:
                val = fn()
            except Exception:
                val = None
            if val:
                return str(val)
    return "输入图层"


def _bw_text(bw, fixed):
    try:
        bw = float(bw)
    except (TypeError, ValueError):
        return "—"
    if math.isinf(bw):
        return "全局"
    return ("%.0f m" % bw) if fixed else ("%d 个邻居" % int(round(bw)))


def _num(v):
    try:
        v = float(v)
    except (TypeError, ValueError):
        return None
    return v if math.isfinite(v) else None


def _standardized(resid):
    sd = float(np.std(resid, ddof=1)) if resid.size > 1 else 0.0
    if sd <= 0:
        return np.zeros_like(resid)
    return (resid - resid.mean()) / sd


def _eval_progress(feedback, base, span):
    """按目标函数调用次数做渐近式进度更新（带宽搜索内部无固定总步数）。"""
    state = {"n": 0}

    def tick():
        state["n"] += 1
        frac = 1.0 - 1.0 / (1.0 + 0.45 * state["n"])
        feedback.setProgress(int(base + span * frac))

    return tick


def _attach_coef_maps(context, dest_id, term_names, coef_names, mode,
                      use_fdr, feedback):
    """把系数出图钩子挂到结果图层的「加载完成」回调上（该回调在主线程执行）。"""
    if not coef_maps.available():
        feedback.pushWarning("当前 QGIS 版本不支持图层后处理，已跳过系数专题图。")
        return
    if mode >= 2 and not use_fdr:
        feedback.pushWarning("显著性分类图需要 FDR 校正的 q 值，本次未启用 FDR，"
                             "已改为只生成系数分级图。")
        mode = 1
    terms = []
    for j, nm in enumerate(term_names):
        entry = coef_names[j]
        terms.append({"name": nm, "b": entry["b"],
                      "q": entry.get("q", "") if mode >= 2 else ""})
    try:
        details = context.layerToLoadOnCompletionDetails(dest_id)
        if details is None:
            feedback.pushWarning("结果图层不会自动加载到工程，已跳过系数专题图。")
            return
        details.setPostProcessor(coef_maps.CoefMapPostProcessor(terms, mode))
    except Exception as exc:
        feedback.pushWarning("系数专题图钩子挂载失败（不影响结果）：%s" % exc)


def _working_coords(pt, crs, feedback):
    """
    返回用于计算距离的平面坐标。若图层是地理坐标系（经纬度），
    则以数据中心为原点做方位等距投影，保证距离单位为米。
    """
    pt = np.asarray(pt, dtype=float)
    if crs is not None and crs.isValid() and crs.isGeographic():
        lon0, lat0 = float(pt[:, 0].mean()), float(pt[:, 1].mean())
        proj = ("+proj=aeqd +lat_0=%.8f +lon_0=%.8f +x_0=0 +y_0=0 "
                "+datum=WGS84 +units=m +no_defs" % (lat0, lon0))
        try:
            aeqd = QgsCoordinateReferenceSystem(proj)
            tr = QgsCoordinateTransform(crs, aeqd, QgsProject.instance())
            out = np.empty_like(pt)
            for i in range(pt.shape[0]):
                p = tr.transform(QgsPointXY(pt[i, 0], pt[i, 1]))
                out[i, 0], out[i, 1] = p.x(), p.y()
            feedback.pushInfo("图层为经纬度坐标，已自动投影为以 (%.4f, %.4f) 为中心的"
                              "方位等距坐标系（单位：米）参与计算，输出图层坐标系保持不变。"
                              % (lon0, lat0))
            return out, ("原始坐标系为地理坐标系（度），已自动做等距投影后再计算距离；"
                         "结果图层的坐标系没有改变。")
        except Exception as exc:
            feedback.pushWarning("自动投影失败（%s），改用原始经纬度计算，"
                                 "此时带宽与距离的单位是“度”，解释需谨慎。" % exc)
            return pt, ("自动投影失败，直接以经纬度（度）计算距离，"
                        "带宽与距离单位的解释需谨慎。")
    return pt, ""


def _write_csv(path, term_names, pts, y, best, pvals, qvals=None):
    header = ["x", "y", "y_obs", "yhat", "resid", "local_r2"]
    for nm in term_names:
        header += ["b_" + nm, "se_" + nm, "t_" + nm, "p_" + nm]
        if qvals is not None:
            header += ["q_" + nm]
    lr = best.get("local_r2")
    with open(path, "w", newline="", encoding="utf-8-sig") as fh:
        w = csv.writer(fh)
        w.writerow(header)
        for i in range(len(y)):
            row = [pts[i, 0], pts[i, 1], y[i], best["predy"][i],
                   best["resid"][i], (lr[i] if lr is not None else "")]
            for j in range(len(term_names)):
                row += [best["betas"][i, j], best["se"][i, j],
                        best["tvalues"][i, j], pvals[i, j]]
                if qvals is not None:
                    row += [qvals[i, j]]
            w.writerow([("%.6f" % v) if isinstance(v, float) else v for v in row])


def _coef_table(best, term_names, pvals, qvals=None):
    out = []
    for j, nm in enumerate(term_names):
        b = best["betas"][:, j]
        p = pvals[:, j]
        row = {
            "name": nm,
            "min": float(np.min(b)), "p25": float(np.percentile(b, 25)),
            "median": float(np.median(b)), "mean": float(np.mean(b)),
            "p75": float(np.percentile(b, 75)), "max": float(np.max(b)),
            "sig_pos": float(np.mean((p < 0.05) & (b > 0)) * 100.0),
            "sig_neg": float(np.mean((p < 0.05) & (b < 0)) * 100.0),
        }
        if qvals is not None:
            q = qvals[:, j]
            row["sig_pos_q"] = float(np.mean((q < 0.05) & (b > 0)) * 100.0)
            row["sig_neg_q"] = float(np.mean((q < 0.05) & (b < 0)) * 100.0)
        out.append(row)
    return out


def _report_context(layer_name, n, skipped, y_name, x_names, model_idx,
                    kernel_idx, criterion, fixed, ols, gwr, mgwr, diag,
                    term_names, best, pvals, local_r2, cond, geo_note, notes,
                    qvals=None):
    notes = list(notes)
    if geo_note:
        notes.append("!" + geo_note)
    if not fixed:
        notes.append("自适应带宽按“邻居个数（含自身）”计，数值越大窗口越宽、系数越平滑。")

    if mgwr is not None:
        bws = [float(b) for b in mgwr["bws"]]
        span = max(bws) / max(min(bws), 1e-9)
        if span > 2.5:
            notes.append("各变量带宽差异明显（%s），说明不同自变量的作用尺度不同，"
                         "这正是应当用 MGWR 而不是 GWR 的理由。"
                         % "、".join("%s=%s" % (nm, _bw_text(b, fixed))
                                    for nm, b in zip(term_names, bws)))
        near_global = [nm for nm, b in zip(term_names, bws) if n and b / n > 0.85]
        if near_global:
            notes.append("变量「%s」的带宽接近样本量，几乎不存在空间异质性，"
                         "可考虑按全局变量处理（半参数 GWR/MGWR）。"
                         % "、".join(near_global))
    notes.append("局部系数的显著性来自局部 t 检验（自由度 n − tr(S)）；"
                 "报告的“系数统计”表同时给出原始 p<0.05 与 FDR 校正后 q<0.05 的显著比例，"
                 "写论文时建议引用 FDR 校正后的结果，以免多重检验放大假阳性。")

    ls = {}
    if local_r2 is not None and np.isfinite(local_r2).any():
        v = local_r2[np.isfinite(local_r2)]
        ls["local_r2"] = [float(np.min(v)), float(np.median(v)), float(np.max(v))]
    if cond is not None and np.isfinite(cond).any():
        v = cond[np.isfinite(cond)]
        ls["cond"] = [float(np.min(v)), float(np.median(v)), float(np.max(v))]

    return {
        "title": "MGWR 多尺度地理加权回归报告",
        "layer_name": layer_name, "n": n, "n_dropped": skipped,
        "y_name": y_name, "x_names": x_names,
        "model_label": MODEL_ITEMS[model_idx].split("：")[0],
        "kernel_label": KERNEL_ITEMS[kernel_idx].split("（")[0],
        "criterion": criterion,
        "fixed": fixed,
        "ols": ols, "gwr": gwr, "mgwr": mgwr,
        "diag": diag,
        "coef_table": _coef_table(best, term_names, pvals, qvals),
        "use_fdr": qvals is not None,
        "local_stats": ls,
        "notes": notes,
    }


def _summary(feedback, best, mgwr, gwr, ols, term_names, fixed, pvals=None,
             qvals=None):
    feedback.pushInfo("———— 结果摘要 ————")
    feedback.pushInfo("模型：%s" % ("MGWR（多带宽）" if mgwr is not None else "GWR（单带宽）"))
    feedback.pushInfo("R² = %.4f，校正 R² = %.4f，AICc = %.2f，有效参数 ENP = %.2f"
                      % (best["rsquared"], best["adj_rsquared"], best["aicc"],
                         best["enp"]))
    feedback.pushInfo("对照：OLS AICc = %.2f ｜ GWR AICc = %.2f%s"
                      % (ols["aicc"], gwr["aicc"],
                         " ｜ MGWR AICc = %.2f" % mgwr["aicc"] if mgwr is not None else ""))
    if pvals is not None and qvals is not None:
        feedback.pushInfo(
            "显著性：p<0.05 占 %.1f%% → FDR 校正后 q<0.05 占 %.1f%%"
            % (np.mean(pvals < 0.05) * 100.0, np.mean(qvals < 0.05) * 100.0))
    if mgwr is not None:
        bw_txt = "，".join("%s=%s" % (nm, _bw_text(b, fixed))
                          for nm, b in zip(term_names, mgwr["bws"]))
        feedback.pushInfo("各变量带宽：%s" % bw_txt)
