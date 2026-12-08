# -*- coding: utf-8 -*-
# Copyright (C) 2026 The MGWR_QGIS authors
# SPDX-License-Identifier: GPL-2.0-or-later
#
# This program is free software; you can redistribute it and/or modify it
# under the terms of the GNU General Public License as published by the Free
# Software Foundation; either version 2 of the License, or (at your option)
# any later version.
"""
mgwr_core.py —— 多尺度地理加权回归（MGWR）/ 地理加权回归（GWR）核心算法

纯 numpy 实现（自带 p 值计算，不依赖 scipy / libpysal / mgwr），
可以直接在 QGIS 自带 Python 环境中运行，也不需要联网安装任何包。

算法口径与下列文献/实现保持一致，便于与 ArcGIS Pro「多尺度地理加权回归」
（Multiscale Geographically Weighted Regression）的结果相互对照：

* Fotheringham, A. S., Yang, W., & Kang, W. (2017). Multiscale geographically
  weighted regression. Annals of the AAG, 107(6), 1247-1265.
* Li, Z., & Fotheringham, A. S. (2020). Fast inference of multiscale
  geographically weighted regression with large data. IJGIS.
* Oshan, T. M., Li, Z., Kang, W., Wolf, L. J., & Fotheringham, A. S. (2019).
  mgwr: A Python implementation of multiscale geographically weighted
  regression for investigating process spatial heterogeneity.
  ISPRS IJGI, 8(6), 269.

对外主要接口
------------
ols_fit(coords, y, X)                       : 全局 OLS 基准模型
select_bw(coords, y, X, ...)                : 带宽选择（AICc/AIC/BIC/CV）
gwr_fit(coords, y, X, bw, ...)              : 给定带宽的 GWR 估计
mgwr_fit(coords, y, X, ...)                 : 多带宽 MGWR 估计（反拟合）
local_diagnostics(...)                      : 局部条件数等
model_diagnostics(...)                      : VIF / JB / Koenker BP / Moran's I

坐标约定
--------
coords : (n, 2) 数组，投影坐标（单位建议为米）。若传入经纬度，距离单位是度，
         结果虽能算出但不可解释 —— QGIS 端会自动做等距投影后再计算。
"""

from __future__ import annotations

import math

import numpy as np

EPS_BW = 1.0000001          # 与 mgwr 一致：自适应带宽的等效距离放大一点点
_TINY = 1e-12
X_MIN_NEIGH = 3             # 局部 R² 窗口的最小邻居数
CRITERIA = ("AICc", "AIC", "BIC", "CV")
KERNELS = ("bisquare", "gaussian")


class CancelledByUser(Exception):
    """计算被用户取消（由调用方传入的 cancel 回调触发），供上层转成取消信号。"""


def _check_cancel(cancel):
    """cancel 为返回 True 表示「已取消」的回调，None 表示不检查。"""
    if cancel is not None and cancel():
        raise CancelledByUser()


# ==========================================================================
# 1. 基础统计分布（避免依赖 scipy）
# ==========================================================================
def norm_sf(z):
    """标准正态分布上侧概率 P(Z > z)。"""
    return 0.5 * math.erfc(float(z) / math.sqrt(2.0))


def _gser(a, x):
    ap, summ, delta = a, 1.0 / a, 1.0 / a
    for _ in range(500):
        ap += 1.0
        delta *= x / ap
        summ += delta
        if abs(delta) < abs(summ) * 1e-14:
            break
    return summ * math.exp(-x + a * math.log(x) - math.lgamma(a))


def _gcf(a, x):
    tiny = 1e-300
    b = x + 1.0 - a
    c = 1.0 / tiny
    d = 1.0 / b
    h = d
    for i in range(1, 500):
        an = -i * (i - a)
        b += 2.0
        d = an * d + b
        if abs(d) < tiny:
            d = tiny
        c = b + an / c
        if abs(c) < tiny:
            c = tiny
        d = 1.0 / d
        delta = d * c
        h *= delta
        if abs(delta - 1.0) < 1e-14:
            break
    return math.exp(-x + a * math.log(x) - math.lgamma(a)) * h


def chi2_sf(x, df):
    """卡方分布上侧概率 P(X > x)。"""
    if df <= 0:
        return float("nan")
    if x <= 0:
        return 1.0
    a, xx = df / 2.0, x / 2.0
    if xx < a + 1.0:
        return 1.0 - _gser(a, xx)
    return _gcf(a, xx)


def _betacf(a, b, x):
    qab, qap, qam = a + b, a + 1.0, a - 1.0
    c = 1.0
    d = 1.0 - qab * x / qap
    if abs(d) < 1e-300:
        d = 1e-300
    d = 1.0 / d
    h = d
    for m in range(1, 300):
        m2 = 2 * m
        aa = m * (b - m) * x / ((qam + m2) * (a + m2))
        d = 1.0 + aa * d
        if abs(d) < 1e-300:
            d = 1e-300
        c = 1.0 + aa / c
        if abs(c) < 1e-300:
            c = 1e-300
        d = 1.0 / d
        h *= d * c
        aa = -(a + m) * (qab + m) * x / ((a + m2) * (qap + m2))
        d = 1.0 + aa * d
        if abs(d) < 1e-300:
            d = 1e-300
        c = 1.0 + aa / c
        if abs(c) < 1e-300:
            c = 1e-300
        d = 1.0 / d
        delta = d * c
        h *= delta
        if abs(delta - 1.0) < 1e-14:
            break
    return h


def _betai(a, b, x):
    if x <= 0.0:
        return 0.0
    if x >= 1.0:
        return 1.0
    lbeta = math.lgamma(a + b) - math.lgamma(a) - math.lgamma(b)
    bt = math.exp(lbeta + a * math.log(x) + b * math.log(1.0 - x))
    if x < (a + 1.0) / (a + b + 2.0):
        return bt * _betacf(a, b, x) / a
    return 1.0 - bt * _betacf(b, a, 1.0 - x) / b


def t_sf(t, df):
    """t 分布上侧概率 P(T > t)（t 取绝对值）。"""
    if df <= 0:
        return float("nan")
    t = abs(float(t))
    if not np.isfinite(t):
        return 0.0
    return 0.5 * _betai(df / 2.0, 0.5, df / (df + t * t))


def pvalues_two_sided(tvalues, df):
    """
    逐元素算双侧 p 值：p = 2 · P(T > |t|)，形状与输入一致。

    MGWR / GWR 每个要素每个变量都要做一次局部 t 检验，元素个数为 n×p，
    因此这里单独抽出来，便于脱离 QGIS 测试与复用。
    """
    tv = np.asarray(tvalues, dtype=float)
    out = np.empty(tv.shape)
    flat_in = tv.ravel()
    flat_out = out.ravel()
    for i in range(flat_in.size):
        flat_out[i] = 2.0 * t_sf(flat_in[i], df)
    return np.clip(out, 0.0, 1.0)


def fdr_bh(p):
    """
    Benjamini-Hochberg 假发现率（FDR）校正，返回与输入同形的 q 值。

    局部 t 检验一次会产生 n×p 个 p 值，不做多重比较校正会大量假阳性；
    报告与图层里的「显著性（FDR）」列即由本函数给出，判定阈值仍取 0.05。
    非有限值（nan）原样保留。
    """
    arr = np.asarray(p, dtype=float)
    shape = arr.shape
    flat = arr.ravel()
    ok = np.isfinite(flat)
    q = np.full(flat.shape, np.nan)
    m = int(ok.sum())
    if m == 0:
        return q.reshape(shape)
    pv = flat[ok]
    order = np.argsort(pv, kind="mergesort")
    ranked = pv[order]
    adj = ranked * float(m) / np.arange(1, m + 1)
    adj = np.minimum.accumulate(adj[::-1])[::-1]      # 保证 q 单调不减
    out = np.empty(m)
    out[order] = np.clip(adj, 0.0, 1.0)
    q[ok] = out
    return q.reshape(shape)


# ==========================================================================
# 2. 距离与核函数
# ==========================================================================
def distance_block(coords, rows):
    """返回 rows 中每个点与全部 n 个点的欧氏距离，形状 (len(rows), n)。"""
    c = coords[rows]
    diff = c[:, None, :] - coords[None, :, :]
    return np.sqrt(np.einsum("mij,mij->mi", diff, diff))


def kernel_weights(dblock, bw, kernel="bisquare", fixed=False, hrow=None):
    """
    由距离矩阵块生成权重矩阵块。

    fixed=False（自适应带宽）时 bw 表示「邻居个数」，第 i 行以第 bw 个最近
    邻居的距离作为带宽（含自身，与 mgwr / ArcGIS 的计数口径一致）。
    fixed=True 时 bw 表示带宽距离（与坐标同单位）。
    hrow 可传入已算好的逐行带宽（避免重复 partition）。
    """
    if kernel not in KERNELS:
        raise ValueError("不支持的核函数：%s" % kernel)

    if fixed:
        h = float(bw)
        if not np.isfinite(h) or h <= 0:
            raise ValueError("固定带宽必须为正数")
        z = dblock / h
    else:
        n = dblock.shape[1]
        k = int(round(float(bw)))
        k = min(max(k, 2), n)
        if hrow is None:
            h = np.partition(dblock, k - 1, axis=1)[:, k - 1] * EPS_BW
        else:
            h = hrow
        h = np.maximum(h, _TINY)
        z = dblock / h[:, None]

    if kernel == "bisquare":
        return np.where(z < 1.0, (1.0 - z * z) ** 2, 0.0)
    return np.exp(-0.5 * z * z)


class _Dist(object):
    """
    距离提供器：样本量不大时一次性算好 n×n 距离矩阵并缓存
    （带宽搜索会对同一份数据反复求距离，缓存后速度提升明显），
    同时缓存各邻居数对应的「第 k 近邻距离」。
    """

    def __init__(self, coords, max_bytes=600 * 1024 * 1024):
        self.coords = np.asarray(coords, dtype=float)
        self.n = self.coords.shape[0]
        self._full = None
        if self.n * self.n * 8 <= max_bytes:
            self._full = _full_distance(self.coords)
        self._h = {}

    def block(self, rows):
        if self._full is not None:
            return self._full[rows]
        return distance_block(self.coords, rows)

    def h(self, k):
        """逐行的第 k 近邻距离（含自身计数，与 mgwr 口径一致）。"""
        k = int(min(max(int(round(k)), 2), self.n))
        if k not in self._h:
            d = self._full if self._full is not None else _full_distance(self.coords)
            self._h[k] = np.partition(d, k - 1, axis=1)[:, k - 1] * EPS_BW
        return self._h[k]

    def npairs(self):
        return self.n * self.n


def _full_distance(coords):
    """一次性生成 n×n 欧氏距离矩阵（分块构造以控制峰值内存）。"""
    n = coords.shape[0]
    out = np.empty((n, n))
    chunk = max(64, min(512, int(6_000_000 // max(n, 1))))
    for s in range(0, n, chunk):
        out[s:s + chunk] = distance_block(coords, np.arange(s, min(s + chunk, n)))
    return out


def _as_dist(coords, dist=None):
    if dist is not None:
        return dist
    if isinstance(coords, _Dist):
        return coords
    return _Dist(coords)


def _safe_inv(a):
    try:
        return np.linalg.inv(a)
    except np.linalg.LinAlgError:
        return np.linalg.pinv(a)


def _auto_chunk(n, target=4_000_000.0):
    """按 n 自动确定分块行数，控制临时内存。"""
    return int(max(64, min(1024, target // max(n, 1))))


def _dist_extremes(dist):
    """最近邻最小距离与最大距离（用于固定带宽搜索区间）。"""
    if isinstance(dist, _Dist):
        n = dist.n
    else:
        dist = _Dist(dist)
        n = dist.n
    dmin, dmax = np.inf, 0.0
    chunk = _auto_chunk(n)
    for s in range(0, n, chunk):
        rows = np.arange(s, min(s + chunk, n))
        d = dist.block(rows).copy()
        idx = np.arange(len(rows))
        d[idx, rows] = np.inf          # 排除自身
        dmin = min(dmin, float(np.min(d)))
        # 自身位置已被置为 inf，取最大值时必须先屏蔽掉这些 inf，
        # 否则 dmax 会变成 inf，固定核的带宽搜索区间随之失效。
        finite = d[np.isfinite(d)]
        if finite.size:
            dmax = max(dmax, float(finite.max()))
    if not np.isfinite(dmin):
        dmin = 1.0
    if not np.isfinite(dmax) or dmax <= 0:
        dmax = dmin * 2.0 if np.isfinite(dmin) and dmin > 0 else 1.0
    return dmin, dmax


# ==========================================================================
# 3. GWR：给定带宽的估计
# ==========================================================================
def gwr_fit(coords, y, X, bw, kernel="bisquare", fixed=False, lite=False,
            chunk=None, progress=None, dist=None, cancel=None):
    """
    给定带宽的 GWR 估计。

    参数
    ----
    coords : (n, 2) 坐标；y : (n,) 因变量；X : (n, p) 设计矩阵（含常数列）
    bw     : 带宽（自适应=邻居数，固定=距离）
    lite   : True 只算带宽选择需要的量（更快）
    dist   : 预先构造的距离对象（_Dist），批量调用时传入可显著加速

    返回 dict（关键项）
    ------------------
    betas (n,p), predy, resid, influ, tr_s, rss, sigma2, llf, aic, aicc, bic, cv
    cct (n,p), se (n,p), tvalues (n,p), local_r2, cond (n,)   —— 非 lite 时才有
    """
    dist = _as_dist(coords, dist)
    coords = dist.coords
    y = np.asarray(y, dtype=float).ravel()
    X = np.asarray(X, dtype=float)
    n, p = X.shape
    if chunk is None:
        chunk = _auto_chunk(n)

    g = (X[:, :, None] * X[:, None, :]).reshape(n, p * p)   # 每个观测的 x x'
    xy = X * y[:, None]
    hrow = None if fixed else dist.h(bw)

    betas = np.empty((n, p))
    predy = np.empty(n)
    resid = np.empty(n)
    influ = np.empty(n)
    cct = np.empty((n, p)) if not lite else None

    for s in range(0, n, chunk):
        _check_cancel(cancel)
        rows = np.arange(s, min(s + chunk, n))
        m = len(rows)
        w = kernel_weights(dist.block(rows), bw, kernel, fixed,
                           hrow=None if hrow is None else hrow[rows])
        xtwx = (w @ g).reshape(-1, p, p)
        xtwy = w @ xy
        inv = _safe_inv(xtwx)
        b = np.einsum("mpq,mq->mp", inv, xtwy)
        betas[rows] = b
        xr = X[rows]
        predy[rows] = np.einsum("mp,mp->m", xr, b)
        resid[rows] = y[rows] - predy[rows]
        wdiag = w[np.arange(m), rows]
        influ[rows] = np.einsum("mp,mpq,mq->m", xr, inv, xr) * wdiag
        if not lite:
            h = ((w * w) @ g).reshape(-1, p, p)
            cct[rows] = np.einsum("mpq,mqr,mpr->mp", inv, h, inv)
        if progress is not None:
            progress(min(1.0, (s + m) / n))

    tr_s = float(np.sum(influ))
    rss = float(resid @ resid)
    tss = float(np.sum((y - y.mean()) ** 2))
    sigma2 = rss / max(n - tr_s, _TINY)
    sigma2_mle = max(rss / n, _TINY)
    llf = -0.5 * n * (math.log(2.0 * math.pi * sigma2_mle) + 1.0)

    den = n - tr_s - 2.0
    aicc = -2.0 * llf + 2.0 * n * (tr_s + 1.0) / den if den > 0 else np.inf
    out = {
        "bw": bw,
        "betas": betas,
        "predy": predy,
        "resid": resid,
        "influ": influ,
        "tr_s": tr_s,
        "rss": rss,
        "tss": tss,
        "sigma2": sigma2,
        "sigma2_mle": sigma2_mle,
        "llf": llf,
        "aic": -2.0 * llf + 2.0 * (tr_s + 1.0),
        "aicc": aicc,
        "bic": -2.0 * llf + (tr_s + 1.0) * math.log(n),
        "cv": float(np.sum((resid / np.maximum(1.0 - influ, _TINY)) ** 2) / n),
        "rsquared": 1.0 - rss / tss if tss > 0 else np.nan,
        "adj_rsquared": (1.0 - (1.0 - (1.0 - rss / tss)) * (n - 1) / max(n - tr_s - 1.0, _TINY)
                         if tss > 0 else np.nan),
        "enp": tr_s,
    }
    if not lite:
        se = np.sqrt(np.maximum(cct * sigma2, 0.0))
        out["cct"] = cct
        out["se"] = se
        out["tvalues"] = np.divide(betas, se, out=np.zeros_like(betas), where=se > 0)
        out["local_r2"] = _local_r2(
            dist, y, resid, bw, kernel, fixed, chunk, cancel=cancel)
        out["cond"] = _condition_numbers(
            dist, X, bw, kernel, fixed, chunk, cancel=cancel)
    return out


def _local_r2(dist, y, resid, bw, kernel, fixed, chunk, cancel=None):
    """逐点局部 R²（Fotheringham et al. 2002, p215 式 9.8/9.9）。"""
    n = y.shape[0]
    out = np.empty(n)
    r2 = resid ** 2
    hrow = None if fixed else dist.h(bw)
    for s in range(0, n, chunk):
        _check_cancel(cancel)
        rows = np.arange(s, min(s + chunk, n))
        w = kernel_weights(dist.block(rows), bw, kernel, fixed,
                           None if hrow is None else hrow[rows])
        wsum = np.maximum(w.sum(axis=1), _TINY)
        ybar = (w @ y) / wsum
        tss = np.einsum("mi,mi->m", w, (y[None, :] - ybar[:, None]) ** 2)
        rss = w @ r2
        out[rows] = np.where(tss > 0, 1.0 - rss / np.maximum(tss, _TINY), np.nan)
    return out


def _condition_numbers(dist, X, bw, kernel, fixed, chunk, cancel=None):
    """
    逐点局部条件数（多重共线性诊断）。

    先按局部加权列范数把各列缩放成单位长度（Belsley 的 condition index
    做法），否则截距列与量纲较大的变量会让条件数虚高、无法用 30 这个惯例阈值。
    """
    n, p = X.shape
    g = (X[:, :, None] * X[:, None, :]).reshape(n, p * p)
    out = np.empty(n)
    hrow = None if fixed else dist.h(bw)
    for s in range(0, n, chunk):
        _check_cancel(cancel)
        rows = np.arange(s, min(s + chunk, n))
        w = kernel_weights(dist.block(rows), bw, kernel, fixed,
                           None if hrow is None else hrow[rows])
        xtwx = (w @ g).reshape(-1, p, p)
        d = np.sqrt(np.maximum(np.diagonal(xtwx, axis1=1, axis2=2), _TINY))
        scaled = xtwx / (d[:, :, None] * d[:, None, :])
        out[rows] = np.linalg.cond(scaled)
    return out


# ==========================================================================
# 4. 带宽选择
# ==========================================================================
def _score(dist, y, X, bw, kernel, fixed, criterion, cancel=None):
    res = gwr_fit(dist, y, X, bw, kernel=kernel, fixed=fixed, lite=True,
                  cancel=cancel)
    return float(res[criterion.lower() if criterion != "AICc" else "aicc"])


def golden_section(a, c, func, tol=1e-6, max_iter=200, int_score=False,
                   delta=0.38197, cancel=None, on_eval=None):
    """
    黄金分割搜索（与 mgwr / GWR4 相同：以目标函数两侧取值之差作为收敛判据）。
    返回 (最优带宽, 目标函数值, 搜索历史)
    """
    a, c = float(a), float(c)
    if not np.isfinite(c) or c <= a:
        raise ValueError("带宽搜索区间无效：a=%s, c=%s" % (a, c))
    b = a + delta * abs(c - a)
    d = c - delta * abs(c - a)
    best_bw, best_score = a, np.inf
    cache = {}
    history = []
    diff, iters = 1e9, 0

    def ev(x):
        key = float(round(x)) if int_score else float(x)
        if key not in cache:
            cache[key] = func(key)
            history.append((key, cache[key]))
            if on_eval is not None:
                on_eval()
        return cache[key]

    while abs(diff) > tol and iters < max_iter:
        _check_cancel(cancel)
        iters += 1
        if int_score:
            b, d = float(round(b)), float(round(d))
        if b == d:
            break
        sb, sd = ev(b), ev(d)
        if sb <= sd:
            best_bw, best_score = b, sb
            c, d = d, b
            b = a + delta * abs(c - a)
        else:
            best_bw, best_score = d, sd
            a, b = b, d
            d = c - delta * abs(c - a)
        diff = sb - sd
    return best_bw, best_score, history


def select_bw(coords, y, X, kernel="bisquare", fixed=False, criterion="AICc",
              search="golden_section", bw_min=None, bw_max=None, interval=None,
              tol=1e-6, max_iter=200, progress=None, dist=None,
              cancel=None, on_eval=None):
    """
    单带宽选择。

    返回 (最优带宽, 最优目标函数值, 搜索历史)
    自适应带宽返回整数（邻居数，含自身）；固定带宽返回距离。

    on_eval 会在每次真正计算目标函数后调用一次（用于细化进度与响应取消），
    cancel 返回 True 时抛出 CancelledByUser。
    """
    dist = _as_dist(coords, dist)
    y = np.asarray(y, dtype=float).ravel()
    X = np.asarray(X, dtype=float)
    n, p = X.shape
    if criterion not in CRITERIA:
        raise ValueError("不支持的带宽选择准则：%s" % criterion)

    def func(bw):
        b = float(bw)
        if not fixed:
            b = float(min(max(int(round(b)), p + 1), n))
        return _score(dist, y, X, b, kernel, fixed, criterion, cancel=cancel)

    int_score = not fixed
    if search == "interval":
        if bw_min is None or bw_max is None:
            if fixed:
                dmin, dmax = _dist_extremes(dist)
                lo, hi = (bw_min or dmin / 2.0), (bw_max or dmax * 2.0)
            else:
                lo, hi = (bw_min or p + 2), (bw_max or n)
        else:
            lo, hi = bw_min, bw_max
        step = interval or (max(1.0, round((hi - lo) / 50.0)) if int_score
                            else (hi - lo) / 50.0)
        x = lo
        best_bw, best = lo, np.inf
        hist = []
        while x <= hi + 1e-9:
            _check_cancel(cancel)
            v = func(x)
            hist.append((x, v))
            if on_eval is not None:
                on_eval()
            if v < best:
                best_bw, best = float(round(x)) if int_score else float(x), v
            x += step
            if progress is not None:
                progress(min(1.0, (x - lo) / max(hi - lo, _TINY)))
        return best_bw, best, hist

    # 黄金分割（搜索起点与 mgwr / GWR4 相同：自适应带宽从 40+2p 起步到 n）
    if fixed:
        dmin, dmax = _dist_extremes(dist)
        a = bw_min if bw_min else dmin / 2.0
        c = bw_max if bw_max else dmax * 2.0
    else:
        a = bw_min if bw_min else min(40 + 2 * p, max(n // 2, p + 2))
        c = bw_max if bw_max else n
        a = min(max(a, p + 2), max(n - 1, p + 2))
        c = min(c, n)
        if c <= a:
            return float(min(n, max(p + 2, n // 2))), func(c), []
    return golden_section(a, c, func, tol=tol, max_iter=max_iter,
                          int_score=int_score, cancel=cancel, on_eval=on_eval)


# ==========================================================================
# 5. MGWR：多带宽反拟合
# ==========================================================================
def mgwr_fit(coords, y, X, kernel="bisquare", fixed=False, criterion="AICc",
             search="golden_section", bw_min=None, bw_max=None,
             init_bw=None, max_iter=200, tol=1e-5, bw_refit_iters=10,
             bws_same_times=5, inference="auto", exact_max_n=1200,
             progress=None, log=None, cancel=None):
    """
    多尺度 GWR（MGWR）估计：迭代 GAM 反拟合算法。

    参数
    ----
    bw_refit_iters : 在前若干个反拟合迭代中为每个变量重新选择带宽；
                     之后固定带宽继续迭代至收敛（大幅省时，结果基本不变）。
                     设为很大的值即「每次迭代都重选带宽」（与 mgwr 默认一致）。
    inference      : 'auto' / 'exact' / 'approx'
                     exact  按 Li & Fotheringham (2020) 的 R 矩阵计算各变量
                            有效参数个数与系数标准误（与 mgwr / ArcGIS 一致）；
                     approx 用单变量平滑矩阵近似（很快，n 很大时使用）。
    """
    dist = _as_dist(coords)
    coords = dist.coords
    y = np.asarray(y, dtype=float).ravel()
    X = np.asarray(X, dtype=float)
    n, k = X.shape
    if n <= k + 2:
        raise ValueError("样本量过少，无法估计")

    def say(msg):
        if log is not None:
            log(msg)

    # ---- 初始带宽：先用普通 GWR 选一个全变量共用带宽 ----
    if bw_refit_iters is None or bw_refit_iters < 0:
        bw_refit_iters = 10 ** 9          # 负数 = 每轮都重选（与 mgwr 默认一致）
    if init_bw is None:
        init_bw, init_score, _ = select_bw(
            dist, y, X, kernel=kernel, fixed=fixed, criterion=criterion,
            search=search, bw_min=bw_min, bw_max=bw_max, cancel=cancel)
        say("初始（单）带宽：%s，%s=%.4f" % (init_bw, criterion, init_score))
    else:
        init_bw = float(init_bw)

    g0 = gwr_fit(dist, y, X, init_bw, kernel=kernel, fixed=fixed, lite=True)
    xb = g0["betas"] * X
    err = y - g0["predy"]
    bws = np.array([init_bw] * k, dtype=float)
    bws_history, scores = [], []
    stable_counter = 0
    params = g0["betas"].copy()

    for it in range(1, max_iter + 1):
        _check_cancel(cancel)
        new_xb = np.empty_like(X)
        params = np.empty_like(X)
        for j in range(k):
            _check_cancel(cancel)
            tmp_y = xb[:, j] + err
            xj = X[:, j:j + 1]
            if stable_counter >= bws_same_times or it > bw_refit_iters:
                bw = float(bws[j])
            else:
                bw, _, _ = select_bw(
                    dist, tmp_y, xj, kernel=kernel, fixed=fixed,
                    criterion=criterion, search=search,
                    bw_min=bw_min, bw_max=bw_max, cancel=cancel)
            r = gwr_fit(dist, tmp_y, xj, bw, kernel=kernel, fixed=fixed,
                        lite=True, cancel=cancel)
            err = tmp_y - r["predy"]
            params[:, j] = r["betas"][:, 0]
            new_xb[:, j] = r["predy"]
            bws[j] = bw
            if progress is not None:
                # 反拟合步数未知，用渐近式把进度推到 0.84，避免卡在 0
                done = (it - 1) * k + (j + 1)
                progress(min(0.84, 0.84 * (1.0 - 1.0 / (1.0 + 0.45 * done))))
        if it > 1 and np.all(bws_history[-1] == bws):
            stable_counter += 1
        else:
            stable_counter = 0

        num = np.sum((new_xb - xb) ** 2) / n
        den = np.sum(np.sum(new_xb, axis=1) ** 2)
        soc = math.sqrt(num / den) if den > 0 else 0.0
        xb = new_xb
        scores.append(soc)
        bws_history.append(bws.copy())
        say("反拟合第 %d 轮：SOC=%.3e，带宽=%s" % (
            it, soc, ", ".join(_fmt_bw(b, fixed) for b in bws)))
        if soc < tol:
            break

    betas = params
    predy = np.sum(X * betas, axis=1)
    resid = y - predy
    rss = float(resid @ resid)

    # ---- 推断：ENP_j 与系数标准误 ----
    if inference == "exact" or (inference == "auto" and n <= exact_max_n):
        enp_j, cct = _mgwr_inference(dist, X, betas, bws, kernel, fixed,
                                     n, progress=progress, cancel=cancel)
    else:
        if inference == "exact":
            say("提示：样本量较大，已自动改用近似推断以保证速度")
        enp_j, cct = _mgwr_inference_approx(dist, X, bws, kernel, fixed,
                                            cancel=cancel)

    tr_s = float(np.sum(enp_j))
    sigma2 = rss / max(n - tr_s, _TINY)
    se = np.sqrt(np.maximum(cct * sigma2, 0.0))
    tvalues = np.divide(betas, se, out=np.zeros_like(betas), where=se > 0)

    tss = float(np.sum((y - y.mean()) ** 2))
    sigma2_mle = max(rss / n, _TINY)
    llf = -0.5 * n * (math.log(2.0 * math.pi * sigma2_mle) + 1.0)
    den = n - tr_s - 2.0
    rsq = 1.0 - rss / tss if tss > 0 else np.nan
    return {
        "model": "MGWR",
        "bws": bws,
        "bws_history": np.array(bws_history) if bws_history else None,
        "soc_history": np.array(scores),
        "iters": len(scores),
        "betas": betas,
        "predy": predy,
        "resid": resid,
        "se": se,
        "tvalues": tvalues,
        "enp_j": enp_j,
        "tr_s": tr_s,
        "rss": rss,
        "tss": tss,
        "sigma2": sigma2,
        "sigma2_mle": sigma2_mle,
        "llf": llf,
        "aic": -2.0 * llf + 2.0 * (tr_s + 1.0),
        "aicc": (-2.0 * llf + 2.0 * n * (tr_s + 1.0) / den) if den > 0 else np.inf,
        "bic": -2.0 * llf + (tr_s + 1.0) * math.log(n),
        "rsquared": rsq,
        "adj_rsquared": (1.0 - (1.0 - rsq) * (n - 1) / max(n - tr_s - 1.0, _TINY)
                         if tss > 0 else np.nan),
        "enp": tr_s,
        "local_r2": _local_r2_multi(dist, y, resid, bws, kernel, fixed,
                                    cancel=cancel),
        # 局部条件数用各变量带宽的均值作为窗口（MGWR 没有单一窗口）
        "cond": _condition_numbers(dist, X, float(np.mean(bws)), kernel, fixed,
                                   _auto_chunk(n), cancel=cancel),
    }


def _fmt_bw(bw, fixed):
    if fixed:
        return "%.1f" % bw
    return "%d" % int(round(bw))


def _mgwr_inference(dist, X, betas, bws, kernel, fixed, n, block=None,
                    max_iter=200, tol=1e-8, progress=None, cancel=None):
    """
    精确推断（Li & Fotheringham 2020）：逐列分块求解各变量系数反馈矩阵 G_j，
    其中 G_j 满足 beta_j = G_j y，并由反拟合迭代
        G_j <- A_j (E_j + X_j ⊙ G_j)
    得到（A_j 为第 j 个变量在该带宽下的单变量「系数」平滑算子）。

    与 mgwr 的 R 矩阵口径等价，但直接在系数空间迭代，避免了 x_ij = 0 时
    R_ij / x_ij 除零出现 inf 的问题。
    """
    k = X.shape[1]
    if block is None:
        block = int(max(16, min(256, 4_000_000 // max(n * k, 1))))

    # 预计算 A_j 的分块信息：A_j[i, :] = w_i * x_j' / sum_m(w_im * x_mj^2)
    smoothers = []
    for j in range(k):
        _check_cancel(cancel)
        parts = []
        step = max(block * 4, 256)
        hrow = None if fixed else dist.h(bws[j])
        for s in range(0, n, step):
            _check_cancel(cancel)
            rows = np.arange(s, min(s + step, n))
            w = kernel_weights(dist.block(rows), bws[j], kernel, fixed,
                               None if hrow is None else hrow[rows])
            denom = np.maximum(w @ (X[:, j] ** 2), _TINY)
            parts.append((rows, w, denom))
        smoothers.append(parts)

    def apply_a(j, v):
        """v: (n, m) -> A_j v，形状 (n, m)"""
        out = np.empty_like(v)
        xj = X[:, j]
        for rows, w, denom in smoothers[j]:
            out[rows] = (w @ (xj[:, None] * v)) / denom[:, None]
        return out

    enp_j = np.zeros(k)
    cct = np.zeros((n, k))
    for s in range(0, n, block):
        _check_cancel(cancel)
        cols = np.arange(s, min(s + block, n))
        m = len(cols)
        init = np.zeros((n, m))
        init[cols, np.arange(m)] = 1.0
        g = [np.zeros((n, m)) for _ in range(k)]
        fitted = [X[:, j:j + 1] * g[j] for j in range(k)]
        err = init - sum(fitted)
        prev = None
        for _ in range(max_iter):
            for j in range(k):
                tmp = err + fitted[j]
                gj = apply_a(j, tmp)
                fitted[j] = X[:, j:j + 1] * gj
                err = tmp - fitted[j]
                g[j] = gj
            cur = sum(fitted)
            if prev is not None and np.max(np.abs(cur - prev)) < tol:
                break
            prev = cur
        for j in range(k):
            enp_j[j] += float(np.sum(X[cols, j] * g[j][cols, np.arange(m)]))
            cct[:, j] += np.sum(g[j] ** 2, axis=1)
        if progress is not None:
            progress(0.85 + 0.15 * min(1.0, (s + m) / float(n)))
    return enp_j, cct


def _mgwr_inference_approx(dist, X, bws, kernel, fixed, cancel=None):
    """近似推断：各分量视作独立单变量 GWR。"""
    n, k = X.shape
    enp_j = np.zeros(k)
    cct = np.zeros((n, k))
    chunk = _auto_chunk(n)
    for j in range(k):
        _check_cancel(cancel)
        xj = X[:, j]
        hrow = None if fixed else dist.h(bws[j])
        for s in range(0, n, chunk):
            _check_cancel(cancel)
            rows = np.arange(s, min(s + chunk, n))
            w = kernel_weights(dist.block(rows), bws[j], kernel, fixed,
                               None if hrow is None else hrow[rows])
            denom = np.maximum(w @ (xj ** 2), _TINY)
            a = w * xj[None, :] / denom[:, None]     # A 行 = x_j * w * x_j' / denom
            wdiag = w[np.arange(len(rows)), rows]
            enp_j[j] += float(np.sum(xj[rows] ** 2 * wdiag / denom))
            cct[rows, j] = np.sum(a * a, axis=1)
    return enp_j, cct


def _local_r2_multi(dist, y, resid, bws, kernel, fixed, cancel=None):
    """
    MGWR 的局部 R²：以各变量带宽的均值作为局部窗口，
    用加权局部均值与全局拟合残差计算（与 ArcGIS 报告口径接近）。
    """
    n = y.shape[0]
    chunk = _auto_chunk(n)
    out = np.empty(n)
    r2 = resid ** 2
    if fixed:
        bw = float(np.mean(bws))
        hrow = None
    else:
        bw = int(max(X_MIN_NEIGH, min(n - 1, round(float(np.mean(bws))))))
        hrow = dist.h(bw)
    for s in range(0, n, chunk):
        _check_cancel(cancel)
        rows = np.arange(s, min(s + chunk, n))
        w = kernel_weights(dist.block(rows), bw, kernel, fixed,
                           None if hrow is None else hrow[rows])
        wsum = np.maximum(w.sum(axis=1), _TINY)
        ybar = (w @ y) / wsum
        tss = np.einsum("mi,mi->m", w, (y[None, :] - ybar[:, None]) ** 2)
        rr = w @ r2
        out[rows] = np.where(tss > 0, 1.0 - rr / np.maximum(tss, _TINY), np.nan)
    return out


# ==========================================================================
# 6. OLS 基准模型
# ==========================================================================
def ols_fit(y, X):
    """普通最小二乘（含截距列）。"""
    y = np.asarray(y, dtype=float).ravel()
    X = np.asarray(X, dtype=float)
    n, p = X.shape
    xtx = X.T @ X
    inv = _safe_inv(xtx)
    beta = inv @ (X.T @ y)
    predy = X @ beta
    resid = y - predy
    rss = float(resid @ resid)
    tss = float(np.sum((y - y.mean()) ** 2))
    df = max(n - p, 1)
    sigma2 = rss / df
    cct = np.diag(inv) * sigma2
    se = np.sqrt(np.maximum(cct, 0.0))
    with np.errstate(divide="ignore", invalid="ignore"):
        tv = np.divide(beta, se, out=np.zeros_like(beta), where=se > 0)
    sigma2_mle = max(rss / n, _TINY)
    llf = -0.5 * n * (math.log(2.0 * math.pi * sigma2_mle) + 1.0)
    rsq = 1.0 - rss / tss if tss > 0 else np.nan
    k = p - 1
    f_stat = ((rsq / k) / ((1.0 - rsq) / df)) if (k > 0 and 0 < rsq < 1) else np.nan
    return {
        "model": "OLS",
        "betas": beta,
        "se": se,
        "tvalues": tv,
        "pvalues": np.array([2.0 * t_sf(t, df) for t in tv]),
        "predy": predy,
        "resid": resid,
        "rss": rss,
        "tss": tss,
        "sigma2": sigma2,
        "llf": llf,
        "aic": -2.0 * llf + 2.0 * p,
        "aicc": -2.0 * llf + 2.0 * p + 2.0 * p * (p + 1) / max(n - p - 1, _TINY),
        "bic": -2.0 * llf + p * math.log(n),
        "rsquared": rsq,
        "adj_rsquared": 1.0 - (1.0 - rsq) * (n - 1) / df if tss > 0 else np.nan,
        "enp": float(p),
        "F": f_stat,
        "F_p": (chi2_sf(f_stat * k, k) if np.isfinite(f_stat) else np.nan),
        "df": df,
    }


# ==========================================================================
# 7. 模型诊断：VIF / Jarque-Bera / Koenker BP / Moran's I
# ==========================================================================
def vif(X):
    """方差膨胀因子（第 1 列若为常数列则返回 nan）。"""
    X = np.asarray(X, dtype=float)
    n, p = X.shape
    out = np.full(p, np.nan)
    for j in range(p):
        others = np.delete(np.arange(p), j)
        xo = X[:, others]
        xj = X[:, j]
        if np.allclose(xj, xj[0]):
            continue
        beta = np.linalg.lstsq(xo, xj, rcond=None)[0]
        resid = xj - xo @ beta
        sse = float(resid @ resid)
        sst = float(np.sum((xj - xj.mean()) ** 2))
        r2 = 1.0 - sse / sst if sst > 0 else 0.0
        out[j] = 1.0 / max(1.0 - r2, 1e-12)
    return out


def jarque_bera(resid):
    """正态性检验：返回 (JB 统计量, p 值)。"""
    r = np.asarray(resid, dtype=float).ravel()
    n = r.size
    m2 = np.mean((r - r.mean()) ** 2)
    if m2 <= 0:
        return np.nan, np.nan
    m3 = np.mean((r - r.mean()) ** 3)
    m4 = np.mean((r - r.mean()) ** 4)
    s = m3 / m2 ** 1.5
    kurt = m4 / m2 ** 2 - 3.0
    jb = n / 6.0 * (s ** 2 + kurt ** 2 / 4.0)
    return float(jb), float(chi2_sf(jb, 2))


def koenker_bp(y, X, resid):
    """
    Koenker（学生化）Breusch-Pagan 异方差检验：返回 (统计量, p 值, df)。
    """
    y = np.asarray(y, dtype=float).ravel()
    X = np.asarray(X, dtype=float)
    n, p = X.shape
    u2 = np.asarray(resid, dtype=float).ravel() ** 2
    beta = np.linalg.lstsq(X, u2, rcond=None)[0]
    fit = X @ beta
    sse = float(np.sum((u2 - fit) ** 2))
    sst = float(np.sum((u2 - u2.mean()) ** 2))
    r2 = 1.0 - sse / sst if sst > 0 else 0.0
    bp = n * r2
    df = max(p - 1, 1)
    return float(bp), float(chi2_sf(bp, df)), df


def morans_i(y, resid, coords, k=5, dist=None):
    """
    残差空间自相关的 Moran's I（k 近邻行标准化权重，正态近似检验）。
    返回 dict：I, EI, z, p。
    """
    e = np.asarray(resid, dtype=float).ravel()
    n = e.size
    k = int(min(max(k, 1), n - 1))
    dist = _as_dist(coords, dist)
    w = np.zeros((n, n))
    chunk = _auto_chunk(n)
    for s in range(0, n, chunk):
        rows = np.arange(s, min(s + chunk, n))
        d = dist.block(rows).copy()
        idx = np.arange(len(rows))
        d[idx, rows] = np.inf
        nn = np.argpartition(d, k - 1, axis=1)[:, :k]
        for r, row in zip(rows, nn):
            w[r, row] = 1.0 / k
    s0 = float(w.sum())
    num = float(e @ (w @ e))
    den = float(e @ e)
    i_val = (n / s0) * (num / den) if den > 0 else np.nan
    ei = -1.0 / (n - 1)
    s1 = 0.5 * float(np.sum((w + w.T) ** 2))
    s2 = float(np.sum((w.sum(axis=1) + w.sum(axis=0)) ** 2))
    var = ((n * n * s1 - n * s2 + 3.0 * s0 * s0) /
           ((n * n - 1.0) * s0 * s0)) - ei * ei
    z = (i_val - ei) / math.sqrt(var) if var > 0 else np.nan
    return {"I": float(i_val), "EI": float(ei), "z": float(z),
            "p": float(2.0 * norm_sf(abs(z))) if np.isfinite(z) else np.nan}


def model_diagnostics(y, X, resid, coords, nn=5, dist=None):
    """一次性算出常用全局诊断量。"""
    jb, jb_p = jarque_bera(resid)
    bp, bp_p, bp_df = koenker_bp(y, X, resid)
    mi = morans_i(y, resid, coords, k=nn, dist=dist)
    v = vif(X)
    return {"vif": v, "jb": jb, "jb_p": jb_p, "bp": bp, "bp_p": bp_p,
            "bp_df": bp_df, "moran": mi}


# ==========================================================================
# 8. 演示数据（便于在 QGIS 里一键试跑）
# ==========================================================================
def simulate_data(n=200, seed=2026):
    """
    生成一组空间异质性明显的模拟数据：
        y = b0(u,v) + b1(u,v)*x1 + b2(u,v)*x2 + b3*x3 + e
    其中 b1 随经向位置变化、b2 随纬向位置变化，b3 为全局常数（无空间变异）。
    返回 dict(coords, y, X 名称列表, 真值系数)。
    """
    rng = np.random.default_rng(seed)
    side = int(math.ceil(math.sqrt(n)))
    xs, ys = np.meshgrid(np.arange(side), np.arange(side))
    coords = np.column_stack([xs.ravel(), ys.ravel()]).astype(float)
    coords += rng.normal(0, 0.15, coords.shape)
    coords = coords[:n] * 1000.0            # 单位：米

    u = (coords[:, 0] - coords[:, 0].min()) / np.ptp(coords[:, 0])
    v = (coords[:, 1] - coords[:, 1].min()) / np.ptp(coords[:, 1])

    x1 = rng.normal(0, 1, n)
    x2 = rng.normal(0, 1, n)
    x3 = rng.uniform(0, 10, n)

    b0 = 2.0 + 3.0 * v
    b1 = 1.0 + 4.0 * u
    b2 = -2.0 + 3.0 * (1.0 - v)
    b3 = np.full(n, 0.5)

    y = b0 + b1 * x1 + b2 * x2 + b3 * x3 + rng.normal(0, 0.6, n)
    return {"coords": coords, "y": y,
            "X": np.column_stack([x1, x2, x3]),
            "names": ["x1", "x2", "x3"],
            "true_betas": {"const": b0, "x1": b1, "x2": b2, "x3": b3}}
