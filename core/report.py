# -*- coding: utf-8 -*-
# Copyright (C) 2026 The MGWR_QGIS authors
# SPDX-License-Identifier: GPL-2.0-or-later
#
# This program is free software; you can redistribute it and/or modify it
# under the terms of the GNU General Public License as published by the Free
# Software Foundation; either version 2 of the License, or (at your option)
# any later version.
"""
report.py —— 把 MGWR/GWR 结果渲染成一份自包含的 HTML 报告。

只依赖标准库，不引入任何第三方包；样式全部内联，便于离线查看、打印或
直接贴进论文附录。
"""

from __future__ import annotations

import html
import math
from datetime import datetime


def _f(v, nd=3, dash="—"):
    """数值格式化，处理 None / nan / inf。"""
    if v is None:
        return dash
    try:
        v = float(v)
    except (TypeError, ValueError):
        return html.escape(str(v))
    if math.isnan(v) or math.isinf(v):
        return dash
    if abs(v) >= 1e5 or (0 < abs(v) < 1e-3):
        return "%.3e" % v
    return ("%." + str(nd) + "f") % v


def _p(v):
    """p 值格式化：小于 0.001 显示 <0.001。"""
    if v is None or (isinstance(v, float) and (math.isnan(v) or math.isinf(v))):
        return "—"
    if v < 0.001:
        return "<0.001"
    return "%.4f" % v


def _stars(p):
    if p is None or (isinstance(p, float) and math.isnan(p)):
        return ""
    if p < 0.001:
        return "***"
    if p < 0.01:
        return "**"
    if p < 0.05:
        return "*"
    return ""


CSS = """
body{font-family:-apple-system,"Segoe UI","Microsoft YaHei",sans-serif;
     margin:0;padding:32px 40px;color:#1f2328;background:#fff;line-height:1.65;
     max-width:1180px;}
h1{font-size:25px;margin:0 0 6px;font-weight:650;letter-spacing:.2px;}
h2{font-size:17px;margin:34px 0 12px;padding-left:11px;font-weight:650;
   border-left:4px solid #2f6feb;color:#11161d;}
h3{font-size:14px;margin:20px 0 8px;font-weight:600;color:#3b4249;}
.sub{color:#656d76;font-size:13px;margin-bottom:4px;}
table{border-collapse:collapse;width:100%;font-size:13px;margin:10px 0 4px;
      font-variant-numeric:tabular-nums;}
th,td{padding:7px 11px;border-bottom:1px solid #e6e9ee;text-align:right;}
th{background:#f6f8fa;font-weight:600;color:#3b4249;border-bottom:1px solid #d6dbe1;}
th:first-child,td:first-child{text-align:left;}
tr:hover td{background:#fafcff;}
.best{background:#eef7ee;font-weight:600;}
.grid{display:flex;flex-wrap:wrap;gap:14px;margin:12px 0;}
.card{flex:1 1 190px;border:1px solid #e6e9ee;border-radius:9px;padding:13px 16px;
      background:#fcfdff;}
.card .k{font-size:12px;color:#656d76;}
.card .v{font-size:21px;font-weight:650;margin-top:3px;color:#1a4b8f;}
.note{background:#f6f8fa;border-left:3px solid #b9c2cc;padding:11px 15px;
      font-size:12.5px;color:#4a525c;margin:14px 0;border-radius:0 6px 6px 0;}
.warn{background:#fff8e6;border-left-color:#e0a800;color:#6b5300;}
.tag{display:inline-block;background:#eaf1fd;color:#1a4b8f;border-radius:4px;
     padding:1px 7px;font-size:12px;margin-right:6px;}
code{background:#f0f3f7;padding:1px 5px;border-radius:4px;font-size:12.5px;}
.foot{margin-top:38px;padding-top:14px;border-top:1px solid #e6e9ee;
      color:#8b949e;font-size:12px;}
"""


def build_html(ctx):
    """ctx 为 dict，字段见 run_algorithm 中的组装；缺失项自动跳过。"""
    title = ctx.get("title") or "MGWR 多尺度地理加权回归报告"
    ts = ctx.get("timestamp") or datetime.now().strftime("%Y-%m-%d %H:%M:%S")
    parts = []
    add = parts.append

    add("<!DOCTYPE html><html lang='zh-CN'><head><meta charset='utf-8'>")
    add("<meta name='viewport' content='width=device-width,initial-scale=1'>")
    add("<title>%s</title><style>%s</style></head><body>" % (html.escape(title), CSS))

    # ---------- 抬头 ----------
    add("<h1>%s</h1>" % html.escape(title))
    add("<div class='sub'>生成时间：%s &nbsp;|&nbsp; 由 QGIS 插件 “MGWR 多尺度地理加权回归” 生成</div>"
        % html.escape(ts))
    add("<div class='sub'>数据图层：%s &nbsp;|&nbsp; 有效样本 n = <b>%s</b>"
        % (html.escape(str(ctx.get("layer_name", "—"))), ctx.get("n", "—")))
    if ctx.get("n_dropped"):
        add(" &nbsp;|&nbsp; 因缺失值剔除 %d 条" % ctx["n_dropped"])
    add("</div>")
    add("<div class='sub'>因变量：<code>%s</code> &nbsp;|&nbsp; 自变量：%s"
        % (html.escape(str(ctx.get("y_name", "—"))),
           "、".join("<code>%s</code>" % html.escape(str(v)) for v in ctx.get("x_names", []))))
    add("</div>")
    add("<div style='margin-top:8px'><span class='tag'>模型：%s</span>"
        "<span class='tag'>核函数：%s</span><span class='tag'>带宽准则：%s</span></div>"
        % (html.escape(str(ctx.get("model_label", "—"))),
           html.escape(str(ctx.get("kernel_label", "—"))),
           html.escape(str(ctx.get("criterion", "AICc")))))

    # ---------- 关键指标卡片 ----------
    mg = ctx.get("mgwr") or {}
    gw = ctx.get("gwr") or {}
    best = mg or gw
    if best:
        add("<div class='grid'>")
        for k, label, nd in (
                ("rsquared", "R²", 4),
                ("adj_rsquared", "校正 R²", 4),
                ("aicc", "AICc", 2),
                ("enp", "有效参数个数 ENP", 2)):
            add("<div class='card'><div class='k'>%s</div><div class='v'>%s</div></div>"
                % (label, _f(best.get(k), nd)))
        add("</div>")

    # ---------- 模型比较 ----------
    add("<h2>一、模型比较</h2>")
    rows = []
    if ctx.get("ols"):
        rows.append(("OLS（全局）", ctx["ols"], "—"))
    if gw:
        rows.append(("GWR（单一带宽）", gw, _fmt_bw(gw.get("bw"), ctx.get("fixed"))))
    if mg:
        rows.append(("MGWR（多带宽）", mg, _fmt_bw_vec(mg.get("bws"), ctx.get("fixed"))))
    if rows:
        add("<table><tr><th>模型</th><th>R²</th><th>校正 R²</th><th>AICc</th>"
            "<th>AIC</th><th>BIC</th><th>残差平方和</th><th>有效参数 ENP</th>"
            "<th>带宽</th></tr>")
        best_aicc = min((r[1].get("aicc", math.inf) for r in rows), default=math.inf)
        for name, r, bw in rows:
            cls = " class='best'" if abs(r.get("aicc", -1) - best_aicc) < 1e-9 else ""
            add("<tr%s><td>%s</td><td>%s</td><td>%s</td><td>%s</td><td>%s</td>"
                "<td>%s</td><td>%s</td><td>%s</td><td>%s</td></tr>"
                % (cls, name, _f(r.get("rsquared"), 4), _f(r.get("adj_rsquared"), 4),
                   _f(r.get("aicc"), 2), _f(r.get("aic"), 2), _f(r.get("bic"), 2),
                   _f(r.get("rss"), 2), _f(r.get("enp"), 2), bw))
        add("</table>")
        add("<div class='note'>AICc 越小越好；绿色行为当前最优模型。"
            "GWR / MGWR 的 “有效参数个数 ENP” 相当于空间模型的自由度，"
            "一般远小于变量个数 × 样本量。</div>")

    # ---------- 带宽 ----------
    if mg and mg.get("bws") is not None:
        add("<h2>二、各变量的最优带宽</h2>")
        add("<table><tr><th>变量</th><th>带宽（%s）</th><th>有效参数个数 ENP<sub>j</sub></th>"
            "<th>ENP<sub>j</sub> 占比</th><th>尺度解读</th></tr>"
            % ("邻居数" if not ctx.get("fixed") else "距离"))
        enp_j = _as_list(mg.get("enp_j"))
        total = sum(enp_j) if enp_j else 0.0
        names = ["常数项"] + list(ctx.get("x_names", []))
        bws = _as_list(mg.get("bws"))
        for i, bw in enumerate(bws):
            nm = names[i] if i < len(names) else "变量%d" % i
            e = enp_j[i] if i < len(enp_j) else None
            share = ("%.1f%%" % (100.0 * e / total)) if (e is not None and total) else "—"
            add("<tr><td>%s</td><td>%s</td><td>%s</td><td>%s</td><td>%s</td></tr>"
                % (html.escape(str(nm)), _fmt_bw(bw, ctx.get("fixed")), _f(e, 3),
                   share, _scale_hint(bw, ctx.get("n"), ctx.get("fixed"))))
        add("</table>")
        add("<div class='note'>带宽越大，说明该变量的系数在空间上越平滑（关系越接近全局）；"
            "带宽接近样本量则表示该变量几乎不存在空间异质性，可用全局变量处理。"
            "MGWR 的核心价值就在于让每个变量拥有各自的尺度。</div>")

    # ---------- 系数 ----------
    ct = ctx.get("coef_table") or []
    if ct:
        use_fdr = bool(ctx.get("use_fdr")) and any("sig_pos_q" in r for r in ct)
        add("<h2>三、局部系数统计</h2>")
        head = ("<tr><th>变量</th><th>最小值</th><th>25%</th><th>中位数</th>"
                "<th>均值</th><th>75%</th><th>最大值</th><th>显著正 (%)</th>"
                "<th>显著负 (%)</th>")
        if use_fdr:
            head += "<th>显著正<br>(FDR, %)</th><th>显著负<br>(FDR, %)</th>"
        add(head + "</tr>")
        for r in ct:
            row = ("<tr><td>%s</td><td>%s</td><td>%s</td><td>%s</td><td>%s</td>"
                   "<td>%s</td><td>%s</td><td>%s</td><td>%s</td>"
                   % (html.escape(str(r["name"])), _f(r["min"]), _f(r["p25"]),
                      _f(r["median"]), _f(r["mean"]), _f(r["p75"]), _f(r["max"]),
                      _f(r.get("sig_pos"), 1), _f(r.get("sig_neg"), 1)))
            if use_fdr:
                row += "<td>%s</td><td>%s</td>" % (_f(r.get("sig_pos_q"), 1),
                                                   _f(r.get("sig_neg_q"), 1))
            add(row + "</tr>")
        add("</table>")
        if use_fdr:
            add("<div class='note'>左两列“显著”按原始局部 t 检验 p&lt;0.05 判定；"
                "右侧两列按 <b>Benjamini-Hochberg FDR 校正</b>后的 q&lt;0.05 判定。"
                "一次分析会产生 n×变量数 个局部检验，未校正时假阳性会明显偏多，"
                "论文里建议引用 FDR 校正后的显著比例（图中三色分类图也按 q 值生成）。"
                "</div>")
        else:
            add("<div class='note'>“显著”指局部 t 检验 p&lt;0.05。若同一变量既有显著正、"
                "又有显著负的局部估计，说明该变量的作用方向随位置改变，"
                "这正是 GWR/MGWR 相对于全局回归的价值所在。</div>")

    # ---------- 全局诊断 ----------
    d = ctx.get("diag") or {}
    if d:
        add("<h2>四、诊断信息</h2>")
        vif_vals = _as_list(d.get("vif"))
        if len(vif_vals) > 1:
            add("<h3>4.1 多重共线性（VIF）</h3><table><tr><th>变量</th><th>VIF</th>"
                "<th>判断</th></tr>")
            names = ["常数项"] + list(ctx.get("x_names", []))
            for i, v in enumerate(vif_vals):
                if i == 0:          # 常数列不计 VIF
                    continue
                nm = names[i] if i < len(names) else "变量%d" % i
                judge = "—"
                if v == v and v is not None:
                    judge = ("可接受" if v < 5 else
                             ("偏高，需注意" if v < 10 else "严重共线，建议剔除或合并"))
                add("<tr><td>%s</td><td>%s</td><td>%s</td></tr>"
                    % (html.escape(str(nm)), _f(v, 3), judge))
            add("</table>")
        add("<h3>4.2 其他检验</h3><table><tr><th>检验</th><th>统计量</th>"
            "<th>p 值</th><th>说明</th></tr>")
        add("<tr><td>Jarque-Bera（残差正态性）</td><td>%s</td><td>%s</td>"
            "<td>%s</td></tr>"
            % (_f(d.get("jb"), 3), _p(d.get("jb_p")),
               "残差近似正态" if (d.get("jb_p") or 0) > 0.05 else "残差偏离正态"))
        add("<tr><td>Koenker BP（异方差）</td><td>%s</td><td>%s</td><td>%s</td></tr>"
            % (_f(d.get("bp"), 3), _p(d.get("bp_p")),
               "未检出显著异方差" if (d.get("bp_p") or 0) > 0.05
               else "存在异方差，宜用稳健标准误"))
        mi = d.get("moran") or {}
        add("<tr><td>Moran's I（残差空间自相关）</td><td>%s</td><td>%s</td><td>%s</td></tr>"
            % (_f(mi.get("I"), 4), _p(mi.get("p")),
               "残差已无显著空间自相关" if (mi.get("p") or 1) > 0.05
               else "残差仍存在空间自相关，模型可能遗漏了空间变量"))
        add("</table>")

    ls = ctx.get("local_stats") or {}
    if ls:
        add("<h3>4.3 局部诊断</h3><table><tr><th>指标</th><th>最小值</th>"
            "<th>中位数</th><th>最大值</th></tr>")
        for label, key in (("局部 R²", "local_r2"), ("局部条件数", "cond")):
            v = ls.get(key)
            if v:
                add("<tr><td>%s</td><td>%s</td><td>%s</td><td>%s</td></tr>"
                    % (label, _f(v[0], 3), _f(v[1], 3), _f(v[2], 3)))
        add("</table>")
        add("<div class='note'>局部条件数远大于 30 时，提示该位置附近存在较强的局部共线性，"
            "其系数估计不稳定。</div>")

    # ---------- 提示 ----------
    notes = ctx.get("notes") or []
    if notes:
        add("<h2>五、使用提示</h2>")
        for t in notes:
            cls = "note warn" if t.startswith("!") else "note"
            add("<div class='%s'>%s</div>" % (cls, html.escape(t.lstrip("!"))))

    # ---------- 方法 ----------
    add("<h2>六、方法与引用</h2>")
    add("<div class='note'>"
        "<b>模型</b>：y = Σ<sub>j</sub> β<sub>j</sub>(u<sub>i</sub>,v<sub>i</sub>)"
        " x<sub>ij</sub> + ε<sub>i</sub>，即每个位置 i 都有一套自己的回归系数。"
        "GWR 令所有变量共用同一带宽；MGWR 通过<b>迭代 GAM 反拟合</b>为每个变量单独"
        "选择带宽，从而区分“大尺度/全局”与“小尺度/局部”的作用过程。<br>"
        "<b>带宽选择</b>：目标函数 %s，自适应核按“邻居个数”计（含自身）。<br>"
        "<b>推断</b>：有效参数个数由各变量的反馈矩阵迹求得，系数标准误按 "
        "Var(β<sub>j</sub>) = σ²·Σ<sub>c</sub>(∂β<sub>j</sub>/∂y<sub>c</sub>)² 计算，"
        "局部 t 检验自由度取 n − tr(S)。"
        "</div>" % html.escape(str(ctx.get("criterion", "AICc"))))
    add("<div class='note' style='border-left-color:#2f6feb'>"
        "Fotheringham, A. S., Yang, W., &amp; Kang, W. (2017). Multiscale "
        "geographically weighted regression. <i>Annals of the American Association "
        "of Geographers</i>, 107(6), 1247–1265.<br>"
        "Li, Z., &amp; Fotheringham, A. S. (2020). Fast inference of multiscale "
        "geographically weighted regression with large data. <i>IJGIS</i>.<br>"
        "Oshan, T. M., et al. (2019). mgwr: A Python implementation of multiscale "
        "geographically weighted regression. <i>ISPRS IJGI</i>, 8(6), 269."
        "</div>")

    add("<div class='foot'>本报告由 QGIS 插件自动生成；所有统计量均基于输入图层的"
        "要素质心坐标计算（面图层取质心）。</div>")
    add("</body></html>")
    return "\n".join(parts)


def _fmt_bw(bw, fixed):
    if bw is None:
        return "—"
    try:
        bw = float(bw)
    except (TypeError, ValueError):
        return "—"
    if math.isinf(bw):
        return "全局（∞）"
    return ("%.1f" % bw) if fixed else ("%d" % int(round(bw)))


def _as_list(v):
    """把 None / list / numpy 数组统一成 list。"""
    if v is None:
        return []
    try:
        return list(v)
    except TypeError:
        return [v]


def _fmt_bw_vec(bws, fixed):
    vals = [_fmt_bw(b, fixed) for b in _as_list(bws)]
    if not vals:
        return "—"
    if len(set(vals)) == 1:
        return vals[0] + "（各变量相同）"
    return "%s ~ %s" % (vals[0], vals[-1]) if len(vals) > 1 else vals[0]


def _scale_hint(bw, n, fixed):
    """根据带宽相对样本量给出尺度解读。"""
    try:
        bw, n = float(bw), float(n)
    except (TypeError, ValueError):
        return "—"
    if fixed:
        return "—"
    r = bw / n if n else 0.0
    if r >= 0.9:
        return "接近全局，几乎无空间变异"
    if r >= 0.5:
        return "大尺度（缓变）"
    if r >= 0.2:
        return "中等尺度"
    return "小尺度（强局部）"
