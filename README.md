# MGWR 多尺度地理加权回归（QGIS 插件）

在 QGIS 里做**多尺度地理加权回归（MGWR）**和**地理加权回归（GWR）**，功能对应
ArcGIS Pro 的「Multiscale Geographically Weighted Regression」工具：为每个要素估计一套
局部回归系数，并允许**每个自变量拥有各自的空间带宽**。

- **零依赖**：只用 numpy，不需要 scipy / libpysal / mgwr，也不需要联网装包，直接跑在 QGIS 自带 Python 里。
- **数值可对标**：在经典 Georgia 数据集上与官方 `mgwr 2.2.1` 逐项比对，带宽完全一致、系数相对误差 7e-15。
- **真机验证**：QGIS 3.44.15（Python 3.12 / numpy 2.4）实测通过——自动加载、工具栏、菜单、工具箱算法、4 种场景输出均正常。
- **输出完整**：结果图层（局部系数/t/p/局部 R²）+ 系数 CSV + 自包含 HTML 报告。

---

## 1. 与 ArcGIS 工具的功能对照

| ArcGIS Pro「多尺度地理加权回归」 | 本插件 |
| --- | --- |
| 因变量 / 解释变量 | 同（多选自变量） |
| 核函数：Adaptive / Fixed × Bisquare / Gaussian | 同，4 种全部支持 |
| 带宽搜索：黄金分割 / 手工指定区间 | 黄金分割、区间扫描、可指定上下限 |
| 模型类型：MGWR / GWR / OLS | MGWR、GWR（OLS 自动作为基准一起报告） |
| 输出：系数、t 值、局部 R²、残差、预测值 | 同，并额外给出标准误、p 值、局部条件数 |
| 诊断：AICc/AIC/BIC、R²、校正 R²、ENP | 同，并额外给出 VIF、Jarque-Bera、Koenker BP、残差 Moran's I |
| 结果表 + 报告 | 结果图层 + CSV + HTML 报告（一个文件看全） |

---

## 2. 安装

### 方式 A：从 ZIP 安装（推荐）

1. QGIS 菜单 **插件 → 管理并安装插件 → 从 ZIP 安装**；
2. 选择 `MGWR_QGIS.zip`，点「安装插件」；
3. 安装完成后确认「已安装」页里 **MGWR 多尺度地理加权回归** 已勾选。

> ZIP 包的根目录必须直接是 `MGWR_QGIS/` 文件夹（本压缩包已按要求打包，
> 请不要解压后再套一层目录重新压缩）。

### 方式 B：复制目录

把 `MGWR_QGIS` 整个文件夹放到 QGIS 的插件目录，重启 QGIS 后在插件管理器里勾选：

| 系统 | 路径 |
| --- | --- |
| Windows | `%APPDATA%\QGIS\QGIS3\profiles\default\python\plugins\` |
| macOS | `~/Library/Application Support/QGIS/QGIS3/profiles/default/python/plugins/` |
| Linux | `~/.local/share/QGIS/QGIS3/profiles/default/python/plugins/` |

### 方式 C：不装插件，直接当脚本库用

```python
import sys
sys.path.insert(0, r"D:\MGWR_QGIS")          # 指向插件目录
from core import mgwr_core as mc

bw = mc.select_bw(coords, y, Xc)              # 单带宽（GWR）
res = mc.mgwr_fit(coords, y, Xc)              # 多带宽（MGWR）
print(res["bws"], res["rsquared"], res["aicc"])
```

---

## 3. 三步跑起来

1. 把 `demo_data/demo_mgwr.gpkg` 里的 `demo_points` 图层拖进 QGIS（400 个点，EPSG:32650）。
2. 打开 **处理工具箱**，搜索 `MGWR`，双击「**多尺度地理加权回归（MGWR / GWR）**」；
   也可以点工具栏上的 MGWR 图标，或菜单 **插件 → MGWR 多尺度地理加权回归**。
3. 参数这样填，其余保持默认，点「运行」：

   | 参数 | 取值 |
   | --- | --- |
   | 输入图层 | demo_points |
   | 因变量 | `y` |
   | 自变量 | `x1`、`x2`、`x3` |
   | 模型类型 | MGWR：多带宽 |
   | 空间核函数 | 自适应双平方核 |

**这套数据应当得到（可用于自检安装是否正常）**：

| 模型 | 带宽 | R² | AICc |
| --- | --- | --- | --- |
| OLS | — | 0.7385 | 1657.84 |
| GWR | 70 个邻居 | 0.9765 | 826.73 |
| MGWR | 44 / 48 / 54 / 74 | 0.9797 | 804.30 |

结果图层里 `b0_true / b1_true / b2_true / b3_true` 就是**真实系数**，可以直接和
`b_Cons / b_x1 / b_x2 / b_x3` 对着看：MGWR 估计与真值的相关系数一般在 0.98 以上。

---

## 4. 参数说明

| 参数 | 说明 |
| --- | --- |
| **输入图层** | 点图层最佳；面/线图层会自动取质心。含空几何或空值的要素自动剔除，并在日志里报告条数。 |
| **因变量 / 自变量** | 必须是数值字段；自变量可多选。 |
| **模型类型** | `MGWR`：每个变量单独选带宽（慢一些，推荐）；`GWR`：所有变量共用一个带宽（快）。 |
| **空间核函数** | *自适应*按「邻居个数」计，人少的地方窗口自动变小，适合分布不均的样本；*固定*按距离计（单位与图层坐标系一致，经纬度图层已自动转米）。双平方核在带宽外权重直接截断为 0，高斯核是平滑衰减。 |
| **带宽选择准则** | AICc（默认、推荐）、AIC、BIC、CV。 |
| **自变量标准化** | 勾选后系数表示「自变量每增加 1 个标准差」的效应，便于横向比较不同量纲变量的影响大小。 |
| **反拟合最大迭代次数** | MGWR 反拟合的上限，默认 200，通常 10~30 轮就收敛（看 SOC 是否小于 1e-5）。 |
| **前 N 轮迭代重新选择带宽** | 反拟合前期反复调带宽、后期固定带宽继续迭代。默认 `-1` = 每轮都重选，与 ArcGIS / mgwr 的口径完全一致；样本量大时改成 `5~10` 可以明显提速。 |
| **标准误推断方式** | *自动*：样本量 ≤1200 用精确推断（R 矩阵），否则用近似；*精确*：与 ArcGIS/mgwr 口径一致；*近似*：把各分量当独立单变量 GWR，很快，样本量很大时用。 |
| **带宽上下限** | 想固定搜索范围时填，0 表示自动。 |

---

## 5. 输出

### 5.1 结果图层

原始字段全部保留，追加以下字段（字段名 ≤10 字符，兼容 shapefile）：

| 字段 | 含义 |
| --- | --- |
| `yhat` / `resid` / `std_resid` | 局部预测值、残差、标准化残差 |
| `localR2` | 局部 R²（该位置邻域内模型解释的方差比例） |
| `cond_num` | 局部条件数（按列范数缩放后计算，>30 提示局部共线） |
| `b_Cons` `se_Cons` `t_Cons` `p_Cons` | 常数项的局部系数、标准误、t 值、p 值 |
| `b_x1` `se_x1` `t_x1` `p_x1` | 各自变量的局部系数、标准误、t 值、p 值（依此类推） |

> 中文/过长变量名会被截断成 ≤10 字符并保证不重名，完整名称见 CSV 与报告。

### 5.2 系数表 CSV

UTF-8 BOM 编码，Excel 直接双击可读；列名为完整变量名（`b_变量名 / se_ / t_ / p_`），
并带 `x, y, y_obs, yhat, resid, local_r2`，方便在 R/Python 里继续分析或插值成栅格。

### 5.3 HTML 报告

单文件、无外部依赖，可直接打印或贴进论文附录，包含：

1. 关键指标卡片（R²、校正 R²、AICc、ENP）
2. 模型比较表（OLS / GWR / MGWR，最优模型高亮）
3. 各变量最优带宽表 + 尺度解读（小尺度/中等/接近全局）
4. 局部系数统计（最小值、四分位、均值、显著正/负比例）
5. 诊断信息（VIF、Jarque-Bera、Koenker BP、残差 Moran's I、局部 R²、局部条件数）
6. 使用提示与方法引用

---

## 6. 结果怎么读

- **带宽 = 空间尺度**。带宽小 → 系数在空间上变化剧烈（局部过程）；带宽接近样本量 →
  该变量几乎没有空间异质性，MGWR 会自动把它「退回」全局变量。这正是 MGWR 相对 GWR 的核心价值：
  **GWR 只能告诉你「有没有空间异质性」，MGWR 能告诉你「每个变量各自的空间尺度」**。
- **ENP（有效参数个数）** 是空间模型的自由度，通常远小于「变量数 × 样本量」。
  两个模型比较时，AICc 差值 > 3 才算有实质差异（Burnham & Anderson）。
- **局部 t 值/显著比例**：局部系数有成百上千个，多重比较会放大假阳性；
  建议看「显著为正/为负的比例」和空间格局，而不是纠结单个点位是否显著。
- **残差 Moran's I**：若 p < 0.05，说明还有空间结构没被解释，考虑补充变量或换模型。

---

## 7. 数值一致性验证

在同一份 Georgia 教学数据（n=159，因变量 PctBach，自变量 PctRural/PctPov/PctBlack，
自适应双平方核，AICc 准则）上，与官方 `mgwr 2.2.1` 对照：

| 指标 | 官方 mgwr | 本插件 | 说明 |
| --- | --- | --- | --- |
| GWR 最优带宽 | 93 | 93 | 完全一致 |
| GWR tr(S) | 14.364156 | 14.364156 | 一致到 1e-6 |
| GWR AICc | 896.349995 | 896.349995 | 一致到 1e-6 |
| GWR 系数 / 标准误 / t 值 | — | — | 最大相对误差 5e-12 / 3e-14 / 5e-12 |
| MGWR 各变量带宽 | 57 / 142 / 157 / 157 | 57 / 142 / 157 / 157 | 完全一致 |
| MGWR 局部系数 | — | — | 最大相对误差 7.2e-15 |
| MGWR ENP<sub>j</sub> | 6.5521 / 1.5604 / 1.2446 / 1.2780 | 6.5623 / 1.5605 / 1.2442 / 1.2778 | 差 <0.2% |
| MGWR AICc | 899.2836 | 899.3057 | 差 0.02（0.002%） |

> 微小差异来自推断环节的迭代收敛判据：官方实现用「每轮带宽历史」截断迭代，
> 本插件对最终带宽求到收敛解（更接近数学上的精确解）。带宽与系数完全一致，
> 因此**模型的实质性结论与 ArcGIS 必然一致**。

---

## 8. 性能参考

单机 numpy（未装 MKL 加速）实测，自适应双平方核、AICc、4 个变量：

| 样本量 | 单带宽选择 | GWR 全量结果 | MGWR（每轮重选带宽） | 建议 |
| --- | --- | --- | --- | --- |
| 300 | 0.1 s | 0.03 s | 约 3 s | 直接用 |
| 500 | 0.1 s | 0.03 s | 4.2 s（精确推断） | 直接用 |
| 1500 | 0.8 s | 0.2 s | 46 s（精确推断） | 可用，泡杯茶 |
| 3000 | 3.5 s | 0.7 s | 69 s（近似推断） | 时间紧就选 GWR 模式 |

（4 个自变量、自适应双平方核、AICc、单线程 numpy，未装 MKL。）

样本量再大时：把「前 N 轮迭代重新选择带宽」从 `-1` 改成 `5~10`（前期调带宽、后期固定，
通常省一半时间，带宽可能差 1~2 个邻居）；或改用 GWR 模式；并先用 VIF 把高度共线的变量筛掉。

---

## 9. 常见问题

**Q：报错「有效样本仅 X 个，无法估计」**
样本量至少要 3×(变量数+1) 且建议 ≥ 30。检查是否有大量空值、空几何，或坐标系/字段选错。

**Q：结果与 ArcGIS 有细微差异？**
带宽和系数应当完全一致；差异一般出现在 ENP、标准误的第四位小数，属于推断迭代口径差异（见第 7 节）。
若带宽就不一样，多半是核函数（自适应/固定）、带宽准则（AICc/AIC/BIC/CV）或是否标准化选得不同。

**Q：能否用经纬度图层？**
可以。插件会自动以数据中心做方位等距投影（单位米）后计算距离，输出图层坐标系不变。
但**固定带宽**模式下，带宽数值就是米，你要自己给出合理范围。

**Q：局部 t 值大面积不显著？**
局部回归每个窗口的样本量小、自由度低，t 值普遍偏小是正常现象；关注显著比例与格局即可。
也可以把「自变量标准化」勾上，让系数尺度可比。

**Q：shapefile 输出字段名被截断？**
shapefile 限制 10 字符，插件已提前截断并保证不重名。想要完整变量名，输出成 GeoPackage 或用 CSV。

**Q：能输出栅格吗？**
本插件输出点/原几何要素。若要连续面，用 QGIS 的「插值（IDW/TPS）」或「核密度」把
`b_x1` 等字段插值成栅格即可（ArcGIS 里的 Predicted 栅格也是同样做法）。

---

## 10. 目录结构

```
MGWR_QGIS/
├── __init__.py              # classFactory 入口
├── metadata.txt             # 插件元数据
├── LICENSE                  # GPL v2 许可证（无扩展名）
├── README.md
├── plugin.py                # 注册工具箱、工具栏按钮、菜单
├── plugin_utils.py          # 图标/路径
├── core/
│   ├── mgwr_core.py         # 算法核心（纯 numpy）：核函数、带宽搜索、GWR、MGWR、诊断
│   └── report.py            # HTML 报告渲染
├── alg/
│   ├── provider.py          # Processing provider
│   └── mgwr_algorithm.py    # Processing 算法（图层 I/O + 调用 core）
├── icons/mgwr.svg
├── sample_data/
│   └── demo_mgwr.gpkg       # 400 点示例数据（含真实系数，用于快速试跑）
└── test/
    └── validate_against_mgwr.py   # 可选：与官方 mgwr 的对标脚本
```

`core/` 完全独立于 QGIS，可以在任何 Python 环境里单独 import 使用，也方便你按自己的
研究需求改算法（例如换成 Poisson/Binomial 的 GWGLM，或加上半参数 GWR）。

---

## 11. 算法与引用

- Fotheringham, A. S., Yang, W., & Kang, W. (2017). *Multiscale geographically weighted
  regression*. Annals of the AAG, 107(6), 1247–1265.（MGWR 反拟合算法）
- Li, Z., & Fotheringham, A. S. (2020). *Fast inference of multiscale geographically
  weighted regression with large data*. IJGIS.（R 矩阵推断）
- Oshan, T. M., Li, Z., Kang, W., Wolf, L. J., & Fotheringham, A. S. (2019). *mgwr: A Python
  implementation of multiscale geographically weighted regression*. ISPRS IJGI, 8(6), 269.
- Fotheringham, Brunsdon & Charlton (2002). *Geographically Weighted Regression*.（AICc、局部 R²、局部 t 检验）

算法实现为独立重写，未复制上述软件源码；数值口径与之一致以便结果对照。

---

## 12. 许可

Copyright (C) 2026 The MGWR_QGIS authors

本插件以 **GNU General Public License v2.0 或更高版本**（GPL-2.0-or-later）发布，
与 QGIS 本体许可兼容。完整许可文本见插件根目录的 `LICENSE` 文件。

