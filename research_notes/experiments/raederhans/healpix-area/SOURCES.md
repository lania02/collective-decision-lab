# 先例核对与贡献边界

核对日期为 2026 年 12 月 26 日。按单位球、标准 HEALPix、仅取四角、短大圆弧、精确球面面积、真面积为分母、全网最大绝对偏差七个条件比对。另查分环位置、有限分辨率、1% 门槛及全网平均值。检索未覆盖所有私有代码、未索引文件或未公开论文，未检出同题证明不能证明优先权。

## 1　直接先例

**最接近的工作来自 Astro-CS-Database。** 该库的 [Issue 15](https://github.com/fujiaze/Astro-CS-Database/issues/15) 把天文重建时的局部面积偏差与总通量闭合分开。以下三项按其指定提交 217e56d99dab32041d1ecbab0564042d1883dfd3 核对。

- [几何推导 D2](https://github.com/fujiaze/Astro-CS-Database/blob/217e56d99dab32041d1ecbab0564042d1883dfd3/%E5%AE%9E%E9%AA%8C/healpix-polar/docs/DERIVATIONS-P3.md#L48-L72) 已明确写出触极格面积比极限 $2\sqrt2/\pi$，相对低估约 9.968368%，绝对面积亏缺的首项为 $(\pi-2\sqrt2)/(3N^2)$。同一节在实验总结中还给出了 16 个超出 1% 的像元及其环号。这些信息不主张首创。
- [第一套审计脚本的假设与方法](https://github.com/fujiaze/Astro-CS-Database/blob/217e56d99dab32041d1ecbab0564042d1883dfd3/%E5%AE%9E%E9%AA%8C/healpix-polar/code/audit/route1/e2_polar_pixel_limit.py#L1-L28) 将第一环、第三环的排序列为待核假设。[枚举范围](https://github.com/fujiaze/Astro-CS-Database/blob/217e56d99dab32041d1ecbab0564042d1883dfd3/%E5%AE%9E%E9%AA%8C/healpix-polar/code/audit/route1/e2_polar_pixel_limit.py#L130-L173) 为 $N=2,4,\ldots,256$ 的八个二幂值。第一套第 142–146 行对每环先取带符号误差的最大值，再在环间取最小值，1% 计数只统计低估。[第三套脚本](https://github.com/fujiaze/Astro-CS-Database/blob/217e56d99dab32041d1ecbab0564042d1883dfd3/%E5%AE%9E%E9%AA%8C/healpix-polar/code/audit/route3/exp02_polar_limit.py#L21-L65) 对全网取最小带符号误差，用绝对偏差统计超过 1% 的格数，并检查最后四个二幂等级的计数是否均为 16。两套脚本的指标不能混用。检阅了脚本，未执行第三方研究代码。
- [另一份单格计算](https://github.com/fujiaze/Astro-CS-Database/blob/c5fee09fedb97ccbe39cb47ea0985e0d8a339db2/docs/science/foundation/SPHERICAL_DRIZZLE.md#L287-L299) 还给出了 $N=8192$ 时触极格约 $-9.96836814\%$ 的数值。它增加了对单格极限的数值支持。
- [实验报告](https://github.com/fujiaze/Astro-CS-Database/blob/217e56d99dab32041d1ecbab0564042d1883dfd3/%E5%AE%9E%E9%AA%8C/healpix-polar/REPORT_experiment.md#L59-L63) 与[研究稿](https://github.com/fujiaze/Astro-CS-Database/blob/217e56d99dab32041d1ecbab0564042d1883dfd3/%E5%AE%9E%E9%AA%8C/healpix-polar/REPORT_paper.md#L55-L64) 的侧重不同。前者包含几何试验，后者研究真实边界、交叠和通量。在上述可见材料中未找到对每个整数 $N$ 排除其他竞争像元的证明。尤其要区分绝对立体角亏缺的首项与本文相对偏差的二阶修正系数 $(5\sqrt2-4)/(6\pi)$。

**UXarray 已观察到最大误差在细分后仍接近 10%。** [固定版文档](https://uxarray.readthedocs.io/en/v2026.09.0/user-guide/healpix.html#healpix-equal-area-property) 记录了 0–7 级的面积比较。该页还有四阶三角求积示例。[Issue 1236](https://github.com/UXARRAY/uxarray/issues/1236) 在最低分辨率报告了几何面积偏差。[PR 1379](https://github.com/UXARRAY/uxarray/pull/1379) 使默认面积采用理论等面积值，[PR 1577](https://github.com/UXARRAY/uxarray/pull/1577) 保留数值求积并展示面积比。原 Issue 给出的触极值约为 0.943496，精确大圆模型为 0.943137。两种口径的结果不能直接对表。

[SatelliteGridding 的四角说明](https://github.com/cfranken/SatelliteGridding/blob/96d4c61c55de4b45aa77979493adb485d5aebd19/docs/src/healpix.md#L152-L155) 也把约一成的差异定位到了触极像元。[JuliaGeo 的边界实现](https://github.com/JuliaGeo/DiscreteGlobalGrids.jl/blob/main/src/systems/HEALPix/system.jl#L85-L109) 每条边用八段大圆近似，是另一种离散几何。

## 2　几何依据与相邻文献

| 来源 | 支持的事实、与本题的区别 |
|---|---|
| [Górski 等，HEALPix 第 V 节](https://arxiv.org/html/astro-ph/0409513v1#S5.SS3) · [Calabretta，投影方程](https://arxiv.org/abs/astro-ph/0412607) | 原像元曲边与等面积性，极区和赤道带的角点推导。分界处用两套公式各算一侧。 |
| [healpy 分辨率说明](https://healpy.readthedocs.io/en/latest/generated/healpy.pixelfunc.isnsideok.html) · [Astropy 的像元顶点接口](https://docs.astropy.org/projects/astropy-healpix/en/stable/boundaries.html) | 区分 RING 的整数分辨率和 NESTED 的二幂。层次性未用于证明。Astropy 2.0.1 的高级接口在此次环境中限制为二幂，step=1 取四角。 |
| [Van Oosterom 与 Strackee，1983](https://doi.org/10.1109/TBME.1983.325207) | 三角形立体角的行列式公式。本文分别按北极扇形和公共纬度对角线求积。 |
| [Swanson 等，2008，第 4.1 节](https://arxiv.org/pdf/0711.4352#page=10) | MANGLE 用每条边的两个端点与中点决定一个圆，报告平均面积误差。一般圆和短大圆的区别会改变误差规律。 |
| [Kmoch 与 Vasilyev，DGGS 数据补充 v4](https://zenodo.org/records/11125478) · [四角提取](https://github.com/LandscapeGeoinformatics/dggs_comparisons/blob/v4.0.0/healpy_helper.py#L56-L68) · [面积实现](https://github.com/LandscapeGeoinformatics/dggs_comparisons/blob/v4.0.0/cell_stats/compute_area_zsc_hpc.py#L20-L40) | 标准 HEALPix 用四个角，投到以各格形心为中心的 Lambert 等面积平面后计算直边多边形面积。本文使用北极投影直弦作中间比较，最终控制的是球面大圆多边形。rHEALPix 是另一种网格。 |
| [cf-python 重映射说明](https://ncas-cms.github.io/cf-python/method/cf.Field.regrids.html#cf.Field.regrids) · [四顶点实现](https://github.com/NCAS-CMS/cf-python/blob/1116789545dcacd40183ef8db5174fa9a281a578/cf/data/dask_utils_healpix.py#L323-L342) | 将 HEALPix 转为 UGRID 并用大圆弧连接四角，是真实使用场景。文档对高分辨率重映射精度的定性讨论没有指定本文的最大单格面积指标。 |
| [Grid4Earth 的保守重映射](https://grid4earth.eu/healpix-resample/user-guide/regrid_to_healpix_overlap_conservative.html) | 在 HEALPix 等面积投影中计算与源网格的交叠，目标单元保持真实曲边。 |
| [Chen 等，2026，第 2.2 节](https://gmd.copernicus.org/articles/19/6545/2026/#section2.2) | 重网格的边界替换会改变积分域。文中讨论多类边与几何谓词，本题只测单格总面积，不推出任意交集或通量误差上界。 |

## 3　预印本和 GitHub 复查

查阅了 arXiv 标题、摘要和全文索引，alphaXiv 近期结果，期刊原文及 GitHub 的代码、Issue、PR。代表性排除项如下。

- [The Spherical Cap Discrepancy of HEALPix Points](https://arxiv.org/abs/2203.07552) 研究中心点落入球冠的计数偏差。[Aliasing in Spherical Needlet Analysis](https://arxiv.org/abs/2612.40907) 研究求积造成的混叠。两者都不以四角球面多边形的面积为对象。
- [Small cells in great-circle arrangements](https://arxiv.org/abs/2611.15244) 分析完整大圆排列中的格子。HEALPix 使用的是指定端点间的有限弧，延长成完整大圆会引入额外交点。
- [KELP v1.0](https://arxiv.org/abs/2611.18528) 处理网格上的粒子轨迹，[UniTriSplat](https://arxiv.org/abs/2606.29794) 使用球面光栅化。核读所见内容未给出这里的面积极值定理。

检索式包括 HEALPix great circle arcs area error、polar pixels geodesic quadrilateral maximum、HEALPix area discrepancy regridding、HEALPix 四角弦亏缺、9.968368、0.900316316、2√2/π 等。可回放 [GitHub 讨论检索](https://github.com/search?q=%22HEALPix%22+%22area+error%22+polar&type=issues) 和[代码检索](https://github.com/search?q=%22HEALPix%22+%22great+circle%22+%22area+error%22&type=code)。只搜常数曾漏掉最接近的推导，最终从 Issue 中的目录和具体提交追到原文件。代码索引有频率限制和漏索，不以返回数量作新颖性证据。

提交研究计划前核对了两个仓库的完整 Issue 与 PR 列表，含已关闭项。[上游](https://github.com/lania02/collective-decision-lab/pulls?q=is%3Apr) 14 个 PR，[个人仓库](https://github.com/raederhans/collective-decision-lab/pulls?q=is%3Apr) 9 个 PR，两边均无单独 Issue 或同题记录。原编号 01–14 与这次应用数学候选排序无关。

第二轮又核对了 geodesic area、polar pixels、authalic distortion、cell area extrema、DGGS projected area、HEALPix grid moment 和 great-circle remapping 等组合。补查的 [Hex9](https://arxiv.org/abs/2608.00022) 处理椭球离散网格，[SMART](https://arxiv.org/html/2609.11181v1) 研究弱透镜孔径质量。所查材料中没有找到同一几何模型下从全网极值到平均绝对误差、均方根误差和各阶矩的通式。两个零结果的代码查询也漏掉了已手工核实的直接前作，因而不把搜索命中数作为优先权证明。

## 4　可复核的增量

这里把已有的触极极限和数值排序视作起点。本文给出所有整数分辨率的最大偏差和精确位置，证明单调性及二阶系数，完成最大正偏差与次大绝对偏差的分类，给出恰好 16 格超出 1% 的精确门槛，并推导全网平均绝对偏差的对数首项。第二轮进一步求出平均误差的常数项和余项阶，以及所有正阶绝对矩的渐近常数。详见[中文主证明](PROOF.md)、[英文稿](paper/healpix-area.pdf)和[第二轮复核](review/REPORT.md)。尚未经过外部同行评议。
