# -*- coding: utf-8 -*-
"""R12 族先验区间核验：口径复用 R11 `family11`，不重复实现分类规则。

- 腔室/可行域检查、中心型 E 枚举、Fraction 严格活动集符号判定均委托 R11；
- R12 仅扩展盒分档（cert12 TIERS），分类口径保持一致：
  above `lo>tie_level` / indeterminate 跨档 / below `hi<tie_level`；
  合法下界 L0=min_s lo(E_s)，与分类无关。
"""
import os, sys
from fractions import Fraction as F

EXP = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..", ".."))
R11 = os.path.join(EXP, "close", "round11", "static_dual_analytic")
sys.path.insert(0, R11)

import family11 as _fm11  # noqa: E402

chamber_check = _fm11.chamber_check
enumerate_E_centered = _fm11.enumerate_E_centered
strict_classify = _fm11.strict_classify
lower_bound = _fm11.lower_bound
