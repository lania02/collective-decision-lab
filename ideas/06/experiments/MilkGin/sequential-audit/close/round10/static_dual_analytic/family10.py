# -*- coding: utf-8 -*-
"""R10 族先验区间核验：腔室/可行域检查 + 中心型 E 枚举 + 严格活动集符号判定。

与 R9 `family_r9` 的区别：
  - 取等策略（tie）种子来自族内连续优化的 float 活动集（仅诊断用，不进结论）；
  - 其余策略的 slack 判定全部用 Fraction 区间端点：
      above        : lo > tie_level（严格高于紧水平）
      indeterminate: 区间跨越 tie_level（符号未决，不计入 above）
      below        : hi < tie_level（低于紧水平，证书失败信号）
  - 合法下界 L0 = min_s lo(E_s) 为 Fraction 端点，不依赖 tie 分类。
"""
import os, sys
from fractions import Fraction as F

EXP = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..", ".."))
R8 = os.path.join(EXP, "close", "round8", "static_dual_analytic")
R9 = os.path.join(EXP, "close", "round9", "static_dual_analytic")
sys.path.insert(0, EXP); sys.path.insert(0, R8); sys.path.insert(0, R9)

import rigid  # noqa: E402
import family_r9 as fm9  # noqa: E402
from ivutil import IV, iev  # noqa: E402

VV = [rigid.kkt_mu.t, rigid.kkt_mu.q0, rigid.kkt_mu.q]


def chamber_check(x0, radius, h_iv):
    return fm9.chamber_check(x0, radius, h_iv)


def enumerate_E_centered(x0, radius, h_iv):
    return fm9.enumerate_E_centered(x0, radius, h_iv)


def _key(d, rule):
    return (tuple(d), tuple(int(x) for x in rule))


def strict_classify(entries, active_seed):
    """严格 Fraction 区间符号判定。

    active_seed: set[(d, rule)]，float 优化器给的取等候选（诊断种子）。
    返回 dict：ties/above/indeterminate/below/tie_level/L0/L1。
      tie_level = min lo(ties)；L1 = min hi(所有策略)（族值上界包络）。
    """
    seed = {_key(d, r) for d, r in active_seed}
    ties, others = [], []
    for d, rule, lo, hi in entries:
        (ties if _key(d, rule) in seed else others).append((d, rule, lo, hi))
    if ties:
        tie_level = min(lo for _, _, lo, _ in ties)
    else:
        tie_level = min(lo for _, _, lo, _ in entries)
    above, indet, below = [], [], []
    for d, rule, lo, hi in others:
        if lo > tie_level:
            above.append((d, rule, lo, hi))
        elif hi < tie_level:
            below.append((d, rule, lo, hi))
        else:
            indet.append((d, rule, lo, hi))
    L0 = min(lo for _, _, lo, _ in entries)
    L1 = min(hi for _, _, hi, _ in entries)
    return dict(ties=ties, above=above, indeterminate=indet, below=below,
                tie_level=tie_level, L0=L0, L1=L1)


def lower_bound(entries):
    return min(lo for _, _, lo, _ in entries)
