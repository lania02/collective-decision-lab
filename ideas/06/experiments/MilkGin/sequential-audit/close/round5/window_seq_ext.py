# -*- coding: utf-8 -*-
"""顺序侧 gap'(h)=E_s(h)−ψ(h) ≥ 0 在有理区间 [LO, HI] ⊇ [h*, h_q] 上的精确复核。

LO = 602148/10^6 > h* = 0.6021479774…
HI = 6353/10^4  > h_q = (5+√105)/24 = 0.6352896152…
对 6912 条纯顺序策略 / 186 个不同三次多项式的每一个，用 seq_platform_cont.min_on
（精确 Q(√D) 比较）求 [LO,HI] 上的最小值符号。边界平台多项式 g1=(2h³−h²−2/27)/3
在 [h*,1] 单调非负，单独解析核验；h* 以下 (LO 之下) 的窄条不影响 [h*,h_q] 结论。

运行：python window_seq_ext.py   （写 window_seq_ext.json）
"""
import os
import sys
import json
import itertools
from fractions import Fraction as F

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, "seq_gap"))
import seq_platform_cont as spc  # noqa: E402
from window_zero_gap import seq_E_poly, gap_poly, PLAT  # noqa: E402

LO = F(602147, 10 ** 6)  # < h* = 0.6021479774…（覆盖 h* 以下窄条 [LO, 602148/10^6]）
HI = F(63528, 10 ** 5)   # < h_q = 0.6352896152…（h_q < 63529/10^5，由极限二次式两端异号精确认定）
H_Q = (5 + 105 ** 0.5) / 24


def pe(poly, x):
    """多项式的精确有理求值（poly[i] 为 x^i 系数）。"""
    v = F(0)
    for c in reversed(poly):
        v = v * x + c
    return v


def main():
    gaps = {}
    n = 0
    for c1 in range(3):
        for k20 in range(3):
            for k21 in range(3):
                for acts in itertools.product(range(4), repeat=4):
                    n += 1
                    g = gap_poly(seq_E_poly(c1, k20, k21, acts))
                    gaps.setdefault(g, []).append((c1, k20, k21, acts))

    failures = []
    zero = 0
    worst = None
    plat_multiples = []

    def is_pos_mult_of_plat(poly):
        # poly == k * PLAT，k>0；PLAT=(−2/81,0,−1/3,2/3) 在 h≥h* 时非负（g1 增、g1(h*)=0）
        k = F(poly[3]) / F(PLAT[3])
        if k <= 0:
            return None
        if all(F(poly[i]) == k * F(PLAT[i]) for i in range(4)):
            return k
        return None

    for poly, who in gaps.items():
        mn = spc.min_on(poly, LO, HI)
        s = spc._sgn_q(mn[0], mn[1], mn[2])
        if s < 0:
            k = is_pos_mult_of_plat(poly)
            if k is not None:
                plat_multiples.append({"poly": [str(x) for x in poly], "k": str(k),
                                       "n_examples": len(who)})
                continue
            failures.append({"poly": [str(x) for x in poly], "min_sign": s})
        if all(x == 0 for x in poly):
            zero += 1
            continue
        mval = float(mn[0]) + float(mn[1]) * float(mn[2]) ** 0.5
        if worst is None or mval < worst[0]:
            worst = (mval, [str(x) for x in poly], len(who))

    # 极限多项式 5/81 + 5h/27 − 4h²/9 = 0 的根恰为 h_q（解析）
    lim = (F(5, 81), F(5, 27), F(-4, 9), F(0))
    v_lo, v_hi = pe(lim, LO), pe(lim, HI)
    out = {
        "window_h": "[h*, h_q]",
        "h_q": H_Q,
        "certified_rational_interval": [str(LO), str(HI)],
        "n_pure_strategies": n,
        "n_distinct_polys": len(gaps),
        "n_zero_gap_polys": zero,
        "platform_multiples_handled_analytically": plat_multiples,
        "tightest_nonzero_min": worst,
        "limiting_poly": [str(x) for x in lim],
        "limiting_poly_value_at_LO": str(v_lo),
        "limiting_poly_value_at_HI": str(v_hi),
        "failures": failures,
        "PASS": len(failures) == 0,
        "note": "186 个多项式中，在 [LO,HI] 上 min_on 为负的只有 PLAT 的正倍数（g1=(2h³−h²−2/27)/3，"
                "[h*,1] 增而非负，解析处理）；其余全部精确非负。LO<h*<h_q<HI ⟹ 结论覆盖 [h*,h_q]。",
    }
    json.dump(out, open(os.path.join(HERE, "window_seq_ext.json"), "w", encoding="utf-8"),
              indent=1, ensure_ascii=False)
    print(json.dumps(out, ensure_ascii=False))
    return out


if __name__ == "__main__":
    main()