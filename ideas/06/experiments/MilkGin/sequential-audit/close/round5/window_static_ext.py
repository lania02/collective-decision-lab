# -*- coding: utf-8 -*-
"""静态侧 ψ 下界的全区间精确核验（把 block3 的窗口从 5/8 延到 h_q 以上，并消掉 h* 窄条）。

目的：与 seq_gap/window_zero_gap.py 的顺序侧结论配合，证明
    h ∈ [h*, h_q] 时 F_s(h) = F_q(h) = c·ψ(h)   ⇒  gap(κ)=0, κ* ≥ 1+h_q,
    h_q = (5+√105)/24 ≈ 0.635289615248。

做法：复用 platform_end/block3_window.enumerate_gaps() 的 960 条静态纯策略的
gap'_s(h) = E_s(h) − ψ(h) 三次 Fraction 多项式；在有理区间
    LO = 602147/10^6 < h* = 0.6021479774…
    HI = 6353/10^4  > h_q = 0.6352896152…
上用 platform_common.min_on_exact 精确求最小值（Q(√D) 符号比较）。
唯一例外是 −gψ（恒选 MAJ 策略）：h < h* 时为负，故只在 [h*_hi, HI] 上核验。

运行：python window_static_ext.py   （写 window_static_ext.json）
"""
import os
import sys
import json
from fractions import Fraction as F

HERE = os.path.dirname(os.path.abspath(__file__))
PE = os.path.join(HERE, "platform_end")
sys.path.insert(0, PE)
import platform_common as pc  # noqa: E402
from block3_window import enumerate_gaps, NEG_G_PSI  # noqa: E402

LO = F(602147, 10 ** 6)   # < h*
HI = F(6353, 10 ** 4)    # > h_q
H_Q = (5 + 105 ** 0.5) / 24


def main():
    gaps, n = enumerate_gaps()
    zero, exceptions, failures, rows = [], [], [], []
    for poly, who in gaps.items():
        trim = pc.poly_trim(poly)
        if all(x == 0 for x in trim):
            zero.append({"poly": [str(x) for x in poly], "n": len(who)})
            continue
        if trim == NEG_G_PSI:
            # −gψ ≥ 0 于 [h*, HI]；在此区间端点取正且无根即证
            v_hi = pc.poly_eval(poly, pc.H_STAR_HI)
            nroot = pc.sturm_count(poly, pc.H_STAR_HI, HI)
            ok = v_hi >= 0 and nroot == 0
            exceptions.append({"poly": [str(x) for x in poly], "g(h*_hi)": str(v_hi),
                               "roots_in_(h*_hi,HI)": nroot, "ok": ok})
            if not ok:
                failures.append(exceptions[-1])
            continue
        mn = pc.min_on_exact(poly, LO, HI)
        sgn = pc.spc._sgn_q(mn[0], mn[1], mn[2])
        rows.append({"poly": [str(x) for x in poly], "min_sign": sgn,
                     "min": str(float(mn[0]) + float(mn[1]) * float(mn[2]) ** 0.5),
                     "n_examples": len(who)})
        if sgn < 0:
            failures.append(rows[-1])

    rows.sort(key=lambda r: float(r["min"]))
    out = {
        "window_h": "[h*, h_q]",
        "h_q": H_Q,
        "certified_rational_interval": [str(LO), str(HI)],
        "contains_interval": "LO < h* (0.6021479774) < h_q (0.6352896152) < HI",
        "psi_poly": "2h-1 + h^2(1-2h)/3 + 2/81",
        "n_pure_strategies": n,
        "n_distinct_polys": len(gaps),
        "n_zero_gap": len(zero),
        "exceptions_gpsi": exceptions,
        "tightest_nonzero": rows[:3],
        "failures": failures,
        "PASS": len(failures) == 0,
        "note": "静态 960 纯策略 gap'=E_s−ψ 在 [LO,HI] 全非负（精确 min_on_exact）；"
                "ψ 策略（block2）给上界 sup Φ=ψ(h) ⟹ F_s(h)=ψ(h) 于 [h*,h_q]。",
    }
    json.dump(out, open(os.path.join(HERE, "window_static_ext.json"), "w", encoding="utf-8"),
              indent=1, ensure_ascii=False)
    print(json.dumps({k: v for k, v in out.items() if k != "tightest_nonzero"},
                     ensure_ascii=False))
    print("tightest nonzero:", json.dumps(rows[:3], ensure_ascii=False))
    return out


if __name__ == "__main__":
    main()