# -*- coding: utf-8 -*-
"""R10 scratch（非证书）：先验窗 2/3 精确边界与候选 ε0 比较。

只读复用 round7/skeleton 常数；无浮点进结论（判定用 sympy 精确比较，数值仅展示）。
"""
import os, sys
from fractions import Fraction as F
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
R7 = os.path.normpath(os.path.join(HERE, '..', '..', 'round7', 'kstar_struct'))
sys.path.insert(0, R7)
import skeleton as sk  # noqa: E402

HQ = sk.HQ
HI = sp.Rational(2, 3)

print(f"h_q = {HQ}  ≈ {sp.N(HQ, 15)}")
slack = sp.simplify(HI - HQ)
print(f"2/3 − h_q = {slack}  ≈ {sp.N(slack, 15)}")

print("\n候选有理 ε0（先验窗覆盖判定：h_q+ε0 < 2/3，精确根式比较）：")
for n in (100, 50, 40, 36, 35, 34, 33, 32, 31, 30, 25, 20):
    e = sp.Rational(1, n)
    inside = bool(sp.simplify(HQ + e - HI) < 0)
    print(f"  1/{n:>3}  h_q+ε0={sp.N(HQ+e, 12)}  inside={inside}  "
          f"slack(2/3−h_q−ε0)={sp.N(sp.simplify(slack-e), 10)}")

# 解析：2/3 − h_q = (11 − √105)/24
print("\n解析校验：2/3 − (5+√105)/24 =", sp.simplify(HI - HQ))

# 1/32 与 2/3 的余量（精确）
for n in (32, 33, 31):
    e = sp.Rational(1, n)
    diff = sp.simplify(HI - HQ - e)
    print(f"  1/{n}: 2/3−h_q−1/{n} = {diff}  ≈ {sp.N(diff, 10)}")
