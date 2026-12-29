# -*- coding: utf-8 -*-
"""R7 单参数族 R_w = Φ + w·D 的精确模型（sympy / Fraction）与数值求值器。

口径（沿用 MODEL.md / R5，未改定义）：c=1/5；动作 {MAJ,J1,J2,J3}；
D(κ)={max_i d_i≤κ}，h=κ−1；F 单位=悔损/c；ψ(h)=2h−1+h²(1−2h)/3+2/81。

族语义（行为策略凸混合，w∈[0,1]）：
  w=0：ψ 策略（同类对 (i,i)；11→J_i，其余→MAJ），悔损 Φ(r)；
  w=1：σ_adapt（x1=0 分支改审另一类，x2=1→J_{c2}），悔损 Φ+D；
  R_w(r)=Φ(r)+w·D(r)。
  D(r)=Σ_{c1}(1/3)(1−r_{c1})(1/2)Σ_{c2≠c1} r_{c2}(R_{J_{c2}}−R_{MAJ})。

S3 对称下最坏点落在轨道段 r=(h,t,t)（另两坐标相等），可行 t∈[0,h]。
"""
import os, sys, math
from fractions import Fraction as F
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
CLOSE = os.path.dirname(os.path.dirname(HERE))
R5 = os.path.join(CLOSE, 'round5')
EXP = os.path.dirname(CLOSE)
for p in (os.path.join(EXP, 'seq'), os.path.join(EXP, 'static'), EXP):
    sys.path.insert(0, p)
import exact_static as es  # noqa: E402

CF = F(1, 5)

# ---- 精确常数 ----
HQ = sp.Rational(5, 1) + sp.sqrt(105)
HQ = sp.simplify(HQ / 24)
HQf = float(HQ)
G_POLY = sp.Rational(5, 81) + sp.Rational(5, 27) * sp.Symbol('h') - sp.Rational(4, 9) * sp.Symbol('h') ** 2


def psi(h):
    return 2 * h - 1 + h * h * (1 - 2 * h) / 3 + F(2, 81)


def G_val(h):
    return F(5, 81) + F(5, 27) * h - F(4, 9) * h * h


# ---- sympy 轨道段多项式 ----
h, t, w = sp.symbols('h t w')
_r = [h, t, t]
# chamber r1=M>1/2，最优 J1；F 单位悔损向量
_R = [2 * _r[0] - 1, 0, 2 * _r[0] - 2 * _r[1], 2 * _r[0] - 2 * _r[2]]
PHI_SEG = sp.simplify(_R[0] + sp.Rational(1, 3) * sum(
    _r[i] ** 2 * (1 - 2 * _r[i]) for i in range(3)))
D_SEG = sp.Integer(0)
for c1 in range(3):
    for c2 in range(3):
        if c2 != c1:
            D_SEG += (sp.Rational(1, 3) * (1 - _r[c1]) * sp.Rational(1, 2)
                      * _r[c2] * (_R[1 + c2] - _R[0]))
D_SEG = sp.simplify(D_SEG)
PSI_SYM = 2 * h - 1 + h ** 2 * (1 - 2 * h) / 3 + sp.Rational(2, 81)


def taylor_derivatives():
    """在 (h_q, t=1/3, w=0) 处对 F=Φ+wD−ψ 的二阶导数（sympy 精确）。"""
    Fsym = sp.simplify(PHI_SEG + w * D_SEG - PSI_SYM)
    pt = {h: HQ, t: sp.Rational(1, 3), w: 0}
    d = {
        'F': Fsym,
        'F_h': sp.diff(Fsym, h), 'F_t': sp.diff(Fsym, t), 'F_w': sp.diff(Fsym, w),
        'F_tt': sp.diff(Fsym, t, 2), 'F_tw': sp.diff(Fsym, t, w),
        'F_hw': sp.diff(Fsym, h, w), 'F_hh': sp.diff(Fsym, h, 2),
        'F_ht': sp.diff(Fsym, h, t),
    }
    return {k: sp.simplify(v.subs(pt)) for k, v in d.items()}


def optimal_alpha_c2():
    """由局部二阶型 −a δ² + b w δ + c w Δ 闭式给出最优 α* 与 gap 二次系数 c₂。

    a=2/3；b=F_tw；c=F_hw=G'(h_q)。
    α*=−4c/(3b²)；c₂=2c²/(3b²)（gap 二次系数，正值）。
    """
    d = taylor_derivatives()
    b = float(d['F_tw']); c = float(d['F_hw'])
    alpha = -4 * c / (3 * b ** 2)
    c2 = 2 * c ** 2 / (3 * b ** 2)
    b_ex = d['F_tw']; c_ex = d['F_hw']
    alpha_ex = sp.simplify(-4 * c_ex / (3 * b_ex ** 2))
    c2_ex = sp.simplify(2 * c_ex ** 2 / (3 * b_ex ** 2))
    return dict(b=b, c=c, alpha_star=alpha, c2=c2,
                alpha_exact=str(sp.nsimplify(alpha_ex)),
                c2_exact=str(sp.nsimplify(c2_ex)),
                b_exact=str(sp.nsimplify(b_ex)), c_exact=str(sp.nsimplify(c_ex)),
                F_tt=float(d['F_tt']), F_hw=float(d['F_hw']))


# ---- 数值求值器（numpy，仅诊断，非证书）----
def np_eval():
    import numpy as np

    def regret_vec(r):
        r = np.atleast_2d(r)
        r1, r2, r3 = r[:, 0], r[:, 1], r[:, 2]
        d = np.stack([r1 + r2 + r3, 1 - r1 + r2 + r3, 1 - r2 + r1 + r3,
                      1 - r3 + r1 + r2], axis=1)
        return d - d.min(axis=1, keepdims=True)

    def phi(r):
        r = np.atleast_2d(r)
        M = r.max(axis=1)
        return np.maximum(0, 2 * M - 1) + (1 / 3) * (r ** 2 * (1 - 2 * r)).sum(axis=1)

    def Dfun(r):
        r = np.atleast_2d(r)
        R = regret_vec(r)
        out = np.zeros(len(r))
        for c1 in range(3):
            for c2 in range(3):
                if c2 != c1:
                    out += (1 / 3) * (1 - r[:, c1]) * (1 / 2) * r[:, c2] * (R[:, 1 + c2] - R[:, 0])
        return out

    def feas(r, h):
        r = np.atleast_2d(r)
        r1, r2, r3 = r[:, 0], r[:, 1], r[:, 2]
        dm = np.maximum.reduce([r1 + r2 + r3, 1 - r1 + r2 + r3,
                                1 - r2 + r1 + r3, 1 - r3 + r1 + r2])
        return dm <= 1 + h + 1e-12

    return dict(phi=phi, D=Dfun, feas=feas, regret_vec=regret_vec)


if __name__ == '__main__':
    print("PHI_SEG =", sp.expand(PHI_SEG))
    print("D_SEG  =", sp.expand(D_SEG))
    print("D(t=1/3)=G:", sp.simplify(D_SEG.subs(t, sp.Rational(1, 3)) - G_POLY) == 0)
    print("Phi(t=1/3)=ψ:", sp.simplify(PHI_SEG.subs(t, sp.Rational(1, 3)) - PSI_SYM) == 0)
    print(optimal_alpha_c2())
