# -*- coding: utf-8 -*-
"""R7 骨架严格化：族 R_w=Φ+wD 的全局亏欠下界、Lipschitz L、显式 c 与 ε0。

模型口径（沿用 MODEL.md / R5，未改定义）：c=1/5；动作 {MAJ,J1,J2,J3}；
D(κ)={max_i d_i≤κ}，h=κ−1；F 单位=悔损/c；
ψ(h)=2h−1+h²(1−2h)/3+2/81。

关键事实（符号核验，见 check_local_kstar.py section D）：
  R_{J_i}−R_MAJ = 1−2r_i（acc_MAJ−acc_Ji 除以 c，与 chamber 无关），
  故 D(r) 是 [0,1]^3 上的全局三次多项式（无分段 chamber）：
    D(r)=Σ_{c1}(1/3)(1−r_{c1})(1/2)Σ_{c2≠c1} r_{c2}(1−2r_{c2})。

骨架下界（M=max r_i，chamber B：M>1/2，M=r3，u=r1,v=r2）：
  ψ(h)−Φ = [g(h)−g(M)] + (1/3)(2/27−f(u)−f(v))
         ≥ g'(h)(h−M) + (1/9)[(u−1/3)²+(v−1/3)²]，
  g(x)=2x−1+f(x)/3，f(x)=x²(1−2x)，1/27−f(x)=(x−1/3)²(2x+1/3)。
Lipschitz：D(r) ≤ G(h)+L[(h−M)+|u−1/3|+|v−1/3|]，G(h)=D(orbit_h)。
取 w=αΔ（Δ=h−h_q），整理得
  ψ−R_w ≥ [ακ1−(9/2)α²L²]Δ² + (4/9)αΔ³，κ1=−G'(h_q)=√105/27。
最优 α*=κ1/(9L²)，二次系数 c=κ1²/(18L²)>0。
"""
import os, sys
from fractions import Fraction as F
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(os.path.dirname(HERE)))
sys.path.insert(0, os.path.join(ROOT, 'seq'))
import seq_ub as ub  # noqa: E402

# ---- sympy 全局多项式 ----
R = sp.symbols('r1 r2 r3')
h = sp.Symbol('h')
_A = [R[i] * (1 - 2 * R[i]) for i in range(3)]
D_SYM = sp.Integer(0)
for c1 in range(3):
    for c2 in range(3):
        if c2 != c1:
            D_SYM += (sp.Rational(1, 3) * (1 - R[c1]) * sp.Rational(1, 2) * _A[c2])
D_SYM = sp.simplify(D_SYM)

G_SYM = sp.Rational(5, 81) + sp.Rational(5, 27) * h - sp.Rational(4, 9) * h ** 2
HQ = sp.simplify((5 + sp.sqrt(105)) / 24)


def poly_dict(p):
    """sympy 多项式 -> {(i,j,k): Fraction}。"""
    d = {}
    p = sp.expand(p)
    for mon, coef in p.as_coefficients_dict().items():
        ex = mon.as_powers_dict()
        d[(ex.get(R[0], 0), ex.get(R[1], 0), ex.get(R[2], 0))] = F(str(coef))
    return d


def cube_bounds(pdict):
    """单位立方 [0,1]^3 上 Bernstein 系数包络，返回 (上界, 下界)，均 Fraction。"""
    T = ub.to_tensor(pdict)
    up = ub.bern_on_box(T, (F(0),) * 3, (F(1),) * 3)
    Tn = ub.to_tensor({k: -v for k, v in pdict.items()})
    dn = -ub.bern_on_box(Tn, (F(0),) * 3, (F(1),) * 3)
    return up, dn


def constants():
    """返回骨架所需全部精确/数值常数。"""
    kappa1 = sp.simplify(-sp.diff(G_SYM, h).subs(h, HQ))
    gp = sp.diff(2 * h - 1 + h ** 2 * (1 - 2 * h) / 3, h)
    psi_hq = sp.simplify(2 * HQ - 1 + HQ ** 2 * (1 - 2 * HQ) / 3 + sp.Rational(2, 81))
    m0 = sp.simplify(psi_hq - sp.Rational(1, 27))

    Du, Dl = cube_bounds(poly_dict(D_SYM))
    L = F(0)
    part = []
    for i in range(3):
        Di = sp.diff(D_SYM, R[i])
        ui, li = cube_bounds(poly_dict(Di))
        Li = max(ui, -li)
        L = max(L, Li)
        part.append(dict(upper=str(ui), lower=str(li), abs_bound=str(Li)))

    Lf, k1f, Duf = float(L), float(kappa1), float(Du)
    alpha = k1f / (9 * Lf ** 2)
    c2 = k1f ** 2 / (18 * Lf ** 2)
    return dict(
        HQ=str(HQ), HQf=float(HQ),
        kappa1=str(sp.nsimplify(kappa1)), kappa1f=float(kappa1),
        gprime=str(sp.expand(gp)),
        psi_hq=str(sp.nsimplify(psi_hq)), psi_hqf=float(psi_hq),
        m0=str(sp.nsimplify(m0)), m0f=float(m0),
        D_upper=str(Du), D_upper_f=float(Du), D_lower=str(Dl), D_lower_f=float(Dl),
        L=str(L), Lf=Lf, partials=part,
        alpha=alpha, c2=c2,
        alpha_exact=str(sp.nsimplify(kappa1 / (9 * L ** 2)) if L != 0 else kappa1 / 9),
        c2_exact=str(sp.nsimplify(kappa1 ** 2 / (18 * L ** 2))),
    )


ADAPT_PAIRS = [(0, 1), (0, 2), (1, 0), (1, 2), (2, 0), (2, 1)]


def pointwise_identity_checks():
    """逐点恒等式：6 条 σ_adapt 等权平均悔损 E_6 = Φ+D，分 4 区符号验零。

    E_s 为设计级悔损（根 1/3 在 Φ 与 E_6 平均层）；R_{J_i}=1−2r_i+R0，
    R0=max(0,2M−1)。区域：A: R0=0；k=1,2,3: R0=2r_k−1。不用 sympy.min/Max。
    """
    R0 = sp.Symbol('R0')
    f = lambda z: z ** 2 * (1 - 2 * z)

    def Rj(i):
        return 1 - 2 * R[i] + R0

    E6 = sp.Integer(0)
    for c1, k20 in ADAPT_PAIRS:
        Es = (R[c1] ** 2 * Rj(c1)
              + R[c1] * (1 - R[c1]) * R0
              + (1 - R[c1]) * (R[k20] * Rj(k20) + (1 - R[k20]) * R0))
        E6 += Es
    E6 = sp.simplify(E6 / 6)

    Phi = R0 + sp.Rational(1, 3) * sum(f(R[i]) for i in range(3))
    A = [R[i] * (1 - 2 * R[i]) for i in range(3)]
    Dp = sp.Integer(0)
    for c1 in range(3):
        for c2 in range(3):
            if c2 != c1:
                Dp += sp.Rational(1, 3) * (1 - R[c1]) * sp.Rational(1, 2) * A[c2]
    Dp = sp.simplify(Dp)

    regions = {
        'A_M<=1/2_R0=0': (0, sp.Integer(0)),
        'k=1_R0=2r1-1': (1, 2 * R[0] - 1),
        'k=2_R0=2r2-1': (2, 2 * R[1] - 1),
        'k=3_R0=2r3-1': (3, 2 * R[2] - 1),
    }
    out = {}
    for name, (_, r0) in regions.items():
        expr = sp.simplify(E6 - Phi - Dp).subs(R0, r0)
        out[name] = bool(expr == 0)
    out['strategies'] = [[c1, k20] for c1, k20 in ADAPT_PAIRS]
    out['note'] = 'E_6=(1/6)Σ E_s；Φ=R0+(1/3)Σf(r_i)；D=全局三次多项式；4 区多项式展开判零。'
    return out


def lemma_M_le_h():
    """可行域引理：M=max r_i≤h 于 D(1+h)（chamber B, M>1/2）。

    推导：D(1+h) 对所有 i 有 r_j+r_l−r_i≤h。设 M=r3=max，u=r1，v=r2，u≥v
    （交换命名，关于 u,v 对称）。取 i=2（v 坐标）：M+u−v≤h；又 u−v≥0，故
    M≤M+u−v≤h。符号核验：M−h=(M+u−v−h)−(u−v)，第一项≤0（可行域），第二项≥0。
    """
    M, u, v, hh = sp.symbols('M u v h')
    # 约束：M+u−v≤h；排序 u−v≥0
    diff = sp.simplify((M + u - v - hh) - (u - v) - (M - hh))
    g = sp.diff(2 * hh - 1 + hh ** 2 * (1 - 2 * hh) / 3, hh)
    return {
        'derivation': 'D(1+h): r_j+r_l−r_i≤h ∀i。设 M=r3=max，u=r1，v=r2，u≥v。'
                      'i=2 约束 M+u−v≤h；u−v≥0 ⟹ M≤M+u−v≤h，故 M−h≤0。',
        'algebra_identity': str(sp.simplify(diff)),
        'gprime': str(sp.expand(g)),
        'gprime_decreasing_on_[1/2,1]': bool(
            sp.simplify(sp.diff(g, hh).subs(hh, sp.Rational(1, 2))) <= 0 and
            sp.simplify(sp.diff(g, hh).subs(hh, 1)) <= 0),
        'gprime_1': str(sp.simplify(g.subs(hh, 1))),
    }


def identity_checks():
    """符号恒等式核验（返回 dict: 名称 -> 是否成立）。"""
    M, u, v = sp.symbols('M u v')
    x = sp.Symbol('x')
    f = lambda z: z ** 2 * (1 - 2 * z)
    g = lambda z: 2 * z - 1 + f(z) / 3
    psi_h = 2 * h - 1 + f(h) / 3 + sp.Rational(2, 81)
    Phi_B = 2 * M - 1 + (f(M) + f(u) + f(v)) / 3
    B_id = sp.simplify(psi_h - Phi_B - (g(h) - g(M) + sp.Rational(1, 3) *
                                       (sp.Rational(2, 27) - f(u) - f(v))))
    sq = sp.simplify(sp.Rational(1, 27) - f(x) -
                     (x - sp.Rational(1, 3)) ** 2 * (2 * x + sp.Rational(1, 3)))
    D_orb = sp.simplify(D_SYM.subs({R[0]: h, R[1]: sp.Rational(1, 3),
                                    R[2]: sp.Rational(1, 3)}) - G_SYM)
    gpp = sp.diff(g(x), x, 2)
    gmono = bool(sp.simplify(gpp.subs(x, sp.Rational(1, 2))) <= 0 and
                  sp.simplify(gpp.subs(x, 1)) <= 0)
    return {
        'B_identity_psi_minus_Phi': B_id == 0,
        'f_square_decomposition': sq == 0,
        'D_orbit_eq_G': D_orb == 0,
        'gprime_decreasing_on_[1/2,1]': gmono,
        'gpp': str(sp.expand(gpp)),
    }


if __name__ == '__main__':
    c = constants()
    for k, v in c.items():
        print(k, '=', v)
    print(identity_checks())
