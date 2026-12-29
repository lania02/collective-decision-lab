# -*- coding: utf-8 -*-
"""独立复核（我自己的实现，不复用 B 的 cert_bnb/polys）：静态混合计划在 D(1+h) 上的
严格 sup 上界，纯 Fraction 区间算术 + 分支定界（无 Bernstein、无浮点）。

口径：c=1/5；d_0=r1+r2+r3，d_i=1-r_i+r_j+r_k；F 单位悔损 R_a = d_a - min_b d_b。
计划：6 设计（3 对 (i,j) 均匀 1/3），10→J_i，01→J_j，11→MAJ，00→p J_k + q MAJ (p+q=1)。
chamber：MAJ={r_i<=1/2 ∀i}；J_i={r_i>=1/2, r_i>=r_j ∀j≠i}。
"""
import sys, itertools
from fractions import Fraction as F

VARS = (0, 1, 2)


def ladd(a, b):
    out = dict(a)
    for k, v in b.items():
        out[k] = out.get(k, F(0)) + v
        if out[k] == 0:
            del out[k]
    return out


def lscale(a, s):
    return {k: v * s for k, v in a.items() if v * s != 0}


def pmul(a, b):
    out = {}
    for ka, va in a.items():
        for kb, vb in b.items():
            k = tuple(x + y for x, y in zip(ka, kb))
            out[k] = out.get(k, F(0)) + va * vb
    return {k: v for k, v in out.items() if v != 0}


def padd(*ps):
    out = {}
    for p in ps:
        for k, v in p.items():
            out[k] = out.get(k, F(0)) + v
            if out[k] == 0:
                del out[k]
    return out


def lin(c0, c1, c2, c3):
    d = {(0, 0, 0): c0}
    for i, c in enumerate((c1, c2, c3)):
        if c != 0:
            k = [0, 0, 0]; k[i] = 1
            d[tuple(k)] = c
    return {k: v for k, v in d.items() if v != 0}


def var(i):
    k = [0, 0, 0]; k[i] = 1
    return {tuple(k): F(1)}


R1, R2, R3 = var(0), var(1), var(2)
ONE = {(0, 0, 0): F(1)}
D = [lin(0, 1, 1, 1), lin(1, -1, 1, 1), lin(1, 1, -1, 1), lin(1, 1, 1, -1)]


def plan_poly(chamber, p, q):
    """chamber 'MAJ' 或 'J0','J1','J2'；返回 F 单位期望悔损多项式（Fraction dict）。"""
    dmin = 0 if chamber == "MAJ" else 1 + int(chamber[1])
    R = []
    for a in range(4):
        R.append(ladd(D[a], {k: -v for k, v in D[dmin].items()}))
    r = [R1, R2, R3]
    tot = {}
    for i, j in [(0, 1), (0, 2), (1, 2)]:
        k = 3 - i - j
        ri, rj = r[i], r[j]
        p10 = pmul(ri, ladd(ONE, {kk: -vv for kk, vv in rj.items()}))
        p01 = pmul(rj, ladd(ONE, {kk: -vv for kk, vv in ri.items()}))
        p11 = pmul(ri, rj)
        p00 = pmul(ladd(ONE, {kk: -vv for kk, vv in ri.items()}),
                   ladd(ONE, {kk: -vv for kk, vv in rj.items()}))
        A10 = R[1 + i]; A01 = R[1 + j]; A11 = R[0]
        A00 = padd(lscale(R[1 + k], p), lscale(R[0], q))
        tot = padd(tot, pmul(p10, A10), pmul(p01, A01), pmul(p11, A11), pmul(p00, A00))
    return {kk: vv / 3 for kk, vv in tot.items()}


def iv_add(a, b):
    return (a[0] + b[0], a[1] + b[1])


def iv_mul(a, b):
    ps = (a[0] * b[0], a[0] * b[1], a[1] * b[0], a[1] * b[1])
    return (min(ps), max(ps))


def iv_pow(a, n):
    if n == 0:
        return (F(1), F(1))
    out = a
    for _ in range(n - 1):
        out = iv_mul(out, a)
    return out


def iv_eval(poly, box):
    """box=[(l,u)]*3；返回多项式在 box 上的区间包络（含依赖，但严格）。"""
    lo = hi = F(0)
    for (a, b, c), coef in poly.items():
        t = (coef, coef)
        for iv, e in zip(box, (a, b, c)):
            if e:
                t = iv_mul(t, iv_pow(iv, e))
        lo += t[0]; hi += t[1]
    return (lo, hi)


def contains_chamber(box, chamber):
    """盒整体落在（闭）chamber 内？"""
    (l1, u1), (l2, u2), (l3, u3) = box
    if chamber == "MAJ":
        return all(u <= F(1, 2) for u in (u1, u2, u3))
    i = int(chamber[1])
    lo = [l1, l2, l3]; hi = [u1, u2, u3]
    if lo[i] < F(1, 2):
        return False
    for j in range(3):
        if j != i and hi[i] < lo[j]:
            return False
    return True


def outside_D(box, h):
    """盒与 D(1+h) 不相交？D 约束：r_j+r_l-r_i <= h (i=0,1,2)。"""
    (l, u) = zip(*box)
    for i in range(3):
        j, k = [t for t in range(3) if t != i]
        lo = l[j] + l[k] - u[i]   # 该约束在盒上的最小可能值
        if lo > h:
            return True
    return False


def split(box):
    """沿最长维二分。"""
    w = [u - l for l, u in box]
    i = max(range(3), key=lambda z: w[z])
    l, u = box[i]
    m = (l + u) / 2
    b1 = list(box); b1[i] = (l, m)
    b2 = list(box); b2[i] = (m, u)
    return [tuple(b1), tuple(b2)]


def certify(kappa, p, q, max_boxes=60000, verbose=True):
    h = kappa - 1
    psi = 2 * h - 1 + h * h * (1 - 2 * h) / 3 + F(2, 81)
    polys = {ch: plan_poly(ch, p, q) for ch in ("MAJ", "J0", "J1", "J2")}
    stack = [((F(0), F(1)), (F(0), F(1)), (F(0), F(1)))]
    nsplit = 0
    worst = None   # 已认证叶子里的最大上界
    nleaf = 0
    while stack:
        box = stack.pop()
        if outside_D(box, h):
            continue
        done = False
        for ch, poly in polys.items():
            if contains_chamber(box, ch):
                lo, hi = iv_eval(poly, box)
                if hi < psi:
                    done = True
                    nleaf += 1
                    if worst is None or hi > worst[0]:
                        worst = (hi, box, ch)
                break
        if done:
            continue
        if nsplit >= max_boxes:
            return dict(ok=False, nsplit=nsplit, nleaf=nleaf,
                        worst=None if worst is None else float(worst[0]),
                        psi=float(psi), open_boxes=len(stack))
        for b in split(box):
            stack.append(b)
        nsplit += 1
        if verbose and nsplit % 2000 == 0:
            print(f"  kappa={float(kappa)} split={nsplit} open={len(stack)} worst_hi={float(worst[0]):.6f} psi={float(psi):.6f}")
    return dict(ok=True, nsplit=nsplit, nleaf=nleaf,
                worst_hi=float(worst[0]) if worst else None,
                psi=float(psi), margin=float(psi - worst[0]) if worst else None,
                worst_box=worst[1] if worst else None, worst_ch=worst[2] if worst else None)


if __name__ == "__main__":
    tests = [
        (F(17, 10), F(3143, 10000), F(6857, 10000)),
        (F(7, 4), F(3712, 10000), F(6288, 10000)),
        (F(9, 5), F(4079, 10000), F(5921, 10000)),
        (F(42, 25), F(0), F(1)),
    ]
    for kap, p, q in tests:
        r = certify(kap, p, q, max_boxes=60000)
        print(f"kappa={float(kap)} p={p} -> {r}")