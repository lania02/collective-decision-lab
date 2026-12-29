# -*- coding: utf-8 -*-
"""R9 严格证书核心：Fraction 区间算术 + Taylor 中心紧包络 + 分支定界。

口径同 R8（未改定义）：c=1/5；F 单位多项式；D(κ)={max_i d_i≤κ}；chamber 分盒。
所有证明链数值均为 Fraction；数值优化只在 opt_weights.py 内找候选，不进入本模块。

包络两层：
  env A（termwise）：逐项区间乘法，外包围（R8 基线）。
  env B（Taylor 中心）：f(r)=f(c)+∇f(c)·(r−c)+½(r−c)ᵀH(ξ)(r−c)；
    线性部分区间精确；H(ξ) 用盒上区间 Hessian，二次余项按 |H_ij|·|y_i||y_j| 外包围。
"""
import os, sys, itertools
from fractions import Fraction as F

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import r9_common as R9

CHAM = R9.CHAM


# ---------- 基础区间算术（Fraction，外包围） ----------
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


def iv_eval_termwise(poly, box):
    lo = hi = F(0)
    for (a, b, c), coef in poly.items():
        t = (coef, coef)
        for iv, e in zip(box, (a, b, c)):
            if e:
                t = iv_mul(t, iv_pow(iv, e))
        lo += t[0]; hi += t[1]
    return lo, hi


def gradient(poly, r):
    g = [F(0), F(0), F(0)]
    for (a, b, c), v in poly.items():
        if a > 0:
            g[0] += v * a * r[0] ** (a - 1) * r[1] ** b * r[2] ** c
        if b > 0:
            g[1] += v * b * r[1] ** (b - 1) * r[0] ** a * r[2] ** c
        if c > 0:
            g[2] += v * c * r[2] ** (c - 1) * r[0] ** a * r[1] ** b
    return g


def hessian_entries(poly):
    """返回 H[i][j] 的 (一次系数向量) 表示；H 线性于 r。"""
    H = [[[F(0), F(0), F(0), F(0)] for _ in range(3)] for _ in range(3)]
    for (a, b, c), v in poly.items():
        def add(i, j, fact, exp):
            if fact != 0:
                H[i][j][exp[0]] += v * fact
        if a >= 2:
            add(0, 0, a * (a - 1), (a - 2, b, c))
        if b >= 2:
            add(1, 1, b * (b - 1), (a, b - 2, c))
        if c >= 2:
            add(2, 2, c * (c - 1), (a, b, c - 2))
        if a >= 1 and b >= 1:
            add(0, 1, a * b, (a - 1, b - 1, c)); add(1, 0, a * b, (a - 1, b - 1, c))
        if a >= 1 and c >= 1:
            add(0, 2, a * c, (a - 1, b, c - 1)); add(2, 0, a * c, (a - 1, b, c - 1))
        if b >= 1 and c >= 1:
            add(1, 2, b * c, (a, b - 1, c - 1)); add(2, 1, b * c, (a, b - 1, c - 1))
    return H


def _hval(entry, r):
    return entry[0] + entry[1] * r[0] + entry[2] * r[1] + entry[3] * r[2]


def hessian_interval(H, box):
    """盒上 Hessian 区间（线性于 r，逐项区间）。"""
    out = [[(F(0), F(0)) for _ in range(3)] for _ in range(3)]
    for i in range(3):
        for j in range(3):
            lo = hi = F(0)
            e = H[i][j]
            # 常数
            lo += e[0]; hi += e[0]
            for k in range(3):
                iv = box[k]
                if e[k + 1] >= 0:
                    lo += e[k + 1] * iv[0]; hi += e[k + 1] * iv[1]
                else:
                    lo += e[k + 1] * iv[1]; hi += e[k + 1] * iv[0]
            out[i][j] = (lo, hi)
    return out


def _g_i(r, i, h):
    """D 约束 r_j+r_l−r_i ≤ h 的左式 − h。"""
    j, k = [t for t in range(3) if t != i]
    return r[j] + r[k] - r[i] - h


def _solve3(A, b):
    """Fraction 高斯消元；奇异返回 None。"""
    M = [row[:] + [b[i]] for i, row in enumerate(A)]
    for col in range(3):
        piv = next((r for r in range(col, 3) if M[r][col] != 0), None)
        if piv is None:
            return None
        M[col], M[piv] = M[piv], M[col]
        pivv = M[col][col]
        M[col] = [x / pivv for x in M[col]]
        for r in range(3):
            if r != col and M[r][col] != 0:
                fac = M[r][col]
                M[r] = [M[r][k] - fac * M[col][k] for k in range(4)]
    return tuple(M[i][3] for i in range(3))


def feasible_vertices(box, h):
    """盒 ∩ D 的全部顶点（活跃集枚举：6 盒界 + 3 D 面，三约束相交，Fraction 精确）。"""
    # 约束清单：(A 行, rhs)；盒下界 r_q=l_q，上界 r_q=u_q；D 面 r_j+r_l−r_i=h
    cons = []
    for q in range(3):
        row = [F(0)] * 3; row[q] = F(1)
        cons.append((row, box[q][0]))
        cons.append((row[:], box[q][1]))
    for i in range(3):
        row = [F(0)] * 3
        for t in range(3):
            row[t] = F(-1) if t == i else F(1)
        cons.append((row, h))

    def feas(r):
        return all(_g_i(r, i, h) <= 0 for i in range(3)) and all(
            box[q][0] <= r[q] <= box[q][1] for q in range(3))

    verts = []
    for combo in itertools.combinations(range(9), 3):
        A = [cons[c][0][:] for c in combo]
        b = [cons[c][1] for c in combo]
        r = _solve3(A, b)
        if r is None:
            continue
        if feas(r):
            verts.append(r)
    seen = set(); out = []
    for r in verts:
        if r not in seen:
            seen.add(r); out.append(r)
    return out


def taylor_eval(poly, box, h=None):
    """Taylor 中心包络；返回 (hi, lo, detail)。h 给定时线性部分在可行多面体顶点取最大。"""
    c = [(l + u) / 2 for l, u in box]
    y = [( (l - u) / 2, (u - l) / 2) for l, u in box]  # r−c ∈ [lo, hi]
    fc = R9.peval(poly, c)
    gc = gradient(poly, c)
    H = hessian_entries(poly)
    Hi = hessian_interval(H, box)
    rem_lo = rem_hi = F(0)
    for i in range(3):
        for j in range(3):
            hlo, hhi = Hi[i][j]
            yi, yj = y[i], y[j]
            yy = (min(yi[0] * yj[0], yi[0] * yj[1], yi[1] * yj[0], yi[1] * yj[1]),
                   max(yi[0] * yj[0], yi[0] * yj[1], yi[1] * yj[0], yi[1] * yj[1]))
            ps = (hlo * yy[0], hlo * yy[1], hhi * yy[0], hhi * yy[1])
            rem_lo += min(ps); rem_hi += max(ps)
    rem_lo /= 2; rem_hi /= 2
    if h is not None:
        # 全可行快路径：g_i 上界 u_j+u_l−l_i ≤ h
        fully = all(box[j][1] + box[k][1] - box[i][0] <= h
                    for i in range(3) for j, k in [[t for t in range(3) if t != i]])
        if fully:
            verts = None
            lin_lo = lin_hi = F(0)
            for i in range(3):
                if gc[i] >= 0:
                    lin_lo += gc[i] * y[i][0]; lin_hi += gc[i] * y[i][1]
                else:
                    lin_lo += gc[i] * y[i][1]; lin_hi += gc[i] * y[i][0]
        else:
            verts = feasible_vertices(box, h)
            if verts:
                lin_hi = max(sum(gc[i] * (v[i] - c[i]) for i in range(3)) for v in verts)
                lin_lo = min(sum(gc[i] * (v[i] - c[i]) for i in range(3)) for v in verts)
            else:
                # 兜底：枚举为空（保守近似漏顶点）时退回盒宽区间，保证不外误
                verts = None
                lin_lo = lin_hi = F(0)
                for i in range(3):
                    if gc[i] >= 0:
                        lin_lo += gc[i] * y[i][0]; lin_hi += gc[i] * y[i][1]
                    else:
                        lin_lo += gc[i] * y[i][1]; lin_hi += gc[i] * y[i][0]
    else:
        lin_lo = lin_hi = F(0)
        for i in range(3):
            if gc[i] >= 0:
                lin_lo += gc[i] * y[i][0]; lin_hi += gc[i] * y[i][1]
            else:
                lin_lo += gc[i] * y[i][1]; lin_hi += gc[i] * y[i][0]
    return fc + lin_hi + rem_hi, fc + lin_lo + rem_lo, dict(c=c, fc=fc, gc=gc,
                                                            rem_hi=rem_hi, rem_lo=rem_lo,
                                                            nverts=None if verts is None else len(verts))


# ---------- 可行域 / chamber 判定（同 R8） ----------
def outside_D(box, h):
    l, u = zip(*box)
    for i in range(3):
        j, k = [t for t in range(3) if t != i]
        if l[j] + l[k] - u[i] > h:
            return True
    return False


def contains_chamber(box, chamber):
    (l1, u1), (l2, u2), (l3, u3) = box
    if chamber == "MAJ":
        return all(u <= F(1, 2) for u in (u1, u2, u3))
    i = int(chamber[1]); lo = [l1, l2, l3]; hi = [u1, u2, u3]
    if lo[i] < F(1, 2):
        return False
    for j in range(3):
        if j != i and hi[i] < lo[j]:
            return False
    return True


def split(box):
    w = [u - l for l, u in box]
    i = max(range(3), key=lambda z: w[z])
    l, u = box[i]; m = (l + u) / 2
    b1 = list(box); b1[i] = (l, m)
    b2 = list(box); b2[i] = (m, u)
    return [tuple(b1), tuple(b2)]


def certify(wd, wp, kappa, mode="taylor", max_boxes=200000, verbose=False):
    """返回证书结果 dict。mode: 'termwise' | 'taylor'。"""
    h = kappa - 1
    psi = R9.psi_of(h)
    polys = R9.polys_f(wd, wp)
    stack = [((F(0), F(1)), (F(0), F(1)), (F(0), F(1)))]
    nsplit = nleaf = 0
    worst = None
    while stack:
        box = stack.pop()
        if outside_D(box, h):
            continue
        done = False
        for ch, poly in polys.items():
            if contains_chamber(box, ch):
                detail = None
                if mode == "taylor":
                    hi, lo, detail = taylor_eval(poly, box, h)
                else:
                    lo, hi = iv_eval_termwise(poly, box)
                if hi < psi:
                    done = True; nleaf += 1
                    if worst is None or hi > worst[0]:
                        worst = (hi, box, ch, detail)
                break
        if done:
            continue
        if nsplit >= max_boxes:
            return dict(ok=False, nsplit=nsplit, nleaf=nleaf,
                        worst=None if worst is None else float(worst[0]),
                        psi=float(psi), open_boxes=len(stack), mode=mode)
        for b in split(box):
            stack.append(b)
        nsplit += 1
        if verbose and nsplit % 5000 == 0:
            wh = None if worst is None else float(worst[0])
            print(f"  [{mode}] κ={float(kappa)} split={nsplit} open={len(stack)} worst={wh}",
                  flush=True)
    wbox = None if worst is None else [
        [str(x) for x in iv] for iv in worst[1]]
    wdetail = None
    if worst is not None and worst[3] is not None:
        d = worst[3]
        wdetail = dict(
            c=[str(x) for x in d["c"]], fc=str(d["fc"]),
            gc=[str(x) for x in d["gc"]],
            rem_hi=str(d["rem_hi"]), rem_lo=str(d["rem_lo"]))
    return dict(ok=True, nsplit=nsplit, nleaf=nleaf,
                worst_hi=None if worst is None else float(worst[0]),
                psi=float(psi), margin=None if worst is None else float(psi - worst[0]),
                worst_ch=None if worst is None else worst[2], mode=mode,
                worst_box=wbox, worst_detail=wdetail)
