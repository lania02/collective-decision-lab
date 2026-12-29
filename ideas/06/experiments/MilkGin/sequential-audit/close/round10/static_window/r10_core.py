# -*- coding: utf-8 -*-
"""R10 严格证书核心：Fraction 区间算术 + 三阶精确 Taylor 紧包络 + 分支定界。

相对 R9 cert_core 的改进：
  R9：f(c)+∇f(c)·y+½ yᵀ H(ξ)y，H(ξ) 用盒上区间 Hessian（含线性 Hessian 的盒宽余量）。
  R10：f(c)+∇f(c)·y+½ yᵀ H(c)y+R_3(y)；
    二次项用中心点精确 Hessian H(c)（不再盒宽包围 H(ξ)），
    三次余项 R_3 用常数三阶导数 × 盒上 y 区间逐项外包围（f 为三次多项式，余项精确）。
所有证明链数值 Fraction；数值优化只在探针脚本内找候选，不进本模块。

另保留 R9 的可行域顶点感知线性部分（盒∩D 活跃集枚举）。
"""
import os, sys, itertools
from fractions import Fraction as F

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import r10_common as C10  # noqa: E402
import cert_core as C9    # 只读复用 R9 顶点枚举/可行域判定（R9_STATIC 在 sys.path）

CHAM = C10.CHAM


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


def _mono_iv(y, exps):
    t = (F(1), F(1))
    for iv, e in zip(y, exps):
        if e:
            t = iv_mul(t, iv_pow(iv, e))
    return t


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


def hessian_at(poly, r):
    """中心点精确 Hessian（Fraction）：二阶导数在 r 处取值（三次项贡献随 r 线性）。"""
    H = [[F(0)] * 3 for _ in range(3)]
    for (a, b, c), v in poly.items():
        if a >= 2:
            H[0][0] += v * a * (a - 1) * r[0] ** (a - 2) * r[1] ** b * r[2] ** c
        if b >= 2:
            H[1][1] += v * b * (b - 1) * r[1] ** (b - 2) * r[0] ** a * r[2] ** c
        if c >= 2:
            H[2][2] += v * c * (c - 1) * r[2] ** (c - 2) * r[0] ** a * r[1] ** b
        if a >= 1 and b >= 1:
            val = v * a * b * r[0] ** (a - 1) * r[1] ** (b - 1) * r[2] ** c
            H[0][1] += val; H[1][0] += val
        if a >= 1 and c >= 1:
            val = v * a * c * r[0] ** (a - 1) * r[2] ** (c - 1) * r[1] ** b
            H[0][2] += val; H[2][0] += val
        if b >= 1 and c >= 1:
            val = v * b * c * r[1] ** (b - 1) * r[2] ** (c - 1) * r[0] ** a
            H[1][2] += val; H[2][1] += val
    return H


def third_derivs(poly):
    """常数三阶导数（Fraction），返回字典 D111..D123。"""
    D = dict(D111=F(0), D222=F(0), D333=F(0), D112=F(0), D113=F(0),
             D221=F(0), D223=F(0), D331=F(0), D332=F(0), D123=F(0))
    for (a, b, c), v in poly.items():
        if a == 3:
            D["D111"] += v * 6
        if b == 3:
            D["D222"] += v * 6
        if c == 3:
            D["D333"] += v * 6
        if a == 2 and b == 1:
            D["D112"] += v * 2
        if a == 2 and c == 1:
            D["D113"] += v * 2
        if b == 2 and a == 1:
            D["D221"] += v * 2
        if b == 2 and c == 1:
            D["D223"] += v * 2
        if c == 2 and a == 1:
            D["D331"] += v * 2
        if c == 2 and b == 1:
            D["D332"] += v * 2
        if a == 1 and b == 1 and c == 1:
            D["D123"] += v
    return D


def _quad_hi(Hc, y):
    """½ yᵀH(c)y 的盒上区间外包围。"""
    lo = hi = F(0)
    for i in range(3):
        t = iv_mul((F(1, 2), F(1, 2)), iv_mul((Hc[i][i], Hc[i][i]), iv_mul(y[i], y[i])))
        lo += t[0]; hi += t[1]
    for i in range(3):
        for j in range(i + 1, 3):
            t = iv_mul((Hc[i][j], Hc[i][j]), iv_mul(y[i], y[j]))
            lo += t[0]; hi += t[1]
    return lo, hi


def _cubic_hi(D, y):
    """三次余项 R_3 = 1/6 Σ D_ijk y_i y_j y_k（对称计数）。"""
    terms = [
        ("D111", (3, 0, 0)), ("D222", (0, 3, 0)), ("D333", (0, 0, 3)),
        ("D112", (2, 1, 0)), ("D113", (2, 0, 1)), ("D221", (1, 2, 0)),
        ("D223", (0, 2, 1)), ("D331", (1, 0, 2)), ("D332", (0, 1, 2)),
        ("D123", (1, 1, 1)),
    ]
    mult = {"D111": 1, "D222": 1, "D333": 1, "D112": 3, "D113": 3, "D221": 3,
            "D223": 3, "D331": 3, "D332": 3, "D123": 6}
    lo = hi = F(0)
    for name, exps in terms:
        t = iv_mul((mult[name], mult[name]), iv_mul((D[name], D[name]), _mono_iv(y, exps)))
        lo += t[0]; hi += t[1]
    lo /= 6; hi /= 6
    return lo, hi


def taylor3_eval(poly, box, h=None):
    """三阶精确 Taylor 包络；返回 (hi, lo, detail)。"""
    c = [(l + u) / 2 for l, u in box]
    y = [((l - u) / 2, (u - l) / 2) for l, u in box]
    fc = C10.peval(poly, c)
    gc = gradient(poly, c)
    Hc = hessian_at(poly, c)
    D = third_derivs(poly)
    qlo, qhi = _quad_hi(Hc, y)
    rlo, rhi = _cubic_hi(D, y)

    if h is not None:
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
            verts = C9.feasible_vertices(box, h)
            if verts:
                lin_hi = max(sum(gc[i] * (v[i] - c[i]) for i in range(3)) for v in verts)
                lin_lo = min(sum(gc[i] * (v[i] - c[i]) for i in range(3)) for v in verts)
            else:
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

    hi = fc + lin_hi + qhi + rhi
    lo = fc + lin_lo + qlo + rlo
    detail = dict(c=c, fc=fc, gc=gc, qhi=qhi, qlo=qlo, rhi=rhi, rlo=rlo,
                  nverts=None if verts is None else len(verts))
    return hi, lo, detail


outside_D = C9.outside_D
contains_chamber = C9.contains_chamber
split = C9.split


def certify(wd, wp, kappa, max_boxes=300000, verbose=False):
    """三阶 Taylor 包络 B&B；返回证书结果 dict。"""
    h = kappa - 1
    psi = C10.psi_of(h)
    polys = C10.polys_f(wd, wp)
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
                hi, lo, detail = taylor3_eval(poly, box, h)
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
                        psi=float(psi), open_boxes=len(stack))
        for b in split(box):
            stack.append(b)
        nsplit += 1
        if verbose and nsplit % 5000 == 0:
            wh = None if worst is None else float(worst[0])
            print(f"  R10 κ={float(kappa)} split={nsplit} open={len(stack)} worst={wh}", flush=True)
    wbox = None if worst is None else [[str(x) for x in iv] for iv in worst[1]]
    wdetail = None
    if worst is not None and worst[3] is not None:
        d = worst[3]
        wdetail = dict(
            c=[str(x) for x in d["c"]], fc=str(d["fc"]),
            gc=[str(x) for x in d["gc"]], qhi=str(d["qhi"]), qlo=str(d["qlo"]),
            rhi=str(d["rhi"]), rlo=str(d["rlo"]))
    return dict(ok=True, nsplit=nsplit, nleaf=nleaf,
                worst_hi=None if worst is None else float(worst[0]),
                psi=float(psi), margin=None if worst is None else float(psi - worst[0]),
                worst_ch=None if worst is None else worst[2],
                worst_box=wbox, worst_detail=wdetail)
