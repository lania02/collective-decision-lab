# -*- coding: utf-8 -*-
"""独立复核 R8B：6 设计混合静态计划在 D(κ) 上的严格 sup 上界（自写 Fraction 区间 B&B）。

计划（B 的 cert_r8gen.py 写死的小分母有理数；此处独立重建多项式并与 E_vec 对账）：
  wd: 对角设计 (k,k) 规则 (0,0,1+k) 各权 wd，k=0,1,2 （outcome 0,1→MAJ, 2→J_{k+1}）
  wp: 对设计 (0,1) 规则 (0,2,1,0)、(0,2) 规则 (0,3,1,0)、(1,2) 规则 (0,3,2,0) 各权 wp
"""
import os, sys, json, itertools
from fractions import Fraction as F

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "round7", "static_window"))
sys.path.insert(0, os.path.join(os.path.dirname(HERE), "..", "round7", "static_window"))
try:
    import indep_check_interval as ic
except ImportError:
    sys.path.insert(0, os.path.join(HERE, "..", "..", "round7", "static_window"))
    import indep_check_interval as ic

V = ic
ONE = ic.ONE
R1, R2, R3 = ic.R1, ic.R2, ic.R3


def lin_sub_one(v):
    return ic.ladd(ONE, {k: -x for k, x in v.items()})


def diag_probs(rk):
    one = lin_sub_one(rk)
    return [ic.pmul(one, one), ic.pmul(ic.lscale(ic.pmul(rk, one), F(2)), ONE), ic.pmul(rk, rk)]


def pair_probs(ri, rj):
    oi, oj = lin_sub_one(ri), lin_sub_one(rj)
    return [ic.pmul(oi, oj), ic.pmul(oi, rj), ic.pmul(ri, oj), ic.pmul(ri, rj)]


def plan_poly_general(chamber, wd, wp):
    """返回 F 单位期望悔损多项式（Fraction dict）。"""
    dmin = 0 if chamber == "MAJ" else 1 + int(chamber[1])
    R = [ic.ladd(ic.D[a], {k: -v for k, v in ic.D[dmin].items()}) for a in range(4)]
    r = [R1, R2, R3]
    tot = {}
    # 对角三支
    for k in range(3):
        ps = diag_probs(r[k])
        rule = (0, 0, 1 + k)
        for o in range(3):
            tot = ic.padd(tot, ic.lscale(ic.pmul(ps[o], R[rule[o]]), wd))
    # 对设计三支
    for (i, j), rule in [((0, 1), (0, 2, 1, 0)), ((0, 2), (0, 3, 1, 0)), ((1, 2), (0, 3, 2, 0))]:
        ps = pair_probs(r[i], r[j])
        for o in range(4):
            tot = ic.padd(tot, ic.lscale(ic.pmul(ps[o], R[rule[o]]), wp))
    return tot


def certify_general(kappa, wd, wp, max_boxes=200000, verbose=True):
    h = kappa - 1
    psi = 2 * h - 1 + h * h * (1 - 2 * h) / 3 + F(2, 81)
    polys = {ch: plan_poly_general(ch, wd, wp) for ch in ("MAJ", "J0", "J1", "J2")}
    stack = [((F(0), F(1)), (F(0), F(1)), (F(0), F(1)))]
    nsplit = 0; worst = None; nleaf = 0
    while stack:
        box = stack.pop()
        if ic.outside_D(box, h):
            continue
        done = False
        for ch, pol in polys.items():
            if ic.contains_chamber(box, ch):
                lo, hi = ic.iv_eval(pol, box)
                if hi < psi:
                    done = True; nleaf += 1
                    if worst is None or hi > worst[0]:
                        worst = (hi, box, ch)
                break
        if done:
            continue
        if nsplit >= max_boxes:
            return dict(ok=False, nsplit=nsplit, nleaf=nleaf,
                        worst_hi=None if worst is None else str(worst[0]), psi=str(psi),
                        open_boxes=len(stack))
        for b in ic.split(box):
            stack.append(b)
        nsplit += 1
        if verbose and nsplit % 5000 == 0:
            print(f"  kappa={float(kappa)} split={nsplit} open={len(stack)} leaf_worst={float(worst[0]) if worst else None}", flush=True)
    return dict(ok=True, nsplit=nsplit, nleaf=nleaf, worst_hi=str(worst[0]), psi=str(psi),
                worst_hi_f=float(worst[0]), psi_f=float(psi), margin_f=float(psi - worst[0]),
                worst_ch=worst[2])


if __name__ == "__main__":
    # 先做多项式对账（与 E_vec 浮点比较）
    import numpy as np
    sys.path.insert(0, os.path.join(HERE, "..", "..", "round7", "static_window"))
    sys.path.insert(0, HERE)
    import probe_static_full as P

    def check_point(pt, wd_f, wp_f):
        r1, r2, r3 = pt
        if max(pt) <= F(1, 2):
            ch = "MAJ"
        else:
            ch = "J%d" % pt.index(max(pt))
        pol = plan_poly_general(ch, F(wd_f), F(wp_f))
        val = sum(c * pt[0] ** a * pt[1] ** b * pt[2] ** c3 for (a, b, c3), c in pol.items())
        x = np.zeros(960)
        # 支撑策略索引：STRATS 顺序 (0,0)64,(1,1)64,(2,2)64,(0,1)256,(0,2)256,(1,2)256
        idx = {}
        pos = 0
        for dg in P.DESIGNS:
            n_out = 3 if dg[0] == dg[1] else 4
            for rule in itertools.product(range(4), repeat=n_out):
                idx[(dg, rule)] = pos; pos += 1
        for k in range(3):
            x[idx[((k, k), (0, 0, 1 + k))]] = float(wd_f)
        for dg, rule in [((0, 1), (0, 2, 1, 0)), ((0, 2), (0, 3, 1, 0)), ((1, 2), (0, 3, 2, 0))]:
            x[idx[(dg, rule)]] = float(wp_f)
        ref = P.E_mix(np.array([[float(z) for z in pt]]), P.tables(x))[0]
        return float(val), float(ref)

    wd = F(139, 600); wp = F(61, 600)
    print("sum weights", 3 * wd + 3 * wp)
    for pt in [(F(7, 10), F(264, 1000), F(264, 1000)), (F(1, 3), F(1, 3), F(1, 3)), (F(1, 5), F(2, 5), F(3, 10))]:
        a, b = check_point(pt, wd, wp)
        print("  poly vs E_mix:", round(a, 9), round(b, 9), abs(a - b))
    res = certify_general(F(1674, 1000), wd, wp, max_boxes=200000)
    print("kappa=1.674:", res)
    json.dump({k: (str(v) if not isinstance(v, (int, float, bool, type(None))) else v) for k, v in res.items()},
              open(os.path.join(HERE, "indep_r8_1674.json"), "w"), ensure_ascii=False, indent=1)