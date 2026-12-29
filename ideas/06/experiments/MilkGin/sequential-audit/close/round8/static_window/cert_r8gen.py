# -*- coding: utf-8 -*-
"""R8B：6 支撑混合计划（3 对角设计 + 3 对设计）的严格上界证书。

复用 R8 gen_plan 一般设计多项式工厂 + R7 indep_check_interval 的纯 Fraction 区间算术
分支定界（无 Bernstein、无浮点）。多项式由 gen_plan.build 给出（acc 单位），
乘 1/c=5 转 F 单位后与 ψ(h) 比较。

计划结构（从 lead_check/kink_lp_out.json 解码，已核对）：
  对角设计 (i,i) 规则 (0,0,1+i)：00→MAJ, mid→MAJ, 11→J_i；权重 wd
  对设计 (i,j) 规则：(0,1)→(0,2,1,0)，(0,2)→(0,3,1,0)，(1,2)→(0,3,2,0)；权重 wp
  3·wd + 3·wp = 1。

口径：c=1/5；动作 0=MAJ,1=J1,2=J2,3=J3；F 单位 R_a = d_a - min_b d_b。
"""
import os, sys, json
from fractions import Fraction as F

HERE = os.path.dirname(os.path.abspath(__file__))
EXP = os.path.normpath(os.path.join(HERE, "..", "..", ".."))
sys.path.insert(0, EXP)
sys.path.insert(0, HERE)
import gen_plan  # noqa: E402

C5 = F(1, 5)

# 对设计规则：outcome 顺序 00,01,10,11
PAIR_RULE = {(0, 1): (0, 2, 1, 0), (0, 2): (0, 3, 1, 0), (1, 2): (0, 3, 2, 0)}
PAIRS = [(0, 1), (0, 2), (1, 2)]


def build_designs(wd, wp):
    wd, wp = F(wd), F(wp)
    designs = []
    for i in range(3):
        designs.append({
            "mu": wd, "kind": "same", "spec": i,
            "weights": [{0: F(1)}, {0: F(1)}, {1 + i: F(1)}],
        })
    for (i, j) in PAIRS:
        rule = PAIR_RULE[(i, j)]
        designs.append({
            "mu": wp, "kind": "pair", "spec": (i, j),
            "weights": [{rule[o]: F(1)} for o in range(4)],
        })
    assert 3 * wd + 3 * wp == 1, (wd, wp)
    return designs


# ---- 区间算术（与 indep_check_interval 同构，多项式来自 gen_plan） --------------------
def iv_add(a, b): return (a[0] + b[0], a[1] + b[1])
def iv_mul(a, b):
    ps = (a[0] * b[0], a[0] * b[1], a[1] * b[0], a[1] * b[1])
    return (min(ps), max(ps))
def iv_pow(a, n):
    if n == 0: return (F(1), F(1))
    out = a
    for _ in range(n - 1):
        out = iv_mul(out, a)
    return out

def iv_eval(poly, box):
    lo = hi = F(0)
    for (a, b, c), coef in poly.items():
        t = (coef, coef)
        for iv, e in zip(box, (a, b, c)):
            if e:
                t = iv_mul(t, iv_pow(iv, e))
        lo += t[0]; hi += t[1]
    return (lo, hi)

def contains_chamber(box, chamber):
    (l1, u1), (l2, u2), (l3, u3) = box
    if chamber == "MAJ":
        return all(u <= F(1, 2) for u in (u1, u2, u3))
    i = int(chamber[1]); lo = [l1, l2, l3]; hi = [u1, u2, u3]
    if lo[i] < F(1, 2): return False
    for j in range(3):
        if j != i and hi[i] < lo[j]: return False
    return True

def outside_D(box, h):
    l, u = zip(*box)
    for i in range(3):
        j, k = [t for t in range(3) if t != i]
        if l[j] + l[k] - u[i] > h: return True
    return False

def split(box):
    w = [u - l for l, u in box]
    i = max(range(3), key=lambda z: w[z])
    l, u = box[i]; m = (l + u) / 2
    b1 = list(box); b1[i] = (l, m)
    b2 = list(box); b2[i] = (m, u)
    return [tuple(b1), tuple(b2)]


CHAM = {"MAJ": 0, "J0": 1, "J1": 2, "J2": 3}


def psi_of(h):
    return 2 * h - 1 + h * h * (1 - 2 * h) / 3 + F(2, 81)


def certify(designs, kappa, max_boxes=200000, verbose=True):
    h = kappa - 1
    psi = psi_of(h)
    # F 单位：gen_plan.build 为 acc 单位，乘 1/c=5
    polys = {}
    for ch, am in CHAM.items():
        acc = gen_plan.build(am, designs)
        polys[ch] = {k: v / C5 for k, v in acc.items()}
    stack = [((F(0), F(1)), (F(0), F(1)), (F(0), F(1)))]
    nsplit = nleaf = 0
    worst = None
    snap = []
    while stack:
        box = stack.pop()
        if outside_D(box, h): continue
        done = False
        for ch, poly in polys.items():
            if contains_chamber(box, ch):
                lo, hi = iv_eval(poly, box)
                if hi < psi:
                    done = True; nleaf += 1
                    if worst is None or hi > worst[0]: worst = (hi, box, ch)
                break
        if done: continue
        if nsplit >= max_boxes:
            return dict(ok=False, nsplit=nsplit, nleaf=nleaf,
                        worst=None if worst is None else float(worst[0]),
                        psi=float(psi), open_boxes=len(stack),
                        worst_box=None if worst is None else worst[1],
                        worst_ch=None if worst is None else worst[2],
                        snap=snap)
        for b in split(box): stack.append(b)
        nsplit += 1
        if verbose and nsplit % 2000 == 0:
            wh = None if worst is None else float(worst[0])
            snap.append((nsplit, len(stack), wh, float(psi)))
            print(f"  kappa={float(kappa)} split={nsplit} open={len(stack)} worst_hi={wh} psi={float(psi):.6f}", flush=True)
    return dict(ok=True, nsplit=nsplit, nleaf=nleaf,
                worst_hi=float(worst[0]) if worst else None, psi=float(psi),
                margin=float(psi - worst[0]) if worst else None,
                worst_box=worst[1] if worst else None, worst_ch=worst[2] if worst else None,
                snap=snap)


# ---- 数值预检（numpy，F 单位，网格+面+线） ----------------------------------------
def numeric_sup(designs, kappa, ngrid=25, nface=25, nline=81):
    import numpy as np
    sys.path.insert(0, os.path.normpath(os.path.join(HERE, "..", "lead_check")))
    import probe_static_full2 as P2
    h = float(kappa) - 1
    W = P2.candidate_worlds(h, ngrid=ngrid, nface=nface, nline=nline)
    A = {}
    for d in designs:
        dg = d["spec"] if d["kind"] == "pair" else (d["spec"], d["spec"])
        n_out = 3 if d["kind"] == "same" else 4
        arr = np.zeros((n_out, 4))
        for o, w in enumerate(d["weights"]):
            for ai, wt in w.items(): arr[o, ai] += float(wt)
        arr *= float(d["mu"])
        A[dg] = arr
    v = P2.E_mix(W, A)
    return float(v.max()), W[int(v.argmax())].tolist()


PLANS = {
    # kappa: (wd, wp, 备注)
    "1.672": (F(851, 3000), F(149, 3000), "LP 1.672 权重 851/3000,149/3000"),
    "1.674": (F(139, 600), F(61, 600), "695/3000,305/3000 约分"),
    "1.675": (F(119, 516), F(53, 516), "LP 小分母建议值"),
    "1.68": (F(7, 250), F(229, 750), "84/3000,916/3000 约分"),
}


if __name__ == "__main__":
    targets = sys.argv[1:] or ["1.675"]
    out = {}
    for k in targets:
        kappa = F(k)
        wd, wp, note = PLANS[k]
        designs = build_designs(wd, wp)
        sup, wpt = numeric_sup(designs, kappa)
        psi = float(psi_of(kappa - 1))
        print(f"== κ={k} wd={wd} wp={wp} note={note}")
        print(f"   数值 sup={sup:.7f} ψ={psi:.7f} diff={sup-psi:+.2e} wpt={wpt}")
        res = certify(designs, kappa, max_boxes=200000)
        res["wd"] = str(wd); res["wp"] = str(wp); res["psi"] = psi
        res["numeric_sup"] = sup; res["numeric_wpt"] = wpt
        out[k] = res
        print(f"   证书: ok={res['ok']} split={res['nsplit']} leaf={res['nleaf']} "
              f"U/c={res.get('worst_hi')} margin={res.get('margin')} open={res.get('open_boxes')}")
    json.dump(out, open(os.path.join(HERE, "r8gen.json"), "w", encoding="utf-8"),
              ensure_ascii=False, indent=1, default=str)
