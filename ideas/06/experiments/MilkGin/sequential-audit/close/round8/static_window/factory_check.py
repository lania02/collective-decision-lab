# -*- coding: utf-8 -*-
"""#4 工厂自核验：gen_plan.build 与直接 E_vec 逐项比对（含 same/pair 混合设计）。"""
import os, sys
from fractions import Fraction as F
HERE = os.path.dirname(os.path.abspath(__file__))
EXP = os.path.normpath(os.path.join(HERE, "..", "..", ".."))
R7 = os.path.join(EXP, "close", "round7", "static_window")
sys.path.insert(0, EXP); sys.path.insert(0, R7)
import gen_plan, polys  # noqa: E402

# 任意混合设计：两个 pair + 一个 same，权重 1/3 各
def designs_mixed():
    return [
        {"mu": F(1, 3), "kind": "pair", "spec": (0, 1),
         "weights": [{1: F(1)}, {2: F(1)}, {3: F(1)}, {0: F(1)}]},
        {"mu": F(1, 3), "kind": "pair", "spec": (0, 2),
         "weights": [{1: F(1)}, {3: F(1)}, {2: F(1)}, {0: F(1)}]},
        {"mu": F(1, 3), "kind": "same", "spec": 1,
         "weights": [{0: F(1)}, {2: F(1)}, {0: F(1)}]},
    ]


def designs_pair_sym(x):
    a, b, c, d, e, f, g, y, p, q = [F(v) for v in x]
    pairs = [(0, 1, 2), (0, 2, 1), (1, 2, 0)]
    out = []
    for (i, j, k) in pairs:
        # gen_plan pair outcome 顺序: 00, 01, 10, 11
        w = [
            {1+i: y/2, 1+j: y/2, 1+k: p, 0: q},
            {1+j: a, 1+i: b, 1+k: c, 0: d},
            {1+i: a, 1+j: b, 1+k: c, 0: d},
            {1+i: e/2, 1+j: e/2, 1+k: f, 0: g},
        ]
        out.append({"mu": F(1, 3), "kind": "pair", "spec": (i, j), "weights": w})
    return out


def main():
    pts = [(F(1,2),F(1,2),F(1,2)), (F(1,3),F(1,3),F(1,3)),
           (F(2,3),F(1,6),F(1,6)), (F(7,10),F(3,10),F(3,10))]
    # 1) 3-pair 对称族：gen_plan 应复现 R7 plan_poly
    x17 = [1,0,0,0, 0,0,1, 0, F(3143,10000), F(6857,10000)]
    ds = designs_pair_sym(x17)
    ok1 = True
    for am in range(4):
        P = gen_plan.build(am, ds)
        Q = polys.plan_poly(am, x17)
        if P != Q:
            ok1 = False
    print(f"[factory] 3-pair 复现 plan_poly: {ok1}")

    # 2) 混合 same+pair：build vs 直接 E_vec
    dm = designs_mixed()
    ok2 = True
    for r in pts:
        for am in range(4):
            P = gen_plan.build(am, dm)
            pv = gen_plan.evaluate(P, r)
            ev, amax = gen_plan.evec_exact(dm, r)
            # build(am) 只在 am=amax 时等于真实悔损；比较对应 chamber
            if am == amax and pv != ev:
                ok2 = False
                print(f"  mismatch r={r} am={amax} poly={pv} evec={ev}")
    print(f"[factory] 混合设计 vs E_vec 一致: {ok2}")
    return ok1 and ok2


if __name__ == "__main__":
    import sys
    sys.exit(0 if main() else 1)
