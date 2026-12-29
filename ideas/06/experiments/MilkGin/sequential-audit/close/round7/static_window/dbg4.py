# -*- coding: utf-8 -*-
"""核验 plan_poly 与精确有理 E_vec 一致；定位 1.0/c Bernstein 来源。"""
import os, sys, json
from fractions import Fraction as F
HERE = os.path.dirname(os.path.abspath(__file__))
EXP = os.path.normpath(os.path.join(HERE, "..", "..", ".."))
sys.path.insert(0, EXP); sys.path.insert(0, HERE); sys.path.insert(0, os.path.join(EXP, "seq"))
import polys, exact_static as es, seq_ub as ub

C = F(1, 5)
PAIRS = [(0, 1, 2), (0, 2, 1), (1, 2, 0)]


def acc(r):
    r1, r2, r3 = r
    return [1 - C*(r1+r2+r3),
            1-C + C*(r1-r2-r3), 1-C + C*(r2-r1-r3), 1-C + C*(r3-r1-r2)]


def evec_exact(x, r):
    a, b, c, d, e, f, g, y, p, q = x
    A = acc(r); am = max(range(4), key=lambda t: A[t])
    reg = [A[am]-A[t] for t in range(4)]
    tot = F(0)
    for (i, j, k) in PAIRS:
        xi, xj = r[i], r[j]
        p10 = xi*(1-xj); p01 = (1-xi)*xj; p11 = xi*xj; p00 = (1-xi)*(1-xj)
        w10 = {1+i: a, 1+j: b, 1+k: c, 0: d}
        w01 = {1+j: a, 1+i: b, 1+k: c, 0: d}
        w11 = {1+i: e/2, 1+j: e/2, 1+k: f, 0: g}
        w00 = {1+i: y/2, 1+j: y/2, 1+k: p, 0: q}
        def act(w): return sum((wt*reg[ai] for ai, wt in w.items()), F(0))
        tot += p10*act(w10)+p01*act(w01)+p11*act(w11)+p00*act(w00)
    return tot/3, am


def main():
    plans = json.load(open(os.path.join(HERE, "..", "..", "round6", "static_window",
                        "witness_cutplane.json"), encoding="utf-8"))
    for k in ["1.7", "1.8"]:
        x = [F(v) for v in plans[k]["x"]]
        Pol = {am: polys.plan_poly(am, x) for am in range(4)}
        h = F(plans[k]["h"])
        pts = [(F(1,2),F(1,2),F(1,2)), (F(1,3),F(1,3),F(1,3)),
               (F(2,3),F(1,6),F(1,6)), (F(1,2),F(1,4),F(1,4)),
               (F(3,4),F(1,8),F(1,8)), (F(1,3),F(1,3),F(1,3)-h)]
        print(f"=== kappa={k} h={h}")
        for r in pts:
            if any(z < 0 or z > 1 for z in r): continue
            d = [1-r[i]+r[j]+r[l] for i,(j,l) in enumerate([(1,2),(0,2),(0,1)])]
            if max(d) > 1+h: continue
            ev, am = evec_exact(x, r)
            pv = polys.evaluate(Pol[am], r)
            print(f"  r={tuple(round(float(z),3) for z in r)} am={am} "
                  f"Evec/c={float(ev/C):.5f} Poly/c={float(pv/C):.5f} match={ev==pv}")
        root = ((F(0),F(0),F(0)),(F(1),F(1),F(1)))
        for am in range(4):
            T = ub.to_tensor(Pol[am])
            bb = ub.bern_on_box(T, *root)
            print(f"  am={am} rootBern/c={float(bb/C):.5f}")


if __name__ == "__main__":
    main()
