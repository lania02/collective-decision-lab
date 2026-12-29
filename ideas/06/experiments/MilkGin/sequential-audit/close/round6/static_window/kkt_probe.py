# -*- coding: utf-8 -*-
"""[探针] 二次多项式在 D(κ) 上的精确 KKT/顶点枚举，核验 true sup。"""
import os, sys, itertools
from fractions import Fraction as F
HERE = os.path.dirname(os.path.abspath(__file__))
EXP = os.path.normpath(os.path.join(HERE, "..", "..", ".."))
sys.path.insert(0, EXP); sys.path.insert(0, os.path.join(EXP, "static"))
import exact_static as es  # noqa: E402

C5 = F(1, 5)


def region_cons(kind, h):
    # g(r)=c0+c1r1+c2r2+c3r3 <= 0
    cons = [
        (0, -1, 1, 0, "r2<=r1"),
        (0, 0, -1, 1, "r3<=r2"),
        (0, -1, 0, 0, "r1>=0"),
        (0, 0, -1, 0, "r2>=0"),
        (0, 0, 0, -1, "r3>=0"),
        (-1, 1, 0, 0, "r1<=1"),
        (-1, 0, 1, 0, "r2<=1"),
        (-1, 0, 0, 1, "r3<=1"),
        (h, -1, 1, 1, "d1<=1+h"),
        (h, 1, -1, 1, "d2<=1+h"),
        (h, 1, 1, -1, "d3<=1+h"),
    ]
    if kind == "J1":
        cons.append((F(1, 2), -1, 0, 0, "r1>=1/2"))
    else:
        cons.append((F(-1, 2), 1, 0, 0, "r1<=1/2"))
    return cons


def feas(r, cons):
    return all(F(c[0]) + c[1]*r[0] + c[2]*r[1] + c[3]*r[2] <= 0 for c in cons)


def kkt_points(fpoly, cons):
    fg = es.grad(fpoly)
    grads = [(c[1], c[2], c[3]) for c in cons]
    m = len(cons)
    pts = set()
    for sz in range(0, 4):
        for S in itertools.combinations(range(m), sz):
            k = sz
            A, b = [], []
            for t in range(3):
                const = fg[t].get((0, 0, 0), F(0))
                A.append([F(0)] * (3 + k)); b.append(-const)
                for key, val in fg[t].items():
                    nz = [i for i, x in enumerate(key) if x]
                    if len(nz) == 1:
                        A[-1][nz[0]] = val
                for ii, s in enumerate(S):
                    for gi, key in enumerate(grads[s]):
                        if key != 0:
                            A[-1][gi] -= key
            for s in S:
                c = cons[s]
                A.append([F(c[1]), F(c[2]), F(c[3])] + [F(0)] * k)
                b.append(F(-c[0]))
            x0, basis = es.solve_linear(A, b)
            if x0 is None:
                continue
            if not basis:
                r = x0[:3]
                if feas(r, cons):
                    pts.add(tuple(r))
            else:
                if feas(x0[:3], cons):
                    pts.add(tuple(x0[:3]))
                for v in basis:
                    for sgn in (1, -1):
                        tmin = None
                        for c in cons:
                            val = F(c[0]) + c[1]*x0[0] + c[2]*x0[1] + c[3]*x0[2]
                            dirv = c[1]*v[0] + c[2]*v[1] + c[3]*v[2]
                            if dirv > 0:
                                tt = (-val) / dirv
                                if tt >= 0 and (tmin is None or tt < tmin):
                                    tmin = tt
                        if tmin is not None:
                            r = [x0[i] + sgn*tmin*v[i] for i in range(3)]
                            if feas(r, cons):
                                pts.add(tuple(r))
    return pts


def sup_exact(u, v, h):
    out = {}
    for kind, am in (("J1", 1), ("MAJ", 0)):
        f = es.E_poly(am, u, v)
        cons = region_cons(kind, h)
        pts = kkt_points(f, cons)
        best = None; arg = None
        for r in pts:
            val = es.peval(f, r)
            if best is None or val > best:
                best, arg = val, r
        out[kind] = (best, arg, len(pts))
    return out


if __name__ == "__main__":
    for kappa, vv in [("9/5", F(592, 1000)), ("10/5", F(522, 1000))]:
        h = F(kappa) - 1
        res = sup_exact(F(1, 2), vv, h)
        psi = 2*h - 1 + h*h*(1-2*h)/3 + F(2, 81)
        for kind, (best, arg, n) in res.items():
            print(f"κ={kappa} {kind} U/c={float(best)/C5:.6f} pts={n} arg={arg}")
        top = max((z[0] for z in res.values()))
        print(f"  -> sup/c={float(top)/C5:.6f} ψ={float(psi):.6f} margin/c={float(psi-top/C5):.6f}")
