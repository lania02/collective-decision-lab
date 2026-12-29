# -*- coding: utf-8 -*-
"""R12b/R12c：重跑指定 κ 的切平面（与 r12_probe_cut.py 同逻辑）并导出收敛 LP 策略 x。

用法：python r12_cut_dump.py [kappa×10000]（默认 16674 → 1.6674）
输出：cut_solution_<tag>.json
  - nz：非零纯策略（design, rule, weight）
  - design_masses：各设计总质量
仅数值定位，不进证明链。
"""
import os
import sys
import json
from fractions import Fraction as F
import numpy as np
from scipy.optimize import linprog, minimize

HERE = os.path.dirname(os.path.abspath(__file__))
EXP = os.path.normpath(os.path.join(HERE, "..", "..", ".."))
sys.path.insert(0, os.path.join(EXP, "close", "round8", "lead_check"))
sys.path.insert(0, os.path.join(EXP, "close", "round9", "static_window"))
import probe_static_full2 as P2  # noqa: E402


def refine(pt, A, h):
    neg = lambda r: -P2.E_mix(r.reshape(1, 3), A)[0]
    cons = [{"type": "ineq", "fun": lambda r: [
        h - (r[1] + r[2] - r[0]),
        h - (r[0] + r[2] - r[1]),
        h - (r[0] + r[1] - r[2])]}]
    rr = minimize(neg, pt, method="SLSQP", bounds=[(0, 1)] * 3,
                  constraints=cons, options=dict(ftol=1e-15, maxiter=300))
    return (rr.x if rr.success else pt), (-rr.fun if rr.success else float(P2.E_mix(pt.reshape(1, 3), A)[0]))


def main(kappa=F(16674, 10000), iters=12, top=30, tag="16674"):
    h = float(kappa) - 1
    W = P2.candidate_worlds(h, ngrid=25, nface=31, nline=121)
    t = 0.0
    x = None
    for it in range(iters):
        E = P2.E_matrix(W)
        ns, nw = E.shape
        c = np.zeros(ns + 1); c[-1] = 1.0
        res = linprog(c, A_ub=np.hstack([E.T, -np.ones((nw, 1))]), b_ub=np.zeros(nw),
                      A_eq=np.hstack([np.ones((1, ns)), np.zeros((1, 1))]), b_eq=[1.0],
                      bounds=[(0, None)] * ns + [(None, None)], method="highs")
        x = res.x[:ns]; t = res.x[-1]
        A = P2.tables(x)
        v = P2.E_mix(W, A)
        pt, val = refine(W[int(v.argmax())], A, h)
        if np.min(np.abs(W - pt).max(axis=1)) > 1e-10:
            W = np.vstack([W, pt.reshape(1, 3)])
        if it >= 8 and val - t < 1e-11:
            break
    nz = [(P2.STRATS[i], float(w)) for i, w in enumerate(x) if abs(w) > 1e-10]
    masses = {}
    for (dg, rule), w in nz:
        masses[str(dg)] = masses.get(str(dg), 0.0) + w
    out = dict(kappa=str(kappa), lp_lower=float(t), n_world=int(len(W)),
               nz=[dict(design=list(dg), rule=list(rule), weight=w) for (dg, rule), w in nz],
               design_masses=masses, sum_weight=float(sum(w for _, w in nz)))
    path = os.path.join(HERE, f"cut_solution_{tag}.json")
    json.dump(out, open(path, "w", encoding="utf-8"), ensure_ascii=False, indent=1)
    print(f"lp_lower={t:.10f} nW={len(W)} nnz={len(nz)} sum={sum(w for _,w in nz):.12f}")
    print("masses", masses)
    for (dg, rule), w in sorted(nz, key=lambda z: -z[1])[:20]:
        print(f"  {dg} {rule} {w:.8f}")


if __name__ == "__main__":
    if len(sys.argv) > 1:
        main(F(int(sys.argv[1]), 10000), tag=sys.argv[1])
    else:
        main()