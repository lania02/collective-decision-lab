# -*- coding: utf-8 -*-
"""R12 数值复核（非证书链；历史探针）：1.6674 切平面 LP + SLSQP 候选策略 sup。

`r12_probe.py` 的 LP 解经一次 SLSQP 松弛后得到高于 ψ 的最坏值；
本脚本把 SLSQP 找到的世界加回候选集继续切平面，迭代至 LP 下界与最坏值稳定，
并用 top30 SLSQP 检查候选混合的 sup。结果仅作数值定位，不进证明链。
1.6674 后续已由 r12_tighten_16674.py 取得 STRICT 证书（cert_r12_16674.json），
本探针仅保留历史记录。
"""
import os, sys, json, time
from fractions import Fraction as F
import numpy as np
from scipy.optimize import linprog, minimize

HERE = os.path.dirname(os.path.abspath(__file__))
EXP = os.path.normpath(os.path.join(HERE, "..", "..", ".."))
sys.path.insert(0, os.path.join(EXP, "close", "round8", "lead_check"))
sys.path.insert(0, os.path.join(EXP, "close", "round9", "static_window"))
import probe_static_full2 as P2  # noqa: E402
import r9_common as R9C  # noqa: E402


def refine(pt, A, h):
    neg = lambda r: -P2.E_mix(r.reshape(1, 3), A)[0]
    cons = [{"type": "ineq", "fun": lambda r: [
        h - (r[1] + r[2] - r[0]),
        h - (r[0] + r[2] - r[1]),
        h - (r[0] + r[1] - r[2])]}]
    rr = minimize(neg, pt, method="SLSQP", bounds=[(0, 1)] * 3,
                  constraints=cons, options=dict(ftol=1e-15, maxiter=300))
    return (rr.x if rr.success else pt), (-rr.fun if rr.success else float(P2.E_mix(pt.reshape(1, 3), A)[0]))


def main(kappa=F(16674, 10000), iters=12, top=30):
    h = float(kappa) - 1
    psi = float(R9C.psi_of(kappa - 1))
    W = P2.candidate_worlds(h, ngrid=25, nface=31, nline=121)
    t = 0.0
    x = None
    for it in range(iters):
        E = P2.E_matrix(W)
        ns, nw = E.shape
        c = np.zeros(ns + 1); c[-1] = 1.0
        res = linprog(c,
                      A_ub=np.hstack([E.T, -np.ones((nw, 1))]), b_ub=np.zeros(nw),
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
    A = P2.tables(x)
    v = P2.E_mix(W, A)
    best = 0.0
    bestpt = None
    for s in np.argsort(-v)[:top]:
        pt, val = refine(W[s], A, h)
        if val > best:
            best, bestpt = val, pt
    masses = {}
    for i, w in enumerate(x):
        dg = P2.STRATS[i][0]
        masses[dg] = masses.get(dg, 0.0) + float(w)
    out = dict(kappa=str(kappa), psi=psi, lp_lower=float(t), slsqp_sup=float(best),
               diff_sup=float(best - psi), diff_lp=float(t - psi),
               n_world=int(len(W)), best_world=bestpt.tolist() if bestpt is not None else None,
               design_masses={str(k): v for k, v in sorted(masses.items())},
               note="numeric probe only; not a certificate")
    json.dump(out, open(os.path.join(HERE, "r12_probe_cut.json"), "w", encoding="utf-8"),
              ensure_ascii=False, indent=1)
    print(f"kappa={float(kappa):.4f} LP_lower={t:.10f} SLSQP_sup={best:.10f} "
          f"psi={psi:.10f} diff_sup={best-psi:+.2e} nW={len(W)}")
    return out


if __name__ == "__main__":
    main()