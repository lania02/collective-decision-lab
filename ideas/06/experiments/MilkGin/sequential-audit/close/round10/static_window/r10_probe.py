# -*- coding: utf-8 -*-
"""R10 数值探测（非证书链）：细网格 κ 上候选世界集 LP 极小极大值 vs ψ，
报告最坏世界、活跃支撑、对称偏差。复用 R8/R9 的只读模块，不改任何已跟踪文件。
"""
import os, sys, json, itertools
from fractions import Fraction as F
import numpy as np
from scipy.optimize import linprog, minimize

HERE = os.path.dirname(os.path.abspath(__file__))
EXP = os.path.normpath(os.path.join(HERE, "..", "..", ".."))
R9 = os.path.join(EXP, "close", "round9", "static_window")
R8L = os.path.join(EXP, "close", "round8", "lead_check")
sys.path.insert(0, R9)
sys.path.insert(0, R8L)
import r9_common as R9C  # noqa: E402
import probe_static_full2 as P2  # noqa: E402

DIAG_RULE = {0: (0, 0, 1), 1: (0, 0, 2), 2: (0, 0, 3)}
PAIR_RULE = {(0, 1): (0, 2, 1, 0), (0, 2): (0, 3, 1, 0), (1, 2): (0, 3, 2, 0)}
PAIR_LIST = [(0, 1), (0, 2), (1, 2)]
IDX = []
for dg in P2.DESIGNS:
    n_out = 3 if dg[0] == dg[1] else 4
    for rule in itertools.product(range(4), repeat=n_out):
        IDX.append((dg, rule))


def lp_run(kappa, ngrid=25, nface=31, nline=121, iters=15):
    h = float(kappa) - 1
    W = P2.candidate_worlds(h, ngrid=ngrid, nface=nface, nline=nline)
    last = None
    for _ in range(iters):
        M = P2.E_matrix(W).T
        nw, ns = M.shape
        cobj = np.zeros(ns + 1); cobj[-1] = 1.0
        res = linprog(cobj, A_ub=np.hstack([M, -np.ones((nw, 1))]), b_ub=np.zeros(nw),
                      A_eq=np.hstack([np.ones((1, ns)), np.zeros((1, 1))]), b_eq=[1.0],
                      bounds=[(0, None)] * ns + [(None, None)], method="highs")
        if res.x is None:
            continue
        x = res.x[:ns]; t = res.x[-1]
        A = P2.tables(x)
        v = P2.E_mix(W, A)
        wpt = W[int(v.argmax())]
        if last is not None and v.max() - t < 1e-10:
            break
        last = (t, v.max())
        if np.min(np.abs(W - wpt).max(axis=1)) > 1e-9:
            W = np.vstack([W, wpt.reshape(1, 3)])
    # SLSQP 精修最坏世界
    def neg(r):
        return -P2.E_mix(r.reshape(1, 3), A)[0]
    best = v.max(); pt = wpt
    cons = [{"type": "ineq", "fun": lambda r: [h - (r[1]+r[2]-r[0]), h - (r[0]+r[2]-r[1]), h - (r[0]+r[1]-r[2])]}]
    for s in np.argsort(-v)[:10]:
        try:
            rr = minimize(neg, W[s], method="SLSQP", bounds=[(0, 1)]*3, constraints=cons,
                          options=dict(ftol=1e-15, maxiter=300))
            if rr.success and -rr.fun > best:
                best, pt = -rr.fun, rr.x
        except Exception:
            pass
    nz = [(IDX[i], float(w)) for i, w in enumerate(x) if abs(w) > 1e-8]
    return dict(t=float(t), sup=float(best), wpt=pt.tolist(), nz=nz, n_world=len(W))


def summarize(nz):
    wd = [0.0, 0.0, 0.0]; wp = [0.0, 0.0, 0.0]; other = []
    for (dg, rule), w in nz:
        if dg[0] == dg[1] and rule == DIAG_RULE[dg[0]]:
            wd[dg[0]] = w
        elif dg in PAIR_RULE and rule == PAIR_RULE[dg]:
            wp[PAIR_LIST.index(dg)] = w
        else:
            other.append(((dg, rule), round(w, 6)))
    return wd, wp, other


def main():
    targets = [F(5, 3), F(16675, 10000), F(1668, 1000), F(16685, 10000),
               F(1669, 1000), F(167, 100), F(1672, 1000)]
    out = {}
    for k in targets:
        r = lp_run(k)
        wd, wp, other = summarize(r["nz"])
        psi = float(R9C.psi_of(k - 1))
        asym = [max(wd) - min(wd), max(wp) - min(wp)]
        rec = dict(V_lp=r["t"], sup=r["sup"], psi=psi, diff=r["sup"] - psi,
                   wd=wd, wp=wp, asym=asym, other=other, wpt=r["wpt"], n_world=r["n_world"])
        out[str(k)] = rec
        print(f"κ={float(k):.5f} V_lp={r['t']:.7f} sup={r['sup']:.7f} ψ={psi:.7f} "
              f"diff={r['sup']-psi:+.2e} wd={np.round(wd,5).tolist()} wp={np.round(wp,5).tolist()} "
              f"asym={[round(x,2) for x in asym]} other={other} wpt={np.round(r['wpt'],4).tolist()}",
              flush=True)
    json.dump(out, open(os.path.join(HERE, "r10_probe.json"), "w", encoding="utf-8"),
              ensure_ascii=False, indent=1)


if __name__ == "__main__":
    main()
