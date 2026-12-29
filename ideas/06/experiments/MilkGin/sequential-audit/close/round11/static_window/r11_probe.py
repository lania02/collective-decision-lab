# -*- coding: utf-8 -*-
"""R11 数值探测（非证书链）：细网格 κ 上候选世界集 LP 极小极大值 vs ψ，
有理权重候选搜索；复算 R10 探针只读复用。结果不进证明链。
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
    def neg(r):
        return -P2.E_mix(r.reshape(1, 3), A)[0]
    best = v.max(); pt = wpt
    cons = [{"type": "ineq", "fun": lambda r: [h - (r[1]+r[2]-r[0]), h - (r[0]+r[2]-r[1]),
                                              h - (r[0]+r[1]-r[2])]}]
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


def snap(wd_float, wp_float, denoms):
    out = {}
    for D in denoms:
        wd_f = F(wd_float).limit_denominator(D)
        wp_f = F(1, 3) - wd_f
        if wp_f > 0 and wp_f.denominator <= D:
            out[(str(wd_f), str(wp_f))] = D
        wp_f = F(wp_float).limit_denominator(D)
        wd_f = F(1, 3) - wp_f
        if wd_f > 0 and wd_f.denominator <= D:
            out.setdefault((str(wd_f), str(wp_f)), D)
    return [dict(wd=a, wp=b, denom=D) for (a, b), D in out.items()]


def main():
    targets = [F(1667, 1000), F(16675, 10000), F(1668, 1000),
               F(16685, 10000), F(1669, 1000)]
    denoms = [40, 48, 60, 72, 78, 84, 96, 108, 120, 123, 131, 132, 156,
              180, 204, 228, 252, 300, 312, 390, 393, 468]
    out = {}
    for k in targets:
        r = lp_run(k)
        wd, wp, other = summarize(r["nz"])
        wd_m, wp_m = float(np.mean(wd)), float(np.mean(wp))
        psi = float(R9C.psi_of(k - 1))
        cands = snap(wd_m, wp_m, denoms)
        rows = []
        for c in cands:
            sup, wpt = R9C.numeric_sup(
                R9C.build_designs(F(c["wd"]), F(c["wp"])), k, ngrid=25, nface=31, nline=121)
            c["sup"] = sup; c["diff"] = sup - psi; c["wpt"] = wpt
            rows.append(c)
        rows.sort(key=lambda z: z["sup"])
        out[str(k)] = dict(psi=psi, lp=dict(t=r["t"], sup=r["sup"], wd=wd, wp=wp,
                                            asym=[max(wd)-min(wd), max(wp)-min(wp)],
                                            other=other),
                           candidates=rows[:8])
        print(f"κ={float(k):.5f} LP sup={r['sup']:.7f} ψ={psi:.7f} diff={r['sup']-psi:+.2e} "
              f"wd_m={wd_m:.4f} wp_m={wp_m:.4f}", flush=True)
        for c in rows[:4]:
            print(f"   候选 wd={c['wd']} wp={c['wp']} sup={c['sup']:.7f} diff={c['diff']:+.2e}")
    json.dump(out, open(os.path.join(HERE, "r11_probe.json"), "w", encoding="utf-8"),
              ensure_ascii=False, indent=1, default=str)


if __name__ == "__main__":
    main()
