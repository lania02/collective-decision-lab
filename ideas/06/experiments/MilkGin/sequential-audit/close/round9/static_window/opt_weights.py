# -*- coding: utf-8 -*-
"""R9 任务(b)：kink LP 数值寻优 6 支撑权重，检验 3 重对称/6 支撑结构，小分母有理化。

仅数值找候选；所有有理数权重在 cert 脚本内逐位量化并单独核验，本脚本结果不进证书链。
输出：各 κ 的 LP 最优值/数值 sup/非零支撑/对称偏差/候选有理权重与数值 sup。
"""
import os, sys, itertools, json
from fractions import Fraction as F
import numpy as np
from scipy.optimize import linprog, minimize

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import r9_common as R9
import probe_static_full2 as P2

DESIGNS = [(0, 0), (1, 1), (2, 2), (0, 1), (0, 2), (1, 2)]
IDX = []
for dg in DESIGNS:
    n_out = 3 if dg[0] == dg[1] else 4
    for rule in itertools.product(range(4), repeat=n_out):
        IDX.append((dg, rule))

DIAG_RULE = {0: (0, 0, 1), 1: (0, 0, 2), 2: (0, 0, 3)}
PAIR_RULE = {(0, 1): (0, 2, 1, 0), (0, 2): (0, 3, 1, 0), (1, 2): (0, 3, 2, 0)}


def run_lp(kappa, ngrid=25, nface=31, nline=121, iters=20):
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
    return dict(t=float(t), sup=float(best), wpt=pt.tolist(), nz=nz)


PAIR_LIST = [(0, 1), (0, 2), (1, 2)]


def summarize(nz):
    """按 3 重对称 6 支撑归组；返回 wd 列表、wp 列表、其余支撑。"""
    wd = [0.0, 0.0, 0.0]; wp = [0.0, 0.0, 0.0]; other = []
    for (dg, rule), w in nz:
        if dg[0] == dg[1] and rule == DIAG_RULE[dg[0]]:
            wd[dg[0]] = w
        elif dg in PAIR_RULE and rule == PAIR_RULE[dg]:
            wp[PAIR_LIST.index(dg)] = w
        else:
            other.append(((dg, rule), w))
    return wd, wp, other


def snap_rational(wd, wp, denoms=(100, 120, 150, 200, 240, 300, 500, 600, 750)):
    """在 3wd+3wp=1 约束下找最简小分母有理权重；返回候选列表。"""
    out = []
    for D in denoms:
        wd_f = F(wd).limit_denominator(D)
        wp_f = F(1, 3) - wd_f
        if wp_f.denominator <= D and wp_f > 0:
            out.append((str(wd_f), str(wp_f), D))
    # 对称：也用 wp 优先
    for D in denoms:
        wp_f = F(wp).limit_denominator(D)
        wd_f = F(1, 3) - wp_f
        if wd_f.denominator <= D and wd_f > 0:
            cand = (str(wd_f), str(wp_f), D)
            if cand not in out:
                out.append(cand)
    return out


def numeric_sup_weights(wd, wp, kappa, ngrid=25, nface=31, nline=121):
    designs = R9.build_designs(F(wd), F(wp))
    return R9.numeric_sup(designs, F(kappa), ngrid=ngrid, nface=nface, nline=nline)


def main():
    targets = ["1.669", "1.67", "1.672", "1.674", "1.675", "1.68"]
    res = {}
    for k in targets:
        r = run_lp(F(k))
        wd, wp, other = summarize(r["nz"])
        psi = float(R9.psi_of(F(k) - 1))
        print(f"== κ={k} LP t={r['t']:.7f} 数值 sup={r['sup']:.7f} ψ={psi:.7f} "
              f"diff={r['sup']-psi:+.2e} wpt={np.round(r['wpt'],4).tolist()}")
        print(f"   wd={np.round(wd,6).tolist()} wp={np.round(wp,6).tolist()} other={other}")
        asym = max(wd) - min(wd), max(wp) - min(wp)
        print(f"   对称偏差: wd {asym[0]:.2e}  wp {asym[1]:.2e}  n_nz={len(r['nz'])}")
        cands = snap_rational(float(np.mean(wd)), float(np.mean(wp)))
        rows = []
        for wds, wps, D in cands:
            sup, wpt = numeric_sup_weights(wds, wps, k)
            rows.append(dict(wd=wds, wp=wps, denom=D, sup=sup, wpt=wpt, diff=sup - psi))
            print(f"   有理候选 wd={wds} wp={wps} (D={D}) sup={sup:.7f} diff={sup-psi:+.2e}")
        res[k] = dict(t=r["t"], sup=r["sup"], psi=psi, wd=wd, wp=wp, other=other,
                      asym=list(asym), candidates=rows)
    json.dump(res, open(os.path.join(HERE, "opt_weights_r9.json"), "w", encoding="utf-8"),
              ensure_ascii=False, indent=1)


if __name__ == "__main__":
    main()
