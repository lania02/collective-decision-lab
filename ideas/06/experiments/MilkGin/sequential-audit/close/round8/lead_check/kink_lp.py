# -*- coding: utf-8 -*-
"""lead_check：kink 感知的全混合静态 LP（960 纯策略），用于核验「一般混合策略是否胜过 3-pair 均匀族」。

世界集合：网格 17³ ∩ D + 面 d_i=1+h 的 25² 网格 + 线 (h,t,t)/(t,t,t)；
每轮加入最坏世界（含 kink 候选）。输出最大最小 t 与 sup 对照 ψ。
"""
import sys, os, json
import numpy as np
from scipy.optimize import linprog
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import probe_static_full2 as P2


def run(kappa, ngrid=17, nface=25, nline=81, iters=15, logf=None):
    h = float(kappa) - 1
    cand = P2.candidate_worlds(h, ngrid=ngrid, nface=nface, nline=nline)
    W = np.vstack([cand, ])
    last = None
    for it in range(iters):
        M = P2.E_matrix(W).T
        nw, ns = M.shape
        cobj = np.zeros(ns + 1); cobj[-1] = 1.0
        A_ub = np.hstack([M, -np.ones((nw, 1))])
        res = linprog(cobj, A_ub=A_ub, b_ub=np.zeros(nw),
                      A_eq=np.hstack([np.ones((1, ns)), np.zeros((1, 1))]), b_eq=[1.0],
                      bounds=[(0, None)] * ns + [(None, None)], method="highs")
        x = res.x[:ns]; t = res.x[-1]
        A = P2.tables(x)
        v = P2.E_mix(cand, A)
        wval = v.max(); wpt = cand[v.argmax()]
        msg = f"kappa={kappa} it{it}: t={t:.8f} sup_cand={wval:.8f} nW={nw}"
        print(msg, flush=True)
        if logf:
            logf.write(msg + "\n"); logf.flush()
        if last is not None and wval - t < 1e-9:
            break
        last = (t, wval)
        if np.min(np.abs(W - wpt).max(axis=1)) > 1e-9:
            W = np.vstack([W, wpt.reshape(1, 3)])
    return dict(kappa=float(kappa), t=float(t), sup=float(wval), x=[float(z) for z in x], wpt=wpt.tolist())


if __name__ == "__main__":
    ks = [float(s) for s in sys.argv[1:]] or [1.675, 1.68, 1.70]
    out = {}
    for k in ks:
        r = run(k)
        h = k - 1; psi = 2 * h - 1 + h * h * (1 - 2 * h) / 3 + 2 / 81
        print(f"== kappa={k}: t={r['t']:.8f} sup={r['sup']:.8f} psi={psi:.8f} diff={r['sup']-psi:+.2e}", flush=True)
        out[str(k)] = r
    json.dump(out, open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "kink_lp_out.json"), "w"))