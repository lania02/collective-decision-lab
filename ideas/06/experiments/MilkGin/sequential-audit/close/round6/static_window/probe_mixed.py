# -*- coding: utf-8 -*-
"""[探索/非证书/已知有缺陷] 静态混合计划 primal LP（松弛版）。

⚠️ 已知缺陷：y=μ·q 松弛未约束每个 outcome 上的动作分布归一化，
LP 会把质量压到 q=0 的坏 outcome 上，得到 0.06 量级的虚低值，不可作为任何证书。
正确的对称族 primal 见 witness_cutplane.py（按 outcome 组归一化）。
本文件仅留作缺陷记录，禁止引用其 LP 值。
"""
import os, sys, json, itertools
import numpy as np
from scipy.optimize import linprog

HERE = os.path.dirname(os.path.abspath(__file__))
EXP = os.path.normpath(os.path.join(HERE, "..", "..", ".."))
sys.path.insert(0, EXP)
sys.path.insert(0, os.path.join(EXP, "static"))
sys.path.insert(0, os.path.join(EXP, "close", "round5"))
import static_best_prior as sbp  # noqa: E402
from static_prior_boundary2 import worlds  # noqa: E402

C = 0.2
DES = sbp.DES


def design_outcomes(d):
    return 3 if d[0] == d[1] else 4


def regret(W):
    return sbp.reg(W)  # acc 单位，列 4 动作


def solve(kappa, N=48):
    h = kappa - 1
    W = worlds(kappa, N=N)
    G = regret(W)  # nw x 4
    nw = len(W)
    # 变量索引：每个设计 d 的 (o,a) 扁平；最后 t
    blocks = []
    idx = 0
    for d in DES:
        no = design_outcomes(d)
        blocks.append((idx, idx + no * 4))
        idx += no * 4
    ny = idx
    t_var = ny

    # 概率矩阵 P[w, d, o]
    # 目标 min t
    cobj = np.zeros(ny + 1); cobj[t_var] = 1
    Aub = np.zeros((nw, ny + 1)); bub = np.zeros(nw)
    for wi, r in enumerate(W):
        r = np.array(r, dtype=float)
        row = np.zeros(ny + 1)
        for di, d in enumerate(DES):
            P = sbp.probs(r[None, :], d)[0]  # 长度 no
            no = design_outcomes(d)
            b0, b1 = blocks[di]
            for o in range(no):
                for a in range(4):
                    ycol = b0 + o * 4 + a
                    row[ycol] = P[o] * G[wi, a]
        row[t_var] = -1
        Aub[wi] = row
    # Σ_d μ_d = 1，μ_d=Σ_{o,a} y
    Aeq = np.zeros((1, ny + 1)); beq = np.array([1.0])
    for di in range(len(DES)):
        b0, b1 = blocks[di]
        Aeq[0, b0:b1] = 1
    bounds = [(0, None)] * ny + [(None, None)]
    res = linprog(cobj, A_ub=Aub, b_ub=bub, A_eq=Aeq, b_eq=beq,
                  bounds=bounds, method="highs")
    t = res.x[t_var] / C
    # 提取 μ 与 q
    plan = []
    for di, d in enumerate(DES):
        b0, b1 = blocks[di]
        y = res.x[b0:b1].reshape(-1, 4)
        mu = y.sum()
        no = design_outcomes(d)
        if mu > 1e-8:
            q = y / mu
        else:
            q = np.zeros((no, 4))
        plan.append({"design": list(d), "mu": float(mu),
                     "q": q.tolist()})
    return {"kappa": kappa, "h": h, "n_worlds": nw,
            "lp_sup_c": float(t), "psi": 2*h-1 + h*h*(1-2*h)/3 + 2/81,
            "psi_minus_lp": float(2*h-1 + h*h*(1-2*h)/3 + 2/81 - t),
            "plan": plan, "status": res.message}


if __name__ == "__main__":
    out = {}
    for k in [1.67, 1.68, 1.70, 1.75]:
        r = solve(k)
        out[str(k)] = r
        print(f"κ={k} h={r['h']:.4f} worlds={r['n_worlds']} ψ={r['psi']:.6f} "
              f"LP mixed sup={r['lp_sup_c']:.6f} ψ−LP={r['psi_minus_lp']:.6f}")
        for p in r["plan"]:
            if p["mu"] > 1e-6:
                print("    μ=", round(p["mu"], 3), p["design"],
                      "q=", np.round(p["q"], 3).tolist())
    json.dump({k: {kk: vv for kk, vv in v.items() if kk != "plan"}
               for k, v in out.items()},
              open(os.path.join(HERE, "probe_mixed.json"), "w", encoding="utf-8"),
              indent=1, ensure_ascii=False)
    json.dump(out, open(os.path.join(HERE, "probe_mixed_plan.json"), "w", encoding="utf-8"),
              indent=1, ensure_ascii=False)
