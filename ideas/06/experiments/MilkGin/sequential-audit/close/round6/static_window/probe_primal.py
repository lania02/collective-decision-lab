# -*- coding: utf-8 -*-
"""数值探针：稠密可行世界网格上，纯静态策略的域 sup 候选（F 单位）。

注意：网格 max 是真 sup 的下界近似（网格只覆盖部分世界）；
min_σ grid_max 是 F_s 的下界近似，不是上界。仅用于挑候选策略，不作证书。
"""
import os, sys, json, itertools
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
EXP = os.path.normpath(os.path.join(HERE, "..", "..", ".."))
sys.path.insert(0, EXP)
sys.path.insert(0, os.path.join(EXP, "static"))
sys.path.insert(0, os.path.join(EXP, "close", "round5"))

import static_best_prior as sbp  # noqa: E402

C = 0.2
DES = sbp.DES


def dense_worlds(k, N=48):
    sys.path.insert(0, os.path.join(EXP, "close", "round5"))
    from static_prior_boundary2 import worlds
    return worlds(k, N=N)


def psi(h):
    return 2 * h - 1 + h * h * (1 - 2 * h) / 3 + 2 / 81


def scan(kappa, N=48, top=8):
    h = kappa - 1
    W = dense_worlds(kappa, N)
    E, names = sbp.Emat(W)  # acc 单位，行=策略 列=世界
    Emax = E.max(axis=1) / C  # F 单位
    order = np.argsort(Emax)
    out = []
    for idx in order[:top]:
        d, rule = names[idx]
        out.append({"sup_grid_c": float(Emax[idx]), "design": list(d), "rule": list(rule),
                    "worst_world": [float(x) for x in W[np.argmax(E[idx])]]})
    return {"kappa": kappa, "h": h, "n_worlds": len(W), "psi": psi(h),
            "min_grid_sup_c": float(Emax[order[0]]),
            "psi_minus_min": psi(h) - float(Emax[order[0]]),
            "candidates": out}


if __name__ == "__main__":
    res = {}
    for k in [1.67, 1.68, 1.70]:
        r = scan(k)
        res[str(k)] = r
        print(f"κ={k} h={r['h']:.4f} worlds={r['n_worlds']} ψ={r['psi']:.6f} "
              f"min_grid_sup={r['min_grid_sup_c']:.6f} ψ−min={r['psi_minus_min']:.6f}")
        for c in r["candidates"][:3]:
            print("    ", c["design"], c["rule"], f"{c['sup_grid_c']:.6f}",
                  "w=", [round(x, 3) for x in c["worst_world"]])
    json.dump(res, open(os.path.join(HERE, "probe_primal.json"), "w", encoding="utf-8"),
              indent=1, ensure_ascii=False)
