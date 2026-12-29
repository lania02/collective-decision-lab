# -*- coding: utf-8 -*-
"""[仅数值，非证书] 静态 960 策略在 D(1+h) 上的域 sup 探测，定位 h_psi。

对每个有理 h：
  网格取 D(1+h) 候选点；逐策略算域 sup；min_sup 与 ψ(h) 比较。
输出 probe_sup.json。
"""
import os, sys, itertools, json
import numpy as np
from fractions import Fraction as F

C = 0.2
HERE = os.path.dirname(os.path.abspath(__file__))
R5PE = os.path.normpath(os.path.join(HERE, "..", "..", "round5", "platform_end"))
sys.path.insert(0, R5PE)

DESIGNS = [(0, 0), (1, 1), (2, 2), (0, 1), (0, 2), (1, 2)]


def psi(h):
    return 2 * h - 1 + h * h * (1 - 2 * h) / 3 + 2 / 81


def accs(R):
    r1, r2, r3 = R[:, 0], R[:, 1], R[:, 2]
    maj = 1 - C * (r1 + r2 + r3)
    a1 = 1 - C + C * (r1 - r2 - r3)
    a2 = 1 - C + C * (r2 - r1 - r3)
    a3 = 1 - C + C * (r3 - r1 - r2)
    return np.stack([maj, a1, a2, a3], axis=1)


def regret_mat(R):
    """悔损矩阵（F 单位 = acc/c）。"""
    A = accs(R)
    best = A.max(axis=1, keepdims=True)
    return (best - A) / C


def design_probs(d, R):
    k, l = d
    rk, rl = R[:, k], R[:, l]
    if k == l:
        return np.stack([(1 - rk) ** 2, 2 * rk * (1 - rk), rk ** 2], axis=1)
    return np.stack([(1 - rk) * (1 - rl), (1 - rk) * rl,
                      rk * (1 - rl), rk * rl], axis=1)


def feasible(R, h):
    d = np.stack([1 - R[:, 0] + R[:, 1] + R[:, 2],
                  1 - R[:, 1] + R[:, 0] + R[:, 2],
                  1 - R[:, 2] + R[:, 0] + R[:, 1]], axis=1)
    return d.max(axis=1) <= 1 + h + 1e-12


def grid_points(h, N=60):
    g = np.linspace(0, 1, N + 1)
    R = np.stack(np.meshgrid(g, g, g, indexing="ij"), axis=-1).reshape(-1, 3)
    return R[feasible(R, h)]


def strategy_sup(R, Reg, d, rule):
    P = design_probs(d, R)
    # 悔损 = Σ_o p_o * Reg[:, rule[o]]
    tot = np.zeros(len(R))
    for o, a in enumerate(rule):
        tot += P[:, o] * Reg[:, a]
    return tot.max()


def main():
    hs = [0.61, 0.635, 0.65, 0.66, 0.665, 0.67, 0.68, 0.70, 0.75, 0.80, 1.0]
    out = []
    for h in hs:
        R = grid_points(h, N=50)
        Reg = regret_mat(R)
        best = (1e9, None, None)
        per = []
        for d in DESIGNS:
            n_out = 3 if d[0] == d[1] else 4
            for rule in itertools.product(range(4), repeat=n_out):
                v = strategy_sup(R, Reg, d, rule)
                per.append((v, d, rule))
                if v < best[0]:
                    best = (v, d, rule)
        per.sort(key=lambda z: z[0])
        row = {"h": h, "psi": psi(h), "n_points": len(R),
               "min_sup": best[0], "gap_psi_minus": psi(h) - best[0],
               "best_design": list(best[1]), "best_rule": list(best[2]),
               "top5": [{"sup": v, "design": list(d), "rule": list(r)}
                        for v, d, r in per[:5]]}
        # ψ 代表策略自检：(i,i) 规则 00→MAJ,01→MAJ,11→J_i
        psi_rep = [(i, (i, i), (0, 0, i + 1)) for i in range(3)]
        rep_vals = []
        for i, d, rule in psi_rep:
            rep_vals.append(strategy_sup(R, Reg, d, rule))
        row["psi_rep_sup"] = max(rep_vals)
        row["psi_rep_minus_psi"] = row["psi_rep_sup"] - psi(h)
        out.append(row)
        print(f"h={h:.4f} psi={psi(h):.6f} min_sup={best[0]:.6f} "
              f"psi-min={psi(h)-best[0]:+.6f} psi_rep={row['psi_rep_sup']:.6f} "
              f"best={best[1]}{list(best[2])} nP={len(R)}",
              flush=True)
    json.dump(out, open(os.path.join(HERE, "probe_sup.json"), "w"), indent=1)


if __name__ == "__main__":
    main()
