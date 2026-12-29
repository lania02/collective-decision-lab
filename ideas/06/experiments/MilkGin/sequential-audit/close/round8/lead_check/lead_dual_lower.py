# -*- coding: utf-8 -*-
"""R8 lead_check：静态 ψ 交叉点下界侧的严格化（对偶先验有理化 + 960 纯策略精确核验）。

目标：F_s(κ) ≥ L > c·ψ(h) 从而 κ_hi(真实交叉点) > κ。
做法：在 D(κ) 上取有理网格世界 W，解静态零和 λ 域 LP（max t s.t. Σ_w λ_w E_s(w) ≥ t ∀ s∈960 纯策略），
取 LP 对偶（先验 λ）的支撑，把权重有理化，再用 Fraction 精确枚举 960 纯策略得 L，与 ψ(h) 精确比较。
"""
import os, sys, itertools, json
from fractions import Fraction as F
import numpy as np
from scipy.optimize import linprog

EXP = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..", ".."))
# EXP = ...\sequential-audit
sys.path.insert(0, os.path.join(EXP, "static"))


def psi_frac(h):
    return 2 * h - 1 + h * h * (1 - 2 * h) / 3 + F(2, 81)


def worlds_grid(kappa, den):
    """r_i = k/den 的有理网格，D(κ)={max d_i ≤ κ}, κ=1+h。"""
    pts = []
    for a in range(den + 1):
        for b in range(den + 1):
            for c in range(den + 1):
                r1, r2, r3 = a, b, c
                # d_i ≤ κ·den  (d0 = (r1+r2+r3)/den, d1 = 1-(r1-r2-r3)/den, ...)
                if r1 + r2 + r3 <= kappa * den and den - r1 + r2 + r3 <= kappa * den \
                        and den - r2 + r1 + r3 <= kappa * den and den - r3 + r1 + r2 <= kappa * den:
                    pts.append((a, b, c))
    return pts


def build_matrix(W, den):
    """W: 整数三元组列表；返回 E (n_strat x n_world) 浮点，及策略表。"""
    n = len(W)
    P = np.array(W, dtype=float) / den
    d = np.stack([P[:, 0] + P[:, 1] + P[:, 2],
                  1 - P[:, 0] + P[:, 1] + P[:, 2],
                  1 - P[:, 1] + P[:, 0] + P[:, 2],
                  1 - P[:, 2] + P[:, 0] + P[:, 1]], axis=1)
    R = d - d.min(axis=1, keepdims=True)   # F 单位
    designs = [(0, 0), (1, 1), (2, 2), (0, 1), (0, 2), (1, 2)]
    rows = []
    meta = []
    for dg in designs:
        k, l = dg
        if k == l:
            ri = P[:, k]
            Pr = np.stack([(1 - ri) ** 2, 2 * ri * (1 - ri), ri ** 2], axis=1)
        else:
            ri, rj = P[:, k], P[:, l]
            Pr = np.stack([(1 - ri) * (1 - rj), (1 - ri) * rj, ri * (1 - rj), ri * rj], axis=1)
        n_out = Pr.shape[1]
        for rule in itertools.product(range(4), repeat=n_out):
            e = np.zeros(n)
            for o in range(n_out):
                e += Pr[:, o] * R[:, rule[o]]
            rows.append(e)
            meta.append((dg, rule))
    return np.array(rows), meta


def lsolve(kappa, den=20, verbose=True):
    W = worlds_grid(kappa, den)
    nw = len(W)
    M, meta = build_matrix(W, den)
    ns = M.shape[0]
    if verbose:
        print(f"kappa={float(kappa)} den={den} worlds={nw} strategies={ns}")
    # maximize t:  min -t ;  M λ - t ≥ 0 → -M λ + t ≤ 0
    cobj = np.zeros(nw + 1); cobj[-1] = -1.0
    A_ub = np.hstack([-M, np.ones((ns, 1))])
    b_ub = np.zeros(ns)
    A_eq = np.zeros((1, nw + 1)); A_eq[0, :nw] = 1.0
    b_eq = np.array([1.0])
    bounds = [(0, None)] * nw + [(None, None)]
    res = linprog(cobj, A_ub=A_ub, b_ub=b_ub, A_eq=A_eq, b_eq=b_eq, bounds=bounds, method="highs")
    lam = res.x[:nw]; t = res.x[-1]
    # dual check: primal value
    if verbose:
        print("  LP status", res.status, "t=", t)
    return W, lam, t


def rationalize(W, lam, den_world, denom_scale):
    """把支撑点权重量化为有理数（共同分母 denom_scale）。"""
    idx = [i for i in range(len(lam)) if lam[i] > 1e-12]
    ws = []
    tot = 0
    for i in idx:
        num = int(round(lam[i] * denom_scale))
        if num > 0:
            ws.append((W[i], num)); tot += num
    out = []
    for r, num in ws:
        out.append(([F(r[0], den_world), F(r[1], den_world), F(r[2], den_world)], F(num, tot)))
    return out


def exact_min(support):
    """Fraction 精确：min over 960 纯静态策略 E_λ（acc 单位）。"""
    worlds = [r for r, _ in support]
    wts = [w for _, w in support]
    regs = []
    for r in worlds:
        r1, r2, r3 = r
        # acc 单位（c=1/5）
        acc = [1 - (r1 + r2 + r3) / 5, 1 - F(1, 5) + (r1 - r2 - r3) / 5,
               1 - F(1, 5) + (r2 - r1 - r3) / 5, 1 - F(1, 5) + (r3 - r1 - r2) / 5]
        mx = max(acc)
        regs.append([mx - a for a in acc])
    designs = [(0, 0), (1, 1), (2, 2), (0, 1), (0, 2), (1, 2)]
    best = None; best_s = None
    for dg in designs:
        k, l = dg
        n_out = 3 if k == l else 4
        for rule in itertools.product(range(4), repeat=n_out):
            ev = F(0)
            for w, r in enumerate(worlds):
                ri = r[k]
                if k == l:
                    pr = [(1 - ri) ** 2, 2 * ri * (1 - ri), ri ** 2]
                else:
                    rj = r[l]
                    pr = [(1 - ri) * (1 - rj), (1 - ri) * rj, ri * (1 - rj), ri * rj]
                ev += wts[w] * sum(pr[o] * regs[w][rule[o]] for o in range(n_out))
            if best is None or ev < best:
                best = ev; best_s = (dg, rule)
    return best, best_s


if __name__ == "__main__":
    for kap in [F(1675, 1000), F(1677, 1000), F(1678, 1000), F(1679, 1000)]:
        W, lam, t = lsolve(kap, den=20)
        h = kap - 1
        ps = float(psi_frac(h))
        print(f"  LP t={t:.6f} psi={ps:.6f} margin={t-ps:+.2e}  n_support={int((lam>1e-12).sum())}")
        if t > ps:
            sup = rationalize(W, lam, 20, 10**6)
            L_acc, s = exact_min(sup)
            L_F = L_acc * 5
            print(f"  rationalized support n={len(sup)}, exact L_F={float(L_F):.7f} vs psi={ps:.7f} "
                  f"margin={float(L_F - psi_frac(h)):+.2e}  worst {s}")
            json.dump(dict(kappa=str(kap), psi=str(psi_frac(h)), L_F=str(L_F),
                           margin=str(L_F - psi_frac(h)),
                           support=[[[str(x) for x in r], str(w)] for r, w in sup]),
                      open(os.path.join(os.path.dirname(__file__), f"dual_lower_{kap}.json"), "w"),
                      ensure_ascii=False, indent=1)