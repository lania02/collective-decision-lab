# -*- coding: utf-8 -*-
"""
certify_static.py — 方向 06「静态两次审计」极小极大值 V_static 的独立精确证书复算。

口径严格按 MODEL.md：
  c = 1/5，floor = 3/5，动作 {MAJ, J1, J2, J3}（索引 0,1,2,3）。
  acc_MAJ = 1 - c*(r1+r2+r3)
  acc_i   = 1 - c + c*(r_i - r_j - r_l)
  可行域 D = { r in [0,1]^3 : acc_i(r) >= 3/5  for i=1,2,3 }
  悔损 R(r,a) = max_b acc_b(r) - acc_a(r)。

静态策略：开始前在 6 个类对 {11,22,33,12,13,23} 上取分布 μ；两次审计各抽一样本，
看到结果后按条件动作分布 q 选动作。

本脚本只依赖 Python 标准库（fractions/itertools/json/sys/os/argparse/heapq/math）；
不导入仓库任何 probe 脚本，不调用 scipy/linprog。所有证书核验均用 Fraction 精确算术。

下界核验（有限世界贝叶斯下界）：
  L = min_{策略} E_λ[悔损]；固定先验 λ 下设计混合与条件动作随机化都不改善最小值，
  枚举 6 个类对 × 全部确定性规则即得精确 L。由 minimax 不等式 V_static >= L。

上界核验（张量 Bernstein 系数自适应剖分）：
  对 4 个候选 argmax 分区各构造三次多项式 f_am(r)（退化为该分区内的期望悔损）；
  点态 max_am f_am(r) = E(r)（非最优分区的候选悔损 ≤ 真实悔损）。盒内多项式经仿射
  映射到 [0,1]^3 后转 Bernstein 基，系数最大值即为盒上界（Bézier 包络性质）。
  可行性剪枝：盒与 D 完全不交（max(r_i-r_j-r_l) < -1）则剔除。
"""
import os, sys, json, itertools, argparse, heapq
from math import comb
from fractions import Fraction as F

C = F(1, 5)
FLOOR = F(3, 5)
MAJ, J1, J2, J3 = 0, 1, 2, 3
ACTIONS = ["MAJ", "J1", "J2", "J3"]

HERE = os.path.dirname(os.path.abspath(__file__))


# ---------------------------------------------------------------------------
# 精确模型（下界枚举用）
# ---------------------------------------------------------------------------
def accs(r):
    r1, r2, r3 = r
    maj = 1 - C * (r1 + r2 + r3)
    a1 = 1 - C + C * (r1 - r2 - r3)
    a2 = 1 - C + C * (r2 - r1 - r3)
    a3 = 1 - C + C * (r3 - r1 - r2)
    return [maj, a1, a2, a3]


def regret_vec(r):
    a = accs(r)
    best = max(a)
    return [best - x for x in a]


def feasible_world(r):
    if any(x < 0 or x > 1 for x in r):
        return False
    return min(accs(r)[1:]) >= FLOOR


def out_probs(r, d):
    k, l = d
    if k == l:
        ri = r[k]
        return [(1 - ri) ** 2, 2 * ri * (1 - ri), ri ** 2]
    ri, rj = r[k], r[l]
    return [(1 - ri) * (1 - rj), (1 - ri) * rj, ri * (1 - rj), ri * rj]


# ---------------------------------------------------------------------------
# 下界核验
# ---------------------------------------------------------------------------
def designs_all():
    return [(0, 0), (1, 1), (2, 2), (0, 1), (0, 2), (1, 2)]


def lower_bound_exact(worlds, weights):
    """枚举设计 × 确定性规则，返回 (L, 最优设计, 最优规则)。"""
    regs = [regret_vec(r) for r in worlds]
    best = None
    best_info = None
    for d in designs_all():
        n_out = 3 if d[0] == d[1] else 4
        Ps = [out_probs(r, d) for r in worlds]
        for rule in itertools.product(range(4), repeat=n_out):
            ev = F(0)
            for w, r in enumerate(worlds):
                e = sum(Ps[w][o] * regs[w][rule[o]] for o in range(n_out))
                ev += weights[w] * e
            if best is None or ev < best:
                best = ev
                best_info = (d, rule)
    return best, best_info


def verify_lower(lower):
    worlds = [[F(x) for x in w] for w in lower["worlds"]]
    weights = [F(x) for x in lower["weights"]]
    assert len(worlds) == len(weights) and len(weights) > 0
    assert all(w >= 0 for w in weights), "权重非负"
    assert sum(weights) == 1, "权重和为 1"
    for r in worlds:
        assert feasible_world(r), f"世界不可行: {r}"
    L, info = lower_bound_exact(worlds, weights)
    claimed = F(lower["value"])
    assert L == claimed, f"下界不匹配: 复算 {L} != 证书 {claimed}"
    assert L > 0, "下界应为正"
    return L, info


# ---------------------------------------------------------------------------
# 多项式（单项式字典）：构造各分区期望悔损三次多项式
# ---------------------------------------------------------------------------
def _lin(coeffs):
    d = {}
    for key, c in zip([(0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1)], coeffs):
        if c:
            d[key] = F(c)
    return d


def _padd(a, b):
    r = dict(a)
    for k, v in b.items():
        r[k] = r.get(k, F(0)) + v
        if r[k] == 0:
            del r[k]
    return r


def _pscale(a, s):
    s = F(s)
    if s == 0:
        return {}
    return {k: v * s for k, v in a.items()}


def _pmul(a, b):
    r = {}
    for k1, v1 in a.items():
        for k2, v2 in b.items():
            k = (k1[0] + k2[0], k1[1] + k2[1], k1[2] + k2[2])
            r[k] = r.get(k, F(0)) + v1 * v2
    return {k: v for k, v in r.items() if v != 0}


def _peval(a, r):
    s = F(0)
    for (i, j, k), v in a.items():
        s += v * r[0] ** i * r[1] ** j * r[2] ** k
    return s


def _acc_lin(a):
    if a == 0:
        return _lin([1, -C, -C, -C])
    idx = [i for i in range(3) if i != a - 1]
    out = [1 - C, F(0), F(0), F(0)]
    out[1 + (a - 1)] += C
    for jj in idx:
        out[1 + jj] -= C
    return _lin(out)


_ACC = [_acc_lin(a) for a in range(4)]


def _e_poly(argmax, u, v):
    """E(r) 多项式（候选 argmax 分区）。u=11 分支 J_i 权重，v=00 分支 MAJ 权重。"""
    R = [_padd(_ACC[argmax], _pscale(_ACC[a], -1)) for a in range(4)]
    u, v = F(u), F(v)
    total = {}
    pairs = [(0, 1, 2), (0, 2, 1), (1, 2, 0)]  # (i,j,k)
    for (i, j, k) in pairs:
        xi = _lin([0, 1, 0, 0]) if i == 0 else (_lin([0, 0, 1, 0]) if i == 1 else _lin([0, 0, 0, 1]))
        xj = _lin([0, 1, 0, 0]) if j == 0 else (_lin([0, 0, 1, 0]) if j == 1 else _lin([0, 0, 0, 1]))
        one_m_xi = _padd(_lin([1, 0, 0, 0]), _pscale(xi, -1))
        one_m_xj = _padd(_lin([1, 0, 0, 0]), _pscale(xj, -1))
        p00 = _pmul(one_m_xi, one_m_xj)
        p01 = _pmul(one_m_xi, xj)
        p10 = _pmul(xi, one_m_xj)
        p11 = _pmul(xi, xj)
        act00 = _padd(_pscale(R[0], v), _pscale(R[1 + k], 1 - v))
        act11 = _padd(_pscale(R[1 + i], u), _pscale(R[1 + j], 1 - u))
        term = _padd(_padd(_pmul(p00, act00), _pmul(p01, R[1 + j])),
                     _padd(_pmul(p10, R[1 + i]), _pmul(p11, act11)))
        total = _padd(total, term)
    return _pscale(total, F(1, 3))


# ---------------------------------------------------------------------------
# 张量 Bernstein 自适应剖分
# ---------------------------------------------------------------------------
_BINOM = [[comb(n, k) for k in range(n + 1)] for n in range(3)]


def _to_tensor(poly):
    """单项式字典 -> 3x3x3 张量（每轴次数 ≤2）。"""
    T = [[[F(0)] * 3 for _ in range(3)] for _ in range(3)]
    for (i, j, k), v in poly.items():
        assert i <= 2 and j <= 2 and k <= 2, "单轴次数超过 2"
        T[i][j][k] += v
    return T


def _bern_on_box(T, a, b):
    """盒 [a,b] 上多项式张量的 Bernstein 系数最大值（Fraction 精确上界）。"""
    wa = [b[0] - a[0], b[1] - a[1], b[2] - a[2]]
    D = [[[F(0)] * 3 for _ in range(3)] for _ in range(3)]
    for i in range(3):
        for j in range(3):
            for k in range(3):
                v = T[i][j][k]
                if v == 0:
                    continue
                for p in range(i + 1):
                    cp = _BINOM[i][p] * (a[0] ** (i - p)) * (wa[0] ** p)
                    for q in range(j + 1):
                        cq = _BINOM[j][q] * (a[1] ** (j - q)) * (wa[1] ** q)
                        for rr in range(k + 1):
                            cr = _BINOM[k][rr] * (a[2] ** (k - rr)) * (wa[2] ** rr)
                            D[p][q][rr] += v * cp * cq * cr

    def trans1(v0, v1, v2):
        return v0, v0 + v1 / 2, v0 + v1 + v2

    B1 = [[[F(0)] * 3 for _ in range(3)] for _ in range(3)]
    for q in range(3):
        for r in range(3):
            x0, x1, x2 = trans1(D[0][q][r], D[1][q][r], D[2][q][r])
            B1[0][q][r], B1[1][q][r], B1[2][q][r] = x0, x1, x2
    B2 = [[[F(0)] * 3 for _ in range(3)] for _ in range(3)]
    for p in range(3):
        for r in range(3):
            x0, x1, x2 = trans1(B1[p][0][r], B1[p][1][r], B1[p][2][r])
            B2[p][0][r], B2[p][1][r], B2[p][2][r] = x0, x1, x2
    B3 = [[[F(0)] * 3 for _ in range(3)] for _ in range(3)]
    for p in range(3):
        for q in range(3):
            x0, x1, x2 = trans1(B2[p][q][0], B2[p][q][1], B2[p][q][2])
            B3[p][q][0], B3[p][q][1], B3[p][q][2] = x0, x1, x2
    return max(B3[p][q][r] for p in range(3) for q in range(3) for r in range(3))


def _bound_box(Ts, a, b):
    return max(_bern_on_box(T, a, b) for T in Ts)


def _feasible_box(a, b):
    """盒与 D 相交；完全不交（max r_i-r_j-r_l < -1）则剔除。"""
    for i in range(3):
        others = [x for x in range(3) if x != i]
        mx = b[i] - a[others[0]] - a[others[1]]
        if mx < -1:
            return False
    return True


def _bern_certify(Ts, target, max_boxes=200_000, maxdepth=40):
    """最大堆自适应剖分；返回 (ok, 盒子数, 深度, 最紧有效上界)。"""
    root = ((F(0), F(0), F(0)), (F(1), F(1), F(1)))
    ub0 = _bound_box(Ts, *root)
    pq = [(-ub0, 0, 0, root[0], root[1])]
    cnt = 1
    worst = ub0
    while pq:
        negub, depth, _, a, b = heapq.heappop(pq)
        ub = -negub
        if ub <= target:
            worst = min(worst, ub) if worst <= ub else worst
            return True, cnt, depth, ub
        if not _feasible_box(a, b):
            continue
        w = [b[i] - a[i] for i in range(3)]
        ax = max(range(3), key=lambda i: w[i])
        mid = (a[ax] + b[ax]) / 2
        for lo, hi in ((a[ax], mid), (mid, b[ax])):
            aa = list(a); bb = list(b)
            aa[ax] = lo; bb[ax] = hi
            aa, bb = tuple(aa), tuple(bb)
            if not _feasible_box(aa, bb):
                continue
            u = _bound_box(Ts, aa, bb)
            cnt += 1
            heapq.heappush(pq, (-u, depth + 1, cnt, aa, bb))
            if cnt > max_boxes:
                return False, cnt, depth, ub
    return True, cnt, 0, None


def verify_upper(upper):
    target = F(upper["value"])
    q = F(upper["q_00"])
    u = F(upper.get("u_11", "1/2"))
    assert 0 <= q <= 1 and 0 <= u <= 1
    polys = [_e_poly(am, u, q) for am in range(4)]
    Ts = [_to_tensor(p) for p in polys]
    max_boxes = int(upper.get("box_cap", 200_000))
    ok, n_box, depth, ub = _bern_certify(Ts, target, max_boxes=max_boxes)
    assert ok, f"Bernstein B&B 未在盒子上限内闭合（盒子 {n_box}）"
    assert ub is not None and ub <= target, f"上界不成立: {ub} > {target}"
    return target, ub, n_box, depth


# ---------------------------------------------------------------------------
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("cert", nargs="?", default=os.path.join(HERE, "cert_static.json"))
    ap.add_argument("--quiet", action="store_true")
    args = ap.parse_args()

    cert = json.load(open(args.cert, encoding="utf-8"))
    meta = cert.get("meta", {})

    L, linfo = verify_lower(cert["lower"])
    U, ub, n_box, depth = verify_upper(cert["upper"])

    if not args.quiet:
        print(f"模型口径: c={C} floor={FLOOR} 动作={ACTIONS}")
        print(f"下界 L = {L} = {float(L):.8f}")
        print(f"  最优设计 {linfo[0]} 规则 {linfo[1]}")
        print(f"上界 U = {U} = {float(U):.8f}  (Bernstein 最紧上界 {float(ub):.8f})")
        print(f"  Bernstein B&B 盒子数 {n_box} 深度 {depth}")
        print(f"夹逼区间: [{float(L):.8f}, {float(U):.8f}]  宽度 {float(U-L):.2e}")
        if "reference_interval" in meta:
            print(f"合作者参考区间: {meta['reference_interval']}")
    assert L < U, "需要 L < U"
    print("ALL PASS: static certificate verified.", flush=True)


if __name__ == "__main__":
    main()
