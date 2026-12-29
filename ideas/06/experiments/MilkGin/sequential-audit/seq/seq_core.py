# -*- coding: utf-8 -*-
"""方向 06 顺序审计：模型口径与精确（Fraction）反向归纳核心。

口径严格按 MODEL.md：
  c = 1/5，动作 {MAJ, J1, J2, J3}，可行域 D = {r in [0,1]^3 : acc_i >= 3/5}。
  acc_MAJ = 1 - c*sum r；acc_i = 1 - c + c*(r_i - r_j - r_l)。

解析化简（可独立核验）：
  acc_i - acc_j = 2c(r_i - r_j)；acc_i - acc_MAJ = c(2r_i - 1)。
  存在 r_i > 1/2 时最优为 r 最大的评委；全部 < 1/2 时 MAJ 可能最优。
  悔损直接按 best - acc_a 计算。

本模块只做数学与精确算术；LP/网格仅在 explore 脚本里出现。
"""
from fractions import Fraction
from itertools import product

C = Fraction(1, 5)
FLOOR = Fraction(3, 5)
ACTIONS = ['MAJ', 'J1', 'J2', 'J3']
MAJ, J1, J2, J3 = 0, 1, 2, 3


def accs(r):
    """返回 4 个动作的准确率，r 可为 float 或 Fraction。"""
    r1, r2, r3 = r
    c = C if isinstance(r1, Fraction) else float(C)
    maj = 1 - c * (r1 + r2 + r3)
    a1 = 1 - c + c * (r1 - r2 - r3)
    a2 = 1 - c + c * (r2 - r1 - r3)
    a3 = 1 - c + c * (r3 - r1 - r2)
    return [maj, a1, a2, a3]


def feasible(r, tol=1e-12):
    """可行域判定（float 探测用）。"""
    a1 = 1 - C + C * (r[0] - r[1] - r[2])
    a2 = 1 - C + C * (r[1] - r[0] - r[2])
    a3 = 1 - C + C * (r[2] - r[0] - r[1])
    return all(x >= float(FLOOR) - tol for x in (a1, a2, a3)) and all(0 <= x <= 1 for x in r)


def regret_vec(r):
    """悔损向量 [reg_MAJ, reg_J1, reg_J2, reg_J3] = best - acc_a。r 可为 Fraction。"""
    a = accs(r)
    best = max(a)
    return [best - x for x in a]


# ---------------------------------------------------------------------------
# 精确反向归纳：给定有限世界与权重，求 min_{顺序策略} E_lambda[悔损]。
# 决策树：root 选 c1；观测 x1；选 c2；观测 x2；选动作。
# 固定 lambda 下随机化不改善最小值，各节点取确定性最优决策即可。
# ---------------------------------------------------------------------------

def backward_induction(worlds, weights):
    """worlds: list of Fraction 三元组；weights: list of Fraction，和为 1。

    返回 dict:
      L: Fraction，min_strat E_lambda regret；
      root_best: int，最优首审类；
      node_best: {(c1,x1): c2}；
      leaf_best: {(c1,x1,c2,x2): action}；
      leaf_val / node_val / root_val: 各层值（Fraction）。
    """
    W = len(worlds)
    assert len(weights) == W
    Z = sum(weights)
    assert Z > 0
    weights = [w / Z for w in weights]

    # 叶子：(c1,x1,c2,x2) -> (min 期望悔损, 最优动作, 后验权重)
    leaf_val = {}
    leaf_best = {}
    leaf_post = {}
    for c1 in range(3):
        for x1 in (0, 1):
            # 后验 ∝ lambda * P(x1|w,c1)
            post1 = []
            for w, r in enumerate(worlds):
                q1 = r[c1] if x1 == 1 else 1 - r[c1]
                post1.append(weights[w] * q1)
            for c2 in range(3):
                for x2 in (0, 1):
                    post = []
                    for w, r in enumerate(worlds):
                        q2 = r[c2] if x2 == 1 else 1 - r[c2]
                        post.append(post1[w] * q2)
                    Z = sum(post)
                    if Z == 0:
                        post_norm = [Fraction(0)] * W
                    else:
                        post_norm = [p / Z for p in post]
                    reg = [regret_vec(r) for r in worlds]
                    # 各动作后验期望悔损
                    exp_reg = []
                    for a in range(4):
                        exp_reg.append(sum(post_norm[w] * reg[w][a] for w in range(W)))
                    best_a = min(range(4), key=lambda a: exp_reg[a])
                    key = (c1, x1, c2, x2)
                    leaf_val[key] = exp_reg[best_a]
                    leaf_best[key] = best_a
                    leaf_post[key] = post_norm

    # 节点：(c1,x1) -> 选 c2 的最小期望
    node_val = {}
    node_best = {}
    for c1 in range(3):
        for x1 in (0, 1):
            post1 = []
            for w, r in enumerate(worlds):
                q1 = r[c1] if x1 == 1 else 1 - r[c1]
                post1.append(weights[w] * q1)
            Z1 = sum(post1)
            p1 = [p / Z1 if Z1 > 0 else Fraction(0) for p in post1]
            best_c2, best_val = None, None
            for c2 in range(3):
                val = Fraction(0)
                for w, r in enumerate(worlds):
                    for x2 in (0, 1):
                        q2 = r[c2] if x2 == 1 else 1 - r[c2]
                        val += p1[w] * q2 * leaf_val[(c1, x1, c2, x2)]
                if best_val is None or val < best_val:
                    best_val, best_c2 = val, c2
            node_val[(c1, x1)] = best_val
            node_best[(c1, x1)] = best_c2

    # 根
    root_val = {}
    for c1 in range(3):
        val = Fraction(0)
        for w, r in enumerate(worlds):
            for x1 in (0, 1):
                q1 = r[c1] if x1 == 1 else 1 - r[c1]
                val += weights[w] * q1 * node_val[(c1, x1)]
        root_val[c1] = val
    root_best = min(range(3), key=lambda c: root_val[c])
    L = root_val[root_best]
    return dict(L=L, root_best=root_best, node_best=node_best,
                leaf_best=leaf_best, leaf_val=leaf_val, node_val=node_val,
                root_val=root_val)


def float_induction(worlds, weights):
    """float 版反向归纳（探测用，非证书）。返回 (L, policy)。"""
    W = len(worlds)
    leaf_val, leaf_best = {}, {}
    for c1 in range(3):
        for x1 in (0, 1):
            post1 = [weights[w] * (worlds[w][c1] if x1 == 1 else 1 - worlds[w][c1])
                     for w in range(W)]
            for c2 in range(3):
                for x2 in (0, 1):
                    post = [post1[w] * (worlds[w][c2] if x2 == 1 else 1 - worlds[w][c2])
                            for w in range(W)]
                    Z = sum(post)
                    pn = [p / Z if Z > 0 else 0.0 for p in post]
                    reg = [regret_vec(r) for r in worlds]
                    exp_reg = [sum(pn[w] * reg[w][a] for w in range(W)) for a in range(4)]
                    best_a = min(range(4), key=lambda a: exp_reg[a])
                    leaf_val[(c1, x1, c2, x2)] = exp_reg[best_a]
                    leaf_best[(c1, x1, c2, x2)] = best_a
    node_val, node_best = {}, {}
    for c1 in range(3):
        for x1 in (0, 1):
            post1 = [weights[w] * (worlds[w][c1] if x1 == 1 else 1 - worlds[w][c1])
                     for w in range(W)]
            Z1 = sum(post1)
            p1 = [p / Z1 if Z1 > 0 else 0.0 for p in post1]
            best_c2, best_val = None, None
            for c2 in range(3):
                val = 0.0
                for w in range(W):
                    for x2 in (0, 1):
                        q2 = worlds[w][c2] if x2 == 1 else 1 - worlds[w][c2]
                        val += p1[w] * q2 * leaf_val[(c1, x1, c2, x2)]
                if best_val is None or val < best_val:
                    best_val, best_c2 = val, c2
            node_val[(c1, x1)] = best_val
            node_best[(c1, x1)] = best_c2
    root_val = {}
    for c1 in range(3):
        val = 0.0
        for w in range(W):
            for x1 in (0, 1):
                q1 = worlds[w][c1] if x1 == 1 else 1 - worlds[w][c1]
                val += weights[w] * q1 * node_val[(c1, x1)]
        root_val[c1] = val
    root_best = min(range(3), key=lambda c: root_val[c])
    return root_val[root_best], dict(root_best=root_best, node_best=node_best, leaf_best=leaf_best)
