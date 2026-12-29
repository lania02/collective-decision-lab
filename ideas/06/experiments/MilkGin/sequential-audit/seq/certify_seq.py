# -*- coding: utf-8 -*-
"""
certify_seq.py — 顺序两次审计极小极大值 V_seq 证书的独立核验脚本。

只用 Python 标准库 + fractions.Fraction 精确算术；不调用 scipy/linprog/浮点求解器。
证书口径严格按 MODEL.md：c=1/5，floor=3/5，动作 {MAJ,J1,J2,J3}，
可行域 D={r∈[0,1]^3: acc_i≥3/5}。

用法：
  python certify_seq.py                # 核验同目录 cert_seq.json
  python certify_seq.py path/to.json   # 核验指定证书
"""
import json, os, sys, time
from fractions import Fraction as F

C = F(1, 5)
FLOOR = F(3, 5)
ACT = ['MAJ', 'J1', 'J2', 'J3']
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.dirname(HERE))
import seq_poly as sp
import seq_ub as ub


def P(x):
    return x if isinstance(x, F) else F(str(x))


# ---------------------------------------------------------------------------
# 下界：有限有理世界 + 有理权重，精确反向归纳求 min_{顺序策略} E_λ[悔损]。
# 决策树：root 选 c1；观测 x1；选 c2；观测 x2；选动作。固定 λ 下随机化不改善
# 最小值，各节点取确定性最优决策即可。
# ---------------------------------------------------------------------------

def accs(r):
    r1, r2, r3 = r
    return [1 - C*(r1+r2+r3),
            1 - C + C*(r1-r2-r3),
            1 - C + C*(r2-r1-r3),
            1 - C + C*(r3-r1-r2)]


def regret_vec(r):
    a = accs(r)
    best = max(a)
    return [best - v for v in a]


def backward_induction(worlds, weights):
    W = len(worlds)
    assert len(weights) == W
    Zw = sum(weights)
    assert Zw > 0
    weights = [w / Zw for w in weights]
    reg = [regret_vec(r) for r in worlds]
    leaf_val, leaf_best = {}, {}
    for c1 in range(3):
        for x1 in (0, 1):
            post1 = [weights[w] * (worlds[w][c1] if x1 == 1 else 1-worlds[w][c1])
                     for w in range(W)]
            for c2 in range(3):
                for x2 in (0, 1):
                    post = [post1[w] * (worlds[w][c2] if x2 == 1 else 1-worlds[w][c2])
                            for w in range(W)]
                    Z = sum(post)
                    pn = [p / Z if Z > 0 else F(0) for p in post]
                    exp = [sum(pn[w]*reg[w][a] for w in range(W)) for a in range(4)]
                    ba = min(range(4), key=lambda a: exp[a])
                    leaf_val[(c1, x1, c2, x2)] = exp[ba]
                    leaf_best[(c1, x1, c2, x2)] = ba
    node_val, node_best = {}, {}
    for c1 in range(3):
        for x1 in (0, 1):
            post1 = [weights[w] * (worlds[w][c1] if x1 == 1 else 1-worlds[w][c1])
                     for w in range(W)]
            Z1 = sum(post1)
            p1 = [p/Z1 if Z1 > 0 else F(0) for p in post1]
            best_c2, best_val = None, None
            for c2 in range(3):
                val = F(0)
                for w in range(W):
                    for x2 in (0, 1):
                        q2 = worlds[w][c2] if x2 == 1 else 1-worlds[w][c2]
                        val += p1[w]*q2*leaf_val[(c1, x1, c2, x2)]
                if best_val is None or val < best_val:
                    best_val, best_c2 = val, c2
            node_val[(c1, x1)] = best_val
            node_best[(c1, x1)] = best_c2
    root_val = {}
    for c1 in range(3):
        val = F(0)
        for w in range(W):
            for x1 in (0, 1):
                q1 = worlds[w][c1] if x1 == 1 else 1-worlds[w][c1]
                val += weights[w]*q1*node_val[(c1, x1)]
        root_val[c1] = val
    L = min(root_val.values())
    return L, node_best, leaf_best


def verify_lower(lower):
    worlds = [[P(x) for x in w] for w in lower["worlds"]]
    weights = [P(x) for x in lower["weights"]]
    assert len(worlds) == len(weights) and len(weights) > 0
    assert all(w >= 0 for w in weights) and sum(weights) == 1, "权重必须非负且和为 1"
    for w in worlds:
        assert all(F(0) <= x <= 1 for x in w), "r 必须在 [0,1]"
        for i in range(3):
            j, l = [k for k in range(3) if k != i]
            acc = 1 - C + C*(w[i]-w[j]-w[l])
            assert acc >= FLOOR, f"世界不在 D 内: {w}"
    L, _, _ = backward_induction(worlds, weights)
    claimed = P(lower["value"])
    assert L == claimed, f"下界不匹配: 计算 {L} != 证书 {claimed}"
    assert L > 0, "下界应为正"
    return L


# ---------------------------------------------------------------------------
# 上界：对称顺序策略 + 三次多项式 Bernstein 系数 B&B（Fraction 精确）。
# 策略（相对类标签 i=首审类，j/l=另两类）：
#   根 1/3；x1=1 -> c2=i：x2=1 J_i；x2=0  m MAJ+(1-m)/2 J_j+(1-m)/2 J_l
#   x1=0 -> c2 in {j,l} 1/2：x2=1 J_c2；x2=0  n MAJ+(1-n) J_第三类
# E(r) 按 argmax 分区写 4 个三次多项式；盒内上界取 Bernstein 系数最大值，
# 自适应剖分 + 可行性剪枝（floor: r_i-r_j-r_l >= -1）。
# ---------------------------------------------------------------------------

def verify_upper(upper, cube=False):
    strat = upper["strategy"]
    m = P(strat["l2_maj_weight"])
    n = P(strat["l4_maj_weight"])
    assert 0 <= m <= 1 and 0 <= n <= 1
    U_target = P(upper["value"])
    polys = [sp.E_poly(a, m, n) for a in range(4)]
    Ts = [ub.to_tensor(p) for p in polys]
    if cube:
        # 整立方体上界：关闭可行域剪枝，在 [0,1]^3 上剖分
        ub.feasible_box = lambda a, b: True
    t0 = time.time()
    ok, cnt, dep, leaf_worst = ub.certify(Ts, U_target, max_boxes=200000)
    dt = time.time() - t0
    assert ok, "Bernstein B&B 未在盒子上限内闭合"
    assert leaf_worst <= U_target, f"叶子最大包裹 {leaf_worst} > 证书上界 {U_target}"
    return leaf_worst, cnt, dep, dt


def main():
    path = sys.argv[1] if len(sys.argv) > 1 else os.path.join(HERE, "cert_seq.json")
    with open(path, encoding="utf-8") as f:
        cert = json.load(f)
    t0 = time.time()
    L = verify_lower(cert["lower"])
    U, n, dep, dt = verify_upper(cert["upper"])
    print(f"[PASS] 下界 L = {L} = {float(L):.8f}")
    print(f"[PASS] 上界 U = {U} = {float(U):.8f}")
    print(f"       Bernstein B&B 盒子数={n} 深度={dep} 用时={dt:.1f}s")
    print(f"       间隙 U-L = {float(U-L):.8f} ({float(U-L)*100:.4f} 个百分点)")
    assert L < U, "需要 L < U"
    if "upper_cube" in cert:
        Uc, nc, depc, dtc = verify_upper(cert["upper_cube"], cube=True)
        print(f"[PASS] 整立方体上界 U_cube = {Uc} = {float(Uc):.8f}")
        print(f"       Bernstein B&B 盒子数={nc} 深度={depc} 用时={dtc:.1f}s")
        print(f"       间隙 U_cube-L = {float(Uc-L):.8f}")
        assert L < Uc, "需要 L < U_cube"
    print(f"ALL PASS in {time.time()-t0:.1f}s")


if __name__ == "__main__":
    main()
