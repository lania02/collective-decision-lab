# -*- coding: utf-8 -*-
"""方向 06 round5：顺序侧 gap>0 严格证书复算（Fraction 精确）。

口径（MODEL.md，不得改定义）：
  c=1/5；世界 r=(r1,r2,r3)∈[0,1]^3；d_0=r1+r2+r3，d_i=1−r_i+r_j+r_l；
  动作 {MAJ,J1,J2,J3}（0..3）；acc_MAJ=1−c·d_0，acc_i=1−c·d_i；
  悔损 R(r,a)=max_b acc_b−acc_a；D(κ)={r: max_i d_i≤κ}，h=κ−1。

流程（每个目标 κ）：
  1. 静态侧精确下界 L_s：轨道先验 λ_h = 3 个排列世界 (h,1/3,1/3) 各权 1/3，
     lower_bound_exact 枚举 6 设计 × 确定性规则（Fraction 精确）。
     另算顺序侧反向归纳下界 L_q（诊断：若 L_q=L_s 则该先验不分离）。
  2. 顺序侧有理策略：LP 最优对称行为计划（root 均匀 1/3；x1=1 复审同类，x2=1→J_{c1}；
     x1=0 第二类均匀 1/3，恒 MAJ）。按行为计划逐 chamber 构造精确三次多项式 E_{am}(r)
     （exact_static 线性/乘加工具）。
  3. Bernstein 自适应剖分（Fraction 系数包络）+ D(κ) 盒可行剪枝，求严格上界 U_q。
  4. 判据：PASS 当且仅当 B&B 闭合且 U_q/c < L_s/c（严格 Fraction 不等式）。

只写本目录产物；不改动已跟踪文件；不做 git 操作。
用法：
  python cert_gap.py                 # 复算全部四个目标 κ
  python cert_gap.py 13/8 81/50      # 只复算指定点
"""
import os, sys, json, heapq, time
from fractions import Fraction as F

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(
    os.path.abspath(__file__)))))
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, ROOT)
sys.path.insert(0, os.path.join(ROOT, "seq"))
sys.path.insert(0, os.path.join(ROOT, "static"))
import exact_static as es  # noqa: E402
import certify_static as cstat  # noqa: E402
import certify_seq as cseq  # noqa: E402
import seq_ub as ub  # noqa: E402

C = F(1, 5)
MAX_BOXES = 200_000       # 分离先验（Lq<Ls）全量 B&B 上限
SHORT_BOXES = 10_000      # 不分离先验（Lq=Ls）的短剖分上界，仅作上界参考

XVAR = [es.lin([0, 1, 0, 0]), es.lin([0, 0, 1, 0]), es.lin([0, 0, 0, 1])]
ONE = es.lin([1, 0, 0, 0])


def _one_m(i):
    return es.padd(ONE, es.pscale(XVAR[i], -1))


# ---------------------------------------------------------------------------
# 有理行为计划（LP 最优对称策略，等价 ψ）
# ---------------------------------------------------------------------------
def psi_plan():
    """LP 最优对称行为计划（Fraction）。

    root 均匀 1/3；x1=1 复审同类，x2=1→J_{c1}；x1=0 第二类均匀 1/3，叶节点恒 MAJ。
    零流量叶节点（x1=1 且 c2≠c1）动作分布置 MAJ，不影响期望。
    """
    root = [F(1, 3)] * 3
    node, leaf = {}, {}
    for c1 in range(3):
        node[f"{c1},1"] = [F(0)] * 3
        node[f"{c1},1"][c1] = F(1)
        node[f"{c1},0"] = [F(1, 3)] * 3
        for x1 in (0, 1):
            for c2 in range(3):
                for x2 in (0, 1):
                    rho = [F(0)] * 4
                    if x1 == 1 and x2 == 1:
                        rho[1 + c1] = F(1)
                    else:
                        rho[0] = F(1)
                    leaf[f"{c1},{x1},{c2},{x2}"] = rho
    return dict(root=root, node=node, leaf=leaf)


def plan_poly(plan, am):
    """chamber=argmax 动作 am 下的期望悔损多项式（Fraction dict）。"""
    R = [es.padd(es.ACC[am], es.pscale(es.ACC[a], -1)) for a in range(4)]
    total = {}
    for c1 in range(3):
        pi = plan['root'][c1]
        xi = XVAR[c1]
        for x1 in (0, 1):
            p1 = xi if x1 == 1 else _one_m(c1)
            q = plan['node'][f"{c1},{x1}"]
            for c2 in range(3):
                qc = q[c2]
                if qc == 0:
                    continue
                xj = XVAR[c2]
                for x2 in (0, 1):
                    p2 = xj if x2 == 1 else _one_m(c2)
                    rho = plan['leaf'][f"{c1},{x1},{c2},{x2}"]
                    act = {}
                    for a in range(4):
                        act = es.padd(act, es.pscale(R[a], rho[a]))
                    leaf = es.pmul(p1, es.pmul(p2, act))
                    total = es.padd(total, es.pscale(leaf, pi * qc))
    return total


# ---------------------------------------------------------------------------
# D(κ) 盒可行剪枝 + Bernstein B&B
# ---------------------------------------------------------------------------
def feasible_box(a, b, h):
    """盒与 D(κ) 相交：存在 i 使 min_box(r_j+r_l−r_i) ≤ h 才保留。"""
    for i in range(3):
        j, l = [k for k in range(3) if k != i]
        if a[j] + a[l] - b[i] > h + F(1, 10**12):
            return False
    return True


def bound_box(Ts, a, b):
    return max(ub.bern_on_box(T, a, b) for T in Ts)


def bnb(Ts, h, target, max_boxes=MAX_BOXES):
    root = ((F(0), F(0), F(0)), (F(1), F(1), F(1)))
    ub0 = bound_box(Ts, *root)
    pq = [(-ub0, 0, 0, root[0], root[1])]
    cnt = 1
    worst = ub0  # 已处理盒上界的最大值（非闭合时不构成全局严格上界）
    closed = True
    while pq:
        neg, depth, _, a, b = heapq.heappop(pq)
        u = -neg
        if not feasible_box(a, b, h):
            continue
        w = [b[i] - a[i] for i in range(3)]
        ax = max(range(3), key=lambda i: w[i])
        mid = (a[ax] + b[ax]) / 2
        for lo, hi in ((a[ax], mid), (mid, b[ax])):
            aa = list(a); bb = list(b)
            aa[ax] = lo; bb[ax] = hi
            aa, bb = tuple(aa), tuple(bb)
            if not feasible_box(aa, bb, h):
                continue
            u2 = bound_box(Ts, aa, bb)
            worst = max(worst, u2)
            cnt += 1
            if u2 > target:
                heapq.heappush(pq, (-u2, depth + 1, cnt, aa, bb))
            if cnt > max_boxes:
                closed = False
                break
        if cnt > max_boxes:
            break
    return closed, cnt, worst


def orbit_lower(kappa):
    h = F(kappa) - 1
    worlds = [[h, F(1, 3), F(1, 3)], [F(1, 3), h, F(1, 3)],
              [F(1, 3), F(1, 3), h]]
    w = [F(1, 3)] * 3
    Ls, info = cstat.lower_bound_exact(worlds, w)
    Lq, _, _ = cseq.backward_induction(worlds, w)
    return worlds, w, Ls, Lq, info


def certify_one(name, kappa, plan):
    t0 = time.time()
    h = F(kappa) - 1
    worlds, w, Ls, Lq, info = orbit_lower(kappa)
    separates = Lq < Ls
    polys = [plan_poly(plan, am) for am in range(4)]
    Ts = [ub.to_tensor(p) for p in polys]
    cap = MAX_BOXES if separates else SHORT_BOXES
    closed, boxes, Uq = bnb(Ts, h, Ls, max_boxes=cap)
    margin = Ls - Uq
    gap_lower = margin / C
    passed = bool(closed and Uq < Ls)
    # 轨道世界上策略的精确期望悔损（acc 单位）：取实际 argmax 所在 chamber。
    orb_E = []
    for r in worlds:
        acc = [es.peval(es.ACC[a], r) for a in range(4)]
        am = max(range(4), key=lambda a: acc[a])
        orb_E.append(es.peval(polys[am], r))
    rec = dict(
        kappa=name, kappa_float=float(kappa), h=str(h),
        prior_worlds=[[str(x) for x in r] for r in worlds],
        prior_weights=[str(x) for x in w],
        Ls_acc=str(Ls), Ls_c=float(Ls / C),
        Lq_acc=str(Lq), Lq_c=float(Lq / C),
        orbit_separates=bool(Lq < Ls),
        platform_ref_c=float(2 * h - 1),
        policy="LP 对称计划: root 1/3; x1=1 复审同类, x2=1->J_c1; x1=0 第二类均匀 1/3, 恒 MAJ",
        bnb_closed=bool(closed), boxes=boxes,
        Uq_acc=str(Uq), Uq_c=float(Uq / C),
        margin_acc=str(margin), margin_c=float(margin / C),
        gap_lower_c=(float(gap_lower) if passed else None),
        certified_gap_c=(float(gap_lower) if passed else None),
        orbit_policy_acc=[str(x) for x in orb_E],
        PASS=passed,
        reason=("strict gap certified: U_q/c < L_s/c" if passed else
                ("轨道先验不分离：反向归纳 L_q=L_s（Fraction 精确），任何顺序策略在轨道世界上的"
                 "期望悔损 ≥ L_q=L_s，故 U_q/c ≥ L_s/c，严格 gap 不成立；短剖分仅作上界参考"
                 if not separates else
                 ("B&B 未在盒子上限内闭合" if not closed else
                  "U_q/c 未严格小于 L_s/c"))),
        dt=time.time() - t0,
    )
    return rec


def main():
    kspecs = [("13/8", F(13, 8)), ("81/50", F(81, 50)),
              ("323/200", F(323, 200)), ("161/100", F(161, 100))]
    only = sys.argv[1:]
    plan = psi_plan()
    report = []
    for name, k in kspecs:
        if only and name not in only:
            continue
        print(f"==== κ={name} ({float(k)})", flush=True)
        rec = certify_one(name, k, plan)
        report.append(rec)
        print(f"  Ls/c={rec['Ls_c']:.6f} Lq/c={rec['Lq_c']:.6f} "
              f"Uq/c={rec['Uq_c']:.6f} boxes={rec['boxes']} closed={rec['bnb_closed']} "
              f"PASS={rec['PASS']} ({rec['dt']:.1f}s)", flush=True)
    json.dump(report, open(os.path.join(HERE, "gap_cert_r5.json"), "w"),
              indent=1, default=str)
    n_pass = sum(r['PASS'] for r in report)
    print(f"\nPASS {n_pass}/{len(report)}", flush=True)


if __name__ == "__main__":
    main()
