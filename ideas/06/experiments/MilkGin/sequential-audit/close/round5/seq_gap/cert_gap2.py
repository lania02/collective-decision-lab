# -*- coding: utf-8 -*-
"""T2：分离侧 gap>0 严格证书复算（Fraction 精确），κ=1.63 / 1.635 / 1.64。

口径（MODEL.md，不得改定义）：c=1/5；D(κ)={r: max_i d_i≤κ}，h=κ−1。
流程（每点）：
  1. 静态精确下界 L_s（轨道先验 λ_h，lower_bound_exact）；顺序反向归纳 L_q 诊断分离。
  2. 顺序有理策略：数值 LP（probe_gap2）提取并 S3 对称化、舍入到小分母有理数；
     计划参数固定如下（Fraction）。按行为计划逐 chamber 构造精确多项式 E_{am}(r)。
  3. Bernstein 自适应剖分（Fraction 包络）+ D(κ) 盒可行剪枝，求严格上界 U_q。
  4. PASS 当且仅当 B&B 闭合且 U_q/c < L_s/c（严格 Fraction 不等式）。

有理计划（κ=41/25，h=16/25；由切平面 LP 对称化后舍入，详见 probe_gap2.json）：
  root = (1/3,1/3,1/3)。
  node x1=1：复审同类 c2=c1。
  node x1=0：第二类 97/333 同类，118/333 其余两类。
  leaf x1=1,x2=1：J_{c1}；
  leaf x1=0,c2≠c1,x2=1：MAJ 87/250 + J_{c2} 163/250；其余叶子 MAJ。

只写本目录产物；不改跟踪文件；不做 git 操作。
用法：python cert_gap2.py [41/25]
"""
import os, sys, json, heapq, time
from fractions import Fraction as F

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(os.path.dirname(HERE)))
sys.path.insert(0, ROOT)
sys.path.insert(0, os.path.join(ROOT, "seq"))
sys.path.insert(0, os.path.join(ROOT, "static"))
import exact_static as es  # noqa: E402
import certify_static as cstat  # noqa: E402
import certify_seq as cseq  # noqa: E402
import cert_gap as cg  # noqa: E402  复用 plan_poly / feasible_box / bnb

C = F(1, 5)
MAX_BOXES = 200_000
SHORT_BOXES = 10_000


def bnb2(Ts, h, target, max_boxes=MAX_BOXES):
    """修正版 B&B：leaf_worst 只记最终叶子盒的 Bernstein 上界（不含根节点初值）。"""
    root = ((F(0), F(0), F(0)), (F(1), F(1), F(1)))
    ub0 = cg.bound_box(Ts, *root)
    pq = [(-ub0, 0, 0, root[0], root[1])]
    cnt = 1
    leaf_worst = None
    closed = True
    while pq:
        neg, depth, _, a, b = heapq.heappop(pq)
        u = -neg
        if not cg.feasible_box(a, b, h):
            continue
        if u <= target:
            leaf_worst = u if leaf_worst is None else max(leaf_worst, u)
            continue
        w = [b[i] - a[i] for i in range(3)]
        ax = max(range(3), key=lambda i: w[i])
        mid = (a[ax] + b[ax]) / 2
        for lo, hi in ((a[ax], mid), (mid, b[ax])):
            aa = list(a); bb = list(b)
            aa[ax] = lo; bb[ax] = hi
            aa, bb = tuple(aa), tuple(bb)
            if not cg.feasible_box(aa, bb, h):
                continue
            u2 = cg.bound_box(Ts, aa, bb)
            cnt += 1
            if u2 <= target:
                leaf_worst = u2 if leaf_worst is None else max(leaf_worst, u2)
            else:
                heapq.heappush(pq, (-u2, depth + 1, cnt, aa, bb))
            if cnt > max_boxes:
                closed = False
                break
        if cnt > max_boxes:
            break
    Uq = leaf_worst if leaf_worst is not None else ub0
    return closed, cnt, Uq

A, B, D = F(97, 333), F(118, 333), F(118, 333)   # node x1=0
P_MAJ, P_J = F(87, 250), F(163, 250)            # leaf 随机化


def t2_plan():
    root = [F(1, 3)] * 3
    node, leaf = {}, {}
    for c1 in range(3):
        node[f"{c1},1"] = [F(0)] * 3
        node[f"{c1},1"][c1] = F(1)
        node[f"{c1},0"] = [B if c2 != c1 else A for c2 in range(3)]
        for x1 in (0, 1):
            for c2 in range(3):
                for x2 in (0, 1):
                    rho = [F(0)] * 4
                    if x1 == 1 and x2 == 1:
                        rho[1 + c1] = F(1)
                    elif x1 == 0 and c2 != c1 and x2 == 1:
                        rho[0] = P_MAJ
                        rho[1 + c2] = P_J
                    else:
                        rho[0] = F(1)
                    leaf[f"{c1},{x1},{c2},{x2}"] = rho
    return dict(root=root, node=node, leaf=leaf)


def orbit_lower(kappa):
    h = F(kappa) - 1
    worlds = [[h, F(1, 3), F(1, 3)], [F(1, 3), h, F(1, 3)],
              [F(1, 3), F(1, 3), h]]
    w = [F(1, 3)] * 3
    Ls, info = cstat.lower_bound_exact(worlds, w)
    Lq, _, _ = cseq.backward_induction(worlds, w)
    return worlds, w, Ls, Lq


def certify_one(name, kappa, plan):
    t0 = time.time()
    h = F(kappa) - 1
    worlds, w, Ls, Lq = orbit_lower(kappa)
    separates = Lq < Ls
    polys = [cg.plan_poly(plan, am) for am in range(4)]
    Ts = [cg.ub.to_tensor(p) for p in polys]
    cap = MAX_BOXES if separates else SHORT_BOXES
    closed, boxes, Uq = bnb2(Ts, h, Ls, max_boxes=cap)
    margin = Ls - Uq
    passed = bool(closed and Uq < Ls)
    orb_E = []
    for r in worlds:
        acc = [es.peval(es.ACC[a], r) for a in range(4)]
        am = max(range(4), key=lambda a: acc[a])
        orb_E.append(es.peval(polys[am], r))
    rec = dict(
        kappa=name, kappa_float=float(kappa), h=str(h),
        prior_worlds=[[str(x) for x in r] for r in worlds],
        Ls_acc=str(Ls), Ls_c=float(Ls / C),
        Lq_acc=str(Lq), Lq_c=float(Lq / C),
        orbit_separates=bool(separates),
        platform_ref_c=float(2 * h - 1),
        policy="root 1/3; x1=1 复审同类; x1=0 第二类 97/333 同类/118/333 其余; "
               "leaf x1=1,x2=1->J_c1; leaf x1=0,c2!=c1,x2=1: MAJ 87/250+J_c2 163/250; 余 MAJ",
        bnb_closed=bool(closed), boxes=boxes,
        Uq_acc=str(Uq), Uq_c=float(Uq / C),
        margin_acc=str(margin), margin_c=float(margin / C),
        gap_lower_c=(float(margin / C) if passed else None),
        orbit_policy_acc=[str(x) for x in orb_E],
        PASS=passed,
        reason=("strict gap certified: U_q/c < L_s/c" if passed else
                ("轨道先验不分离：L_q=L_s（Fraction 精确），严格 gap 不成立" if not separates else
                 ("B&B 未在盒子上限内闭合" if not closed else
                  "U_q/c 未严格小于 L_s/c"))),
        dt=time.time() - t0,
    )
    return rec


def main():
    kspecs = [("163/100", F(163, 100)), ("327/200", F(327, 200)),
              ("41/25", F(41, 25))]
    only = sys.argv[1:]
    plan = t2_plan()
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
    json.dump(report, open(os.path.join(HERE, "gap_cert_r5b.json"), "w"),
              indent=1, default=str)
    n_pass = sum(r['PASS'] for r in report)
    print(f"\nPASS {n_pass}/{len(report)}", flush=True)


if __name__ == "__main__":
    main()
