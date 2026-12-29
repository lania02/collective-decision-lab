# -*- coding: utf-8 -*-
"""任务 2(c)：贴近 h_q 的严格 gap 证书尝试（Fraction 精确 Bernstein B&B）。

口径同 R5 cert_gap2：D(κ)={r: r_j+r_l−r_i≤h}，h=κ−1；F 单位=悔损/c。
判据（PASS）：B&B 闭合且 U_q < L_s（严格 Fraction 不等式），即顺序显式有理策略的
全局上确界小于静态轨道先验下界 ⟹ gap=V_static−V_seq>0。

参数化对称行为计划：
  root=1/3；x1=1 复审同类 c2=c1，x2=1→J_{c1}；
  x1=0：c2=c1 权重 a，另两类各 (1−a)/2；
  leaf x1=0,c2≠c1,x2=1：MAJ q + J_{c2} (1−q)；其余叶子 MAJ。

复算：& $py cert_close.py        产物 cert_close.json
"""
import os, sys, json, time, heapq
from fractions import Fraction as F

HERE = os.path.dirname(os.path.abspath(__file__))
CLOSE = os.path.dirname(os.path.dirname(HERE))
R5 = os.path.join(CLOSE, 'round5')
EXP = os.path.dirname(CLOSE)
for p in (os.path.join(R5, 'seq_gap'), R5, EXP, os.path.join(EXP, 'seq'),
          os.path.join(EXP, 'static')):
    sys.path.insert(0, p)

import certify_static as cstat  # noqa: E402
import certify_seq as cseq  # noqa: E402
import cert_gap as cg  # noqa: E402
import cert_gap2 as cg2  # noqa: E402

CF = F(1, 5)


def psi(h):
    return 2 * h - 1 + h * h * (1 - 2 * h) / 3 + F(2, 81)


def make_plan(a, q):
    a, q = F(a), F(q)
    root = [F(1, 3)] * 3
    node, leaf = {}, {}
    for c1 in range(3):
        node[f"{c1},1"] = [F(0)] * 3
        node[f"{c1},1"][c1] = F(1)
        node[f"{c1},0"] = [a if c2 == c1 else (1 - a) / 2 for c2 in range(3)]
        for x1 in (0, 1):
            for c2 in range(3):
                for x2 in (0, 1):
                    rho = [F(0)] * 4
                    if x1 == 1 and x2 == 1:
                        rho[1 + c1] = F(1)
                    elif x1 == 0 and c2 != c1 and x2 == 1:
                        rho[0] = q
                        rho[1 + c2] = 1 - q
                    else:
                        rho[0] = F(1)
                    leaf[f"{c1},{x1},{c2},{x2}"] = rho
    return dict(root=root, node=node, leaf=leaf)


def orbit_lower(h):
    worlds = [[h, F(1, 3), F(1, 3)], [F(1, 3), h, F(1, 3)],
              [F(1, 3), F(1, 3), h]]
    w = [F(1, 3)] * 3
    Ls, info = cstat.lower_bound_exact(worlds, w)
    Lq, _, _ = cseq.backward_induction(worlds, w)
    return worlds, w, Ls, Lq


def certify(name, kappa, a, q, max_boxes=200_000):
    t0 = time.time()
    h = F(kappa) - 1
    worlds, w, Ls, Lq = orbit_lower(h)
    plan = make_plan(a, q)
    polys = [cg.plan_poly(plan, am) for am in range(4)]
    Ts = [cg.ub.to_tensor(p) for p in polys]
    closed, boxes, Uq = cg2.bnb2(Ts, h, Ls, max_boxes=max_boxes)
    margin = Ls - Uq
    passed = bool(closed and Uq < Ls)
    # 轨道世界上策略精确期望（取实际 argmax 分区）
    orb_E = []
    import exact_static as es
    for r in worlds:
        acc = [es.peval(es.ACC[a], r) for a in range(4)]
        am = max(range(4), key=lambda z: acc[z])
        orb_E.append(str(es.peval(polys[am], r)))
    rec = dict(
        target=name, kappa=float(kappa), h=str(h),
        params=dict(a=str(a), q=str(q)),
        Ls_acc=str(Ls), Ls_c=float(Ls / CF),
        Lq_acc=str(Lq), Lq_c=float(Lq / CF),
        Ls_eq_Cpsi=bool(Ls == CF * psi(h)),
        separates=bool(Lq < Ls),
        bnb_closed=bool(closed), boxes=boxes,
        Uq_acc=str(Uq), Uq_c=float(Uq / CF),
        margin_acc=str(margin), margin_c=float(margin / CF),
        PASS=passed, orbit_E=orb_E, dt=time.time() - t0)
    return rec


def main():
    # (标签, κ, a, q)；a=节点 x1=0 同类权重，q=叶节点 MAJ 权重。
    # 默认仅跑已证 PASS 的 1.636（贴近 h_q 的新证书）；其余为可选复算，耗时约 20 min/点。
    specs = [
        ("1.636 LP 计划", "409/250", F(0), F(24, 25)),
        # 可选（未在本轮跑通，留作复算入口）：
        # ("1.6375 LP 计划", "131/80", F(0), F(847, 1000)),
        # ("1.64 R5 参考计划", "41/25", F(97, 333), F(87, 250)),
    ]
    only = sys.argv[1:]
    report = []
    for name, k, a, q in specs:
        if only and name not in only:
            continue
        print(f"==== {name} κ={k}", flush=True)
        rec = certify(name, F(k), a, q)
        report.append(rec)
        print(f"  Ls/c={rec['Ls_c']:.6f} Lq/c={rec['Lq_c']:.6f} "
              f"Uq/c={rec['Uq_c']:.6f} margin/c={rec['margin_c']:.3e} "
              f"closed={rec['bnb_closed']} boxes={rec['boxes']} "
              f"PASS={rec['PASS']} ({rec['dt']:.1f}s)", flush=True)
    json.dump(report, open(os.path.join(HERE, 'cert_close.json'), 'w'),
              indent=1, default=str)
    n = sum(r['PASS'] for r in report)
    print(f"\nPASS {n}/{len(report)}")
    if n == 0:
        sys.exit(1)


if __name__ == "__main__":
    main()
