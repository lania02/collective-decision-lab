# -*- coding: utf-8 -*-
"""R6：顺序侧 κ* 上界证书（加厚 margin + 压低上界），Fraction 精确 Bernstein B&B。

口径（MODEL.md，不得改定义）：c=1/5；D(κ)={r: max_i d_i≤κ}；h=κ−1；F 单位=acc/c。

流程（每个 κ）：
  1. 切平面 LP（165 变量行为策略，probe_gap.solve_lp）→ S3 对称化 → extract_plan；
     概率以分母 D=1000 受控有理化（Fraction.limit_denominator），重归一化。
  2. 静态精确下界 L_s：轨道先验 {(h,1/3,1/3) 三排列，权 1/3}，
     certify_static.lower_bound_exact 精确枚举（1.64 处 F_s=cψ(h) 已由 R5 证）。
  3. 按行为计划逐 chamber 构造精确多项式；Fraction Bernstein 自适应剖分（D(κ) 可行剪枝），
     内部目标 = L_s − C·dg（强制细分到该目标），得严格上界 U_q。
  4. PASS 当且仅当 B&B 闭合且 U_q < L_s（严格 Fraction）。

只写本目录产物；不改跟踪文件；不做 git 操作。
用法：python cert_gap3.py [41/25] [819/500] ...
"""
import os, sys, json, heapq, time
from fractions import Fraction as F

HERE = os.path.dirname(os.path.abspath(__file__))
CLOSE = os.path.dirname(os.path.dirname(HERE))
R5 = os.path.join(CLOSE, 'round5')
EXP = os.path.dirname(CLOSE)
for p in (os.path.join(R5, 'seq_gap'), R5, EXP, os.path.join(EXP, 'seq'),
          os.path.join(EXP, 'static')):
    sys.path.insert(0, p)
import exact_static as es  # noqa
import certify_static as cstat  # noqa
import certify_seq as cseq  # noqa
import cert_gap as cg  # noqa
import probe_gap as pg  # noqa

C = F(1, 5)
MAX_BOXES = 80_000
DEN = 1000


# ---------------------------------------------------------------------------
# 有理计划
# ---------------------------------------------------------------------------
def rationalize(plan, D=DEN):
    def rd(x):
        return F(x).limit_denominator(D)
    root = [rd(x) for x in plan['root']]
    s = sum(root); root = [x / s for x in root]
    node, leaf = {}, {}
    for k, v in plan['node'].items():
        vv = [rd(x) for x in v]; s = sum(vv)
        node[k] = [x / s if s > 0 else F(0) for x in vv]
    for k, v in plan['leaf'].items():
        vv = [rd(x) for x in v]; s = sum(vv)
        leaf[k] = [x / s if s > 0 else F(0) for x in vv]
    return dict(root=root, node=node, leaf=leaf)


def plan_float(p):
    return dict(root=[float(x) for x in p['root']],
                node={k: [float(x) for x in v] for k, v in p['node'].items()},
                leaf={k: [float(x) for x in v] for k, v in p['leaf'].items()})


# ---------------------------------------------------------------------------
# B&B（强制细分到内部目标 target；leaf_worst 只记最终叶子盒上界）
# ---------------------------------------------------------------------------
def bnb(Ts, h, target, max_boxes=MAX_BOXES):
    root = ((F(0), F(0), F(0)), (F(1), F(1), F(1)))
    ub0 = max(cg.ub.bern_on_box(T, *root) for T in Ts)
    pq = [(-ub0, 0, 0, root[0], root[1])]
    cnt = 1
    leaf = None
    closed = True
    while pq:
        neg, _, _, a, b = heapq.heappop(pq)
        u = -neg
        if not cg.feasible_box(a, b, h):
            continue
        if u <= target:
            leaf = u if leaf is None else max(leaf, u)
            continue
        w = [b[i] - a[i] for i in range(3)]
        ax = max(range(3), key=lambda i: w[i])
        mid = (a[ax] + b[ax]) / 2
        for lo, hi in ((a[ax], mid), (mid, b[ax])):
            aa = list(a); bb = list(b); aa[ax] = lo; bb[ax] = hi
            aa, bb = tuple(aa), tuple(bb)
            if not cg.feasible_box(aa, bb, h):
                continue
            u2 = max(cg.ub.bern_on_box(T, aa, bb) for T in Ts)
            cnt += 1
            if u2 <= target:
                leaf = u2 if leaf is None else max(leaf, u2)
            else:
                heapq.heappush(pq, (-u2, 0, cnt, aa, bb))
            if cnt > max_boxes:
                closed = False
                break
        if cnt > max_boxes:
            break
    Uq = leaf if leaf is not None else ub0
    return closed, cnt, Uq


def orbit_lower(kappa):
    h = F(kappa) - 1
    worlds = [[h, F(1, 3), F(1, 3)], [F(1, 3), h, F(1, 3)],
              [F(1, 3), F(1, 3), h]]
    w = [F(1, 3)] * 3
    Ls, _ = cstat.lower_bound_exact(worlds, w)
    Lq, _, _ = cseq.backward_induction(worlds, w)
    return worlds, w, Ls, Lq


def psi(h):
    return 2 * h - 1 + h * h * (1 - 2 * h) / 3 + F(2, 81)


def certify_one(name, kappa, dg_goal):
    t0 = time.time()
    h = F(kappa) - 1
    worlds, w, Ls, Lq = orbit_lower(kappa)
    separates = Lq < Ls

    # LP 提取 + 有理化
    v, s, z, pt, nw = pg.solve_lp(float(kappa), iters=12)
    zs = pg.symmetrize(z)
    ps = pg.extract_plan(zs)
    plan = rationalize(ps)
    sup_sym, _ = pg.plan_sup(plan_float(plan), float(kappa))
    gap_num = float(psi(h) - sup_sym / C)

    polys = [cg.plan_poly(plan, am) for am in range(4)]
    Ts = [cg.ub.to_tensor(p) for p in polys]

    target = Ls - C * dg_goal
    closed, boxes, Uq = bnb(Ts, h, target)
    margin = Ls - Uq
    passed = bool(closed and Uq < Ls)

    plan_str = dict(
        root=[str(x) for x in plan['root']],
        node={k: [str(x) for x in v] for k, v in plan['node'].items()},
        leaf={k: [str(x) for x in v] for k, v in plan['leaf'].items()})
    rec = dict(
        kappa=name, kappa_float=float(kappa), h=str(h),
        Ls_acc=str(Ls), Ls_c=float(Ls / C),
        Lq_acc=str(Lq), Lq_c=float(Lq / C),
        orbit_separates=bool(separates),
        sup_sym_c=float(sup_sym / C),
        psi_c=float(psi(h)),
        gap_num_c=gap_num,
        dg_goal_c=float(dg_goal),
        bnb_closed=bool(closed), boxes=boxes,
        Uq_acc=str(Uq), Uq_c=float(Uq / C),
        margin_acc=str(margin), margin_c=float(margin / C),
        gap_lower_c=(float(margin / C) if passed else None),
        nW=nw,
        plan=plan_str,
        PASS=passed,
        reason=("strict gap certified: U_q/c < L_s/c" if passed else
                ("轨道先验不分离：L_q=L_s" if not separates else
                 ("B&B 未在盒数上限内闭合" if not closed else
                  "U_q/c 未严格小于 L_s/c"))),
        dt=time.time() - t0)
    return rec


def main():
    # (名称, 有理数 κ, 内部目标 margin 目标 /c)
    kspecs = [
        ("41/25", F(41, 25), F(1, 10_000)),     # 1.64  A1 加厚
        ("819/500", F(819, 500), F(4, 100_000)),  # 1.638
        ("1637/1000", F(1637, 1000), F(15, 1_000_000)),  # 1.637
        ("409/250", F(409, 250), F(1, 1_000_000)),   # 1.636
        ("3271/2000", F(3271, 2000), F(2, 10_000_000)),  # 1.6355
    ]
    only = sys.argv[1:]
    out_path = os.path.join(HERE, "gap_cert_r6.json")
    report = []
    done = {}
    if os.path.exists(out_path):
        try:
            old = json.load(open(out_path))
            for r in old:
                done[r["kappa"]] = r
        except Exception:
            pass
    for name, k, dg in kspecs:
        if only and name not in only:
            continue
        if name in done and done[name].get("PASS"):
            report.append(done[name])
            continue
        print(f"==== κ={name} ({float(k)})", flush=True)
        rec = certify_one(name, k, dg)
        report.append(rec)
        json.dump(report, open(out_path, "w"), indent=1, default=str)  # 逐点 checkpoint
        print(f"  Ls/c={rec['Ls_c']:.6f} sup_sym/c={rec['sup_sym_c']:.6f} "
              f"gap_num/c={rec['gap_num_c']:.2e} "
              f"Uq/c={rec['Uq_c']:.6f} margin/c={rec['margin_c']:.2e} "
              f"boxes={rec['boxes']} closed={rec['bnb_closed']} "
              f"PASS={rec['PASS']} ({rec['dt']:.1f}s)", flush=True)
    n_pass = sum(r['PASS'] for r in report)
    print(f"\nPASS {n_pass}/{len(report)}", flush=True)


if __name__ == "__main__":
    main()
