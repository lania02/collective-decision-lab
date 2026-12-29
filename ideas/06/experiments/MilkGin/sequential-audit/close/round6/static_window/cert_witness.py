# -*- coding: utf-8 -*-
"""方向 06 round6：静态混合计划在 D(κ) 上的严格上界证书（Fraction Bernstein B&B）。

目标：在某个有理 κ>5/3 找到显式静态（混合）计划 σ，使 sup_{D(κ)} R_σ < c·ψ(h)，
用 Fraction 系数 Bernstein 自适应剖分出严格上界 U（acc 单位），判据 U/c < ψ(h)。

复用 R5 cert_gap.py 的 B&B 框架与 exact_static 的对称族多项式 E_poly(am, u, v)：
  10→J_i；01→J_j；11→u·J_i+(1-u)·J_j；00→v·MAJ+(1-v)·J_k；设计对均匀 1/3。

口径（MODEL.md，不改定义）：c=1/5；d_i=1−r_i+r_j+r_l；D(κ)={max_i d_i≤κ}，h=κ−1。
只写本目录产物；不改跟踪文件；不做 git 操作。

用法：
  python cert_witness.py          # 复算内置证书点（κ=9/5，优先；2=10/5 备份）
  python cert_witness.py 9/5      # 只复算指定有理 κ
"""
import os, sys, json, heapq, time
from fractions import Fraction as F

HERE = os.path.dirname(os.path.abspath(__file__))
EXP = os.path.normpath(os.path.join(HERE, "..", "..", ".."))
sys.path.insert(0, EXP)
sys.path.insert(0, os.path.join(EXP, "seq"))
sys.path.insert(0, os.path.join(EXP, "static"))

import exact_static as es  # noqa: E402
import seq_ub as ub  # noqa: E402
import common as C  # noqa: E402

C5 = F(1, 5)
MAX_BOXES = 200_000

# 候选计划参数（来自 witness_cutplane.py 切平面 LP，F 单位）：
# κ=9/5 (h=4/5)：u=1/2，v=MAJ 权重≈0.5921，1-v=J_k 权重≈0.4079
# κ=2  (h=1)  ：u=1/2，v≈0.5220
CANDS = {
    "9/5": dict(kappa=F(9, 5), u=F(1, 2), v=F(592, 1000),
                note="11→0.5 J_i+0.5 J_j；00→0.592 MAJ+0.408 J_k"),
    "10/5": dict(kappa=F(10, 5), u=F(1, 2), v=F(522, 1000),
                 note="11→0.5 J_i+0.5 J_j；00→0.522 MAJ+0.478 J_k"),
}


def feasible_box(a, b, h):
    """盒与 D(κ) 相交：存在 i 使 min_box(r_j+r_l−r_i) ≤ h。"""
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
    worst = ub0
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


def certify(kappa, u, v, note=""):
    h = kappa - 1
    psi = C.psi_val(h)                    # F 单位
    target = C5 * psi                     # acc 单位上界
    polys = [es.E_poly(am, u, v) for am in range(4)]
    Ts = [ub.to_tensor(p) for p in polys]
    closed, boxes, U = bnb(Ts, h, target)
    U_c = U / C5
    margin = psi - U_c                    # F 单位
    passed = bool(closed and U_c < psi)
    return dict(
        kappa=str(kappa), kappa_float=float(kappa), h=str(h),
        u=str(u), v=str(v), note=note,
        psi_c=str(psi), psi_c_float=float(psi),
        U_acc=str(U), U_c=str(U_c), U_c_float=float(U_c),
        margin_c=str(margin), margin_c_float=float(margin),
        bnb_closed=bool(closed), boxes=boxes, PASS=passed,
    )


def main():
    only = sys.argv[1:]
    report = []
    for name, spec in CANDS.items():
        if only and name not in only:
            continue
        t0 = time.time()
        rec = certify(spec["kappa"], spec["u"], spec["v"], spec["note"])
        rec["dt"] = round(time.time() - t0, 2)
        report.append(rec)
        print(f"κ={rec['kappa']} h={rec['h']} ψ/c={rec['psi_c_float']:.6f} "
              f"U/c={rec['U_c_float']:.6f} margin/c={rec['margin_c_float']:.6f} "
              f"closed={rec['bnb_closed']} boxes={rec['boxes']} PASS={rec['PASS']} "
              f"({rec['dt']}s)", flush=True)
    out = os.path.join(HERE, "cert_witness.json")
    json.dump(report, open(out, "w", encoding="utf-8"),
              indent=1, ensure_ascii=False, default=str)
    n_pass = sum(r["PASS"] for r in report)
    print(f"\nPASS {n_pass}/{len(report)}；产物 {out}", flush=True)


if __name__ == "__main__":
    main()
