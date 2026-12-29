# -*- coding: utf-8 -*-
"""[探针] B&B 上界随盒数的收敛曲线（Fraction Bernstein），记录 U/c 上限。

复现 cert_bnb 的分 chamber B&B，但在每 25 盒记录当前待处理盒中的最大上界，
用于判断 3D Bernstein 包络是否随剖分向真实 sup 收敛（不构成证书）。
"""
import os, sys, json, heapq
from fractions import Fraction as F
HERE = os.path.dirname(os.path.abspath(__file__))
EXP = os.path.normpath(os.path.join(HERE, "..", "..", ".."))
sys.path.insert(0, EXP); sys.path.insert(0, HERE); sys.path.insert(0, os.path.join(EXP, "seq"))
import polys, seq_ub as ub

C5 = F(1, 5)
HALF = F(1, 2)
plans = json.load(open(os.path.join(HERE, "..", "..", "round6", "static_window",
                    "witness_cutplane.json"), encoding="utf-8"))


def feasible_D(a, b, h):
    for i in range(3):
        j, l = [k for k in range(3) if k != i]
        if a[j] + a[l] - b[i] > h: return False
    return True


def region_hit(a, b, ch):
    if b[0] < a[1]: return False
    if b[1] < a[2]: return False
    if ch == "MAJ": return a[0] <= HALF
    return b[0] >= HALF


def probe(T, ch, h, target, max_boxes=4000, step=25):
    root = ((F(0), F(0), F(0)), (F(1), F(1), F(1)))
    ub0 = ub.bern_on_box(T, *root)
    pq = [(-ub0, 0, root[0], root[1])]
    cnt = 1; curve = [(0, float(ub0/C5))]
    while pq:
        neg, _, a, b = heapq.heappop(pq); u = -neg
        if not feasible_D(a, b, h) or not region_hit(a, b, ch): continue
        w = [b[i]-a[i] for i in range(3)]
        if a[0] < HALF < b[0]:
            ax, mid = 0, HALF
        else:
            ax = max(range(3), key=lambda i: w[i]); mid = (a[ax]+b[ax])/2
        for lo, hi in ((a[ax], mid), (mid, b[ax])):
            aa = list(a); bb = list(b); aa[ax]=lo; bb[ax]=hi
            aa, bb = tuple(aa), tuple(bb)
            if not feasible_D(aa, bb, h) or not region_hit(aa, bb, ch): continue
            u2 = ub.bern_on_box(T, aa, bb)
            cnt += 1
            if u2 > target:
                heapq.heappush(pq, (-u2, 0, aa, bb))
            if cnt % step == 0:
                worst = -pq[0][0] if pq else u2
                curve.append((cnt, float(worst/C5)))
            if cnt > max_boxes: break
        if cnt > max_boxes: break
    worst = -pq[0][0] if pq else u
    return dict(boxes=cnt, final_U_c=float(worst/C5), target_c=float(target/C5),
                closed=not pq, curve=curve)


def main():
    out = {}
    for k in ["1.7", "1.8"]:
        x = [F(v) for v in plans[k]["x"]]
        h = F(plans[k]["h"])
        psi = 2*h - 1 + h*h*(1-2*h)/3 + F(2, 81)
        target = C5*psi
        Pol = {am: polys.plan_poly(am, x) for am in (0, 1)}
        Ts = {am: ub.to_tensor(Pol[am]) for am in Pol}
        out[k] = {"psi_c": float(psi), "chambers": {}}
        for am, ch in ((0, "MAJ"), (1, "J1")):
            r = probe(Ts[am], ch, h, target)
            out[k]["chambers"][ch] = r
            print(f"κ={k} {ch}: boxes={r['boxes']} U/c={r['final_U_c']:.4f} "
                  f"ψ/c={out[k]['psi_c']:.4f} closed={r['closed']}", flush=True)
    json.dump(out, open(os.path.join(HERE, "convergence_probe.json"), "w",
              encoding="utf-8"), indent=1, ensure_ascii=False, default=str)


if __name__ == "__main__":
    main()
