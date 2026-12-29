# -*- coding: utf-8 -*-
"""R12 路线(b) 探针：primal 静态混合族 sup E 在有理 h∈(0.6675,0.68) 的严格上界尝试。

流程（scipy/网格仅定位候选；证明链用 Fraction Bernstein B&B）：
  1. 网格 D（floor: r_i−r_j−r_l≥−1）上扫描 (u,v)∈{k/8}×{k/4}，定位最优对；
  2. 对最优对构造 4 片 E_poly 张量，seq_ub.certify 深剖分 Bernstein B&B，
     目标 ψ(h)·c；记录 closed/盒数/最紧有效上界。
  3. 与 R6 witness_cutplane 数值括号 κ∈(1.675,1.68) 对照。

说明：2 参数对称族（11→u·J_i+(1−u)·J_j；00→v·MAJ+(1−v)·J_k）不能表示
R6 LP 的 10 参数最优计划；本探针只复核该族是否在 0.68 附近严格跌破 ψ。
"""
import os, sys, json, itertools
from fractions import Fraction as F
import sympy as sp
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.normpath(os.path.join(HERE, '..', '..', '..'))
sys.path.insert(0, ROOT)
sys.path.insert(0, os.path.join(ROOT, 'seq'))
import exact_static as es  # noqa: E402
import seq_ub as ub  # noqa: E402

C5 = F(1, 5)


def psi(h):
    return 2 * h - 1 + h * h * (1 - 2 * h) / 3 + 2 / 81


def grid_points(N=20):
    g = np.linspace(0, 1, N + 1)
    R = np.stack(np.meshgrid(g, g, g, indexing='ij'), axis=-1).reshape(-1, 3)
    floor = (R[:, 0] - R[:, 1] - R[:, 2] >= -1 - 1e-12) & \
            (R[:, 1] - R[:, 0] - R[:, 2] >= -1 - 1e-12) & \
            (R[:, 2] - R[:, 0] - R[:, 1] >= -1 - 1e-12)
    return R[floor]


def ev_grid(poly, R):
    out = np.zeros(len(R))
    for (i, j, k), v in poly.items():
        out += float(v) * R[:, 0] ** i * R[:, 1] ** j * R[:, 2] ** k
    return out


def sup_grid(u, v, R):
    vals = []
    for am in range(4):
        p = es.E_poly(am, u, v)
        vals.append(ev_grid(p, R))
    return np.max(np.maximum.reduce(vals))


def bnb(u, v, target_frac, max_boxes=60_000):
    polys = [es.E_poly(am, u, v) for am in range(4)]
    Ts = [ub.to_tensor(p) for p in polys]
    ok, n_box, depth, leaf = ub.certify(Ts, target_frac, max_boxes=max_boxes)
    return ok, n_box, depth, leaf


def main():
    R = grid_points(40)
    rows = []
    for hh in (sp.Rational(675, 1000), sp.Rational(68, 100)):
        ps = psi(float(hh))
        ps_c = F(ps) * C5
        best = None
        for uk in range(5):
            for vk in range(3):
                u, v = F(uk, 4), F(vk, 2)
                sg = float(sup_grid(u, v, R) / C5)
                if best is None or sg < best[0]:
                    best = (sg, u, v)
        sg, u, v = best
        beats = bool(sg < ps - 1e-9)
        print(f"h={float(hh):.4f} 网格最优 u={u} v={v} sup/c={sg:.6f} ψ={ps:.6f} "
              f"beats={beats}", flush=True)
        # 深剖分 B&B（目标 ψ·c）；网格未跌破 ψ 则不跑 B&B（目标低于真 sup，必不闭合）
        if beats:
            ok, n_box, depth, leaf = bnb(u, v, ps_c)
            leaf_c = float(leaf / C5) if leaf is not None else None
        else:
            ok, n_box, depth, leaf, leaf_c = False, 0, None, None, None
        rows.append(dict(
            h=str(hh), h_f=float(hh), psi=ps,
            best_u=str(u), best_v=str(v), grid_sup_c=sg,
            psi_minus_grid=ps - sg, beats_psi_grid=beats,
            bnb_closed=bool(ok), bnb_boxes=n_box, bnb_depth=depth,
            bnb_leaf_c=leaf_c, psi_minus_leaf=(ps - leaf_c) if leaf_c is not None else None,
            target_c=str(ps_c), bnb_skipped=not beats))
        print(f"h={float(hh):.4f} ψ={ps:.6f} 2-param 网格 sup/c={sg:.6f} "
              f"ψ−sup={ps-sg:+.6f} B&B closed={ok} boxes={n_box} leaf={leaf_c}")
    json.dump(dict(rows=rows,
                   note='2 参数对称族；R6 witness 10 参数族数值括号 κ∈(1.675,1.68)；'
                        '本族未在 0.68 取得严格上界 <ψ 则严格交叉点证书仍 OPEN。'),
              open(os.path.join(HERE, 'probe_primal_r12.json'), 'w', encoding='utf-8'),
              indent=1, ensure_ascii=False, default=str)
    return rows


if __name__ == '__main__':
    main()
