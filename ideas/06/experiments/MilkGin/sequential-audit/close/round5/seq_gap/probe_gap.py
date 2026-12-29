# -*- coding: utf-8 -*-
"""[仅数值，非证书] 方向 06 round5 顺序侧 gap 探测。

对 κ ∈ {13/8, 81/50, 323/200, 161/100}：
  - 建 D(κ) 候选世界集（轨道先验世界 + 边界曲面 + 粗网格）；
  - 165 变量行为策略切平面 LP（scipy highs），每轮 SLSQP 在 D(κ) 细化最优点；
  - 解出 z 后做 S3 对称化（6 个类标签置换平均），舍入到小分母有理数；
  - 报告 float sup、LP 值、轨道世界悔损；结果写 probe_gap_r5.json（标注"仅数值"）。

口径严格按 MODEL.md：c=1/5，D(κ)={r: max_i d_i ≤ κ}，d_i=1−r_i+r_j+r_l。
不改动任何已跟踪文件；不做 git 操作。
"""
import os, sys, json, itertools, time
import numpy as np
from scipy.optimize import linprog, minimize

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(
    os.path.abspath(__file__)))))
sys.path.insert(0, ROOT)
sys.path.insert(0, os.path.join(ROOT, "seq"))
sys.path.insert(0, os.path.join(ROOT, "static"))
sys.path.insert(0, os.path.join(ROOT, "seq"))
import cutplane_seq as cp  # noqa: E402
import certify_static as cstat  # noqa: E402
import certify_seq as cseq  # noqa: E402
from fractions import Fraction as F  # noqa: E402

C = 0.2
CF = F(1, 5)
HERE = os.path.dirname(os.path.abspath(__file__))


def feasible_mask(R, kappa, tol=1e-10):
    d = np.stack([1 - R[:, 0] + R[:, 1] + R[:, 2],
                 1 - R[:, 1] + R[:, 0] + R[:, 2],
                 1 - R[:, 2] + R[:, 0] + R[:, 1]], axis=1)
    return d.max(axis=1) <= kappa + tol


def world_candidates(kappa):
    h = kappa - 1
    pts = []
    # (a) 轨道世界 (h,t,t) 全排列，t 细网格 + 1/3
    ts = [k / 60 for k in range(0, 61)] + [1 / 3]
    for t in ts:
        for special in range(3):
            r = [t, t, t]; r[special] = h
            pts.append(r)
    # (b) 边界曲面 r_j+r_l−r_i = h
    g = np.linspace(0, 1, 25)
    for i in range(3):
        j, l = [k for k in range(3) if k != i]
        for a in g:
            for b in g:
                ri = a + b - h
                if 0 <= ri <= 1:
                    r = [0, 0, 0]; r[j] = a; r[l] = b; r[i] = ri
                    pts.append(r)
    # (c) 内部粗网格
    g = np.linspace(0, 1, 15)
    R = np.stack(np.meshgrid(g, g, g, indexing='ij'), axis=-1).reshape(-1, 3)
    pts.extend(R.tolist())
    R = np.array(pts)
    R = R[feasible_mask(R, kappa)]
    return np.unique(np.round(R, 10), axis=0)


def cons_D(kappa):
    h = kappa - 1
    return [{'type': 'ineq', 'fun': lambda r: [
        h - (r[1] + r[2] - r[0]), h - (r[0] + r[2] - r[1]),
        h - (r[0] + r[1] - r[2])]}]


def sup_seq(z, GRID, kappa, ntop=12):
    v = cp.batch_E(z, GRID)
    best = v.max(); bestpt = GRID[v.argmax()]
    for si in np.argsort(-v)[:ntop]:
        try:
            r2 = minimize(lambda r: -cp.batch_E(z, r.reshape(1, 3))[0], GRID[si],
                          method='SLSQP', bounds=[(0, 1)] * 3,
                          constraints=cons_D(kappa),
                          options=dict(ftol=1e-15, maxiter=300))
            if r2.success and -r2.fun > best:
                best = -r2.fun; bestpt = r2.x
        except Exception:
            pass
    return best, bestpt


def solve_lp(kappa, iters=15):
    W = world_candidates(kappa)
    g = np.linspace(0, 1, 51)
    Rg = np.stack(np.meshgrid(g, g, g, g, indexing='ij')[:3], axis=-1) \
        if False else np.stack(np.meshgrid(g, g, g, indexing='ij'), axis=-1)
    GRID = Rg.reshape(-1, 3)
    GRID = GRID[feasible_mask(GRID, kappa)]
    z = None
    for it in range(iters):
        rows = np.zeros((len(W), cp.NV)); reg = cp.reg_vec(W)
        for i in range(len(W)):
            rows[i] = cp.world_row(W[i], reg[i])
        cobj = np.zeros(cp.NV); cobj[cp.VIDX] = 1
        res = linprog(cobj, A_ub=rows, b_ub=np.zeros(len(W)), A_eq=cp.AEQ,
                      b_eq=cp.BEQ, bounds=[(0, None)] * cp.NV, method='highs')
        v, z = res.fun, res.x
        s, pt = sup_seq(z, GRID, kappa)
        print(f"  it{it:2d} LP/c={v/C:.5f} sup/c={s/C:.5f} gap={s-v:.2e} "
              f"pt={np.round(pt, 4)} nW={len(W)}", flush=True)
        if s - v < 1e-10:
            break
        W = np.vstack([W, pt.reshape(1, 3)])
    s, pt = sup_seq(z, GRID, kappa, ntop=15)
    return v, s, z, pt, len(W)


PERMS = list(itertools.permutations(range(3)))


def _perm_action(a, pi):
    return 0 if a == 0 else pi[a - 1] + 1


def symmetrize(z):
    zs = np.zeros(cp.NV)
    for pi in PERMS:
        zp = np.zeros(cp.NV)
        for c1 in range(3):
            zp[cp.idx1(pi[c1])] += z[cp.idx1(c1)]
        for c1 in range(3):
            for x1 in range(2):
                for c2 in range(3):
                    zp[cp.idx2(pi[c1], x1, pi[c2])] += z[cp.idx2(c1, x1, c2)]
        for c1 in range(3):
            for x1 in range(2):
                for c2 in range(3):
                    for x2 in range(2):
                        for a in range(4):
                            zp[cp.idx3(pi[c1], x1, pi[c2], x2,
                                       _perm_action(a, pi))] += \
                                z[cp.idx3(c1, x1, c2, x2, a)]
        zs += zp
    zs /= len(PERMS)
    root = zs[1:4].copy(); root = root / root.sum()
    out = np.zeros(cp.NV); out[1:4] = root
    for c1 in range(3):
        for x1 in range(2):
            m = sum(zs[cp.idx2(c1, x1, c2)] for c2 in range(3))
            if m < 1e-12:
                continue
            for c2 in range(3):
                out[cp.idx2(c1, x1, c2)] = \
                    zs[cp.idx2(c1, x1, c2)] / m * root[c1]
                m2 = out[cp.idx2(c1, x1, c2)]
                if m2 < 1e-12:
                    continue
                for x2 in range(2):
                    sm = sum(zs[cp.idx3(c1, x1, c2, x2, a)] for a in range(4))
                    if sm < 1e-12:
                        continue
                    for a in range(4):
                        out[cp.idx3(c1, x1, c2, x2, a)] = \
                            zs[cp.idx3(c1, x1, c2, x2, a)] / sm * m2
    return out


def extract_plan(z):
    root = [float(z[cp.idx1(c1)]) for c1 in range(3)]
    node, leaf = {}, {}
    for c1 in range(3):
        for x1 in range(2):
            z2 = [z[cp.idx2(c1, x1, c2)] for c2 in range(3)]
            s = sum(z2)
            node[f"{c1},{x1}"] = [zz / s if s > 1e-9 else 0 for zz in z2]
            for c2 in range(3):
                for x2 in range(2):
                    z3 = [z[cp.idx3(c1, x1, c2, x2, a)] for a in range(4)]
                    s3 = sum(z3)
                    leaf[f"{c1},{x1},{c2},{x2}"] = \
                        [zz / s3 if s3 > 1e-9 else 0 for zz in z3]
    return dict(root=root, node=node, leaf=leaf)


def plan_E(plan, R):
    reg = cp.reg_vec(R)
    out = np.zeros(len(R))
    for c1 in range(3):
        if plan['root'][c1] < 1e-9:
            continue
        for x1 in (0, 1):
            q1 = R[:, c1] if x1 == 1 else 1 - R[:, c1]
            for c2 in range(3):
                p2 = plan['node'][f"{c1},{x1}"][c2]
                if p2 < 1e-9:
                    continue
                for x2 in (0, 1):
                    q2 = R[:, c2] if x2 == 1 else 1 - R[:, c2]
                    pa = plan['leaf'][f"{c1},{x1},{c2},{x2}"]
                    er = sum(pa[a] * reg[:, a] for a in range(4))
                    out += plan['root'][c1] * q1 * p2 * q2 * er
    return out


def plan_sup(plan, kappa, ntop=12):
    g = np.linspace(0, 1, 51)
    R = np.stack(np.meshgrid(g, g, g, indexing='ij'), axis=-1).reshape(-1, 3)
    R = R[feasible_mask(R, kappa)]
    v = plan_E(plan, R)
    best = v.max(); pt = R[v.argmax()]
    for si in np.argsort(-v)[:ntop]:
        r2 = minimize(lambda r: -plan_E(plan, r.reshape(1, 3))[0], R[si],
                      method='SLSQP', bounds=[(0, 1)] * 3,
                      constraints=cons_D(kappa),
                      options=dict(ftol=1e-15, maxiter=300))
        if r2.success and -r2.fun > best:
            best = -r2.fun; pt = r2.x
    return best, pt


def round_plan(plan, den=1000):
    def rnd(x):
        return F(int(round(x * den)), den)
    root = [rnd(x) for x in plan['root']]
    s = sum(root); root = [x / s for x in root]
    node, leaf = {}, {}
    for k, v in plan['node'].items():
        vv = [rnd(x) for x in v]; s = sum(vv)
        node[k] = [x / s if s > 0 else F(0) for x in vv]
    for k, v in plan['leaf'].items():
        vv = [rnd(x) for x in v]; s = sum(vv)
        leaf[k] = [x / s if s > 0 else F(0) for x in vv]
    pf = dict(root=[float(x) for x in root],
              node={k: [float(x) for x in v] for k, v in node.items()},
              leaf={k: [float(x) for x in v] for k, v in leaf.items()})
    pr = dict(root=[str(x) for x in root],
              node={k: [str(x) for x in v] for k, v in node.items()},
              leaf={k: [str(x) for x in v] for k, v in leaf.items()})
    return pf, pr


def orbit_lower(kappa):
    h = F(kappa) - 1
    worlds = [[h, F(1, 3), F(1, 3)], [F(1, 3), h, F(1, 3)],
              [F(1, 3), F(1, 3), h]]
    w = [F(1, 3)] * 3
    Ls, info = cstat.lower_bound_exact(worlds, w)
    Lq, _, _ = cseq.backward_induction(worlds, w)
    return worlds, w, Ls, Lq, info


if __name__ == "__main__":
    kspecs = [("13/8", 13 / 8), ("81/50", 81 / 50),
              ("323/200", 323 / 200), ("161/100", 161 / 100)]
    only = sys.argv[1:]
    report = []
    for name, k in kspecs:
        if only and name not in only:
            continue
        t0 = time.time()
        print(f"==== κ={name} ({k})", flush=True)
        v, s, z, pt, nw = solve_lp(k)
        zs = symmetrize(z)
        ps = extract_plan(zs)
        ss, pt_s = plan_sup(ps, k)
        pf, pr = round_plan(ps, den=1000)
        sf, pt_f = plan_sup(pf, k)
        worlds, w, Ls, Lq, info = orbit_lower(k)
        orb = np.array(worlds, dtype=float)
        e_orb = plan_E(pf, orb).mean()
        rec = dict(kappa=name, kappa_float=k,
                   lp_acc=v, lp_c=v / C,
                   sup_raw_acc=s, sup_raw_c=s / C,
                   sup_sym_acc=ss, sup_sym_c=ss / C,
                   sup_round_acc=sf, sup_round_c=sf / C,
                   orbit_regret_acc=float(e_orb), orbit_regret_c=float(e_orb / C),
                   Ls_acc=str(Ls), Ls_c=float(Ls / CF),
                   Lq_acc=str(Lq), Lq_c=float(Lq / CF),
                   pt_raw=list(map(float, pt)), pt_sym=list(map(float, pt_s)),
                   pt_round=list(map(float, pt_f)),
                   nW=nw, dt=time.time() - t0, plan_frac=pr)
        report.append(rec)
        print(f"  LP/c={v/C:.5f} raw={s/C:.5f} sym={ss/C:.5f} round={sf/C:.5f} "
              f"orbE/c={e_orb/C:.5f} Ls/c={Ls/CF:.5f} Lq/c={Lq/CF:.5f} "
              f"({rec['dt']:.1f}s)", flush=True)
    json.dump(report, open(os.path.join(HERE, "probe_gap_r5.json"), "w"),
              indent=1, default=str)
