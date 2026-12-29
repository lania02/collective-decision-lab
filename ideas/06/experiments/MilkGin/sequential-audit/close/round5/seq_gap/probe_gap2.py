# -*- coding: utf-8 -*-
"""[仅数值，非证书] T2 分离侧探测：κ=1.63 / 1.635 / 1.64。

复用 probe_gap 的切平面 LP + S3 对称化 + 有理化 + SLSQP 上确界流程。
结果写 probe_gap2.json（标注仅数值）。
"""
import os, sys, json, time
from fractions import Fraction as F

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(os.path.dirname(HERE)))
sys.path.insert(0, ROOT)
sys.path.insert(0, os.path.join(ROOT, "seq"))
sys.path.insert(0, os.path.join(ROOT, "static"))
import probe_gap as pg  # noqa: E402

C = 0.2
CF = F(1, 5)


def main():
    kspecs = [("163/100", 1.63), ("327/200", 1.635), ("41/25", 1.64)]
    only = sys.argv[1:]
    report = []
    for name, k in kspecs:
        if only and name not in only:
            continue
        t0 = time.time()
        print(f"==== κ={name} ({k})", flush=True)
        v, s, z, pt, nw = pg.solve_lp(k, iters=12)
        zs = pg.symmetrize(z)
        ps = pg.extract_plan(zs)
        ss, pt_s = pg.plan_sup(ps, k)
        pf, pr = pg.round_plan(ps, den=1000)
        sf, pt_f = pg.plan_sup(pf, k)
        worlds, w, Ls, Lq, info = pg.orbit_lower(F(k).limit_denominator(1000))
        import numpy as np
        orb = np.array(worlds, dtype=float)
        e_orb = pg.plan_E(pf, orb).mean()
        rec = dict(kappa=name, kappa_float=k,
                   lp_acc=v, lp_c=v / C,
                   sup_raw_acc=s, sup_raw_c=s / C,
                   sup_sym_acc=ss, sup_sym_c=ss / C,
                   sup_round_acc=sf, sup_round_c=sf / C,
                   orbit_regret_acc=float(e_orb), orbit_regret_c=float(e_orb / C),
                   Ls_acc=str(Ls), Ls_c=float(Ls / CF),
                   Lq_acc=str(Lq), Lq_c=float(Lq / CF),
                   orbit_separates=bool(Lq < Ls),
                   pt_raw=list(map(float, pt)), pt_sym=list(map(float, pt_s)),
                   pt_round=list(map(float, pt_f)),
                   nW=nw, dt=time.time() - t0, plan_frac=pr)
        report.append(rec)
        print(f"  LP/c={v/C:.5f} raw={s/C:.5f} sym={ss/C:.5f} round={sf/C:.5f} "
              f"orbE/c={e_orb/C:.5f} Ls/c={Ls/CF:.5f} Lq/c={Lq/CF:.5f} "
              f"sep={Lq<Ls} ({rec['dt']:.1f}s)", flush=True)
    json.dump(report, open(os.path.join(HERE, "probe_gap2.json"), "w"),
              indent=1, default=str)


if __name__ == "__main__":
    main()
