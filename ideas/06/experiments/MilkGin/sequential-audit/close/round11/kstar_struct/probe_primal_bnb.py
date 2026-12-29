# -*- coding: utf-8 -*-
"""R11 探针（诊断，非证书）：条带右端点 h=h_q+1/30 可行域 D(1+h) 上，
对称静态混合族（10→J_i；01→J_j；11→u·J_i+(1−u)·J_j；00→v·MAJ+(1−v)·J_k；
设计对均匀 1/3）的根盒 Bernstein 包络上界。

说明：R6 已记录该低裕量区间 Bernstein 根盒包络偏松、深剖分 B&B 不闭合；
本探针只取根盒单步包络作快速诊断，不做闭链判定。严格 F_s<ψ 证书仍 OPEN。
复用 exact_static.E_poly 与 seq_ub Bernstein 包络（只读）。
"""
import os, sys, json
from fractions import Fraction as F
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.normpath(os.path.join(HERE, '..', '..', '..'))
sys.path.insert(0, ROOT)
sys.path.insert(0, os.path.join(ROOT, 'seq'))
sys.path.insert(0, os.path.join(ROOT, 'static'))
import exact_static as es  # noqa: E402
import seq_ub as ub  # noqa: E402

HQ = sp.simplify((5 + sp.sqrt(105)) / 24)
HHI = sp.simplify(HQ + sp.Rational(1, 30))
C5 = F(1, 5)


def psi_f(h):
    return 2 * h - 1 + h * h * (1 - 2 * h) / 3 + 2 / 81


def main():
    h = float(HHI)
    psi = psi_f(h)
    root = ((F(0), F(0), F(0)), (F(1), F(1), F(1)))
    rows = []
    for u in (F(0), F(1, 2), F(1, 1)):
        for v in (F(0), F(1, 1)):
            polys = [es.E_poly(am, u, v) for am in range(4)]
            Ts = [ub.to_tensor(p) for p in polys]
            U0 = max(ub.bern_on_box(T, *root) for T in Ts)
            Uc = float(U0 / C5)
            rows.append(dict(u=str(u), v=str(v), U_c_root=Uc, psi=psi,
                              root_margin=psi - Uc))
            print(f"  u={float(u):.3f} v={float(v):.3f} 根盒 U/c={Uc:.6f} "
                  f"ψ−Uc={psi-Uc:+.6f}（未深剖分，非证书）")
    json.dump(dict(h=str(HHI), h_f=h, psi=psi, rows=rows,
                   note='根盒单步包络；深剖分 B&B 在该低裕量区间不闭合（R6 已记录），'
                        '严格 F_s<ψ 证书 OPEN。'),
              open(os.path.join(HERE, 'probe_primal_bnb.json'), 'w', encoding='utf-8'),
              indent=1, ensure_ascii=False, default=str)


if __name__ == '__main__':
    main()
