# -*- coding: utf-8 -*-
"""R8 #1：1.68 计划写死为小分母有理数，跑 R7 分 chamber Bernstein B&B 复核。"""
import os, sys
from fractions import Fraction as F
HERE = os.path.dirname(os.path.abspath(__file__))
EXP = os.path.normpath(os.path.join(HERE, "..", "..", ".."))
R7 = os.path.join(EXP, "close", "round7", "static_window")
sys.path.insert(0, EXP); sys.path.insert(0, R7); sys.path.insert(0, os.path.join(EXP, "seq"))
import cert_bnb  # noqa: E402

# 10→J_i；01→J_j；11→MAJ(g=1)；00→MAJ(q=1)；p=0
X168 = [F(1), F(0), F(0), F(0), F(0), F(0), F(1), F(0), F(0), F(1)]


def main():
    rec = cert_bnb.certify(X168, F(42, 25), max_boxes=200_000)
    print(f"κ=42/25 h=17/25")
    print(f"  PASS={rec['PASS']} closed={all(v['closed'] for v in rec['chambers'].values())}")
    print(f"  U/c={rec['U_c']}  ({rec['U_c_float']:.6f})")
    print(f"  ψ/c={rec['psi_c']}  ({rec['psi_c_float']:.6f})")
    print(f"  margin/c={rec['margin_c']}  ({rec['margin_c_float']:.6f})")
    print(f"  open_max/c={rec['open_max_c']}  boxes={rec['boxes']}")
    for ch, v in rec["chambers"].items():
        print(f"   {ch}: closed={v['closed']} boxes={v['boxes']} U/c={v['U_c_float']:.6f} open={v['open_max_c_float']:.6f}")


if __name__ == "__main__":
    main()
